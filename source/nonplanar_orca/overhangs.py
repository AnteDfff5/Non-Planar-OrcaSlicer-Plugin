"""Overhangs: print overhangs too wide for flat layers as arcs or waves (the Overhangs mode).

Where a layer reaches further than ``reach`` past the layer under it, that overhang is taken out of Orca's
layer: Orca prints the rest, its outer wall along the supported edge. The plugin then prints the overhang itself,
flat, in the same layer, right after the object's own paths there. It lays one line after another, each hanging
on the one before it, the first on Orca's wall:

- **wave**: fronts that follow the supported edge (the supported area grown outwards, step by step);
- **arc**: circles grown from start points ("nuclei") on the supported edge (each point grown outwards, step by
  step). A round or squarish overhang gets one nucleus; a long, thin, bent or corner-heavy one gets as many as its
  shape needs, so no arc has to reach further than ``arc_radius``: first along the supported edge, then, where the
  edge cannot reach, on the front that has grown that far (generation after generation). Where the circles meet
  they join into one front. What the big arcs leave behind (the cusp between two circles, a corner, the mouth of
  a spike) gets small new arcs of its own: start points on the standing front beside the pocket, each asked to
  reach about as far as the pocket is wide, round after round with smaller pockets (``arc_density`` sets how many:
  0 none, 100 % standard, more: smaller pockets get one and each arc reaches less). Only crumbs thinner than a
  few lines are left to the whole front growing on.

Both grow an area step by step inside the layer's outline, so a front never jumps across air to a part of the
overhang it hasn't reached. ``perimeters`` loops along the free edge are printed last; they hang on the fronts'
ends and give the overhang its outer wall.

The ideas: arc overhangs by Steven McCulloch, wave overhangs by Janis A. Andersons (both in PancakeSlicer and
Unlayered Slicer). This is our own code.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np
import shapely
from shapely.geometry import LineString, MultiPolygon, Point, Polygon
from shapely.ops import nearest_points

from .toolpaths import Shell, ShellPath

STYLES = ("wave", "arc", "curved")  # curved: curved_overhangs.py
_QS = 16  # buffer segments per quarter circle: 0.02 mm off a 20 mm circle
_SIMPLIFY = 0.01
_ARC_MIN, _ARC_MAX, _ARC_SEEDS = 4.0, 12.0, 24  # mm: the shortest and longest default reach of an arc; most nuclei
_DEEP = 0.35  # of an arc's reach: bare ground further than this from the front gets nuclei of its own
_POCKET_SEEDS, _POCKET_ROUNDS = 80, 60  # most small arcs per overhang, and most rounds of them


@dataclass
class OverhangParams:
    style: str = "wave"  # wave | arc
    line_width: float = 0.42
    thickness: float = 0.2  # the layer height (each layer's own height is used when known)
    spacing: float = 0.0  # mm between fronts (0: 0.875 x the line width)
    min_width: float = 0.0  # mm past the layer below before an overhang is printed as fronts (0: one line width)
    min_area: float = 2.0  # mm2: smaller overhangs stay as Orca prints them
    perimeters: int = 1  # loops along the free edge, printed after the fronts
    speed: float = 2.0  # mm/s
    max_fronts: int = 600  # per overhang
    arc_radius: float = 0.0  # arcs: the furthest one nucleus is asked to reach (0: 1.5 x the overhang's depth, 4-12 mm)
    above_height: float = 0.0  # mm: the layers this far over the overhang print slower (the plan's ``above``)
    taper: float = 0.0  # waves: mm round a sharp corner (under 90 deg) where the lines go twice as dense (0: off)
    flow: str = "round"  # "round": a round bead of 1.1 x the nozzle, as a line hanging in air takes; "layer": a bead at the layer's height, as Orca
    nozzle: float = 0.4  # mm (the round flow follows it)
    arc_offset: float = 0.0  # arcs: mm the edge nuclei are moved into the printed side (0: on the edge)
    arc_density: float = 1.0  # arcs: how many small arcs fill the pockets the big ones leave (0: none; 1: standard; 2: twice as many)
    min_time: float = 0.0  # s: a shorter hanging line slows to take this long (0: off; the PrusaSlicer arc port: 3)
    arc_back: float = 0.0  # arcs: mm the later nuclei (on the front) are set back into what is printed (0: on the front)
    min_speed: float = 0.5  # mm/s: ... but not slower than this

    @property
    def pitch(self) -> float:
        return self.spacing if self.spacing > 0 else 0.875 * self.line_width

    @property
    def reach(self) -> float:
        return self.min_width if self.min_width > 0 else self.line_width


@dataclass
class OverhangPlan:
    shells: list = field(default_factory=list)
    cuts: dict = field(default_factory=dict)  # layer index -> the area taken out of Orca's layer
    warnings: list = field(default_factory=list)
    areas: int = 0  # overhangs printed as fronts
    layers: int = 0  # layers that have one
    fronts: int = 0
    above: dict = field(default_factory=dict)  # layer index -> where it lies over an overhang (shapely, object frame)
    above_speed: float = 1.0  # what those layers print at, of Orca's speed
    above_fan: int = -1  # ... and the part fan there, % (-1: as Orca has it)
    above_max: float = 0.0  # ... and at most this, mm/s (0: no cap)
    nozzle_drop: float = 0.0  # deg C cooler in the overhang's layers and those above (0: Orca's temperature)
    nuclei: int = 0  # arcs: start points over all overhangs
    floating: int = 0  # overhangs with nothing to start from (left to Orca)
    unreached: float = 0.0  # mm2 of overhang no front reached

    @property
    def empty(self) -> bool:
        return not self.shells


def bead_area(width: float, height: float) -> float:
    """Orca's cross-section of a line: a rectangle with round sides."""
    return height * (width - height * (1.0 - math.pi / 4.0))


def _polys(geom) -> list[Polygon]:
    if geom is None or geom.is_empty:
        return []
    if isinstance(geom, Polygon):
        return [geom]
    if isinstance(geom, MultiPolygon):
        return list(geom.geoms)
    return [g for g in getattr(geom, "geoms", []) for g in _polys(g)]


def _lines(geom, min_len: float = 0.0) -> list[np.ndarray]:
    """The line pieces of ``geom`` (joined where they meet) as (N, 2) arrays."""
    if geom is None or geom.is_empty:
        return []
    t = geom.geom_type
    if t in ("Point", "MultiPoint", "Polygon", "MultiPolygon"):
        return []
    if t == "LinearRing":
        geom, t = LineString(geom.coords), "LineString"
    if t == "LineString":
        return [np.asarray(geom.coords, dtype=float)[:, :2]] if geom.length > max(min_len, 1e-9) else []
    if t == "MultiLineString":
        merged = shapely.line_merge(geom)
        if merged.geom_type == "MultiLineString":
            return [a for g in merged.geoms for a in _lines(g, min_len)]
        return _lines(merged, min_len)
    parts = [g for g in geom.geoms if g.geom_type in ("LineString", "MultiLineString", "LinearRing")]
    if not parts:
        return []
    flat = [g if g.geom_type != "LinearRing" else LineString(g.coords) for g in parts]
    return _lines(shapely.union_all(flat) if len(flat) > 1 else flat[0], min_len)


def find_overhangs(cur, below, params: OverhangParams) -> list[tuple[Polygon, float]]:
    """The overhangs of layer outline ``cur`` over ``below``: (area, length of supported edge it hangs on).

    An overhang is the part of ``cur`` with nothing under it, near a place that reaches more than ``reach``
    past ``below``; it runs back to ``below``'s edge, so the fronts start right where the support ends."""
    if cur is None or cur.is_empty or below is None or below.is_empty:
        return []
    w, reach = params.line_width, params.reach
    bare = cur.difference(below)
    if bare.is_empty or bare.area < params.min_area:
        return []
    core = cur.difference(below.buffer(reach, quad_segs=4))
    core = core.buffer(-0.1 * w, quad_segs=4).buffer(0.1 * w, quad_segs=4)  # no slivers along a slope
    if core.is_empty:
        return []
    zone = bare.intersection(core.buffer(reach + 0.5 * w, quad_segs=4))
    zone = zone.buffer(-0.05 * w, quad_segs=4).buffer(0.05 * w, quad_segs=4)
    edge = below.boundary
    out = []
    for piece in _polys(zone):
        if piece.area < params.min_area or not piece.intersects(core):
            continue
        anchor = piece.boundary.intersection(edge.buffer(0.02 * w + 1e-3)).length
        out.append((piece, float(anchor)))
    return out


def _length(a: np.ndarray) -> float:
    return float(np.hypot(*np.diff(a, axis=0).T).sum())


def _edge_runs(piece: Polygon, below) -> list[np.ndarray]:
    """The stretches of ``piece``'s outline that lie on ``below``'s edge: where it hangs on the part."""
    return _lines(piece.boundary.intersection(below.buffer(1e-3)))


def _anchor_seed(piece: Polygon, below) -> Point:
    """The middle of the longest stretch of supported edge ``piece`` hangs on."""
    runs = _edge_runs(piece, below)
    if not runs:
        return piece.representative_point()
    return LineString(max(runs, key=_length)).interpolate(0.5, normalized=True)


def arc_reach(piece: Polygon, runs: list[np.ndarray], params: OverhangParams) -> float:
    """How far one nucleus is asked to reach: ``arc_radius``, or 1.5 x how far the overhang goes out from its
    supported edge (so a round or squarish one is one nucleus), kept between 4 and 12 mm."""
    if params.arc_radius > 0:
        return float(params.arc_radius)
    edge = shapely.union_all([LineString(r) for r in runs])
    pts = shapely.get_coordinates(shapely.segmentize(piece, 1.0))
    depth = float(shapely.distance(shapely.points(pts), edge).max())
    return float(min(max(1.5 * depth, _ARC_MIN), _ARC_MAX))


def _reacher(reach: float, region, join: float):
    """``reached(pt)``: what a nucleus at ``pt`` reaches in ``region``: its disc, the parts of it joined to the
    point (within ``join``) through the region."""
    def reached(pt):
        parts = [c for c in _polys(pt.buffer(reach, quad_segs=6).intersection(region)) if c.distance(pt) < join]
        return shapely.union_all(parts) if parts else Polygon()

    return reached


def _greedy(cands: list[Point], cover: list, uncovered, stop: float, done: float, limit: int,
            first: int | None) -> list[Point]:
    """Greedy cover: the candidate adding the most uncovered area, again and again, while it adds at least ``stop``
    (and more than ``done`` is left). ``first``: a candidate that is taken at once when it is nearly as good as
    the best (the middle of the longest stretch: a squarish overhang is then one nucleus in the middle)."""
    bound = [c.area for c in cover]  # what each could add (it only shrinks as the rest gets covered)
    picked: list[Point] = []
    while len(picked) < limit:
        best, pick = -1.0, -1
        for i in sorted(range(len(cands)), key=lambda i: -bound[i]):  # lazily: stop where no bound beats the best
            if bound[i] < best:
                break
            bound[i] = cover[i].intersection(uncovered).area
            if bound[i] > best * 1.02 or (pick < 0 and bound[i] > best):  # the earlier candidate wins a near tie
                best, pick = bound[i], i
        if pick < 0 or (best < stop and (picked or first is None)):
            break
        if first is not None and not picked and bound[first] >= 0.98 * best:
            pick = first
        picked.append(cands[pick])
        uncovered = uncovered.difference(cover[pick])
        if uncovered.area < done:
            break
    return picked


def _samples(lines: list[np.ndarray], step: float) -> list[Point]:
    out = []
    for a in lines:
        ls = LineString(a)
        out += [ls.interpolate(d) for d in np.linspace(0.0, ls.length, max(int(math.ceil(ls.length / step)), 1) + 1)]
    return out


def arc_nuclei(piece: Polygon, dom, runs: list[np.ndarray], params: OverhangParams) -> list[Point]:
    """Where the arcs start: points on the supported edge, enough that every part of the overhang is within one
    arc reach of one, chosen by its shape. Greedy: each next nucleus is the point of the edge that adds the most
    uncovered area (the middle of the longest stretch wins a tie, so a round or squarish overhang gets the one
    in the middle). What no edge point can reach gets its nuclei later, on the front that has grown that far
    (``_later_nuclei``): in a corner, round a bend, at the far end of an arm."""
    first = LineString(max(runs, key=_length)).interpolate(0.5, normalized=True) if runs else piece.representative_point()
    target = piece.intersection(dom)
    if not runs or target.is_empty:
        return [first]
    reach = arc_reach(piece, runs, params)
    step = max(reach / 3.0, 0.5, sum(_length(r) for r in runs) / 40.0)
    cands = [first] + _samples(runs, step) + [LineString(r).interpolate(0.5, normalized=True) for r in runs]
    # the centrelines stay half a line width plus the edge loops in from the outline, so the edge point lies that far
    # outside ``target``: a disc part belongs to the nucleus when it is within the first circle's reach of it
    join = 0.5 * params.line_width + (max(int(params.perimeters), 0) + 2.0) * params.pitch
    reached = _reacher(reach, target, join)
    stop = max(0.5, 0.03 * target.area)  # a nucleus must add at least this much, or it is not worth a start
    return _greedy(cands, [reached(c) for c in cands], target, stop, max(0.5, 0.01 * target.area), _ARC_SEEDS, 0)


def _later_nuclei(lines: list[np.ndarray], uncovered, reach: float, params: OverhangParams, stop: float,
                  room: int) -> list[Point]:
    """New nuclei on the front that has grown as far as one reach: points of its last lines, chosen as the edge's
    were, to cover what is still bare. Each hangs on the line it starts from."""
    if uncovered.is_empty or uncovered.area < stop or room <= 0 or not lines:
        return []
    step = max(reach / 3.0, 0.5, sum(_length(a) for a in lines) / 40.0)
    cands = _samples(lines, step)
    reached = _reacher(reach, uncovered, 0.75 * params.pitch + 1e-3)
    return _greedy(cands, [reached(c) for c in cands], uncovered, stop, stop, room, None)


def _pocket_nuclei(grown, bare, front, params: OverhangParams, cap: float, room: int) -> tuple[list[Point], float]:
    """Small arcs for what the big ones leave behind: a corner, the cusp between two circles, the tip of a spike.
    (nuclei, reach): points of the standing front beside the pockets, each asked to reach about as far as its pocket
    is wide, so the pocket is filled by a new small arc round a point of its own, not by pieces of the big arcs'
    circles. ``cap``: the reach of the arcs before (a small arc is never longer)."""
    s, d = params.pitch, params.arc_density
    if d <= 0:
        return [], 0.0
    stop = max(0.5, 8.0 * s * s / d)  # denser: smaller pockets get an arc too
    pockets, radii = [], []
    for pk in _polys(bare):
        if pk.area < stop:
            continue
        r = float(shapely.maximum_inscribed_circle(pk, 0.05 * s).length)
        if r >= 1.2 * s / d:  # thinner than that: the front growing on fills it
            pockets.append(pk)
            radii.append(r)
    if not pockets or room <= 0:
        return [], 0.0
    reach = min(max(max(2.0 * max(radii), 3.0 * s) / d, 2.0 * s), cap)  # denser: each arc reaches less, so there are more
    target = shapely.union_all(pockets)
    lines = _lines(front.intersection(target.buffer(1.5 * s + 0.5 * params.line_width, quad_segs=4)), min_len=0.5 * params.line_width)
    if not lines:
        return [], 0.0
    step = max(reach / 4.0, s, sum(_length(a) for a in lines) / 300.0)
    cands = _samples(lines, step)
    reached = _reacher(reach, target, 0.75 * s + 1e-3)
    return _greedy(cands, [reached(c) for c in cands], target, stop, stop, room, None), reach


def _inside_edge(seeds: list[Point], piece: Polygon, dom, offset: float) -> list[Point]:
    """The nuclei moved ``offset`` mm into the printed side of the edge (the nearest point of the growth domain that
    far from the overhang; where the printed strip is narrower, as far as it goes). Arcs that grow from there leave
    the edge as long, shallow arcs, not small circles: more time to cool (the arc-overhang forks' ArcCenterOffset)."""
    if offset <= 0 or not seeds:
        return seeds
    room = dom.difference(piece.buffer(offset, quad_segs=_QS))
    if room.is_empty:
        return seeds
    return [nearest_points(room, p)[0] for p in seeds]


def _set_back(points: list[Point], grown, back: float) -> tuple[list[Point], float]:
    """(where new nuclei on the front grow from, how far that is behind the front): each moved ``back`` mm into what
    is printed (the PrusaSlicer arc port's ArcCenterOffset, 2 mm), so its first arc leaves the front long and
    shallow and hangs on it at both ends; where the printed part is too thin for that, as far as it allows."""
    if back <= 0 or not points:
        return points, 0.0
    for b in (back, 0.5 * back, 0.25 * back):
        core = grown.buffer(-b, quad_segs=_QS)
        if not core.is_empty:
            return [nearest_points(core, p)[0] for p in points], b
    return points, 0.0


def _order(lines: list[np.ndarray], at: np.ndarray, free=None, tol: float = 0.0) -> tuple[list[np.ndarray], np.ndarray]:
    """Nearest line next, each started at its end nearest the nozzle; but a line with one end at the free outline
    (``free``, within ``tol``) and the other on what holds it starts at the held end ("Smart" order in McCulloch's
    PrusaSlicer wave fork): a line begun in the air has nothing to stick its first bit to."""
    left, out = list(lines), []
    starts = []  # per line: the ends it may start at (0: first, -1: last)
    for a in left:
        if free is None or len(a) < 2:
            starts.append((0, -1))
            continue
        fa, fb = (float(shapely.distance(free, shapely.points(a[k]))) <= tol for k in (0, -1))
        starts.append((0, -1) if fa == fb else ((-1,) if fa else (0,)))
    while left:
        d = [min(np.hypot(*(a[k] - at)) for k in ks) for a, ks in zip(left, starts)]
        i = int(np.argmin(d))
        a, ks = left.pop(i), starts.pop(i)
        k = min(ks, key=lambda k: np.hypot(*(a[k] - at)))
        if k == -1:
            a = a[::-1]
        out.append(a)
        at = a[-1]
    return out, at


def _domain(piece: Polygon, cur, params: OverhangParams):
    """(where front centrelines may go, and the part of it along the supported edge they grow in) for one overhang."""
    w, s, n_loops = params.line_width, params.pitch, max(int(params.perimeters), 0)
    # the fronts stop half a spacing inside the innermost edge loop, not a whole one: the loop (printed last, hanging)
    # lies on their ends, so it holds on to them (a whole spacing left it touching them by 0.07 mm with round beads,
    # not at all with the layer's: R101)
    inner = cur.buffer(-(0.5 * w + max(n_loops - 0.5, 0.0) * s), quad_segs=_QS)
    return inner, inner.intersection(piece.buffer(w + s + max(params.arc_offset, 0.0), quad_segs=_QS))


def _even_waves(piece: Polygon, cur, params: OverhangParams) -> OverhangParams:
    """Waves where the edge loop runs parallel to the supported edge (a straight shelf, a round cap): the spacing for
    this overhang, a little under the set one, so that the fronts come a whole number of spacings from Orca's wall to
    the innermost loop and the last one lies a spacing inside it. With the set spacing every front is parallel to the
    loop and the last could be anything up to one and a half spacings off it, the loop not touching it (R101)."""
    w, s, n = params.line_width, params.pitch, max(int(params.perimeters), 0)
    if n < 1:
        return params
    support = cur.difference(piece).buffer(-0.5 * w, quad_segs=_QS)  # Orca's outer wall along the edge
    loop = cur.buffer(-(0.5 * w + (n - 1) * s), quad_segs=_QS).boundary.intersection(piece.buffer(-0.01))
    if support.is_empty or loop.is_empty or loop.length < 8 * w:
        return params
    d = shapely.distance(support, shapely.points(shapely.get_coordinates(shapely.segmentize(loop, 0.25))))
    near = np.abs(d[:, None] - d[None, :]) < 0.25 * s
    most = int(np.argmax(near.sum(axis=1)))  # the distance most of the loop has: where it is parallel to the edge
    if near[most].mean() < 0.3:  # no long stretch parallel to the edge: each front meets the loop at an angle
        return params
    D = float(np.median(d[near[most]]))
    if D < 3 * s:
        return params
    steps = max(math.ceil(D / s - 0.05), 2)
    return replace(params, spacing=float(D / steps))


def arc_start_points(piece: Polygon, cur, below, params: OverhangParams) -> list[Point]:
    """The nuclei the arcs of one overhang grow from (see ``arc_nuclei``)."""
    return arc_nuclei(piece, _domain(piece, cur, params)[1], _edge_runs(piece, below), params)


def overhang_paths(piece: Polygon, cur, below, params: OverhangParams) -> tuple[list[np.ndarray], list[np.ndarray], float, list[Point]]:
    """(fronts in print order, edge loops in print order, mm2 the fronts didn't reach, start points) for one
    overhang. Start points: arcs, the nuclei the circles grow from; waves, none.

    Arcs grow in generations: the nuclei on the supported edge grow for one reach, then, where the overhang is
    still bare (the far arm of an L, a corner, a far end), new nuclei start on the front and grow in their turn
    while the earlier front stands still; once no new nucleus is worth it, the whole front grows on to fill what
    is left (arcs round the corners it turns at)."""
    if params.style != "arc":
        params = _even_waves(piece, cur, params)
    w, s, n_loops = params.line_width, params.pitch, max(int(params.perimeters), 0)
    eps = 0.02 * w + 1e-3
    inner, dom = _domain(piece, cur, params)
    if dom.is_empty:
        return [], [], float(piece.area), []
    runs = _edge_runs(piece, below)
    arc = params.style == "arc"
    if arc:
        seeds = arc_nuclei(piece, dom, runs, params)
        grown_from = _inside_edge(seeds, piece, dom, params.arc_offset)  # the circles grow round these (the start points stay on the edge)
        grown = shapely.union_all([p.buffer(0.5 * s, quad_segs=_QS) for p in grown_from]).intersection(dom)  # (half a spacing: the first line covers its start point, no hole; was 1.5)
    else:
        seeds = [_anchor_seed(piece, below)]
        support = cur.difference(piece).buffer(-0.5 * w, quad_segs=_QS)  # Orca's outer wall along the edge
        grown = support.intersection(dom)
    if grown.is_empty:  # nothing to start from in reach: the point nearest the first nucleus
        grown = nearest_points(dom, seeds[0])[0].buffer(0.5 * s, quad_segs=_QS).intersection(dom)
    free = inner.boundary.buffer(eps, quad_segs=4)
    inside = piece.buffer(eps, quad_segs=4)
    fronts: list[np.ndarray] = []
    at = np.asarray(seeds[0].coords[0], dtype=float)
    first = arc  # an arc's first circle is a front of its own
    min_new = 0.05 * s * w
    reach = arc_reach(piece, runs, params) if arc and runs else 0.0
    gen_steps = max(int((reach - 0.5 * s) / s), 1) if reach > 0 else 10 ** 9  # steps a generation grows
    first_extra = int(round(params.arc_offset / s)) if arc and params.arc_offset > 0 else 0  # the first generation starts that far in
    target = piece.intersection(dom)
    stop = max(0.5, 0.03 * target.area)
    active, frozen, frozen_edge = grown, Polygon(), Polygon()
    tips = [t for pc in _polys(target) for t in sharp_corners(pc, below, params)] if (not arc and params.taper > 0) else []  # (of what the lines can reach: the outline's tip is cut back)
    zone = shapely.union_all([t.buffer(params.taper, quad_segs=_QS) for t in tips]) if tips else None  # lines twice as dense in it
    steps, last, staging = 0, [], reach > 0
    pockets, pocket_area, pocketing, pocket_rounds = 0, -1.0, False, 0  # small arcs so far; the area the last round started from
    area = grown.area  # of the region grown so far, before it was simplified
    for _ in range(3 * params.max_fronts):  # (a step can add no line)
        if len(fronts) >= params.max_fronts:
            break
        stalled = False
        if first:
            act, first = active, False
            nxt = act if frozen.is_empty else frozen.union(act)
        else:
            act = active.buffer(s, quad_segs=_QS).intersection(dom)
            nxt = act if frozen.is_empty else frozen.union(act)
            stalled = nxt.area - area < min_new
        if not stalled:
            area = nxt.area
            nxt = nxt.simplify(_SIMPLIFY) if nxt.area > 1.0 else nxt
            edge = nxt.boundary if frozen.is_empty else nxt.boundary.difference(frozen_edge)  # not the old front again
            lines = _lines(edge.intersection(inside).difference(free), min_len=0.5 * w)
            if zone is not None and lines:  # half a spacing out from the last front, in the corners' zone only
                mid = active.buffer(0.5 * s, quad_segs=_QS).intersection(dom)
                half = _lines(mid.boundary.intersection(inside).intersection(zone).difference(free), min_len=0.5 * w)
                if half:
                    got, at = _order(half, at, inner.boundary, 2.0 * eps + 1e-3)
                    fronts.extend(got)
            if lines:
                got, at = _order(lines, at, inner.boundary, 2.0 * eps + 1e-3)
                fronts.extend(got)
                last = got
            grown, active = nxt, act
            steps += 1
        if staging and (stalled or steps >= gen_steps + first_extra):
            bare = target.difference(grown.buffer(0.5 * s, quad_segs=4))
            new = []
            if not pocketing:
                deep = bare.difference(grown.buffer(_DEEP * reach, quad_segs=4))  # the front itself fills what is near it
                new = _later_nuclei(last, bare, reach, params, stop, _ARC_SEEDS - len(seeds)) if deep.area >= stop else []
                pocketing = not new
            if (pocketing and not new and grown.area - pocket_area > 0.5 * s * s  # the last round grew
                    and pocket_rounds < _POCKET_ROUNDS):
                front = grown.boundary.intersection(inside).difference(free)
                new, r_small = _pocket_nuclei(grown, bare, front, params, reach,
                                              int(round(_POCKET_SEEDS * max(params.arc_density, 1.0))) - pockets)
                if new:
                    pockets += len(new)
                    pocket_rounds += 1
                    pocket_area = grown.area
                    gen_steps = max(int(round(r_small / s)) - 1, 1)  # the first circle is a pitch out
            if new:  # the front so far stands still; the new nuclei grow from it
                first_extra = 0
                seeds += new
                back = params.arc_back if not pocketing else 0.0
                grow_from, r0 = _set_back(new, grown, back)
                if r0 > 0:  # their first lines leave the front as long, shallow arcs, not small circles
                    first_extra = int(round(r0 / s))
                frozen, frozen_edge, steps = grown, grown.boundary.buffer(eps, quad_segs=4), 0
                active = shapely.union_all([p.buffer(r0 + s, quad_segs=_QS) for p in grow_from]).intersection(dom)  # a spacing past its line
                first = True
                continue
            staging = False  # nothing more to start: the whole front grows on over what is left
            if not frozen.is_empty:
                active, frozen, frozen_edge = grown, Polygon(), Polygon()
                continue
        if stalled:
            break
    loops = []
    for j in range(n_loops - 1, -1, -1):  # the innermost first: each hangs on the one inside it
        ring = cur.buffer(-(0.5 * w + j * s), quad_segs=_QS).boundary
        got, at = _order(_lines(ring.intersection(inside), min_len=0.5 * w), at)
        loops.extend(got)
    left = piece.intersection(inner).difference(grown.buffer(0.5 * s, quad_segs=4)).area if not grown.is_empty else piece.area
    return fronts, loops, float(left), seeds if arc else []


def round_bead_area(nozzle: float) -> float:
    """A round bead 1.1 x the nozzle across: a line hanging in air does not take the layer's height (0.15 mm3/mm on a
    0.4 mm nozzle, 0.34 on 0.6: the wave-overhang authors' figures)."""
    return math.pi / 4.0 * (1.1 * nozzle) ** 2


def hanging_bead(params: OverhangParams) -> tuple[float, float]:
    """(mm3 per mm of a hanging line, how wide it is when it hangs round). Neighbouring lines hold on to each other
    only if that is wider than their spacing: the layer's bead on a 0.4 mm nozzle (0.074 mm3/mm, 0.31 mm across)
    did not touch at 0.37 mm and the print came apart, the round one (0.15, 0.44 mm) held (R102)."""
    a = round_bead_area(params.nozzle) if params.flow == "round" else bead_area(params.line_width, params.thickness)
    return a, 2.0 * math.sqrt(a / math.pi)


def sharp_corners(piece: Polygon, below, params: OverhangParams) -> list[Point]:
    """Corners of the overhang under 90 deg that stand free (not where it meets the layer below): the tips the wave
    fronts converge on."""
    out = []
    ring = shapely.geometry.polygon.orient(piece.simplify(0.05), 1.0).exterior.coords[:-1]
    n = len(ring)
    for i in range(n):
        a, v, b = (np.asarray(ring[(i + k) % n], dtype=float) for k in (-1, 0, 1))
        e1, e2 = v - a, b - v
        if np.hypot(*e1) < 1e-6 or np.hypot(*e2) < 1e-6:
            continue
        turn = math.atan2(e1[0] * e2[1] - e1[1] * e2[0], float(e1 @ e2))  # > 0: a convex corner of a counter-clockwise ring
        if turn > math.pi / 2 + 1e-6 and below.distance(Point(*v)) > 2.0 * params.line_width:
            out.append(Point(*v))
    return out


def _cooling_speed(line: np.ndarray, params: OverhangParams) -> float | None:
    """A line so short it would print in under ``min_time`` s: the speed that takes that long, not under
    ``min_speed`` (None: the overhang speed). A tiny arc hangs the next one on it before it has cooled (McCulloch's
    arc overhangs print the smallest at a quarter of the speed; the PrusaSlicer port gives each arc 3 s, down to
    0.5 mm/s)."""
    if params.min_time <= 0 or len(line) < 2:
        return None
    n = _length(line) / params.min_time
    return None if n >= params.speed else max(n, min(params.min_speed, params.speed))


def plan_overhangs(outlines: list, tops, heights, params: OverhangParams) -> OverhangPlan:
    """Plan every layer's overhangs. ``outlines``: each layer's outline (shapely, object frame, mm);
    ``tops``: each layer's top (object frame); ``heights``: each layer's thickness."""
    plan = OverhangPlan()
    w = params.line_width
    for i in range(1, len(outlines)):
        cur, below = outlines[i], outlines[i - 1]
        found = find_overhangs(cur, below, params)
        if not found:
            continue
        h = float(heights[i]) if heights is not None and len(heights) > i else params.thickness
        z = float(tops[i])
        cut = []
        for k, (piece, anchor) in enumerate(found):
            if anchor < 2.0 * w:  # nothing beside it to start from
                plan.floating += 1
                continue
            fronts, loops, left, seeds = overhang_paths(piece, cur, below, params)
            nuclei = len(seeds)
            if not fronts:
                plan.floating += 1
                continue
            paths = [ShellPath(points=np.column_stack([a, np.full(len(a), z)]), flow=np.ones(len(a) - 1), role="fill",
                               speed=_cooling_speed(a, params))
                     for a in fronts]
            paths += [ShellPath(points=np.column_stack([a, np.full(len(a), z)]), flow=np.ones(len(a) - 1),
                                role="perimeter", closed=bool(np.allclose(a[0], a[-1])), speed=_cooling_speed(a, params))
                      for a in loops]
            plan.shells.append(Shell(component=k, index=0, insert_after_layer=i, width=w, thickness=h,
                                     mm3_per_mm=round_bead_area(params.nozzle) if params.flow == "round" else bead_area(w, h),
                                     paths=paths, role="Overhang wall",
                                     speed=params.speed,
                                     kind=f"{params.style} overhang: {len(fronts)} fronts"
                                          + (f" from {nuclei} start point(s)" if nuclei else "")))
            plan.fronts += len(fronts)
            plan.nuclei += nuclei
            plan.areas += 1
            plan.unreached += left
            cut.append(piece)
        if cut:
            plan.cuts[i] = shapely.union_all(cut)
            plan.layers += 1
            shadow = shapely.union_all(cut).buffer(w, quad_segs=4)  # (a line's width of margin: the walls beside it)
            for j in range(i + 1, len(outlines)):  # the layers starting within above_height of its top
                hj = float(heights[j]) if heights is not None and len(heights) > j else params.thickness
                if params.above_height <= 0 or float(tops[j]) - hj >= z + params.above_height - 1e-6:
                    break
                plan.above[j] = shadow if j not in plan.above else shapely.union_all([plan.above[j], shadow])
    return plan
