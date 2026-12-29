"""Helical, woven walls (Single wall off): every wall a spiral, the nozzle stepping through them, in and back out.

The design: when the outer wall's turn ends, the path doesn't break but moves slightly inward to the next wall, then the
next, all the way to the innermost, each printed as a spiral. From there it goes back outwards the same way it moved in,
to the outermost wall, which goes on where it left off, also as a spiral, and it all repeats at the new height.

How it is printed (walls numbered from the outside, 0 .. N-1, one turn of a wall rising one layer height):

- every wall is a spiral of its own: each turn starts where its last ended, a layer higher, so no wall has a step;
- all walls start their turns in one window, a few mm long, beside the outer wall's seam (Orca's seam position picks
  where), and change lanes there: on one layer the path goes outward in (0, 1, .. N-1), on the next inward out
  (N-1, .. 0); the outer wall prints two turns in a row where an inward-out layer meets the next outward-in one, the
  innermost likewise the other way, so the outer wall never stops;
- a lane change runs along the window from the end of one wall's turn to the start of the next wall's, easing
  across (tangent at both ends) and going down one layer height: the next wall is a layer behind;
- the walls are the outline's, outside in, and on a hollow part the walls round its hole when they touch them (no
  infill between): the innermost is then the one facing the hole; Orca's gap fill between two walls (where they
  stand a little more than a wall apart, up to 2.25 widths) goes into those two walls, half its plastic each;
- the rest of the layer (infill, holes, other islands) prints, as Orca sliced it, right after the innermost wall's
  turn of that layer: the only stops are there, inside the part;
- no wall passes a wall higher than itself: a turn runs beside the turn printed just before it (the same height)
  and one a layer lower, a lane change goes down a layer; the infill prints once the innermost wall reached its
  height. Only the infill's ends, which reach into the innermost wall, stand above the next wall out until that
  wall's turn of an outward layer catches up with them (by less than a layer, at the seam);
- the first woven layer fades in (each turn's plastic grows with its height over the flat layer under it); the last
  is levelled by a flat pass back across the walls whose plastic shrinks as the spirals reach the top.

Runs on the plugin's finished G-code; the object must print alone in its woven layers (one object, or By object).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import shapely

from .scan import annotate, fmt, parse_words, scan_moves
from .vase import _Loop, _Out, _area, _feeds, _is, _loop_of, _nearest_on

_LANE = ("outer wall", "overhang wall", "inner wall")


@dataclass
class WeaveParams:
    """Orca's numbers for one object."""

    name: str
    z_from: float  # G-code Z: the lowest layer top that may weave
    z_to: float  # the highest
    change: float = 6.0  # mm of the outer wall over which the walls change lanes
    labels: set | None = None  # its labels in the file, (name, label id); None: every label of that name
    scarf: bool = True  # the seam as a scarf: the path stays on the outer wall's spiral into and out of a change
    travel_feed: float = 12000.0  # mm/min
    z_feed: float = 720.0
    retract: float = 0.8
    retract_feed: float = 1800.0
    deretract_feed: float = 1800.0
    lift: float = 0.4  # mm, over travels to and from the rest of a layer
    min_travel: float = 1.0  # shorter travels go without retraction
    max_segment: float = 0.5
    max_volumetric: float = 0.0  # mm3/s, the filament's limit (0: none)
    filament_area: float = math.pi * 0.875 ** 2

    def held(self, e_mm, feed):
        """``feed`` (mm/s) of lines with ``e_mm`` of filament per mm: a wall that carries the gap fill beside it too
        slows to the filament's limit, in 5 % steps, as every line the plugin makes thicker (R138)."""
        if self.max_volumetric <= 0:
            return feed
        cap = self.max_volumetric / np.maximum(np.asarray(e_mm, dtype=float) * self.filament_area, 1e-9)
        return np.where(cap >= 0.97 * feed, feed, np.floor(cap / (0.05 * feed)) * 0.05 * feed)


@dataclass
class _Ring:
    """A wall's loop from its window's start ``c`` round to ``c``."""

    X: np.ndarray  # (k+1, 2): X[0] == X[-1] == c
    S: np.ndarray  # (k+1,) mm from c
    e_mm: np.ndarray  # (k,) filament mm per mm of piece j
    feed: np.ndarray  # (k,) mm/s
    width: float
    first_line: int

    @property
    def L(self) -> float:
        return float(self.S[-1])

    def at(self, s: float):
        """(point, piece) at ``s`` mm from c."""
        i = int(np.clip(np.searchsorted(self.S, s, side="right") - 1, 0, len(self.S) - 2))
        d = self.S[i + 1] - self.S[i]
        f = 0.0 if d <= 0 else (s - self.S[i]) / d
        return self.X[i] + f * (self.X[i + 1] - self.X[i]), i

    def along(self, s0: float, s1: float):
        """Points from ``s0`` to ``s1`` (its corners between), their ``s`` and the piece each step lies on."""
        S, n = self.S, len(self.S)
        i0 = int(np.searchsorted(S, s0, side="right"))
        i1 = int(np.searchsorted(S, s1, side="left"))
        ss = np.r_[s0, S[i0:i1], s1]
        ss = ss[np.r_[True, np.diff(ss) > 1e-9]]
        i = np.clip(np.searchsorted(S, ss, side="right") - 1, 0, n - 2)
        d = S[i + 1] - S[i]
        f = np.where(d > 0, (ss - S[i]) / np.where(d > 0, d, 1.0), 0.0)
        pts = self.X[i] + f[:, None] * (self.X[i + 1] - self.X[i])
        seg = np.clip(np.searchsorted(S, 0.5 * (ss[:-1] + ss[1:]), side="right") - 1, 0, n - 2)
        return pts, ss, seg


@dataclass
class _WLayer:
    layer: int
    z: float  # its top, G-code Z
    h: float  # its height
    lanes: list  # _Loop per wall, outer first, all one way round
    first_line: int  # the object's first line in the layer (its label)
    first_ext: int  # its first extrusion
    last_ext: int  # its last extrusion
    chunks: list = field(default_factory=list)  # (first line, last line, first move) of the rest, in Orca's order
    rings: list = field(default_factory=list)


def _smooth(t: float) -> float:
    t = min(max(t, 0.0), 1.0)
    return t * t * (3.0 - 2.0 * t)


def _closed_runs(ann, mv, ks):
    """Runs of wall extrusions (in order, no travel between) that close on themselves."""
    runs, cur = [], []

    def flush():
        if len(cur) >= 2:
            k0, k1 = cur[0], cur[-1]
            w = ann[int(mv.line[k0])].width or 0.45
            if math.hypot(mv.end[k1][0] - mv.start[k0][0], mv.end[k1][1] - mv.start[k0][1]) <= max(1.0, 2.5 * w):
                runs.append(list(cur))
        cur.clear()

    for k in ks:
        a = ann[int(mv.line[k])]
        d = math.hypot(mv.end[k][0] - mv.start[k][0], mv.end[k][1] - mv.start[k][1])
        xy = d > 1e-9
        if mv.de[k] >= 0 and (not xy or (mv.de[k] == 0 and d < 0.05)):
            continue  # (also a step so short that its plastic rounds to nothing)
        if mv.de[k] > 0 and xy and a.feature.lower() in _LANE:
            cur.append(k)
        else:
            flush()
    flush()
    return runs


def _inside(P: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """Which points ``Q`` are inside the closed polygon ``P`` (even-odd)."""
    A, B = P, np.roll(P, -1, axis=0)
    x, y = Q[:, 0][:, None], Q[:, 1][:, None]
    ya, yb = A[:, 1][None, :], B[:, 1][None, :]
    cond = (ya > y) != (yb > y)
    with np.errstate(divide="ignore", invalid="ignore"):
        xc = A[:, 0][None, :] + (y - ya) * (B[:, 0] - A[:, 0])[None, :] / (yb - ya)
    return (cond & (x < xc)).sum(1) % 2 == 1


def _dist(P: np.ndarray, Q: np.ndarray) -> np.ndarray:
    """Distance from each point ``Q`` to the closed polygon ``P``."""
    return shapely.distance(shapely.linestrings(np.vstack([P, P[:1]])), shapely.points(Q))


def _over(P: np.ndarray, Q: np.ndarray) -> bool:
    """Do two closed outlines cover some ground in common (one island over the other)?"""
    if _inside(P, Q[:1])[0] or _inside(Q, P[:1])[0]:
        return True
    a, b = (shapely.linestrings(np.vstack([R, R[:1]])) for R in (P, Q))
    return bool(shapely.distance(a, b) < 1e-6)


def _reversed(lp: _Loop) -> _Loop:
    m = len(lp.pts)
    idx = np.r_[np.arange(m - 2, -1, -1), m - 1]
    return _Loop(lp.pts[::-1].copy(), lp.e_mm[idx], lp.feed[idx], lp.outer[idx], lp.first_line, lp.width)


def _ring(lp: _Loop, q) -> _Ring:
    P = lp.pts
    m = len(P)
    j, c = _nearest_on(P, np.asarray(q, dtype=float))
    idx = [(j + 1 + t) % m for t in range(m)]
    X = np.vstack([c, P[idx], c])
    seg = np.array([j] + idx[:-1] + [j])
    # corners closer than 0.01 mm are one corner: a piece that short has its plastic rounded to nothing or double,
    # so a joined piece gets the plastic of the pieces in it per mm of its own length
    ln = np.hypot(*np.diff(X, axis=0).T)
    xs = X.tolist()
    kept, (kx, ky) = [0], xs[0]
    for t in range(1, len(xs)):
        x, y = xs[t]
        if (x - kx) ** 2 + (y - ky) ** 2 > 1e-4:
            kept.append(t)
            kx, ky = x, y
        elif t == len(xs) - 1 and len(kept) > 1:
            kept[-1] = t
    if kept[-1] != len(xs) - 1:
        kept.append(len(xs) - 1)
    e_of = ln * lp.e_mm[seg]
    K = np.asarray(kept)
    chord = np.maximum(np.hypot(*np.diff(X[K], axis=0).T), 1e-9)
    e_mm = np.add.reduceat(e_of, K[:-1]) / chord
    pick = K[:-1].copy()
    for g in np.nonzero(np.diff(K) > 1)[0].tolist():  # a joined piece: the feed of its longest part
        pick[g] = K[g] + int(np.argmax(ln[K[g]:K[g + 1]]))
    feed = lp.feed[seg[pick]]
    X = X[K]
    S = np.r_[0.0, np.cumsum(np.hypot(*np.diff(X, axis=0).T))]
    return _Ring(X, S, np.asarray(e_mm, dtype=float), np.asarray(feed, dtype=float), lp.width, lp.first_line)


def _lanes_of(loops, reach: float = 1.75, below: np.ndarray | None = None):
    """The outline's walls, outside first: the biggest loop, then each loop just inside the last (within ``reach``
    wall widths of it). A hollow part's walls round its hole come after its outline's when they touch (no infill
    between): the innermost is the one facing the hole. ``below``: the outer wall woven in the layer under it; the
    weave stays on that island (two branches of one size: it went from one to the other and back, R146)."""
    if not loops:
        return []
    order = sorted(range(len(loops)), key=lambda i: -abs(_area(loops[i].pts)))
    top = order[0] if below is None else next((i for i in order if _over(below, loops[i].pts)), order[0])
    first = loops[top]
    lanes, used = [first], {top}
    while True:
        last = lanes[-1]
        best = None
        for i in order:
            if i in used or abs(_area(loops[i].pts)) >= abs(_area(last.pts)):
                continue
            cand = loops[i]
            w = max(cand.width or 0.45, last.width or 0.45)
            if not _inside(last.pts, cand.pts).all():
                continue
            d = _dist(last.pts, cand.pts)
            if d.max() <= reach * w and d.min() >= 0.25 * w:
                best = i
                break
        if best is None:
            return lanes
        lanes.append(loops[best])
        used.add(best)


def _fold_gaps(lanes, gaps, mv):
    """Orca's gap fill between two walls that don't quite touch (a thin line, often a whole ring, where the outline's
    walls and a hole's leave a gap narrower than a wall, as in the bulb vase): its plastic goes into those two walls,
    half each, along the stretch of each that it runs beside. (lanes with the plastic added, the moves taken in)."""
    if not gaps or len(lanes) < 2:
        return lanes, set()
    lanes = [_Loop(lp.pts, lp.e_mm.copy(), lp.feed, lp.outer, lp.first_line, lp.width) for lp in lanes]
    geo = []
    for lp in lanes:
        ring = np.vstack([lp.pts, lp.pts[:1]])
        seg = np.hypot(*np.diff(ring, axis=0).T)
        geo.append((seg, np.r_[0.0, np.cumsum(seg)], shapely.linestrings(ring)))
    A = np.array([mv.start[k][:2] for k in gaps], dtype=float)
    B = np.array([mv.end[k][:2] for k in gaps], dtype=float)
    Q = np.vstack([A, B])
    ins = [_inside(lp.pts, Q) for lp in lanes]
    dist = [_dist(lp.pts, Q) for lp in lanes]
    n, taken = len(gaps), set()
    for i in range(len(lanes) - 1):
        w = max(lanes[i].width or 0.45, lanes[i + 1].width or 0.45)
        between = ins[i] & ~ins[i + 1] & (dist[i] + dist[i + 1] <= 2.5 * w)
        ts = [int(t) for t in np.nonzero(between[:n] & between[n:])[0] if gaps[int(t)] not in taken]
        if not ts:
            continue
        locs = [shapely.line_locate_point(g[2], shapely.points(np.vstack([A[ts], B[ts]]))) for g in (geo[i], geo[i + 1])]
        for u, t in enumerate(ts):
            k = gaps[t]
            taken.add(k)
            ln = float(np.hypot(*(B[t] - A[t])))
            for (lp, (seg, S, _)), loc in zip(((lanes[i], geo[i]), (lanes[i + 1], geo[i + 1])), locs):
                T = float(S[-1])
                sa, sb = float(loc[u]), float(loc[len(ts) + u])
                a, span = sa, (sb - sa) % T
                if span > 0.5 * T:  # the shorter way round
                    a, span = sb, T - span
                if span < ln:  # a line across the gap: over its own length, centred where it is
                    a, span = a + 0.5 * span - 0.5 * ln, ln
                a %= T
                ov = (np.clip(np.minimum(S[1:], a + span) - np.maximum(S[:-1], a), 0.0, None)
                      + np.clip(np.minimum(S[1:], a + span - T) - np.maximum(S[:-1], a - T), 0.0, None))
                if span > 1e-9:
                    lp.e_mm += 0.5 * float(mv.de[k]) * ov / span / np.maximum(seg, 1e-9)
    return lanes, taken


def _layers_of(lines, ann, mv, feeds, key, p: WeaveParams):
    """The object's layers in [z_from, z_to]: (layer, _WLayer or why it can't weave)."""
    by_layer: dict[int, list[int]] = {}
    for k in range(len(mv.line)):
        a = ann[int(mv.line[k])]
        if a.obj == key and not mv.relative[k]:
            by_layer.setdefault(a.layer, []).append(k)
    out = []
    below = None
    for L in sorted(by_layer):
        ks = by_layer[L]
        ext = [k for k in ks if mv.de[k] > 0 and (abs(mv.end[k][0] - mv.start[k][0]) > 1e-9
                                                  or abs(mv.end[k][1] - mv.start[k][1]) > 1e-9)]
        if not ext:
            continue
        zs = [round(float(mv.end[k][2]), 3) for k in ext if ann[int(mv.line[k])].feature.lower() in _LANE]
        z = max(set(zs), key=zs.count) if zs else round(float(mv.end[ext[0]][2]), 3)
        if z < p.z_from - 1e-4 or z > p.z_to + 1e-4:
            continue
        pairs = [(r, _loop_of(r, ann, mv, feeds, p.max_segment)) for r in _closed_runs(ann, mv, ks)]
        pairs = [(r, lp) for r, lp in pairs if len(lp.pts) >= 3 and abs(_area(lp.pts)) > 1e-6]
        # walls up to 2.25 widths apart are neighbours when only gap fill (or nothing) lies between them (the
        # bulb vase: the hole's walls 2.02 widths from the outline's, gap fill between); else within 1.75 widths
        for reach in (2.25, 1.75):
            lanes = _lanes_of([lp for _, lp in pairs], reach, below)
            if not lanes:
                break
            in_lane = {k for r, lp in pairs if any(lp is ln for ln in lanes) for k in r}
            lanes, folded = _fold_gaps(lanes, [k for k in ext if k not in in_lane
                                               and ann[int(mv.line[k])].feature.lower() == "gap infill"], mv)
            in_lane |= folded
            # the rest of the layer: inside the innermost wall, or well clear of the outer one (another island)
            rest = [k for k in ext if k not in in_lane]
            inner, outer = lanes[-1].pts, lanes[0].pts
            w0 = lanes[0].width or 0.45
            between = False
            if rest:
                Q = np.array([mv.end[k][:2] for k in rest] + [mv.start[k][:2] for k in rest], dtype=float)
                between = not (_inside(inner, Q) | (~_inside(outer, Q) & (_dist(outer, Q) > 1.0 + w0))).all()
            if not between:
                break
        if not lanes:
            out.append((L, z, "no closed outer wall"))
            continue
        if between:
            out.append((L, z, "something prints between the walls or right beside them"))
            continue
        if len(lanes) == 1 and rest:
            out.append((L, z, "one wall with infill inside it: woven walls need two or more (Orca's Wall loops)"))
            continue
        chunks, cur = [], []
        for k in ext:
            if k in in_lane:
                if cur:
                    chunks.append((int(mv.line[cur[0]]), int(mv.line[cur[-1]]), cur[0]))
                    cur = []
            else:
                cur.append(k)
        if cur:
            chunks.append((int(mv.line[cur[0]]), int(mv.line[cur[-1]]), cur[0]))
        first = min(int(mv.line[k]) for k in ks)
        while first > 0 and ann[first - 1].obj == key:
            first -= 1  # back to its label
        h = ann[int(mv.line[ext[0]])].height or 0.2
        below = lanes[0].pts
        out.append((L, z, _WLayer(L, z, h, lanes, first, int(mv.line[ext[0]]), int(mv.line[ext[-1]]), chunks)))
    return out


def _spans(layers):
    """Runs of consecutive layers that can weave, each with one wall count; and the layers that can't, with why."""
    spans, cur, why = [], [], []
    for L, z, ly in layers:
        if isinstance(ly, str):
            why.append((z, ly))
            if len(cur) >= 2:
                spans.append(cur)
            cur = []
            continue
        if cur and (L != cur[-1].layer + 1 or len(ly.lanes) != len(cur[-1].lanes)
                    or not _over(cur[-1].lanes[0].pts, ly.lanes[0].pts)):  # another island: a spiral of its own
            if len(cur) >= 2:
                spans.append(cur)
            cur = []
        cur.append(ly)
    if len(cur) >= 2:
        spans.append(cur)
    return spans, why


def blocked(text_or_lines, name: str, z_from: float, z_to: float, relative_e: bool = True, labels: set | None = None) -> str | None:
    """Why the object can't weave (something else prints in its woven layers), or None."""
    lines = text_or_lines.splitlines() if isinstance(text_or_lines, str) else text_or_lines
    ann = annotate(lines)
    mv = scan_moves(lines, relative_e)
    feeds = _feeds(mv)
    keys = sorted({a.obj for a in ann if a.obj is not None and _is(a.obj, name, labels)})
    if not keys:
        return None
    p = WeaveParams(name, z_from, z_to)
    spans_of = {}
    for key in keys:
        spans, _ = _spans(_layers_of(lines, ann, mv, feeds, key, p))
        spans_of[key] = [(s[0].first_line, s[-1].last_ext) for s in spans]
    if len(keys) > 1:
        allspans = sorted(sp for v in spans_of.values() for sp in v)
        if any(b[0] < a[1] for a, b in zip(allspans, allspans[1:])):
            return "its copies print layer by layer, side by side"
    for key in keys:
        for a0, a1 in spans_of[key]:
            for k in np.nonzero((mv.line >= a0) & (mv.line <= a1) & (mv.de > 0))[0]:
                a = ann[int(mv.line[k])]
                if a.obj == key or mv.relative[k]:
                    continue
                if abs(mv.end[k][0] - mv.start[k][0]) < 1e-9 and abs(mv.end[k][1] - mv.start[k][1]) < 1e-9:
                    continue
                if a.obj is not None:
                    return f"{a.obj[0]!r} prints in the same layers"
                if "tower" in a.feature.lower():
                    return "the prime tower prints in the same layers"
                return f"{a.feature or 'other plastic'} prints in the same layers"
    return None


# ----------------------------------------------------------------------------------------------------- writing
class _Pen:
    """Writes the woven moves into the output."""

    def __init__(self, out: _Out, p: WeaveParams, lines):
        self.o, self.p, self.lines = out, p, lines
        self.f = None
        self.ctx: dict = {}

    def context(self, line: int) -> None:
        """Orca's acceleration, feature and width for what starts at ``line`` (as Orca wrote them before it)."""
        want = {}
        for li in range(line, max(-1, line - 4000), -1):
            u = self.lines[li].strip().upper()
            if "acc" not in want and u.startswith("M204"):
                want["acc"] = self.lines[li].split(";", 1)[0].strip()
            elif "type" not in want and u.startswith((";TYPE:", "; FEATURE:")):
                want["type"] = self.lines[li].strip()
            elif "width" not in want and u.startswith((";WIDTH:", "; LINE_WIDTH:")):
                want["width"] = self.lines[li].strip()
            if len(want) == 3 or u.startswith(";LAYER_CHANGE"):
                break
        if want.get("acc") and want["acc"] != self.o.accel:
            self.o.add(want["acc"])
        for k in ("type", "width"):
            if want.get(k) and want[k] != self.ctx.get(k):
                self.o.add(want[k])
                self.ctx[k] = want[k]

    def move(self, xy, z: float, e: float, feed_mm_s: float) -> None:
        o = self.o
        f = int(round(max(feed_mm_s, 0.1) * 60.0))
        if f != self.f:
            o.lines.append(f"G1 F{f}")
            self.f = f
        if not o.abs_xyz:
            if e >= 5e-6:
                o.add(f"G1 X{fmt(xy[0])} Y{fmt(xy[1])} Z{fmt(z)} {o.e_word(e)}")
            else:
                o.add(f"G1 X{fmt(xy[0])} Y{fmt(xy[1])} Z{fmt(z)}")
            return
        sx, sy, sz = fmt(xy[0]), fmt(xy[1]), fmt(z)  # written straight out: _Out.add's bookkeeping, done here
        nx, ny = float(sx), float(sy)
        if e >= 5e-6:  # what rounds to no plastic is a plain move
            se = fmt(e, 5) if o.rel_e else fmt(o.e + e, 5)
            o.lines.append(f"G1 X{sx} Y{sy} Z{sz} E{se}")
            o.e = o.e + float(se) if o.rel_e else float(se)
            if nx != o.x or ny != o.y:
                o.retracted = 0.0
        else:
            o.lines.append(f"G1 X{sx} Y{sy} Z{sz}")
        o.x, o.y, o.z = nx, ny, float(sz)

    def goto(self, xy, z: float) -> None:
        """To ``xy`` at ``z``, primed: retracted and lifted over a longer way."""
        o, p = self.o, self.p
        d = math.hypot(xy[0] - o.x, xy[1] - o.y)
        if d > max(p.min_travel, 1e-6):
            if o.retracted < 1e-6:
                o.add(f"G1 {o.e_word(-p.retract)} F{fmt(p.retract_feed, 0)}")
            o.add(f"G1 Z{fmt(max(o.z, z) + p.lift)} F{fmt(p.z_feed, 0)}")
            o.add(f"G1 X{fmt(xy[0])} Y{fmt(xy[1])} F{fmt(p.travel_feed, 0)}")
            o.add(f"G1 Z{fmt(z)} F{fmt(p.z_feed, 0)}")
        elif d > 1e-6 or abs(o.z - z) > 1e-6:
            if z > o.z + 1e-6:
                o.add(f"G1 Z{fmt(z)} F{fmt(p.z_feed, 0)}")
            o.add(f"G1 X{fmt(xy[0])} Y{fmt(xy[1])} Z{fmt(z)} F{fmt(p.travel_feed, 0)}")
        if o.retracted > 1e-6:
            o.add(f"G1 {o.e_word(o.retracted)} F{fmt(p.deretract_feed, 0)}")
        self.f = None

    def turn(self, R: _Ring, s0: float, s1: float, zb: float, h: float, flow=None) -> None:
        """Along ``R`` from ``s0`` to ``s1``, at ``zb + h * s / L`` (``flow(s)``: the share of a bead)."""
        self.context(R.first_line)
        pts, ss, seg = R.along(s0, s1)
        lns = np.hypot(*np.diff(pts, axis=0).T)
        zs = zb + h * ss / R.L
        es, fs = lns * R.e_mm[seg], self.p.held(R.e_mm[seg], R.feed[seg])
        for t in np.nonzero(lns >= 1e-7)[0].tolist():
            f = 1.0 if flow is None else max(0.0, flow(0.5 * (ss[t] + ss[t + 1])))
            self.move(pts[t + 1], float(zs[t + 1]), float(es[t]) * f, float(fs[t]))

    def cross(self, Ra: _Ring, Rb: _Ring, da: float, db: float, z0: float, z1: float, flow=None, keep: str = "",
              h: float = 0.0, ztop: float = math.inf) -> None:
        """From the start of ``Ra``'s window to the end of ``Rb``'s, easing across and from ``z0`` to ``z1``.
        ``keep`` "a" / "b": a face wall (the outer one) is ``Ra`` / ``Rb``: the change stays on it, on its own spiral
        (``h`` a turn), for the first / last 0.35 of the window and crosses in the rest, so the face is one unbroken
        spiral there (the change leaving it and the one coming back meet on it), as a scarf joint hides a seam."""
        self.context(Rb.first_line)
        n = max(6, int(math.ceil(max(da, db) / 0.2)))
        prev = Ra.at(0.0)[0]

        f0 = 0.35  # the share of the window on the face wall: the change crosses over the other 0.65 (going down a
        # layer over 0.65 of the window keeps the nozzle off its own bead just printed)

        def ease(t):
            if keep == "a":
                return _smooth((t - f0) / (1.0 - f0))
            if keep == "b":
                return _smooth(t / (1.0 - f0))
            return _smooth(t)

        for i in range(1, n + 1):
            t, tm = i / n, (i - 0.5) / n
            w, wm = ease(t), ease(tm)
            P = (1.0 - w) * Ra.at(t * da)[0] + w * Rb.at(t * db)[0]
            z = z0 + (z1 - z0) * t
            if keep == "a":  # on Ra's spiral while on Ra, then straight down to Rb's
                za = z0 + h * f0 * da / Ra.L
                z = z0 + h * t * da / Ra.L if t <= f0 else za + (z1 - za) * (t - f0) / (1.0 - f0)
            elif keep == "b":
                zb_ = z1 - h * f0 * db / Rb.L
                z = z0 + (zb_ - z0) * t / (1.0 - f0) if t <= 1.0 - f0 else z1 - h * (1.0 - t) * db / Rb.L
            z = min(z, ztop)
            ia, ib = Ra.at(tm * da)[1], Rb.at(tm * db)[1]
            e_mm = (1.0 - wm) * Ra.e_mm[ia] + wm * Rb.e_mm[ib]
            f = 1.0 if flow is None else max(0.0, flow(tm, wm))
            ln = float(np.hypot(*(P - prev)))
            self.move(P, z, ln * e_mm * f, float(self.p.held(e_mm * f, min(Ra.feed[ia], Rb.feed[ib]))))
            prev = P

    def rest(self, ly: _WLayer, mv, feeds, e_before) -> None:
        """The rest of the layer, as Orca sliced it: each run of it from its first extrusion to its last."""
        o = self.o
        for l0, l1, k0 in ly.chunks:
            self.goto(mv.start[k0][:2], float(mv.start[k0][2]))
            self.ctx = {}
            self.context(l0)
            o.add(f"G1 F{int(round(feeds[k0]))}")
            if not o.rel_e:
                o.add(f"G92 E{fmt(e_before[l0], 5)}")
            for li in range(l0, l1 + 1):
                o.add(self.lines[li])
            self.f = None
            self.ctx = {}


def _windows(rings, change):
    L0 = rings[0].L
    return [min(change * R.L / max(L0, 1e-9), 0.25 * R.L) for R in rings]


def _emit_pass(pen: _Pen, sp, q: int, mv, feeds, e_before) -> None:
    """Layer ``q`` of the span: one pass across the walls (outward in on even layers, inward out on odd ones)."""
    lys = sp["layers"]
    ly = lys[q]
    R = ly.rings
    N = len(R)
    d = _windows(R, pen.p.change)
    zt, h = ly.z, ly.h
    zb = zt - h
    order = list(range(N)) if q % 2 == 0 else list(range(N - 1, -1, -1))
    face = ({0} | ({N - 1} if N >= 3 and not ly.chunks else set())) if pen.p.scarf else set()  # walls seen: the outer one, the hole's
    first = q == 0  # on the flat layer under it: each turn's plastic grows with its height over it
    pen.ctx = {}
    for j, i in enumerate(order):
        Ri = R[i]
        ramp = (lambda s, L=Ri.L: s / L) if first else None
        if j == 0:
            far = math.hypot(Ri.X[0][0] - pen.o.x, Ri.X[0][1] - pen.o.y) > 2.0 * (Ri.width or 0.45)  # a step in the outline
            if first or sp["broken"] or far:
                pen.goto(Ri.X[0], zb)  # onto the walls, or back to where the wall left off
            sp["broken"] = False
            pen.turn(Ri, 0.0, Ri.L, zb, h, ramp)  # the wall's second turn in a row: its window too
        else:
            a = order[j - 1]
            keep = "a" if a in face and i not in face else "b" if i in face and a not in face else ""
            pen.cross(R[a], Ri, d[a], d[i], zt, zb + h * d[i] / Ri.L, (lambda tm, wm: 1.0 - wm) if first else None,
                      keep, h, lys[-1].z)
            pen.turn(Ri, d[i], Ri.L, zb, h, ramp)
        if i == N - 1 and ly.chunks:  # the rest of the layer, once the innermost wall is at the layer's height
            pen.rest(ly, mv, feeds, e_before)
            sp["broken"] = True
            if j < N - 1:  # an inward-out layer goes on across the walls from where the innermost one ended
                pen.goto(Ri.X[0], zt)
                sp["broken"] = False
    if q == len(lys) - 1:  # level the top: a flat pass back across, the plastic for the spirals' slope
        if sp["broken"]:
            pen.goto(R[order[-1]].X[0], zt)
            sp["broken"] = False
        crossed = set(order[:-1])  # these changed lanes after their last turn: part of their window is filled
        for j, i in enumerate(reversed(order)):
            Ri = R[i]
            if j > 0:
                pen.goto(Ri.X[0], zt)

            def fin(s, L=Ri.L, di=d[i], c=i in crossed):
                return (1.0 - s / L) * (_smooth(s / di) if c and s < di else 1.0)

            pen.turn(Ri, 0.0, Ri.L, zt, 0.0, fin)


def _e_marks(lines, relative_e: bool):
    """Orca's E counter before each line (what absolute E needs; the file's M82 / M83 say which it is)."""
    out = np.zeros(len(lines) + 1)
    e, rel = 0.0, relative_e
    for i, raw in enumerate(lines):
        out[i] = e
        code = raw.split(";", 1)[0].strip()
        if not code:
            continue
        head = code.split(None, 1)[0].upper()
        if head == "M83":
            rel = True
        elif head == "M82":
            rel = False
        elif head == "G92":
            e = parse_words(code[3:]).get("E", e)
        elif head in ("G0", "G1", "G2", "G3"):
            w = parse_words(code[len(head):])
            if "E" in w:
                e = e + w["E"] if rel else w["E"]
    out[len(lines)] = e
    return out


def _plan(lines, ann, mv, spans, k_of):
    """Lines to leave out and what to write before which line."""
    drop = np.zeros(len(lines), dtype=bool)
    before: dict[int, list] = {}
    at_line: dict[int, list] = {"skipped": 0}
    for si, sp in enumerate(spans):
        lys = sp["layers"]
        for q, ly in enumerate(lys):
            z0 = ly.first_line if q == 0 else lys[q - 1].last_ext + 1
            skipping = False
            for li in range(z0, ly.last_ext + 1):
                s = lines[li].strip()
                up = s.upper()
                code = s.split(";", 1)[0].strip()
                head = code.split(None, 1)[0].upper() if code else ""
                if q > 0 and (s.startswith("; don't support timelapse") or up.startswith("; SKIPPABLE_START")):
                    skipping = True  # Bambu's timelapse and clumping check: the walls run on across the change
                    at_line["skipped"] += 1
                if skipping:
                    drop[li] = True
                    skipping = not up.startswith("; SKIPPABLE_END")
                    continue
                if head in ("G0", "G1", "G2", "G3", "G17", "G18", "G19", "M204"):
                    drop[li] = True
                elif up.startswith((";TYPE:", "; FEATURE:", ";WIDTH:", "; LINE_WIDTH:", ";WIPE_", "; WIPE_")):
                    drop[li] = True
            for l0, l1, _ in ly.chunks:
                drop[l0:l1 + 1] = True
            before.setdefault(ly.first_ext, []).append(("pass", si, q))
            at_line.setdefault(ly.last_ext, []).append(("end", si, q))
        # the wipe after the last pass goes back along Orca's last path: its retraction only, in place
        li = lys[-1].last_ext + 1
        while li < len(lines):
            k = k_of.get(li)
            if k is None:
                code = lines[li].split(";", 1)[0].strip().upper()
                if code and not (code.startswith(("G1 F", "G0 F")) and len(code.split()) == 2) and \
                        not code.startswith("M204"):
                    break
                li += 1
                continue
            moved = abs(mv.end[k][0] - mv.start[k][0]) > 1e-9 or abs(mv.end[k][1] - mv.start[k][1]) > 1e-9
            if not moved and mv.de[k] == 0 and set(mv.words[k]) <= {"F"}:
                li += 1
                continue
            if mv.de[k] < 0 and moved and "Z" not in mv.words[k]:
                drop[li] = True
                at_line.setdefault(li, []).append(("wipe", si, float(mv.de[k])))
            elif not (mv.de[k] < 0 and not moved):
                break
            li += 1
    return drop, before, at_line


def apply(lines: list[str], params: list[WeaveParams], relative_e: bool = True) -> tuple[list[str], dict, list[str]]:
    """Each object of ``params`` with its walls woven (see the module's docstring)."""
    stats: dict = {}
    notes: list[str] = []
    ann = annotate(lines)
    mv = scan_moves(lines, relative_e)
    feeds = _feeds(mv)
    spans = []
    done = set()
    for p in params:
        for key in sorted({a.obj for a in ann if a.obj is not None and _is(a.obj, p.name, p.labels)}):
            if key in done:  # objects of one name: each of their copies once
                continue
            done.add(key)
            layers = _layers_of(lines, ann, mv, feeds, key, p)
            sps, why = _spans(layers)
            if why:
                zs = [z for z, _ in why]
                notes.append(f"woven walls: {p.name!r} from {min(zs):.2f} to {max(zs):.2f} mm prints as Orca sliced "
                             f"it ({why[0][1]}, {len(why)} layer(s))")
            if not sps:
                continue
            ref = None
            for lys in sps:
                sign = None
                for ly in lys:  # every wall one way round: the first layer's outer wall's
                    s0 = _area(ly.lanes[0].pts) > 0
                    sign = s0 if sign is None else sign
                    ly.lanes = [lp if (_area(lp.pts) > 0) == sign else _reversed(lp) for lp in ly.lanes]
                anchor = lys[0].lanes[0].pts[0]  # Orca's seam on the first layer: its seam position picks where
                for ly in lys:
                    r0 = _ring(ly.lanes[0], anchor)
                    anchor = r0.X[0]
                    ly.rings = [r0] + [_ring(lp, anchor) for lp in ly.lanes[1:]]
                spans.append({"p": p, "key": key, "layers": lys, "broken": False})
                ref = lys
            if ref is not None:
                stats["woven_walls"] = max(stats.get("woven_walls", 0), len(ref[0].lanes))
    if not spans:
        return lines, stats, notes
    k_of = {int(i): k for k, i in enumerate(mv.line.tolist())}
    drop, before, at_line = _plan(lines, ann, mv, spans, k_of)
    skipped = at_line.pop("skipped")
    e_before = _e_marks(lines, relative_e)
    out = _Out(relative_e)
    pens = [_Pen(out, sp["p"], lines) for sp in spans]
    n = 0
    for li, raw in enumerate(lines):
        for kind, si, q in before.get(li, ()):
            _emit_pass(pens[si], spans[si], q, mv, feeds, e_before)
            n += 1
        for ev in at_line.get(li, ()):
            if ev[0] == "wipe":
                out.add(f"G1 {out.e_word(ev[2])} F{fmt(spans[ev[1]]['p'].retract_feed, 0)}")
            elif ev[0] == "end" and not out.rel_e:
                out.add(f"G92 E{fmt(e_before[li + 1], 5)}")  # what follows counts on Orca's E
        if drop[li]:
            continue
        out.add(raw)
        if raw.split(";", 1)[0].strip()[:2] in ("G0", "G1", "G2", "G3"):
            for pen in pens:
                pen.f = None
    stats["woven_layers"] = n
    if skipped:
        notes.append("woven walls: Bambu's timelapse and clumping check are left out at the layer changes the walls run "
                     "across, as Orca leaves them out in Spiral vase")
    return out.lines, stats, notes
