"""Curved overhangs: the skin under a shallow overhang printed in layers bent down towards its free edge.

Flat layers over an underside that rises slowly (a cap flaring out 65 deg from upright, a level shelf) each
reach further out than a line can hang: every new edge line is laid over air. Here the skin over such an
underside (its bottom ``skin`` mm) is printed in layers that bend down towards the free edge by up to
``max_bend``. Against those layers the underside is steep, so each new edge line rests on the one before it,
about ``contact`` of its width on it, instead of hanging. The rest of the part stays in Orca's flat layers.

1. Rasterise the part's underside ``B`` and top ``H``. An overhang: an underside off the bed that rises too
   slowly for that contact, with the part under its supported edge (the *front*).
2. ``dist``: how far each point is from the front, inside the overhang (around a hole, not across it).
3. The bent layers: ``z = phi_k - beta * dist`` (``beta``: the bend's slope, as much as the contact needs and
   no more than ``max_bend``), between the underside and ``F``: the skin's top, on a layer boundary.
4. Each bent layer: lines along where it meets the underside, inset by a line width each (the first hangs on
   the bent layer under it, the others rest on it); the top line fills up to ``F``.
5. The lines are printed by height: each piece in the band of the Orca layer it lies in, just before that
   layer, lowest first. The nozzle never goes below what is printed, and every line is printed after what it
   rests on. Orca's own moves in the skin are left out (``clips``).

PancakeSlicer's curved overhangs are the idea (its bent skin printed by height); this is our own code.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import shapely

from .geometry.paths import _average_ring, level_polygons, mask_to_polygons, resample, smooth_mask_outline
from .geometry.raster import Grid, binary_dilate, binary_erode, label_components, rasterize, sample
from .overhangs import OverhangPlan, _lines, bead_area
from .toolpaths import Shell, ShellPath

_R2, _R5 = math.sqrt(2.0), math.sqrt(5.0)
#: chamfer steps (di, dj, length in cells): with the knight's moves distances are within 2 % of true
_STEPS = [(1, 0, 1.0), (-1, 0, 1.0), (0, 1, 1.0), (0, -1, 1.0), (1, 1, _R2), (1, -1, _R2), (-1, 1, _R2), (-1, -1, _R2),
          (1, 2, _R5), (2, 1, _R5), (-1, 2, _R5), (-2, 1, _R5), (1, -2, _R5), (2, -1, _R5), (-1, -2, _R5), (-2, -1, _R5)]


@dataclass
class CurvedPlan(OverhangPlan):
    clips: dict = field(default_factory=dict)  # layer index -> area whose planar moves are left out
    bridged: int = 0  # level undersides held at two sides (Orca bridges them)
    unfit: float = 0.0  # mm2 of underside falling away from its supported edge, or too level for the bend
    thin: float = 0.0  # mm2 of overhang too thin for a skin and two flat layers over it
    thin_mm: float = 0.0  # how thick an overhang has to be for a curved skin and two flat layers over it
    fall: float = 0.0  # mm2 of the unfit underside that falls away from its edge (the rest is too level)
    fall_deg: float = 0.0  # deg: how steeply it falls (the median of the worst piece)
    need_bend: float = 0.0  # deg: the lean the unfit undersides would need (90th percentile of the worst piece)
    small: int = 0  # overhangs smaller than min_area
    bend: float = 0.0  # deg: the steepest bend used
    contact: float = 1.0  # the least share of a hanging line's width resting on the one before (5th percentile)
    steepest: float = float("nan")  # deg from upright: the part's steepest overhang (nan: none over the first layer)
    limit: float = float("nan")  # deg from upright: flat layers print overhangs up to this, curving starts past it


@dataclass
class CurvedParams:
    line_width: float = 0.42
    thickness: float = 0.2  # the layer height: the bent layers are this far apart
    skin: float = 0.0  # mm of skin over the underside printed bent (0: three layers)
    max_bend: float = 40.0  # deg: the steepest a bent layer leans
    contact: float = 0.5  # share of a hanging line's width aimed to rest on the line before
    min_contact: float = 0.35  # less than this even with the full bend: left to Orca
    min_area: float = 2.0  # mm2
    resolution: float = 0.2
    speed: float = 10.0  # mm/s: the lines that hang (the first of each bent layer)
    fill_speed: float = 30.0  # mm/s: the lines that rest on a bent layer
    max_segment: float = 0.4

    @property
    def skin_mm(self) -> float:
        return self.skin if self.skin > 0 else 3.0 * self.thickness

    @property
    def pitch(self) -> float:
        return 0.875 * self.line_width


def _shift(a: np.ndarray, di: int, dj: int, fill) -> np.ndarray:
    """``out[j, i] = a[j - dj, i - di]`` (``fill`` off the grid)."""
    out = np.full_like(a, fill)
    ny, nx = a.shape
    out[max(dj, 0):ny + min(dj, 0), max(di, 0):nx + min(di, 0)] = a[max(-dj, 0):ny + min(-dj, 0), max(-di, 0):nx + min(-di, 0)]
    return out


def distance_from(seeds: np.ndarray, region: np.ndarray, res: float) -> np.ndarray:
    """Distance (mm) from the ``seeds`` cells, going through ``region`` only; inf where it can't reach."""
    d = np.where(seeds & region, 0.5 * res, np.inf)
    for _ in range(4 * (sum(region.shape) + 2)):
        prev = d
        for di, dj, step in _STEPS:
            d = np.minimum(d, np.where(region, _shift(d, di, dj, np.inf) + step * res, np.inf))
        if np.array_equal(d, prev):
            break
    return d


def _front_line(fr: np.ndarray, m: np.ndarray, grid: Grid, valid: np.ndarray, mesh=None, B=None):
    """The line along which the overhang ``m`` starts from the part under it (the edge between the front cells and
    the part they hang from, not the empty cells beside a corner), or None. (R106) Taken from the mesh where it can
    be: the edge of the overhang's underside there; the cells' smoothed outline sits up to a tenth of a mm off
    to one side on a round front (where the cell centres fall), and the bent layers' height followed it."""
    res = grid.res
    if not fr.any():
        return None
    sup = np.zeros_like(fr)
    for di, dj, _s in _STEPS[:4]:
        sup |= _shift(fr, di, dj, False)
    sup &= ~m & valid
    if not sup.any():
        return None
    near = mask_to_polygons(sup, grid).buffer(0.6 * res)
    edge = smooth_mask_outline(m, grid, 1.0)
    front = edge.boundary.intersection(near) if not edge.is_empty else None
    if front is None or front.is_empty or front.length < 2 * res:
        return None
    if mesh is not None and B is not None and len(getattr(mesh, "faces", ())):
        exact = _underside_edge(mesh, grid, fr, B, near)
        if exact is not None and abs(exact.length - front.length) < 0.25 * front.length:
            return exact
    return front


def _underside_edge(mesh, grid: Grid, fr, B, near):
    """(R106) The edge of the overhang's underside (its mesh triangles facing down, at the front cells' heights) where
    it meets the part under it (inside ``near``), or None."""
    res = grid.res
    v = np.asarray(mesh.vertices, dtype=float)
    f = np.asarray(mesh.faces)
    T = v[f]
    band = binary_dilate(fr, 3)
    i = np.floor((T[..., 0] - grid.x0) / res).astype(np.int64)
    j = np.floor((T[..., 1] - grid.y0) / res).astype(np.int64)
    inn = (i >= 0) & (i < grid.nx) & (j >= 0) & (j < grid.ny)
    hit = np.zeros(i.shape, bool)
    hit[inn] = band[j[inn], i[inn]]
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    low = float(np.min(B[fr])) - 0.15
    sel = hit.any(axis=1) & (n[:, 2] < -1e-9) & (T[..., 2].min(axis=1) >= low)
    if not sel.any():
        return None
    tri = T[sel][:, :, :2]
    under = shapely.make_valid(shapely.union_all(shapely.polygons(np.concatenate([tri, tri[:, :1]], axis=1))))
    if under.is_empty:
        return None
    got = under.boundary.intersection(near)
    return got if not got.is_empty and got.length >= 2 * res else None


def _straight(dist: np.ndarray, fr: np.ndarray, m: np.ndarray, grid: Grid, valid: np.ndarray, front=None) -> np.ndarray:
    """(R104) ``dist`` (a path through the cells, up to 2 % long depending on its direction, from front cells that are
    themselves a staircase) made the straight distance to the line the overhang starts from (``front``, else the
    overhang's smoothed edge along the front cells), where the front is in plain view: on a round cap the bent
    layers' height at the rim went up and down by 0.2 mm every 45 deg, and the lines along the rim were cut there
    into pieces. Where the way goes round a hole the cells' path is kept (less 4 % of the straight distance, so the
    two meet smoothly)."""
    res = grid.res
    J, I = np.nonzero(m & np.isfinite(dist))
    if front is None:
        front = _front_line(fr, m, grid, valid)
    if front is None or not len(J):
        return dist
    pts = shapely.points(grid.x0 + (I + 0.5) * res, grid.y0 + (J + 0.5) * res)
    e = np.maximum(shapely.distance(pts, front) - 0.5 * res, 0.0)  # the front cells' centres: 0, as the cells' paths
    out = dist.copy()
    out[J, I] = np.maximum(e, dist[J, I] - 0.04 * e)
    return out


def _carry_out(v: np.ndarray, known: np.ndarray, rings: int) -> np.ndarray:
    """``v`` carried ``rings`` cells past ``known`` (each new cell: the mean of its known neighbours)."""
    v = np.where(known, v, np.nan)
    have = known.copy()
    for _ in range(rings):
        acc = np.zeros(v.shape)
        n = np.zeros(v.shape)
        for di, dj, _s in _STEPS[:8]:
            sv = _shift(np.where(have, v, 0.0), di, dj, 0.0)
            sh = _shift(have, di, dj, False)
            acc += sv
            n += sh
        new = ~have & (n > 0)
        if not new.any():
            break
        v = np.where(new, acc / np.maximum(n, 1), v)
        have |= new
    return v


def _rise_along(B, valid, dist, m, rise, res):
    """How fast the underside rises going away from the front (``rise`` where the slopes can't be taken)."""
    gBy, gBx = np.gradient(np.where(valid, B, np.nan), res)
    gdy, gdx = np.gradient(np.where(m, dist, np.nan), res)
    n = np.hypot(gdx, gdy)
    along = (gBx * gdx + gBy * gdy) / np.where(n > 1e-9, n, np.nan)
    return np.where(np.isfinite(along), along, rise)


def plan_curved_overhangs(mesh, layer_tops, layer_heights, params: CurvedParams) -> OverhangPlan:
    """Plan the bent skin under every shallow overhang of ``mesh`` (object frame; ``layer_tops``: Orca's layer
    tops in it)."""
    plan = CurvedPlan()
    tops = np.asarray(layer_tops, dtype=float)
    hs = np.asarray(layer_heights, dtype=float)
    if len(tops) < 3:
        return plan
    g = float(params.thickness)
    w, s, res = float(params.line_width), float(params.pitch), float(params.resolution)
    skin = params.skin_mm
    need = g / ((1.0 - params.contact) * w)  # how fast the underside must rise against the layers
    least = g / ((1.0 - params.min_contact) * w)
    tan_b = math.tan(math.radians(min(max(params.max_bend, 0.0), 75.0)))
    lo, hi = mesh.bounds
    pad = 2.0 + 0.5 * w + 4 * s  # room for the lines along the part's edge past the skin
    grid = Grid.around(lo[0], lo[1], hi[0], hi[1], res, pad=pad + 2 * res)
    B, Nb = rasterize(mesh, grid, "bottom")
    H, _ = rasterize(mesh, grid, "top")
    valid = np.isfinite(B) & np.isfinite(H) & (H > B + 1e-6)
    nz = np.clip(Nb, 1e-3, 1.0)
    rise = np.sqrt(np.maximum(1.0 - nz * nz, 0.0)) / nz  # the underside's rise per mm
    bounds = tops - hs  # layer boundaries: the bottoms, then the last top
    levels = np.concatenate([bounds, tops[-1:]])
    # the skin's top: a layer boundary at least `skin` over the underside, two layers under the part's top
    Bv, Hv = np.where(valid, B, 0.0), np.where(valid, H, 0.0)
    up = levels[np.clip(np.searchsorted(levels, Bv + skin - 0.01), 0, len(levels) - 1)]
    down = levels[np.clip(np.searchsorted(levels, Hv - 2 * g + 0.01) - 1, 0, len(levels) - 1)]
    F = np.where(valid, np.minimum(up, down), np.nan)
    first = float(tops[0])
    over = valid & (B >= first + 0.5 * g)  # undersides over air, above the first layer
    plan.limit = 90.0 - math.degrees(math.atan(need))
    if over.sum() >= 4:  # 1st percentile: a stray cell at an edge does not set it
        plan.steepest = 90.0 - math.degrees(math.atan(float(np.percentile(rise[over], 1))))
    shallow = over & (rise < need)
    thin = shallow & ~(F - B >= 2 * g - 0.01)
    cand = shallow & ~thin
    # the front: overhang cells beside the part under them (lower underside, the part reaching up to here)
    front = np.zeros(cand.shape, bool)
    for di, dj, _s in _STEPS[:4]:
        qv, qc = _shift(valid, di, dj, False), _shift(cand, di, dj, False)
        qb, qh = _shift(B, di, dj, np.inf), _shift(H, di, dj, -np.inf)
        front |= qv & ~qc & (qb <= B - 0.02) & (qh >= B - 0.5 * g)
    front &= cand
    pid = 0
    for again in (True, False):
        labels, n = label_components(cand)
        unfit = np.zeros(cand.shape, bool)
        # floating ones counted on each pass, the last one kept (R108: only a second pass counted them, so an
        # overhang over air was "smaller than 2 mm2"); small ones on the first pass, from 0.5 mm2: not the crumbs
        # left where unfit cells are taken out, nor stray cells at an edge
        plan.floating = 0
        pieces = []  # planned once the pass keeps them: (cells, distance, bend, contact, front line); None: bridged
        for lab in range(1, n + 1):
            m = labels == lab
            if m.sum() * res * res < params.min_area:
                plan.small += int(again and m.sum() * res * res >= 0.5)
                continue
            fr = front & m
            if not fr.any():
                plan.floating += 1
                continue
            front_line = _front_line(fr, m, grid, valid, mesh, B)
            dist = _straight(distance_from(fr, m, res), fr, m, grid, valid, front_line)
            m &= np.isfinite(dist)
            along = _rise_along(B, valid, dist, m, rise, res)  # the underside's rise away from the front
            bad = m & (along + tan_b < least)  # falls away, or too level even with the full bend
            if again and bad.any():
                unfit |= bad
                a = along[bad]
                falls = a < -1e-3
                plan.fall += float(falls.sum() * res * res)
                if falls.any():
                    plan.fall_deg = max(plan.fall_deg, math.degrees(math.atan(-float(np.median(a[falls])))))
                plan.need_bend = max(plan.need_bend, math.degrees(math.atan(float(np.percentile(least - a, 90)))))
                continue
            t = along[m]
            _, nf = label_components(binary_dilate(fr, 1) & m)
            if nf >= 2 and float(np.median(t)) < 0.5 * g / w:  # a level underside held at two sides: Orca bridges it
                pieces.append(None)
                continue
            g10 = float(np.percentile(t, 10))
            beta = float(np.clip(need - g10, 0.0, tan_b))
            contact = 1.0 - g / (np.maximum(t + beta, 1e-6) * w)
            pieces.append((m, dist, beta, float(np.percentile(contact, 5)), front_line))
        if again and unfit.any():  # round again without the unfit cells: nothing planned on this pass (R109)
            plan.unfit += float(unfit.sum() * res * res)
            cand &= ~unfit
            front &= cand
            continue
        for piece in pieces:
            if piece is None:
                plan.bridged += 1
                continue
            m, dist, beta, contact5, front_line = piece
            plan.bend = max(plan.bend, math.degrees(math.atan(beta)))
            plan.contact = min(plan.contact, contact5)
            pid += 1
            _plan_piece(plan, grid, m, dist, beta, B, F, valid, tops, levels, params, pid, pad, H, mesh, front_line)
        break
    if thin.any():
        plan.thin = float(thin.sum() * res * res)
        plan.thin_mm = 4 * g  # a skin of two layers at least, two flat layers over it
    return plan


def _shadow_near_edge(mesh, sub: Grid, vc, cells: int = 3):
    """(R106) The part's own outline from its mesh, near the edge of its cells: the band of cells ``cells`` either
    side of that edge, and the part's shadow in it (the triangles with a corner in the band, and the cells well
    inside). ``(None, None)`` without a mesh or an edge."""
    if mesh is None or not len(getattr(mesh, "faces", ())):
        return None, None
    band = binary_dilate(vc, cells) & ~binary_erode(vc, cells)
    if not band.any():
        return None, None
    tri = np.asarray(mesh.vertices, dtype=float)[np.asarray(mesh.faces)][:, :, :2]
    i = np.floor((tri[..., 0] - sub.x0) / sub.res).astype(np.int64)
    j = np.floor((tri[..., 1] - sub.y0) / sub.res).astype(np.int64)
    inn = (i >= 0) & (i < sub.nx) & (j >= 0) & (j < sub.ny)
    hit = np.zeros(i.shape, bool)
    hit[inn] = band[j[inn], i[inn]]
    tri = tri[hit.any(axis=1)]
    area = 0.5 * np.abs((tri[:, 1, 0] - tri[:, 0, 0]) * (tri[:, 2, 1] - tri[:, 0, 1])
                        - (tri[:, 2, 0] - tri[:, 0, 0]) * (tri[:, 1, 1] - tri[:, 0, 1]))
    tri = tri[area > 1e-9]
    if not len(tri):
        return None, None
    polys = shapely.polygons(np.concatenate([tri, tri[:, :1]], axis=1))
    shadow = shapely.union_all([shapely.union_all(polys), mask_to_polygons(binary_erode(vc, 1), sub)])
    return mask_to_polygons(band, sub), shapely.make_valid(shadow)


def _plan_piece(plan, grid: Grid, m, dist, beta, B, F, valid, tops, levels, params: CurvedParams, pid: int, pad: float,
                H=None, mesh=None, front_line=None):
    g, w, s, res = float(params.thickness), float(params.line_width), float(params.pitch), float(params.resolution)
    rings = int(math.ceil(pad / res))
    J, I = np.nonzero(m)
    j0, j1 = max(J.min() - rings - 2, 0), min(J.max() + rings + 3, grid.ny)
    i0, i1 = max(I.min() - rings - 2, 0), min(I.max() + rings + 3, grid.nx)
    sub = Grid(grid.x0 + i0 * res, grid.y0 + j0 * res, res, i1 - i0, j1 - j0)
    cut = (slice(j0, j1), slice(i0, i1))
    m, dist, Bc, Fc, vc = m[cut], dist[cut], B[cut], F[cut], valid[cut]
    Hc = H[cut] if H is not None else np.where(vc, np.inf, np.nan)
    Bx = _carry_out(Bc, m, rings)
    # (R106) the part's own last cells at a rim, where its underside carries on from the overhang's (too thin or
    # steep to be in it), not the part the overhang starts from (far lower): their own underside and skin top are
    # carried out from there, not the overhang's last cells' (on a round cap that put the skin's top a layer lower
    # on two sides of the rim, where the overhang's cells stop a cell sooner, and cut the top line along the rim)
    rim = vc & ~m & (np.abs(np.where(vc, Bc, np.inf) - Bx) < 0.5)
    Bx = _carry_out(Bc, m | rim, rings)
    Fx = _carry_out(Fc, m | rim, rings)
    D = _carry_out(np.where(m, beta * dist, np.nan), m, rings)  # the bend, carried past the overhang's edges
    if front_line is not None:
        # (R106) past the part's outer edges the bend keeps growing with the
        # straight distance from the front: held flat, the edge of a nearly level bent layer wandered across the
        # rim by up to a cell where the cells' edge falls differently, and the lines along a round rim bulged out
        # 0.15 mm in three places
        jj, ii = np.nonzero(np.isfinite(D) & ~m & ~vc)
        if len(jj):
            q = shapely.points(sub.x0 + (ii + 0.5) * res, sub.y0 + (jj + 0.5) * res)
            e = np.maximum(shapely.distance(q, front_line) - 0.5 * res, 0.0)
            D[jj, ii] = np.maximum(D[jj, ii], beta * e)
    # where the bent layers are traced (the lines along the part's edge too). (R106) It reaches two cells past the
    # part's cells (the underside carried out there), and is cut along the part's real outline (its mesh): its edge
    # was the cells' staircase, so the lines along a round rim came out lumpy and lopsided (the cells' edge lies up
    # to half a cell inside the part on one side, outside on the other).
    out = binary_dilate(vc, 2) & ~vc & np.isfinite(Bx)
    near = np.isfinite(D) & (vc | out)
    band, shadow = _shadow_near_edge(mesh, sub, vc)
    outside = band.difference(shadow) if band is not None else None
    # the bead region reaches a little past the part's edge (the lines along the edge lie inside it); (R106) over a
    # rim's last cells too: without them it stopped short of the rim and cut the lines along it (two gaps on a
    # round cap, where the cells' edge runs flattest)
    zone = binary_dilate(m, 2) & (m | ~vc | rim)
    lowest = float(levels[max(np.searchsorted(levels, float(Bc[m].min()) + 1e-6) - 1, 0)])
    highest = float(np.nanmax(np.where(m, Fc + D, np.nan))) + g
    Hx = _carry_out(Hc, m, rings)
    plan.areas += 1
    pieces: dict[int, list] = {}  # host layer -> [(sub-band, k, hanging, points, beads)]
    k = 0
    while True:
        phi = lowest + (k + 1) * g
        if phi > highest + g:
            break
        L = phi - D
        A = level_polygons(np.where(near, L - np.where(vc, Bc, Bx), np.nan), sub, 0.0)
        if outside is not None and not A.is_empty:
            A = A.difference(outside)
        E = level_polygons(np.where(zone, np.minimum(L - Bx, Fx + 0.5 * g - L), np.nan), sub, 0.0)
        k += 1
        if A.is_empty or E.is_empty:
            continue
        Eb = E.buffer(0.5 * res + 2 * res, quad_segs=4).buffer(-2 * res, quad_segs=4)  # (notches a cell or two wide closed: R100)
        plan.fronts += 1
        for loop in range(200):
            inset = A.buffer(-(0.5 * w + loop * s), quad_segs=8)
            if inset.is_empty:
                break
            got = _lines(inset.boundary.intersection(Eb), min_len=0.5 * w)
            if not got:
                if loop > 0:
                    break
                continue
            for line in got:
                line = _smooth_line(line, 1.0)
                _add(pieces, sub, line, phi, D, Bx, Fx, tops, params, k, loop == 0, Hx, levels)
    _shells(plan, pieces, params, pid)
    # Orca's moves in the skin: left out of each layer whose top is in it
    # (R100) its edges run where the underside and the skin's top cross the layer, between the cells, not on the
    # cells' staircase, and past the part's outer edge: Orca's walls and infill running along an edge were cut
    # into crumbs where a staircase wandered across them
    skin = params.skin_mm
    # past the edge: empty columns, and the part's own cells where its underside carries on from the overhang's (the
    # last cells at a rim, steep where the side meets it), not the part the overhang starts from (far lower)
    ext = binary_dilate(m, 2) & (m | ~vc | (vc & (np.abs(np.where(vc, Bc, np.inf) - Bx) < 0.5)))
    for j in range(len(tops)):
        cells = m & (Bc < tops[j]) & (tops[j] <= Fc + 0.01)
        if cells.any():
            below = float(levels[max(np.searchsorted(levels, float(tops[j]) - 1e-6) - 1, 0)])
            fld = np.minimum(np.minimum(tops[j] - Bx, Bx + skin - 0.01 - below), Hx - 2 * g + 0.01 - tops[j])
            geom = level_polygons(np.where(ext & binary_dilate(cells, 3), fld, np.nan), sub, 0.0)
            if geom.is_empty:
                geom = mask_to_polygons(cells, sub, simplify=0.5 * res)
            plan.clips[j] = geom if j not in plan.clips else shapely.union_all([plan.clips[j], geom])
    # along the front (the part the overhang starts from) the area's edge is the cells' staircase, and the first ring
    # of the skin and Orca's wall above the front both run on it: there, wherever the skin's own lines lie in a layer's
    # band, Orca's moves are left out too (doubles anyway)
    front = vc & ~ext & binary_dilate(m, 2)
    near_front = mask_to_polygons(binary_dilate(front, 1), sub).buffer(0.5 * w) if front.any() else None
    for j, got in pieces.items():
        lines = [shapely.LineString(P[:, :2]) for _k, _h, P, _b in got if len(P) >= 2]
        if lines and near_front is not None:
            geom = shapely.union_all([ln.buffer(0.5 * w, quad_segs=4) for ln in lines]).intersection(near_front)
            if not geom.is_empty:
                plan.clips[j] = geom if j not in plan.clips else shapely.union_all([plan.clips[j], geom])


def _smooth_line(P: np.ndarray, window: float, step: float = 0.1) -> np.ndarray:
    """(R104) A traced line averaged over ``window`` mm along it (its ends kept): where a bent layer meets the part's
    edge its line followed the cells' staircase, 0.07 mm in and out every cell; a curve moves by under 0.01 mm."""
    P = np.asarray(P, dtype=float)[:, :2]
    if len(P) < 3:
        return P
    if np.hypot(*(P[0] - P[-1])) < 1e-6:
        return _average_ring(P, step, window)
    seg = np.hypot(*np.diff(P, axis=0).T)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    n = int(s[-1] / step)
    k = int(round(0.5 * window / step))
    if k < 1 or n < 4 * k:
        return P
    t = np.linspace(0.0, s[-1], n + 1)
    even = np.column_stack([np.interp(t, s, P[:, 0]), np.interp(t, s, P[:, 1])])
    c = np.vstack([np.zeros((1, 2)), np.cumsum(even, axis=0)])
    i = np.arange(len(even))
    h = np.minimum(np.minimum(i, len(even) - 1 - i), k)  # the window shrinks to the ends, which stay put
    return (c[i + h + 1] - c[i - h]) / (2 * h + 1)[:, None]


def _add(pieces, sub, line, phi, D, B, F, tops, params: CurvedParams, k: int, hanging: bool, H=None, levels=None):
    """One traced line of bent layer ``k``: sampled, capped at the skin's top, cut where it crosses a layer's
    band; each piece filed under the layer it is printed before."""
    g, w = float(params.thickness), float(params.line_width)
    p = resample(np.asarray(line, dtype=float), params.max_segment)
    x, y = p[:, 0], p[:, 1]
    L = phi - sample(D, sub, x, y)
    b, f = sample(B, sub, x, y), sample(F, sub, x, y)
    if H is not None and levels is not None:
        # (R104) the skin's top at each point, by the rule ``F`` follows on the cells (a layer boundary ``skin`` over
        # the underside, two layers under the part's top) from the underside sampled there: always a layer's height,
        # stepping where the trim of Orca's moves steps (``clips``), not a blend of two cells' layers
        h, n = sample(H, sub, x, y), len(levels) - 1
        up = levels[np.clip(np.searchsorted(levels, np.where(np.isfinite(b), b, 0.0) + params.skin_mm - 0.01), 0, n)]
        down = levels[np.clip(np.searchsorted(levels, np.where(np.isfinite(h), h, 0.0) - 2 * g + 0.01) - 1, 0, n)]
        f = np.where(np.isfinite(b) & np.isfinite(h) & np.isfinite(f), np.minimum(up, down), np.nan)
    ok = np.isfinite(L) & np.isfinite(b) & np.isfinite(f) & (L > b - 0.25 * g)
    capped = L >= f - 0.5 * g
    z = np.where(capped, f, L)
    bead = np.where(capped, f - L + g, g)
    ok &= bead >= 0.3 * g
    run: list[int] = []
    for i in range(len(p) + 1):
        if i < len(p) and ok[i]:
            run.append(i)
            continue
        if len(run) >= 2:
            _split(pieces, p[run, :2], z[run], bead[run], tops, k, hanging, 0.5 * w, 0.25 * g)
        run = []


def _split(pieces, xy, z, bead, tops, k, hanging, min_len, tol):
    """Cut a line where it leaves the band of the layer it is printed before (by more than ``tol``: a line
    running along a band's edge stays in one piece) and file each piece under that layer."""
    host = np.searchsorted(tops, z - 1e-6)  # the layer whose band a point lies in: printed just before it
    pts, zs, bs = [xy[0]], [z[0]], [bead[0]]
    cur = int(host[0])

    def close():
        if len(pts) >= 2:
            P = np.asarray(pts)
            n = float(np.hypot(*np.diff(P, axis=0).T).sum())
            # (R104) a dash under 2 mm of a top line that is under half a layer thick (where a line runs along the
            # edge of the skin's top): next to no plastic, a retraction and a lift each: left out. (R106) Under 5 mm:
            # two 2.4 mm dashes a third of a layer thick stood alone on a round cap's rim.
            if n < 5.0 and float(np.mean(bs)) < 2.0 * tol:
                return
            if n >= min_len and cur >= 1:
                pieces.setdefault(cur, []).append((k, hanging, np.column_stack([P, zs]), np.asarray(bs)))

    for i in range(1, len(xy)):
        lo_, hi_ = (tops[cur - 1] if cur >= 1 else -np.inf) - tol, tops[min(cur, len(tops) - 1)] + tol
        if lo_ < z[i] <= hi_:
            pts.append(xy[i]), zs.append(z[i]), bs.append(bead[i])
            continue
        edge = hi_ if z[i] > hi_ else lo_  # cut where it leaves the widened band
        t = float(np.clip((edge - zs[-1]) / (z[i] - zs[-1]), 0.0, 1.0)) if z[i] != zs[-1] else 0.0
        q = pts[-1] + t * (xy[i] - pts[-1])
        qb = bs[-1] + t * (bead[i] - bs[-1])
        pts.append(q), zs.append(edge), bs.append(qb)
        close()
        cur = int(np.searchsorted(tops, edge + (1e-6 if z[i] > hi_ else -1e-6) - 1e-6))
        pts, zs, bs = [q, xy[i]], [edge, z[i]], [qb, bead[i]]
        if not ((tops[cur - 1] if cur >= 1 else -np.inf) - tol < z[i] <= tops[min(cur, len(tops) - 1)] + tol):
            cur = int(host[i])  # a steep jump past a whole band (not on a skin's lines): its own band
    close()


def _chain(sel, at):
    """``sel`` (pieces of one bent layer and height) nearest first from ``at``, each from its nearer end."""
    left, out = list(sel), []
    while left:
        d = [min(np.hypot(*(pc[2][0, :2] - at)), np.hypot(*(pc[2][-1, :2] - at))) for pc in left]
        pc = left.pop(int(np.argmin(d)))
        if np.hypot(*(pc[2][-1, :2] - at)) < np.hypot(*(pc[2][0, :2] - at)):
            pc = (pc[0], pc[1], pc[2][::-1].copy(), pc[3][::-1].copy())
        out.append(pc)
        at = pc[2][-1, :2]
    return out, at


def _shells(plan, pieces, params: CurvedParams, pid: int):
    """Per layer: the resting lines, then the hanging ones (each bent layer after the one it hangs on)."""
    g, w = float(params.thickness), float(params.line_width)
    area = bead_area(w, g)
    at = np.zeros(2)
    for host, got in sorted(pieces.items()):
        for hanging, speed, role in ((False, params.fill_speed, "Bottom surface"), (True, params.speed, "Overhang wall")):
            sel = [pc for pc in got if pc[1] == hanging]
            if not sel:
                continue
            groups: dict = {}  # lowest first (half-layer steps), each bent layer after the one under it
            for pc in sel:
                groups.setdefault((int(math.floor(float(pc[2][:, 2].min()) / (0.5 * g) + 1e-9)), pc[0]), []).append(pc)
            order = []
            for key in sorted(groups):
                got_, at = _chain(groups[key], at)
                order += got_
            paths = []
            for k, _h, P, bead in order:
                mid = 0.5 * (bead[1:] + bead[:-1])
                flow = np.array([bead_area(w, float(b)) / area for b in mid])
                paths.append(ShellPath(points=P, flow=flow, role="perimeter" if hanging else "fill"))
            plan.shells.append(Shell(component=pid, index=0 if hanging else 1, insert_after_layer=host - 1, width=w,
                                     thickness=g, mm3_per_mm=area, paths=paths, role=role, speed=speed,
                                     kind=f"curved overhang: {len(paths)} {'hanging' if hanging else 'resting'} lines"))
        plan.layers += 1
