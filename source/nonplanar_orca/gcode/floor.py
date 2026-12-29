"""The first layer over a cut plane rests on steps (R77).

Under a tilted cut the flat base ends in steps one flat layer high: a layer's last strip reaches up to half a layer
over the cut plane, the next one's edge up to half a layer under it. The first tilted layer sits a layer over the
cut, so the gap under its nozzle runs from almost nothing over a step's tip to one and a half layers over its corner.
At one plastic per mm the bead was squeezed and ploughed at the tips and ran thin in the corners (real OrcaSlicer
2.5.3, test-kit bracket: 18 % of the first tilted layer had 0.05-0.15 mm under the nozzle at a nominal 0.32 mm).

:class:`FloorMap` keeps a fine height map of what earlier layers printed (0.1 mm cells, a bead counted ``radius``
wide, only around the parts with cut planes and only between the lowest and highest cut). :func:`follow` cuts a
path of a first layer over a cut into short pieces, keeps the nozzle :data:`CLEAR` of the material under it and gives
each piece the plastic for the gap under its bead. The second layer does the same over what the first left (where
the first was lifted off a step's tip it stands higher).
"""

from __future__ import annotations

import math

import numpy as np

from .scan import per_point

#: the least gap kept between the nozzle and the material under it, as a share of the layer's own thickness
CLEAR = 0.25
#: never less than this (mm)
CLEAR_MIN = 0.05
#: pieces of a first layer over a cut are at most this long (mm): a step of the base is about a layer / tan(tilt)
STEP = 0.25
#: plastic between these shares of the layer's own
LOW, HIGH = 0.3, 2.0
#: the nozzle is lifted off a step's tip only within this distance of its centre (mm), and only over cuts up to
#: 45 deg: on a steeper cut the material that close is the slope beside the bead, not a tip under it
TIP_R = 0.1
LIFT_SLOPE = 1.0
#: and by at most this many layers: a step's tip reaches half a layer over the cut. On a 45 deg cut the slope beside the
#: bead counted as a tip too: thin layers went up 0.3 mm in the first layer, 0.6 mm in the second, and the third
#: ploughed through them (R144)
LIFT_MAX = 0.5
#: a gap past this many layers is over air (an overhang): the layer keeps its own plastic
AIR = 2.5


class FloorMap:
    """The highest material printed in earlier layers per cell, inside a box (G-code XY), between two heights."""

    def __init__(self, x0: float, y0: float, x1: float, y1: float, z_lo: float, z_hi: float, res: float = 0.1,
                 radius: float = 0.2, max_cells: int = 4000):
        span = max(x1 - x0, y1 - y0, res)
        self.res = max(res, span / max_cells)
        self.x0, self.y0 = x0, y0
        self.nx = int(math.ceil((x1 - x0) / self.res)) + 1
        self.ny = int(math.ceil((y1 - y0) / self.res)) + 1
        self.h = np.full((self.nx, self.ny), -np.inf, dtype=np.float32)
        self.z_lo, self.z_hi = z_lo, z_hi
        R = int(math.ceil(radius / self.res))
        di, dj = np.mgrid[-R:R + 1, -R:R + 1]
        inside = (di * di + dj * dj) * self.res * self.res <= radius * radius + 1e-12
        self._di, self._dj = di[inside], dj[inside]
        self._pending: list = []
        self._disk: dict[float, tuple[np.ndarray, np.ndarray]] = {}

    def add(self, x, y, z) -> None:
        """A printed polyline (``z`` one height or one per point): part of the floor from the next layer on."""
        x = np.asarray(x, dtype=float).ravel()
        if not len(x):
            return
        z = per_point(z, x.shape)
        if float(z.max()) < self.z_lo or float(z.min()) > self.z_hi:
            return
        self._pending.append((x, np.asarray(y, dtype=float).ravel(), z))  # stacked in commit, all at once

    def commit(self) -> None:
        """A new layer starts: what the last one printed is floor now."""
        if not self._pending:
            return
        pend, self._pending = self._pending, []
        # every path cut into pieces at most a cell long, all paths at once (one path at a time was a tenth of
        # the whole G-code rewrite: numpy's cost per call on short paths)
        P = np.column_stack([np.concatenate([q[k] for q in pend]) for k in range(3)])
        ends = np.cumsum([len(q[0]) for q in pend]) - 1
        a = np.ones(len(P), dtype=bool)
        a[ends] = False  # every point but a path's last starts a segment
        a = np.nonzero(a)[0]
        if len(a):
            d = P[a + 1] - P[a]
            L = np.hypot(d[:, 0], d[:, 1])
            k = np.maximum(1, np.ceil(L / self.res).astype(np.int64))
            seg = np.repeat(np.arange(len(k)), k)
            t = ((np.arange(int(k.sum())) - np.repeat(np.cumsum(k) - k, k)) / k[seg])[:, None]
            p = np.vstack([P[a][seg] + d[seg] * t, P[ends]])
        else:
            p = P
        p = p[(p[:, 2] >= self.z_lo) & (p[:, 2] <= self.z_hi)]
        if not len(p):
            return
        i = np.floor((p[:, 0] - self.x0) / self.res).astype(np.int64)
        j = np.floor((p[:, 1] - self.y0) / self.res).astype(np.int64)
        z = p[:, 2].astype(np.float32)
        for a, b in zip(self._di, self._dj):
            I, J = i + a, j + b
            ok = (I >= 0) & (I < self.nx) & (J >= 0) & (J < self.ny)
            np.maximum.at(self.h, (I[ok], J[ok]), z[ok])

    def under(self, x, y, r: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Under a bead of radius ``r`` at each point: the mean and the highest top of the material there, and the
        share of the bead over material (0: nothing; the mean and top are then -inf)."""
        if r not in self._disk:
            R = int(math.ceil(r / self.res))
            di, dj = np.mgrid[-R:R + 1, -R:R + 1]
            inside = (di * di + dj * dj) * self.res * self.res <= r * r + 1e-12
            self._disk[r] = (di[inside], dj[inside])
        di, dj = self._disk[r]
        i = np.floor((np.asarray(x, dtype=float) - self.x0) / self.res).astype(np.int64)
        j = np.floor((np.asarray(y, dtype=float) - self.y0) / self.res).astype(np.int64)
        I, J = i[:, None] + di[None, :], j[:, None] + dj[None, :]
        ok = (I >= 0) & (I < self.nx) & (J >= 0) & (J < self.ny)
        cells = np.where(ok, self.h[np.clip(I, 0, self.nx - 1), np.clip(J, 0, self.ny - 1)], -np.inf)
        fin = np.isfinite(cells)
        n = fin.sum(axis=1)
        mean = np.where(n > 0, np.where(fin, cells, 0.0).sum(axis=1) / np.maximum(n, 1), -np.inf)
        return mean, cells.max(axis=1), n / cells.shape[1]


def follow(m: FloorMap, pts, z, fl, first, h: float, w: float):
    """A path of a layer (G-code XY ``pts``, heights ``z``, plastic share per segment ``fl`` of a layer ``h`` thick,
    bead ``w`` wide) whose points lie in a first layer over a cut where ``first`` (per point, the tan of the cut's
    tilt; NaN elsewhere) is a number. Those segments are cut into pieces at most :data:`STEP` long; each piece's
    plastic follows the gap to the mean top of the material under its bead, and over cuts up to
    :data:`LIFT_SLOPE` its nozzle stays :data:`CLEAR` of the material just under it. Returns
    ``(pts, z, fl, raised)``: the new path and how many points were lifted off the material."""
    pts, z, fl = np.asarray(pts, dtype=float), np.asarray(z, dtype=float), np.asarray(fl, dtype=float)
    slope = np.asarray(first, dtype=float)
    first = np.isfinite(slope)
    on = first[:-1] | first[1:]
    lift_ok = np.fmin(slope[:-1], slope[1:]) <= LIFT_SLOPE
    L = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1]))
    k = np.where(on, np.maximum(1, np.ceil(L / STEP).astype(np.int64)), 1)
    seg = np.repeat(np.arange(len(k)), k)
    t = (np.arange(int(k.sum())) - np.repeat(np.cumsum(k) - k, k)) / k[seg]
    P = np.vstack([pts[:-1][seg] + np.diff(pts, axis=0)[seg] * t[:, None], pts[-1:]])
    Z = np.concatenate([z[:-1][seg] + np.diff(z)[seg] * t, z[-1:]])
    F = fl[seg].copy()
    on_s = on[seg]
    lift_s = on_s & lift_ok[seg]
    # which points are in a first layer themselves: one put in between, only when both ends are
    pt = np.concatenate([np.where(t == 0, first[:-1][seg], first[:-1][seg] & first[1:][seg]), first[-1:]])
    pt &= np.concatenate([np.fmin(slope[:-1], slope[1:])[seg] <= LIFT_SLOPE, [bool(slope[-1] <= LIFT_SLOPE)]])
    own = F * h  # the gap the layer itself stands for
    r = 0.5 * w
    raised = 0
    if not on_s.any():
        return P, Z, F, raised
    idx = np.nonzero(on_s)[0]
    li = np.nonzero(lift_s)[0]
    if len(li):  # the nozzle stays clear of a step's tip just under it, at each point and halfway to the next
        clear = np.maximum(CLEAR_MIN, CLEAR * own[li])
        _m, top_m, _s = m.under(0.5 * (P[li, 0] + P[li + 1, 0]), 0.5 * (P[li, 1] + P[li + 1, 1]), TIP_R)
        pi = np.unique(np.concatenate([li, li + 1]))
        _m, top_p, _s = m.under(P[pi, 0], P[pi, 1], TIP_R)
        need = np.full(len(P), -np.inf)
        need[pi] = top_p
        np.maximum.at(need, li, top_m)
        np.maximum.at(need, li + 1, top_m)
        cl = np.zeros(len(P))
        np.maximum.at(cl, li, clear)
        np.maximum.at(cl, li + 1, clear)
        need = np.where(pt, need + cl, -np.inf)  # only points of a first layer move
        up = need > Z + 1e-4
        need = np.minimum(need, Z + LIFT_MAX * h)
        raised = int(np.count_nonzero(up))
        Z = np.where(up, need, Z)
    mean, _top, share = m.under(0.5 * (P[idx, 0] + P[idx + 1, 0]), 0.5 * (P[idx, 1] + P[idx + 1, 1]), r)
    # plastic for the gap between the nozzle and the mean top under the bead
    gap = 0.5 * (Z[idx] + Z[idx + 1]) - mean
    ok = (share >= 0.5) & (gap < AIR * own[idx]) & (h > 0)
    new = np.clip(gap / max(h, 1e-9), LOW * F[idx], HIGH * F[idx])
    F[idx] = np.where(ok, new, F[idx])
    return P, Z, F, raised
