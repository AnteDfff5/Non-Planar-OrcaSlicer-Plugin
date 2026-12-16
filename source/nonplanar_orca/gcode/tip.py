"""The nozzle's flat tip on contoured paths.

Z contouring moves points of a top surface up or down by up to half a layer. Where the line printed just before,
beside it, is left higher (it went up, or this one went down), the flat face of the nozzle (about 1 mm across on a
Bambu nozzle, 2.5 x the bore by default) presses into that bead. Real OrcaSlicer 2.5.3, the test-kit dome with the
plugin's own contouring: on tilted layers the worst push went from 0.05 mm to 0.14 mm, on conical ones from 0.12
to 0.18 (R64).

:class:`TipMap` keeps two fine height maps of what is printed (0.1 mm cells, around the contoured parts only): as
printed, and as it would be without contouring. :func:`limit` raises each contoured point just enough that the tip
presses no further into the beads beside it than it would with no contouring at all (or :data:`ALLOW`), within the
contouring's largest shift; ``report`` only counts.
"""

from __future__ import annotations

import math

import numpy as np

#: how far the flat tip may press into a bead beside it: beads squash that much anyway
ALLOW = 0.05


class TipMap:
    """The highest material printed so far per cell, inside a box (G-code XY): as printed (``h``) and as it would
    be without contouring (``h0``)."""

    def __init__(self, x0: float, y0: float, x1: float, y1: float, trail: float, res: float = 0.1,
                 max_cells: int = 4000):
        span = max(x1 - x0, y1 - y0, res)
        self.res = max(res, span / max_cells)
        self.x0, self.y0 = x0, y0
        self.nx = int(math.ceil((x1 - x0) / self.res)) + 1
        self.ny = int(math.ceil((y1 - y0) / self.res)) + 1
        self.h = np.full((self.nx, self.ny), -np.inf, dtype=np.float32)
        self.h0 = np.full((self.nx, self.ny), -np.inf, dtype=np.float32)
        self.trail = trail
        #: the heights without contouring of the next polyline added (the rewrite sets it for a contoured move)
        self.next_z0: np.ndarray | None = None
        self._lazy: list = []
        self._tail: np.ndarray | None = None  # the last ``trail`` mm of the path being printed (n, 4)
        self._disk: dict[float, tuple[np.ndarray, np.ndarray]] = {}

    def add(self, x, y, z) -> None:
        """A printed polyline (``z`` one height or one per point), in the order printed. The last ``trail`` mm of
        a path stay out of the map until the path goes on: the nozzle's own bead just behind it is no neighbour."""
        x = np.asarray(x, dtype=float).ravel()
        z0, self.next_z0 = self.next_z0, None
        if not len(x):
            return
        z = np.broadcast_to(np.asarray(z, dtype=float), x.shape)
        z0 = z if z0 is None or np.shape(z0) != x.shape else np.asarray(z0, dtype=float)
        p = np.column_stack([x, np.asarray(y, dtype=float).ravel(), z, z0])
        t = self._tail
        if t is not None and np.hypot(*(p[0, :2] - t[-1, :2])) < 1e-3:
            p = np.vstack([t, p[1:]])  # the path goes on
        elif t is not None:
            self._lazy.append(t)
        L = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(p[:, 0]), np.diff(p[:, 1])))])
        cut = L[-1] - self.trail
        if cut <= 0:
            self._tail = p
            return
        i = int(np.searchsorted(L, cut))  # L[i - 1] < cut <= L[i]
        f = (cut - L[i - 1]) / max(L[i] - L[i - 1], 1e-12)
        q = p[i - 1] + (p[i] - p[i - 1]) * f
        self._lazy.append(np.vstack([p[:i], q]))
        self._tail = np.vstack([q, p[i:]])

    def begin(self, x: float, y: float) -> None:
        """A path starts at (x, y): unless it goes on from the last one, all of that is behind the nozzle now."""
        t = self._tail
        if t is not None and math.hypot(x - t[-1, 0], y - t[-1, 1]) >= 1e-3:
            self._lazy.append(t)
            self._tail = None

    def _flush(self) -> None:
        if not self._lazy:
            return
        lazy, self._lazy = self._lazy, []
        for p in lazy:
            if len(p) > 1:
                L = np.hypot(np.diff(p[:, 0]), np.diff(p[:, 1]))
                k = np.maximum(1, np.ceil(L / (0.5 * self.res)).astype(np.int64))
                seg = np.repeat(np.arange(len(k)), k)
                t = ((np.arange(int(k.sum())) - np.repeat(np.cumsum(k) - k, k)) / k[seg])[:, None]
                p = np.vstack([p[:-1][seg] + np.diff(p, axis=0)[seg] * t, p[-1:]])
            i = np.floor((p[:, 0] - self.x0) / self.res).astype(np.int64)
            j = np.floor((p[:, 1] - self.y0) / self.res).astype(np.int64)
            ok = (i >= 0) & (i < self.nx) & (j >= 0) & (j < self.ny)
            if ok.any():
                np.maximum.at(self.h, (i[ok], j[ok]), p[ok, 2].astype(np.float32))
                np.maximum.at(self.h0, (i[ok], j[ok]), p[ok, 3].astype(np.float32))

    def highest_near(self, x, y, r: float) -> tuple[np.ndarray, np.ndarray]:
        """The highest material within ``r`` of each point, as printed and without contouring (-inf: none)."""
        self._flush()
        if r not in self._disk:
            R = int(math.ceil(r / self.res))
            di, dj = np.mgrid[-R:R + 1, -R:R + 1]
            inside = (di * di + dj * dj) * self.res * self.res <= r * r
            self._disk[r] = (di[inside], dj[inside])
        di, dj = self._disk[r]
        i = np.floor((np.asarray(x, dtype=float) - self.x0) / self.res).astype(np.int64)
        j = np.floor((np.asarray(y, dtype=float) - self.y0) / self.res).astype(np.int64)
        I, J = i[:, None] + di[None, :], j[:, None] + dj[None, :]
        ok = (I >= 0) & (I < self.nx) & (J >= 0) & (J < self.ny)
        Ic, Jc = np.clip(I, 0, self.nx - 1), np.clip(J, 0, self.ny - 1)
        return (np.where(ok, self.h[Ic, Jc], -np.inf).max(axis=1),
                np.where(ok, self.h0[Ic, Jc], -np.inf).max(axis=1))


def floors(m: TipMap, pts, z0, r: float, step: float = 0.1) -> np.ndarray:
    """For each point of a path at heights ``z0`` (without contouring), the lowest it may go so that the flat tip
    (radius ``r``) presses no further into the beads beside the path than with no contouring anywhere, or
    :data:`ALLOW`. Checked every ``step`` mm along the path; a point takes the worst of both segments beside it,
    so the straight line between two points keeps clear too (-inf: nothing beside)."""
    pts, z0 = np.asarray(pts, dtype=float), np.asarray(z0, dtype=float)
    m.begin(float(pts[0, 0]), float(pts[0, 1]))
    L = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1]))
    k = np.maximum(1, np.ceil(L / step).astype(np.int64)) + 1  # samples per segment, both ends included
    seg = np.repeat(np.arange(len(L)), k)
    t = np.arange(int(k.sum())) - np.repeat(np.cumsum(k) - k, k)
    t = t / (k[seg] - 1)
    x = pts[seg, 0] + (pts[seg + 1, 0] - pts[seg, 0]) * t
    y = pts[seg, 1] + (pts[seg + 1, 1] - pts[seg, 1]) * t
    zs = z0[seg] + (z0[seg + 1] - z0[seg]) * t
    near, near0 = m.highest_near(x, y, r + 0.5 * m.res)  # a cell partly under the tip counts
    allowed = np.maximum(ALLOW, np.where(np.isfinite(near0), near0 - zs, 0.0))
    fl = np.where(np.isfinite(near), near - allowed, -np.inf)
    per_seg = np.full(len(L), -np.inf)
    np.maximum.at(per_seg, seg, fl)
    out = np.full(len(pts), -np.inf)
    out[:-1] = per_seg
    out[1:] = np.maximum(out[1:], per_seg)
    return out


def limit(z0, dz, floor, up) -> tuple[np.ndarray, np.ndarray]:
    """``dz`` (a contouring's shift of points at ``z0``) raised to keep each point over its ``floor``
    (:func:`floors`), at most ``up`` over ``z0``. Also how far each point was under its floor (0 where it wasn't)."""
    z0, dz, floor, up = (np.asarray(a, dtype=float) for a in (z0, dz, floor, up))
    over = np.maximum(floor - (z0 + dz), 0.0)
    raised = np.minimum(z0 + dz + over, np.maximum(z0 + up, z0 + dz))  # never past the largest shift
    return raised - z0, over
