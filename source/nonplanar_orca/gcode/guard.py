"""The last check on the rewritten G-code: no travel goes into printed plastic.

The rewrite plans every travel from what it knows; this replays the finished
file over a height map of everything printed so far and mends any move without
plastic that would go into it:

* a travel whose path dips under printed plastic goes up first (over the
  highest plastic on the way, plus the travel lift), across, then down;
* a straight-down move into plastic where the nozzle is waits until the next
  travel has taken the nozzle away, and happens at the travel's end.

The owner's A1 crashed into the part (a step down and a fast travel through
8 mm of plastic) because of a planning slip; this makes such a slip harmless.
"""

from __future__ import annotations

import math
import re

import numpy as np

_W = re.compile(r"([XYZEF])\s*([-+]?(?:\d+\.?\d*|\.\d+))")
_HOMING = re.compile(r"G(28|29|39|380)\b")  # the printer moves the nozzle itself
_MOVES = frozenset(("G0", "G1", "G2", "G3"))
TOL = 0.2  # mm a travel may pass "into" the map (beads overlap, cells span a slope)
#: around the nozzle (the cells beside the one under its centre, 0.2-0.3 mm away) a straight step down may
#: be this much under printed plastic: on a tilted layer the bead just printed uphill is that much higher
TIP_TOL = 0.5
PLATE_CLEAR = 0.15  # mm: a travel lower than this would drag the nozzle on the plate (the first layer is 0.2 up)
PLATE_SHARE = 0.75  # ... or lower than this share of a thinner first layer (0.1 mm on a 0.2 mm nozzle)
PLATE_LIFT = 0.6  # mm: how high such a travel goes instead
#: travels sampled at up to this many points are checked in plain Python
_SHORT = 80


def _fmt(v: float) -> str:
    s = f"{v:.3f}".rstrip("0").rstrip(".")
    return s if s not in ("", "-0") else "0"


class _Map:
    def __init__(self, res: float = 0.2, lo: float = -60.0, hi: float = 400.0):
        self.res, self.lo = res, lo
        self.n = int(math.ceil((hi - lo) / res))
        self._h = np.full((self.n, self.n), -np.inf, dtype=np.float32)
        self._segs: list[tuple] = []  # printed moves not drawn in yet (drawn in one batch on the next look)

    @property
    def h(self) -> np.ndarray:
        if self._segs:
            self._flush()
        return self._h

    def _flush(self) -> None:
        a = np.asarray(self._segs, dtype=float)
        self._segs = []
        x0, y0, z0, x1, y1, z1 = a.T
        k = np.maximum(2, (np.hypot(x1 - x0, y1 - y0) / (0.5 * self.res)).astype(np.int64) + 1)
        seg = np.repeat(np.arange(len(a)), k)
        first = np.cumsum(k) - k
        t = (np.arange(int(k.sum())) - first[seg]) / (k[seg] - 1)
        xs = x0[seg] + (x1 - x0)[seg] * t
        ys = y0[seg] + (y1 - y0)[seg] * t
        zs = z0[seg] + (z1 - z0)[seg] * t
        ix, iy = self._idx(xs, ys)
        np.maximum.at(self._h, (ix, iy), zs.astype(np.float32))

    def _idx(self, x, y):
        top = self.n - 1  # np.minimum / np.maximum: np.clip's numbers, quicker
        ix = np.minimum(np.maximum(np.floor((np.asarray(x) - self.lo) / self.res).astype(np.int64), 0), top)
        iy = np.minimum(np.maximum(np.floor((np.asarray(y) - self.lo) / self.res).astype(np.int64), 0), top)
        return ix, iy

    def path(self, x0, y0, z0, x1, y1, z1):
        L = math.hypot(x1 - x0, y1 - y0)
        k = max(2, int(L / (0.25 * self.res)) + 1)
        t = np.linspace(0.0, 1.0, k)
        return x0 + (x1 - x0) * t, y0 + (y1 - y0) * t, z0 + (z1 - z0) * t

    def add(self, x0, y0, z0, x1, y1, z1):
        self._segs.append((x0, y0, z0, x1, y1, z1))

    def worst(self, x0, y0, z0, x1, y1, z1) -> tuple[float, float]:
        """(how far the path dips under plastic at worst, the highest plastic on it)."""
        k = max(2, int(math.hypot(x1 - x0, y1 - y0) / (0.25 * self.res)) + 1)
        if k <= _SHORT:
            return self._worst_short(x0, y0, z0, x1, y1, z1, k)
        xs, ys, zs = self.path(x0, y0, z0, x1, y1, z1)
        ix, iy = self._idx(xs, ys)
        h = self.h[ix, iy]
        if not np.isfinite(h).any():
            return -math.inf, -math.inf
        return float(np.max(h - zs)), float(np.max(h))

    def _worst_short(self, x0, y0, z0, x1, y1, z1, k: int) -> tuple[float, float]:
        """:meth:`worst` in plain Python for a short path: the same samples and cells (np.linspace(0, 1, k): i times
        its step, the last exactly 1), without numpy's cost per call."""
        item, lo, res, top_i = self.h.item, self.lo, self.res, self.n - 1
        dx, dy, dz, step = x1 - x0, y1 - y0, z1 - z0, 1.0 / (k - 1)
        dip = top = -math.inf
        found = False
        for i in range(k):
            t = 1.0 if i == k - 1 else i * step
            ix = math.floor((x0 + dx * t - lo) / res)
            iy = math.floor((y0 + dy * t - lo) / res)
            v = item(0 if ix < 0 else (top_i if ix > top_i else ix), 0 if iy < 0 else (top_i if iy > top_i else iy))
            if v == -math.inf:
                continue
            found = True
            d = v - (z0 + dz * t)
            if d > dip:
                dip = d
            if v > top:
                top = v
        return (dip, top) if found else (-math.inf, -math.inf)

    def _cell(self, x: float, y: float) -> tuple[int, int]:
        """:meth:`_idx` of one point, in plain Python."""
        top = self.n - 1
        return (min(max(math.floor((x - self.lo) / self.res), 0), top),
                min(max(math.floor((y - self.lo) / self.res), 0), top))

    def at(self, x, y) -> float:
        ix, iy = self._cell(x, y)
        return float(self.h[ix, iy])

    def under_tip(self, x, y) -> float:
        """The highest plastic beside the cell under the nozzle's centre, under its flat tip (about 0.3 mm)."""
        ix, iy = self._cell(x, y)
        return float(self.h[max(ix - 1, 0):ix + 2, max(iy - 1, 0):iy + 2].max())


def _first_layer_z(lines: list[str], start_at: int) -> float | None:
    """The height of the first plastic laid down from ``start_at`` on: the first layer's."""
    z, absolute = None, True
    for ln in lines[start_at:]:
        code = ln.split(";", 1)[0].strip()
        if not code:
            continue
        head = code.split(None, 1)[0].upper()
        if head in ("G90", "G91"):
            absolute = head == "G90"
        elif head in ("G0", "G1") and absolute:
            w = dict(_W.findall(code[2:]))
            if "Z" in w:
                z = float(w["Z"])
            if z is not None and float(w.get("E", 0.0)) > 0 and ("X" in w or "Y" in w):
                return z
    return None


def guard(lines: list[str], travel_lift: float, z_feed: str, start_at: int = 0) -> tuple[list[str], int]:
    """``lines`` with travels into printed plastic mended; how many were."""
    hm = _Map()
    first = _first_layer_z(lines, start_at)
    plate = PLATE_CLEAR if first is None or first <= 0 else min(PLATE_CLEAR, PLATE_SHARE * first)
    out: list[str] = []
    x = y = z = 0.0
    absolute, fixes = True, 0
    pending_z: float | None = None  # a step down held back until the nozzle has moved away
    cond, held = 0, None  # inside a block the printer may skip (M622 J.. / M623): no held step down in it
    for i, ln in enumerate(lines):
        code = ln.split(";", 1)[0].strip()
        if not code:
            out.append(ln)
            continue
        head = code.split(None, 1)[0].upper()
        if head == "M622" and re.match(r"M622\s+J", code, re.I):
            if cond == 0:
                held, pending_z = pending_z, None
            cond += 1
        elif head == "M623" and cond:
            cond -= 1
            if cond == 0:
                pending_z, held = held, None
        if head not in _MOVES:
            if head in ("G90", "G91"):
                absolute = head == "G90"
            elif head == "G92":
                w = {k: float(v) for k, v in _W.findall(code[3:])}
                x, y, z = w.get("X", x), w.get("Y", y), w.get("Z", z)
            elif _HOMING.match(head) and "." not in head:  # G39.3 & co. check the nozzle where it is
                z = 0.0  # the printer moved the nozzle itself (Bambu's clumping check presses it onto the plate)
            out.append(ln)
            continue
        w = {k: float(v) for k, v in _W.findall(code[2:])}
        if absolute:
            nx, ny, nz = w.get("X", x), w.get("Y", y), w.get("Z", z)
        else:
            nx, ny, nz = x + w.get("X", 0.0), y + w.get("Y", 0.0), z + w.get("Z", 0.0)
        xy = abs(nx - x) > 1e-9 or abs(ny - y) > 1e-9
        e = w.get("E", 0.0)
        if i < start_at or not absolute or head in ("G2", "G3"):
            if pending_z is not None and xy:
                out.append(f"G1 Z{_fmt(pending_z)} {z_feed} ; non-planar: check: held-back step down")
                pending_z = None
            out.append(ln)
            x, y, z = nx, ny, nz
            continue
        if e > 0 and xy:  # plastic: the held-back step down happens first, then it is laid down
            if pending_z is not None:
                out.append(f"G1 Z{_fmt(pending_z)} {z_feed} ; non-planar: check: step down")
                z = pending_z
                nz = w.get("Z", z)  # (the line prints at that height)
                pending_z = None
            out.append(ln)
            hm.add(x, y, z, nx, ny, nz)
            x, y, z = nx, ny, nz
            continue
        if not xy:
            if nz < z - 1e-9 and e <= 0 and (hm.at(x, y) - nz > TOL or hm.under_tip(x, y) - nz > TIP_TOL):
                # straight down into plastic here: wait for the travel that takes the nozzle away
                pending_z = nz
                fixes += 1
                out.append("; non-planar: check: step down held back (plastic under the nozzle) " + code)
                continue
            if pending_z is not None and "Z" in w:
                pending_z = None  # a new height for here replaces it
            out.append(ln)
            x, y, z = nx, ny, nz
            continue
        # a travel or a wipe
        zt = pending_z if pending_z is not None and "Z" not in w else nz
        z_from = z
        dip, top = hm.worst(x, y, z_from, nx, ny, zt)
        if dip > TOL or (e <= 0 and min(z_from, zt) < plate):  # into plastic, or along the plate itself
            safe = max(z_from, zt, top + travel_lift, PLATE_LIFT)
            fixes += 1
            if safe > z_from + 1e-9:
                out.append(f"G1 Z{_fmt(safe)} {z_feed} ; non-planar: check: over the plastic on the way")
            mv = re.sub(r"\s*Z\s*[-+]?(?:\d+\.?\d*|\.\d+)", "", code)
            out.append(mv + " ; non-planar: check: travel lifted")
            if zt < safe - 1e-9:
                out.append(f"G1 Z{_fmt(zt)} {z_feed} ; non-planar: check: back down")
            pending_z = None
            x, y, z = nx, ny, zt
            continue
        if pending_z is not None and "Z" not in w:  # the held-back step down, at the travel's end
            out.append(ln)
            out.append(f"G1 Z{_fmt(pending_z)} {z_feed} ; non-planar: check: step down here")
            x, y, z = nx, ny, pending_z
            pending_z = None
            continue
        pending_z = None
        out.append(ln)
        x, y, z = nx, ny, nz
    if pending_z is not None:
        out.append(f"G1 Z{_fmt(pending_z)} {z_feed} ; non-planar: check: held-back step down")
    return out, fixes
