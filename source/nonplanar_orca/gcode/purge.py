"""By group on printers that change filament at the prime tower: toolchangers, which prime the new filament there
(Snapmaker U1, Prusa XL), and printers with one nozzle for all filaments, which also ram and unload the old one there.

Orca's tower grows with every layer of the plate; printed group by group there are only a few changes. This one stands
where Orca's stood. A toolchanger's change prints a solid square on it, holding what Orca primed there; one nozzle's
change is Orca's own, moved onto the layer that is next. Where the parts beside it grow past the head's reach first, it
is raised with sparse layers (groupplan.Purge says when).
"""

from __future__ import annotations

import math

import numpy as np

from ..groupplan import Purge

FILAMENT = math.pi * 1.75**2 / 4.0
#: the first layer is this much wider on each side, to hold on the bed
FOOT = 3.0
#: mm between the lines of a layer that only raises it
SPARSE = 4.0


class Spot:
    """The little tower: its place, its layers as lines, what is printed of it."""

    def __init__(self, box: tuple, prime: float, epm: float, height: float, first: float, feeds: tuple, own: bool = False):
        """``box``: where Orca's tower stood (x0, y0, x1, y1); ``prime``: mm of filament a change primes; ``epm``: mm of
        filament per mm of Orca's lines there; ``feeds``: (the first lines', the fastest) mm/min; ``own``: a change
        brings its own lines, as large as ``box``."""
        self.own = own
        self.height, self.first, self.feeds = height, first, feeds
        self.width = epm * FILAMENT / height + height * (1.0 - math.pi / 4.0)
        self.space = self.width - height * (1.0 - math.pi / 4.0)  # solid: line beside line
        if own:
            self.each, self.box, self.done = 1, box, 0
            return
        bw, bd = max(box[2] - box[0] - 1.0, 6.0), max(box[3] - box[1] - 1.0, 6.0)
        area = prime * FILAMENT / height
        w = min(math.sqrt(area), bw)
        d = min(area / w, bd)
        w = min(max(area / d, 6.0), bw)
        self.each = max(int(math.ceil(area / (w * d) - 0.05)), 1)  # layers a change prints
        cx, cy = (box[0] + box[2]) / 2, (box[1] + box[3]) / 2
        self.box = (cx - w / 2, cy - d / 2, cx + w / 2, cy + d / 2)
        self.done = 0  # layers printed

    def foot(self) -> tuple:
        x0, y0, x1, y1 = self.box
        return x0 - FOOT, y0 - FOOT, x1 + FOOT, y1 + FOOT

    def purge(self, grid) -> Purge:
        """The same for the planner."""
        x0, y0, x1, y1 = self.foot()
        i0, j0 = grid.cell_of(x0, y0)
        i1, j1 = grid.cell_of(x1, y1)
        jj, ii = np.mgrid[int(j0):int(j1) + 1, int(i0):int(i1) + 1]
        return Purge((jj * grid.nx + ii).ravel(), self.height, self.first, each=self.each, foot=int(self.own))

    def z(self, n: int) -> float:
        return self.first + (n - 1) * self.height

    def epm(self, n: int) -> float:
        h = self.first if n == 1 else self.height
        return h * (self.width - h * (1.0 - math.pi / 4.0)) / FILAMENT

    def path(self, n: int, solid: bool, box: tuple | None = None) -> list:
        """Layer ``n`` (from 1) as one line: round the outside, then to and fro inside."""
        x0, y0, x1, y1 = box or (self.foot() if n == 1 else self.box)
        solid = solid or n == 1
        r = 0.0 if self.own else self.width / 2  # (a change's own lines run along the edge of ``box``)
        pts: list = []
        for k in range(1 if solid else 2):
            q = r + k * self.space
            pts += [(x0 + q, y0 + q), (x1 - q, y0 + q), (x1 - q, y1 - q), (x0 + q, y1 - q), (x0 + q, y0 + q)]
        q = r + (1 if solid else 2) * self.space
        a, b, lo, hi = x0 + q, x1 - q, y0 + q, y1 - q
        if n % 2 == 0:
            a, b, lo, hi = lo, hi, a, b
        rows = max(int(math.ceil((hi - lo) / (self.space if solid else SPARSE))), 1)
        zig = []
        for k in range(rows + 1):
            t = lo + (hi - lo) * k / rows
            zig += [(a, t), (b, t)] if k % 2 == 0 else [(b, t), (a, t)]
        pts += zig if n % 2 else [(y, x) for x, y in zig]
        out = [pts[0]]
        for p in pts[1:]:
            if math.dist(p, out[-1]) > 1e-3:
                out.append(p)
        return out


def spot_of(f, blocks: list, height: float, one_nozzle: bool = False) -> Spot | None:
    """The spot for this file: where Orca's tower stands, as much filament as it primes there at a change, its lines."""
    mv, ks = f.mv, np.array(f.tower, dtype=np.int64)
    if not len(ks):
        return None
    z = mv.end[ks, 2]
    up = ks[z > z.min() + 0.5 * height]  # (the first layer has a brim)
    use = up if len(up) else ks
    P = np.concatenate([mv.start[use, :2], mv.end[use, :2]])
    z0 = float(z.min())
    if one_nozzle:
        regular = [b for b in blocks if b.box and b.z > z0 + 0.5 * height] or [b for b in blocks if b.box]
        if not regular:
            return None
        big = max(regular, key=lambda b: b.box[3] - b.box[1])
        w = max(b.box[2] - b.box[0] for b in regular)
        P = np.array([[big.box[0], big.box[1]], [big.box[0] + w, big.box[3]]])
    long = mv.arc[use] == 0
    d = np.hypot(*(mv.end[use, :2] - mv.start[use, :2]).T)
    long &= d > 3.0
    epm = float(np.median(mv.de[use][long] / d[long])) if long.any() else 0.038
    prime = max((b.prime for b in blocks), default=0.0) or 45.0 / FILAMENT
    # Orca speeds up along the first lines: a filament that has just been pushed in
    fast = float(np.quantile(f.feeds[use], 0.8)) or 2400.0
    return Spot((*P.min(axis=0).tolist(), *P.max(axis=0).tolist()), prime, epm, height, z0, (min(1800.0, fast), fast), one_nozzle)
