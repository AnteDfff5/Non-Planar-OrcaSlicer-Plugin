"""By group: how far each group can print while the head and the gantry clear the others, and travels round them.

Works on two pictures of a group: the material it has laid so far, and the lowest spot the nozzle still has to reach
in each cell. ``cells`` are (cell index, height, layer) triples, from the G-code's lines or from a mesh. Nothing here
knows about G-code or Orca; the settings page asks the same planner about the parts on the plate.
"""

from __future__ import annotations

import heapq
import math
from dataclasses import dataclass, field

import numpy as np

from .geometry.raster import Grid, binary_dilate, max_filter_1d
from .head import HeadBox, HeadEnvelope, head_from_clearance

#: mm kept free above a finished part under every piece of the head: curled corners, a bed that isn't level
MARGIN = 0.5
#: mm the head may be inside a part beside it before that is said (when no order avoids it)
SCRAPE = 0.1
#: mm round the tip's middle where nothing may stand higher than it: its flat end and half a line. Supports and brims of
#: two groups can share a strip of the bed
TIP = 0.75
#: mm kept free beside the nozzle where it travels along a finished part (its flat tip, a blob, half a line)
BESIDE = 2.0


def head_for_groups(clearance: dict | None, rod_height: float = 0.0, rod_reach: float = 0.0,
                    radius: float = 0.0, nozzle_height: float = 0.0) -> HeadEnvelope:
    """The head as measured on the Print head tab, with the gantry as Orca's printer profile knows it (its lower edge
    and how far it reaches from the nozzle) where that asks for more room. Without a measured head: Orca's clearance
    radius, all of it as low as the nozzle is long."""
    head = head_from_clearance(clearance)
    if head is None:
        r, h = radius or 60.0, nozzle_height or 4.0
        head = HeadEnvelope("orca", "Orca's extruder clearance", [HeadBox("head", (-r, -r, h), (r, r, h + 100.0), block=True)],
                            allowance_radius=3.0, allowance_height=1.0, margin=0.0, lateral_margin=0.0)
    if rod_height > 0:
        reach = max(rod_reach, 15.0)
        head.boxes.append(HeadBox("gantry", (-1.0, -reach, rod_height), (1.0, reach, rod_height + 50.0), infinite_x=True))
    return head


class _Windows:
    """The highest of ``A`` in windows of 2^m x 2^n cells, wherever they start: any other window is four of these, so
    the many boxes of a head share the work."""

    def __init__(self, A: np.ndarray):
        self.shape = A.shape
        self.known = {(0, 0): A}  # (m, n): starts from 2^m - 1 cells before the first row on, and 2^n - 1 before the first column

    def of(self, m: int, n: int) -> np.ndarray:
        got = self.known.get((m, n))
        if got is None:
            half = self.of(m, n - 1) if n else self.of(m - 1, n)
            step = 1 << ((n if n else m) - 1)
            size = (half.shape[0], half.shape[1] + step) if n else (half.shape[0] + step, half.shape[1])
            got = np.full(size, -np.inf)
            if n:
                got[:, step:] = half
                np.maximum(got[:, :-step], half, out=got[:, :-step])
            else:
                got[step:] = half
                np.maximum(got[:-step], half, out=got[:-step])
            self.known[m, n] = got
        return got

    def raise_to(self, out: np.ndarray, j0: int, i0: int, ilo: int, ihi: int, jlo: int, jhi: int, under: float) -> None:
        """``out[j, i]`` up to the highest of A in [j + jlo .. j + jhi, i + ilo .. i + ihi], less ``under``; A's first cell is
        ``out``'s (j0, i0)."""
        m, n = (jhi - jlo + 1).bit_length() - 1, (ihi - ilo + 1).bit_length() - 1
        table = self.of(m, n) - under
        for j in {j0 - jlo, j0 - jhi + (1 << m) - 1}:  # the window from its first row on, and up to its last
            for i in {i0 - ilo, i0 - ihi + (1 << n) - 1}:
                a, b = j - (1 << m) + 1, i - (1 << n) + 1  # where the table's first cell goes
                a0, b0 = max(a, 0), max(b, 0)
                a1, b1 = min(a + table.shape[0], out.shape[0]), min(b + table.shape[1], out.shape[1])
                if a1 > a0 and b1 > b0:
                    to = out[a0:a1, b0:b1]
                    np.maximum(to, table[a0 - a:a1 - a, b0 - b:b1 - b], out=to)


class Clearance:
    """Which heights go together: material here, the nozzle's tip there."""

    def __init__(self, head: HeadEnvelope, grid: Grid):
        self.grid = grid
        res = grid.res
        side = res + 0.3  # both ends lie anywhere in their cells; a line is 0.25 mm wider than its middle
        r = math.ceil(TIP / res)
        found: dict = {(-r, r, -r, r, False, False): (0.0, "head")}
        for b in head.boxes:
            near = max(math.hypot(x, y) for x in (b.min[0], b.max[0]) for y in (b.min[1], b.max[1])) <= 3.0
            under = max(b.min[2] - MARGIN, 0.6 if near else 0.0)  # the nozzle's own tip rides beside a bead
            key = (math.floor((b.min[0] - side) / res), math.ceil((b.max[0] + side) / res),
                   math.floor((b.min[1] - side) / res), math.ceil((b.max[1] + side) / res), b.infinite_x, b.infinite_y)
            if key not in found or under < found[key][0]:
                found[key] = (under, "gantry" if b.infinite_x or b.infinite_y else "head")
        self.boxes = [(k, *v) for k, v in sorted(found.items(), key=lambda kv: kv[1][0])]

    def _spread(self, A: np.ndarray, sign: int) -> tuple[np.ndarray, np.ndarray]:
        """max over the boxes of [A within the box's footprint - its underside], and whether the gantry asks for it.
        ``sign`` 1: A is material, seen from the tip; -1: A is (minus) the tip's height, seen from the material."""
        out = np.full(A.shape, -np.inf)
        rod = np.zeros(A.shape, dtype=bool)
        there = np.isfinite(A)
        if not there.any():
            return out, rod
        rows, cols = np.nonzero(there.any(axis=1))[0], np.nonzero(there.any(axis=0))[0]
        j0, i0 = int(rows[0]), int(cols[0])
        wide = _Windows(A[j0:rows[-1] + 1, i0:cols[-1] + 1])
        beam = False  # the gantry had its say: a part of the head that asks for more takes a cell back from it
        for (ilo, ihi, jlo, jhi, inf_x, inf_y), under, what in self.boxes:
            if sign < 0:
                ilo, ihi, jlo, jhi = -ihi, -ilo, -jhi, -jlo
            if not (inf_x or inf_y):
                before = out.copy() if beam else None
                wide.raise_to(out, j0, i0, ilo, ihi, jlo, jhi, under)
                if beam:
                    rod[out > before] = False
                continue
            if inf_x and inf_y:
                v = np.full(A.shape, A.max())
            elif inf_x:
                v = np.broadcast_to(max_filter_1d(A.max(axis=1), jlo, jhi, axis=0)[:, None], A.shape)
            else:
                v = np.broadcast_to(max_filter_1d(A.max(axis=0), ilo, ihi, axis=0)[None, :], A.shape)
            v = v - under
            more = v > out
            out[more] = v[more]
            rod[more] = what == "gantry"
            beam = beam or what == "gantry"
        return out, rod

    def lowest_tip(self, M: np.ndarray) -> np.ndarray:
        """The lowest the nozzle's tip can be over each cell with material ``M`` (-inf: none) on the bed."""
        return self._spread(M, 1)[0]

    def highest_material(self, T: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """How high material may stand in each cell while the tip still has to go down to ``T`` (+inf: nowhere), and
        whether it is the gantry that sets it."""
        v, rod = self._spread(-T, -1)
        return -v, rod


@dataclass
class Body:
    """One group's cells, sorted by layer. ``zs``: each layer's height, for the messages."""

    cell: np.ndarray
    z: np.ndarray
    first: np.ndarray  # (layers + 1) where each layer starts in ``cell``
    zs: list
    done: int = 0  # layers printed

    @staticmethod
    def of(cell, z, layer, zs) -> "Body":
        """``layer`` counts from 0 within the group; the highest of one layer's points stands for its cell."""
        cell, z, layer = np.asarray(cell, dtype=np.int64), np.asarray(z, dtype=float), np.asarray(layer, dtype=np.int64)
        order = np.lexsort((-z, cell, layer))
        cell, z, layer = cell[order], z[order], layer[order]
        keep = np.ones(len(cell), dtype=bool)
        keep[1:] = (cell[1:] != cell[:-1]) | (layer[1:] != layer[:-1])
        cell, z, layer = cell[keep], z[keep], layer[keep]
        return Body(cell, z, np.searchsorted(layer, np.arange(len(zs) + 1)), list(zs))

    @property
    def layers(self) -> int:
        return len(self.zs)

    @property
    def finished(self) -> bool:
        return self.done >= self.layers

    def material(self, grid: Grid, k: int | None = None) -> np.ndarray:
        n = self.first[self.done if k is None else k]
        H = np.full(grid.nx * grid.ny, -np.inf)
        np.maximum.at(H, self.cell[:n], self.z[:n])
        return H.reshape(grid.shape)

    def to_reach(self, grid: Grid) -> np.ndarray:
        """The lowest point still to print in each cell (+inf: none)."""
        n = self.first[self.done]
        T = np.full(grid.nx * grid.ny, np.inf)
        np.minimum.at(T, self.cell[n:], self.z[n:])
        return T.reshape(grid.shape)

    def upto(self, limit: np.ndarray) -> tuple[int, int]:
        """(how many layers can be printed in all without standing higher than ``limit`` anywhere, the cell that
        stops the next one; -1: none)."""
        n = self.first[self.done]
        bad = np.nonzero(self.z[n:] > limit.reshape(-1)[self.cell[n:]] + 1e-6)[0]
        if not len(bad):
            return self.layers, -1
        return int(np.searchsorted(self.first, n + bad[0], side="right")) - 1, int(self.cell[n + bad[0]])


@dataclass
class Run:
    """Layers ``a`` up to (not including) ``b`` of one body, in one go. ``group`` PURGE: the purge spot raised."""

    group: int
    a: int
    b: int


#: Run.group and the stops' second body where it is the purge spot
PURGE = -1


@dataclass
class Purge:
    """Where a printer without a chute primes a filament after a change: a small tower on the bed, one layer higher
    with every change, and raised on its own where the parts beside it grow past the head's reach."""

    cell: np.ndarray  # what it covers
    height: float  # a layer
    first: float  # its first layer
    each: int = 1  # layers a change prints
    foot: int = 0  # layers under the first change
    done: int = 0  # layers printed

    def z(self, n: int) -> float:
        return 0.0 if n <= 0 else self.first + (n - 1) * self.height

    def count(self, z: float) -> int:
        """How many layers fit under a height."""
        return 0 if z < self.first - 1e-6 else 1 + int((z - self.first) / self.height + 1e-6)

    def material(self, grid: Grid, k: int | None = None) -> np.ndarray:
        H = np.full(grid.nx * grid.ny, -np.inf)
        k = self.done if k is None else k
        if k > 0:
            H[self.cell] = self.z(k)
        return H.reshape(grid.shape)

    def to_reach(self, grid: Grid) -> np.ndarray:
        T = np.full(grid.nx * grid.ny, np.inf)
        T[self.cell] = self.z(self.done + 1)  # (the next change's first layer)
        return T.reshape(grid.shape)


@dataclass
class Plan:
    runs: list = field(default_factory=list)
    #: (body that had to stop, body it stopped for, its height there, the gantry's doing)
    stops: list = field(default_factory=list)
    #: (body, the body in its way, mm) of the worst layer that no order lets the head clear: a layer far lower than
    #: what is printed beside it already (a curved top shell, a steep tilted layer), as in Orca's own order
    blocked: tuple | None = None
    #: each body's group: the colours of one group are bodies of their own
    family: list = field(default_factory=list)
    #: the purge spot would stand in the way of parts beside it: too many changes for how high they are
    purge_high: bool = False
    #: how many of the runs, from the first on, are everyone's first layer, printed before the turns begin
    firsts: int = 0

    @property
    def turns(self) -> list:
        """The groups as they take their turns: [(group, its runs in a row)]."""
        out: list = []
        for r in self.runs[self.firsts:]:
            g = self.family[r.group] if r.group != PURGE else out[-1][0] if out else -1
            if out and out[-1][0] == g:
                out[-1][1].append(r)
            else:
                out.append((g, [r]))
        return out

    @property
    def whole(self) -> bool:
        """Every group in one go."""
        t = self.turns
        return len({g for g, _r in t}) == len(t)

    def changes(self, tools: list, loaded: int | None = None) -> int:
        """Filament changes between the runs."""
        seq = [tools[r.group] for r in self.runs if r.group != PURGE]
        seq = seq if loaded is None else [loaded, *seq]
        return sum(a != b for a, b in zip(seq, seq[1:]))


class Memo:
    """What plans of the same bodies in other orders share: who limits whom, at which layers."""

    def __init__(self, keep: int = 64):
        self.limits: dict = {}
        self.reach: dict = {}
        self.keep = keep


def plan(bodies: list, clear: Clearance, grid: Grid, tools: list | None = None, family: list | None = None,
         loaded: int | None = None, purge: Purge | None = None, memo: Memo | None = None, firsts: bool = False) -> Plan:
    """The order to print the bodies in: each as far as the others can still be reached past it, the first group first.
    ``firsts``: the first layer of every body before that, in the same order.

    A body that would stand in the way of another stops below that height, and goes on when the other has caught
    up. ``family``: the group of each body; a group's bodies (its colours) pass the turn among themselves until none
    of them can go on, the ``loaded`` filament first. When no body can go further than the next layer, the lowest
    prints one layer, as Orca's own order does. ``purge``: the spot every change of filament has to get to."""
    fam = list(family) if family is not None else list(range(len(bodies)))
    out = Plan(family=fam)
    memo = memo or Memo(len(bodies) + 2)

    def limit_of(o: int):
        what = purge if o == PURGE else bodies[o]
        key = (o, what.done)
        if key not in memo.limits:
            while len(memo.limits) >= memo.keep:
                memo.limits.pop(next(iter(memo.limits)))
            memo.limits[key] = clear.highest_material(what.to_reach(grid))
        return memo.limits[key]

    def upto(i: int, o: int) -> tuple:
        """(how many layers of body i the head allows with body o as it is; whether the gantry stops the next one)."""
        key = (i, bodies[i].done, o, (purge if o == PURGE else bodies[o]).done)
        if key not in memo.reach:
            lim, rod = limit_of(o)
            q, cell = bodies[i].upto(lim)
            memo.reach[key] = (q, cell >= 0 and bool(rod.reshape(-1)[cell]))
        return memo.reach[key]

    def reach(i: int, left: list, spot: bool = True) -> tuple:
        k, stop = bodies[i].layers, None
        for o in left:
            if o != i:
                q, rod = upto(i, o)
                if q < k:
                    k, stop = q, (o, rod)
        if spot and purge is not None and any(tools[o] != tools[i] for o in left):
            q, rod = upto(i, PURGE)
            if q < k:
                k, stop = q, (PURGE, rod)
        return k, stop

    def room(left: list) -> int:
        """How many layers high the purge spot may stand while these still have to be printed."""
        low = min((float(limit_of(o)[0].reshape(-1)[purge.cell].min()) for o in left), default=np.inf)
        return purge.count(min(low, 1e4))

    def go_on(i: int, k: int, stop, merge: bool) -> None:
        """Body i prints up to layer k (one layer at least); ``stop``: who holds it there."""
        nonlocal now
        b = bodies[i]
        if k <= b.done:
            if stop[0] == PURGE:
                out.purge_high = True
            n0, n1 = b.first[b.done], b.first[b.done + 1]
            deep = float((b.z[n0:n1] - limit_of(stop[0])[0].reshape(-1)[b.cell[n0:n1]]).max()) - MARGIN
            if stop[0] != PURGE and deep > SCRAPE and (out.blocked is None or deep > out.blocked[2]):
                out.blocked = (i, stop[0], deep)  # (flat layers stay within the margin)
        if purge is not None and now is not None and tools[i] != now:
            purge.done += purge.each + (0 if purge.done else purge.foot)
            out.purge_high = out.purge_high or purge.done > room([o for o, q in enumerate(bodies) if not q.finished])
        k = max(k, b.done + 1)
        if merge and out.runs and out.runs[-1].group == i:
            out.runs[-1].b = k
        else:
            out.runs.append(Run(i, b.done, k))
        b.done = k
        now = tools[i] if tools is not None else None

    last, now = -1, loaded
    for b in (*bodies, *([purge] if purge is not None else [])):
        b.done = 0
    todo = list(range(len(bodies))) if firsts else []
    while todo:  # group by group; within a group the filament that is in goes first
        i = min(todo, key=lambda i: (fam[i], tools is not None and now is not None and tools[i] != now, i))
        todo.remove(i)
        k, stop = reach(i, [o for o, b in enumerate(bodies) if not b.finished])
        go_on(i, min(k, 1), stop, False)
        out.firsts += 1
    start = 1 if firsts else 0  # layers everyone has before the turns begin
    while True:
        left = [i for i, b in enumerate(bodies) if not b.finished]
        if not left:
            break
        can = {i: reach(i, left) for i in left}

        def rank(i):
            b = bodies[i]
            other = tools is not None and now is not None and tools[i] != now
            # who is lowest goes next (nothing printed yet: all the same, supports can run a layer ahead, R157), so
            # nobody has to wait for a body far below; then the loaded filament, among
            # groups that have begun; then the order asked for; then the loaded filament within a group
            begun = any(q.done > start for q, f in zip(bodies, fam) if f == fam[i])
            return can[i][0] <= b.done, round(b.zs[b.done] if b.done > start else 0.0, 1), other and begun, fam[i], other, i

        own = [i for i in left if last >= 0 and fam[i] == fam[last]]
        go = [i for i in own if can[i][0] > bodies[i].done]
        if not go and purge is not None:
            # the purge spot is what stops them: raised (with the filament that is in), they go on
            held = [i for i in own or left if can[i][1] and can[i][1][0] == PURGE and reach(i, left, spot=False)[0] > bodies[i].done]
            if held:
                top = max(b.zs[b.done - 1] for b in (bodies[i] for i in held) if b.done) if any(bodies[i].done for i in held) else 0.0
                n = min(purge.count(top), room(left))
                if n > purge.done:
                    out.runs.append(Run(PURGE, purge.done, n))
                    purge.done = n
                    continue
        if go:
            i = min(go, key=rank)
        else:
            i = min((i for i in left if i != last or can[i][0] > bodies[i].done or len(left) == 1), key=rank)
        k, stop = can[i]
        go_on(i, k, stop, len(out.runs) > out.firsts)
        last, b = i, bodies[i]
        k = b.done
        if stop is not None and stop[0] != PURGE and k < b.layers:
            out.stops.append((i, stop[0], float(b.zs[k - 1]), stop[1]))
    if out.firsts == len(out.runs):  # nothing is higher than that
        out.firsts = 0
    return out


class Router:
    """Travels round what the other groups have printed: never over it, never where the head would touch it."""

    def __init__(self, grid: Grid, clear: Clearance):
        self.grid, self.clear = grid, clear
        self.low = np.full(grid.shape, -np.inf)
        self.others = self.low
        self.over = np.zeros(grid.shape, dtype=bool)
        self.top = -np.inf
        self.known: dict = {}  # (from, to) -> the corners of the way round found last
        self.passed_over = 0
        self.went_round = 0

    def set(self, others: np.ndarray) -> None:
        """``others``: the material of the groups that are not being printed now."""
        self.others = others
        there = np.isfinite(others)
        self.top = float(others[there].max()) if there.any() else -np.inf
        self.low = self.clear.lowest_tip(others)
        self.over = binary_dilate(there, int(math.ceil(BESIDE / self.grid.res))) if there.any() else there
        self.known.clear()

    def _cells_on(self, a, b) -> tuple[np.ndarray, np.ndarray]:
        n = max(int(math.ceil(math.hypot(b[0] - a[0], b[1] - a[1]) / (0.5 * self.grid.res))), 1)
        t = np.linspace(0.0, 1.0, n + 1)
        return self.grid.cell_of(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1]))

    def _free(self, z: float, ends) -> np.ndarray:
        """Cells the tip may cross at height ``z``; right beside the two ends only the head counts."""
        over = self.over
        if any(over[self._at(p)] for p in ends):
            over = over.copy()
            for p in ends:
                j, i = self._at(p)
                r = int(math.ceil(2.0 * BESIDE / self.grid.res))
                over[max(j - r, 0):j + r + 1, max(i - r, 0):i + r + 1] = False
        return ~over & (self.low <= z + 1e-6)

    def _at(self, p) -> tuple[int, int]:
        i, j = self.grid.cell_of(p[0], p[1])
        return int(j), int(i)

    def straight(self, a, b, z: float, free: np.ndarray | None = None) -> bool:
        if self.top == -np.inf:
            return True
        free = self._free(z, (a, b)) if free is None else free
        i, j = self._cells_on(a, b)
        return bool(free[j, i].all())

    def _way_out(self, p, z: float):
        """From over a finished part: the nearest spot beside it, or None when ``p`` isn't over one."""
        j, i = self._at(p)
        r = int(math.ceil(2.0 * BESIDE / self.grid.res))
        if not self.over[max(j - r, 0):j + r + 1, max(i - r, 0):i + r + 1].all():
            return None
        jj, ii = np.nonzero(~self.over & (self.low <= z + 1e-6))
        if not len(jj):
            return None
        q = int(np.argmin((jj - j) ** 2 + (ii - i) ** 2))
        g = self.grid
        return g.x0 + (int(ii[q]) + 0.5) * g.res, g.y0 + (int(jj[q]) + 0.5) * g.res

    def route(self, a, b, z: float, key=None) -> tuple[list, float, bool]:
        """(the corners from ``a`` to ``b``, without ``a``; the height to travel at; over a finished part after all)."""
        if self.top == -np.inf:
            return [b], z, False
        clear = self.top + MARGIN + 0.5
        levels = [z] + [q for q in (z + 1.0, z + 2.5, z + 5.0, z + 10.0, z + 20.0) if q < clear] + ([clear] if z < clear else [])
        for zt in levels:
            out = self._way_out(a, zt)  # the group's last part is finished now: off it by the shortest way
            at = out or a
            first = [out] if out else []
            free = self._free(zt, (at, b))
            if self.straight(at, b, zt, free):
                return first + [b], zt, False
            way = self.known.get(key) if key is not None else None
            if way:
                pts = self._pull([at, *way, b], free)
                if pts:
                    self.went_round += 1
                    return first + pts[1:], zt, False
            pts = self._search(at, b, free)
            if pts is not None:
                if key is not None:
                    self.known[key] = pts[1:-1]
                self.went_round += 1
                return first + pts[1:], zt, False
        self.passed_over += 1
        return [b], max(z, self.top + 1.0), True

    def _pull(self, pts, free, sure: bool = False) -> list | None:
        """The corners that are needed: from each on to the furthest one in a straight line. None: blocked
        (``sure``: neighbours in ``pts`` are known to be free)."""
        out, k = [pts[0]], 0
        while k < len(pts) - 1:
            for q in range(len(pts) - 1, k, -1):
                i, j = self._cells_on(pts[k], pts[q])
                if free[j, i].all():
                    break
            else:
                if not sure:
                    return None
                q = k + 1
            out.append(pts[q])
            k = q
        return out

    def _search(self, a, b, free) -> list | None:
        """A* over the cells, then straightened."""
        g = self.grid
        s, t = self._at(a), self._at(b)
        if not free[s] or not free[t]:
            return None
        nx, ny = g.nx, g.ny
        ok = free.reshape(-1).tolist()
        start, goal = s[0] * nx + s[1], t[0] * nx + t[1]
        ti, tj = t[1], t[0]
        D = math.sqrt(2.0)
        near = [(1, 0, 1.0), (-1, 0, 1.0), (0, 1, 1.0), (0, -1, 1.0), (1, 1, D), (1, -1, D), (-1, 1, D), (-1, -1, D)]

        def guess(i, j):
            p, q = abs(i - ti), abs(j - tj)
            return max(p, q) + (D - 1.0) * min(p, q)

        cost, came = {start: 0.0}, {start: -1}
        heap = [(guess(s[1], s[0]), start)]
        shut = set()
        while heap:
            _f, c = heapq.heappop(heap)
            if c == goal:
                break
            if c in shut:
                continue
            shut.add(c)
            j, i = divmod(c, nx)
            base = cost[c]
            for di, dj, d in near:
                p, q = i + di, j + dj
                if not (0 <= p < nx and 0 <= q < ny):
                    continue
                n = q * nx + p
                if not ok[n] or n in shut:
                    continue
                v = base + d
                if v < cost.get(n, math.inf):
                    cost[n], came[n] = v, c
                    heapq.heappush(heap, (v + guess(p, q), n))
        if goal not in came:
            return None
        cells, c = [], came[goal]
        while c != start and c >= 0:
            cells.append(c)
            c = came[c]
        cells.reverse()
        turn = [cells[k] for k in range(1, len(cells) - 1) if cells[k] - cells[k - 1] != cells[k + 1] - cells[k]]
        keep = ([cells[0]] if cells else []) + turn + ([cells[-1]] if len(cells) > 1 else [])
        mid = [(g.x0 + (c % nx + 0.5) * g.res, g.y0 + (c // nx + 0.5) * g.res) for c in keep]
        return self._pull([a, *mid, b], free, sure=True)

    def free_row(self, y: float, material: np.ndarray, lo: float, hi: float) -> float | None:
        """The nearest line across the whole bed with nothing printed on it (filament changes cross the bed)."""
        g = self.grid
        rows = np.isfinite(material).any(axis=1)
        r = int(math.ceil(BESIDE / g.res)) + 1
        taken = binary_dilate(rows[:, None], r)[:, 0]
        ys = g.y0 + (np.arange(g.ny) + 0.5) * g.res
        ok = np.nonzero(~taken & (ys >= lo) & (ys <= hi))[0]
        if not len(ok):
            return None
        return float(ys[ok[np.argmin(np.abs(ys[ok] - y))]])
