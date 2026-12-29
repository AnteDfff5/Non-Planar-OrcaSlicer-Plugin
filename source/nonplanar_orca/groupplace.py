"""By group: where to put the parts so that each group prints in one go.

Orca's model is read-only for plugins, so this only says where: the page draws the places, and the user drags the parts.
Parts are taken as boxes, as high as they are where the head gets low enough to touch them; what comes out is checked
with the planner that checks the plate (groupview.Look), so the page never promises what the export won't do.
"""

from __future__ import annotations

import itertools
import math
import time

import numpy as np

from .geometry.raster import Grid, rasterize

#: mm between the places tried
STEP = 2.0
#: units (groups, and the colors in them) of the group that prints first are below this
FIRST = 32
#: mm between two parts, and from a part to the edge of the bed (a brim fits)
GAP, EDGE = 5.0, 5.0
#: the least from a part to the edge, where that leaves no room
EDGE_LEAST = 2.0
#: mm more than the head asks for
MORE = 1.0
#: more parts than this: in rows first (``fill`` takes seconds then, and leaves gaps a full plate can't spare)
MANY = 24
#: seconds to look for fewer parts to move, with that many
LAST = 3.0


class _Part:
    """What the head can touch of a part: for each height of the head's underside, the box of what stands higher."""

    def __init__(self, mesh, item, at: tuple):
        lo, hi = mesh.bounds
        self.dx, self.dy = float(lo[0]) + at[0] - item.x, float(lo[1]) + at[1] - item.y  # its box from its middle
        self.w, self.d, self.h = float(hi[0] - lo[0]), float(hi[1] - lo[1]), float(hi[2] - lo[2])
        res = max(max(self.w, self.d) / 60.0, 0.5)
        self.grid = Grid.around(lo[0], lo[1], hi[0], hi[1], res)
        top = rasterize(mesh, self.grid, "top")[0]
        self.top = np.where(np.isfinite(top), top - lo[2], -np.inf)
        self.known: dict = {}
        self.like = (*(round(q, 2) for q in (self.dx, self.dy, self.w, self.d, self.h)), self.top.round(2).tobytes())  # copies: the same

    def higher(self, z: float) -> tuple | None:
        """(x0, y0, x1, y1) about its middle of what stands higher than ``z``."""
        if self.h <= z:
            return None
        if z <= 0.5:
            return self.dx, self.dy, self.dx + self.w, self.dy + self.d
        key = round(z, 1)
        if key not in self.known:
            jj, ii = np.nonzero(self.top > z)
            g = self.grid
            self.known[key] = None if not len(ii) else (
                self.dx + float(ii.min()) * g.res - g.res, self.dy + float(jj.min()) * g.res - g.res,
                self.dx + float(ii.max() + 1) * g.res + g.res, self.dy + float(jj.max() + 1) * g.res + g.res)
        return self.known[key]


class Room:
    """The parts and what keeps them apart: which have to move, and where they can go.

    ``fixed``: [(what stands there, its unit)]. Units print one after the other, the lower first. ``low``: the lowest
    the nozzle prints, the first layer's height."""

    def __init__(self, parts: list, now: list, bed: tuple, boxes: list, res: float, closed: list, fixed: list, low: float = 0.0):
        self.n, self.bed, self.boxes, self.res, self.closed = len(parts), bed, boxes, res, closed
        self.low = low
        self.parts = parts + [f for f, _u in fixed]
        self.now = now + [(0.0, 0.0)] * len(fixed)
        self.fixed = [u for _f, u in fixed]
        first: dict = {}  # copies keep the same room: worked out once
        self.kind = [first.setdefault(getattr(q, "like", k), k) for k, q in enumerate(self.parts)]
        self.after: dict = {}
        self.gaps: dict = {}
        self.base: dict = {}

    def _after(self, a: int, b: int) -> list:
        """Boxes round ``a``, finished, that the middle of ``b`` may not be in (the head prints it from the first layer)."""
        a, b = self.kind[a], self.kind[b]
        got = self.after.get((a, b))
        if got is None:
            foot, got = self.parts[b].higher(0.0), []
            for (ilo, ihi, jlo, jhi, inf_x, inf_y), under, _what in self.boxes:
                s = self.parts[a].higher(under + self.low)
                if s is None:
                    continue
                q = (-1e9 if inf_x else s[0] - foot[2] - ihi * self.res - MORE, 1e9 if inf_x else s[2] - foot[0] - ilo * self.res + MORE,
                     -1e9 if inf_y else s[1] - foot[3] - jhi * self.res - MORE, 1e9 if inf_y else s[3] - foot[1] - jlo * self.res + MORE)
                if not any(_in(q, o) for o in got):
                    got = [o for o in got if not _in(o, q)] + [q]
            self.after[a, b] = got
        return got

    def _head(self, a: int, b: int, units: list) -> list:
        """The same whichever of the two prints first."""
        u, v = units[a], units[b]
        if u == v or min(u, v) < 0 and max(u, v) < FIRST:
            return []
        return self._after(a, b) if u < v else [(-q[1], -q[0], -q[3], -q[2]) for q in self._after(b, a)]

    def _gap(self, a: int, b: int, gap: float) -> tuple:
        s, t = self.parts[a].higher(0.0), self.parts[b].higher(0.0)
        return s[0] - t[2] - gap, s[2] - t[0] + gap, s[1] - t[3] - gap, s[3] - t[1] + gap

    def _all(self, a: int, b: int, units: list) -> list:
        """Boxes round ``a`` for a part that is put somewhere else."""
        u, v = units[a], units[b]
        key = (self.kind[a], self.kind[b], (u > v) - (u < v), max(u, v) < FIRST)
        if key not in self.gaps:
            q, h = self._gap(a, b, GAP), self._head(a, b, units)
            self.gaps[key] = h if any(_in(q, o) for o in h) else [*h, q]
        return self.gaps[key]

    def clash(self, units: list) -> tuple[list, set]:
        """(pairs that can't both stay where they are, parts that can't stay at all)."""
        pairs, alone, b = [], set(), self.bed
        for k in range(self.n):
            a, (x, y) = self.parts[k].higher(0.0), self.now[k]
            if x + a[0] < b[0] - 0.01 or x + a[2] > b[2] + 0.01 or y + a[1] < b[1] - 0.01 or y + a[3] > b[3] + 0.01 or any(
                    x + a[2] > c[0] and x + a[0] < c[2] and y + a[3] > c[1] and y + a[1] < c[3] for c in self.closed):
                alone.add(k)
            for f in range(self.n, len(self.parts)):
                if any(_hit(q, x, y) for q in (*self._head(f, k, units), self._gap(f, k, 0.0))):
                    alone.add(k)
            for m in range(k):
                if any(_hit(q, x - self.now[m][0], y - self.now[m][1]) for q in self._head(m, k, units)):
                    pairs.append((m, k))
        return [q for q in pairs if not alone & set(q)], alone

    # ---- places on a grid through where the part is: one that needn't go sideways doesn't
    def _shut(self, ok: np.ndarray, k: int, q: tuple, x: float, y: float) -> None:
        x0, y0, _nx, _ny = self._grid(k)
        i0, i1 = math.ceil((x + q[0] - x0 + 1e-6) / STEP), math.ceil((x + q[1] - x0 - 1e-6) / STEP)
        j0, j1 = math.ceil((y + q[2] - y0 + 1e-6) / STEP), math.ceil((y + q[3] - y0 - 1e-6) / STEP)
        if i1 > 0 and j1 > 0:
            ok[max(j0, 0):j1, max(i0, 0):i1] = False

    def _grid(self, k: int) -> tuple:
        b, (x, y) = self.bed, self.now[k]
        x0, y0 = b[0] + (x - b[0]) % STEP, b[1] + (y - b[1]) % STEP
        return x0, y0, int((b[2] - x0) / STEP + 1e-6) + 1, int((b[3] - y0) / STEP + 1e-6) + 1

    def _open(self, k: int, units: list, edge: float) -> np.ndarray:
        """Where part ``k`` could stand with nothing else on the bed."""
        key = (k, edge, units[k] < FIRST)
        if key not in self.base:
            x0, y0, nx, ny = self._grid(k)
            xs, ys, a, b = x0 + STEP * np.arange(nx), y0 + STEP * np.arange(ny), self.parts[k].higher(0.0), self.bed
            ok = ((ys >= b[1] + edge - a[1]) & (ys <= b[3] - edge - a[3]))[:, None] & ((xs >= b[0] + edge - a[0]) & (xs <= b[2] - edge - a[2]))
            for c in self.closed:
                self._shut(ok, k, (c[0] - a[2] - 1.0, c[2] - a[0] + 1.0, c[1] - a[3] - 1.0, c[3] - a[1] + 1.0), 0.0, 0.0)
            for f in range(self.n, len(self.parts)):
                for q in self._all(f, k, units):
                    self._shut(ok, k, q, 0.0, 0.0)
            self.base[key] = ok
        return self.base[key]

    def free(self, k: int, units: list, at: dict, edge: float) -> np.ndarray:
        """Where part ``k`` can stand with the others at ``at``."""
        ok = self._open(k, units, edge).copy()
        for m, (x, y) in at.items():
            for q in self._all(m, k, units):
                self._shut(ok, k, q, x, y)
        return ok

    def nearest(self, k: int, ok: np.ndarray, x: float, y: float) -> tuple | None:
        jj, ii = np.nonzero(ok)
        if not len(jj):
            return None
        x0, y0, _nx, _ny = self._grid(k)
        n = int(np.argmin((x0 + STEP * ii - x) ** 2 + (y0 + STEP * jj - y) ** 2))
        return x0 + STEP * int(ii[n]), y0 + STEP * int(jj[n])

    def _tries(self, k: int, ok: np.ndarray, units: list, at: dict) -> list:
        """A few places worth trying: the corners of what is free, the nearest one, one beside its group."""
        x0, y0, _nx, _ny = self._grid(k)
        jj, ii = np.nonzero(ok)
        n = 4096
        found = {(int(ii[q]), int(jj[q])) for s in (1, -1) for r in (1, -1) for q in (int(np.argmin(s * jj * n + r * ii)), int(np.argmin(s * ii * n + r * jj)))}
        out = [(x0 + STEP * i, y0 + STEP * j) for i, j in sorted(found)]
        out.append(self.nearest(k, ok, *self.now[k]))
        same = [q for m, q in at.items() if units[m] == units[k]]
        if same:
            out.append(self.nearest(k, ok, sum(q[0] for q in same) / len(same), sum(q[1] for q in same) / len(same)))
        return list(dict.fromkeys(out))

    def fill(self, movers: list, units: list, at: dict, edge: float, nodes: int, end: float) -> dict | None:
        """Places for ``movers`` with the others at ``at``: the part with the least room first, each where it leaves the
        most room for the rest, one step back where one of them has none left."""
        left = [nodes]

        def go(room: dict, at: dict) -> dict | None:
            if not room:
                return {}
            left[0] -= 1
            k = min(room, key=lambda m: (room[m][1], m))
            ways = []
            for x, y in self._tries(k, room[k][0], units, at):
                rest, much = {}, 0.0
                for m, (ok, _c) in room.items():
                    if m != k:
                        ok = ok.copy()
                        for q in self._all(k, m, units):
                            self._shut(ok, m, q, x, y)
                        c = int(np.count_nonzero(ok))
                        if not c:
                            break
                        rest[m], much = (ok, c), much + math.log(c)
                else:
                    ways.append((-much, len(ways), x, y, rest))
            for _s, _n, x, y, rest in sorted(ways, key=lambda w: w[:2]):
                got = go(rest, {**at, k: (x, y)})
                if got is not None:
                    return {k: (x, y), **got}
                if left[0] <= 0 or time.monotonic() > end:
                    return None
            return None

        room = {}
        for k in movers:
            ok = self.free(k, units, at, edge)
            c = int(np.count_nonzero(ok))
            if not c:
                return None
            room[k] = (ok, c)
        return go(room, at)

    def rows(self, units: list, edge: float, end: float) -> dict | None:
        """Places for all parts in rows from one side of the bed, one unit after the other, as close as they may stand:
        a plate full of low parts has room only like this (R163). None where they don't fit so."""
        kinds = sorted(set(units[:self.n]))
        for axis in (0, 1):
            for order in (kinds, kinds[::-1])[:len(kinds)]:
                got = self._rows(units, order, axis, edge, end)
                if got is not None or time.monotonic() > end:
                    return got
        return None

    def _rows(self, units: list, order: list, axis: int, edge: float, end: float) -> dict | None:
        b, foot, side = self.bed, [q.higher(0.0) for q in self.parts], 1 - axis
        long = lambda k, n: foot[k][n + 2] - foot[k][n]  # noqa: E731
        # the widest first, copies one after the other as they stand now
        todo = sorted(range(self.n), key=lambda k: (order.index(units[k]), -round(long(k, axis), 1), -round(long(k, side), 1), self.kind[k],
                                                    self.now[k][axis], self.now[k][side]))
        put: dict = {}  # (kind, unit) -> (one of them, [places])
        for f in range(self.n, len(self.parts)):
            put[self.kind[f], units[f]] = (f, [(0.0, 0.0)])
        got: dict = {}
        was, last = None, 0.0
        for k in todo:
            if time.monotonic() > end:
                return None
            a = foot[k]
            lo, hi = [b[n] + edge - a[n] for n in (0, 1)], [b[n + 2] - edge - a[n + 2] for n in (0, 1)]
            shut = [(c[0] - a[2] - 1.0, c[2] - a[0] + 1.0, c[1] - a[3] - 1.0, c[3] - a[1] + 1.0) for c in self.closed]
            all_ = [np.array(shut).reshape(-1, 4)]
            for m, places in put.values():
                at = np.array(places)[:, [0, 0, 1, 1]]
                all_ += [at + np.array(q) for q in self._all(m, k, units)]
            Q = np.concatenate(all_)
            U0, U1, V0, V1 = Q[:, 2 * axis] + 0.01, Q[:, 2 * axis + 1] - 0.01, Q[:, 2 * side] + 0.01, Q[:, 2 * side + 1] - 0.01
            least = last if was == (self.kind[k], units[k]) else lo[axis]  # (what a copy found no room in stays full)
            us = np.unique(np.concatenate([[max(least, lo[axis])], (U1 + 0.01)[U1 + 0.01 > least]]).round(3))
            spot = None
            for u in us[us <= hi[axis] + 1e-6].tolist():
                on = (U0 < u) & (u < U1)
                v = lo[side]
                for v0, v1 in sorted(zip(V0[on].tolist(), V1[on].tolist())):
                    if v0 >= v:
                        break
                    v = max(v, v1 + 0.01)
                if v <= hi[side] + 1e-6:
                    spot = (u, v)
                    break
            if spot is None:
                return None
            was, last = (self.kind[k], units[k]), spot[0]
            got[k] = spot if axis == 0 else spot[::-1]
            put.setdefault(was, (k, []))[1].append(got[k])
        return got

    def closer(self, got: dict, units: list, at: dict, edge: float, end: float = math.inf) -> dict:
        """The same parts moved, each as near to where it was as the others let it (until ``end``)."""
        got = dict(got)
        for _ in range(4):
            was = dict(got)
            for k in sorted(got, key=lambda k: -math.dist(got[k], self.now[k])):
                if time.monotonic() > end:
                    return got
                ok = self.free(k, units, {**at, **{m: q for m, q in got.items() if m != k}}, edge)
                q = self.nearest(k, ok, *self.now[k])
                if q is not None and math.dist(q, self.now[k]) < math.dist(got[k], self.now[k]) - 1e-6:
                    got[k] = q
            if got == was:
                break
        return got


def _in(q: tuple, o: tuple) -> bool:
    return o[0] <= q[0] and o[1] >= q[1] and o[2] <= q[2] and o[3] >= q[3]


def _hit(q: tuple, x: float, y: float) -> bool:
    return q[0] + 0.01 < x < q[1] - 0.01 and q[2] + 0.01 < y < q[3] - 0.01


def _covers(pairs: list, size: int, chosen: frozenset = frozenset(), kept: frozenset = frozenset(), stop: float = math.inf):
    """Every set of up to ``size`` parts that has one of each pair in it, until ``stop``."""
    pairs = [q for q in pairs if q[0] not in chosen and q[1] not in chosen]
    if not pairs:
        yield chosen
        return
    if len(chosen) >= size or time.monotonic() > stop:
        return
    much: dict = {}
    for a, b in pairs:
        much[a], much[b] = much.get(a, 0) + 1, much.get(b, 0) + 1
    v = max((k for k in much if k not in kept), key=lambda k: (much[k], -k), default=None)
    if v is None:
        return
    yield from _covers(pairs, size, chosen | {v}, kept, stop)
    beside = {b if a == v else a for a, b in pairs if v in (a, b)}
    if not beside & kept and len(chosen) + len(beside) <= size:
        yield from _covers(pairs, size, chosen | beside, kept | {v}, stop)


def _least(pairs: list, alone: set) -> int:
    """No fewer have to move: one of each pair, of pairs that share no part."""
    used: set = set()
    for q in pairs:
        if not used & set(q):
            used |= set(q)
    return len(alone) + len(used) // 2


def _search(room: Room, ways: list, end: float) -> tuple | None:
    """The layout that moves the fewest parts, and those the least: (which of ``ways``, {part: its new middle}).

    ``ways``: the unit of every part, for each order of the groups; the first is the order asked for."""
    n, there = room.n, list(range(room.n))
    ways = [units + room.fixed for units in ways]
    # is there room at all, with every part free to go anywhere
    can = []
    for w, units in enumerate(ways):
        for how in (("rows", "fill") if n > MANY else ("fill", "rows")):
            for edge in (EDGE, EDGE_LEAST):
                got = room.rows(units, edge, end) if how == "rows" else room.fill(there, units, {}, edge, 40, end)
                if got is not None:
                    can.append((w, room.closer(got, units, {}, edge, end if n > MANY else math.inf)))
                    break
            if got is not None and how == "fill" or time.monotonic() > end:
                break
        if time.monotonic() > end:
            break
    if not can:
        return None

    def far(got: dict) -> float:
        return sum(math.dist(q, room.now[k]) for k, q in got.items())

    can = [(w, {k: q for k, q in got.items() if math.dist(q, room.now[k]) > 1e-6}) for w, got in can]
    clash = {w: room.clash(ways[w]) for w, _g in can}
    if n > MANY:  # one unit stays where it is, and whatever is not in its way
        end = min(end, time.monotonic() + LAST)
        for w, u in dict.fromkeys((w, u) for w, _g in can for u in ways[w][:n]):
            pairs, alone = clash[w]
            stay: set = set()
            for k in sorted(set(there) - alone, key=lambda k: (ways[w][k] != u, k)):
                if not any(k in q and (q[0] in stay or q[1] in stay) for q in pairs):
                    stay.add(k)
            got = room.fill([k for k in there if k not in stay], ways[w], {k: room.now[k] for k in stay}, EDGE_LEAST, 25, end)
            if got is not None:
                can.append((w, room.closer(got, ways[w], {k: room.now[k] for k in stay}, EDGE_LEAST, end)))
            if time.monotonic() > end:
                break
    best = min(can, key=lambda c: (len(c[1]), c[0] != can[0][0], far(c[1])))
    for size in range(max(min(_least(*c) for c in clash.values()), 1), len(best[1]) + 1):  # more and more parts until some layout works
        found: list = []
        for w, _g in can:
            pairs, alone = clash[w]
            if len(alone) > size or found and w != found[0][0] and found[0][0] == can[0][0]:
                continue  # (the order asked for does it with as few)
            seen: set = set()
            tried, stop = 0, min(end, time.monotonic() + 1.5)
            for cover in _covers(pairs, size, frozenset(alone), stop=stop):
                rest = sorted((k for k in there if k not in cover), key=lambda k: -room.parts[k].w * room.parts[k].d)
                for more in itertools.combinations(rest, size - len(cover)):
                    movers = cover | set(more)
                    if movers in seen:
                        continue
                    seen.add(movers)
                    tried += 1
                    at = {k: room.now[k] for k in there if k not in movers}
                    for edge in (EDGE, EDGE_LEAST):
                        got = room.fill(sorted(movers), ways[w], at, edge, 25, stop)
                        if got is not None:
                            found.append((w, room.closer(got, ways[w], at, edge)))
                            break
                    if time.monotonic() > stop or len(found) >= 12:
                        break
                if time.monotonic() > stop or len(found) >= 12:
                    break
        if found:
            return min(found, key=lambda c: (c[0] != can[0][0], far(c[1])))
        if time.monotonic() > end:
            break
    return best


def place(look, limit: float = 8.0, now: list | None = None) -> dict:
    """Where to put the parts of ``look`` (groupview.Look): {"moves": [{part, x, y, dx, dy, at}], "text", "order"}.
    ``now``: the order asked for; another one is only told where it moves fewer parts."""
    from .groupview import Look, on_tower

    p, groups, end = look.p, look.groups, time.monotonic() + limit
    asked = now or list(range(len(groups)))
    bed = p.box()
    parts = [_Part(mesh, it, at) for (mesh, at), it in zip(p.meshes, p.items)]
    here = [(it.x, it.y) for it in p.items]
    of = {k: n for n, g in enumerate(groups) for k in g.parts}
    tall = [max(p.items[k].size[2] for k in g.parts) for g in groups]
    if look.plan(asked).whole:
        return {"moves": [], "text": "Every group prints in one go already: nothing to move", "order": None}
    several = len(look.parts) > len(groups)
    up = sorted(asked, key=lambda g: tall[g])
    orders = [asked, up, up[::-1]] + ([list(o) for o in itertools.permutations(asked)] if len(groups) <= 4 else [])
    orders = [o for n, o in enumerate(orders) if o not in orders[:n]]
    fixed: list = []
    if on_tower(p) and look.spot is not None:
        fixed = [(_Flat(look.spot), 10**6)]  # (reached down to the bed at every change)
    # else beside the first group's parts: the small prime tower is raised with them, and stands there for the others
    around = [fixed, [(_Flat(look.spot, max(tall)), -1)]] if fixed else [fixed]
    low = min(look.height, p.settings.get("initial_layer_print_height") or look.height)
    rooms = [Room(parts, here, bed, look.clear.boxes, look.grid.res, _closed(p), near, low) for near in around]
    goals = [True, False] if several else [False]
    for n, inner in enumerate(goals):
        ways = [_units(p, of, order, inner) for order in orders]
        found = []  # (how many move, how far; the places; every color in one go too; the order)
        for m, room in enumerate(rooms):
            share = time.monotonic() + max((end - time.monotonic()) / ((len(goals) - n) * len(rooms) - m), 0.5)
            got = _search(room, ways, share)
            if got is None:
                continue
            places = [got[1].get(k, q) for k, q in enumerate(here)]
            there = Look(p, groups, None, [(x - a, y - b) for (x, y), (a, b) in zip(places, here)], head=look.head)
            there.firsts = look.firsts
            todo = there.plan(orders[got[0]])
            if todo.whole and todo.blocked is None and not todo.purge_high:
                far = [math.dist(a, b) for a, b in zip(here, places)]
                found.append(((sum(d > 1e-6 for d in far), sum(far)), places, sum(r.group >= 0 for r in todo.runs[todo.firsts:]) == len(there.parts), orders[got[0]]))
        if found:
            _score, places, whole, order = min(found, key=lambda f: f[0])
            return _told(p, groups, places, here, None if order == asked else order, several and whole)
    return {"moves": [], "order": None, "text": _too_full(p, groups, parts, here, rooms[-1], orders, of)}


def _units(p, of: dict, order: list, inner: bool) -> list:
    """When each part prints: its group's place in the order and, ``inner``, its color's place in the group."""
    rank = {g: i for i, g in enumerate(order)}
    return [rank[of[k]] * FIRST + (p.items[k].tool % FIRST if inner else 0) for k in range(len(p.items))]


class _Flat:
    """The purge spot among the parts, reached at every change: on the bed, or as high as the parts beside it."""

    def __init__(self, box: tuple, h: float = 0.5):
        self.box, self.h = box, h
        self.w, self.d = box[2] - box[0], box[3] - box[1]

    def higher(self, z: float) -> tuple | None:
        return self.box if z <= 0.5 or z < self.h else None


def _closed(p) -> list:
    """Corners of the bed Orca keeps free, [(x0, y0, x1, y1)]."""
    text, out = p.settings.get("bed_exclude_area", ""), []
    pts = [q.split("x") for q in str(text).replace(";", ",").split(",") if "x" in q]
    try:
        P = np.array([[float(a), float(b)] for a, b in pts])
    except ValueError:
        return []
    for k in range(0, len(P) - 3, 4):
        q = P[k:k + 4]
        if np.ptp(q[:, 0]) > 0.5 and np.ptp(q[:, 1]) > 0.5:
            out.append((*q.min(axis=0).tolist(), *q.max(axis=0).tolist()))
    return out


def _told(p, groups, got, now, order, inner) -> dict:
    out = []
    for k, (a, b) in enumerate(zip(now, got)):
        if math.dist(a, b) > 1e-6:
            dx, dy = b[0] - a[0], b[1] - a[1]
            ox, oy = p.offsets[k] if k < len(p.offsets) else (a[0], a[1])
            out.append({"part": k, "dx": round(dx, 2), "dy": round(dy, 2), "at": [round(ox + dx, 1), round(oy + dy, 1)]})
    n = len(out)
    text = f"Move {n} part{'s' if n != 1 else ''} as drawn and each group prints in one go"
    if inner:
        text += ", its colors one after the other"
    if order:
        text += ", in this order: " + ", ".join(groups[g].name for g in order)
    return {"moves": out, "text": text, "order": [groups[g].key for g in order] if order else None}


def _too_full(p, groups, parts, now, room, orders, of) -> str:
    """No room: which group would have to go for the rest to fit."""
    text = "Found no room on this plate for every group to print in one go with this head"
    if len(groups) < 3:
        return text + (". Print one of them on another plate" if len(groups) == 2 else "")
    end = time.monotonic() + 3.0
    for g in sorted(range(len(groups)), key=lambda g: sum(parts[k].w * parts[k].d for k in groups[g].parts)):
        some = [k for k in range(len(parts)) if of[k] != g]
        less = Room([parts[k] for k in some], [now[k] for k in some], room.bed, room.boxes, room.res, room.closed,
                    list(zip(room.parts[room.n:], room.fixed)), room.low)
        for order in orders:
            units = _units(p, of, order, False)
            units = [units[k] for k in some] + less.fixed
            if less.rows(units, EDGE_LEAST, end) is not None or less.fill(list(range(len(some))), units, {}, EDGE_LEAST, 40, end) is not None:
                return text + f". With {groups[g].name} on another plate the rest fits"
        if time.monotonic() > end:
            break
    return text + ". Print some of them on another plate"
