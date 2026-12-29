"""The best order for a plate's groups, found the same way in the By group tab (from the parts' models, before they are
sliced) and at the export (from the G-code itself). An order found once is only right for the plate it was found for:
the export looks again, so a part moved, turned or given another mode since the last Save counts too."""

from __future__ import annotations

import itertools
import random
import time

from . import groups as grouping
from .gcode.flush import needed
from .groupplan import PURGE, Memo, plan

#: seconds: what a turn of a group costs besides its filament (a travel, a seam of layers printed apart)
TURN = 10.0
#: seconds of printing a finished tall, thin part is worth not to be shaken for
SHAKE = 600.0
#: random orders to start from that lead to nothing better before the search ends
AGAIN = 6


class View:
    """The parts of a plate in their groups, under a head: what the planner makes of them in any order.
    groupview.Look is one from the models, gcode/groups.py makes one from the file."""

    def __init__(self, items: list, groups: list, parts: list, bodies: list, clear, grid):
        self.items, self.groups, self.parts, self.bodies, self.clear, self.grid = items, groups, parts, bodies, clear, grid
        self.tools = [q.tool for q in parts]
        self.first = 0  # the filament Orca's start G-code loads
        self.starts: frozenset = frozenset()  # those it can load instead (gcode/start.py)
        self.never: frozenset = frozenset()  # those no change in the file leads to
        self.flush = lambda a, b: 0.0  # mm3 a change flushes
        self.each = 0.0  # seconds a change takes
        self.colours: list = []
        self.moving = False  # the bed moves under the parts
        self.step = 0.2  # mm, a layer of the bodies
        self.memo = Memo(48)
        self.plans: dict = {}  # (order, first filament, firsts) -> its plan
        self.firsts = False  # everyone's first layer goes before the turns
        self.top_order: dict = {}  # firsts -> best()'s answer: (order, how many it tried)

    def purge(self):
        """The spot every filament change has to get to, on a printer that primes on its tower."""
        return None

    def plan(self, order: list | None = None):
        """The plan with the groups in ``order`` (indices, first to print first); its ``family`` are group indices."""
        key = tuple(order or range(len(self.groups))), self.first, self.firsts
        if key in self.plans:  # (parts close together take turns in many small steps: seconds a plan)
            return self.plans[key]
        rank = {g: n for n, g in enumerate(key[0])}
        todo = plan(self.bodies, self.clear, self.grid, self.tools, [rank[q.group] for q in self.parts], self.first,
                    self.purge(), self.memo, self.firsts)
        todo.family = [q.group for q in self.parts]
        while len(self.plans) >= 200:
            self.plans.pop(next(iter(self.plans)))
        self.plans[key] = todo
        return todo

    def order(self, keys: list) -> list:
        """The groups with these keys, as indices; those it doesn't name last."""
        rank = {k: n for n, k in enumerate(keys)}
        return sorted(range(len(self.groups)), key=lambda g: rank.get(self.groups[g].key, len(rank)))

    def start(self, todo) -> int:
        """The filament the print starts with, this plan first."""
        t = next(self.tools[r.group] for r in todo.runs if r.group != PURGE)
        return t if t in self.starts else self.first

    def pairs(self, todo) -> list:
        """The plan's filament changes: [(from, to)]."""
        seq = [self.start(todo)] + [self.tools[r.group] for r in todo.runs if r.group != PURGE]
        return [(a, b) for a, b in zip(seq, seq[1:]) if a != b]

    def flushed(self, todo) -> float:
        """mm3 the plan's changes flush."""
        return sum(self.flush(a, b) for a, b in self.pairs(todo))

    def light(self, tool: int) -> float:
        """0 (black) to 1 (white): a light filament after a dark one needs the most flushing."""
        try:
            c = self.colours[tool]
            return (0.299 * int(c[1:3], 16) + 0.587 * int(c[3:5], 16) + 0.114 * int(c[5:7], 16)) / 255.0
        except (IndexError, ValueError):
            return 0.5


def cost(view: View, order: list) -> tuple:
    """(what printing in this order costs, in seconds of change, flush and risk; the plan)."""
    todo = view.plan(order)
    pairs = view.pairs(todo)
    c = len(pairs) * max(view.each, 20.0) + view.flushed(todo) / 12.0 + TURN * len(todo.turns)
    up = [view.light(b) - view.light(a) for a, b in pairs]
    c += sum(4.0 * u + 2.0 for u in up if u > 0.05)  # light before dark: one step up at most, then down
    c += 1e7 * any(b in view.never for _a, b in pairs)
    if todo.blocked is not None:
        c += 1e5 * (1.0 + todo.blocked[2])
    if todo.purge_high:
        c += 1e6
    if view.moving:
        much = [sum(view.items[k].amount for k in q.parts) for q in view.parts]
        for _k, after in grouping.shaken(view.items, view.parts, todo):
            c += SHAKE * (0.5 + sum(much[n] for n in after) / max(sum(much), 1e-9))
    return c, todo


def best(view: View, limit: float = 8.0, now: list | None = None, stop=None) -> dict:
    """The order that costs least: all orders of up to seven groups, else from a few good ones and then from random ones to
    better ones, one group at a time, for ``limit`` seconds. ``now``: the order it is told against; ``stop()``: asked for no more."""
    now = now or list(range(len(view.groups)))
    top, tried = view.top_order.get(view.firsts) or _best(view, time.monotonic() + limit, stop or (lambda: False))
    if stop is None or not stop():
        view.top_order[view.firsts] = top, tried
    was, got = view.plan(now), view.plan(top)
    return {"order": [view.groups[g].key for g in top], "same": top == now, "text": _why_best(view, top == now, was, got),
            "tried": tried}


def _best(view: View, end: float, stop) -> tuple:
    n = len(view.groups)
    asked = list(range(n))
    seen: dict = {}

    def of(order):
        key = tuple(order)
        if key not in seen:
            seen[key] = cost(view, order)[0] + 1e-3 * sum(a > b for a, b in itertools.combinations(order, 2))  # (as it is, of equals)
        return seen[key]

    def late():
        return time.monotonic() > end or stop()

    tall = [max(view.items[k].size[2] for k in g.parts) for g in view.groups]
    starts = [asked, sorted(asked, key=lambda g: tall[g]), asked[::-1]]
    if n <= 5:
        top = asked
        for o in sorted(itertools.permutations(asked), key=lambda o: starts.index(list(o)) if list(o) in starts else 9):
            if of(list(o)) < of(top) - 1e-9:
                top = list(o)
            if late():
                break
        return top, len(seen)

    def down(top):
        """The best that putting one group elsewhere, or two in each other's place, leads to."""
        better = True
        while better and not late():
            better = False
            for a, b in itertools.product(range(n), range(n)):
                moved, swapped = top[:a] + top[a + 1:], list(top)
                moved.insert(b, top[a])
                swapped[a], swapped[b] = top[b], top[a]
                for o in (moved, swapped):
                    if o != top and of(o) < of(top) - 1e-9:
                        top, better = o, True
                if late():
                    break
        return top

    # one start alone ends beside the best order for one plate of six groups in four (R162)
    top, rnd, same, half = asked, random.Random(0), 0, time.monotonic() + 0.5 * (end - time.monotonic())
    for o in sorted(starts, key=of):
        top = min(top, down(o), key=of)
    for o in itertools.permutations(asked) if n <= 7 else ():  # (quick by now: most of what the head allows is known)
        if time.monotonic() > half or stop():
            break
        top = min(top, list(o), key=of)
    while n > 7 and same < AGAIN and time.monotonic() < half and not late():
        o = down(rnd.sample(asked, n))
        top, same = (o, 0) if of(o) < of(top) - 1e-9 else (top, same + 1)
    return top, len(seen)


def _why_best(view: View, same: bool, was, got) -> str:
    if same:
        return "This is the best order already"
    c0, c1 = len(view.pairs(was)), len(view.pairs(got))
    t0, t1 = len(was.turns), len(got.turns)
    f0, f1 = view.flushed(was) / 1000.0, view.flushed(got) / 1000.0
    out = []
    if c1 != c0:
        out.append(f"{c1} filament change{'s' if c1 != 1 else ''} instead of {c0}")
    if t1 != t0:
        out.append(f"{t1} turns instead of {t0}")
    if f0 - f1 > 0.05:
        out.append(f"{(f0 - f1) * getattr(view, 'density', 1.24):.1f} g less flushed")
    if view.moving and len(grouping.shaken(view.items, view.parts, got)) < len(grouping.shaken(view.items, view.parts, was)):
        out.append("the tall, thin parts last")
    if was.blocked is not None and got.blocked is None:
        out.append("the head clears every layer")
    return "Best order: " + (", ".join(out) if out else "light colors before dark ones")


def told(view: View, todo, order: list) -> dict:
    """What the plan comes to, for the tab: in one go or in steps, why, and the steps themselves."""
    groups = view.groups
    return {"steps": len(todo.turns), "ok": todo.whole, "firsts": todo.firsts, "text": grouping.why(groups, todo), "blocked": grouping.blocked(groups, todo),
            "inside": grouping.inside(groups, todo),
            "shaky": grouping.shaking(view.items, groups, view.parts, todo) if view.moving else "", "runs": runs(view, todo, order)}


def runs(view: View, todo, order: list) -> list:
    """The plan's steps for the page: [group's place in the order, from, to (mm), filament, its parts, share of the material];
    the first ``todo.firsts`` of them are the first layers printed before the turns."""
    out, place = [], {g: n for n, g in enumerate(order)}
    for r in todo.runs[:600]:
        if r.group == PURGE:
            continue
        b, q = view.bodies[r.group], view.parts[r.group]
        a, z = b.zs[r.a] - view.step, b.zs[r.b - 1]
        top = [view.items[k].size[2] for k in q.parts]
        much = sum(view.items[k].amount * max(min(z, t) - a, 0.0) / max(t, 0.1) for k, t in zip(q.parts, top))
        out.append([place[q.group], round(a, 2), round(z, 2), q.tool, q.parts, round(much, 1)])
    return out


def flushing(matrix: str, multiplier: float, count: int, bambu: bool, prime: float, tower: bool = False, own: float | None = None):
    """How much a change from one filament to another flushes, mm3. ``prime``: on printers that prime at each change (0:
    none). ``tower``: with a prime tower Orca flushes 100 mm3 at least on Bambu's printers. ``own``: what By group's own
    changes flush there, without a tower (``flush.needed``); mm the printer pushes out while it loads."""
    try:
        m = [float(v) for v in str(matrix or "").replace(";", ",").split(",") if v.strip()]
    except ValueError:
        m = []
    size = count if 0 < count * count <= len(m) and len(m) % (count * count) == 0 else int(round(len(m) ** 0.5)) if m else 0
    by = multiplier or 1.0
    if bambu and own is not None:
        return lambda a, b: 0.0 if a == b else needed(m[a * size + b] * by if a < size and b < size and size * size <= len(m) else 0.0, own)
    if bambu and size and size * size <= len(m):
        least = 100.0 if tower else 0.0
        return lambda a, b: 0.0 if a == b else max(m[a * size + b] * by, least) if a < size and b < size else least
    return lambda a, b: 0.0 if a == b else prime
