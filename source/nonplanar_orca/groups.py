"""By group: which parts print together, and in which order.

The settings page (parts on the plate) and the export (parts in the G-code) ask the same questions of the same
:class:`Item`, so the page shows what the file will do.

Settings (``by_group``): ``on``; ``pause``: the printer stops when a group is finished; ``first_layers``: the first
layers of all groups are printed before the first group goes on, in the groups' order; ``by``: color (the part's
filament) | shape (copies of one part) | manual;
``order``: the groups' keys, first to print first; ``best_order``: the tab puts the best one there (on unless an order of
the user's own is stored); ``groups`` (manual): ``[{"key", "name", "parts": [[name, instance
id, x, y], ...]}]``. x, y: the middle of the part's box on the bed.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field

BY = ("color", "shape", "manual")
#: a part's place in the file and on the page agree this well (mm): brims, line widths, layers cut off
NEAR = 1.0
#: a part this many times taller than its foot is narrow, and this tall (mm), shakes on a bed that moves
THIN, TALL = 5.0, 40.0


@dataclass
class Item:
    """One copy of one part."""

    name: str
    uid: str = ""  # Orca's id of the instance ("" where the file doesn't say)
    obj: object = None  # copies of one object share it
    x: float = 0.0  # the middle of its box
    y: float = 0.0
    size: tuple = (0.0, 0.0, 0.0)
    tool: int = 0  # the filament most of it prints in, 0-based
    amount: float = 0.0  # its volume, or its filament: only compared within one list
    foot: tuple | None = None  # what touches the bed: (wide, deep) mm
    base: float = 0.0  # the same, mm2
    model: tuple | None = None  # (wide, deep, tall, mm3) of the part's model, where only its G-code gave the rest

    @property
    def shaky(self) -> bool:
        """Tall on a narrow foot: a bed that moves under the finished part can shake it loose."""
        return bool(self.foot) and self.size[2] >= TALL and self.size[2] >= THIN * max(min(self.foot), 1.0)


@dataclass
class Group:
    key: str
    name: str
    parts: list = field(default_factory=list)  # indices into the items
    tool: int | None = None  # colour groups: their filament


def settings_of(cfg: dict) -> dict:
    """The stored ``by_group`` settings, whatever they hold."""
    raw = cfg.get("by_group") if isinstance(cfg, dict) else None
    raw = raw if isinstance(raw, dict) else {}
    by = str(raw.get("by") or "color")
    order = raw.get("order")
    groups = raw.get("groups")
    order = [str(k) for k in order] if isinstance(order, (list, tuple)) else []
    best = raw.get("best_order")
    return {"on": bool(raw.get("on")), "pause": bool(raw.get("pause")), "first_layers": bool(raw.get("first_layers")), "by": by if by in BY else "color", "order": order,
            "best_order": best if isinstance(best, bool) else not order,
            "groups": [g for g in groups if isinstance(g, dict)] if isinstance(groups, (list, tuple)) else []}


def same_settings(cfg: dict) -> str:
    """What of the plugin's settings decides how a plate prints by group, to tell whether two are the same: without the
    marks of whose settings are whose, and without an order where the best one is looked for."""
    by = settings_of(cfg)
    out = {k: v for k, v in cfg.items() if not k.startswith("_") and k not in ("by_group", "objects", "cut_planes")}
    for kind in ("objects", "cut_planes"):
        out[kind] = {k: {a: b for a, b in e.items() if not a.startswith("_")} for k, e in (cfg.get(kind) or {}).items()
                     if isinstance(e, dict) and not (isinstance(e.get("_part"), dict) and e["_part"].get("aside"))}
        out[kind] = {k: e for k, e in out[kind].items() if e}
    out["by_group"] = [by["by"], by["first_layers"], by["best_order"], [] if by["best_order"] else by["order"], by["groups"] if by["by"] == "manual" else []]
    return json.dumps(out, sort_keys=True, default=str)


def same_shape(a: Item, b: Item) -> bool:
    """Copies of one part: one object, or as tall and as much material, with one name or one outline."""
    if a.obj is not None and a.obj == b.obj:
        return True
    (*s, m), (*r, n) = (a.model, b.model) if a.model and b.model else ((*a.size, a.amount), (*b.size, b.amount))
    if abs(s[2] - r[2]) > 0.3 or abs(m - n) > 0.02 * max(m, n, 1e-9):
        return False
    if a.name == b.name:
        return True
    p, q = sorted(s[:2]), sorted(r[:2])
    return abs(p[0] - q[0]) <= 0.5 and abs(p[1] - q[1]) <= 0.5


def places(items: list, wanted: list) -> list:
    """For each wanted ``[name, id, x, y]`` the index of the item it means, or None. By the instance's id where both
    know it; else by name and place, wherever the plate lies: the shift most of them agree on."""
    ids = {it.uid: k for k, it in enumerate(items) if it.uid}
    out = [None] * len(wanted)
    rest = []
    for n, w in enumerate(wanted):
        try:
            name, uid, x, y = str(w[0]), str(w[1] or ""), float(w[2]), float(w[3])
        except (TypeError, ValueError, IndexError):
            continue
        k = ids.get(uid) if uid else None
        if k is not None and items[k].name == name:
            out[n] = k
        else:
            rest.append((n, name, x, y))
    if not rest:
        return out
    free = [k for k in range(len(items)) if k not in out]
    best, shift = 0, None
    for _n, name, x, y in rest:
        for k in free:
            if items[k].name != name:
                continue
            dx, dy = items[k].x - x, items[k].y - y
            hits = sum(any(items[q].name == nm and math.hypot(items[q].x - a - dx, items[q].y - b - dy) <= NEAR for q in free)
                       for _m, nm, a, b in rest)
            if hits > best or hits == best and shift is not None and math.hypot(dx, dy) < math.hypot(*shift):
                best, shift = hits, (dx, dy)
    if shift is None:
        return out
    for n, name, x, y in rest:
        near = [(math.hypot(items[k].x - x - shift[0], items[k].y - y - shift[1]), k) for k in free
                if items[k].name == name and k not in out]
        if near and min(near)[0] <= NEAR:
            out[n] = min(near)[1]
    return out


def make(items: list, cfg: dict) -> list:
    """The groups of these parts, first to print first; every part is in one of them."""
    if not items:
        return []
    by = cfg["by"]
    groups: list = []
    if by == "color":
        for t in sorted({it.tool for it in items}):
            groups.append(Group(str(t + 1), f"Filament {t + 1}", [k for k, it in enumerate(items) if it.tool == t], t))
    elif by == "shape":
        kinds: list = []
        for k, it in enumerate(items):
            for g in kinds:
                if same_shape(items[g[0]], it):
                    g.append(k)
                    break
            else:
                kinds.append([k])
        named = sorted((min(items[k].name for k in g), items[g[0]].size[2], g) for g in kinds)
        seen: dict = {}
        for name, _h, g in named:
            seen[name] = seen.get(name, 0) + 1
            label = name if seen[name] == 1 else f"{name} ({seen[name]})"
            groups.append(Group(label, label, g))
    else:
        taken: set = set()
        for n, g in enumerate(cfg["groups"]):
            found = [k for k in places(items, list(g.get("parts") or [])) if k is not None and k not in taken]
            taken |= set(found)
            key = str(g.get("key") or f"g{n + 1}")
            if found:
                groups.append(Group(key, str(g.get("name") or f"Group {n + 1}"), sorted(found)))
        rest = [k for k in range(len(items)) if k not in taken]
        if rest:
            groups.append(Group("rest", "Not in a group" if groups else "All parts", rest))
    rank = {k: n for n, k in enumerate(cfg["order"])}
    late = len(rank)
    return sorted(groups, key=lambda g: rank.get(g.key, late + (g.key == "rest")))


@dataclass
class Piece:
    """The parts of one group that print in one filament: a group's colours print one after the other too, as far as
    the head clears."""

    group: int
    parts: list
    tool: int


def pieces(items: list, groups: list) -> list:
    return [Piece(n, [k for k in g.parts if items[k].tool == t], t)
            for n, g in enumerate(groups) for t in sorted({items[k].tool for k in g.parts})]


def shaken(items: list, parts: list, todo) -> list:
    """The tall, thin parts that stand finished while others print: [(part, the pieces printed after it)]."""
    order = [r.group for r in todo.runs if r.group >= 0]
    out = []
    for n, q in enumerate(parts):
        if n not in order:
            continue
        end = len(order) - 1 - order[::-1].index(n)
        after = list(dict.fromkeys(order[end + 1:]))
        if after:
            out += [(k, after) for k in q.parts if items[k].shaky]
    return out


def shaking(items: list, groups: list, parts: list, todo) -> str:
    """The warning for them; "" when there is nothing to say."""
    found = shaken(items, parts, todo)
    if not found:
        return ""
    k = max((k for k, _a in found), key=lambda k: items[k].size[2] / max(min(items[k].foot), 1.0))
    names = list(dict.fromkeys(items[k].name for k, _a in found))
    others = f" (and {len(names) - 1} more like it)" if len(names) > 1 else ""
    return (f"{items[k].name} is tall and thin ({items[k].size[2]:.0f} mm on a {min(items[k].foot):.0f} mm foot){others} and "
            "stands finished while others print: the moving bed can shake it loose. Print its group last, or give it a brim")


def _names(groups: list, todo, a: int, b: int) -> tuple:
    """What to call two of the plan's bodies: their groups, or two colours of one."""
    g, h = todo.family[a], todo.family[b]
    if g != h:
        return groups[g].name, groups[h].name
    return f"one color of {groups[g].name}", "the others"


def blocked(groups: list, todo) -> str:
    """What no order of the groups lets the head clear; "" when there is nothing."""
    if todo.blocked is None:
        return ""
    a, b, deep = todo.blocked
    one, other = _names(groups, todo, a, b)
    return (f"The head can't clear {one} while it prints {other}, whatever the order: it would go "
            f"{deep:.1f} mm too deep (layers that aren't flat come down beside higher parts). Move them apart")


def why(groups: list, todo) -> str:
    """Why the groups take turns (groupplan.Plan), in a sentence or two; "" when each prints in one go."""
    if todo.whole:
        return ""
    out = f"The groups take turns in {len(todo.turns)} steps, as tall as the head clears"
    stops = [s for s in todo.stops if todo.family[s[0]] != todo.family[s[1]]]
    if stops:
        a, b, z, gantry = min(stops, key=lambda s: s[2])
        what = "the gantry (the beam over the bed)" if gantry else "the print head"
        out += (f": with {groups[todo.family[a]].name} printed higher than {z:.3g} mm, {what} would hit it while printing "
                f"{groups[todo.family[b]].name}")
    if any(s[3] for s in stops):
        return out + ". Parts taller than the gantry's height over the nozzle need rows of their own, front to back"
    return out + ". More room between the groups lets each print in one go"


def inside(groups: list, todo) -> str:
    """How the colours of a group take turns, where they do; "" when none has several."""
    out = []
    for n, g in enumerate(groups):
        own = [b for b, f in enumerate(todo.family) if f == n]
        runs = sum(r.group in own for r in todo.runs[todo.firsts:])
        if len(own) > 1:
            how = "one after the other" if runs <= len(own) else f"in {runs} turns"
            out.append(f"{g.name} prints its {len(own)} filaments {how}")
    return "Inside the groups: " + ", ".join(out) if out else ""
