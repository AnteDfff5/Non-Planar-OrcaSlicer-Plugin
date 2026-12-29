"""Which object each G-code label belongs to, and where each copy is.

Orca's label id is not the ``PrintObject.id()`` a plugin sees, so labels are
matched by name, then by the first printed layer (height and size of its
extrusion box), then by where the objects are on the plate. Each copy's XY
offset comes from its first layer's box against the object's own."""

from __future__ import annotations

import math

import numpy as np

from .scan import Ann, Moves, move_points
from .settings import ObjectTransform

#: features never measured for placement (they lie outside the object's outline)
FEATURE_SKIP = ("support", "brim", "skirt", "prime", "wipe", "custom")


def _size_err(b, ob) -> float:
    """Largest difference in width or depth between a box [z, x0, y0, x1, y1] and an object box."""
    return max(abs((b[3] - b[1]) - (ob[2] - ob[0])), abs((b[4] - b[2]) - (ob[3] - ob[1])))


def first_layer_boxes(mv: Moves, ann: list[Ann], names: set, moves=None) -> dict:
    """(name, label id) -> {copy: [z, x0, y0, x1, y1]}: the extrusion box of each
    label's lowest printed layer (labels with nothing measured get an empty dict), or among ``moves`` (indices)."""
    boxes: dict[tuple, list] = {}
    for k in (np.nonzero(mv.de > 0)[0] if moves is None else moves).tolist():
        a = ann[int(mv.line[k])]
        if a.obj is None or a.obj[0] not in names or any(t in a.feature.lower() for t in FEATURE_SKIP):
            continue
        s, e = mv.start[k], mv.end[k]
        if abs(e[0] - s[0]) < 1e-9 and abs(e[1] - s[1]) < 1e-9:
            continue  # a prime: Orca writes it where the next feature starts, before its tag
        key = a.obj
        b = boxes.get(key)
        if b is None or a.layer_z < b[0] - 1e-3:
            b = boxes[key] = [a.layer_z, math.inf, math.inf, -math.inf, -math.inf]
        elif a.layer_z > b[0] + 1e-3:
            continue
        pts = move_points(int(mv.arc[k]), mv.ij[k], s, e, 0.5) if mv.arc[k] else np.array([s[:2], e[:2]])
        b[1], b[2] = min(b[1], float(pts[:, 0].min())), min(b[2], float(pts[:, 1].min()))
        b[3], b[4] = max(b[3], float(pts[:, 0].max())), max(b[4], float(pts[:, 1].max()))
    labels: dict[tuple, dict] = {}
    for (name, lid, copy), b in boxes.items():
        labels.setdefault((name, lid), {})[copy] = b
    for a in ann:
        if a.obj is not None and a.obj[0] in names:
            labels.setdefault((a.obj[0], a.obj[1]), {})
    return labels


class MatchError(ValueError):
    pass


def match_labels(labels: dict, by_name: dict[str, list[ObjectTransform]], ids: dict | None = None,
                 flat: list[ObjectTransform] = ()) -> dict:
    """(name, label id) -> transform. Raises :class:`MatchError` when objects that
    share a name can't be told apart (the export must not guess). ``ids``: each label's
    instance ids, where the file has them (Bambu's): they say it outright. ``flat``: parts the plugin leaves as Orca
    sliced them; one of these with the name of a bent one takes its own label, which is left out of the answer."""
    ids, bent = ids or {}, by_name
    by_name = {n: objs + [f for f in flat if f.name == n] for n, objs in bent.items()}
    out: dict = {}
    cand: dict = {}  # label -> [(transform, [offset - world position per instance])]
    for key, copies in labels.items():
        opts = cand[key] = []
        if not copies:
            continue
        c0 = copies[min(copies)]
        same = by_name.get(key[0], [])
        alone = len(same) == 1 and sum(1 for k in labels if k[0] == key[0]) == 1
        for o in same:
            ob = o.first_layer_bbox
            if ob is None or (o.first_layer_z is not None and abs(c0[0] - o.first_layer_z) > 2e-3):
                continue
            if _size_err(c0, ob) > 0.3 and not alone:  # alone, it keeps its (warned) placement
                continue
            dx, dy = 0.5 * ((c0[1] - ob[0]) + (c0[3] - ob[2])), 0.5 * ((c0[2] - ob[1]) + (c0[4] - ob[3]))
            opts.append((o, [(dx - wx, dy - wy) for wx, wy in (o.world_xy or [])]))
    # the plate's origin: the delta most labels agree on (G-code XY = plate XY + origin, the same for all)
    deltas = [d for opts in cand.values() for _o, ds in opts for d in ds]
    origin, best = None, -1
    for d in deltas:
        n = sum(1 for e in deltas if math.hypot(e[0] - d[0], e[1] - d[1]) < 1.0)
        if n > best:
            best, origin = n, d

    def cost(ds):
        if origin is None or not ds:
            return math.inf
        return min(math.hypot(d[0] - origin[0], d[1] - origin[1]) for d in ds)

    def refuse(name):
        raise MatchError(f"several objects are named {name!r} and the plugin can't tell which is which; give them "
                         "unique names (right click > Rename) and slice again")

    for name in sorted({k[0] for k in cand}):
        keys = sorted(k for k in cand if k[0] == name)
        objs = by_name.get(name, [])
        if len(keys) == 1 and len(objs) == 1:
            out[keys[0]] = objs[0]
            continue
        used: set = set()
        for k in keys:
            mine = [o for o in objs if o.instance_ids & ids.get(k, set())]
            if len(mine) == 1 and id(mine[0]) not in used:
                out[k] = mine[0]
                used.add(id(mine[0]))
        if used:  # the ids are the plugin's: a label with others is of a part it didn't see sliced
            keys = [k for k in keys if k in out or not ids.get(k)]
        pairs = [(cost(ds), -o.seq, k, o) for k in keys if k not in out for o, ds in cand[k] if id(o) not in used]
        pairs = [p for p in pairs if p[0] == math.inf or p[0] <= 3.0]  # elsewhere on the plate: not this one
        blind = [p for p in pairs if p[0] == math.inf]
        if any(sum(1 for q in blind if q[2] == p[2]) > 1 for p in blind) or \
                any(sum(1 for q in blind if q[3] is p[3]) > 1 for p in blind):
            refuse(name)  # without plate positions two fitting objects (or labels) can't be told apart
        pairs.sort(key=lambda p: (p[0], p[1]))
        for _c, _s, k, o in pairs:
            if k not in out and id(o) not in used:
                out[k] = o
                used.add(id(o))
        for k in keys:
            if k not in out and any(id(o) not in used for o, _ds in cand[k]):
                refuse(name)
        # an object with non-planar work left without a label while a label of its name is left over:
        # it would print in Orca's flat plan, which for tilted layers is not the part at all
        if any(id(o) not in used and o.has_work for o in objs) and any(k not in out for k in keys):
            raise MatchError(f"the plugin couldn't match the objects named {name!r} to the G-code (first layer at "
                             "another height or size than it sliced); give them unique names (right click > Rename) "
                             "and slice again")
    return {k: o for k, o in out.items() if not any(o is f for f in flat)}


def place(labels: dict, matched: dict) -> list[str]:
    """Set each copy's offset from its first layer's box; warnings for size mismatches."""
    warnings = []
    for (name, lid), copies in labels.items():
        o = matched.get((name, lid))
        if o is None or o.first_layer_bbox is None:
            continue
        ob = o.first_layer_bbox
        for copy, b in copies.items():
            err = _size_err(b, ob)
            if err > 0.2:
                warnings.append(f"object {name!r} copy {copy}: first-layer size differs by {err:.2f} mm; placement may be off")
            o.offsets[copy] = (0.5 * ((b[1] - ob[0]) + (b[3] - ob[2])), 0.5 * ((b[2] - ob[1]) + (b[4] - ob[3])))
    return warnings
