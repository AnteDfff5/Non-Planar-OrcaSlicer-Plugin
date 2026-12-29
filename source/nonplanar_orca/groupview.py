"""The By group tab's picture of the plate: the parts from above, their groups, and how the head gets round them.

Reads the parts as they stand in Orca (names, places, filaments, meshes) and asks :mod:`.groups` and :mod:`.groupplan`
the questions the export asks about the G-code. Orca's model is read on its UI thread (:func:`read_plate`); the head
check (:class:`Look`, :func:`check`), the best order (grouporder.py) and the places for the parts (groupplace.py) run on
a thread of their own. Parts whose layers bend (:data:`BENT`) are looked at in those layers (:func:`settle`). Supports and
brims are only known in the G-code, so the export's answer can be a step more careful.
"""

from __future__ import annotations

import hashlib
import json
import math
import re

import numpy as np

import orca

from . import cutplanes, grouporder, ownership
from . import groups as grouping
from .cutplanes import decimate
from .geometry.mesh import Mesh
from .geometry.raster import Grid, rasterize
from .groupplan import PURGE, Body, Clearance, Purge, head_for_groups
from .gcode import start
from .grouporder import View, told
from .notify import trace
from .tool import _mat, filament_colours, filament_names

#: how fine the head check looks at the plate from above (mm)
RES = 1.0
#: at most this many heights per plate in the head check
STEPS = 160
_PAD = 55.0
#: triangles the tab's 3D view gets for all parts together, and at most for one
FACES, FACES_EACH = 60000, 12000
#: outlines and height maps of parts seen before, by what they were made of
_CACHE: dict = {}
#: modes whose layers bend through the whole part (the others lay flat ones, or bend a few at its top or underside)
BENT = ("tilted", "conical", "spherical", "conformal")
#: the layers of such parts seen before (fields.Field, None: flat after all), by what they were made of
_FIELDS: dict = {}


def _bundle():
    b = orca.host.preset_bundle
    return b() if callable(b) else b


def config(key: str):
    """One of Orca's current settings as text ("" if it has none by that name)."""
    try:
        v = _bundle().full_config_value(key)
    except Exception:
        return ""
    if isinstance(v, (list, tuple)):
        return ",".join("x".join(f"{float(q):g}" for q in p) if isinstance(p, (list, tuple)) else str(p) for p in v)
    return "" if v is None else str(v)


def number(key: str, default: float = 0.0) -> float:
    m = re.match(r"\s*\"?(-?[\d.]+)", config(key))
    try:
        return float(m.group(1)) if m else default
    except ValueError:
        return default


def bed_box(area: str) -> tuple | None:
    """(x0, y0, x1, y1) of Orca's ``printable_area`` ("0x0,256x0,256x256,0x256")."""
    try:
        P = np.array([[float(a) for a in q.split("x")] for q in str(area or "").replace(";", ",").split(",") if "x" in q])
    except ValueError:
        return None
    return (*P.min(axis=0).tolist(), *P.max(axis=0).tolist()) if P.ndim == 2 and P.shape[0] >= 3 and P.shape[1] == 2 else None


def _columns(count: int) -> int:
    """How many plates Orca puts side by side."""
    r = math.sqrt(count)
    return round(r) + 1 if r > round(r) else round(r)


def plate_of(centres: list, bed: tuple, index: int) -> tuple:
    """(the corner of the plate shown in Orca, which of the parts stand on it). Plates lie side by side in Orca's world,
    1.2 beds apart, in rows going down; how many there are isn't told, so it's the fewest that hold every part."""
    w, d = bed[2] - bed[0], bed[3] - bed[1]
    cells = [(math.floor(x / (1.2 * w)), math.floor(-(y - bed[3]) / (1.2 * d))) for x, y in centres]
    cells = [c if c[0] >= 0 and c[1] >= 0 else None for c in cells]
    seen = {c for c in cells if c}
    index = max(int(index), 0)
    for count in range(max(index + 1, 1), 200):
        cols = _columns(count)
        if all(i < cols and j * cols + i < count for i, j in seen):
            row, col = divmod(index, cols)
            return (col * 1.2 * w, -row * 1.2 * d), [k for k, c in enumerate(cells) if c == (col, row)]
    return (0.0, 0.0), list(range(len(centres)))


def _filament_of(mo, vols) -> tuple:
    """(the filament most of the part prints in, 0-based; whether it has others too)."""
    def of(o, how):
        try:
            v = how(o)
            v = v[0] if isinstance(v, (list, tuple)) and v else v
            return int(float(str(v).strip().strip('"') or 0))
        except Exception:
            return 0

    main = of(mo, lambda o: o.config_value("extruder")) or 1
    amount: dict = {}
    for vol, size in vols:
        n = of(vol, lambda o: o.extruder_id()) or of(vol, lambda o: o.config_value("extruder")) or main
        amount[n] = amount.get(n, 0.0) + size
    try:
        painted = bool(mo.is_mm_painted())
    except Exception:
        painted = False
    best = max(sorted(amount), key=lambda n: amount[n]) if amount else main
    for vol in mo.volumes():  # a modifier in a filament of its own, as cut pieces need it
        try:
            painted = painted or bool(vol.is_modifier()) and (of(vol, lambda o: o.extruder_id()) or best) != best
        except Exception:
            pass
    return max(best, 1) - 1, len(amount) > 1 or painted


def _outline(mesh: Mesh) -> tuple:
    """The part's shadow on the bed as rings of points, a spot well inside it for its number, and what touches the bed:
    ((wide, deep), mm2)."""
    import shapely

    lo, hi = mesh.bounds
    res = max(float(max(hi[0] - lo[0], hi[1] - lo[1])) / 90.0, 0.2)
    grid = Grid.around(lo[0], lo[1], hi[0], hi[1], res)
    on = np.isfinite(rasterize(mesh, grid, "top")[0])
    low = rasterize(mesh, grid, "bottom")[0]
    jj, ii = np.nonzero(np.isfinite(low) & (low < lo[2] + 0.3))
    foot = ((float(np.ptp(ii) + 1) * res, float(np.ptp(jj) + 1) * res), len(jj) * res * res) if len(jj) else ((res, res), res * res)
    rows = []
    for j in range(grid.ny):
        edge = np.flatnonzero(np.diff(np.concatenate([[0], on[j].astype(np.int8), [0]])))
        for a, b in zip(edge[::2].tolist(), edge[1::2].tolist()):
            rows.append(shapely.box(grid.x0 + a * res, grid.y0 + j * res, grid.x0 + b * res, grid.y0 + (j + 1) * res))
    if not rows:
        return [[[float(lo[0]), float(lo[1])], [float(hi[0]), float(lo[1])], [float(hi[0]), float(hi[1])], [float(lo[0]), float(hi[1])]]], \
            (float(lo[0] + hi[0]) / 2, float(lo[1] + hi[1]) / 2), foot
    g = shapely.union_all(rows).simplify(0.9 * res)
    out = []
    for p in getattr(g, "geoms", [g]):
        for ring in (p.exterior, *p.interiors):
            out.append([[round(float(x), 2), round(float(y), 2)] for x, y in list(ring.coords)[:-1]])
    big = max(getattr(g, "geoms", [g]), key=lambda q: q.area)
    spot = big.representative_point().coords[0]
    mid = shapely.Point((lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2)
    if mid.buffer(max(hi[0] - lo[0], hi[1] - lo[1]) / 8).within(big):
        spot = mid.coords[0]
    return out, (float(spot[0]), float(spot[1])), foot


def _part_mesh(mo, inst) -> tuple:
    """(the mesh as the instance stands on the bed, [(volume, its size)], what it was made of)."""
    at = _mat(inst.matrix())
    turn = at.copy()
    turn[:3, 3] = 0.0
    vols, meshes, key = [], [], [np.round(turn[:3, :3], 5).tobytes()]
    for vol in mo.volumes():
        try:
            if not vol.is_model_part():
                continue
        except Exception:
            pass
        tm = vol.mesh()
        m = _mat(vol.matrix())
        v = np.asarray(tm.vertices(), dtype=np.float64).reshape(-1, 3)
        f = np.asarray(tm.triangles(), dtype=np.int64).reshape(-1, 3)
        part = Mesh(v, f).transformed(turn @ m)
        vols.append((vol, abs(part.volume())))
        meshes.append(part)
        key.append((len(v), len(f), np.round(m, 5).tobytes(), round(vols[-1][1], 3)))
    mesh = Mesh.concat(meshes) if meshes else Mesh.empty()
    return mesh, vols, tuple(key), at[:3, 3]


class Plate:
    """The parts standing on the plate shown in Orca."""

    def __init__(self):
        self.bed: tuple | None = None
        self.origin = (0.0, 0.0)
        self.items: list = []  # groups.Item, places as on the bed
        self.meshes: list = []  # (mesh about the instance's origin, where that stands on the bed)
        self.models: list = []  # Orca's ModelObject of each, and how the instance turns it
        self.bent: list = []  # what its layers are made of where they bend (settle()), else None
        self.mixed: list = []
        self.outlines: list = []
        self.shapes: list = []  # a name for each part's mesh: copies have the same
        self.spots: list = []
        self.elsewhere = 0  # parts on other plates or beside the bed
        self.settings: dict = {}
        self.offsets: list = []  # each part's position as Orca's Move panel shows it
        self.colours: list = []
        self.starts: list = []  # filaments the print can start with, whichever Orca picks
        self.stamp: tuple = ()

    def box(self) -> tuple:
        if self.bed:
            return self.bed
        xs = [it.x + s * it.size[0] / 2 for it in self.items for s in (-1, 1)] or [0.0, 200.0]
        ys = [it.y + s * it.size[1] / 2 for it in self.items for s in (-1, 1)] or [0.0, 200.0]
        return min(xs) - 10, min(ys) - 10, max(xs) + 10, max(ys) + 10


def _shown(model) -> int:
    try:
        i = model.current_plate_index
        return int(i() if callable(i) else i)
    except Exception:
        return 0


def stamp() -> tuple:
    """What tells one state of the plate from another, without looking at the meshes (on Orca's UI thread)."""
    model, out = orca.host.model(), []
    for mo in model.objects():
        try:
            own = str(mo.config_value("extruder"))
        except Exception:
            own = ""
        vols = len(list(mo.volumes()))
        for inst in mo.instances():
            on = getattr(inst, "printable", True)
            out.append((str(inst.id()), np.round(_mat(inst.matrix()), 3).tobytes(), own, vols, bool(on() if callable(on) else on)))
    return _shown(model), tuple(out), *(config(k) for k in ("printable_area", "layer_height", "filament_colour",
                                                           "enable_prime_tower", "wipe_tower_x", "wipe_tower_y"))


def read_plate() -> Plate:
    """The plate as Orca has it now (on Orca's UI thread)."""
    out = Plate()
    out.stamp = stamp()
    out.settings = {k: number(k) for k in ("layer_height", "initial_layer_print_height", "extruder_clearance_height_to_rod",
                                           "extruder_clearance_dist_to_rod", "extruder_clearance_radius", "nozzle_height",
                                           "machine_load_filament_time", "machine_unload_filament_time",
                                           "machine_tool_change_time", "prime_tower_width", "prime_volume", "enable_prime_tower",
                                           "wipe_tower_x", "wipe_tower_y", "flush_multiplier", "grab_length")}
    out.settings["density"] = number("filament_density", 1.24) or 1.24
    for k in ("printer_structure", "printer_model", "bed_exclude_area", "first_layer_print_sequence", "flush_volumes_matrix"):
        out.settings[k] = config(k).strip().strip('"')
    if config("enable_prime_tower").strip().strip('"').lower() == "true":  # (some builds say so)
        out.settings["enable_prime_tower"] = 1.0
    out.bed = bed_box(config("printable_area"))
    model = orca.host.model()
    found, models, seen = [], [], set()
    for mo in model.objects():
        for inst in mo.instances():
            try:
                if not (inst.printable() if callable(inst.printable) else inst.printable):
                    continue
            except AttributeError:
                pass
            mesh, vols, key, at = _part_mesh(mo, inst)
            if not len(mesh.faces):
                continue
            seen.add(key)
            if key not in _CACHE:
                _CACHE[key] = _outline(mesh)
            lo, hi = mesh.bounds
            tool, mixed = _filament_of(mo, vols)
            foot = _CACHE[key][2]
            found.append((grouping.Item(str(mo.name), str(inst.id()), str(mo.id()), float(at[0] + (lo[0] + hi[0]) / 2),
                                        float(at[1] + (lo[1] + hi[1]) / 2), tuple(float(v) for v in hi - lo), tool,
                                        float(sum(s for _v, s in vols)), foot[0], foot[1]), mesh, at, mixed, _CACHE[key],
                          hashlib.sha1(repr(key).encode()).hexdigest()[:12]))
            models.append((mo, _mat(inst.matrix())[:3, :3]))
    for k in [k for k in _CACHE if k not in seen]:
        del _CACHE[k]
    here = list(range(len(found)))
    if out.bed and found:
        out.origin, here = plate_of([(f[0].x, f[0].y) for f in found], out.bed, _shown(model))
    out.elsewhere = len(found) - len(here)
    ox, oy = out.origin
    for k in here:
        it, mesh, at, mixed, (rings, spot, _foot), shape = found[k]
        it.x, it.y = it.x - ox, it.y - oy
        z = -float(mesh.bounds[0][2])  # Orca drops parts to the bed
        out.items.append(it)
        out.meshes.append((mesh, (float(at[0]) - ox, float(at[1]) - oy, z)))
        out.models.append(models[k])
        out.mixed.append(mixed)
        out.shapes.append(shape)
        out.offsets.append((float(at[0]), float(at[1])))
        out.spots.append((spot[0] + float(at[0]) - ox, spot[1] + float(at[1]) - oy))
        out.outlines.append([[[round(x + float(at[0]) - ox, 2), round(y + float(at[1]) - oy, 2)] for x, y in r] for r in rings])
    out.colours = _colours()
    if bambu(out) and out.items:
        out.starts = sorted(start.choices(config, loaded(out), {it.tool for it in out.items}))
    return out


def settle(p: Plate, cfg: dict) -> None:
    """Which parts print in bent layers with these settings, and what those are made of (on Orca's UI thread; the layers
    themselves come later, :func:`_field`)."""
    from .adapter import _kind, _wanted

    p.bent = []
    parts = ownership.here(orca.host.model().objects())
    planes = cutplanes.saved_objects(cfg.get("cut_planes"))
    for k, (mo, lin) in enumerate(p.models):
        try:
            eff = _wanted(ownership.mine(cfg, mo.name, int(mo.id()), parts, planes)[0], mo)[0]
            if eff["mode"] not in BENT:
                p.bent.append(None)
                continue
            up, turn, cuts = p.meshes[k][1][2], np.eye(4), []
            turn[:3, :3] = lin
            for vol in mo.volumes():
                if _kind(vol.name) == "cut":
                    tm = vol.mesh()
                    m = Mesh(np.asarray(tm.vertices(), dtype=np.float64).reshape(-1, 3), np.asarray(tm.triangles(), dtype=np.int64).reshape(-1, 3))
                    cuts.append((vol.name, m.transformed(turn @ _mat(vol.matrix())).translated(0.0, 0.0, up), vol))
            text = json.dumps([p.shapes[k], up, {q: v for q, v in eff.items() if q not in ("objects", "cut_planes", "by_group")},
                               [(n, np.round(m.bounds, 4).tolist()) for n, m, _v in cuts]], sort_keys=True, default=str)
            p.bent.append((hashlib.sha1(text.encode()).hexdigest(), eff, cuts, (lin, np.array([0.0, 0.0, up]))))
        except Exception as err:  # (the export looks again, at the G-code)
            trace(f"by group: {getattr(mo, 'name', '?')} is looked at in flat layers ({type(err).__name__}: {err})")
            p.bent.append(None)


def _field(p: Plate, k: int):
    """The part's layers where they bend, else None."""
    bent = p.bent[k] if k < len(p.bent) else None
    if bent is None:
        return None
    lh = p.settings["layer_height"] or 0.2
    key = (bent[0], lh)
    if key not in _FIELDS:
        from .adapter import part_field

        while len(_FIELDS) >= 64:
            _FIELDS.pop(next(iter(_FIELDS)))
        mesh, at = p.meshes[k]
        _FIELDS[key] = part_field(bent[1], mesh.translated(0.0, 0.0, at[2]), bent[2], bent[3], lh)
    return _FIELDS[key]


def _colours() -> list:
    colours = filament_colours()
    if not colours:
        try:
            one = _bundle().full_config_value("filament_colour")
            one = str(one[0] if isinstance(one, (list, tuple)) else one).split(";")[0].strip().strip('"')
            colours = [one] if re.match(r"#[0-9A-Fa-f]{6}", one) else []
        except Exception:
            colours = []
    return colours


def picture(p: Plate, groups: list) -> dict:
    """The plate and its groups for the page."""
    colours = p.colours
    n = max([len(colours)] + [it.tool + 1 for it in p.items])
    names = filament_names(max(n, 1))
    box = p.box()
    return {"bed": [round(v, 2) for v in box], "colours": colours + ["#888888"] * (n - len(colours)),
            "filaments": names + [""] * (n - len(names)), "elsewhere": p.elsewhere,
            "parts": [{"name": it.name, "id": it.uid, "x": round(it.x, 3), "y": round(it.y, 3),
                       "size": [round(v, 1) for v in it.size], "tool": it.tool, "mixed": m, "rings": r, "shaky": it.shaky and moves(p),
                       "spot": [round(v, 2) for v in q], "shape": s} for it, m, r, q, s in zip(p.items, p.mixed, p.outlines, p.spots, p.shapes)],
            "groups": [{"key": g.key, "name": g.name, "parts": g.parts, "tool": g.tool} for g in groups]}


def shapes(p: Plate, names: list) -> dict:
    """{name: {"v", "f"}}: the parts' meshes for the tab's 3D view, about the middle of their box, standing on z = 0."""
    out, most = {}, max(min(FACES // max(len(p.items), 1), FACES_EACH), 400)
    for k, name in enumerate(p.shapes):
        if name not in out and name in names:
            mesh = p.meshes[k][0]
            lo, hi = mesh.bounds
            few = decimate(mesh, most)
            out[name] = {"v": np.round(few.vertices - [(lo[0] + hi[0]) / 2, (lo[1] + hi[1]) / 2, lo[2]], 2).ravel().tolist(),
                         "f": np.asarray(few.faces).ravel().tolist()}
    return out


def _cells(mesh: Mesh, at: tuple, grid: Grid, step: float, fld=None) -> tuple:
    """(cell, height, step number) of the part's outline at every step, and a few cells inside it. ``fld``: its layers
    where they bend (fields.Field, from the part's own middle)."""
    m = mesh.translated(*at)
    top, bottom = rasterize(m, grid, "top")[0], rasterize(m, grid, "bottom")[0]
    on = np.isfinite(top)
    if not on.any():
        return (np.zeros(0, dtype=np.int64), np.zeros(0), np.zeros(0, dtype=np.int64))
    js, is_ = np.nonzero(on)
    j0, j1, i0, i1 = js.min(), js.max() + 1, is_.min(), is_.max() + 1
    T = top[j0:j1, i0:i1]
    B = np.where(np.isfinite(bottom[j0:j1, i0:i1]), bottom[j0:j1, i0:i1], 0.0)
    high = float(T[np.isfinite(T)].max())
    pieces = bool(getattr(fld, "segments", None))  # cut planes: layers that end at a cut
    if fld is not None:
        on = np.isfinite(T)
        x, y = np.meshgrid(grid.x0 + (np.arange(i0, i1) + 0.5) * grid.res - at[0], grid.y0 + (np.arange(j0, j1) + 0.5) * grid.res - at[1])
        high = float(fld.phi(x[on], y[on], T[on]).max())
        up = fld.z_of(x, y, 0.0)
    levels = np.arange(max(int(math.ceil(high / step - 1e-6)), 1))
    some = np.zeros(T.shape, dtype=bool)
    some[::6, ::6] = True
    cell, z, layer = [], [], []
    for k in levels.tolist():
        a, b = k * step, (k + 1) * step
        if pieces:  # each column's height in the piece it belongs to here, and only where that piece has the part there
            a, b = fld.z_of(x, y, a, phi_own=a + step / 2), fld.z_of(x, y, b, phi_own=a + step / 2)
        elif fld is not None:
            a, b = up, fld.z_of(x, y, b)
            up = b
        solid = (T > a + 1e-6) & (B < b - 1e-6)
        if pieces and solid.any():
            mid = 0.5 * (np.maximum(a, B)[solid] + np.minimum(b, T)[solid])
            solid[solid] = np.abs(fld.phi(x[solid], y[solid], mid) - (k + 0.5) * step) <= 0.5 * step + 1e-3
        q = np.pad(solid, 1)
        inside = q[:-2, 1:-1] & q[2:, 1:-1] & q[1:-1, :-2] & q[1:-1, 2:]
        jj, ii = np.nonzero(solid & (~inside | some))
        cell.append((jj + j0) * grid.nx + ii + i0)
        z.append(np.minimum(T[jj, ii], b if fld is None else b[jj, ii]))
        layer.append(np.full(len(jj), k))
    return np.concatenate(cell), np.concatenate(z), np.concatenate(layer)


def moves(p: Plate) -> bool:
    """The printer moves the bed under the parts (Orca calls it i3: the A1, Enders...)."""
    return p.settings.get("printer_structure", "").lower() == "i3"


def bambu(p: Plate) -> bool:
    return "bambu" in p.settings.get("printer_model", "").lower()


def on_tower(p: Plate) -> bool:
    """Every filament change primes on the prime tower."""
    return bool(p.settings.get("enable_prime_tower")) and not bambu(p) and len({it.tool for it in p.items}) > 1


def loaded(p: Plate) -> int:
    """The filament Orca's print starts with: as set for the first layer, else the one whose smallest part on the bed is
    the largest (Orca's rule, ToolOrdering), the lower number of equals."""
    used = sorted({it.tool for it in p.items})
    try:
        own = [int(v) - 1 for v in re.split(r"[,;]", p.settings.get("first_layer_print_sequence", "")) if v.strip()]
    except ValueError:
        own = []
    for t in own:
        if t in used:
            return t
    least = {t: min(it.base for it in p.items if it.tool == t) for t in used}
    return max(used, key=lambda t: (round(least[t], 0), -t)) if used else 0


def flushing(p: Plate, own: bool = False):
    """How much a change from one filament to another flushes, mm3 (0 on printers that only prime). ``own``: By group's."""
    n = max(len(p.colours), max((it.tool for it in p.items), default=0) + 1)
    return grouporder.flushing(p.settings.get("flush_volumes_matrix", ""), p.settings.get("flush_multiplier") or 1.0, n, bambu(p),
                               (p.settings.get("prime_volume") or 45.0) if on_tower(p) else 0.0, bool(p.settings.get("enable_prime_tower")),
                               (p.settings.get("grab_length") or 0.0) if own else None)


class Look(View):
    """These parts in these groups, under this head, from their models."""

    def __init__(self, p: Plate, groups: list, clearance: dict | None, at: list | None = None, head=None):
        """``at``: other places for the parts, [(dx, dy)]; ``head``: as another Look has it."""
        self.p = p
        shift = at or [(0.0, 0.0)] * len(p.items)
        box, high = p.box(), max(it.size[2] for it in p.items)
        s = p.settings
        self.height = s["layer_height"] or 0.2
        step = max(self.height, high / STEPS)
        mid = np.array([[it.x + d[0], it.y + d[1]] for it, d in zip(p.items, shift)])
        half = np.array([it.size[:2] for it in p.items]) / 2
        lo, hi = np.minimum((mid - half).min(axis=0), box[:2]), np.maximum((mid + half).max(axis=0), box[2:])
        grid = Grid.around(lo[0], lo[1], hi[0], hi[1], RES if max(hi - lo) < 320 else 1.5, pad=_PAD)
        self.head = head or head_for_groups(clearance, s["extruder_clearance_height_to_rod"], s["extruder_clearance_dist_to_rod"],
                                    s["extruder_clearance_radius"], s["nozzle_height"])
        parts, bodies = grouping.pieces(p.items, groups), []
        for q in parts:
            got = [_cells(p.meshes[k][0], (p.meshes[k][1][0] + shift[k][0], p.meshes[k][1][1] + shift[k][1], p.meshes[k][1][2]),
                          grid, step, _field(p, k)) for k in q.parts]
            cell, z, layer = (np.concatenate([g[n] for g in got]) for n in range(3))
            there, layer = np.unique(layer, return_inverse=True)  # (a bent layer can miss the part)
            bodies.append(Body.of(cell, z, layer, [(k + 1) * step for k in there.tolist() or [0]]))
        super().__init__(p.items, groups, parts, bodies, Clearance(self.head, grid), grid)
        self.step, self.first, self.starts = step, loaded(p), frozenset(p.starts)
        self.spot = purge_box(p) if on_tower(p) else None
        self.flush, self.each, self.colours, self.moving, self.density = flushing(p, own=True), seconds(p), p.colours, moves(p), s.get("density", 1.24)

    def purge(self) -> Purge | None:
        if self.spot is None:
            return None
        g = self.grid
        i0, j0 = g.cell_of(self.spot[0], self.spot[1])
        i1, j1 = g.cell_of(self.spot[2], self.spot[3])
        jj, ii = np.mgrid[int(j0):int(j1) + 1, int(i0):int(i1) + 1]
        return Purge((jj * g.nx + ii).ravel(), self.height, self.p.settings["initial_layer_print_height"] or self.height)


def as_sliced(p: Plate, groups: list, cfg: dict) -> tuple | None:
    """(the groups' order, the check) of the last file made for these very parts and settings: what prints is what it says,
    supports and brims and all. None where parts have moved or settings have changed since."""
    from .adapter import SLICED

    was = SLICED[0]
    if not was or was["settings"] != grouping.same_settings(cfg) or len(was["items"]) != len(p.items) \
            or abs(was["height"] - (p.settings["layer_height"] or 0.2)) > 1e-6 or {g.key for g in groups} != set(was["order"]):
        return None
    here: dict = {}
    for n, it in enumerate(was["items"]):  # (lines run half a line inside the part, or beside it)
        k = next((k for k, q in enumerate(p.items) if k not in here.values() and q.name == it.name and q.tool == it.tool
                  and max(abs(q.x - it.x), abs(q.y - it.y), abs(q.size[0] - it.size[0]), abs(q.size[1] - it.size[1])) < 2.5
                  and abs(q.size[2] - it.size[2]) < 2.5), None)
        if k is None:
            return None
        here[n] = k
    return was["order"], {**was["check"], "runs": [[*r[:4], [here[k] for k in r[4]], r[5]] for r in was["check"]["runs"]], "sliced": True}


def purge_box(p: Plate) -> tuple:
    """About where the export puts its purge spot: in the middle of Orca's tower (its depth is only known once sliced)."""
    x, y, w = p.settings["wipe_tower_x"], p.settings["wipe_tower_y"], p.settings["prime_tower_width"] or 35.0
    cx, cy = x + min(w, 35.0) / 2, y + 10.0
    return cx - 11.0, cy - 11.0, cx + 11.0, cy + 11.0


def seconds(p: Plate) -> float:
    """What a filament change takes."""
    s = p.settings
    return s["machine_load_filament_time"] + s["machine_unload_filament_time"] + s["machine_tool_change_time"]


def _orca_changes(p: Plate, height: float) -> tuple:
    """(filament changes, mm3 flushed) of Orca's order: every layer prints each of its filaments once, the loaded one
    first."""
    of = flushing(p)
    tops = {t: max(it.size[2] for it in p.items if it.tool == t) for t in {it.tool for it in p.items}}
    levels = sorted(tops, key=lambda t: tops[t])
    n, volume = 0, 0.0
    for k in range(len(levels) - 1):  # between two part heights: the same filaments in every layer
        low = tops[levels[k - 1]] if k else 0.0
        count = int((tops[levels[k]] - low) / height + 0.5)
        here = levels[k:]
        n += count * (len(here) - 1)
        pairs = [of(a, b) for a in here for b in here if a != b]
        volume += count * (len(here) - 1) * sum(pairs) / len(pairs)
    return n, volume


def check(p: Plate, groups: list, clearance: dict | None, look: Look | None = None, order: list | None = None) -> dict:
    """What the export would do with these groups: in one go or in steps, why, and how many filament changes.
    ``order``: indices of ``groups``, first to print first (as they are)."""
    if len(groups) < 2:
        return {"steps": len(groups), "text": "", "ok": True}
    look = look or Look(p, groups, clearance)
    todo = look.plan(order)
    out = told(look, todo, order or list(range(len(groups))))
    if on_tower(p):
        if todo.purge_high:
            out["cant"] = "The parts stand too close to the prime tower to change filament group by group. Move the tower or the parts"
        elif any(p.mixed):
            out["cant"] = "A part has several filaments, and this printer primes each change on the prime tower, layer by layer"
        out["spot"] = [round(v, 1) for v in look.spot]
    before, was = _orca_changes(p, look.height)
    after, start = len(look.pairs(todo)), look.start(todo)
    first = next(look.tools[r.group] for r in todo.runs if r.group != PURGE)
    out.update(before=before, after=after, saves=max(before - after, 0) * look.each if not any(p.mixed) else 0.0, mixed=any(p.mixed),
               flush=[round(v / 1000.0 * look.density, 2) for v in (look.flushed(todo), was)],  # grams
               first=start if first != start and after else None)
    return out
