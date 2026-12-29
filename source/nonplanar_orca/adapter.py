"""The OrcaSlicer slicing-pipeline capability: glue between Orca and the core.

Steps used:

``posSlice``
    The object's mesh in Orca's slicing frame; then either the flat layers are
    cut back under curved tops, or every layer outline is replaced by its
    layer-space section of a layer field (tilted, conical, conformal, waves).
``posIroning``
    The last hook before Orca plans supports: each layer gets its *support
    view* (the part's real shape) for Orca's support step.
``posSupportMaterial``
    The outlines go back; the support checks are (re)built.
``posSimplifyPath``
    The first printed layer's box (to place each copy in the G-code), the
    object's notification; the outlines go back if the support step didn't run.
``psGCodePostProcess``
    The G-code rewrite (:mod:`.gcode`).

Orca acts only on ``FatalError`` while slicing (anything else is logged and
the slice goes on); at the G-code step a failure stops the export with its
message. Warnings reach the user through :func:`.notify.notify`.
"""

from __future__ import annotations

import json
import math
import re
import threading
import time
import traceback
from types import SimpleNamespace
from dataclasses import dataclass, field, replace

import numpy as np
import shapely
from shapely.geometry import MultiPolygon, Polygon

import orca

from . import config as cfgmod
from . import cutplanes, groups, heads, notes, ownership, plates, toolplan
from .collision import check_field_layers
from .curved_tops import CurvedTopsParams, CurvedTopsPlan, count_collisions, plan_curved_tops
from .fields import ConformalField, ConicalField, Field, SlantField, SphericalField, WaveField
from .gcode import PROCESSED_MARKER, GcodeRewriter, ObjectTransform, settings_from_config
from .gcode.settings import FLOW_SETTINGS, flow_ratios
from .geometry.mesh import Mesh, as_multipolygon
from .head import HeadEnvelope, head_from_clearance
from .notify import no_bytecode, notify, short, trace
from .nozzles import Nozzles, feature_getter, main_region, nozzle_range, region_filament
from .planes import Segment, SegmentField, build_segment_field
from .regions import assign_filaments, filament_regions, segment_filaments, split_by_regions

Step = orca.slicing.Step

#: object key -> state, filled while slicing, read at export
REGISTRY: dict[str, "ObjectState"] = {}
SEQ = [0]  # slices counted: of two states that fit an object label equally well the newer wins
#: what the last slices did, for the settings window: object name -> planned (posSlice); the last G-code step
SEEN: dict[str, dict] = {}  # by model object id
LAST_GCODE: list = [None]
#: what the last file printed by group really does, for the By group tab (groupview.as_sliced)
SLICED: list = [None]
#: True once a G-code export has finished: the next posSlice starts a new "last slice" (SEEN and LAST_GCODE start over)
FRESH = [False]
_SEEN_LOCK = threading.Lock()


def _note_seen(ctx, mo, label: str, planes: int) -> None:
    """Put this object on the list of the slice being made (the settings window's "Last slice"): the objects of
    the print Orca is slicing (it hands the plugin their names), so an object that is no longer on the plate drops
    off, while one Orca didn't need to slice again stays. Without the print, a slice that begins after a finished
    export starts the list afresh."""
    try:
        here = [o.model_object() for o in ctx.print.objects()]
        ids, names = {_model_id(m) for m in here}, {m.name for m in here}
    except Exception:
        ids = names = None
    with _SEEN_LOCK:
        if ids is None:
            if FRESH[0]:
                SEEN.clear()
                LAST_GCODE[0] = None
        else:
            for gone in [i for i in SEEN if i not in ids]:
                del SEEN[gone]
            if LAST_GCODE[0] is not None and not set(LAST_GCODE[0].get("objects", ())) <= names:
                LAST_GCODE[0] = None
        FRESH[0] = False
        SEEN[_model_id(mo) or mo.name] = {"name": label, "planes": planes, "time": time.strftime("%H:%M")}


def slice_status() -> dict:
    """What Orca's last slices did with the plugin, per object (shown in the settings window)."""
    objs = []
    for i, seen in SEEN.items():
        st = next((s for s in REGISTRY.values() if s.model_id == i), None)
        objs.append({"name": seen["name"], "mode": st.mode if st is not None else "off", "planes": seen.get("planes", 0),
                     "time": seen.get("time", "")})
    return {"objects": objs, "gcode": LAST_GCODE[0]}


def _status_to_windows() -> None:
    """Tell open settings windows (on a short thread: never the UI from the slicing thread)."""
    def run():
        try:
            from .settings_panel import refresh_status

            refresh_status()
        except Exception:
            pass

    import threading

    threading.Thread(target=run, name="nonplanar-status", daemon=True).start()


def _nothing_to_do():
    """A G-code with nothing of the plugin's in it: the open windows hear of that slice too (the plate may have
    changed), and its status isn't the one before."""
    LAST_GCODE[0] = SLICED[0] = None
    FRESH[0] = True
    _status_to_windows()
    return orca.ExecutionResult.skipped("non-planar: nothing to post-process")


#: object name -> the warnings last shown for it (re-slicing with nothing new shows nothing again)
_SHOWN: dict[str, str] = {}
#: live capabilities (the Cut planes tool reads the main settings through them)
INSTANCES: list = []


class Refused(ValueError):
    """A designed refusal: the object prints flat and the user gets a warning."""


@dataclass
class ObjectState:
    key: str
    name: str
    mode: str  # off | planar | curved_tops | tilted | conformal | conical | spherical | waves | helical | overhangs
    curved_interface: object | None = None  # (grid, S, layers that bend): see _interface_surface
    helical: object | None = None  # (z_start, z_stop, transition layers, seam jump), object frame
    vase: float | None = None  # single wall, as Orca's Spiral vase: the first spiral layer's top, object frame
    vase_width: float = 0.0  # its wall's width (0: Orca's outer wall width)
    weave: tuple | None = None  # woven walls (Helical, Single wall off): (lowest, highest layer top, lane change mm)
    contouring: object | None = None  # (grid, H, max shift, thinnest): Z contouring of the plugin's layers
    raft: float = 0.0  # print_z - object-frame z
    layer_print_z: list[float] = field(default_factory=list)
    layer_heights: list[float] = field(default_factory=list)  # each layer's thickness, as Orca made it
    layer_field: Field | None = None
    plan: CurvedTopsPlan | None = None
    bottom_plan: object | None = None
    overhang_plan: object | None = None  # overhangs.OverhangPlan: arcs or waves the plugin prints itself
    first_layer_bbox: tuple | None = None
    first_layer_z: float | None = None
    layer_boxes: dict = field(default_factory=dict)  # a few layers higher up: print z -> box (plates.py)
    warnings: list[str] = field(default_factory=list)
    conformal_steps: tuple | None = None  # (notes, masks) held until the conformal top shells are planned
    skin_retyped: int = 0  # infill areas under the curved shells re-typed at posPrepareInfill
    bridge_air: dict = field(default_factory=dict)
    bridge_params: object | None = None
    wave: object | None = None
    wave_mode: str = "off"
    model_id: str | None = None
    seq: int = 0
    plate_models: frozenset | None = None  # model object ids of the plate this is on
    plate_ids: frozenset | None = None  # print object ids of that plate, and when Orca last worked on it
    plate_seq: int = 0
    instance_ids: frozenset = frozenset()  # as Bambu's G-code labels them
    frame: tuple | None = None  # (instance 3x3, object origin in the slicing frame), for saved cut planes
    world_xy: list = field(default_factory=list)  # the slicing frame's origin on the plate, per instance
    top: float = 0.0  # part height (object frame)
    model: tuple | None = None  # (wide, deep, tall, mm3) of the part as it stands: By group compares parts by it
    own_flow: dict = field(default_factory=dict)  # Orca's flow ratios set for this object alone: setting -> value
    mesh: Mesh | None = None  # field modes: for the support checks
    solid: object | None = None  # mesh.SolidColumns: support inside the part
    support_need: object | None = None  # support.SupportNeed: support holding nothing up
    support_key: tuple | None = None  # the support settings the checks were built for
    support_view_pending: bool = False  # sliced in this pass: the support view goes in after ironing
    support_saved: list | None = None  # the layer outlines while the support view is in
    support_real_shape: bool | None = None  # were Orca's supports last planned on the real shape?
    support_flat: bool = False  # ...flat, printed in the flat base layers?
    support_reslice: bool = False  # ...flat and re-sliced into the tilted layers (tree supports)?
    support_interleave: bool = False  # ...flat at Orca's heights, each piece before our layers reach it?
    filament: int = 0  # the filament (1-based) of most of the object's walls (0: not known)
    shift: tuple = (0.0, 0.0, 0.0)  # model frame (turned and scaled as on the plate) -> slicing frame
    copy_of: str = ""  # Orca sliced another part for this one too (a pasted copy): that part's key (R148)
    made_with: str = ""  # the settings it was sliced with (see _wanted)
    carriers: list = field(default_factory=list)  # toolplan.Carrier: patches that make Orca load the shells' filaments


# ----------------------------------------------------------------- utilities
def _scale() -> float:
    return orca.slicing.unscale(1)  # mm per scaled unit


def getter(ctx, obj=None):
    """``config_value`` asking the object first (settings changed for one object), then the print."""

    def get(key):
        if obj is not None:
            try:
                v = obj.config_value(key)
            except Exception:
                v = None
            if v is not None and str(v) != "":
                return v
        return ctx.config_value(key)

    return get


def _on(get, key) -> bool:
    return str(get(key) or "0").strip().lower() in ("1", "true")


def _num(get, key, default=0.0, nozzle=None) -> float:
    v = get(key)
    if v is None or str(v).strip() == "":
        return default
    s = str(v).split(",")[0].strip()
    try:
        if s.endswith("%"):
            return float(s[:-1]) / 100.0 * (nozzle or 1.0)
        return float(s)
    except ValueError:
        return default


def expolygon_to_shapely(ex) -> Polygon:
    sc = _scale()
    contour = np.asarray(ex.contour.as_array(), dtype=float) * sc
    holes = [np.asarray(h.as_array(), dtype=float) * sc for h in ex.holes]
    p = Polygon(contour, [h for h in holes if len(h) >= 3])
    return p if p.is_valid else shapely.make_valid(p)


def shapely_to_expolygons(geom) -> list:
    sc = _scale()
    out = []
    for p in as_multipolygon(geom).geoms:
        ext = np.asarray(p.exterior.coords)[:-1]
        if p.is_empty or p.area < 1e-6 or len(ext) < 3:
            continue
        holes = [np.round(np.asarray(r.coords)[:-1] / sc).astype(np.int64) for r in p.interiors if len(r.coords) > 3]
        out.append(orca.host.ExPolygon(np.round(ext / sc).astype(np.int64), holes))
    return out


def object_mesh(print_object) -> tuple[Mesh, list, np.ndarray]:
    """The model parts of a PrintObject in its slicing frame (XY box as Orca's,
    bottom at z = 0): (mesh, [(volume name, mesh, volume)], shift)."""
    mo = print_object.model_object()
    trafo = np.asarray(print_object.trafo(), dtype=np.float64)
    parts, named = [], []
    for vol in mo.volumes():
        tm = vol.mesh()
        m = Mesh(np.asarray(tm.vertices(), dtype=np.float64), np.asarray(tm.triangles(), dtype=np.int64)).welded()
        m = m.transformed(trafo @ np.asarray(vol.matrix(), dtype=np.float64))
        if vol.is_model_part():
            parts.append(m)
        named.append((vol.name, m, vol))
    mesh = Mesh.concat(parts)
    lo, hi = mesh.bounds
    bb, sc = print_object.bounding_box(), _scale()
    shift = np.array([0.5 * (bb[0] + bb[2]) * sc - 0.5 * (lo[0] + hi[0]),
                      0.5 * (bb[1] + bb[3]) * sc - 0.5 * (lo[1] + hi[1]), -lo[2]])
    return mesh.translated(*shift), [(n, m.translated(*shift), v) for n, m, v in named], shift


def model_size(print_object) -> tuple | None:
    """(wide, deep, tall, mm3) of a part as it stands on the plate, as the By group tab measures it."""
    try:
        trafo, lo, hi, mm3 = np.asarray(print_object.trafo(), dtype=np.float64), [], [], 0.0
        for vol in print_object.model_object().volumes():
            if vol.is_model_part():
                tm = vol.mesh()
                m = Mesh(np.asarray(tm.vertices(), dtype=np.float64), np.asarray(tm.triangles(), dtype=np.int64))
                m = m.transformed(trafo @ np.asarray(vol.matrix(), dtype=np.float64))
                lo, hi, mm3 = [*lo, m.bounds[0]], [*hi, m.bounds[1]], mm3 + abs(float(m.volume()))
        return (*(float(v) for v in np.max(hi, axis=0) - np.min(lo, axis=0)), mm3)
    except Exception:
        return None


def _is_negative(vol) -> bool:
    try:
        return bool(vol.is_negative_volume())
    except Exception:
        return False


def _shadow(mesh: Mesh):
    return shapely.MultiPoint(mesh.vertices[:, :2]).convex_hull if len(mesh.vertices) else None


def _union_shadows(named, test):
    out = None
    for name, m, vol in named:
        if test(name, vol):
            s = _shadow(m)
            out = s if out is None else out.union(s)
    return out


def cut_from_modifier(name: str, mesh: Mesh) -> Segment:
    """A cut plane from an ``np:cut`` modifier: its thinnest axis is the normal, its shadow the footprint."""
    v = mesh.vertices
    c = v.mean(axis=0)
    n = np.linalg.eigh(np.cov((v - c).T))[1][:, 0]
    return Segment(origin=tuple(c), normal=tuple(n if n[2] >= 0 else -n), footprint=_shadow(mesh), name=name)


def head_for(eff) -> HeadEnvelope | None:
    """The measured print head (None: envelope radius 0, no head model)."""
    return head_from_clearance(eff.get("clearance"))


@dataclass
class Export:
    """What the plugin makes of a sliced file."""

    gcode: str | None  # None: as Orca wrote it
    summary: str
    took: str  # its print time, as the summary ends
    warnings: list
    objects: list
    numbers: dict | None  # By group: each group's
    notes: list  # the warnings and the parts' own


#: one file at a time: the preview tab and an export can want the same parts at once
_REWRITING = threading.Lock()


# --------------------------------------------------------------- capability
class NonPlanarCapability(orca.slicing.SlicingPipelineCapabilityBase):
    def __init__(self):
        super().__init__()
        self.reslice_thread = None  # the preset write that makes Orca slice again (support-only re-runs)
        INSTANCES.append(self)
        del INSTANCES[:-4]

    def get_name(self):
        return "Non-planar"

    def get_default_config(self):
        return cfgmod.DEFAULTS

    def has_config_ui(self):
        return True

    def get_config_ui(self):
        try:
            from .settings_panel import page_for_dialog

            return page_for_dialog(self._config())
        except Exception:  # Orca falls back to its JSON editor
            return ""

    def execute(self, ctx):
        step = ctx.step
        heavy = step in (Step.posSlice, Step.posSupportMaterial, Step.psGCodePostProcess)
        t0, what = time.monotonic(), _step_label(step, ctx)
        if heavy:
            trace(f"{what}: started")
        try:
            with no_bytecode():
                return self._execute(ctx, step)
        except Exception as exc:  # never take Orca down with us
            # while slicing only FatalError stops Orca (anything else leaves a half-converted object);
            # at the G-code step either stops the export with the message
            status = orca.PluginResult.RecoverableError if step == Step.psGCodePostProcess else orca.PluginResult.FatalError
            return orca.ExecutionResult.failure(status, f"non-planar: {type(exc).__name__}: {exc}",
                                                traceback.format_exc(limit=6))
        finally:
            dt = time.monotonic() - t0
            if heavy or dt > 1.0:
                trace(f"{what}: {dt:.1f} s")

    def _execute(self, ctx, step):
        if step != Step.psGCodePostProcess:
            _touch_plate(ctx)
        if step == Step.posSlice:
            return self._on_slice(ctx)
        if step == Step.posIroning:  # the last hook before Orca plans supports
            res = self._on_toolpaths(ctx, final=False)
            self._support_view_in(ctx)
            return res
        if step == Step.posSupportMaterial:
            return self._on_supports(ctx)
        if step == Step.posSimplifyPath:  # never export with the support view in
            self._support_view_out(ctx, late=True)
            return self._on_toolpaths(ctx, final=True)
        if step == Step.posPrepareInfill:
            return self._on_prepare_infill(ctx)
        if step in (Step.posInfill, Step.posContouring):
            return self._on_toolpaths(ctx, final=False)
        if step in (Step.psWipeTower, Step.psSkirtBrim):  # every part is sliced: the first steps that see them all
            _share_copies(ctx, self._config(ctx))
        if step == Step.psGCodePostProcess:
            return self._on_gcode(ctx)
        return orca.ExecutionResult.success()

    def _config(self, ctx=None) -> dict:
        """The settings: what the Non-planar window saved in the process preset being sliced
        (read from the slice itself, whatever plugin key Orca filed it under), else the plugin's
        own (Plugins > Configure). Settings that can't be read give the defaults with ``_error``
        set: slicing stops with that message."""
        raw = None
        if ctx is not None:
            try:
                from . import presetstore

                data = presetstore.decode(ctx.config_value(presetstore.KEY))
                entry = presetstore.our_entry(data) if isinstance(data, list) else None
                if entry and isinstance(entry.get("cap_config"), dict):
                    raw = entry["cap_config"]
            except Exception:
                raw = None
            self._ctx_raw = raw
        else:
            raw = getattr(self, "_ctx_raw", None)
        if raw is None:
            try:
                raw = self.get_config()
            except Exception:
                raw = "{}"
        try:
            cfg = cfgmod.load(raw)
            return heads.resolve(cfg, heads.of_printer(ctx.config_value), note=True) if ctx is not None else cfg
        except (ValueError, TypeError) as exc:
            cfg = cfgmod.load(None)
            cfg["_error"] = f"the Non-planar settings can't be read ({exc}); fix them in the Non-planar settings panel"
            return cfg

    # ------------------------------------------------------------ posSlice
    def _on_slice(self, ctx):
        obj = ctx.object
        if obj is None:
            return orca.ExecutionResult.success()
        cfg = self._config(ctx)
        if cfg.get("_error"):
            return orca.ExecutionResult.failure(orca.PluginResult.FatalError, "non-planar: " + cfg["_error"])
        mo = obj.model_object()
        key = f"{mo.name}#{obj.id()}"
        parts = _parts(ctx, mo)
        label = ownership.titles(parts).get(int(mo.id()), mo.name)
        cfg = _for_this_part(cfg, mo, parts)
        own = cfgmod.own_settings(cfg, mo.name)
        eff, directives, notes_, made_with = _wanted(cfg, mo)
        n_planes = len([p for p in ((eff["_planes"] or {}).get("planes") or []) if isinstance(p, dict) and p.get("enabled", True) is not False])
        _note_seen(ctx, mo, label, n_planes)
        REGISTRY.pop(key, None)
        plate = _plate_models(ctx)
        _forget_earlier(mo, key, plate, _project_models(ctx))
        if eff["mode"] == "off":
            SEQ[0] += 1  # remembered too: the export must not take another plate's part of this name for it (R129)
            REGISTRY[key] = ObjectState(key=key, name=mo.name, mode="off", model_id=_model_id(mo), seq=SEQ[0], made_with=made_with,
                                        instance_ids=plates.instance_ids(mo), model=model_size(obj))
            _touch_plate(ctx)
            if (cfg.get("mode") == "off" and cfgmod.explicit_mode(directives, own) is None and not _OFF_NOTED
                    and not groups.settings_of(cfg)["on"]):
                _OFF_NOTED.append(True)  # once per session: the plugin is selected, but no mode was picked
                notify("Non-planar is Off, so this prints flat. Press Space, run Non-planar settings and pick a mode "
                       "(or save cut planes in the Cut planes tool).", warning=False)
            return orca.ExecutionResult.skipped("non-planar: off for this object")
        layers = obj.layers()
        if not layers:
            return orca.ExecutionResult.success()
        mesh, named, shift = object_mesh(obj)
        l0 = layers[0]
        SEQ[0] += 1
        st = ObjectState(key=key, name=mo.name, mode=eff["mode"], raft=float(l0.print_z - l0.slice_z - 0.5 * l0.height),
                         layer_print_z=[float(L.print_z) for L in layers], layer_heights=[float(L.height) for L in layers],
                         model_id=_model_id(mo), seq=SEQ[0], made_with=made_with,
                         plate_models=plate[0] if plate else None, plate_ids=plate[1] if plate else None, plate_seq=SEQ[0],
                         instance_ids=plates.instance_ids(mo), warnings=notes_, model=model_size(obj),
                         top=float(mesh.bounds[1][2]) if len(mesh.vertices) else 0.0, first_layer_z=float(l0.print_z))
        try:
            trafo = np.asarray(obj.trafo(), dtype=np.float64)
            st.frame = (trafo[:3, :3], trafo[:3, 3] + shift)
        except Exception:
            st.frame = None
        st.shift = tuple(float(v) for v in shift)
        st.world_xy = _world_xy(mo, shift)
        if float((eff.get("clearance") or {}).get("envelope_radius", 40.0) or 0) <= 0 and eff["head_check"] != "off":
            eff["head_check"] = "off"
            st.warnings.append("measured clearance has envelope radius 0: head collision check is off")
        get = getter(ctx, obj)
        st.filament = region_filament(main_region(layers), "wall") if layers else 0
        try:
            self._plan_object(obj, layers, mesh, named, eff, st, get)
        except Refused as exc:  # nothing was changed yet: print this object flat and say so
            st.mode, st.layer_field, st.plan, st.bottom_plan, st.overhang_plan = "off", None, None, None, None
            st.warnings.append(f"{exc}; {mo.name!r} prints with flat layers")
        REGISTRY[key] = st
        msg = "; ".join(st.warnings) if st.warnings else "ok"
        return orca.ExecutionResult.success(f"non-planar {st.mode}: {msg}")

    def _plan_object(self, obj, layers, mesh, named, eff, st, get):
        mode = eff["mode"]
        if _on(get, "spiral_mode"):  # (R110) Orca's own vase mode: it spirals the wall itself, nothing to add
            st.warnings.append("Orca's Spiral vase is on: Orca spirals the wall itself, with no lift or retraction "
                               "at the layer changes, so the plugin leaves this object as Orca slices it")
            st.mode = "off"
            return
        w = eff.get("waves") or {}
        st.wave_mode = str(w.get("mode", "off")).lower()
        if st.wave_mode != "off":
            from .waves import WavePattern

            lo, hi = mesh.bounds
            st.wave = WavePattern(amplitude=float(w.get("amplitude", 0.4)), wavelength=float(w.get("wavelength", 30.0)),
                                  pattern=str(w.get("pattern", "waves")).lower(), direction=float(w.get("direction", 45.0)),
                                  center=(0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])))
        if st.wave_mode == "whole":
            if mode in ("planar", "curved_tops"):
                if mode == "curved_tops":
                    st.warnings.append("whole-object waves replace curved tops for this object")
                st.mode = mode = "waves"
            else:
                st.warnings.append(f"whole-object waves can't be combined with {mode}; using {mode} only")
                st.wave_mode = "off"
        if mode == "curved_tops":
            self._curved_tops(layers, mesh, named, eff, st, get)
        elif mode == "overhangs":
            self._overhangs(layers, mesh, eff, st, get)
        elif mode not in ("planar", "helical"):
            self._field_slice(layers, mesh, named, eff, st, get)
        nb = int((eff.get("curved_bottoms") or {}).get("shells", 0) or 0)
        # the extras (set under Flat + extras) also work with Curved tops and Helical: their layers are flat
        if nb and st.layer_field is None and st.mode in ("planar", "curved_tops", "helical"):
            self._curved_bottoms(layers, mesh, named, eff, st, get, nb)
        if st.layer_field is not None and st.wave_mode in ("top", "infill"):
            st.warnings.append(f"{st.wave_mode} waves are not applied to {st.mode} layers")
            st.wave_mode = "off"
        hl = eff.get("helical") or {}
        which = str(hl.get("walls", "outer")).lower()
        which = which if which in ("outer", "all") else "outer"  # Helical is the switch: an older "off" is outer
        if st.mode == "helical" and st.layer_field is None:
            wall = feature_getter(get, main_region(layers), "wall")
            lh = _num(get, "layer_height", 0.2)
            z_lo = float(layers[0].print_z) - st.raft
            top = st.top if st.top > 0 else float(layers[-1].print_z) - st.raft
            start = float(hl.get("start_height", -1.0))
            if start < 0:  # above the bottom shells
                start = z_lo + _num(get, "bottom_shell_layers", 3) * lh
            stop = float(hl.get("stop_below_top", -1.0))
            stop = top - (_num(get, "top_shell_layers", 4) * lh if stop < 0 else stop)
            if hl.get("vase"):
                st.vase = self._vase_start(layers, st, get)
                if st.vase is None:
                    st.warnings.append("single wall (as Orca's Spiral vase): the part is no taller than its bottom "
                                       "shells; printed as Orca slices it")
                st.vase_width = max(0.0, float(hl.get("vase_width", 0.0) or 0.0))
                nz = wall.nozzle
                if st.vase is not None and st.vase_width > 2.0 * nz + 1e-9:
                    st.warnings.append(f"single wall: width {st.vase_width:.2f} mm is more than twice the nozzle "
                                       f"({nz:.2f} mm); a bead that wide may come out uneven")
                elif st.vase is not None and 0 < st.vase_width < 0.75 * nz - 1e-9:
                    st.warnings.append(f"single wall: width {st.vase_width:.2f} mm is under three quarters of the "
                                       f"nozzle ({nz:.2f} mm); a bead that thin may not hold on to the one under it")
            if st.vase is None and not hl.get("vase") and hl.get("woven", True) and len(layers) > 2:
                w_from = float(hl.get("start_height", -1.0))
                w_from = start if w_from < 0 else w_from  # right above the bottom shells: the flat part
                w_stop = float(hl.get("stop_below_top", -1.0))
                w_to = top if w_stop < 0 else top - w_stop
                if w_to - w_from > lh:
                    st.weave = (w_from, w_to, max(0.5, float(hl.get("change_length", 6.0) or 6.0)),
                                bool(hl.get("scarf", True)))
                    st.warnings.append(f"helical walls, woven, from {w_from:.1f} to {w_to:.1f} mm: every wall spirals, "
                                       "and the nozzle steps through them, inward on one layer and back out on the "
                                       "next, so the outer wall never stops; infill and holes print as Orca sliced "
                                       "them, right after the innermost wall")
            if stop - start > 2 * lh:
                ctc = eff.get("contouring") or {}
                tip_d = float(ctc.get("tip_diameter") or 0.0) or 2.5 * wall.nozzle
                st.helical = (start, stop, max(1, int(hl.get("transition_layers", 2) or 1)),
                              float(hl.get("max_seam_jump", 2.0)), which, 0.5 * min(max(tip_d, 0.2), 5.0))
                what = "helical outer wall" if which == "outer" else "helical walls (all)"
                if st.vase is None and st.weave is None:
                    st.warnings.append(f"{what} from {start:.1f} to {stop:.1f} mm (it needs Orca's seam "
                                       "position Aligned: Quality > Seam)")
                if st.vase is None and st.weave is None and which == "all" and _num(get, "sparse_infill_density", 0.0) > 0:
                    st.warnings.append("helical walls (all): the infill stays flat, up to half a layer off the "
                                       "inner walls beside it; meant for hollow parts with 0 % infill")
            elif st.vase is None and st.weave is None:
                st.warnings.append("helical walls: the part is too short between its bottom and top shells")
            if st.vase is not None:
                st.warnings.append(f"single wall (as Orca's Spiral vase) from {st.vase:.1f} mm: above the bottom shells "
                                   "only the outline's outer wall, one loop rising one layer, with no retraction or "
                                   "lift between layers; inner walls, infill and the top are left out")
        b = eff.get("bridges") or {}
        if b.get("enabled") and st.layer_field is None and st.mode == "overhangs":
            st.warnings.append("catenary bridges are off in the Overhangs mode: the layer over an overhang bridges "
                               "flat over its arcs or waves")
        elif b.get("enabled") and st.layer_field is None:
            from .bridges import BridgeParams

            st.bridge_params = BridgeParams(sag_ratio=float(b.get("sag_ratio", 1 / 80)), min_span=float(b.get("min_span", 4.0)),
                                            max_sag_layers=float(b.get("max_sag_layers", 0.8)),
                                            max_segment=min(float(eff.get("max_segment", 0.5)), 0.5))
        if st.mode == "planar" and st.wave_mode == "off" and not nb and st.bridge_params is None and st.helical is None:
            st.warnings.append("Flat + extras with no extra turned on: this prints exactly like Off. Turn on curved "
                               "bottoms, waves or catenary bridges in the settings (Layers tab, Extras), or pick Helical "
                               "for walls with no seam line")

    # ----------------------------------------------------------- overhangs
    @staticmethod
    def _vase_start(layers, st, get) -> float | None:
        """Where Orca's Spiral vase would start spiralling (object frame, a layer's top): the first layer that is past
        both the bottom shell layers and the bottom shell thickness (GCode.cpp, LayerRegion.cpp); None: no such layer."""
        n_bottom = int(_num(get, "bottom_shell_layers", 3))
        thick = _num(get, "bottom_shell_thickness", 0.0)
        tops = [float(L.print_z) - st.raft for L in layers]
        i = next((i for i, z in enumerate(tops) if i >= n_bottom and z >= thick - 1e-6), None)
        return None if i is None or i >= len(tops) - 1 else tops[i]

    def _overhangs(self, layers, mesh, eff, st, get):
        """Overhangs too wide for flat layers: taken out of Orca's layers here, printed by the plugin as arcs or
        waves right after the object's own paths in their layer (see overhangs.py); or, style curved, the skin
        under shallow ones in bent layers (curved_overhangs.py)."""
        from .overhangs import STYLES, OverhangParams, hanging_bead, plan_overhangs

        oc = eff.get("overhangs") or {}
        style = str(oc.get("style", "wave")).lower()
        style = style if style in STYLES else "wave"
        name = {"wave": "waves", "arc": "arcs", "curved": "curved layers"}[style]
        if _on(get, "enable_support"):
            st.warnings.append(f"Overhangs: Support is on, so Orca's support holds the overhangs and none are printed "
                               f"as {name}. Turn Support off (Support tab) to print them as {name}")
            return
        get = feature_getter(get, main_region(layers), "wall")  # (the arcs and waves print with the wall's filament)
        nozzle = get.nozzle
        w = float(oc.get("line_width", 0.0) or 0.0) or _num(get, "outer_wall_line_width", 0.0, nozzle) \
            or _num(get, "line_width", 0.0, nozzle) or nozzle
        params = OverhangParams(style=style, line_width=w, thickness=_num(get, "layer_height", 0.2),
                                spacing=float(oc.get("spacing", 0.0) or 0.0),
                                min_width=float(oc.get("min_width", 0.0) or 0.0),
                                min_area=float(oc.get("min_area", 2.0) or 0.0),
                                perimeters=max(int(oc.get("perimeters", 1) or 0), 0),
                                arc_radius=max(float(oc.get("arc_radius", 0.0) or 0.0), 0.0),
                                arc_density=min(max(float(100.0 if oc.get("arc_density") is None else oc["arc_density"]), 0.0), 400.0) / 100.0,
                                arc_offset=min(max(float(oc.get("arc_offset", 0.0) or 0.0), 0.0), 20.0),
                                arc_back=min(max(float(0.0 if oc.get("arc_back") is None else oc["arc_back"]), 0.0), 20.0),
                                taper=min(max(float(oc.get("taper", 0.0) or 0.0), 0.0), 20.0), nozzle=nozzle,
                                flow="layer" if str(oc.get("flow", "round")) == "layer" else "round",
                                above_height=min(max(float(oc.get("above_height", 3.0) or 0.0), 0.0), 50.0),
                                min_time=min(max(float(oc.get("min_time", 3.0) or 0.0), 0.0), 60.0),
                                min_speed=min(max(float(oc.get("min_speed", 0.5) or 0.0), 0.1), 30.0),
                                speed=float(oc.get("speed", 2.0) or 0.0) or 2.0)
        if style == "curved":
            self._curved_overhangs(layers, mesh, oc, st, get, w)
            return
        outlines = [_layer_geometry(L) for L in layers]
        tops = np.array([L.print_z for L in layers]) - st.raft
        plan = plan_overhangs(outlines, tops, np.array([L.height for L in layers]), params)
        st.warnings.extend(plan.warnings)
        if plan.floating:
            st.warnings.append(f"Overhangs: {plan.floating} overhang(s) have no supported edge to start from (they float "
                               "over air): left to Orca, they need support")
        if plan.empty:
            st.warnings.append(f"Overhangs: no overhang reaches more than {params.reach:.2f} mm past the layer under it "
                               f"(and at least {params.min_area:g} mm2): this prints like Off")
            return
        st.overhang_plan = plan
        toolplan.shell_filaments(plan.shells, layers, _region_snapshot(layers), get)
        fan_now = _set_fan(plan, oc)
        _apply_cuts(layers, plan.cuts)
        plan.above_speed = min(max(float(oc.get("above_speed", 60.0) or 100.0), 5.0), 100.0) / 100.0
        fan = oc.get("above_fan", -1)
        plan.above_fan = min(int(fan), 100) if fan is not None and float(fan) >= 0 else -1
        plan.above_max = max(float(oc.get("above_max_speed", 10.0) or 0.0), 0.0)
        try:
            plan.nozzle_drop = min(max(float(oc.get("nozzle_drop", 20.0) or 0.0), 0.0), 60.0)
        except (TypeError, ValueError):
            plan.nozzle_drop = 20.0
        if plan.above and plan.above_speed >= 0.999 and plan.above_fan < 0 and plan.above_max <= 0:
            plan.above = {}  # nothing to change over them
        slow = ""
        if plan.above:
            how = ([f"at {plan.above_speed * 100:.0f} % speed"] if plan.above_speed < 0.999 else []) \
                + ([f"at most {plan.above_max:g} mm/s"] if plan.above_max > 0 else [])
            slow = (f"; the layers up to {params.above_height:g} mm over them print" + (" " + ", ".join(how) if how else "")
                    + (f" with the part fan at {plan.above_fan} %" if plan.above_fan >= 0 else "")
                    + " (they warp most as the overhang cools)")
        if plan.nozzle_drop > 0:
            slow += (f"; the nozzle prints {plan.nozzle_drop:g} C cooler in those layers"
                     + (" and over them" if plan.above else "") + ", so the lines set before they curl")
        st.warnings.append(f"Overhangs: {plan.areas} overhang(s) in {plan.layers} layer(s) printed as {name} "
                           f"({plan.fronts} lines" + (f" from {plan.nuclei} start point(s)" if plan.nuclei else "")
                           + f", {params.pitch:.2f} mm apart, at {params.speed:g} mm/s); they cool in "
                           f"the air {_fan_words(fan_now)}" + slow)
        mm3, across = hanging_bead(params)
        if across < 1.1 * params.pitch:  # (R102)
            st.warnings.append(f"Overhangs: the hanging lines are about {across:.2f} mm across ({mm3:.3f} mm3/mm), not "
                               f"much wider than their {params.pitch:.2f} mm spacing: neighbouring lines may not touch and "
                               "the overhang can come apart. "
                               + ("Set Flow of hanging lines to Round (Overhangs tab)" if params.flow != "round" else
                                  f"Set a Line spacing of at most {across / 1.15:.2f} mm (Flow of hanging lines: Round)"))
        if plan.unreached >= max(params.min_area, 1.0):
            st.warnings.append(f"Overhangs: {plan.unreached:.0f} mm2 of overhang no {name[:-1]} reaches (behind a "
                               "neck narrower than a line): left empty, the layer above bridges it")

    def _curved_overhangs(self, layers, mesh, oc, st, get, w):
        from .curved_overhangs import CurvedParams, plan_curved_overhangs

        lh = _num(get, "layer_height", 0.2)
        skin = float(oc.get("skin", 0.0) or 0.0)
        if skin <= 0:  # Orca's bottom shells, at least two layers
            skin = max(2 * lh, _num(get, "bottom_shell_layers", 3) * lh, _num(get, "bottom_shell_thickness", 0.0))
        speed = float(oc.get("curved_speed", 10.0) or 0.0) or 10.0
        params = CurvedParams(line_width=w, thickness=lh, skin=skin, max_bend=float(oc.get("bend", 40.0) or 0.0) or 40.0,
                              min_area=float(oc.get("min_area", 2.0) or 0.0), speed=speed,
                              fill_speed=min(3.0 * speed, _num(get, "outer_wall_speed", 0.0) or 3.0 * speed))
        tops = np.array([L.print_z for L in layers]) - st.raft
        plan = plan_curved_overhangs(mesh, tops, np.array([L.height for L in layers]), params)
        st.warnings.extend(plan.warnings)
        bend = params.max_bend
        if plan.floating:  # the reasons an overhang is left to Orca, each with its numbers and what to change
            st.warnings.append(f"Overhangs: {plan.floating} overhang(s) have nothing under any of their edges to start "
                               "the curved layers from (they float over air): left to Orca, they need support "
                               "(Support tab)")
        if plan.unfit >= 1.0:
            need = math.ceil(plan.need_bend)
            how = (f"falls away by about {plan.fall_deg:.0f} deg from the edge it hangs from"
                   if plan.fall >= 0.5 * plan.unfit else f"is too level for layers leaning {bend:g} deg")
            fix = (f"To curve it instead, set Curved layers: lean up to {need:.0f} deg, if your print head clears that "
                   "(Print head tab)" if need <= 60 else "That is more than curved layers may lean (60 deg); turning "
                   "the part so the underside rises from its edge helps")
            st.warnings.append(f"Overhangs: {plan.unfit:.0f} mm2 of underside {how}: to rest each line on a third "
                               f"of the one before, its layers would have to lean about {need:.0f} deg. Left to Orca, "
                               f"it needs support (Support tab). {fix}")
        if plan.bridged:
            st.warnings.append(f"Overhangs: {plan.bridged} level underside(s) held at two or more sides: curved layers "
                               "start from one edge, so they are left to Orca, which bridges them")
        if plan.thin >= 1.0:
            st.warnings.append(f"Overhangs: {plan.thin:.0f} mm2 of overhang is thinner than {plan.thin_mm:.1f} mm (a "
                               "curved skin of two layers with two flat layers over it): left to Orca. For thin "
                               "flanges and shelves use the style Arcs or Waves, or make them thicker")
        if plan.small:
            st.warnings.append(f"Overhangs: {plan.small} overhang(s) smaller than Smallest area "
                               f"({params.min_area:g} mm2): left to Orca; lower it to curve them")
        if plan.empty:
            if plan.unfit >= 1.0 or plan.bridged or plan.floating or plan.thin >= 1.0 or plan.small:
                st.warnings.append("Overhangs: no overhang was printed in curved layers, for the reasons above: this "
                                   "prints like Off")
            elif not math.isfinite(plan.steepest):
                st.warnings.append("Overhangs: this part has nothing hanging over air above its first layer: this "
                                   "prints like Off")
            elif plan.steepest <= plan.limit:
                st.warnings.append(f"Overhangs: nothing to curve: the part's steepest overhang is {plan.steepest:.0f} "
                                   f"deg from upright, and flat {lh:g} mm layers print overhangs up to about "
                                   f"{plan.limit:.0f} deg, each line resting on half the one below or more. Curved "
                                   "layers are for flatter undersides, past that (try the test parts 25 and 26): this "
                                   "prints like Off")
            else:
                st.warnings.append(f"Overhangs: the overhangs past {plan.limit:.0f} deg from upright (flatter than "
                                   "flat layers print) are only a few stray cells: this prints like Off")
            return
        st.overhang_plan = plan
        toolplan.shell_filaments(plan.shells, layers, _region_snapshot(layers), get)
        fan_now = _set_fan(plan, oc)
        st.warnings.append(f"Overhangs: {plan.areas} shallow overhang(s) printed in curved layers: their bottom "
                           f"{params.skin_mm:.2f} mm leans down towards the free edge (up to {plan.bend:.0f} deg), so "
                           f"each line rests on about {100 * plan.contact:.0f} % of the one before; printed by "
                           f"height, before each of {plan.layers} layer(s), the hanging lines at {speed:g} mm/s. "
                           f"They cool in the air {_fan_words(fan_now)}")

    # -------------------------------------------------------- curved tops
    def _curved_tops_params(self, c, eff, st, get, layers, collision_check=None) -> CurvedTopsParams:
        get = feature_getter(get, main_region(layers), "top")
        nozzle, lh = get.nozzle, _num(get, "layer_height", 0.2)
        return CurvedTopsParams(
            shells=int(c["shells"]), thickness=lh, max_angle=float(c["max_angle"]), min_angle=float(c["min_angle"]),
            min_area=float(c["min_area"]), resolution=float(c["resolution"]),
            line_width=float(c.get("line_width") or 0) or _num(get, "top_surface_line_width", 0.0, nozzle) or nozzle * 1.05,
            fill_angle=float(c["fill_angle"]), perimeters=int(c["perimeters"]),
            collision_check=(eff["head_check"] == "avoid") if collision_check is None else collision_check,
            max_segment=min(float(eff.get("max_segment", 0.5)), 0.5),
            ironing=bool(c.get("ironing", False)), top_flow=float(c.get("top_flow", 1.0)),
            flow_by_slope=tuple(float(v) for v in (c.get("flow_by_slope") or [1.0] * 5)),
            slope_lift=bool(c.get("slope_lift", False)), tip_diameter=float(c.get("tip_diameter", 0.0) or 0.0),
            nozzle_diameter=nozzle, top_pattern=str(c.get("top_pattern", "auto")).lower(),
            continuous=bool(c.get("continuous", False)),
            wave_dz=st.wave.top_dz(lh) if (st.wave is not None and st.wave_mode == "top") else None)

    @staticmethod
    def _top_filaments(plan, layers, tops, st, get, snap=None, z_real=None) -> None:
        """The shells in the top surface's filament (each colour of a part in several), and Orca made to load it."""
        if snap is None:
            snap = _region_snapshot(layers)
        st.carriers, n = toolplan.top_filaments(plan, layers, tops, snap, get, z_real)
        if n > 1:
            st.warnings.append(f"curved tops in {n} filaments: each colour keeps its place on the top (to about 0.3 mm), "
                               "with a filament change per shell and colour")

    def _conformal_top_shells(self, layers, mesh_phi, fld, named, eff, st, get, mesh=None, snap=None):
        """Conformal layers finished with curved top shells. In layer space the conformal layers are flat,
        so the curved tops planner runs there unchanged on the part as the layers see it: its cuts trim the
        conformal layers under the shells, and its shells go back to real heights through the field (their
        plastic follows the real thickness). The top is then one continuous surface, also where it is
        steeper than the layers may lean."""
        from .gcode.motion import bead_ratio

        p = eff["conformal"]
        c = dict(eff["curved_tops"])
        c["shells"] = int(p["top_shells"])
        if float(p.get("top_max_angle") or 0) > 0:
            c["max_angle"] = float(p["top_max_angle"])
        params = self._curved_tops_params(c, eff, st, get, layers, collision_check=False)
        if mesh is not None:  # the shells lie a full thickness apart on the real top, not the eased one

            params = replace(params, spacing_slope=lambda grid: _top_slope(mesh, grid))
        block = _union_shadows(named, lambda n, v: _is_negative(v) or _kind(n) == "block")
        tops = np.array([L.print_z for L in layers]) - st.raft
        heights = np.array([L.height for L in layers])
        plan = plan_curved_tops(mesh_phi, tops, heights, params, head=None, block=block)
        held, masks = st.conformal_steps or ([], {})
        st.conformal_steps = None
        if plan.empty:
            st.warnings.extend(held)
            st.warnings.append("conformal: no top found to finish with curved shells")
            return
        X, Y = plan.grid.centers()
        H = np.where(np.isfinite(plan.H), plan.H, 0.0)
        z_real = np.asarray(fld.z_of(X.ravel(), Y.ravel(), H.ravel()), dtype=float).reshape(H.shape)
        self._top_filaments(plan, layers, tops, st, get, snap, np.where(np.isfinite(plan.H), z_real, np.nan))
        stepped, foot = masks.get("stepped"), masks.get("foot")
        if held and stepped is not None and stepped.any() and foot is not None and foot.any():
            from .geometry.raster import sample

            X, Y = fld.grid.centers()
            cov = np.asarray(sample(plan.region.astype(float), plan.grid, X[stepped], Y[stepped], fill=0.0)) >= 0.5
            left = float((~cov).sum()) / float(foot.sum())
            if left > 0.02:  # the steps the shells don't cover
                st.warnings.append(
                    f"conformal: the curved top shells leave {100 * left:.0f} % of the top, where it is steeper than "
                    "they may lean (Steepest top shell, conformal.top_max_angle): the top ends in steps there "
                    "(lines on the top surface)")
        _apply_cuts(layers, plan.layer_cuts)
        steep = 0.0
        for shell in plan.shells:
            for path in shell.paths:
                pts = np.asarray(path.points, dtype=float)
                z = np.asarray(fld.z_of(pts[:, 0], pts[:, 1], pts[:, 2]), dtype=float)
                tf = np.asarray(fld.thickness_factor(pts[:, 0], pts[:, 1], z), dtype=float)
                path.points = np.column_stack([pts[:, 0], pts[:, 1], z])
                if len(tf) > 1:
                    mid = 0.5 * (tf[1:] + tf[:-1])
                    path.flow = np.asarray(path.flow, dtype=float) * np.asarray(
                        bead_ratio(mid, shell.thickness, shell.width), dtype=float)
                    seg = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1]))
                    ok = seg > 1e-6
                    if ok.any():
                        steep = max(steep, float(np.degrees(np.arctan(np.max(np.abs(np.diff(z))[ok] / seg[ok])))))
        st.plan = plan
        st.warnings.extend(plan.warnings)
        msg = f"conformal: the top is finished with {int(p['top_shells'])} curved shell(s), up to {steep:.0f}\u00b0"
        try:
            head = head_for(eff) if eff["head_check"] != "off" else None
            clear = head.min_max_slope_deg(gap=0.2, samples=36) if head is not None else None
        except Exception:
            clear = None
        if clear is not None and steep > clear + 1.0:
            msg += (f"; your print head clears {clear:.0f}\u00b0 on its worst side: lower the steepest shell slope "
                    "(conformal.top_max_angle) if it may touch")
        st.warnings.append(msg)

    def _curved_tops(self, layers, mesh, named, eff, st, get):
        params = self._curved_tops_params(eff["curved_tops"], eff, st, get, layers)
        block = _union_shadows(named, lambda n, v: _is_negative(v) or _kind(n) == "block")  # never over a hole
        enforce = _union_shadows(named, lambda n, v: _kind(n) == "enforce")
        tops = np.array([L.print_z for L in layers]) - st.raft
        heights = np.array([L.height for L in layers])
        head = head_for(eff) if eff["head_check"] != "off" else None
        plan = plan_curved_tops(mesh, tops, heights, params, head=head if params.collision_check else None,
                                enforce=enforce, block=block)
        st.plan = plan
        st.warnings.extend(plan.warnings)
        if head is not None and not params.collision_check and not plan.empty:
            try:
                n = count_collisions(plan, tops, head, params)
            except Exception as exc:  # advisory
                n = 0
                st.warnings.append(f"head check skipped: {exc}")
            if n:
                st.warnings.append(f"the print head may touch the curved top in {n} small areas ({head.name}); "
                                   "printed as asked. Set the head check to avoid to keep those areas flat")
        self._top_filaments(plan, layers, tops, st, get)
        _apply_cuts(layers, plan.layer_cuts)
        if plan.empty:
            st.warnings.append("no curved top found")

    def _curved_bottoms(self, layers, mesh, named, eff, st, get, nb):
        from .bottoms import BottomParams, plan_curved_bottoms

        bcfg = eff.get("curved_bottoms") or {}
        supports = _on(get, "enable_support")
        max_angle = float(bcfg.get("max_angle", 10.0))  # the page's steepest underside, Automatic too (R72)
        if nb < 0:  # automatic: only over supports, 2 shells
            if not supports:
                st.warnings.append("curved bottoms (Automatic) work over supports, and Support is off: none planned. "
                                   "Turn Support on, or pick a number of shells")
                return
            nb = 2
        else:
            if not supports:
                st.warnings.append("curved bottoms without supports: the shells hang in the air under overhangs")
        region, ask = main_region(layers), get
        ifil = int(_num(get, "support_interface_filament", 0))
        ig = feature_getter(get, region, "wall", ifil if ifil > 0 else None)  # (Default: the filament loaded)
        get, wall = feature_getter(get, region, "bottom"), feature_getter(get, region, "wall")
        nozzle = get.nozzle
        lw = _num(get, "bottom_surface_line_width", 0.0, nozzle) or _num(get, "top_surface_line_width", 0.0, nozzle) or nozzle * 1.05
        lh = _num(get, "layer_height", 0.2)
        interface = supports and str(bcfg.get("curved_interface", "auto")).lower() != "off"
        iw = _num(ig, "support_line_width", 0.0, ig.nozzle) or ig.nozzle * 1.05
        params = BottomParams(shells=nb, thickness=lh, max_angle=max_angle,
                              min_area=float(bcfg.get("min_area", 10.0)), line_width=lw,
                              collision_check=eff["head_check"] == "avoid",
                              whole_pieces=str(bcfg.get("pieces", "whole")).lower() != "bands",
                              interface=interface, gap=_interface_gap(bcfg, get), interface_thickness=lh,
                              interface_pitch=iw + max(_num(get, "support_interface_spacing", 0.5), 0.0),
                              interface_width=iw, interface_tool=ifil - 1 if ifil > 0 else None,
                              interface_speed=_num(ig, "support_interface_speed", 0.0) or None,
                              fill_speed=_num(get, "internal_solid_infill_speed", 0.0) or None,
                              wall_speed=_num(wall, "outer_wall_speed", 0.0) or None)
        tops = np.array([L.print_z for L in layers]) - st.raft
        plan = plan_curved_bottoms(mesh, tops, np.array([L.height for L in layers]), params,
                                   head=head_for(eff) if eff["head_check"] != "off" else None,
                                   block=_union_shadows(named, lambda n, v: _is_negative(v)))
        st.warnings.extend(plan.warnings)
        if not plan.empty:
            st.bottom_plan = plan
            toolplan.shell_filaments(plan.shells, layers, _region_snapshot(layers), ask, lambda s: s.insert_after_layer + 1,
                                     in_order=True)
            st.warnings.append(_pieces_note(plan, params.whole_pieces))
            st.curved_interface = _interface_surface(plan, bcfg, get, supports)
            if st.curved_interface is not None:
                st.warnings.append(f"curved support interface: one curved layer under each piece, "
                                   f"{_interface_gap(bcfg, get):g} mm below the part; Orca's top support layer there is "
                                   f"left out and the {st.curved_interface[2]} under it bend up to it")
        elif not plan.warnings:
            st.warnings.append(f"curved bottoms: no curved underside found (gentler than {max_angle:g} deg, "
                               f"away from the bed, at least {params.min_area:g} mm2)")

    # ------------------------------------------------------ field layers
    def _field_slice(self, layers, mesh, named, eff, st, get):
        try:
            fld = self._build_field(eff, mesh, named, layers, st, get)
        except Refused:
            raise
        except ValueError as exc:  # a fit or a plane the part can't use
            raise Refused(str(exc)) from exc
        if fld is None:
            return
        st.warnings.extend(notes.max_tilt_warnings(eff, st.mode, fld))
        thin, wide = nozzle_range(get, layers)
        st.warnings.extend(notes.tip_rub_warnings(eff, st.mode, fld, wide))
        late = notes.ramp_note(eff, st.mode, fld, mesh)
        if late:
            st.warnings.append(late)
        notes.check_thickest_layer(fld, mesh, [float(L.height) for L in layers], thin, st)
        if eff["head_check"] != "off":
            try:
                head = head_for(eff)
                if head is not None:
                    hits = check_field_layers(mesh, fld, [float(L.print_z) - st.raft for L in layers], head, res=0.5,
                                              active_from=notes.field_active_from(fld, mesh))
                    lean = self._worst_lean(head, get, fld)
                    if hits and lean:  # leaning past what the head clears: it hits, say how far (R75)
                        st.warnings.append(f"the print head hits the print from {min(h[0] for h in hits):.1f} mm up: "
                                           f"layers lean {lean[0]:.0f} deg, the head clears about {lean[1]:.0f} deg that "
                                           f"way ({head.name}); tilt less, or check the preview")
                    elif hits:
                        st.warnings.append(f"the print head may touch the print from {min(h[0] for h in hits):.1f} mm "
                                           f"up ({head.name}); check the preview, or tilt less")
                    elif lean and getattr(fld, "head_eased", None) is None:  # (kept under the head: nothing to say)
                        st.warnings.append(f"layers lean {lean[0]:.0f} deg; the head ({head.name}) clears about "
                                           f"{lean[1]:.0f} deg that way")
            except Exception as exc:  # the scan is advisory
                st.warnings.append(f"collision scan skipped: {exc}")
        # every new outline first, then write them: a failure can't leave half an object in layer space
        snap = _region_snapshot(layers)  # parts, modifiers, painted colours: Orca's own regions
        tops = np.array([float(L.print_z) - st.raft for L in layers])
        slicer = fld.slicer(mesh, max_edge=1.0)
        negatives = [m for name, m, vol in named if _is_negative(vol)]
        neg_slicer = fld.slicer(Mesh.concat(negatives), max_edge=1.0) if negatives else None
        start = notes.field_active_from(fld, mesh)
        new, empty_bottom, first_found = [], 0, None
        gaps = []  # layers inside the part with nothing in them (a mesh with holes)
        v = mesh.vertices
        span = fld.phi(v[:, 0], v[:, 1], v[:, 2])
        lo, hi = max(float(np.min(span)), 0.0) + 0.05, float(np.max(span)) - 0.05
        fil_of = segment_filaments(fld)  # cut parts set to a filament in the Cut planes tool
        region_of = filament_regions(layers[0]) if fil_of and layers else {}
        missing: dict = {}
        mixed_layers = 0
        for layer in layers:
            phi = float(layer.slice_z)
            if phi < start:
                continue  # identical to planar: keep Orca's slices (elephant foot, XY compensation)
            geom = slicer.slice(phi)
            if geom.is_empty and lo < phi < hi:
                gaps.append(float(layer.print_z))
            if neg_slicer is not None and not geom.is_empty:
                hole = neg_slicer.slice(phi)
                if not hole.is_empty:
                    geom = as_multipolygon(geom.difference(hole))
            parts = [geom]
            if snap is not None:
                try:
                    parts = split_by_regions(geom, phi, fld, snap, tops, len(layer.regions()))
                except Exception as exc:  # geometry trouble in one layer: all to the first region there
                    if not any(w.startswith("regions: one layer") for w in st.warnings):
                        st.warnings.append(f"regions: one layer or more printed with one region's settings ({exc})")
            if fil_of and not geom.is_empty:
                parts = assign_filaments(parts, list(getattr(slicer, "last_parts", None) or []), fil_of, region_of,
                                         len(layer.regions()), geom, missing,
                                         {k: s.name for k, s in enumerate(fld.segments)})
                used = {f for f, k in region_of.items() if k < len(parts) and parts[k] is not None}
                mixed_layers += len(used) > 1
            new.append((layer, [shapely_to_expolygons(g) if g is not None else [] for g in parts]))
            if not first_found:
                if geom.is_empty:
                    empty_bottom += 1
                else:
                    first_found = (phi, geom)
        for f, names in sorted(missing.items()):
            who = ", ".join(sorted(n for n in names if n)) or "a cut part"
            st.warnings.append(f"{who}: set to filament {f}, but nothing in this object prints in filament {f}. To "
                               f"print it in filament {f}, add a modifier in filament {f} (right-click the object, "
                               "Add modifier, any shape, best inside that part) and slice again; for now it prints as "
                               "Orca has it")
        if fil_of and mixed_layers:
            st.warnings.append(f"cut parts in their own filaments: {mixed_layers} layer(s) print in two filaments or "
                               "more, each with a filament change (time and purged filament); fewer when the parts "
                               "share fewer layers, e.g. a plane through the whole object")
        if empty_bottom and new and new[0][0] is layers[0]:
            w = notes.empty_bottom_warning(fld, mesh, empty_bottom, first_found)
            if w:
                st.warnings.append(w)
        elif gaps:
            st.warnings.append(f"{len(gaps)} layer(s) between {gaps[0]:.1f} and {gaps[-1]:.1f} mm (Orca's layer view) came out "
                               "empty. Unless the part has a gap there, its mesh has holes: right-click the object, "
                               "Fix model, and slice again")
        st.layer_field = fld
        for layer, per_region in new:
            for k, r in enumerate(layer.regions()):
                ex = per_region[k] if k < len(per_region) else []
                if ex:
                    r.slices.set(ex, orca.host.SurfaceType.stInternal)
                else:
                    r.slices.clear()
            layer.make_slices()
        ctc = eff.get("contouring") or {}
        if ctc.get("plugin_layers"):
            from .geometry.raster import Grid, rasterize

            lo, hi = mesh.bounds
            grid = Grid.around(lo[0], lo[1], hi[0], hi[1], 0.25, pad=0.5)
            H, nz = rasterize(mesh, grid, "top")
            slope = np.where(np.isfinite(H), np.degrees(np.arccos(np.clip(nz, 0.0, 1.0))), np.nan)
            tip_mode = str(ctc.get("tip_check", "fix")).lower()
            tip_d = float(ctc.get("tip_diameter") or 0.0) or 2.5 * wide
            st.contouring = (grid, H, min(max(float(ctc.get("max_shift", 0.5)), 0.0), 0.5),
                             min(max(float(ctc.get("min_layer", 0.5)), 0.1), 1.0),
                             tip_mode if tip_mode in ("fix", "report", "off") else "fix", min(max(tip_d, 0.2), 5.0),
                             min(max(float(ctc.get("wall_slope", 35.0) or 0.0), 0.0), 90.0), slope)
            st.warnings.append("Z contouring of the plugin's layers: top surfaces move up to "
                               f"{st.contouring[2]:g} of a layer towards the part's real top")
        elif _on(get, "zaa_enabled"):  # R63: Orca measures its shifts from flat layers
            st.warnings.append(f"Orca's Z contouring is on: it smooths flat layers only, so in the {st.mode} layers "
                               "the plugin prints its moves at their layer; for smooth tops there, turn on the "
                               "plugin's own Z contouring (Layers tab)")
        if st.mode == "conformal" and int((eff.get("conformal") or {}).get("top_shells", 0) or 0) > 0 \
                and getattr(slicer, "mesh_phi", None) is not None:
            self._conformal_top_shells(layers, slicer.mesh_phi, fld, named, eff, st, get, mesh, snap)
        if st.conformal_steps is not None:  # no top shells planned after all
            st.warnings.extend(st.conformal_steps[0])
            st.conformal_steps = None
        if snap is not None:
            st.warnings.append("parts, modifiers and painted colours follow the tilted layers "
                               "(each point keeps the region it has at its height; boundaries to about 0.3 mm)")
        if getattr(slicer, "overlaps", None):
            st.warnings.append(f"cut segments overlap other material in {len(slicer.overlaps)} layer(s); "
                               "shrink the np:cut footprint")
        st.mesh = mesh
        _support_checks(st, get)
        st.support_view_pending = True

    @staticmethod
    def _head_slope(eff, st, what: str, setting: str) -> float:
        """(Spherical's steepest slope, Conical's layer slope at 0) what the head clears on its worst side, over the
        whole head (R60), a degree under it; 30 deg when the head can't tell."""
        try:
            head = head_for(eff)
            clears = head.min_max_slope_deg(gap=0.2, samples=36) if head is not None else None
        except Exception:
            clears = None
        if clears is not None and clears < 16.0:
            st.warnings.append(f"{what}: the print head clears only about {clears:.0f}\u00b0 on its worst side, so the "
                               f"layers lean at most that much; enter your head's measured angles on the Print head tab "
                               f"(or set the {setting}) for more")
        return clears - 1.0 if clears is not None else 30.0

    @classmethod
    def _build_field(cls, eff, mesh, named, layers, st, get) -> Field | None:
        mode = st.mode
        top = float(layers[-1].print_z) - st.raft
        if mode == "tilted":
            fld = cls._segment_field(eff, mesh, named, top, st, get)
            if fld is not None or st.mode == "off":
                return fld
            p = eff["slant"]  # no cut: the whole part tilts
            ang = float(p["angle"])
            if eff["segments"].get("auto", False):
                how = (f"found no branch leaning over {float(eff['segments'].get('min_lean', 10.0)):g}\u00b0, so the "
                       f"whole part tilts by {ang:g}\u00b0 (Layer slope without planes)")
            else:
                how = (f"the whole part tilts by {ang:g}\u00b0 (Layer slope without planes); for planes on the leaning "
                       "branches tick Find leaning branches (Tilted, More), or place them on the Cut planes tab")
            st.warnings.append(f"tilted layers without cut planes: {how}" if ang > 0 else
                               "tilted layers without cut planes and Layer slope without planes at 0\u00b0: prints like Off")
            return SlantField(start=float(p["start_height"]), angle=float(p["angle"]),
                              direction=float(p["direction"])).fit(mesh, float(p.get("max_thickness_ratio", 1.6)))
        if mode == "conical":
            p = eff["conical"]
            lo, hi = mesh.bounds
            center = p.get("center") or (0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]))
            angle = float(p.get("angle") or 0.0)
            if angle <= 0:  # as Spherical: what the head clears on its worst side
                angle = cls._head_slope(eff, st, "conical layers", "layer slope")
            angle = min(max(angle, 1.0), 60.0)
            return ConicalField(start=float(p["start_height"]), angle=angle,
                                center=(float(center[0]), float(center[1])),
                                outward=bool(p.get("outward", True))).fit(mesh, float(p.get("max_thickness_ratio", 1.6)))
        if mode == "spherical":
            p = eff["spherical"]
            lo, hi = mesh.bounds
            center = p.get("center") or (0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]))
            slope = float(p.get("max_slope") or 0.0)
            if slope <= 0:  # what the head clears on its worst side, over the whole head (R60)
                slope = cls._head_slope(eff, st, "spherical layers", "steepest layer slope")
            slope = min(max(slope, 3.0), 60.0)
            fld = SphericalField(start=float(p["start_height"]), max_slope=slope,
                                 center=(float(center[0]), float(center[1])), outward=bool(p.get("outward", True))
                                 ).fit(mesh, float(p.get("max_thickness_ratio", 1.6)), radius=float(p.get("radius") or 0.0))
            st.warnings.append(f"spherical layers ({'dome' if fld.outward else 'bowl'}): sphere radius {fld.radius:.0f} mm, "
                               f"level in the middle, {fld.tilt_deg():.0f}\u00b0 at the edge"
                               + (f" (a {slope:.0f}\u00b0 cone beyond {fld.r_tangent:.0f} mm from the centre)"
                                  if fld.r_tangent < fld.r_max else ""))
            return fld
        if mode == "waves":
            w = eff.get("waves") or {}
            return WaveField(start=float(w.get("start_height", 1.0)), wave=st.wave).fit(
                mesh, float(w.get("max_thickness_ratio", 1.6)))
        if mode == "conformal":
            p = eff["conformal"]
            sh = p.get("start_height")
            build = dict(start=None if sh in (None, "", "auto") else float(sh), max_angle=float(p.get("max_angle", 25.0)),
                         max_thickness_ratio=float(p.get("max_thickness_ratio", 1.6)),
                         min_thickness_ratio=float(p.get("min_thickness_ratio", 0.5)), top=top)
            fld = ConformalField.build(mesh, **build)
            if eff["head_check"] == "avoid":  # the layers keep under what the head clears where it would hit
                hd = head_for(eff)
                if hd is not None:
                    fld = cls._conformal_clear_of_head(mesh, fld, build, hd, [float(L.print_z) - st.raft for L in layers])
            try:  # the hint helps with the head check off too
                head = head_for(eff)
                head_slope = head.min_max_slope_deg(samples=36) if head is not None else None
            except Exception:
                head_slope = None
            masks: dict = {}
            held = notes.conformal_warnings(fld, mesh, _num(get, "layer_height", 0.2), head_slope, build, masks)
            if int(p.get("top_shells", 0) or 0) > 0:
                st.conformal_steps = (held, masks)  # the top shells may cover the steps: see _conformal_top_shells
            else:
                st.warnings.extend(held)
            return fld
        raise ValueError(f"unsupported mode {mode}")

    @staticmethod
    def _segment_field(eff, mesh, named, top, st, get) -> SegmentField | None:
        """Cut planes: np:cut modifiers, the Cut planes tool's planes, else automatic
        cuts for leaning branches. None when there are none (the whole part tilts)."""
        cuts = [cut_from_modifier(name, m) for name, m, vol in named if _kind(name) == "cut"]
        tool, refused = eff.get("_planes"), False
        if tool:
            lo, hi = mesh.bounds
            off = np.array([0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), lo[2]])
            lin, org = st.frame if st.frame is not None else (None, None)
            planes, problem = cutplanes.reframe(tool, lin, None if org is None else org - off, mesh.vertices - off)
            refused = problem is not None
            if problem:
                why = "when it had another size" if problem == "size" else "before it was tilted, mirrored or scaled"
                st.warnings.append(f"cut planes for {st.name!r} were placed {why}: open the Cut planes tool to check "
                                   "them; slicing without them")
            else:
                plans, w = cutplanes.plan_planes(mesh, planes, offset=tuple(off), max_tilt=notes.tilt_cap(eff), name="plane")
                st.warnings.extend(w)
                for p in plans:
                    if not p.segments and not p.disabled:
                        st.warnings.append(f"cut plane {p.index + 1} of {st.name!r} doesn't cut the part: not used")
                found = [seg for p in plans for seg in p.segments]
                cuts.extend(found)
                if found:
                    n = len([p for p in plans if p.segments])
                    st.warnings.append(f"{n} cut plane{'s' if n > 1 else ''} from the Cut planes tool")
        if not cuts and not refused and eff["segments"].get("auto", False):
            from .skeleton import auto_cuts

            cuts = auto_cuts(mesh, max_tilt=notes.tilt_cap(eff), min_lean=float(eff["segments"].get("min_lean", 10.0)))
            if cuts:
                st.warnings.append(f"{len(cuts)} automatic cut plane(s) for leaning branches")
        if not cuts:
            if refused:
                st.mode = "off"
            return None
        want = float(eff["segments"].get("max_thickness_ratio", 1.6))
        fld = build_segment_field(cuts, mesh, top=top, max_thickness_ratio=notes.HARD_THICKNESS_RATIO, prefer_ratio=want)
        if fld.c < 1.0 / notes.THICK_NOTE_RATIO:  # said only past max_thickness_ratio before (R74)
            lh = _num(get, "layer_height", 0.2)
            past = f", past your limit of {want:g}x" if fld.c < 1.0 / want - 1e-6 else ""
            st.warnings.append(f"tilted layers are {1 / fld.c:.1f}x your layer height ({lh / fld.c:.2f} mm, from "
                               f"{max(fld.z0, 0.0):.1f} mm up{past}) to fit Orca's layer count: more plastic per layer to "
                               f"cool, so softer; for {lh:g} mm layers set the layer height to {lh * fld.c:.2f} mm")
        return fld

    @staticmethod
    def _conformal_clear_of_head(mesh, fld, build, head, phis, passes: int = 4):
        """Head check set to avoid, conformal layers: check the layers as planned; where the head would hit the
        print, keep them under what the head clears around those nozzle positions and plan again (the hits
        found so far stay held). ``build`` gets the head and the points, for the notes' own builds."""
        found = np.zeros((0, 2))
        for _ in range(passes):
            where: list = []
            hits = check_field_layers(mesh, fld, phis, head, res=0.5, max_checks=48,
                                      active_from=notes.field_active_from(fld, mesh), where=where)
            if not hits:
                break
            found = np.vstack([found] + [w[:, :2] for w in where])
            build.update(head=head, head_at=found)
            fld = ConformalField.build(mesh, **build)
        return fld

    def _worst_lean(self, head, get, fld):
        """(lean, what the head clears that way) of the layer leaning furthest past what the head clears, or None."""
        lh = _num(get, "layer_height", 0.2)
        if isinstance(fld, SegmentField):
            # a layer leaning towards (nx, ny) rises the other way: the head meets it on that side
            leans = [(s.tilt_deg, math.degrees(math.atan2(-s.layer_normal[1], -s.layer_normal[0]))
                      if abs(s.layer_normal[0]) + abs(s.layer_normal[1]) > 1e-9 else None) for s in fld.segments]
        elif isinstance(fld, SlantField):
            leans = [(float(fld.angle), float(fld.direction) + 180.0)]
        else:
            leans = [(fld.tilt_deg(), None)]
        worst = None
        for tilt, az in leans:
            allowed = head.max_slope_deg(az, gap=lh) if az is not None else head.min_max_slope_deg(gap=lh)
            if tilt > allowed + 0.5 and (worst is None or tilt - allowed > worst[0] - worst[1]):
                worst = (tilt, allowed)
        return worst

    # ------------------------------------------------------------ supports
    def _on_supports(self, ctx):
        """Orca planned the object's supports (again). Turning supports on or
        changing their settings doesn't slice the object again, so the checks
        are (re)built here too."""
        obj = ctx.object
        st = _state_for(obj) if obj is not None else None
        if st is None or st.layer_field is None:
            return orca.ExecutionResult.success()
        get = getter(ctx, obj)
        real = self._support_view_out(ctx)
        _support_checks(st, get)
        note = ("supports were planned on the tilted layers, not on the part's real shape (support settings changed "
                "without slicing the object again): the plugin makes Orca slice it again; if the preview doesn't "
                "update, press Slice plate to slice it again")
        st.warnings = [w for w in st.warnings if w != note]
        if not real:
            st.support_flat = st.support_reslice = st.support_interleave = False  # whatever Orca planned now, it planned on the tilted layers
        if _on(get, "enable_support") and self._config()["supports"].get("real_shape", True):
            st.support_real_shape = real
            if not real and st.support_need is not None:
                st.warnings.append(note)
                notify(f"{st.name}: {note}")
                self._ask_full_reslice(st.name)
        return orca.ExecutionResult.success()

    def _ask_full_reslice(self, name: str) -> None:
        """Orca re-ran only its support step (support settings changed), so no plugin step ran before it and
        the supports were planned on the tilted layers. A changed value in the plugin's process-preset entry
        makes Orca slice the objects again from the start, and then they are planned on the real part.
        At most once per object every 30 s (never a loop)."""
        now = time.monotonic()
        if now - _RESLICE_ASKED.get(name, -1e9) < 30.0:
            return
        _RESLICE_ASKED[name] = now
        from . import presetstore

        def bump(cur):
            out = dict(cur or {})
            out["_reslice"] = int(out.get("_reslice", 0) or 0) + 1
            return out

        self.reslice_thread = presetstore.write_async(lambda: presetstore.update(bump, cfgmod.load(None)))

    def _support_view_in(self, ctx) -> None:
        """Just before Orca plans supports: each layer gets its support view,
        keeping the layer's own outlines to put back."""
        obj = ctx.object
        st = _state_for(obj) if obj is not None else None
        if st is None or not st.support_view_pending:
            return
        st.support_view_pending = False
        get = getter(ctx, obj)
        sup = self._config()["supports"]
        if (st.layer_field is None or st.mesh is None or st.support_need is None or st.support_saved is not None
                or not _on(get, "enable_support") or not sup.get("real_shape", True)):
            return
        from .support_view import flat_late_share, flat_lead, flat_view, real_view, support_view

        layers, saved = obj.layers(), []
        lh = _num(get, "layer_height", 0.2)
        phis = [float(L.slice_z) for L in layers]
        fld = st.layer_field
        note, flat_note, tree_note = "supports print in the tilted layers", "flat supports", "tree supports with cut planes"
        inter_note = "supports with cut planes"
        st.warnings = [w for w in st.warnings if not w.startswith((note, flat_note, tree_note, inter_note))]
        try:
            st.support_flat = st.support_reslice = st.support_interleave = False
            tree = "tree" in str(get("support_type") or "").lower()
            segments = isinstance(fld, SegmentField)
            if segments and sup.get("interleave", True):
                # Orca plans the supports on the real part, exactly as without cut planes; the rewrite prints
                # them flat at those heights, each piece just before the plugin's layers reach it
                st.support_reslice = st.support_interleave = True
                st.warnings.append(f"{inter_note}: planned on the part's real shape (the same supports as without the "
                                   "planes) and printed flat; above the planes each piece goes in just before the "
                                   "tilted layers reach its height")
            elif segments and sup.get("flat", False):
                late = flat_late_share(fld, st.support_need, 2.0 * lh)
                st.support_flat = late <= 0.002
                if st.support_flat:
                    st.warnings.append(f"{flat_note} (supports.flat): beside the low side of a tilted part they stand up "
                                       f"to {flat_lead(fld, st.mesh):.0f} mm taller than it while it prints; check that "
                                       "the print head clears them")
                else:
                    st.warnings.append(f"{note}: the tilted layers reach {100 * late:.0f} % of the surfaces that need "
                                       "support before flat supports could; a plane that falls towards the overhang "
                                       "lets them print flat")
            elif segments and tree and sup.get("reslice", True):
                # Orca plans the trees on the real part, exactly as without cut planes; the rewrite re-slices
                # all of them into the plugin's layers, a whole branch section at a time
                st.support_reslice = True
                st.warnings.append(f"{tree_note}: planned on the part's real shape, the same trees as without the "
                                   "planes; they print in the plugin's layers, like the part beside them")
            elif segments and tree:
                st.warnings.append(f"{tree_note}: above a plane the trees print in the tilted layers, and their branches "
                                   "move in layers that print nothing there, so they change shape at the plane; where a "
                                   "branch would start in the air the plugin prints a support column under it. Normal "
                                   "supports stay straight")
            if st.support_reslice:
                view = real_view(st.mesh, phis)
            elif st.support_flat:
                view = flat_view(fld, st.mesh, phis, st.support_need, lh)
            else:
                geoms = []
                for layer in layers:
                    polys = [expolygon_to_shapely(sf.expolygon) for r in layer.regions() for sf in r.slices.surfaces]
                    g = shapely.union_all(polys) if polys else None
                    geoms.append(None if g is None or g.is_empty else g)
                view = support_view(geoms, phis, fld, st.support_need, lh)
            for layer, g in zip(layers, view):
                regions = layer.regions()
                saved.append([[_copy_surface(sf) for sf in r.slices.surfaces] for r in regions])
                if regions:
                    regions[0].slices.set(shapely_to_expolygons(g) if g is not None else [], orca.host.SurfaceType.stInternal)
                    for r in regions[1:]:
                        r.slices.clear()
                layer.make_slices()
            st.support_saved = saved
        except Exception as exc:  # keep Orca's own plan rather than fail the slice
            st.support_saved = saved or None
            self._support_view_out(ctx)
            st.warnings.append(f"supports planned on the tilted layers ({type(exc).__name__}: {exc})")

    def _support_view_out(self, ctx, late: bool = False) -> bool:
        """Put the layer outlines back. True when they were out (Orca planned on the real shape)."""
        obj = ctx.object
        st = _state_for(obj) if obj is not None else None
        if st is None or st.support_saved is None:
            return False
        saved, st.support_saved = st.support_saved, None
        for layer, kept in zip(obj.layers(), saved):
            for r, surfaces in zip(layer.regions(), kept):
                r.slices.set(surfaces)
            layer.make_slices()
        if late:  # the support step didn't run in this pass after all
            st.support_real_shape, st.support_flat, st.support_reslice = False, False, False
            st.support_interleave = False
        return True

    # ------------------------------------------------------------ toolpaths
    def _on_prepare_infill(self, ctx):
        """The curved shells take the place of the top layers of Orca's top skin under them. Orca sees the
        layers cut back under the shells as a top and gives them a whole top skin of their own (a top surface
        and solid layers): the shells lay on it. Under the shells only the rest of Orca's skin stays solid
        (top shell layers less the shells, at least one, the lowest a bridge over the infill); the top
        surface there becomes solid infill and the layers below sparse infill, as with no cut."""
        obj = ctx.object
        st = _state_for(obj) if obj is not None else None
        if st is None or st.plan is None or st.plan.empty or not st.plan.layer_cuts:
            return orca.ExecutionResult.success()
        try:
            return self._skin(ctx, obj, st)
        finally:
            layers = obj.layers()
            for c in st.carriers:  # (toolplan.py) a filament the shells need, loaded by Orca itself
                layers[c.layer].regions()[c.region].fill_surfaces.append(shapely_to_expolygons(c.area),
                                                                         orca.host.SurfaceType.stTop)

    @staticmethod
    def _skin(ctx, obj, st):
        get = getter(ctx, obj)
        lh = _num(get, "layer_height", 0.2)
        k = int(_num(get, "top_shell_layers", 4))
        thick = _num(get, "top_shell_thickness", 0.0)
        if thick > 0 and lh > 0:
            k = max(k, int(math.ceil(thick / lh - 1e-6)))
        n = max((s.index for s in st.plan.shells), default=0)
        b = int(_num(get, "bottom_shell_layers", 3))
        bthick = _num(get, "bottom_shell_thickness", 0.0)
        if bthick > 0 and lh > 0:
            b = max(b, int(math.ceil(bthick / lh - 1e-6)))
        w = _num(get, "outer_wall_line_width", 0.0) or _num(get, "line_width", 0.0) or 0.45
        loops = max(int(_num(get, "wall_loops", 2)), 1)
        walls = w + (loops - 1) * (_num(get, "inner_wall_line_width", 0.0) or w)
        changed = skin_under_shells(obj.layers(), st.plan.layer_cuts, n, k, b, walls)
        st.skin_retyped = changed
        return orca.ExecutionResult.success(f"non-planar: {changed} infill areas under the curved shells "
                                            f"re-typed (the shells are the top {n} of {k} top shell layers)")

    def _on_toolpaths(self, ctx, final: bool):
        obj = ctx.object
        st = _state_for(obj) if obj is not None else None
        if st is None:
            return orca.ExecutionResult.success()
        layers = obj.layers()
        if layers:
            # the first layer that prints (cut planes can leave the bottom layers empty): Orca labels an
            # object only in layers where it prints, and labels are matched by that layer's height
            first = next(((L, b) for L in layers for b in (_first_layer_bbox(L),) if b is not None), None)
            st.first_layer_bbox = first[1] if first else None
            if first:
                st.first_layer_z = float(first[0].print_z)
            if final:
                st.layer_boxes = _layer_boxes(layers)
                st.own_flow = _own_flow(layers, ctx.config_value)
            if st.bridge_params is not None:
                st.bridge_air = _bridge_air(layers)
                note = "catenary bridges: Orca made no bridge over air in this object (nothing to curve)"
                if not st.bridge_air and note not in st.warnings:
                    st.warnings.append(note)
        if final and st.warnings:
            text = f"Non-planar, {st.name}:\n" + short(st.warnings)
            if _SHOWN.get(st.name) != text:
                _SHOWN[st.name] = text
                notify(text)
        return orca.ExecutionResult.success()

    # --------------------------------------------------------------- export
    def _on_gcode(self, ctx):
        path = ctx.gcode_path
        with open(path, encoding="utf-8", errors="surrogateescape") as fh:  # bytes that aren't UTF-8 stay as they are
            text = fh.read()
        done = self.rewrite(ctx, text)
        if not isinstance(done, Export):  # nothing to do, or why it can't
            return done
        if done.gcode is not None:
            with open(path, "w", encoding="utf-8", errors="surrogateescape", newline="\n") as fh:  # as Orca's, on Windows too
                fh.write(done.gcode)
        LAST_GCODE[0] = {"time": time.strftime("%H:%M"), "summary": done.summary, "objects": done.objects, "groups": done.numbers,
                         "took": done.took, "notes": done.notes}
        FRESH[0] = True  # the slice is done: the next one lists its own objects
        _status_to_windows()
        notify(_message(done.summary, done.took, done.warnings), warning=bool(done.warnings))
        return orca.ExecutionResult.success("non-planar: " + "; ".join([done.summary, *done.notes]))

    def rewrite(self, ctx, text: str):
        """The sliced file's text as the plugin prints it (an Export), or Orca's result when there is nothing to do or it
        can't. Writes nothing and tells nobody: the export does that, and the preview tab only looks (preview.py)."""
        with _REWRITING:
            return self._rewrite(ctx, text)

    def _rewrite(self, ctx, text: str):
        cfg = self._config(ctx)
        if cfg.get("_error"):
            return orca.ExecutionResult.failure(orca.PluginResult.RecoverableError, "non-planar: " + cfg["_error"])
        states = list(REGISTRY.values())
        by_group = groups.settings_of(cfg)
        if all(s.mode == "off" for s in states) and not by_group["on"]:
            return _nothing_to_do()
        if PROCESSED_MARKER in text[:4096]:  # Bambu profiles: Orca already ran us right after slicing
            return orca.ExecutionResult.skipped("non-planar: G-code already processed")
        if "; printing object " not in text:
            return orca.ExecutionResult.failure(
                orca.PluginResult.RecoverableError,
                "non-planar: the G-code has no object labels, so nothing was changed. "
                "Turn on Print settings > Others > Label objects and export again.")
        printed = set(re.findall(r"^;\s*printing object (.*) id:\d+ copy \d+\s*$", text, flags=re.M))
        get = ctx.config_value
        states = [s for s in states if s.name in printed]  # other plates and removed objects keep their state
        states, unsure = plates.of_this_file(states, text, settings_from_config(get).relative_e)
        models = _models_of(states)
        bent = {s.name for s in states if s.mode != "off"}  # (R148) a flat part of the same name has its own label
        flat = [object_transform(s, 0.0) for s in states if s.mode == "off" and s.name in bent and s.world_xy
                and s.first_layer_bbox is not None]
        states = [s for s in states if s.mode != "off"]
        if not states and not by_group["on"]:
            return _nothing_to_do()
        if re.search(r"^;\s*(?:TYPE|FEATURE):\s*Support", text, flags=re.M | re.I):
            # supports in the file but no checks (an Orca that skipped the support step for us)
            for s in states:
                if s.layer_field is not None and s.mesh is not None and s.solid is None:
                    _support_checks(s, get, force=True)
        settings = settings_from_config(get)
        settings.max_segment = float(cfg.get("max_segment", 0.5))
        settings.travel_lift = max(settings.travel_lift, float(cfg.get("travel_lift", 0.6)))
        settings.max_print_height = float(cfg.get("max_print_height", 0.0) or 0.0)
        settings.support_columns = bool(cfg["supports"].get("columns", True))
        clear = cfg.get("clearance") or {}
        settings.head_radius = float(clear.get("envelope_radius", 40.0) or 40.0)
        settings.head_nozzle = float(clear.get("nozzle_height", 2.0) or 0.0)
        settings.gantry_height = float(clear.get("gantry_height", 0.0) or 0.0)
        sp = float(cfg["curved_tops"].get("speed") or 0)
        if sp > 0:
            settings.top_speed = sp
            settings.per_tool.pop("top_speed", None)
        if not states:  # every part flat, as Orca sliced it: only its place in the file changes
            return self._export_groups(ctx, by_group, cfg, settings, text, printed, models)
        transforms = [object_transform(s, settings.z_offset) for s in states]
        for s, t in zip(states, transforms):
            t.flow_ratios = flow_ratios(lambda key, own=s.own_flow: own[key] if key in own else get(key))
        rw = GcodeRewriter(settings, transforms, flat, plates.unique_labels(text))
        if any(s.vase is not None or s.weave is not None for s in states):
            rw.calibrate(text.splitlines())  # which labels are whose: parts of one name can differ
        labels = [{k for k, o in rw.label_tf.items() if o is t} or None for t in transforms]
        vases = _vase_params(states, transforms, labels, text, get, settings)
        weaves = _weave_params(states, transforms, labels, text, settings)
        out = rw.rewrite(text)
        if vases:  # single wall, as Orca's Spiral vase: on the finished G-code, as Orca does it on its own
            from .gcode import vase

            lines, vstats, vnotes = vase.apply(out.splitlines(), vases, settings.relative_e)
            out = "\n".join(lines) + "\n"
            for k, v in vstats.items():
                rw.stats[k] = rw.stats.get(k, 0) + v
            rw.warnings += vnotes
        if weaves:  # woven walls: on the finished G-code too
            from .gcode import weave

            lines, wstats, wnotes = weave.apply(out.splitlines(), weaves, settings.relative_e)
            out = "\n".join(lines) + "\n"
            for k, v in wstats.items():
                rw.stats[k] = max(rw.stats.get(k, 0), v) if k == "woven_walls" else rw.stats.get(k, 0) + v
            rw.warnings += wnotes
        if (rw.stats.get("support_in_air_mm") and "tree" in str(get("support_type") or "").lower()
                and any(isinstance(s.layer_field, SegmentField) and not s.support_reslice for s in states)):
            rw.warnings.append("tree supports with cut planes, planned on the tilted layers: branches that move in the "
                               "layers between a plane's flat and tilted parts start in the air at the plane; "
                               "supports.reslice plans them on the part's real shape")
        if any(s.wave is not None and s.wave_mode in ("top", "infill") and s.layer_field is None for s in states) \
                and not rw.stats.get("wave_moves"):
            rw.warnings.append("waves are on, but nothing was waved: Orca printed no top shells or sparse infill "
                               "for them")
        if any(s.bridge_params is not None and s.bridge_air for s in states) and not rw.stats.get("bridges_curved"):
            rw.warnings.append("catenary bridges are on, but no bridge line was curved: none spans the shortest "
                               "bridge length over air")
        out, grouped, gnotes, numbers = _by_group(out, by_group, cfg, get, settings, models)
        rw.warnings += gnotes
        out, took = _print_time(text, out, get, settings.relative_e, moved=bool(grouped), numbers=numbers)
        warnings = list(dict.fromkeys(unsure + rw.warnings))
        summary = (grouped + ", " if grouped else "") + _summary(rw.stats) + took
        return Export(out, summary, took, warnings, [s.name for s in states], numbers,
                      list(dict.fromkeys(warnings + [w for s in states for w in s.warnings])))

    def _export_groups(self, ctx, by_group: dict, cfg: dict, settings, text: str, printed: set, models=None):
        """The export when no part has a non-planar mode: printed by group, or left as it is with a note why."""
        get = ctx.config_value
        out, grouped, warnings, numbers = _by_group(text, by_group, cfg, get, settings, models)
        took = ""
        if grouped:
            out, took = _print_time(text, out, get, settings.relative_e, moved=True, numbers=numbers)
        return Export(f"{PROCESSED_MARKER}\n{out}" if grouped else None, (grouped or "nothing changed") + took, took,
                      warnings, sorted(printed), numbers, warnings)


def _message(summary: str, took: str, warnings: list) -> str:
    """The export's message on the plate. Orca shows its first two lines, and its own print time stays what it was: ours first."""
    if took:
        summary = took.removeprefix(", ") + ", " + summary.removesuffix(took)
    return "Non-planar: " + summary + ("\n" + short(warnings) if warnings else "")


def _models_of(states: list):
    """(name, instance id or "") -> the size of that part's model, or None: by the id where the file has them (Bambu),
    else by the name where all parts of it are alike."""
    ids = {i: s.model for s in states for i in s.instance_ids}
    names: dict = {}
    for s in states:
        names.setdefault(s.name, set()).add(tuple(round(v, 2) for v in s.model) if s.model else None)
    return lambda name, uid: ids.get(uid) or (next(iter(names[name])) if len(names.get(name, ())) == 1 else None)


def _by_group(text: str, by_group: dict, cfg: dict, get, settings, models=None) -> tuple[str, str, list, dict | None]:
    """(the G-code printed group by group, what was done, notes, each group's numbers for the tab); as it was when By
    group is off or can't. An error in it never costs the export: the file stays layer by layer, and the note says so."""
    SLICED[0] = None
    if not by_group["on"]:
        return text, "", [], None
    from . import grouporder
    from .gcode import groups as pass_
    from .gcode import start

    nozzles = Nozzles(get, exported=True)
    colours = start.each(get("filament_colour"))

    def corners(v):
        pts = [q.split("x") for q in str(v or "").split(",") if "x" in q]
        try:
            P = np.array([[float(a), float(b)] for a, b in pts])
        except ValueError:
            return None
        return (*P.min(axis=0).tolist(), *P.max(axis=0).tolist()) if len(P) >= 3 else None

    try:
        of = settings.of_tool
        lines, stats, notes_ = pass_.apply(text.splitlines(), by_group, pass_.Params(
            clearance=cfg.get("clearance"), relative_e=settings.relative_e, firmware_retract=settings.firmware_retract,
            travel_feed=lambda t: of(t).travel_speed * 60.0, z_feed=lambda t: of(t).travel_speed_z * 60.0,
            retract=lambda t: of(t).retract_length, retract_feed=lambda t: of(t).retract_speed * 60.0,
            deretract_feed=lambda t: of(t).deretract_speed * 60.0, lift=settings.travel_lift,
            rod_height=_num(get, "extruder_clearance_height_to_rod", 0.0),
            rod_reach=_num(get, "extruder_clearance_dist_to_rod", 0.0),
            radius=_num(get, "extruder_clearance_radius", 0.0), nozzle_height=_num(get, "nozzle_height", 0.0),
            bed=corners(get("printable_area")), bambu=settings.bbl_tags,
            by_object=str(get("print_sequence") or "").strip().lower() == "by object", cooling=_cooling(get),
            one_nozzle=str(get("single_extruder_multi_material") or "0").strip() in ("1", "true", "True"),
            any_support=settings.support_filament == 0 and settings.support_interface_filament == 0,
            model=models,
            starts=(lambda first, tools: start.choices(get, first, tools)) if settings.bbl_tags else None,
            flush=grouporder.flushing(get("flush_volumes_matrix"), _num(get, "flush_multiplier", 1.0), len(colours), settings.bbl_tags,
                                      0.0 if settings.bbl_tags else _num(get, "prime_volume", 45.0), own=_num(get, "grab_length", 0.0)),
            nozzle=nozzles.of,
            change_time=sum(_num(get, k, 0.0) for k in ("machine_load_filament_time", "machine_unload_filament_time",
                                                        "machine_tool_change_time")),
            colours=tuple(colours),
            plastic=lambda t: (of(t).flow_ratio / max(of(t).filament_area, 1e-6), of(t).max_volumetric, nozzles.diameter(t)),
            layer_height=_num(get, "layer_height", 0.2), pause=str(get("machine_pause_gcode") or ""),
            moving=str(get("printer_structure") or "").strip().lower() == "i3"))
    except Exception as err:
        trace("by group: " + traceback.format_exc())
        return text, "", [f"By group: an error in the plugin ({type(err).__name__}: {err}), so the plate prints layer by "
                          "layer as Orca sliced it"], None
    if not stats:
        return "\n".join(lines) + "\n", "", notes_, None
    SLICED[0] = {"settings": groups.same_settings(cfg), "height": _num(get, "layer_height", 0.2), "check": stats["check"],
                 "order": stats["numbers"]["keys"], "items": stats["items"]}
    return "\n".join(lines) + "\n", pass_.summary(stats), notes_, _group_numbers(stats, by_group["by"], get)


def _group_numbers(stats: dict, by: str, get) -> dict:
    """Each group's grams and flushed filament, beside Orca's order (the times come with _print_time)."""
    density, wide = _list(get, "filament_density", 1.24), _list(get, "filament_diameter", 1.75)

    def grams(mm: dict) -> float:
        return round(sum(v * np.pi / 4 * wide[t % len(wide)] ** 2 * density[t % len(density)] / 1000.0 for t, v in mm.items()), 2)

    n = stats["numbers"]
    flush = [grams(m) for m in n["flush"]]
    all_of = {0: n["raised"]}
    for m in n["flush"]:
        for t, v in m.items():
            all_of[t] = all_of.get(t, 0.0) + v
    return {"by": by, "rows": [{"key": k, "name": name, "grams": grams(m), "flush": f, "seconds": None}
                               for k, name, m, f in zip(n["keys"], n["names"], n["parts"], flush)],
            "changes": stats["changes"], "before": stats["changes_before"], "flush": grams(all_of),
            "flush_before": grams(n["before"]), "seconds": None, "seconds_before": None, "marks": stats["marks"]}


def _group_times(numbers: dict, each: list, before: float, after: float) -> None:
    """Each group's print time, from the seconds of every line."""
    t = np.cumsum([0.0, *each])
    ends = [m[0] for m in numbers["marks"][1:]] + [len(each)]
    got = [0.0] * len(numbers["rows"])
    for (a, g), b in zip(numbers["marks"], ends):
        if g >= 0:
            got[g] += float(t[min(b, len(each))] - t[min(a, len(each))])
    for row, s in zip(numbers["rows"], got):
        row["seconds"] = round(s)
    numbers.update(seconds=round(after), seconds_before=round(before))


def _cooling(get):
    """The filaments' cooling settings, for layers the plugin makes shorter (gcode/groups.py)."""
    from .gcode import vase

    return vase.VaseParams("", 0.0, per={k: _list(get, k, d) for k, d in _COOLING},
                           fan_min_pwm=int(_num(get, "part_cooling_fan_min_pwm", 0)))


_COOLING = (("fan_min_speed", 60.0), ("fan_max_speed", 100.0), ("slow_down_layer_time", 6.0),
            ("fan_cooling_layer_time", 60.0), ("close_fan_the_first_x_layers", 1), ("full_fan_speed_layer", 0),
            ("reduce_fan_stop_start_freq", 0), ("slow_down_min_speed", 20.0), ("slow_down_for_layer_cooling", 1),
            ("dont_slow_down_outer_wall", 0))


def _list(get, key: str, default) -> list:
    """One value per filament of an Orca list."""
    v = get(key)
    vals = []
    for part in re.split(r"[,;]", str(v)) if v is not None else []:
        part = part.strip().rstrip("%")
        try:
            vals.append(float(part))
        except ValueError:
            pass
    return vals or [default]


def _print_time(before: str, after: str, get, relative_e: bool, moved: bool = False, numbers: dict | None = None) -> tuple[str, str]:
    """(the G-code with its real print time in the countdown and the comments, and its real filament in the comments;
    what to say about the time); ``numbers`` (By group) gets the groups' times. Never stops an export: with an error
    the file keeps Orca's times."""
    from .gcode import timing

    each: list = []
    used: tuple[dict, dict] = ({}, {})
    try:
        told = timing.tell(before, after, timing.Limits.of(get), relative_e, moved, each, used, _num(get, "nozzle_volume", 0.0))
        after = timing.tell_filament(told[0] if told else after, *used, _list(get, "filament_diameter", 1.75),
                                     _list(get, "filament_density", 1.24), _list(get, "filament_cost", 0.0))
        after = timing.tell_changes(before, after)
        if numbers is not None and told is not None:
            _group_times(numbers, each, told[1], told[2])
    except Exception as err:
        trace(f"print time left as Orca's: {type(err).__name__}: {err}")
        if numbers is not None:
            numbers.pop("marks", None)
        return after, ""
    if numbers is not None:
        numbers.pop("marks", None)
    if told is None:
        return after, ""
    _, orca_s, real_s = told
    return after, f", prints about {timing.span(real_s)} (Orca shows {timing.span(orca_s)}, its time before the plugin)"


def _vase_params(states, transforms, labels, text, get, settings) -> list:
    """Single wall, as Orca's Spiral vase, for the objects that print alone in their spiral layers (as Orca's own
    needs); the others print with Helical, and the note says why. Orca's numbers for the pass (gcode/vase.py)."""
    from .gcode import vase

    out = []
    want = [(s, t, ls) for s, t, ls in zip(states, transforms, labels) if s.vase is not None]
    if not want:
        return out

    per = {k: _list(get, k, d) for k, d in (*_COOLING, ("filament_max_volumetric_speed", 0.0))}
    nozzles = Nozzles(get, exported=True)
    for s, t, ls in want:
        tool = max(s.filament - 1, 0)
        nozzle, settings = nozzles.diameter(tool), settings.of_tool(tool)
        z_first = s.vase + t.z_shift
        why = vase.blocked(text, s.name, z_first, settings.relative_e, ls)
        if why:
            s.warnings.append(f"single wall (as Orca's Spiral vase) needs the object to print alone in its layers, as "
                              f"Orca's own does (one object on the plate, or Print sequence: By object); {why}, so "
                              "it prints with Helical instead")
            continue
        t.helical = None
        out.append(vase.VaseParams(
            name=s.name, z_first=z_first, labels=ls,
            start_flow=_num(get, "spiral_starting_flow_ratio", 0.0),
            finish_flow=_num(get, "spiral_finishing_flow_ratio", 0.0),
            smooth=_on(get, "spiral_mode_smooth"),
            smooth_reach=_num(get, "spiral_mode_max_xy_smoothing", 2.0 * nozzle, nozzle),
            min_segment=max(1e-6, 2.0 * _num(get, "resolution", 0.012)),
            clockwise=str(get("wall_direction") or "ccw").strip().lower() in ("cw", "clockwise"),
            outer_speed=nozzles.value("outer_wall_speed", tool, 200.0) or 200.0,
            filament_area=settings.filament_area, travel_feed=settings.travel_speed * 60.0,
            z_feed=settings.travel_speed_z * 60.0, retract=settings.retract_length,
            retract_feed=settings.retract_speed * 60.0, deretract_feed=settings.deretract_speed * 60.0,
            max_segment=settings.max_segment, fan_min_pwm=int(_num(get, "part_cooling_fan_min_pwm", 0)),
            lift=max(settings.travel_lift, 0.2), z_shift=t.z_shift,
            width=s.vase_width, per=per))
    return out


def _weave_params(states, transforms, labels, text, settings) -> list:
    """Woven walls for the objects that print alone in their layers; the others keep Helical's older spiralling outer
    wall, and the note says why (gcode/weave.py)."""
    from .gcode import weave

    out = []
    for s, t, ls in zip(states, transforms, labels):
        if s.weave is None:
            continue
        z_from, z_to = s.weave[0] + t.z_shift, s.weave[1] + t.z_shift
        why = weave.blocked(text, s.name, z_from, z_to, settings.relative_e, ls)
        if why:
            s.warnings.append(f"woven walls need the object to print alone in its layers (one object on the plate, or "
                              f"Print sequence: By object); {why}, so its outer wall spirals as before instead (needs "
                              "Orca's seam position Aligned)")
            continue
        t.helical = None
        ms = settings.of_tool(max(s.filament - 1, 0))
        out.append(weave.WeaveParams(
            name=s.name, labels=ls, z_from=z_from, z_to=z_to, change=s.weave[2], scarf=bool(s.weave[3]) if len(s.weave) > 3 else True,
            travel_feed=ms.travel_speed * 60.0, z_feed=ms.travel_speed_z * 60.0,
            retract=ms.retract_length, retract_feed=ms.retract_speed * 60.0,
            deretract_feed=ms.deretract_speed * 60.0, lift=max(0.2, ms.travel_lift),
            min_travel=max(ms.retract_min_travel, 0.5), max_segment=ms.max_segment,
            max_volumetric=ms.max_volumetric, filament_area=ms.filament_area))
    return out


_SUMMARY = (("vase_layers", "{} layers printed as one spiralling wall, as Orca's Spiral vase (no seam, retraction or "
                            "lift between them)"),
            ("overhangs_printed", "{} overhangs printed as arcs or waves"),
            ("overhang_lines_curved", "{} overhang lines printed in curved layers"), ("bridges_curved", "{} bridge lines curved"), ("moves_clipped", "{} planar moves trimmed for curved bottoms or overhangs"),
            ("interface_moves_curved", "{} support moves bent to the curved underside"),
            ("interface_moves_left_out", "{} support moves left out under the curved interface layer"),
            ("woven_layers", "{} layers printed with woven walls"),
            ("helical_wall_moves", "{} wall moves made helical (no step at the seam)"),
            ("contoured_moves", "{} top-surface moves contoured towards the real top"),
            ("walls_lowered", "{} wall moves lowered to the real top"),
            ("tip_points_raised", "{} contoured points kept out of the bead beside them (the nozzle's flat tip)"),
            ("tip_points_pressing", "{} contoured points would press the nozzle's flat tip into the bead beside them "
                                    "(tip check Report: left as they are)"),
            ("orca_contours_leveled", "{} moves of Orca's Z contouring printed at their layer (Orca measures its "
                                      "shifts from flat layers; in the plugin's layers its own Z contouring, Layers "
                                      "tab, follows the real top)"),
            ("helical_loops_skipped", "{} wall loops left flat (seam not aligned with the layer below or the wall "
                                      "beside, or not closed)"),
            ("helical_loops_reversed", "{} wall loops left flat: beside a spiralling wall that runs the other way "
                                       "round (Orca prints the walls around a hole clockwise)"),
            ("helical_one_wall", "{} object(s) one wall thick: Helical's Single wall (as Orca's Spiral vase) prints "
                                 "this spiral without the retraction and lift at each layer change that Helical keeps "
                                 "(the head's jump at each layer's start)"),
            ("wave_moves", "{} moves waved"), ("support_moves_dropped", "{} support moves inside the part left out"),
            ("flow_limited_moves", "{} thick-layer moves slowed to the filament's flow limit"),
            ("support_moves_unneeded", "{} support moves holding nothing up left out"),
            ("support_resliced_layers", "tree supports re-sliced into {} of the plugin's layers"),
            ("support_interleaved", "supports printed flat in {} pieces between the plugin's layers"),
            ("moves_lifted_by_check", "{} travels lifted over printed plastic by the final check"),
            ("spiral_lifts_straight", "{} spiral lifts made straight (the turn would pass through plastic printed "
                                      "higher)"),
            ("filament_changes_added", "{} filament changes added (copies of Orca's) for support in its own filament"),
            ("filament_changes_left_out", "{} of Orca's filament changes left out: nothing of the object printed in "
                                          "that filament there any more"),
            ("lifts_before_printer_commands", "{} lifts over everything printed before the printer's own commands "
                                              "(macros, pauses: the plugin can't see where they move the nozzle)"),
            ("tower_layers_added", "{} prime tower layers added on top of Orca's for those changes (Orca's own purge "
                                   "and priming there)"),
            ("tower_wipes", "{} thin wipes on the prime tower after those changes"),
            ("filament_purged_mm", "those changes purge {} mm of filament more into the chute than Orca's (Orca "
                                   "purges that on its prime tower; the plugin's changes have none)"),
            ("travels_retracted", "{} travels retracted that Orca didn't retract for (lifted off the layer or after "
                                  "left-out support, they'd string)"),
            ("support_pieces_other_filament", "{} support pieces printed with the filament loaded then: no filament "
                                              "change of Orca's to copy"),
            ("shells_other_filament", "{} of the plugin's own layers printed with the filament loaded then: Orca loads no "
                                      "other for them there"),
            ("support_pieces_other_filament_two_nozzles", "{} support pieces printed with the filament loaded then: Orca "
                                                          "has no section of their filament in time, and the plugin adds "
                                                          "no filament changes on a printer with two nozzles (H2D)"),
            ("support_column_layers", "support columns in {} layers under support that would start in the air"))


def _summary(stats: dict) -> str:
    out = f"{int(stats['moves_remapped'])} moves remapped, {int(stats['shells_inserted'])} shells inserted"
    for key, text in _SUMMARY:
        if stats.get(key):
            out += ", " + text.format(int(stats[key]))
    return out


def _kind(name: str) -> str | None:
    d = cfgmod.parse_directive(name)
    return d.kind if d is not None else None


#: the "pick a mode" note was shown (once per session)
_OFF_NOTED: list = []
#: support-only re-runs answered with a full re-slice: object name -> when (time.monotonic)
_RESLICE_ASKED: dict = {}


#: (object name, id) the note about an earlier part's settings was shown for
_EARLIER_SAID: set = set()


def _parts(ctx, mo) -> dict:
    """The project's parts, as :mod:`ownership` needs them: those on other plates too, a copy may be there."""
    try:
        return ownership.here([*ctx.print.model().objects(), mo])
    except Exception:
        pass
    try:
        return ownership.here([*(o.model_object() for o in ctx.print.objects()), mo])
    except Exception:
        return ownership.here([mo])


def _wanted(cfg: dict, mo) -> tuple[dict, list, list, str]:
    """``(settings, np: modifiers, notes, all of it as text)`` for a part, from the settings :func:`_for_this_part` gives."""
    directives = [d for d in (cfgmod.parse_directive(v.name) for v in mo.volumes()) if d is not None]
    eff = cfgmod.object_settings(cfg, directives, mo.name)
    eff["_planes"], said = _planes_in_use(cfg, mo.name, eff, directives)
    text = "off" if eff["mode"] == "off" else json.dumps(
        {k: v for k, v in eff.items() if k not in ("objects", "cut_planes", "by_group")}, sort_keys=True, default=str)
    return eff, directives, said, text


def _for_this_part(cfg: dict, mo, parts: dict) -> dict:
    """The settings with this part's own ones under its name, without those of parts it shares the name with, or of an
    earlier one (deleted and imported again: a new part, it follows Global); a note says so, once per part."""
    out, e = ownership.mine(cfg, mo.name, int(mo.id()), parts, cutplanes.saved_objects(cfg.get("cut_planes")))
    if e and (mo.name, mo.id()) not in _EARLIER_SAID:
        _EARLIER_SAID.add((mo.name, mo.id()))
        where = "Object, Use them" if e["own"] else "Cut planes, Use them"
        notify(f"{mo.name}: an earlier part with this name had settings of its own ({e['text']}). This one is new, so it "
               f"follows Global. To use them again: Non-planar settings > {where}.", warning=False)
    return out


def part_field(eff: dict, mesh: Mesh, cuts: list, frame: tuple | None, layer_height: float) -> Field | None:
    """The layers a part would get when Orca slices it (for the By group tab, which asks before that). ``eff``: its settings
    (:func:`_wanted`); ``mesh``: it, standing on z = 0; ``cuts``: its np:cut modifiers, ``frame``: as ``ObjectState``'s.
    None: flat layers, or settings it can't use."""
    lh = max(float(layer_height), 0.02)
    tops = lh * np.arange(1, max(int(np.ceil(float(mesh.bounds[1][2]) / lh - 1e-6)), 1) + 1)
    st = ObjectState(key="", name="", mode=eff["mode"], frame=frame)
    try:
        return NonPlanarCapability._build_field(eff, mesh, cuts, [SimpleNamespace(print_z=float(z), height=lh) for z in tops], st,
                                                {"layer_height": lh}.get)
    except (Refused, ValueError):
        return None


def _planes_in_use(cfg, name, eff, directives) -> tuple[dict | None, list]:
    """The object's saved cut planes when they apply, and what to say about them.
    Planes are the object's own choice: they win over the global mode, but not
    over an np: mode modifier on it."""
    saved = cutplanes.saved_objects(cfg.get("cut_planes")).get(name)
    planes = [p for p in (saved.get("planes") or []) if isinstance(p, dict) and p.get("enabled", True) is not False] \
        if isinstance(saved, dict) else []
    if not planes or eff["mode"] == "off":
        return None, []
    explicit = cfgmod.explicit_mode(directives, cfgmod.own_settings(cfg, name))
    if explicit is not None and explicit != "tilted":
        by = f"its np:{explicit} modifier" if cfgmod.explicit_mode(directives) else f"its own mode in the plugin window ({explicit})"
        return None, [f"{name!r} has cut planes, but {by} wins: planes not used"]
    out = []
    if eff["mode"] in ("conformal", "conical", "spherical", "planar", "helical", "overhangs"):
        out.append(f"{name!r} has cut planes from the Cut planes tool: printed in tilted layers, not {eff['mode']}. "
                   f"Remove its planes, or add an np:{eff['mode']} modifier, for {eff['mode']}")
    eff["mode"] = "tilted"
    return saved, out


def _own_flow(layers, get) -> dict:
    """Orca's flow ratios set for this object alone: setting -> value (the others follow the print's, which can change
    without a new slice)."""
    try:
        own = main_region(layers).region().config_value
        mine = {key: own(key) for key in FLOW_SETTINGS}
    except Exception:
        return {}
    return {k: v for k, v in mine.items() if v is not None and str(v).strip() and str(v).strip() != str(get(k)).strip()}


def object_transform(st: ObjectState, z_offset: float) -> ObjectTransform:
    """What the G-code rewrite does with this object."""
    zs = st.raft + z_offset
    t = ObjectTransform(name=st.name, z_shift=zs, first_layer_bbox=st.first_layer_bbox, first_layer_z=st.first_layer_z,
                        world_xy=list(st.world_xy), seq=st.seq, instance_ids=st.instance_ids,
                        z_top=st.top + zs if st.top > 0 else None)
    fld = st.layer_field
    if fld is not None:
        t.z_of = lambda x, y, zg: fld.z_of(x, y, np.asarray(zg, dtype=float) - zs) + zs
        t.flow_of = lambda x, y, zg: fld.thickness_factor(x, y, np.asarray(zg, dtype=float) - zs)
        t.phi_of = lambda x, y, zg: fld.phi(x, y, np.asarray(zg, dtype=float) - zs) + zs
        t.layer_slope = notes.layer_slope(fld)
        if st.layer_print_z and len(st.layer_heights) == len(st.layer_print_z):
            tops_g = np.asarray(st.layer_print_z, dtype=float) + z_offset
            hs = np.asarray(st.layer_heights, dtype=float)

            def layer_h_at(zg, tops_g=tops_g, hs=hs):  # the thickness of the layer whose top is nearest
                zg = np.asarray(zg, dtype=float)
                if len(tops_g) == 1:
                    return np.full(zg.shape, hs[0])
                i = np.clip(np.searchsorted(tops_g, zg), 1, len(tops_g) - 1)
                return hs[np.where(np.abs(tops_g[i - 1] - zg) <= np.abs(tops_g[i] - zg), i - 1, i)]

            t.layer_h_at = layer_h_at
        if isinstance(fld, SegmentField):
            t.z_of_owned = lambda x, y, zg, zown: fld.z_of(x, y, np.asarray(zg, dtype=float) - zs,
                                                           phi_own=np.asarray(zown, dtype=float) - zs) + zs
            cuts = fld.cut_heights()
            if cuts is not None and st.mesh is not None:
                t.first_over = lambda x, y, zg, zown: fld.first_over(x, y, np.asarray(zg, dtype=float) - zs,
                                                                     np.asarray(zown, dtype=float) - zs)
                lo, hi = st.mesh.bounds
                t.floor_box = (float(lo[0]), float(lo[1]), float(hi[0]), float(hi[1]))
                t.floor_z = (cuts[0] - 1.0 + zs, cuts[1] + 1.0 + zs)
            if (st.support_flat or st.support_reslice) and st.support_real_shape:
                # supports planned on the part cut flat print in the flat base layers (re-sliced:
                # only under the cut planes; above them the rewrite prints them in the tilted layers)
                thick = 1.0 / fld.c if math.isfinite(fld.z0) and fld.c > 0 else 1.0
                t.support_flat, t.support_reslice = True, bool(st.support_reslice)
                t.support_interleave = bool(st.support_interleave)
                if st.support_reslice:  # planned on the real part: Orca's layer value is the real height
                    t.support_z_of = lambda x, y, zg: np.broadcast_to(np.asarray(zg, dtype=float), np.shape(x)).copy()
                else:
                    t.support_z_of = lambda x, y, zg: np.broadcast_to(
                        np.asarray(fld.base_z(np.asarray(zg, dtype=float) - zs), dtype=float) + zs, np.shape(x)).copy()
                t.support_flow = lambda x, y, z: np.where(np.asarray(z, dtype=float) - zs > fld.z0, thick, 1.0) \
                    + 0.0 * np.asarray(x, dtype=float)
        if st.solid is not None:
            t.inside = st.solid.inside
        if st.support_need is not None:
            t.support_needed, t.support_touch = st.support_need.needed, st.support_need.touch
    bp = st.bottom_plan
    if bp is not None and not bp.empty:
        for L, geom in bp.clips.items():
            t.clip_by_z[round(st.layer_print_z[L], 3)] = geom
        for s in bp.shells:
            t.shells_after_z.setdefault(round(st.layer_print_z[s.insert_after_layer], 3), []).append(s)
        for ob in bp.obstacles:
            t.obstacles_after_z.setdefault(round(st.layer_print_z[ob.after_layer], 3), []).append((ob.footprint, ob.z_top))
    ct = st.contouring
    if ct is not None and fld is not None:
        t.contour = ct
    if st.curved_interface is not None and fld is None:
        t.curved_interface = st.curved_interface
    if st.helical is not None and fld is None:
        t.helical = (st.helical[0] + zs, st.helical[1] + zs, *st.helical[2:])
    if st.wave is not None and st.wave_mode in ("top", "infill") and fld is None:
        t.wave_mode, t.wave = st.wave_mode, st.wave
    if st.bridge_params is not None and st.bridge_air:
        t.bridge_params, t.bridge_air = st.bridge_params, dict(st.bridge_air)
    op = st.overhang_plan
    if op is not None and not op.empty:
        for s in op.shells:
            t.shells_after_z.setdefault(round(st.layer_print_z[s.insert_after_layer], 3), []).append(s)
        for L, geom in (getattr(op, "above", None) or {}).items():  # slower over the overhang's arcs or waves
            t.cool_by_z[round(st.layer_print_z[L], 3)] = geom
        if getattr(op, "above", None):
            t.cool_speed, t.cool_fan, t.cool_max = op.above_speed, op.above_fan, getattr(op, "above_max", 0.0)
        if getattr(op, "nozzle_drop", 0.0) > 0 and not getattr(op, "is_curved", False):
            t.cool_temp = op.nozzle_drop
            t.temp_z = {round(st.layer_print_z[s.insert_after_layer], 3) for s in op.shells} \
                | {round(st.layer_print_z[L], 3) for L in (getattr(op, "above", None) or {})}
        for L, geom in (getattr(op, "clips", None) or {}).items():  # curved overhangs: Orca's moves in the skin
            key = round(st.layer_print_z[L], 3)
            t.clip_by_z[key] = geom if key not in t.clip_by_z else shapely.union_all([t.clip_by_z[key], geom])
    if st.plan is not None and not st.plan.empty:
        for c in st.carriers:  # Orca's patches that loaded a filament: left out, the shells print there
            key, area = round(st.layer_print_z[c.layer], 3), c.area.buffer(0.3)
            t.clip_by_z[key] = area if key not in t.clip_by_z else shapely.union_all([t.clip_by_z[key], area])
        for s in st.plan.shells:
            t.shells_after_z.setdefault(round(st.layer_print_z[s.insert_after_layer], 3), []).append(s)
    for v in t.shells_after_z.values():
        v.sort(key=lambda s: (s.component, -s.index))
    return t


# ------------------------------------------------------------- Orca layers
def _region_snapshot(layers) -> list | None:
    """Orca's own regions per layer as shapely geometry, or None when only one region is in use."""
    snap, used = [], set()
    for layer in layers:
        geoms = []
        for r in layer.regions():
            polys = [expolygon_to_shapely(s.expolygon) for s in r.slices.surfaces]
            g = shapely.union_all(polys) if polys else None
            geoms.append(None if g is None or g.is_empty else g)
        used.update(k for k, g in enumerate(geoms) if g is not None)
        snap.append(geoms)
    return snap if len(used) > 1 else None


def skin_under_shells(layers, cuts: dict, n: int, k: int, bottom: int = 3, walls: float = 0.0) -> int:
    """Re-type the infill surfaces of the layers cut back under curved shells (``cuts``: layer index ->
    area removed) so the ``n`` shells are the top of a ``k``-layer top skin. Where the first cut above a
    point is j layers up (the layers between all solid there): j <= keep (= max(k - n, 1)) stays solid (a
    top surface becomes solid infill; at j == keep, over the sparse infill, a bridge); keep < j <= 2k
    becomes sparse infill: Orca made it solid only for the cut (its top skin, deeper on slopes for the
    skin's thickness across the surface). Under the walls of the layer above, where it is cut back (``walls`` mm
    wide), Orca's solid stays too: on a shallow top they stand further in than the skin reaches, and printed over
    the sparse infill (R136). Bottom surfaces and the ``bottom`` solid layers over them are never touched, nor the
    floor of a pocket (no material between it and the cut). Returns how many surfaces changed."""
    ST = orca.host.SurfaceType
    keep = max(int(k) - int(n), 1)
    if n <= 0 or not cuts:
        return 0
    reach = 2 * max(int(k), keep)
    geo: dict = {}
    none = Polygon()

    # the outlines share most of their edges (each cut is a layer's edge): on a 0.1 micron grid, and without the
    # lines such edges leave in the results, this takes under half the time (R137)
    def fine(g):
        return none if g.is_empty else as_multipolygon(shapely.set_precision(g, 1e-4))

    def both(a, b):
        return none if a.is_empty or b.is_empty else as_multipolygon(shapely.intersection(a, b, grid_size=1e-4))

    def less(a, b):
        return a if a.is_empty or b.is_empty else as_multipolygon(shapely.difference(a, b, grid_size=1e-4))

    def one(gs):
        gs = [g for g in gs if not g.is_empty]
        return none if not gs else gs[0] if len(gs) == 1 else as_multipolygon(shapely.union_all(gs, grid_size=1e-4))

    cuts = {i: fine(c) for i, c in cuts.items() if c is not None}

    def G(i):
        if i not in geo:
            geo[i] = fine(_layer_geometry(layers[i])) if 0 <= i < len(layers) else none
        return geo[i]

    solid_types = (ST.stTop, ST.stInternalSolid, ST.stInternalBridge)
    changed = 0
    for L, layer in enumerate(layers):
        if not any((L + j) in cuts for j in range(1, reach + 1)):
            continue
        zones: dict[int, object] = {}
        cont = None  # where layers L+1 .. L+j-1 all have material
        for j in range(1, reach + 1):
            if L + j >= len(layers):
                break
            c = cuts.get(L + j)
            if c is not None and not c.is_empty:
                a = c if cont is None else both(c, cont)
                if not a.is_empty:
                    zones[j] = a
            cont = G(L + j) if cont is None else both(cont, G(L + j))
            if cont.is_empty:
                break
        if not zones:
            continue
        here = G(L)
        under = G(L - 1) if bottom > 0 else here
        for i in range(2, bottom + 1):
            under = both(under, G(L - i))
        floor = less(here, under) if not under.is_empty else here  # bottom skin
        solid = less(one([a for j, a in zones.items() if j <= keep]), floor)
        sparse = less(one([a for j, a in zones.items() if j > keep]), floor)
        bridge = less(zones[keep], floor) if keep in zones and any(j > keep for j in zones) else None
        if walls > 0 and not sparse.is_empty and 1 in zones:
            on = both(zones[1].buffer(walls), sparse)
            sparse = less(sparse, on)
            if keep == 1:  # one area with the bridge beside it, so its lines run across both
                bridge = on if bridge is None else one([bridge, on])
        for region in layer.regions():
            fs = region.fill_surfaces
            surfs = list(fs.surfaces)
            if not surfs:
                continue
            plan, touched = [], False
            for s in surfs:
                t = s.surface_type
                pieces, geom = [], none
                if t in solid_types:
                    geom = fine(expolygon_to_shapely(s.expolygon))
                    for zone, new_t in ((sparse, ST.stInternal), (bridge, ST.stInternalBridge),
                                        (solid, ST.stInternalSolid)):
                        if zone is None or zone.is_empty or geom.is_empty or new_t == t:
                            continue
                        if new_t == ST.stInternalSolid and t != ST.stTop:
                            continue  # solid and bridge stay as Orca made them
                        part = both(geom, zone)
                        if part.area > 1e-4:
                            pieces.append((new_t, part))
                            geom = less(geom, zone)
                if pieces:
                    touched = True
                    changed += 1
                    # what is left, less the slivers under 0.01 mm wide the rounding makes along the zones' edges
                    pieces.append((t, MultiPolygon([p for p in as_multipolygon(geom).geoms if p.area > 0.005 * p.length])))
                else:
                    pieces = [(t, None)]
                plan.append((s, pieces))
            if not touched:
                continue
            # fresh copies only: the collection's own refs die when it is replaced
            fs.set([_copy_surface(s, t, ex, _SKIN_ATTRS) for s, pieces in plan for t, g in pieces
                    for ex in shapely_to_expolygons(expolygon_to_shapely(s.expolygon) if g is None else g)])
    return changed


def _top_slope(mesh, grid) -> np.ndarray:
    """Slope of a mesh's top on a grid, degrees, averaged over about 0.4 mm (as the curved tops planner)."""
    from .geometry.raster import gaussian_smooth, rasterize

    H, Nz = rasterize(mesh, grid, "top")
    raw = np.degrees(np.arccos(np.clip(Nz, 0.0, 1.0)))
    return gaussian_smooth(raw, 0.4 / grid.res, np.isfinite(H))


def _set_fan(plan, oc) -> int:
    """The part fan for the plugin's hanging lines (Overhangs: part fan, %; -1: Orca's) and the speed of the
    travels between them (travel speed, mm/s; 0: Orca's)."""
    try:
        fan = int(round(float(-1 if oc.get("fan") is None else oc["fan"])))
    except (TypeError, ValueError):
        fan = -1
    fan = min(fan, 100) if fan >= 0 else -1
    try:
        travel = max(float(40.0 if oc.get("travel_speed") is None else oc["travel_speed"]), 0.0)
    except (TypeError, ValueError):
        travel = 40.0
    for sh in plan.shells:
        sh.fan, sh.travel_speed = fan, travel
    return fan


def _fan_words(fan: int) -> str:
    """How the hanging lines are cooled, for the notes."""
    return (f"with the part fan at {fan} % (Part fan)" if fan >= 0 else "with Orca's part fan (full helps)") \
        + ", slower if they droop"

def _apply_cuts(layers, cuts: dict) -> None:
    """Take each layer's cut (layer index -> area) out of its regions."""
    for L, cut in cuts.items():
        if L < len(layers) and not cut.is_empty:
            for region in layers[L].regions():
                _subtract_from_region(region, cut)
            layers[L].make_slices()


def _subtract_from_region(region, cut) -> None:
    surfaces = region.slices.surfaces
    if not surfaces:
        return
    by_type: dict = {}
    changed = False
    for s in surfaces:
        poly = expolygon_to_shapely(s.expolygon)
        if not poly.intersects(cut):  # a copy: the collection's own refs die when it is replaced below
            by_type.setdefault(s.surface_type, []).extend(shapely_to_expolygons(poly))
            continue
        changed = True
        by_type.setdefault(s.surface_type, []).extend(shapely_to_expolygons(poly.difference(cut)))
    if not changed:
        return
    items = [(t, ex) for t, ex in by_type.items() if ex]
    if not items:
        region.slices.clear()
        return
    region.slices.set(items[0][1], items[0][0])
    for t, ex in items[1:]:
        region.slices.append(ex, t)


def _layer_geometry(layer):
    polys = [expolygon_to_shapely(e) for e in layer.lslices()]
    return shapely.union_all(polys) if polys else Polygon()


def _bridge_air(layers) -> dict:
    """Air under every layer that has bridge infill (object frame)."""
    out, below = {}, None
    for i, layer in enumerate(layers):
        cur = None
        if i > 0 and any(p.role == "Bridge" for r in layer.regions() for p in r.fills.flatten_paths()):
            cur = _layer_geometry(layer)
            if below is None:
                below = _layer_geometry(layers[i - 1])
            air = cur.difference(below)
            if not air.is_empty:
                out[round(float(layer.print_z), 3)] = air
        below = cur
    return out


def _interface_gap(bcfg: dict, get) -> float:
    g = float(bcfg.get("interface_gap", -1.0) if bcfg.get("interface_gap") is not None else -1.0)
    return _num(get, "support_top_z_distance", 0.2) if g < 0 else g


def _interface_surface(plan, bcfg: dict, get, supports: bool):
    """Where Orca's support ends under the curved bottom pieces: (grid, S, layers that bend). S is the underside
    of the plugin's own curved interface layer (the underside less the gap and a layer), only under the pieces
    (elsewhere Orca's own bottom layer sits on the support's flat top): Orca's support above it is left out, the
    ``n`` layers under it bend up to it."""
    if not supports or str(bcfg.get("curved_interface", "auto")).lower() == "off" or plan.interface_floor is None:
        return None
    n = int(bcfg.get("interface_layers", 2) or 0)
    if n <= 0:
        return None
    return (plan.grid, plan.interface_floor, n)


def _pieces_note(plan, whole: bool = True) -> str:
    """How the curved bottoms print: whole pieces (a warning where the head needs one split), or the bands asked."""
    parts = []
    for count, rise in plan.pieces:
        if count == 1:
            parts.append(f"one curved piece ({rise:.1f} mm rise)")
        elif whole:
            parts.append(f"{count} pieces, not one ({rise:.1f} mm rise; the head needs it split: in one piece it "
                         "would hit the part or its support)")
        else:
            parts.append(f"{count} bands ({rise:.1f} mm rise)")
    note = "curved bottoms: " + ", ".join(parts)
    if plan.waiting_layers:
        note += (f"; {plan.waiting_layers} layer piece(s) of the part over and beside them wait for them "
                 f"(printed solid, flat, right after)")
    return note


def _first_layer_bbox(layer):
    lo, hi = np.array([np.inf, np.inf]), np.array([-np.inf, -np.inf])
    for region in layer.regions():
        for coll in (region.perimeters, region.fills):
            for path in coll.flatten_paths():
                pts = np.asarray(path.points(), dtype=float)
                if len(pts):
                    lo, hi = np.minimum(lo, pts[:, :2].min(axis=0)), np.maximum(hi, pts[:, :2].max(axis=0))
    if not np.isfinite(lo).all():
        return None
    sc = _scale()
    return (float(lo[0] * sc), float(lo[1] * sc), float(hi[0] * sc), float(hi[1] * sc))


def _layer_boxes(layers) -> dict:
    """print z -> extrusion box of a few layers over the first (plates.py tells parts of one name apart by them)."""
    top = next((i for i in range(len(layers) - 1, -1, -1) if _first_layer_bbox(layers[i]) is not None), -1)
    out = {}
    for i in plates.sample_layers(top + 1):
        b = _first_layer_bbox(layers[i])
        if b is not None:
            out[round(float(layers[i].print_z), 4)] = b
    return out


def _model_id(mo) -> str | None:
    try:
        return str(mo.id())
    except Exception:
        return None


def _plate_models(ctx) -> tuple[frozenset, frozenset] | None:
    """(model object ids, print object ids) of the plate being sliced; None when unknown."""
    try:
        objs = list(ctx.print.objects())
        return frozenset(str(o.model_object().id()) for o in objs), frozenset(str(o.id()) for o in objs)
    except Exception:
        return None


def _touch_plate(ctx) -> None:
    """Which plate each part sliced so far is on now (Orca slices again only what changed on it)."""
    plate = _plate_models(ctx)
    if plate is None:
        return
    for k, s in list(REGISTRY.items()):
        if k.rsplit("#", 1)[-1] in plate[1]:
            s.plate_models, s.plate_ids, s.plate_seq = plate[0], plate[1], SEQ[0]


def _project_models(ctx) -> frozenset | None:
    """The model object ids of the whole project, every plate's (Orca hands each plate's print all of it); None when
    unknown."""
    try:
        return frozenset(i for i in map(_model_id, ctx.print.model().objects()) if i is not None) or None
    except Exception:
        return None


def _forget_earlier(mo, key: str, plate: tuple | None = None, project: frozenset | None = None) -> None:
    """Drop what an earlier slice of this plate left for this object (Orca
    rebuilds a PrintObject with a new id when the plate changes), and what a
    part of its name that is no longer in the project left: deleted and
    imported again, the new part was sliced one way and exported the old
    one's (R128). Kept: other objects of this print with the same name, and
    states of other plates."""
    mid = _model_id(mo)
    for k, s in list(REGISTRY.items()):
        if k == key or not (s.name == mo.name or (mid is not None and s.model_id == mid)):
            continue
        if plate is not None and k.rsplit("#", 1)[-1] in plate[1]:
            continue
        if (plate is None or s.plate_models is None or s.plate_models == plate[0]
                or (project is not None and s.model_id is not None and s.model_id not in project)):
            del REGISTRY[k]


def _share_copies(ctx, cfg: dict) -> None:
    """Orca slices identical parts once: a pasted copy gets the first part's layers and the plugin's object steps
    never run for it, so nobody told the export how to print it (R148: its bent layers' outlines printed flat). Here,
    where every part of the plate is ready, such a part takes over what was planned for the one it shares layers with.
    Where the parts stand is read again too: moving one doesn't slice it again. ``cfg``: the settings, to say so when
    such a part was to print differently (nothing the plugin does can make Orca slice it on its own)."""
    try:
        objs = [(o, str(o.id()), o.model_object()) for o in ctx.print.objects()]
    except Exception:
        return
    own = {k.rsplit("#", 1)[-1]: s for k, s in REGISTRY.items() if not s.copy_of}
    sliced = [(o, own[i]) for o, i, _mo in objs if i in own]
    for obj, oid, mo in objs:
        st = own.get(oid)
        if st is None:
            twin = next((s for o, s in sliced if _same_layers(o, obj)), None)
            if twin is None:
                continue  # the plugin didn't see this one sliced: flat, as Orca has it
            for k in [k for k in REGISTRY if k.rsplit("#", 1)[-1] == oid]:
                del REGISTRY[k]
            key = f"{mo.name}#{oid}"
            st = REGISTRY[key] = replace(twin, key=key, name=mo.name, model_id=_model_id(mo), copy_of=twin.key,
                                         warnings=list(twin.warnings))
            _say_shared(ctx, cfg, mo, st, twin)
        st.instance_ids = plates.instance_ids(mo)
        if st.mode == "off":  # placed only where a part of its name is there too (it costs a look at the mesh)
            if sum(1 for _o, _i, m in objs if m.name == mo.name) < 2:
                continue
            try:
                st.shift = tuple(float(v) for v in object_mesh(obj)[2])
            except Exception:
                continue
        st.world_xy = _world_xy(mo, st.shift) or st.world_xy
    _touch_plate(ctx)


def _say_shared(ctx, cfg: dict, mo, st: ObjectState, twin: ObjectState) -> None:
    try:
        parts = _parts(ctx, mo)
        text = ownership.titles(parts)
        name, other = text.get(int(mo.id()), mo.name), text.get(int(twin.model_id or 0), twin.name)
        _note_seen(ctx, mo, name, SEEN.get(twin.model_id, {}).get("planes", 0))
        mine, _earlier = ownership.mine(cfg, mo.name, int(mo.id()), parts, cutplanes.saved_objects(cfg.get("cut_planes")))
        eff, _d, _n, made_with = _wanted(mine, mo)
    except Exception:
        return
    if made_with == twin.made_with or not twin.made_with:
        return
    note = (f"{name} is set to {eff['mode'].replace('_', ' ')} with settings of its own, but it is an exact copy of {other}, and Orca slices "
            f"exact copies once: it prints as {other} ({st.mode.replace('_', ' ')}). To print it its own way, turn it a little in "
            "Orca (select it, R, 0.1 deg about Z) and slice again")
    st.warnings.append(note)
    if _SHOWN.get(name) != note:
        _SHOWN[name] = note
        notify("Non-planar: " + note)


def _same_layers(a, b) -> bool:
    """Whether Orca gave print object ``b`` the layers it sliced for ``a``."""
    try:
        la, lb = a.layers(), b.layers()
        if len(la) != len(lb) or not la or not np.array_equal(np.asarray(a.trafo()), np.asarray(b.trafo())):
            return False
        if la[0] is lb[0] and la[-1] is lb[-1]:
            return True
        return _first_layer_bbox(la[0]) == _first_layer_bbox(lb[0]) and _layer_boxes(la) == _layer_boxes(lb)
    except Exception:
        return False


def _world_xy(mo, shift) -> list:
    """Where the slicing frame's origin is on the plate, per model instance."""
    out = []
    try:
        for inst in mo.instances():
            m = np.asarray(inst.matrix(), dtype=float)
            if m.shape == (4, 4):
                out.append((float(m[0, 3] - shift[0]), float(m[1, 3] - shift[1])))
    except Exception:
        pass
    return out


def _support_checks(st: ObjectState, get, force: bool = False) -> None:
    """Build (or drop) the checks that leave out bad support for a field-mode
    object: inside the part, and holding nothing up with the real layers."""
    if st.layer_field is None or st.mesh is None:
        return
    on = force or _on(get, "enable_support")
    stype = str(get("support_type") or "").lower()
    key = (on, stype, _num(get, "support_threshold_angle", 30.0), str(get("support_line_width") or ""))
    if key == st.support_key and (st.solid is not None or not on):
        return
    st.support_key = key
    st.warnings = [w for w in st.warnings if not w.startswith(("supports: left out", "support check skipped"))]
    if not on:
        st.solid = st.support_need = None
        return
    from .geometry.mesh import SolidColumns
    from .support import SupportNeed, auto_threshold

    if st.solid is None:
        st.solid = SolidColumns(st.mesh, res=0.5)
    note = "supports: left out where they'd be inside the part, under the bed or in a cut plane's gap"
    st.support_need = None
    if "manual" not in stype:
        # automatic supports: Orca decided in layer space what needs support; keep only what holds
        # up a surface that needs it with the real layers (a manual type keeps every enforcer)
        try:
            try:
                own = int(_num(get, "support_filament", 0))
            except (TypeError, ValueError):
                own = 0
            get = feature_getter(get, None, "wall", own or st.filament or None)
            nozzle = get.nozzle
            thr = _num(get, "support_threshold_angle", 30.0)
            if thr <= 0:
                lw = _num(get, "support_line_width", 0.0, nozzle) or _num(get, "line_width", 0.0, nozzle) or 1.05 * nozzle
                thr = auto_threshold(_num(get, "layer_height", 0.2), lw)
            st.support_need = SupportNeed(st.mesh, st.layer_field, threshold_deg=thr, res=0.5)
            note += ", or hold nothing up with the tilted layers"
        except Exception as exc:  # keep Orca's supports rather than fail
            st.warnings.append(f"support check skipped: {exc}")
    st.warnings.append(note)


def _step_label(step, ctx) -> str:
    try:
        obj = ctx.object
        name = obj.model_object().name if obj is not None else ""
    except Exception:
        name = ""
    label = getattr(step, "name", str(step))
    return f"{label} {name!r}" if name else label


_SKIN_ATTRS = ("bridge_angle", "thickness", "thickness_layers", "extra_perimeters")


def _copy_surface(sf, surface_type=None, expolygon=None, attrs=("thickness", "bridge_angle", "extra_perimeters")):
    """A copy of a live Surface (references die when the collection is set again), optionally of
    another type or shape."""
    out = orca.host.Surface(sf.surface_type if surface_type is None else surface_type,
                            sf.expolygon if expolygon is None else expolygon)
    for attr in attrs:
        try:
            setattr(out, attr, getattr(sf, attr))
        except Exception:
            pass
    return out


def _state_for(print_object) -> ObjectState | None:
    return REGISTRY.get(f"{print_object.model_object().name}#{print_object.id()}")
