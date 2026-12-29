"""Settings, and per-object ``np:`` modifiers.

Global settings are the plugin's config (the process preset's override when
it has one). Per object: add a modifier (right click > Add modifier) and name
it starting with ``np:``. A modifier that changes no Orca setting doesn't
affect slicing, and Orca saves its place and size in the 3MF.

==============================  =============================================
modifier name                   effect
==============================  =============================================
``np:off``                      no non-planar processing for this object
``np:planar``                   flat layers, extras only (waves, bridges...)
``np:curved_tops [k=v ...]``    curved tops for this object
``np:tilted [k=v ...]``         tilted layers, e.g. ``np:tilted angle=20 dir=90``
``np:conical [k=v ...]``        conical layers, e.g. ``np:conical angle=15 inward``
``np:spherical [k=v ...]``      spherical layers, e.g. ``np:spherical radius=40 inward``
``np:conformal [k=v ...]``      layers that morph into the top surface
``np:overhangs [arc|wave|curved]`` flat layers, wide overhangs as arcs or waves (curved: shallow ones bent)
``np:cut``                      a cut plane: the modifier's thinnest axis is the
                                plane's normal, its shadow bounds the cut
``np:block``                    no curved tops inside this modifier's shadow
``np:enforce``                  curved tops only inside enforce shadows
==============================  =============================================
"""

from __future__ import annotations

import copy
import json
import re
from dataclasses import dataclass, field

from .heads import tidy
from .ownership import KEY, bare

MODES = ("off", "planar", "curved_tops", "tilted", "conformal", "conical", "spherical", "helical", "overhangs")
HEAD_CHECKS = ("warn", "avoid", "off")

DEFAULTS: dict = {
    "mode": "off",  # the user picks one (settings page); saving cut planes switches Off to tilted
    # the print head, measured as Unlayered Slicer asks for it. These are a stock Bambu Lab A1's (part fan, ducts and
    # silicone sock fitted) and mean "the printer's own": heads.py puts in the numbers of the printer in use. Other
    # numbers here are the user's, for any printer
    "clearance": {
        "envelope_radius": 60.0,  # mm: nothing on the head is further than this from the tip (0: no check)
        "angle_xpos": 10.0, "angle_xneg": 10.0,  # deg from the bed: the steepest line from the tip that
        "angle_ypos": 8.0, "angle_yneg": 10.0,  # clears each side (90 = flush with the nozzle)
        "gantry_height": 25.0,  # mm from the tip to the gantry above it (0: not measured)
        "nozzle_height": 4.8,  # mm the nozzle sticks out below the heater; the pyramid starts there
    },
    "heads": {},  # printer model -> the numbers the user changed for it on the Print head tab ({}: the printer's own)
    "head_check": "warn",  # warn: slice as asked and say where the head may touch; avoid: keep those areas flat; off
    "max_tilt": 0.0,  # warn about layers leaning more than this (deg; 0: no warning)
    "max_segment": 0.5,  # mm, subdivision of remapped moves
    "travel_lift": 0.6,  # mm over the highest material on lifted travels
    "max_print_height": 0.0,  # refuse output above this (0: Orca's printable height)
    "curved_tops": {
        "shells": 3, "max_angle": 35.0, "min_angle": 3.0, "min_area": 10.0, "resolution": 0.25,
        "fill_angle": 45.0, "perimeters": 1,
        "line_width": 0.0,  # 0: Orca's top surface line width
        "speed": 0.0,  # mm/s, 0: Orca's top surface speed
        "ironing": False,
        "top_flow": 1.0,  # the visible top shell
        "flow_by_slope": [1.0, 1.0, 1.0, 1.0, 1.0],  # every shell, at 0/10/20/30/40 deg
        "slope_lift": False, "tip_diameter": 0.0,  # raise the top shell on slopes (0: 2.5 x nozzle)
        "top_pattern": "auto",  # lines | concentric | spiral | auto (spiral on round tops)
        "continuous": False,  # join fill lines into longer runs
    },
    # tilted: cut planes (Cut planes tool, np:cut), else automatic cuts for leaning branches
    # (segments.auto, off by default: asked for), else the whole part tilts by slant.angle towards slant.direction
    "slant": {"angle": 15.0, "direction": 0.0, "start_height": 2.0, "max_thickness_ratio": 1.6},
    "segments": {"max_tilt": 40.0, "max_thickness_ratio": 1.6, "auto": False, "min_lean": 10.0},
    "conical": {"angle": 0.0, "outward": True, "start_height": 1.0, "max_thickness_ratio": 1.6, "center": None},
    # spherical: dome (outward) or bowl (inward) layers; radius 0: the sphere that reaches max_slope at the part's
    # edge; max_slope 0: what the print head clears (its worst side), else 30
    "spherical": {"radius": 0.0, "outward": True, "max_slope": 0.0, "start_height": 1.0, "max_thickness_ratio": 1.6,
                  "center": None},
    # conformal.top_shells: finish the top with that many curved shells (0: off), planned in layer space, so the
    # top is continuous even where the layers can't follow it; top_max_angle 0: curved_tops.max_angle
    "conformal": {"max_angle": 25.0, "start_height": None, "max_thickness_ratio": 1.6, "min_thickness_ratio": 0.5,
                  "top_shells": 0, "top_max_angle": 0.0},
    # supports for tilted layers: planned on the part's real shape; trees with cut planes planned flat and
    # re-sliced above the planes; columns under support that would start in the air; flat (opt-in): all flat
    "supports": {"real_shape": True, "interleave": True, "flat": False, "reslice": True, "columns": False},  # columns: opt-in safety net
    "bridges": {"enabled": False, "sag_ratio": 0.0125, "min_span": 4.0, "max_sag_layers": 0.8},
    # Z contouring of the plugin's own layers: the top-surface paths of tilted / conical / spherical / conformal
    # layers move up to max_shift x the layer's thickness towards the part's real top (as Orca's own Z
    # contouring on flat layers); no layer thinner than min_layer x its thickness. tip_check fix/report/off: a point
    # goes down only as far as the nozzle's flat tip (tip_diameter, 0: 2.5 x the nozzle) stays out of the bead beside it
    # walls go down to the real top, never up; wall_slope: where it is steeper than this (deg; 0: off) their outer edge
    # follows it too, half a line width x sin(slope) lower (as Orca's zaa_minimize_perimeter_height)
    "contouring": {"plugin_layers": False, "max_shift": 0.5, "min_layer": 0.5, "tip_check": "fix", "tip_diameter": 0.0,
                   "wall_slope": 35.0},
    # the Helical mode: flat layers whose walls (outer / all) rise one layer along each loop, so each meets
    # the next layer's loop with no step at the seam (all: every wall, for hollow parts with 0 % infill; needs
    # Orca's seam Aligned). An older "off" means outer. start/stop -1: above the bottom shells / below the top shells.
    # vase: single wall, as Orca's Spiral vase (its rules, Orca's setting left off): above the bottom shells only the
    # outline's outer wall, one loop rising one layer, no retraction or lift between layers (walls, start, stop and
    # fade-in then don't apply); where the rim splits its parts go on in flat layers (gcode/vase_top.py); on by default.
    # vase_width (mm): the single wall's width, 0: Orca's outer wall width; wider grows inward (outside unchanged).
    # Single wall off: woven walls (gcode/weave.py): every wall spirals, the nozzle steps through
    # them inward on one layer and back out on the next, changing lanes over change_length mm beside the seam;
    # start/stop -1 then mean right above the bottom shells / to the top. woven False (no page row): the older spiralling
    # outer wall (walls, transition_layers, max_seam_jump), also used when the object shares its layers
    "helical": {"walls": "outer", "start_height": -1.0, "stop_below_top": -1.0, "transition_layers": 2,
                "max_seam_jump": 2.0, "vase": True, "vase_width": 0.0, "change_length": 6.0, "scarf": True, "woven": True},
    "curved_bottoms": {"shells": 0, "max_angle": 10.0, "min_area": 10.0,  # shells: 0 off, -1 auto (with supports)
                       # pieces: whole (each underside one curved piece where the head allows, else as few as it
                       # needs; the part's layers over and beside it wait) | bands (thin strips, nothing waits)
                       "pieces": "whole",
                       # the support's top: one curved interface layer under each piece, the support's top layers
                       # under it bending up to it: auto | off
                       "curved_interface": "auto", "interface_layers": 2, "interface_gap": -1.0},  # gap -1: Orca's
    "waves": {"mode": "off", "amplitude": 0.4, "wavelength": 30.0, "pattern": "waves", "direction": 45.0,
              "start_height": 1.0, "max_thickness_ratio": 1.6},  # mode: off | top | infill | whole
    # the Overhangs mode: flat layers; where a layer reaches more than min_width past the one under it (0: one line
    # width), the plugin prints that overhang itself: arcs grown from points of the supported edge, or waves
    # that follow it, each line hanging on the one before, then `perimeters` loops along the free edge. Arcs start
    # from as many points of the supported edge as the overhang's shape needs, none asked to reach further than
    # arc_radius (0: 1.5 x how far the overhang goes out, 4-12 mm). arc_density (%): how many small arcs fill the
    # pockets the big ones leave (a cusp, a corner, a spike): 0 none, 100 standard, 200 twice as dense.
    # arc_offset (mm): the start points on the edge move this far into the printed side, so the first arcs leave the
    # edge long and shallow (more time to cool), not as small circles; 0: on the edge. arc_back (mm): the later start
    # points (on the front the first arcs grew to) set back this far into what is printed, for the same reason (the
    # PrusaSlicer arc port's ArcCenterOffset, 2 mm); 0: every arc starts as a point.
    # taper (mm, waves): round a sharp corner (under 90 deg) the lines go twice as dense (0: off; the wave-overhang
    # authors use 3). flow: "round" a round bead of 1.1 x the nozzle (their absolute flow: 0.15 mm3/mm on a 0.4 mm
    # nozzle, 0.44 mm across, wider than the spacing, so neighbouring lines hold on to each other), "layer" a bead at
    # the layer's height (as Orca: 0.074 mm3/mm, 0.31 mm across when it hangs: the lines don't touch).
    # line_width 0: Orca's outer wall width; spacing 0: 0.875 x the line width.
    # above_height (mm): the layers above an arc or wave overhang warp most (it shrinks as it cools): those up to this
    # far over it print, over the overhang, at above_speed % of Orca's speed and at most above_max_speed mm/s (0: no
    # cap), and the part fan is above_fan % (-1: as Orca has it) for those layers (the arc-overhang programs: about
    # 3 mm, 3-20 mm/s; the PrusaSlicer port's fan 10 % bent printed arcs more than Orca's fan on the A1)
    # min_time (s): a hanging line that would print faster than this slows to take it, not under min_speed mm/s (0:
    # off; the PrusaSlicer arc port's 3 s and 0.5 mm/s)
    # fan: the part fan (%) while the plugin prints its hanging lines (arcs, waves, curved layers), Orca's after them
    # (-1: Orca's all along); the arc-overhang programs all print the arcs with the fan at full
    # travel_speed (mm/s): the travels between the hanging lines (0: Orca's); a fast one drags a line still soft (the
    # PrusaSlicer wave fork: 40, the PrusaSlicer arc port: 30)
    # style curved: the skin under shallow overhangs (its bottom `skin` mm, 0: Orca's bottom shells) in layers bent
    # down to the free edge by up to `bend` deg, so each line rests on the one before; the lines that hang print at
    # `curved_speed`, the others three times as fast
    "overhangs": {"style": "wave", "speed": 2.0, "line_width": 0.0, "spacing": 0.0, "min_width": 0.0,
                  "min_area": 2.0, "perimeters": 1, "bend": 40.0, "skin": 0.0, "curved_speed": 10.0,
                  "arc_radius": 0.0, "arc_density": 100.0, "arc_offset": 0.0, "taper": 0.0, "flow": "round", "above_height": 3.0, "above_speed": 60.0, "above_max_speed": 10.0, "above_fan": -1, "fan": -1, "nozzle_drop": 20.0,
                  "min_time": 3.0, "min_speed": 0.5, "travel_speed": 40.0, "arc_back": 0.0},
    # By group (tab of that name): the plate printed one group of parts after the other (groups.py, gcode/groups.py).
    # first_layers: the first layers of all groups before the first group goes on, in the same order;
    # by: color | shape | manual; order: the groups' keys, first to print first; groups (manual): [{"key", "name",
    # "parts": [[part, instance id, x, y], ...]}]
    "by_group": {"on": False, "pause": False, "first_layers": False, "by": "color", "order": [], "best_order": None, "groups": []},
    "cut_planes": {},  # object name -> {"size", "frame", "planes": [...]} (the Cut planes tool)
    "objects": {},  # object name -> its own settings from the plugin window (only what differs from these)
    # (both also say which part they were set for, "_part": ownership.py)
}

#: settings every object shares: the print head and the limits are the printer's
GLOBAL_ONLY = ("clearance", "heads", "head_check", "max_print_height", "travel_lift", "max_segment", "cut_planes", "objects",
               "by_group")

_MODE_ALIASES = {"slant": "tilted", "slanted": "tilted", "segments": "tilted", "segment": "tilted",
                 "multiplanar": "tilted", "tilt": "tilted", "tilted_layers": "tilted", "flat": "planar",
                 "cone": "conical", "conic": "conical", "sphere": "spherical", "spheric": "spherical", "tops": "curved_tops", "curved": "curved_tops",
                 "curvedtops": "curved_tops", "curved-tops": "curved_tops", "conform": "conformal",
                 "conformal_layers": "conformal", "morph": "conformal", "helix": "helical", "spiral_walls": "helical",
                 "overhang": "overhangs", "arc_overhangs": "overhangs", "wave_overhangs": "overhangs"}
_KEY_ALIASES = {"dir": "direction", "start": "start_height", "layers": "shells", "angle_max": "max_angle",
                "slope": "max_slope", "r": "radius"}
#: keys of older versions with no meaning now (the head library, the 3D-toolpath backend)
_DROPPED = ("head", "backend", "collision_check")


def merge(base: dict, override: dict) -> dict:
    out = copy.deepcopy(base)
    for k, v in (override or {}).items():
        out[k] = merge(out[k], v) if isinstance(v, dict) and isinstance(out.get(k), dict) else v
    return out


def normalize_mode(mode) -> str:
    m = str(mode or "off").strip().lower().replace(" ", "_")
    m = _MODE_ALIASES.get(m, m)
    if m not in MODES:
        raise ValueError(f"unknown non-planar mode {mode!r}; use one of {', '.join(MODES)}")
    return m


def load(raw: str | dict | None) -> dict:
    """The effective settings: the defaults with ``raw`` (JSON or a dict) on top.
    Older settings load: slant/segments -> tilted, ``collision_check: false`` ->
    head check off, the head library and the backend are ignored."""
    data = json.loads(raw) if isinstance(raw, str) and raw.strip() else (raw if isinstance(raw, dict) else {})
    if not isinstance(data, dict):
        data = {}
    cfg = merge(DEFAULTS, {k: v for k, v in data.items() if k not in _DROPPED})
    if isinstance(cfg.get("overhangs"), dict):
        cfg["overhangs"].pop("above_layers", None)  # a count of layers until 15 Dec 2026: above_height now
    cfg["heads"] = tidy(cfg.get("heads"))
    cfg["mode"] = normalize_mode(cfg.get("mode"))
    hc = str(data.get("head_check") or "").strip().lower()
    cfg["head_check"] = hc if hc in HEAD_CHECKS else ("off" if data.get("collision_check") is False else "warn")
    if not isinstance(cfg.get("cut_planes"), dict):
        cfg["cut_planes"] = {}
    objs = cfg.get("objects") if isinstance(cfg.get("objects"), dict) else {}
    cfg["objects"] = {}
    for name, own in objs.items():
        if not isinstance(own, dict):
            continue
        own = {k: v for k, v in own.items() if k not in GLOBAL_ONLY}
        if "mode" in own:
            own["mode"] = normalize_mode(own["mode"])
        if bare(own) or (isinstance(own.get(KEY), dict) and "n" in own[KEY]):  # empty: this one of several follows Global
            cfg["objects"][str(name)] = own
    return cfg


def own_settings(cfg: dict, name: str | None) -> dict:
    """An object's own settings from the plugin window ({} when it has none)."""
    own = (cfg.get("objects") or {}).get(name) if name is not None else None
    return {k: v for k, v in bare(own).items() if k not in GLOBAL_ONLY} if isinstance(own, dict) else {}


@dataclass
class Directive:
    kind: str  # a mode, or cut | block | enforce
    params: dict = field(default_factory=dict)
    volume_name: str = ""


_PREFIX = re.compile(r"^\s*(np|nonplanar|non-planar)\s*[:_ ]\s*", re.IGNORECASE)
_KINDS = MODES + ("cut", "block", "enforce")


def parse_directive(name: str) -> Directive | None:
    """``"np:tilted angle=20 dir=90"`` -> Directive("tilted", {...}); None for other names."""
    m = _PREFIX.match(name or "")
    if not m:
        return None
    tokens = name[m.end():].replace(",", " ").split()
    if not tokens:
        return None
    raw_kind = tokens[0].lower()
    kind = _MODE_ALIASES.get(raw_kind, raw_kind)
    if kind not in _KINDS:
        return None
    params: dict = {}
    for tok in tokens[1:]:
        if "=" in tok:
            k, v = tok.split("=", 1)
            k = k.strip().lower()
            params[_KEY_ALIASES.get(k, k)] = _value(v.strip())
        elif tok.lower() in ("inward", "in"):
            params["outward"] = False
        elif tok.lower() in ("outward", "out"):
            params["outward"] = True
        elif kind == "overhangs" and tok.lower() in ("arc", "arcs", "wave", "waves", "curved", "curve", "bent"):
            params["style"] = "arc" if tok.lower().startswith("arc") else "wave" if tok.lower().startswith("wave") \
                else "curved"
        else:
            params[tok.lower()] = True
    return Directive(kind, params, name)


def _value(v: str):
    low = v.lower()
    if low in ("true", "yes", "on"):
        return True
    if low in ("false", "no", "off"):
        return False
    for conv in (int, float):
        try:
            return conv(v)
        except ValueError:
            pass
    return v


#: where a mode modifier's parameters go
_PARAMS_OF = {"curved_tops": "curved_tops", "tilted": "slant", "conical": "conical", "conformal": "conformal",
              "spherical": "spherical", "helical": "helical", "overhangs": "overhangs"}


def object_settings(cfg: dict, directives: list[Directive], name: str | None = None) -> dict:
    """One object's settings: the global ones, its own from the plugin window on top,
    and its ``np:`` modifiers on top of those."""
    out = copy.deepcopy(cfg)
    own = own_settings(cfg, name)
    if own:
        out = merge(out, own)
        out["mode"] = normalize_mode(out.get("mode"))
    for d in directives:
        if d.kind in MODES:
            out["mode"] = d.kind
            key = _PARAMS_OF.get(d.kind)
            if key:
                out[key] = merge(out.get(key, {}), d.params)
    if any(d.kind == "cut" for d in directives) and out["mode"] != "off":
        out["mode"] = "tilted"  # an np:cut modifier is a cut plane: the object prints in tilted layers
    return out


def explicit_mode(directives: list[Directive], own: dict | None = None) -> str | None:
    """The mode chosen for this object, if any: by an ``np:`` modifier, else by its own
    settings in the plugin window (it wins over saved cut planes)."""
    mode = next((d.kind for d in directives if d.kind in MODES), None)
    if mode is None and own and own.get("mode"):
        mode = normalize_mode(own["mode"])
    return mode
