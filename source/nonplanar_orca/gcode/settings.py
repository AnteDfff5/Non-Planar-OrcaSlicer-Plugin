"""What the rewriter needs to know: the machine, and what to do with each object."""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field, replace
from typing import Callable

from ..nozzles import Nozzles
from .toolchanger import moves_after_tool


@dataclass
class MachineSettings:
    filament_diameter: float = 1.75
    flow_ratio: float = 1.0
    retract_length: float = 0.8
    retract_speed: float = 30.0  # mm/s
    retract_min_travel: float = 1.0  # mm: a longer travel goes retracted (Orca's retraction_minimum_travel)
    #: the print head (the Non-planar settings' clearance): checked where the plugin prints on the prime tower
    head_radius: float = 40.0
    head_nozzle: float = 2.0
    gantry_height: float = 0.0
    #: the plugin's own filament changes purge on top of Orca's prime tower when they can
    tower_prime: bool = True
    deretract_speed: float = 30.0
    travel_speed: float = 200.0
    travel_speed_z: float = 12.0
    travel_lift: float = 0.6  # over the highest material on a lifted travel
    #: a travel Orca didn't retract for (it stays at the layer) follows the layer surface in one move
    #: instead of up, across and down: thousands of such hops per layer are thousands of stops
    skim_travels: bool = True
    skim_tol: float = 0.1
    skim_max_len: float = 5.0  # longer no-retract travels cross infill at a height we can't follow
    skim_max_slope: float = 1.8  # tan of the steepest layer that still skims (about 61 deg)
    skim_max_dz: float = 3.0
    max_segment: float = 0.5  # sampling length of remapped moves
    #: written moves stay within this of the true path (mm); finer, Z changes by microns per move
    #: and flips direction on sampling noise, and the printer brakes at every flip
    z_tolerance: float = 0.02
    #: written Z changes only when the path moved by this much (mm)
    z_hold: float = 0.01
    top_speed: float = 60.0  # mm/s for inserted shells
    iron_speed: float = 20.0
    bbl_tags: bool = False  # write "; FEATURE:" instead of ";TYPE:"
    tool_heaters: bool = False  # each T<n> is a nozzle with its own heater (a toolchanger, IDEX...)
    change_moves_after: bool = False  # its change G-code moves sideways after the tool command (no copies then)
    z_offset: float = 0.0  # G-code Z = print_z + z_offset
    max_print_height: float = 0.0  # refuse output above this (0: Orca's printable height)
    printable_height: float = 0.0
    relative_e: bool = True  # only used when the file never says
    firmware_retract: bool = False  # G10 / G11
    #: mm^3/s (0: unknown). Orca keeps its speeds under it for the layer it sliced; a thicker layer
    #: pushes more plastic per mm at the same speed
    max_volumetric: float = 0.0
    support_columns: bool = True  # print columns under support that would start in the air
    #: Orca's support and support interface filaments (1 on; 0: Default, the one loaded; None: not known)
    support_filament: int | None = None
    support_interface_filament: int | None = None
    #: mm/s2: Orca's acceleration per kind of line ("": any other), empty when it sets none (R134)
    accel: dict = field(default_factory=dict)
    #: values that differ between filaments or their nozzles (index = tool); ``use_tool`` copies them in
    per_tool: dict = field(default_factory=dict)

    def use_tool(self, tool: int) -> None:
        for key, values in self.per_tool.items():
            if values:
                setattr(self, key, values[min(max(int(tool), 0), len(values) - 1)])

    def of_tool(self, tool: int) -> "MachineSettings":
        """A copy with ``tool``'s values."""
        s = replace(self, per_tool=dict(self.per_tool))
        s.use_tool(tool)
        return s

    @property
    def filament_area(self) -> float:
        return math.pi * (self.filament_diameter / 2.0) ** 2

    @property
    def z_feed(self) -> str:
        return f"F{int(round(self.travel_speed_z * 60))}"


@dataclass
class ObjectTransform:
    """What to do with one object (all its copies) in the G-code.

    Coordinates passed to the callables are the object's slicing frame in XY
    and G-code Z (``z_shift`` = raft + printer z offset is already added)."""

    name: str
    z_shift: float = 0.0
    #: (x, y, phi) -> real z; None: the object is planar
    z_of: Callable | None = None
    #: (x, y, phi, phi_own) -> real z: who owns a point is decided at the height its outline was sliced
    z_of_owned: Callable | None = None
    #: G-code z (a layer's top) -> that layer's thickness: a move thicker than its layer (Orca's bridges, as thick as
    #: the nozzle) was still sliced at the layer's middle (R80)
    layer_h_at: Callable | None = None
    #: (x, y, real z) -> phi: where a cut plane leaves a gap in layer space the round trip fails
    phi_of: Callable | None = None
    #: (x, y, real z) -> plastic multiplier (1 / dphi/dz)
    flow_of: Callable | None = None
    #: (x, y, phi, phi_own) -> where the point is in the first layer of a part above a cut plane, resting on
    #: another part's layers (the flat base's steps), the tan of the cut's tilt (NaN elsewhere): its plastic
    #: follows the gap to them (R77)
    first_over: Callable | None = None
    #: where that floor can be: (x0, y0, x1, y1) slicing frame and (z low, z high) G-code Z
    floor_box: tuple[float, float, float, float] | None = None
    floor_z: tuple[float, float] | None = None
    #: tan of the steepest layer tilt
    layer_slope: float = 0.0
    #: the part's top in G-code Z: travels never climb a layer surface above it
    z_top: float | None = None
    #: first printed layer: its extrusion box (slicing frame) and print_z, to place each copy
    first_layer_bbox: tuple[float, float, float, float] | None = None
    first_layer_z: float | None = None
    #: where the slicing frame's origin sits on the plate, per instance (tells same-named objects apart)
    world_xy: list = field(default_factory=list)
    seq: int = 0  # the newer slice wins a tie
    instance_ids: frozenset = frozenset()  # Orca's ids of its instances, as Bambu's G-code labels them
    #: filled by calibration: copy -> G-code XY of the slicing frame's origin
    offsets: dict[int, tuple[float, float]] = field(default_factory=dict)
    #: curved support interface: (grid, S, layers that bend) with S the height the support's top follows
    #: under a curved underside (object frame, nan elsewhere)
    curved_interface: object | None = None
    #: helical (seamless) walls: (z_start, z_stop, transition layers, largest seam jump mm, outer / all, tip radius mm), G-code Z
    helical: object | None = None
    #: Z contouring of field layers: (grid, H real top object frame, max shift share, thinnest share,
    #: tip check fix / report / off, tip diameter mm, wall edges lowered on slopes over (deg, 0: off), slope raster)
    contour: object | None = None
    #: layer z (rounded, object labels' Z) -> toolpaths printed after the object's last block in that layer
    shells_after_z: dict[float, list] = field(default_factory=dict)
    # ---- supports (field modes)
    inside: Callable | None = None  # (x, y, z) -> inside the part
    support_needed: Callable | None = None  # (x, y, z) -> holds up a surface that needs it
    support_touch: Callable | None = None  # (x, y, z) -> a surface that needs support is just above
    #: supports planned on the part cut flat: printed in the flat base layers (support_z_of, support_flow) ...
    support_flat: bool = False
    #: ... and, above the cut planes, re-sliced into the tilted layers
    support_reslice: bool = False
    #: ... or printed flat at the heights Orca planned, each piece just before the plugin's layers reach it
    support_interleave: bool = False
    support_z_of: Callable | None = None
    support_flow: Callable | None = None
    # ---- extras (planar objects)
    clip_by_z: dict[float, object] = field(default_factory=dict)  # curved bottoms: area whose planar moves go
    obstacles_after_z: dict[float, list] = field(default_factory=dict)  # curved bottoms: (footprint, z top)
    #: the layers over arcs or waves the plugin printed (R98): layer z -> where they lie over them (object frame);
    #: paths there print at ``cool_speed`` of Orca's speed, and the part fan is ``cool_fan`` % (-1: as Orca's)
    cool_by_z: dict[float, object] = field(default_factory=dict)
    cool_speed: float = 1.0
    cool_fan: int = -1
    cool_max: float = 0.0  # mm/s: and no faster than this (0: no cap)
    cool_temp: float = 0.0  # deg C cooler in ``temp_z``: the layers of the arcs or waves and those over them (R115)
    temp_z: set = field(default_factory=set)
    #: Orca's own flow ratios for this object, per kind of line (``flow_ratios``; "": every line)
    flow_ratios: dict[str, float] = field(default_factory=dict)
    wave_mode: str = "off"  # "top" | "infill"
    wave: object | None = None
    bridge_air: dict[float, object] = field(default_factory=dict)
    bridge_params: object | None = None

    def flow_ratio(self, role: str) -> float:
        """What Orca multiplies the plastic of its own ``role`` lines with, beside the filament's flow ratio."""
        return self.flow_ratios.get(role, self.flow_ratios.get("", 1.0))

    @property
    def has_work(self) -> bool:
        return bool(self.z_of is not None or self.shells_after_z or self.obstacles_after_z or self.wave is not None
                    or self.clip_by_z or self.bridge_params is not None or self.cool_by_z)


#: Orca's flow ratio of each kind of line the plugin adds: (its setting, only with "Set other flow ratios")
FLOW_KEYS = {
    "Top surface": ("top_solid_infill_flow_ratio", False), "Bottom surface": ("bottom_solid_infill_flow_ratio", False),
    "Internal solid infill": ("internal_solid_infill_flow_ratio", True), "Outer wall": ("outer_wall_flow_ratio", True),
    "Inner wall": ("inner_wall_flow_ratio", True), "Overhang wall": ("overhang_flow_ratio", True),
    "Support": ("support_flow_ratio", True), "Support interface": ("support_interface_flow_ratio", True),
}
#: every setting they come from
FLOW_SETTINGS = ("print_flow_ratio", "set_other_flow_ratios", *(k for k, _ in FLOW_KEYS.values()))


def flow_ratios(get: Callable[[str], str | None]) -> dict[str, float]:
    """Orca's flow ratios per kind of line ("": any other). It multiplies them in as it writes the G-code, so the lines
    the plugin bends have them; the ones it makes itself need them too (R133; checked in real Orca 2.5.3)."""

    def num(key):
        try:
            v = float(str(get(key)).split(",")[0].strip().rstrip("%"))
        except (TypeError, ValueError):
            return 1.0
        return v if math.isfinite(v) and v >= 0 else 1.0

    every = num("print_flow_ratio")
    other = str(get("set_other_flow_ratios") or "").strip().lower() in ("1", "true")
    return {"": every, **{role: every * num(key) for role, (key, extra) in FLOW_KEYS.items() if other or not extra}}


def accelerations(get: Callable[[str], str | None], nozzle: int = 0) -> dict[str, float]:
    """Orca's acceleration for each kind of line the plugin adds (``GCode::_extrude``: a setting at 0 is the default
    one, a % is of the default one, bridges' of the outer walls'); {} when it sets none."""

    def val(key, of=0.0):
        parts = [p.strip() for p in str(get(key) or "").split(",") if p.strip()]
        raw = parts[nozzle if nozzle < len(parts) else 0] if parts else "0"
        try:
            v = float(raw.rstrip("%")) * (of / 100.0 if raw.endswith("%") else 1.0)
        except ValueError:
            return 0.0
        return v if math.isfinite(v) and v > 0 else 0.0

    every = val("default_acceleration")
    if every <= 0:
        return {}
    outer = val("outer_wall_acceleration", every) or every
    return {"": every, "Outer wall": outer, "Top surface": val("top_surface_acceleration", every) or every,
            "Internal solid infill": val("internal_solid_infill_acceleration", every) or every,
            "Overhang wall": val("bridge_acceleration", outer) or every}


def settings_from_config(get: Callable[[str], str | None]) -> MachineSettings:
    """Machine settings from an Orca ``config_value`` style getter."""

    def values(key):
        v = get(key)
        if v is None or str(v).strip() == "":
            return []
        out = []
        for p in re.split(r"[,;]", str(v)):
            p = p.strip().rstrip("%")
            if p:
                try:
                    out.append(float(p))
                except ValueError:
                    return []
        return out

    def num(key, default):
        vals = values(key)
        return vals[0] if vals else default

    def flag(key) -> bool | None:
        v = get(key)
        return None if v is None or str(v).strip() == "" else str(v).strip().lower() in ("1", "true")

    s = MachineSettings()
    nozzles = Nozzles(get, exported=True)
    for key in ("support_filament", "support_interface_filament"):
        v = values(key)
        if v:
            setattr(s, key, int(v[0]))
    s.z_offset = num("z_offset", 0.0)
    s.printable_height = num("printable_height", 0.0)
    s.firmware_retract = bool(flag("use_firmware_retraction"))
    zmax = num("machine_max_speed_z", 12.0)
    flow = "filament_flow_ratio" if values("filament_flow_ratio") else "extrusion_multiplier"

    def of_filament(key, default):
        vals = values(key)
        return lambda t: vals[t if t < len(vals) else -1] if vals else default

    def of_nozzle(key, default, override=False):  # the nozzle's, or the filament's own (Orca's filament overrides)
        return lambda t: nozzles.value(key, t, default, override)

    r_speed = of_nozzle("retraction_speed", s.retract_speed, True)
    de_speed = of_nozzle("deretraction_speed", 0.0, True)
    travel = of_nozzle("travel_speed", s.travel_speed)
    travel_z = of_nozzle("travel_speed_z", 0.0)
    lift = s.travel_lift
    per = {
        "filament_diameter": of_filament("filament_diameter", s.filament_diameter),
        "flow_ratio": of_filament(flow, s.flow_ratio),
        "max_volumetric": of_filament("filament_max_volumetric_speed", 0.0),
        "retract_length": of_nozzle("retraction_length", s.retract_length, True),
        "retract_speed": r_speed,
        "deretract_speed": lambda t: de_speed(t) or r_speed(t),
        "retract_min_travel": of_nozzle("retraction_minimum_travel", s.retract_min_travel, True),
        "travel_speed": travel,
        # Orca's travel_speed_z 0 means as fast as the machine allows (A1: 30 mm/s)
        "travel_speed_z": lambda t: travel_z(t) or min(travel(t), zmax),
        "travel_lift": lambda t: max(lift, of_nozzle("z_hop", 0.0, True)(t)),
        "top_speed": of_nozzle("top_surface_speed", s.top_speed),
        "iron_speed": of_nozzle("ironing_speed", s.iron_speed),
        "accel": lambda t: accelerations(get, nozzles.of(t) if nozzles.known else 0),
    }
    n = max(len(values("filament_diameter")), len(values(flow)), len(values("filament_max_volumetric_speed")),
            nozzles.count if nozzles.toolchanger else 0, 0 if nozzles.known else len(values("retraction_length")), 1)
    for key, of in per.items():
        vals = [of(t) for t in range(n)]
        setattr(s, key, vals[0])
        if any(v != vals[0] for v in vals):
            s.per_tool[key] = vals
    s.travel_lift = max(per["travel_lift"](t) for t in range(n))  # the highest: lifts cross every filament's paths
    s.per_tool.pop("travel_lift", None)
    printer = f"{get('printer_model') or ''} {get('printer_settings_id') or ''}".lower()
    s.bbl_tags = "bambu" in printer or str(get("gcode_flavor") or "").lower() == "bbl"
    # (Bambu's two nozzles: T<n> is the filament there, not the nozzle)
    s.tool_heaters = not s.bbl_tags and nozzles.toolchanger
    s.change_moves_after = s.tool_heaters and moves_after_tool(get("change_filament_gcode"))
    rel = flag("use_relative_e_distances")
    if rel is not None:
        s.relative_e = rel
    return s
