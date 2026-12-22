"""Filaments, the nozzles that print them, and each one's own values in Orca's settings lists.

Orca keeps printer and process settings (retraction, speeds, nozzle size) as one value per nozzle, and filament
settings as one per filament. On a toolchanger filament n prints with nozzle n; on a printer whose nozzles share
filaments (H2D) ``filament_map`` says which, but only once Orca has sliced: while slicing it still reads all 1, and
Orca sizes its own lines by the filament's number then, as here."""

from __future__ import annotations

import re

#: a region's filament per feature, as Orca 2.5.3 names it on the region, then older names
FEATURE_KEYS = {
    "wall": ("outer_wall_filament_id", "wall_filament", "extruder"),
    "top": ("top_surface_filament_id", "solid_infill_filament_id", "solid_infill_filament"),
    "bottom": ("bottom_surface_filament_id", "solid_infill_filament_id", "solid_infill_filament"),
    "solid": ("internal_solid_filament_id", "solid_infill_filament_id", "solid_infill_filament"),
    "sparse": ("sparse_infill_filament_id", "sparse_infill_filament"),
}


def numbers(value) -> list[float | None]:
    """An Orca list as numbers ("0.4,nil,0.6" -> [0.4, None, 0.6]); [] when it isn't one."""
    if value is None or str(value).strip() == "":
        return []
    out: list[float | None] = []
    for p in re.split(r"[,;]", str(value)):
        p = p.strip().strip('"').rstrip("%")
        if not p:
            continue
        if p.lower() == "nil":
            out.append(None)
            continue
        try:
            out.append(float(p))
        except ValueError:
            return []
    return out


def as_filament(v) -> int:
    """A filament number (1-based) from a setting; 0 when it can't be read or is Default."""
    if isinstance(v, (list, tuple)):
        v = v[0] if v else None
    try:
        f = int(str(v).strip().strip("'\""))
    except (TypeError, ValueError):
        return 0
    return f if f >= 1 else 0


def _flag(v) -> bool:
    return str(v or "0").strip().lower() in ("1", "true")


class Nozzles:
    """The printer's nozzles. ``exported``: Orca has sliced, so its ``filament_map`` can be trusted."""

    def __init__(self, get, exported: bool = False):
        self.get = get
        self.diameters = [d for d in numbers(get("nozzle_diameter")) if d]
        self.known = bool(self.diameters)  # not: a config without the nozzles, its lists taken per filament
        self.diameters = self.diameters or [0.4]
        self.count = len(self.diameters)
        #: every filament has its own nozzle and heater (Snapmaker U1, Prusa XL, IDEX)
        self.toolchanger = self.count > 1 and not _flag(get("single_extruder_multi_material"))
        m = numbers(get("filament_map")) if exported and not self.toolchanger else []
        self.map = [int(v) - 1 if v and 1 <= v <= self.count else 0 for v in m]

    def of(self, filament: int) -> int:
        """The nozzle (0-based) that prints ``filament`` (0-based, the G-code's T number)."""
        f = max(int(filament or 0), 0)
        if self.count < 2:
            return 0
        if f < len(self.map):
            return self.map[f]
        return f if f < self.count else 0  # as Orca reads past the end of a list: the first

    def diameter(self, filament: int) -> float:
        return self.diameters[self.of(filament)]

    def value(self, key: str, filament: int, default: float = 0.0, override: bool = False) -> float:
        """A printer or process setting for the nozzle that prints ``filament``; with ``override``, the filament's own
        (``filament_<key>``) where it has one, as Orca retracts."""
        if override:
            own = numbers(self.get("filament_" + key))
            f = max(int(filament or 0), 0)
            if own and own[f if f < len(own) else 0] is not None:
                return own[f if f < len(own) else 0]
        vals = [v for v in numbers(self.get(key)) if v is not None]
        if not vals:
            return default
        if not self.known:
            return vals[min(max(int(filament or 0), 0), len(vals) - 1)]
        n = self.of(filament)
        return vals[n if n < len(vals) else 0]


# ------------------------------------------------------------------ while slicing: an object's own regions
def region_filament(region, feature: str = "wall") -> int:
    """The filament (1-based) a layer region prints ``feature`` in, 0 when it can't be read."""
    getters = []
    try:
        getters.append(region.region().config_value)
    except Exception:
        pass
    getters.append(getattr(region, "config_value", None))
    keys = FEATURE_KEYS.get(feature, ()) + (FEATURE_KEYS["wall"] if feature != "wall" else ())
    for get in getters:
        if get is None:
            continue
        for key in keys:
            try:
                f = as_filament(get(key))
            except Exception:
                f = 0
            if f:
                return f
    return 0


def main_region(layers):
    """The object's region with the most material (Orca keeps every region on every layer), or None."""
    if not layers:
        return None
    first = layers[0].regions()
    if len(first) < 2:
        return first[0] if first else None
    step = max(1, len(layers) // 24)
    area = [0.0] * len(first)
    for layer in layers[::step]:
        for k, r in enumerate(layer.regions()):
            if k < len(area):
                area[k] += sum(abs(float(s.area())) for s in r.slices.surfaces)
    return first[max(range(len(area)), key=lambda k: area[k])]


def object_filaments(layers) -> set[int]:
    """Every filament (1-based) the object's regions in use print any feature with."""
    used = set()
    if not layers:
        return used
    n = len(layers[0].regions())
    for k in range(n):
        if n > 1 and all(L.regions()[k].slices.empty() for L in layers):
            continue
        used |= {region_filament(layers[0].regions()[k], f) for f in FEATURE_KEYS}
    used.discard(0)
    return used


def feature_getter(get, region, feature: str = "wall", filament: int | None = None):
    """``get`` answering for what prints ``feature`` in ``region``: the region's own settings first (line widths set on
    a part or a modifier), and of a list per nozzle the value of the nozzle that prints it. ``filament`` (1-based):
    that filament instead of the feature's (support)."""
    nozzles = Nozzles(get)
    f = filament if filament else (region_filament(region, feature) if region is not None else 0)
    try:
        own = region.region().config_value if region is not None else None
    except Exception:
        own = None

    def ask(key):
        v = None
        if own is not None:
            try:
                v = own(key)
            except Exception:
                v = None
        if v is None or str(v).strip() == "":
            v = get(key)
        if nozzles.count < 2:
            return v
        if key == "nozzle_diameter":
            return str(nozzles.diameter(max(f - 1, 0)))
        parts = str(v).split(",") if v is not None else []
        if len(parts) == nozzles.count and not key.startswith("filament_"):
            return parts[nozzles.of(max(f - 1, 0))]
        return v

    ask.filament = f
    ask.nozzle = nozzles.diameter(max(f - 1, 0))
    return ask


def nozzle_range(get, layers) -> tuple[float, float]:
    """The smallest and the largest nozzle the object prints with."""
    nozzles = Nozzles(get)
    d = [nozzles.diameter(f - 1) for f in object_filaments(layers)] or [nozzles.diameters[0]]
    return min(d), max(d)
