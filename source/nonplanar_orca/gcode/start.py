"""The filament a print starts with. The printer's start G-code loads one, purges it and draws the calibration line with
it: Orca's pick, which By group may not print first. It would be flushed out again before the first layer, and the line
would be in a colour that comes last. Where the start G-code says nothing else about that filament than its number, it
loads the first group's instead."""

from __future__ import annotations

import re

_LOAD = re.compile(r"^\s*M620\s+S(\d{1,2})A\b(.*)")
_FIRST = r"[\[{]\s*initial_\w+\s*[\]}]"
#: what a start G-code reads of its first filament: nozzle_temperature_initial_layer[initial_extruder]
_READS = re.compile(r"(\w{2,})\s*\[\s*initial_\w+\s*\]")
#: values Orca works out from others
_FROM = {"flush_volumetric_speeds": ("filament_flush_volumetric_speed", "filament_max_volumetric_speed"),
         "flush_temperatures": ("filament_flush_temp", "nozzle_temperature_range_high"),
         "first_layer_temperature": ("nozzle_temperature_initial_layer",), "bed_temperature": (), "bed_temperature_initial_layer": ()}
_ALWAYS = ("filament_type", "nozzle_temperature", "nozzle_temperature_initial_layer", "filament_start_gcode")
_BEDS = tuple(f"{p}_plate_temp{q}" for p in ("cool", "eng", "hot", "textured", "supertack", "textured_cool") for q in ("", "_initial_layer"))


def each(value) -> list:
    """The values of an Orca list, as text: '"a";"b"', 'a;b' or '1,2'."""
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        return [str(v) for v in value]
    s = str(value)
    if '"' not in s and ";" not in s:
        return [v.strip() for v in s.split(",")] if s else []
    return [a if a or q else b.strip() for q, a, b in re.findall(r'(?:^|;)\s*(?:(")((?:[^"\\]|\\.)*)"|([^;]*))', s)]


def alike(get, a: int, b: int) -> bool:
    """The start G-code is the same for both filaments: one preset, or all it reads of them is equal."""
    def pair(key):
        v = each(get(key))
        return (v[a if a < len(v) else 0], v[b if b < len(v) else 0]) if v else None

    preset = pair("filament_settings_id")
    if preset and preset[0] and preset[0] == preset[1]:
        return True
    keys = set(_ALWAYS)
    for name in _READS.findall(str(get("machine_start_gcode") or "")):
        keys |= set(_FROM.get(name, (name,)))
    got = [pair(k) for k in keys]
    return None not in got and all(p[0] == p[1] for p in (*got, *(pair(k) for k in _BEDS)) if p)


def choices(get, first: int, tools) -> frozenset:
    """The filaments of ``tools`` the start G-code can load instead of ``first``: on a Bambu Lab printer with one nozzle,
    where it only names the filament (M620 S<n>A, T<n>, M621 S<n>A)."""
    code = str(get("machine_start_gcode") or "").replace("\\n", "\n")
    if len(each(get("nozzle_diameter"))) > 1 or re.search(rf"\bH{_FIRST}", code) \
            or not re.search(rf"^\s*M620\s+S{_FIRST}A", code, re.M) or not re.search(rf"^\s*T{_FIRST}\s*(?:;|$)", code, re.M):
        return frozenset()
    return frozenset(t for t in tools if t != first and alike(get, first, t))


def load(lines: list, was: int, to: int) -> list | None:
    """The start G-code with filament ``to`` loaded in place of ``was``; None where it isn't as :func:`choices` takes it."""
    loads = [m for m in map(_LOAD.match, lines) if m]
    tool = re.compile(rf"^(\s*T){was}(?=\s*(?:;|$))")
    if not loads or any(int(m.group(1)) != was or re.match(r"\s*H", m.group(2)) for m in loads) or not any(map(tool.match, lines)):
        return None
    ams = re.compile(rf"^(\s*M62[01]\s+S){was}(?=A\b)")
    names = re.compile(rf"^(\s*M620\.(?:6|11|22)\b[^;]*?\bI){was}\b")
    mark = re.compile(rf"^(;VT){was}\b")  # where Orca's preview reads the first filament
    out = []
    for ln in lines:
        for pat in (tool, ams, names, mark):
            ln = pat.sub(rf"\g<1>{to}", ln)
        out.append(ln)
    return out
