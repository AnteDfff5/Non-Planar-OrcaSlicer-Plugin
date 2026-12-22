"""The layers over the arcs or waves the plugin printed: slower, and with the part fan as set (R98).

An overhang printed as arcs or waves hangs in the air and cools there; the layers on top of it shrink as they cool
and pull it up, so they warp most in the first one or two layers over it. The arc-overhang authors and the wave
overhang fork all print those layers slowly with less fan. Here, over the overhang (``ObjectTransform.cool_by_z``:
layer z -> the area, object frame), the paths of Orca's layers print at ``cool_speed`` of Orca's speed (and no
faster than ``cool_max`` mm/s), and the
part fan is ``cool_fan`` % for the whole of those layers.

Speed: Orca writes a path's speed once, in a ``G1 F..`` line of its own before the path (the plugin keeps that
shape). A path whose extrusions mostly lie in the area gets that line scaled, before anything else reads it. Fan:
the rewriter puts ``M106`` at the start of such a layer and Orca's own part fan back at the start of the next.
"""

from __future__ import annotations

import re

import numpy as np
import shapely

_F = re.compile(r"(?<![A-Za-z])F\s*([-+]?(?:\d+\.?\d*|\.\d+))")
_MOVE_WORDS = frozenset("XYZE")


def slow(rw) -> int:
    """Scale the speed of the paths over an overhang's arcs or waves (``rw.lines`` and ``rw.mv.words`` in place).
    Returns how many paths were slowed."""
    mv, ann = rw.mv, rw.ann
    if not any(o.cool_by_z and (o.cool_speed < 0.999 or o.cool_max > 0) for o in rw.transforms):
        return 0
    n = len(mv.line)
    xy = np.abs(mv.end[:, :2] - mv.start[:, :2]).max(axis=1) > 1e-9
    count = 0
    path = None  # [k of the speed line, object transform, copy, shadow, [(x, y) of each extrusion]]

    def close():
        nonlocal path, count
        if path is None:
            return
        k, o, copy, area, pts = path
        path = None
        if not pts:
            return
        off = o.offsets.get(copy)
        if off is None:
            return
        p = np.asarray(pts, dtype=float) - np.asarray(off, dtype=float)
        if shapely.contains_xy(area, p[:, 0], p[:, 1]).mean() < 0.5:
            return
        li = int(mv.line[k])
        new = mv.words[k]["F"] * o.cool_speed
        if o.cool_max > 0:
            new = min(new, o.cool_max * 60.0)
        if new >= mv.words[k]["F"] - 1e-9:
            return
        rw.lines[li] = _F.sub(lambda m: "F" + _fmt(new), rw.lines[li], count=1)
        mv.words[k]["F"] = new
        count += 1

    for k in range(n):
        if mv.relative[k]:
            close()
            continue
        w = mv.words[k]
        a = ann[int(mv.line[k])]
        speed_only = "F" in w and not (_MOVE_WORDS & w.keys()) and not xy[k]
        if speed_only:
            close()
            o = rw.tf(a.obj)
            if o is not None and o.cool_by_z and (o.cool_speed < 0.999 or o.cool_max > 0) and not a.support:
                area = o.cool_by_z.get(round(a.layer_z, 3))
                if area is not None:
                    path = [k, o, a.obj[2], area, []]
            continue
        if path is None:
            continue
        if mv.de[k] > 0 and xy[k]:
            path[4].append((float(mv.end[k, 0]), float(mv.end[k, 1])))
        elif mv.de[k] <= 0 and xy[k] or a.obj != rw.ann[int(mv.line[path[0]])].obj:  # a travel ends the path
            close()
    close()
    return count


def _fmt(v: float) -> str:
    s = f"{v:.1f}"
    return s[:-2] if s.endswith(".0") else s


def fan_layers(rw) -> dict[float, int]:
    """Layer z -> the part fan %, for the layers over an overhang (only objects that ask for one)."""
    out: dict[float, int] = {}
    for o in rw.transforms:
        if o.cool_by_z and o.cool_fan >= 0:
            for z in o.cool_by_z:
                out[z] = int(o.cool_fan)
    return out


def temp_layers(rw) -> dict[float, float]:
    """Layer z -> how much cooler the nozzle prints (deg C): the layers of the arcs or waves and those over them
    (R115; the wave-overhang authors print PLA hanging lines at 170-180 C)."""
    out: dict[float, float] = {}
    for o in rw.transforms:
        if o.cool_temp > 0:
            for z in o.temp_z:
                out[z] = max(out.get(z, 0.0), float(o.cool_temp))
    return out


class NozzleTemps:
    """Orca's nozzle temperatures and how much cooler each nozzle is held over an overhang (R115), every nozzle of
    a toolchanger on its own (R120)."""

    _SET = re.compile(r"M10[49]\b(.*)$", re.I)

    def __init__(self, per_tool: bool):
        self.per_tool = per_tool
        self.temp: dict[int, float] = {}  # nozzle -> Orca's temperature for printing with it
        self.held: dict[int, float] = {}  # nozzle -> how much under that it is set now

    def _nozzle(self, tool: int) -> int:
        return int(tool) if self.per_tool else 0

    def hold(self, tool: int, drop: float) -> list[str]:
        """The nozzle in use ``drop`` degrees under Orca's temperature (0: at it), if it isn't yet."""
        n = self._nozzle(tool)
        if self.temp.get(n, 0.0) <= 0 or self.held.get(n, 0.0) == drop:
            return []  # (not heated yet, or parked: Orca heats it before it prints)
        self.held[n] = drop
        return [f"M104 S{self.temp[n] - drop:.0f} ; non-planar: "
                + (f"nozzle {drop:g} C cooler over the overhang's arcs or waves" if drop else
                   "Orca's nozzle temperature again")]

    def line(self, raw: str, tool: int, drop: float) -> str | None:
        """Follow a line of Orca's; the line in its place when it sets a temperature to be held cooler."""
        code, _, com = raw.partition(";")
        code = code.strip()
        m = self._SET.match(code)
        s = re.search(r"\bS\s*(\d+\.?\d*)", m.group(1), re.I) if m else None
        if s is None:
            return None
        a, b = (m.start(1) + k for k in s.span(1))
        if not self.per_tool and re.search(r"\bN\s*\d", m.group(1), re.I):
            # Bambu's two nozzles (M104 T1 S220 N0): a nozzle warmed or cooled ahead of a change, not the print's
            most = self.temp.get(0, 0.0) - drop
            if drop and 0 < most < float(s.group(1)):
                return f"{code[:a]}{most:.0f}{code[b:]} ; non-planar: cooler over the overhang"
            return None
        t = re.search(r"\bT\s*(\d+)", m.group(1), re.I)
        if t is not None and not self.per_tool and int(t.group(1)):
            return None
        n = self._nozzle(int(t.group(1)) if t else tool)
        temp = float(s.group(1))
        if temp <= 0 or self.per_tool and "cooldown" in com:  # off, or parked (Orca's mark for a standby temperature)
            if self.per_tool:
                self.temp.pop(n, None)
                self.held.pop(n, None)
            return None
        self.temp[n], self.held[n] = temp, drop
        if not drop:
            return None
        return f"{code[:a]}{temp - drop:.0f}{code[b:]} ; non-planar: cooler over the overhang"
