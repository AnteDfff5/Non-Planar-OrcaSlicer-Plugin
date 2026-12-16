"""Single wall, as Orca's Spiral vase, with Orca's settings left as they are (Helical: Single wall).

Orca's Spiral vase (Others > Special mode) prints every layer above the bottom shells as one loop, the outline's
outer wall, rising one layer height along its length: no seam, and no retraction, wipe or lift at the layer
changes. The owner asked for the same without switching Orca's setting (which also changes wall loops, top shells,
infill and the timelapse). This pass does to the G-code what Orca does in vase mode, after OrcaSlicer 2.5.3
(AGPL-3.0; read, not copied):

- SpiralVase.cpp: each layer's extrusions rise from the layer below's top to the layer's own top in proportion to
  the length printed; travels, retractions and moves shorter than twice the resolution go; the first spiral layer's
  plastic ramps up from ``spiral_starting_flow_ratio``; the last one is followed by a flat loop at the top whose
  plastic ramps down to ``spiral_finishing_flow_ratio``; Smooth spiral (``spiral_mode_smooth``) blends each point
  towards the layer below by the share of the loop printed;
- GCode.cpp / PrintObjectSlice.cpp: only the largest outline is printed (no holes, no other islands), its loop not
  clipped at the seam, all loops one way round (``wall_direction``), each started at its point nearest to where the
  last one ended; the layer change has no timelapse and no clumping check;
- CoolingBuffer.cpp: a vase layer is one loop, so it is slowed to ``slow_down_layer_time`` (not below
  ``slow_down_min_speed``) and the part fan follows its layer time, as Orca would for that loop alone.

The bottom shells print as Orca sliced them. The pass runs on the plugin's finished G-code; the object must print
alone in its spiral layers (one object, or Print sequence: By object), as with Orca's own vase mode.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

import numpy as np

from .scan import annotate, fmt, move_points, parse_words, scan_moves

_WALL = ("outer wall", "overhang wall")
_PART_FAN = re.compile(r"^\s*(M107\b|M106\b(?![^;]*\bP[1-9]))", re.I)
_TOOL = re.compile(r"^\s*T(\d{1,2})\b")


@dataclass
class VaseParams:
    """Orca's numbers for one object; per-filament lists are picked by the filament printing the wall."""

    name: str
    z_first: float  # G-code Z (a layer's top) of the first spiral layer
    start_flow: float = 0.0  # spiral_starting_flow_ratio
    finish_flow: float = 0.0  # spiral_finishing_flow_ratio
    smooth: bool = False  # spiral_mode_smooth
    smooth_reach: float = 0.8  # spiral_mode_max_xy_smoothing, mm
    min_segment: float = 0.024  # 2 x resolution
    clockwise: bool = False  # wall_direction cw: Orca's vase mode turns every loop this way round
    outer_speed: float = 200.0  # mm/s, before the slowdown for layer time
    filament_area: float = math.pi * 0.875 ** 2
    travel_feed: float = 12000.0  # mm/min
    z_feed: float = 720.0
    retract: float = 0.8  # mm, for the one travel onto the spiral when Orca's lines before it did not retract
    retract_feed: float = 1800.0
    deretract_feed: float = 1800.0
    max_segment: float = 0.5  # arcs are written as lines this long at most (Orca's vase mode writes no arcs)
    fan_min_pwm: int = 0
    width: float = 0.0  # the wall's width, mm (0: Orca's outer wall width); wider walls grow inward
    per: dict = field(default_factory=dict)  # key -> per-filament list

    def at(self, key: str, tool: int, default):
        v = self.per.get(key)
        if not v:
            return default
        return v[min(max(int(tool), 0), len(v) - 1)]


@dataclass
class _Loop:
    pts: np.ndarray  # (m, 2) corners, closed (the last joins the first)
    e_mm: np.ndarray  # (m,) filament mm per mm of segment j (pts[j] -> pts[j+1])
    feed: np.ndarray  # (m,) mm/s, nominal
    outer: np.ndarray  # (m,) True: outer wall (else overhang wall)
    first_line: int
    width: float


@dataclass
class _Layer:
    layer: int  # Orca's layer number (0: the first)
    z: float  # its top, G-code Z
    loop: _Loop
    first_line: int  # first line of the object's first block in the layer
    change_line: int | None  # its layer change comment
    last_ext: int  # the object's last extrusion in the layer


def _feeds(mv) -> np.ndarray:
    """The feed (mm/min) each move runs at: Orca writes it once per path."""
    out = np.zeros(len(mv.line))
    f = 0.0
    for k, w in enumerate(mv.words):
        if "F" in w:
            f = w["F"]
        out[k] = f
    return out


def _closed_runs(ann, mv, ks):
    """Runs of outer-wall extrusions (in order, no travel between) that close on themselves."""
    runs, cur = [], []

    def flush():
        if len(cur) >= 2:
            k0, k1 = cur[0], cur[-1]
            w = ann[int(mv.line[k0])].width
            if math.hypot(mv.end[k1][0] - mv.start[k0][0], mv.end[k1][1] - mv.start[k0][1]) <= max(1.0, 2.5 * w):
                runs.append(list(cur))
        cur.clear()

    for k in ks:
        a = ann[int(mv.line[k])]
        xy = abs(mv.end[k][0] - mv.start[k][0]) > 1e-9 or abs(mv.end[k][1] - mv.start[k][1]) > 1e-9
        if not xy and mv.de[k] >= 0:
            continue  # a feed, Z-only or standing extrusion: no break in the loop
        if mv.de[k] > 0 and xy and a.feature.lower() in _WALL:
            cur.append(k)
        else:
            flush()
    flush()
    return runs


def _loop_of(run, ann, mv, feeds, max_seg) -> _Loop:
    pts, e_mm, feed, outer = [], [], [], []
    for k in run:
        a = ann[int(mv.line[k])]
        if mv.arc[k]:
            # an arc as lines that stray at most 0.0125 mm from it (Orca's arc fitting), not every max_seg mm: a
            # spiral needs no short lines (Z rises evenly along a straight move); 0.5 mm made the file 8x Orca's
            r = float(np.hypot(*[v if np.isfinite(v) else 0.0 for v in mv.ij[k][:2]]))
            p = move_points(int(mv.arc[k]), mv.ij[k], mv.start[k], mv.end[k],
                            max(max_seg, min(math.sqrt(8.0 * r * 0.0125), 3.0)))
        else:
            p = np.array([mv.start[k][:2], mv.end[k][:2]], dtype=float)
        seg = np.hypot(np.diff(p[:, 0]), np.diff(p[:, 1]))
        tot = float(seg.sum())
        if tot <= 1e-9:
            continue
        for j in range(len(seg)):
            pts.append(p[j])
            e_mm.append(float(mv.de[k]) / tot)
            feed.append(feeds[k] / 60.0)
            outer.append(a.feature.lower() == "outer wall")
    P = np.asarray(pts, dtype=float)
    e_mm, feed, outer = np.asarray(e_mm), np.asarray(feed), np.asarray(outer, dtype=bool)
    # a scarf seam or Orca's Z contouring change the plastic per mm along the loop: the loop's own is its median
    usual = float(np.median(e_mm[outer])) if outer.any() else float(np.median(e_mm))
    if any("Z" in mv.words[k] for k in run):
        e_mm[:] = np.where(outer, usual, e_mm)
    # the loop joins itself: Orca clips it at the seam (seam gap), vase mode does not
    end = np.asarray(mv.end[run[-1]][:2], dtype=float)
    if np.hypot(*(end - P[0])) > 1e-6:
        # the end point is a corner of its own: segment end -> first corner closes the loop
        P = np.vstack([P, end])
        e_mm, feed, outer = np.append(e_mm, e_mm[-1]), np.append(feed, feed[-1]), np.append(outer, outer[-1])
    w = ann[int(mv.line[run[0]])].width
    return _Loop(P, e_mm, feed, outer, int(mv.line[run[0]]), w)


def _bead(w: float, h: float) -> float:
    """Cross-section of a bead ``w`` wide and ``h`` high (Orca's flow model)."""
    return h * (w - h * (1.0 - math.pi / 4.0))


def _inset(P: np.ndarray, d: float) -> np.ndarray:
    """The closed polygon ``P`` moved ``d`` mm inward (negative: outward), corner by corner (mitred, at most 3 d)."""
    if abs(d) < 1e-9 or len(P) < 3:
        return P
    keep = np.r_[True, np.hypot(*np.diff(P, axis=0).T) > 1e-9]
    Q = P[keep]
    if np.hypot(*(Q[-1] - Q[0])) <= 1e-9:
        Q = Q[:-1]
    if len(Q) < 3:
        return P
    E = np.roll(Q, -1, axis=0) - Q  # edge j: Q[j] -> Q[j+1]
    L = np.hypot(E[:, 0], E[:, 1])
    n = np.column_stack([-E[:, 1], E[:, 0]]) / L[:, None]  # left of each edge
    if _area(Q) < 0:
        n = -n  # inside is on the right of a clockwise loop
    a, b = np.roll(n, 1, axis=0), n  # the edges before and after each corner
    m = (a + b) / np.maximum(1.0 + (a * b).sum(1), 1e-9)[:, None]
    ln = np.hypot(m[:, 0], m[:, 1])
    m = np.where((ln > 3.0)[:, None], m * (3.0 / np.maximum(ln, 1e-9))[:, None], m)
    R = Q + d * m
    # an edge shorter than the inset turns round at a sharp corner: drop the corner it leaves behind
    for _ in range(3):
        F = np.roll(R, -1, axis=0) - R
        G = np.roll(Q, -1, axis=0) - Q
        bad = (F * G).sum(1) < 0
        if not bad.any() or len(R) - bad.sum() < 3:
            break
        R, Q = R[~bad], Q[~bad]
    return R


def _widen(lp: _Loop, w: float, h: float) -> _Loop:
    """The loop as a bead ``w`` wide: its outside where Orca's was, the plastic for the wider bead."""
    P = _inset(lp.pts, 0.5 * (w - lp.width))
    if len(P) != len(lp.pts):  # corners dropped: plastic, speed and feature by the nearest old segment
        idx = np.array([_nearest_on(lp.pts, q)[0] for q in P])
    else:
        idx = np.arange(len(P))
    k = _bead(w, h) / max(_bead(lp.width, h), 1e-9)
    return _Loop(P, lp.e_mm[idx] * k, lp.feed[idx], lp.outer[idx], lp.first_line, w)


def _area(P) -> float:
    x, y = P[:, 0], P[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


def _nearest_on(P, q):
    """(segment j, point) of the closed polygon ``P`` nearest to ``q``."""
    A, B = P, np.roll(P, -1, axis=0)
    d = B - A
    L2 = (d * d).sum(1)
    t = np.clip(((q - A) * d).sum(1) / np.where(L2 > 0, L2, 1.0), 0.0, 1.0)
    C = A + d * t[:, None]
    j = int(np.argmin(((C - q) ** 2).sum(1)))
    return j, C[j]


def _nearest_on_lines(P, q):
    """Nearest point to ``q`` on the open polyline ``P`` and how far (Orca's smooth spiral)."""
    if len(P) < 2:
        return None, math.inf
    A, B = P[:-1], P[1:]
    d = B - A
    L2 = (d * d).sum(1)
    t = np.clip(((q - A) * d).sum(1) / np.where(L2 > 0, L2, 1.0), 0.0, 1.0)
    C = A + d * t[:, None]
    dd = ((C - q) ** 2).sum(1)
    j = int(np.argmin(dd))
    return C[j], float(math.sqrt(dd[j]))


def _slow_down(lengths, feeds, adjustable, slow_time, min_speed) -> np.ndarray:
    """Orca's slowdown for layer time on one layer (CoolingBuffer: the fastest moves first, to one cap, not below
    the minimum speed)."""
    feeds = feeds.copy()
    t = float((lengths / feeds).sum())
    target = slow_time * 1.001
    if t >= target or not adjustable.any():
        return feeds
    fixed = float((lengths[~adjustable] / feeds[~adjustable]).sum())
    la, fa = lengths[adjustable], feeds[adjustable]
    if min_speed <= 0:  # all slowed in proportion
        feeds[adjustable] = fa * float((la / fa).sum()) / max(target - fixed, 1e-9)
        return feeds
    slowest = float((la / np.minimum(fa, min_speed)).sum()) + fixed
    if slowest <= target:
        feeds[adjustable] = np.minimum(fa, min_speed)
        return feeds
    lo, hi = min_speed, float(fa.max())
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if float((la / np.minimum(fa, mid)).sum()) + fixed > target:
            lo = mid
        else:
            hi = mid
    feeds[adjustable] = np.minimum(fa, hi)
    return feeds


def _fan(p: VaseParams, tool: int, layer: int, layer_time: float) -> int:
    """Orca's part fan for a layer printed in ``layer_time`` (CoolingBuffer), percent."""
    fan_min = float(p.at("fan_min_speed", tool, 60.0))
    fan_max = float(p.at("fan_max_speed", tool, 100.0))
    slow = float(p.at("slow_down_layer_time", tool, 6.0))
    cool = float(p.at("fan_cooling_layer_time", tool, 60.0))
    off = int(p.at("close_fan_the_first_x_layers", tool, 1))
    full = int(p.at("full_fan_speed_layer", tool, 0))
    fan = fan_min if p.at("reduce_fan_stop_start_freq", tool, 0) else 0.0
    if layer < off:
        return 0
    if layer_time < slow:
        fan = fan_max
    elif layer_time < cool:
        t = (layer_time - slow) / (cool - slow)
        fan = int(math.floor(t * fan_min + (1.0 - t) * fan_max) + 0.5)
    if layer + 1 < full:
        fan = min(max(int(float(fan) * float(layer + 1 - off) / float(full - off) + 0.5), 0), 255)
    return int(fan)


def _fan_line(p: VaseParams, pct: int) -> str:
    if pct <= 0:
        return "M106 S0"
    s = int(255.5 * pct / 100.0)
    if 0 < s < p.fan_min_pwm:
        s = p.fan_min_pwm
    return f"M106 S{s}"


class _Out:
    """The output and where the nozzle is in it."""

    def __init__(self, relative_e: bool):
        self.lines: list[str] = []
        self.x = self.y = self.z = 0.0
        self.e = 0.0
        self.abs_xyz, self.rel_e = True, relative_e
        self.retracted = 0.0
        self.fan: str | None = None
        self.accel: str | None = None

    def add(self, line: str) -> None:
        self.lines.append(line)
        code = line.split(";", 1)[0].strip()
        if not code:
            return
        head = code.split(None, 1)[0].upper()
        if head == "G90":
            self.abs_xyz = True
        elif head == "G91":
            self.abs_xyz = False
        elif head in ("M82", "M83"):
            self.rel_e = head == "M83"
        elif head == "G92":
            w = parse_words(code[3:])
            self.e = w.get("E", self.e)
        elif head in ("G0", "G1", "G2", "G3"):
            w = parse_words(code[len(head):])
            nx, ny, nz = self.x, self.y, self.z
            if self.abs_xyz:
                nx, ny, nz = w.get("X", nx), w.get("Y", ny), w.get("Z", nz)
            else:
                nx, ny, nz = nx + w.get("X", 0.0), ny + w.get("Y", 0.0), nz + w.get("Z", 0.0)
            if "E" in w:
                de = w["E"] if self.rel_e else w["E"] - self.e
                self.e = self.e + w["E"] if self.rel_e else w["E"]
                if de > 0 and (nx != self.x or ny != self.y):
                    self.retracted = 0.0
                else:
                    self.retracted = max(self.retracted - de, 0.0)
            self.x, self.y, self.z = nx, ny, nz
        elif _PART_FAN.match(code):
            self.fan = code
        elif head == "M204":
            self.accel = code

    def e_word(self, de: float) -> str:
        if self.rel_e:
            return f"E{fmt(de, 5)}"
        return f"E{fmt(self.e + de, 5)}"


def _layers_of(lines, ann, mv, feeds, key, p: VaseParams):
    """The object's spiral layers, or why there are none."""
    by_layer: dict[int, list[int]] = {}
    for k in range(len(mv.line)):
        a = ann[int(mv.line[k])]
        if a.obj == key and not mv.relative[k]:
            by_layer.setdefault(a.layer, []).append(k)
    layers = sorted(by_layer)
    ext = {L: [k for k in by_layer[L] if mv.de[k] > 0 and (abs(mv.end[k][0] - mv.start[k][0]) > 1e-9
                                                            or abs(mv.end[k][1] - mv.start[k][1]) > 1e-9)]
           for L in layers}
    out, prev_last = [], None
    for L in layers:
        if not ext[L]:
            continue
        zs = [round(float(mv.end[k][2]), 3) for k in ext[L] if ann[int(mv.line[k])].feature.lower() in _WALL]
        z = max(set(zs), key=zs.count) if zs else round(float(mv.end[ext[L][0]][2]), 3)
        if z < p.z_first - 1e-4:
            prev_last = int(mv.line[ext[L][-1]])
            continue
        runs = _closed_runs(ann, mv, by_layer[L])
        if not runs:
            break  # the spiral ends under a layer with no closed outline
        loops = [_loop_of(r, ann, mv, feeds, p.max_segment) for r in runs]
        loop = max(loops, key=lambda lp: abs(_area(lp.pts)))
        if p.width > 0 and abs(p.width - loop.width) > 1e-6:
            loop = _widen(loop, p.width, ann[loop.first_line].height or 0.2)
        first = min(int(mv.line[k]) for k in by_layer[L])
        while first > 0 and ann[first - 1].obj == key:
            first -= 1  # back to its label
        change = next((i for i in range(first, -1, -1) if ann[i].layer < L), None)
        out.append(_Layer(L, z, loop, first, None if change is None else change + 1, int(mv.line[ext[L][-1]])))
    return out, prev_last


def blocked(text_or_lines, name: str, z_first: float, relative_e: bool = True) -> str | None:
    """Why the object can't print as one spiralling wall (something else prints in its spiral layers), or None."""
    lines = text_or_lines.splitlines() if isinstance(text_or_lines, str) else text_or_lines
    ann = annotate(lines)
    mv = scan_moves(lines, relative_e)
    feeds = _feeds(mv)
    keys = sorted({a.obj for a in ann if a.obj is not None and a.obj[0] == name})
    if not keys:
        return None
    if len(keys) > 1:
        spans = []
        for key in keys:
            lys, _ = _layers_of(lines, ann, mv, feeds, key, VaseParams(name, z_first))
            if lys:
                spans.append((lys[0].first_line, lys[-1].last_ext))
        spans.sort()
        if any(b[0] < a[1] for a, b in zip(spans, spans[1:])):
            return "its copies print layer by layer, side by side"
    for key in keys:
        lys, _ = _layers_of(lines, ann, mv, feeds, key, VaseParams(name, z_first))
        if len(lys) < 2:
            continue
        a0, a1 = lys[0].first_line, lys[-1].last_ext
        for k in np.nonzero((mv.line >= a0) & (mv.line <= a1) & (mv.de > 0))[0]:
            a = ann[int(mv.line[k])]
            if a.obj == key or mv.relative[k]:
                continue
            if abs(mv.end[k][0] - mv.start[k][0]) < 1e-9 and abs(mv.end[k][1] - mv.start[k][1]) < 1e-9:
                continue
            if a.obj is not None:
                return f"{a.obj[0]!r} prints in the same layers"
            if "tower" in a.feature.lower():
                return "the prime tower prints in the same layers"
            return f"{a.feature or 'other plastic'} prints in the same layers"
    return None




def _plan_zones(lines, ann, mv, plans, k_of):
    """Which lines go and what is written where: (drop mask, events before a line, events at a dropped line)."""
    drop = np.zeros(len(lines), dtype=bool)
    before: dict[int, list] = {}
    at_line: dict[int, list] = {}
    support: dict = {}
    for p, key, lys, prev_last in plans:
        for i, ly in enumerate(lys):
            z0 = ly.first_line if i == 0 else lys[i - 1].last_ext + 1
            fan_from = (prev_last + 1 if prev_last is not None else ly.first_line) if i == 0 else z0
            skipping = False
            for li in range(z0, ly.last_ext + 1):
                s = lines[li].strip()
                up = s.upper()
                code = s.split(";", 1)[0].strip()
                head = code.split(None, 1)[0].upper() if code else ""
                if i > 0 and (s.startswith("; don't support timelapse") or up.startswith("; SKIPPABLE_START")):
                    skipping = True  # Bambu's timelapse and clumping check: Orca leaves them out in vase mode
                if skipping:
                    drop[li] = True
                    skipping = not up.startswith("; SKIPPABLE_END")
                    continue
                if head in ("G0", "G1", "G2", "G3", "G17", "G18", "G19", "M204"):
                    drop[li] = True
                    k = k_of.get(li)
                    if k is not None and mv.de[k] > 0 and ann[li].feature.lower().startswith("support"):
                        support[p.name] = support.get(p.name, 0) + 1
                elif up.startswith((";TYPE:", "; FEATURE:", ";WIDTH:", "; LINE_WIDTH:", ";WIPE_", "; WIPE_")):
                    drop[li] = True
            for li in range(fan_from, ly.last_ext + 1):
                if _PART_FAN.match(lines[li]):
                    drop[li] = True
            at = ly.change_line if ly.change_line is not None and ly.change_line >= fan_from else fan_from
            before.setdefault(at, []).append(("fan", p, key, i))
            before.setdefault(ly.loop.first_line, []).append(("loop", p, key, i))
            at_line.setdefault(ly.last_ext, []).append(("end", p, key, i))
        # the wipe after the last loop goes back towards Orca's seam: its retraction only, in place
        li = lys[-1].last_ext + 1
        while li < len(lines):
            k = k_of.get(li)
            if k is None:
                code = lines[li].split(";", 1)[0].strip().upper()
                if code and not (code.startswith(("G1 F", "G0 F")) and len(code.split()) == 2) and \
                        not code.startswith("M204"):
                    break
                li += 1
                continue
            moved = abs(mv.end[k][0] - mv.start[k][0]) > 1e-9 or abs(mv.end[k][1] - mv.start[k][1]) > 1e-9
            if not moved and mv.de[k] == 0 and set(mv.words[k]) <= {"F"}:
                li += 1  # a feed line
                continue
            if mv.de[k] < 0 and moved and "Z" not in mv.words[k]:
                drop[li] = True
                at_line.setdefault(li, []).append(("wipe", p, key, float(mv.de[k])))
            elif not (mv.de[k] < 0 and not moved):
                break
            li += 1
    return drop, before, at_line, support


def apply(lines: list[str], params: list[VaseParams], relative_e: bool = True) -> tuple[list[str], dict, list[str]]:
    """Each object of ``params`` printed as one spiralling wall above its bottom shells, as Orca's Spiral vase."""
    stats: dict = {}
    notes: list[str] = []
    ann = annotate(lines)
    mv = scan_moves(lines, relative_e)
    feeds = _feeds(mv)
    plans = []  # (params, key, layers, the last extrusion under the spiral)
    done = set()
    for p in params:
        for key in sorted({a.obj for a in ann if a.obj is not None and a.obj[0] == p.name}):
            if key in done:  # objects of one name (R113): each of their copies once
                continue
            done.add(key)
            lys, prev_last = _layers_of(lines, ann, mv, feeds, key, p)
            if len(lys) < 2:
                notes.append(f"single wall (as Orca's Spiral vase): {p.name!r} has no layers with a closed outline "
                             "above its bottom shells; printed as Orca sliced it")
                continue
            plans.append((p, key, lys, prev_last))
    if not plans:
        return lines, stats, notes
    k_of = {int(i): k for k, i in enumerate(mv.line.tolist())}
    drop, before, at_line, support = _plan_zones(lines, ann, mv, plans, k_of)
    for name, n in support.items():
        notes.append(f"single wall (as Orca's Spiral vase): {name!r}: its support in the spiral layers is left out "
                     "(Orca's Spiral vase prints none)")
    by_key = {key: (p, lys) for p, key, lys, _ in plans}
    state: dict = {key: {"prev_pts": None, "fan_idx": None} for key in by_key}
    out = _Out(relative_e)
    tool, orca_fan, n_layers = 0, None, 0
    for li, raw in enumerate(lines):
        for kind, p, key, i in before.get(li, ()):
            st = state[key]
            if kind == "fan":  # its value once the layer's time is known
                out.lines.append("\x00")
                st["fan_idx"] = len(out.lines) - 1
            else:
                _emit_loop(out, p, by_key[key][1], i, st, tool, lines, ann)
                n_layers += 1
        if _PART_FAN.match(raw):
            orca_fan = raw.split(";", 1)[0].strip()
        for ev in at_line.get(li, ()):
            if ev[0] == "wipe":
                out.add(f"G1 {out.e_word(ev[3])} F{fmt(ev[1].retract_feed, 0)}")
            elif ev[0] == "end":
                p, lys = by_key[ev[2]]
                if not out.rel_e:  # absolute E: what follows counts on Orca's E after the moves replaced
                    w = parse_words(raw.split(";", 1)[0].strip()[2:])
                    if "E" in w:
                        out.add(f"G92 E{fmt(w['E'], 5)}")
                if ev[3] == len(lys) - 1 and orca_fan is not None and orca_fan != out.fan:
                    out.add(orca_fan)  # after the spiral: Orca's fan, as the rest of its G-code expects
        if drop[li]:
            continue
        m = _TOOL.match(raw)
        if m:
            tool = int(m.group(1))
        out.add(raw)
    stats["vase_layers"] = n_layers
    return [ln for ln in out.lines if ln != "\x00"], stats, notes


def _emit_loop(out: _Out, p: VaseParams, lys, i: int, st: dict, tool: int, lines, ann) -> None:
    """Layer ``i`` of the object's spiral: its outline's loop rising one layer, as Orca's SpiralVase writes it."""
    ly = lys[i]
    lp = ly.loop
    P, e_mm, feed, outer = lp.pts, lp.e_mm, lp.feed, lp.outer
    m = len(P)
    if (_area(P) > 0) == p.clockwise:  # every loop one way round
        P = P[::-1].copy()
        idx = np.r_[np.arange(m - 2, -1, -1), m - 1]  # segment j (P[j] -> P[j+1]) is now m-2-j; the closing one last
        e_mm, feed, outer = e_mm[idx], feed[idx], outer[idx]
    # Orca's rule: from one layer height under the layer's top (after an empty band, straight up to there first)
    z_prev = round(ly.z - ann[ly.first_line].height, 3)
    h = ly.z - z_prev
    cur = np.array([out.x, out.y])
    j, q = _nearest_on(P, cur)  # the loop starts at its point nearest to the nozzle
    order = [(j + 1 + t) % m for t in range(m)]
    pts = np.asarray([q] + [P[c] for c in order] + [q], dtype=float)
    segs = np.asarray([j] + order)  # the segment of P each piece lies on
    if i == 0:
        # onto the spiral from the bottom's last layer: retracted, over the layer, down onto its start, primed
        if np.hypot(*(q - cur)) > 1e-6:
            if out.retracted < 1e-6 and np.hypot(*(q - cur)) > 1.0:
                out.add(f"G1 {out.e_word(-p.retract)} F{fmt(p.retract_feed, 0)}")
            if out.z < ly.z - 1e-6:
                out.add(f"G1 Z{fmt(ly.z)} F{fmt(p.z_feed, 0)}")
            out.add(f"G1 X{fmt(q[0])} Y{fmt(q[1])} F{fmt(p.travel_feed, 0)}")
        out.add(f"G1 Z{fmt(z_prev)} F{fmt(p.z_feed, 0)}")
        if out.retracted > 1e-6:
            out.add(f"G1 {out.e_word(out.retracted)} F{fmt(p.deretract_feed, 0)}")
        start = q
    else:
        start = cur  # Orca drops the move to the loop's start: the loop goes on from where the last one ended
        if abs(out.z - z_prev) > 1e-6:
            out.add(f"G1 Z{fmt(z_prev)} F{fmt(p.z_feed, 0)}")
    # the pieces, a corner at a time from where the nozzle is; one shorter than twice the resolution joins the next
    keep = [0]
    for t in range(1, len(pts)):
        if np.hypot(*(pts[t] - pts[keep[-1]] if keep[-1] else pts[t] - start)) >= p.min_segment or t == len(pts) - 1:
            keep.append(t)
    xy = np.vstack([start, pts[keep[1:]]])
    seg_of = segs[np.asarray(keep[1:]) - 1]
    ln = np.hypot(np.diff(xy[:, 0]), np.diff(xy[:, 1]))
    total = float(ln.sum())
    if total <= 1e-9:
        return
    factor = np.cumsum(ln) / total
    e = ln * e_mm[seg_of]
    o = outer[seg_of]
    # Orca's speeds before its slowdown: the outer wall's own, no faster than the filament's flow allows
    nominal = np.where(o, p.outer_speed, np.minimum(feed[seg_of], p.outer_speed))
    vol = float(p.at("filament_max_volumetric_speed", tool, 0.0))
    if vol > 0:
        nominal = np.minimum(nominal, vol / np.maximum(e_mm[seg_of] * p.filament_area, 1e-9))
    nominal = np.maximum(nominal, 1e-3)
    tin = i == 0 and out.rel_e
    tout = i == len(lys) - 1 and out.rel_e and not tin
    e_sp = e * (p.start_flow + factor * (1.0 - p.start_flow)) if tin else e.copy()
    pts_w = xy[1:].copy()
    on = np.ones(len(pts_w), dtype=bool)
    if p.smooth:
        prev = st["prev_pts"]
        if prev is not None:  # Smooth spiral: each point drawn towards the loop below by what is left of the layer
            lastp = prev[-1]
            for t in range(len(pts_w)):
                near, d = _nearest_on_lines(prev, xy[t + 1])
                if near is not None and d < p.smooth_reach:
                    tgt = near * (1.0 - factor[t]) + xy[t + 1] * factor[t]
                    md = float(np.hypot(*(tgt - lastp)))
                    if md < p.min_segment:
                        on[t] = False
                        continue
                    e_sp[t] *= md / max(ln[t], 1e-12)
                    pts_w[t] = tgt
                    lastp = tgt
                else:
                    lastp = xy[t + 1]
        st["prev_pts"] = xy[1:].copy()
    z_w = np.round(z_prev + factor * h, 3)
    W = np.vstack([np.r_[start, z_prev], np.column_stack([pts_w[on], z_w[on]])])
    lens = np.sqrt((np.diff(W, axis=0) ** 2).sum(1))
    noms, adj_o = nominal[on], o[on]
    if tout:  # the flat loop at the top is in the same layer: Orca slows both together
        lens, noms, adj_o = np.r_[lens, ln], np.r_[noms, nominal], np.r_[adj_o, o]
    adjustable = ~adj_o if p.at("dont_slow_down_outer_wall", tool, 0) else np.ones(len(lens), dtype=bool)
    if p.at("slow_down_for_layer_cooling", tool, 1):
        fs = _slow_down(lens, noms, adjustable, float(p.at("slow_down_layer_time", tool, 6.0)),
                        float(p.at("slow_down_min_speed", tool, 20.0)))
    else:
        fs = noms
    layer_time = float((lens / fs).sum())
    if st.get("fan_idx") is not None:
        fan = _fan_line(p, _fan(p, tool, ly.layer, layer_time))
        if fan != out.fan:
            out.lines[st["fan_idx"]] = fan
            out.fan = fan
        st["fan_idx"] = None
    # the wall's acceleration and feature, as Orca writes them before the loop
    def last_before(pred):
        return next((lines[li] for li in range(lp.first_line, -1, -1) if pred(lines[li].strip().upper())), None)

    acc = last_before(lambda u: u.startswith("M204"))
    if acc and acc.split(";", 1)[0].strip() != out.accel:
        out.add(acc.split(";", 1)[0].strip())
    wc = last_before(lambda u: u.startswith((";WIDTH:", "; LINE_WIDTH:")))
    if p.width > 0:  # the wall's own width, written as the file writes it (Bambu: "; LINE_WIDTH: 0.42")
        wc = (wc.split(":", 1)[0] + (": " if wc.split(":", 1)[1].startswith(" ") else ":") if wc else ";WIDTH:") \
            + fmt(p.width)
    for c in (last_before(lambda u: u.startswith((";TYPE:", "; FEATURE:"))), wc):
        if c:
            out.add(c)
    f_now = None
    n_sp = int(on.sum())
    for t, (x, y, z, de) in enumerate(zip(pts_w[on, 0], pts_w[on, 1], z_w[on], e_sp[on])):
        f = int(round(fs[t] * 60.0))
        if f != f_now:
            out.add(f"G1 F{f}")
            f_now = f
        out.add(f"G1 X{fmt(x)} Y{fmt(y)} Z{fmt(z)} {out.e_word(float(de))}")
    if tout:  # the last layer: a flat loop at the top, its plastic ramping down (Orca's finishing flow ratio)
        e_fin = e * (p.finish_flow + (1.0 - factor) * (1.0 - p.finish_flow))
        for t in range(len(ln)):
            f = int(round(fs[n_sp + t] * 60.0))
            if f != f_now:
                out.add(f"G1 F{f}")
                f_now = f
            out.add(f"G1 X{fmt(xy[t + 1][0])} Y{fmt(xy[t + 1][1])} {out.e_word(float(e_fin[t]))}")
