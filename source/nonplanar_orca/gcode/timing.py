"""How long the rewritten file prints and how much filament it takes, and the countdown (``M73``), the times and the
filament in its comments to match.

Orca works out the print time from its flat plan before the plugin's step, and writes it into the file: the
printer's countdown (``M73 P.. R..``) and the times its screen, Klipper and print hosts show. An overhang printed as
arcs at 2 mm/s took an hour in a file that said 15 min.

Both files, Orca's and the rewritten one, go through one model of the printer (the speeds and accelerations in the
file, the machine's limits and jerk, as Orca's own estimate works). What Orca said about its file scales the model.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass

import numpy as np

_ACC = re.compile(r"\b([SPT])(\d+\.?\d*)")
_WAIT = re.compile(r"\b([SP])(\d+\.?\d*)")
_TOOL = re.compile(r"^(?:T|M1020 S)(\d+)\b")  # (Bambu's start G-code picks the first filament with M1020)
_TOOLS = re.compile(r"^[ \t]*(?:T|M1020 S)(\d{1,2})\b", re.M)
_CHANGES = re.compile(r"^(; total filament change = )(\d+)", re.M)
_KLIPPER_ACC = re.compile(r"\bACCEL\s*=\s*(\d+\.?\d*)", re.I)
_KLIPPER_CORNER = re.compile(r"\bSQUARE_CORNER_VELOCITY\s*=\s*(\d+\.?\d*)", re.I)
CORNER = 5.0  # Klipper's square_corner_velocity until the file sets one (Orca does where the profile has a jerk)


@dataclass
class Limits:
    """The machine's limits, X, Y, Z and E (mm/s, mm/s2) and what sets the acceleration at the start."""

    speed: tuple = (500.0, 500.0, 30.0, 30.0)
    accel: tuple = (20000.0, 20000.0, 1500.0, 5000.0)
    jerk: tuple = (9.0, 9.0, 3.0, 2.5)
    print_accel: float = 6000.0
    travel_accel: float = 0.0  # Marlin 2: its own (M204 T); 0: the printing one
    retract_accel: float = 5000.0
    change: float = 0.0  # s, a filament (tool) change
    corner: float = 0.0  # mm/s, Klipper: the speed through a 90 deg corner, whatever the axes (0: jerk, an axis at a time)

    @staticmethod
    def of(get) -> "Limits":
        d = Limits()

        def num(key, default):
            try:
                v = get(key)
                v = v[0] if isinstance(v, (list, tuple)) and v else v
                v = float(str(v).split(",")[0])
            except (TypeError, ValueError, KeyError):
                return default
            return v if v > 0 else default

        axes = lambda stem, dflt: tuple(num(f"{stem}_{a}", v) for a, v in zip("xyze", dflt))  # noqa: E731
        return Limits(axes("machine_max_speed", d.speed), axes("machine_max_acceleration", d.accel),
                      axes("machine_max_jerk", d.jerk), num("machine_max_acceleration_extruding", d.print_accel), 0.0,
                      num("machine_max_acceleration_retracting", d.retract_accel),
                      sum(num(k, 0.0) for k in ("machine_load_filament_time", "machine_unload_filament_time",
                                                "machine_tool_change_time")),
                      CORNER if "klipper" in str(get("gcode_flavor") or "").lower() else 0.0)


def line_times(lines: list[str], lim: Limits, relative_e: bool = True, used: dict | None = None,
               nozzle_volume: float = 0.0) -> np.ndarray:
    """Seconds each line takes (0: not a move). ``used``: gets the mm of filament each filament (tool) prints, counted
    as Orca does: drawn lines and Bambu's flushing, not retractions or purging on the spot. Flushing first pushes out
    what the nozzle still holds of the filament before (``nozzle_volume``, mm3)."""
    x = y = z = e = 0.0
    f = 0.0
    abs_xyz, rel_e = True, relative_e
    acc, tacc, corner = lim.print_accel, lim.travel_accel, lim.corner
    tool = None
    used = {} if used is None else used
    now, was, held, flush = 0, 0, 0.0, False  # the filament, the one before and what is left of it, mm
    in_nozzle = nozzle_volume / (math.pi / 4 * 1.75**2)
    at, D, F, A, C, LEN = [], [], [], [], [], []
    wait: list[tuple[int, float]] = []
    for i, ln in enumerate(lines):
        c = ln[:2]
        if c[:1] == " ":  # (Bambu's start G-code, inside its M622 blocks)
            ln = ln.lstrip()
            c = ln[:2]
        if c == "G1" or c == "G0" or c == "G2" or c == "G3":
            if ln[2:3] not in (" ", ""):
                continue  # G28, G29, G17 are not here; G10 and the like neither
            nx, ny, nz, de = x, y, z, 0.0
            ci = cj = 0.0
            for t in ln.partition(";")[0].split()[1:]:
                k = t[0]
                try:
                    v = float(t[1:])
                except ValueError:
                    continue
                if k == "X":
                    nx = v if abs_xyz else x + v
                elif k == "Y":
                    ny = v if abs_xyz else y + v
                elif k == "Z":
                    nz = v if abs_xyz else z + v
                elif k == "E":
                    de = v if rel_e else v - e
                    e = 0.0 if rel_e else v
                elif k == "F":
                    f = v / 60.0
                elif k == "I":
                    ci = v
                elif k == "J":
                    cj = v
            dx, dy, dz = nx - x, ny - y, nz - z
            ln_ = math.sqrt(dx * dx + dy * dy + dz * dz)
            if (c == "G2" or c == "G3") and (ci or cj):
                r = math.hypot(ci, cj)
                a0, a1 = math.atan2(-cj, -ci), math.atan2(ny - y - cj, nx - x - ci)
                turn = (a1 - a0) if c == "G3" else (a0 - a1)
                turn %= 2.0 * math.pi
                if turn < 1e-9:
                    turn = 2.0 * math.pi
                ln_ = math.hypot(r * turn, dz)
            if de > 0:
                if dx or dy:
                    used[now] = used.get(now, 0.0) + de
                elif flush and not dz:
                    old = min(de, held)
                    if old > 0:
                        used[was] = used.get(was, 0.0) + old
                        held -= old
                    used[now] = used.get(now, 0.0) + de - old
            x, y, z = nx, ny, nz
            dist = ln_ if ln_ > 1e-9 else abs(de)
            if dist > 1e-9 and f > 0:
                at.append(i)
                D.append((dx, dy, dz, de))
                F.append(f)
                C.append(corner)
                LEN.append(dist)
                A.append(lim.retract_accel if ln_ <= 1e-9 else tacc if tacc > 0 and de == 0 else acc)
            continue
        if c == "G9" or c == "M8":
            head = ln.partition(";")[0].strip()
            if head == "G90":
                abs_xyz = True
            elif head == "G91":
                abs_xyz = False
            elif head == "M82":
                rel_e = False
            elif head == "M83":
                rel_e = True
            elif head.startswith("G92"):
                for t in head.split()[1:]:
                    try:
                        v = float(t[1:])
                    except ValueError:
                        continue
                    if t[0] == "E":
                        e = v
                    elif t[0] == "X":
                        x = v
                    elif t[0] == "Y":
                        y = v
                    elif t[0] == "Z":
                        z = v
        elif c == "M2" and ln.startswith("M204"):
            for k, v in _ACC.findall(ln.partition(";")[0][4:]):
                if k == "T":
                    tacc = float(v)
                else:
                    acc = float(v)
        elif c == "M4" and ln.startswith("M400"):  # (Bambu's filament change waits like this, 7 s on the A1)
            s = sum(float(v) / (1000.0 if k == "P" else 1.0) for k, v in _WAIT.findall(ln.partition(";")[0][4:]))
            if s > 0:
                wait.append((i, s))
        elif c == "SE" and ln.startswith("SET_VELOCITY_LIMIT"):
            m = _KLIPPER_ACC.search(ln)
            if m:
                acc = float(m.group(1))
            m = _KLIPPER_CORNER.search(ln)
            if m and lim.corner > 0:
                corner = float(m.group(1))
        elif c[:1] == "T" or c == "M1" and ln.startswith("M1020 S"):
            m = _TOOL.match(ln)
            if m and int(m.group(1)) < 100:  # (Bambu: T255 unloads, T1000 is the nozzle)
                if tool is not None and tool != m.group(1):
                    if lim.change > 0:
                        wait.append((i, lim.change))
                    was, held = now, in_nozzle
                tool = m.group(1)
                now = int(tool)
        elif c == "; " and ln.startswith("; FLUSH_"):
            flush = ln.startswith("; FLUSH_START")
        elif c == "G4" and ln[2:3] == " ":
            for t in ln.partition(";")[0].split()[1:]:
                try:
                    wait.append((i, float(t[1:]) / (1000.0 if t[0] == "P" else 1.0)))
                except ValueError:
                    pass
    out = np.zeros(len(lines))
    for i, s in wait:
        out[i] += s
    if at:
        np.add.at(out, np.asarray(at), _blocks(np.asarray(D), np.asarray(LEN), np.asarray(F), np.asarray(A), lim, np.asarray(C)))
    return out


def _corners(D, vj, aL, square) -> np.ndarray:
    """The speed Klipper allows through each corner: as on a circle that leaves it by a set distance and touches no
    move past its middle (its "junction deviation"). It knows no jerk of Z of its own, which bent layers would
    otherwise be slowed down by at every corner."""
    n = np.sqrt((D[:, :3] ** 2).sum(axis=1))
    d = D[:, :3] / np.maximum(n, 1e-9)[:, None]
    turn = np.clip((d[:-1] * d[1:]).sum(axis=1), -1.0, 1.0)  # 1: straight on
    s, c = np.sqrt(0.5 * (1.0 + turn)), np.sqrt(0.5 * (1.0 - turn))
    with np.errstate(divide="ignore", invalid="ignore"):
        v2 = s / (1.0 - s) * (math.sqrt(2.0) - 1.0) * square * square
        v2 = np.minimum(v2, 0.5 * np.minimum(aL[1:], aL[:-1]) * s / c)
    v2 = np.where(c < 1e-6, np.inf, v2)
    e = D[:, 3] / np.maximum(n, 1e-9)
    with np.errstate(divide="ignore"):
        v = np.minimum(np.sqrt(v2), 1.0 / np.abs(np.diff(e)))  # (the extruder: 1 mm/s at once)
    return np.where((n[:-1] > 1e-9) & (n[1:] > 1e-9), np.minimum(v, vj), 0.0)


def _blocks(D, L, F, A, lim: Limits, corner) -> np.ndarray:
    """Seconds of each move: a speed that rises and falls at its acceleration, between the speeds its two corners
    allow (the machine's jerk), as Orca's estimate and most firmware do it."""
    U = np.abs(D) / L[:, None]  # each axis's share of the speed
    with np.errstate(divide="ignore"):
        v = np.minimum(F, np.min(np.where(U > 0, np.asarray(lim.speed) / U, np.inf), axis=1))
        a = np.minimum(A, np.min(np.where(U > 0, np.asarray(lim.accel) / U, np.inf), axis=1))
    a = np.maximum(a, 1.0)
    d = D / L[:, None]
    j = np.zeros(len(L) + 1)  # the speed allowed at each corner (0 at both ends)
    if len(L) > 1:
        vj = np.minimum(v[1:], v[:-1])
        p, q = d[:-1] * vj[:, None], d[1:] * vj[:, None]
        jump = np.where(p * q > 0, np.abs(p - q), np.maximum(np.abs(p), np.abs(q)))
        with np.errstate(divide="ignore"):
            j[1:-1] = vj * np.minimum(1.0, np.min(np.where(jump > 0, np.asarray(lim.jerk) / jump, np.inf), axis=1))
        if lim.corner > 0:
            j[1:-1] = _corners(D, vj, a * L, np.minimum(corner[1:], corner[:-1]))
    # what each corner can really have: reached from the corners before it, and slowed from in time for those after
    s = np.r_[0.0, np.cumsum(2.0 * a * L)]
    u = j * j
    u = np.minimum.accumulate(u - s) + s
    u = np.minimum.accumulate((u + s)[::-1])[::-1] - s
    u = np.sqrt(np.maximum(u, 0.0))
    v0, v1 = np.minimum(u[:-1], v), np.minimum(u[1:], v)
    up, down = (v * v - v0 * v0) / (2.0 * a), (v * v - v1 * v1) / (2.0 * a)
    top = np.sqrt(np.maximum(a * L + 0.5 * (v0 * v0 + v1 * v1), 0.0))  # short: the speed it peaks at
    full = up + down <= L
    peak = np.where(full, v, np.maximum(top, np.maximum(v0, v1)))
    cruise = np.where(full, (L - up - down) / v, 0.0)
    return (peak - v0) / a + (peak - v1) / a + cruise


# ------------------------------------------------------------------------------------ what the file says
_SPAN = r"((?:\d+d ?)?(?:\d+h ?)?(?:\d+m ?)?\d+s|\d+[dhm](?: ?\d+[hm])*)"
_TOTAL = re.compile(r"^(; .*\btotal estimated time: )" + _SPAN)  # Bambu's header
_MODEL = re.compile(r"^(; model printing time: )" + _SPAN)
_NORMAL = re.compile(r"^(; estimated printing time \((normal|silent) mode\) = )" + _SPAN)  # the others', at the end
_TOLD = ("; model printing time", "; total estimated time", "; estimated printing time")
_M73 = re.compile(r"^M73 P(\d+) R(\d+)\s*(?:;.*)?$")
_M73_QUIET = re.compile(r"^M73 Q(\d+) S(\d+)\s*(?:;.*)?$")  # the same for Marlin's silent mode
_LAYER = ("; CHANGE_LAYER", ";LAYER_CHANGE")


def seconds(span: str) -> float:
    """Orca's "1d 2h 3m 4s"."""
    return float(sum(int(v) * {"d": 86400, "h": 3600, "m": 60, "s": 1}[u] for v, u in re.findall(r"(\d+)([dhms])", span)))


def span(s: float) -> str:
    """Seconds as Orca writes them."""
    s = max(int(round(s)), 0)
    d, h, m, s = s // 86400, s % 86400 // 3600, s % 3600 // 60, s % 60
    return f"{d}d {h}h {m}m {s}s" if d else f"{h}h {m}m {s}s" if h else f"{m}m {s}s" if m else f"{s}s"


def _told(lines: list[str]) -> tuple[float | None, float]:
    """(what Orca says its file takes, seconds; the silent mode's share of it)."""
    total = quiet = r0 = s0 = None
    for ln in lines:
        if ln.startswith("M73 "):
            m = _M73.match(ln) if r0 is None else None
            r0 = float(m.group(2)) if m else r0
            m = _M73_QUIET.match(ln) if s0 is None else None
            s0 = float(m.group(2)) if m else s0
        elif ln.startswith(_TOLD):
            m = _TOTAL.match(ln)
            if m:
                total = seconds(m.group(2))
            m = _NORMAL.match(ln)
            if m and m.group(2) == "normal":
                total = seconds(m.group(3))
            elif m:
                quiet = seconds(m.group(3))
    share = quiet / total if quiet and total else s0 / r0 if s0 and r0 else 1.0
    return (total if total else r0 * 60.0 if r0 else None), share


_USED = re.compile(r"^(; filament used \[mm\] = )(.*)$", re.M)


def tell_filament(text: str, before: dict, after: dict, wide: list, density: list, cost: list) -> str:
    """``text`` with what it says each filament uses (mm, cm3, g, cost) and the totals changed by ``after`` - ``before``,
    the mm its moves push out and Orca's did. ``wide``, ``density``, ``cost``: a value per filament (mm, g/cm3, per kg)."""
    m = _USED.search(text)
    if m is None:
        return text
    try:
        mm = [float(v) for v in m.group(2).split(",")]
    except ValueError:
        return text
    delta = [after.get(i, 0.0) - before.get(i, 0.0) for i in range(len(mm))]
    if max(map(abs, delta)) < 0.01:
        return text
    mm = [max(v + d, 0.0) for v, d in zip(mm, delta)]
    of = lambda per, i: per[i % len(per)]  # noqa: E731
    cm3 = [v * math.pi / 4 * of(wide, i) ** 2 / 1000.0 for i, v in enumerate(mm)]
    g = [v * of(density, i) for i, v in enumerate(cm3)]
    price = [v * of(cost, i) / 1000.0 for i, v in enumerate(g)]

    def row(name, values):
        def say(m):
            olds = m.group(2).split(",")  # a filament that stays: Orca's own number
            return m.group(1) + ", ".join(o.strip() if abs(d) < 0.01 else f"{v:.2f}" for o, v, d in zip(olds, values, delta))
        return re.sub(rf"^(; {re.escape(name)} = )(.*)$", say, text, flags=re.M)

    for name, values in (("filament used [mm]", mm), ("filament used [cm3]", cm3), ("filament used [g]", g), ("filament cost", price)):
        text = row(name, values)
    for name, v in (("total filament used [g]", sum(g)), ("total filament cost", sum(price))):
        text = re.sub(rf"^(; {re.escape(name)} = ).*$", lambda m, v=v: f"{m.group(1)}{v:.2f}", text, flags=re.M)
    return text


def tell_changes(before: str, after: str) -> str:
    """``after`` with its number of filament changes, which Orca counts in its own order (By group makes far fewer)."""
    def changes(text):
        tools = _TOOLS.findall(text)
        return sum(a != b for a, b in zip(tools, tools[1:]))

    if _CHANGES.search(after) is None:
        return after
    delta = changes(after) - changes(before)
    return _CHANGES.sub(lambda m: f"{m.group(1)}{max(int(m.group(2)) + delta, 0)}", after) if delta else after


def tell(before: str, after: str, lim: Limits, relative_e: bool = True, moved: bool = False,
         each: list | None = None, used: tuple[dict, dict] | None = None, nozzle_volume: float = 0.0) -> tuple[str, float, float] | None:
    """(``after`` with the print time it really takes in its countdown and comments; Orca's time and the new one, in
    seconds). None: the file says no time, or the plugin changed it by next to nothing (unless it ``moved`` whole
    layers about, and the countdown with them). ``each``: gets the seconds of every line of ``after``. ``used``: get the
    mm of filament of ``before`` and of ``after``, whatever this returns."""
    old = before.splitlines()
    lines = after.splitlines()
    used0, used1 = used or ({}, {})
    t = line_times(lines, lim, relative_e, used1, nozzle_volume)
    t0 = line_times(old, lim, relative_e, used0, nozzle_volume)
    told, share = _told(old)
    if not told:
        return None
    if each is not None:
        each.extend(t.tolist())
    delta = float(t.sum()) - float(t0.sum())
    total = told + delta
    if total <= 0 or not moved and abs(delta) < max(20.0, 0.01 * told):
        return None
    # what is left after each line: from the first layer on, the model's; before it (heating, levelling: the model
    # knows only their moves) the rest of Orca's
    left = np.r_[np.cumsum(t[::-1])[::-1], 0.0][1:]
    first = next((i for i, ln in enumerate(lines) if ln.startswith(_LAYER)), 0)
    at_first = float(left[first] + t[first])
    if at_first > total:
        left *= total / at_first
        at_first = total
    if first > 0:
        done = np.cumsum(t[:first])
        left[:first] = at_first + (total - at_first) * (1.0 - done / max(float(done[-1]), 1e-9)) if done[-1] > 0 else total
    minutes = ((left + 0.5) // 60.0).astype(int)
    quiet = ((left * share + 0.5) // 60.0).astype(int)
    pct = np.clip(100.0 * (total - left) / total, 0, 99).astype(int)
    count = [i for i, ln in enumerate(lines) if ln.startswith("M73 ") and _M73.match(ln)]
    hush = [i for i, ln in enumerate(lines) if ln.startswith("M73 ") and _M73_QUIET.match(ln)]
    ends = {q[-1] for q in (count, hush) if q}  # P100 R0: as it is
    counts = set(count)
    olds = counts | set(hush)

    def say(i):
        out = [f"M73 P{pct[i]} R{minutes[i]}"] if count else []
        return out + ([f"M73 Q{pct[i]} S{quiet[i]}"] if hush else [])

    news = np.zeros(len(lines), dtype=bool)  # a new minute or percent after this line
    news[1:] = (np.diff(minutes) != 0) | (np.diff(pct) != 0)
    news[:first + 1] = False
    news[first] = first > 0  # printing starts: the heating before it is done
    last = max(ends, default=-1)
    out = []
    for i, ln in enumerate(lines):
        if ln.startswith(_TOLD):
            ln = _MODEL.sub(lambda m: m.group(1) + span(seconds(m.group(2)) + delta), ln)
            ln = _TOTAL.sub(lambda m: m.group(1) + span(total), ln)
            ln = _NORMAL.sub(lambda m: m.group(1) + span(total * (share if m.group(2) == "silent" else 1.0)), ln)
        if i in olds and i not in ends:
            if i <= first:
                ln = f"M73 P{pct[i]} R{minutes[i]}" if i in counts else f"M73 Q{pct[i]} S{quiet[i]}"
            else:
                continue
        out.append(ln)
        if news[i] and olds and i < last:
            out += say(i)
    return "\n".join(out) + ("\n" if after.endswith("\n") else ""), told, total
