"""How much of the new filament a change pushes out, away from the print, on Bambu Lab's printers.

Orca leaves a part of that to its prime tower (at its usual flush multiplier nearly all of it: a change purges nothing then
without the tower), and to support and infill. A change that prints somewhere else has none of them after it, so it
pushes out all of it itself, where the printer's change G-code purges: behind the bed or into the chute."""

from __future__ import annotations

import math
import re

from .scan import fmt

__all__ = ["AREA", "flushed", "more", "needed"]

AREA = math.pi * 1.75 ** 2 / 4  # mm2: these printers take no other filament
CHUNK = 45.0  # mm: longer purges in parts with a wipe between, as Orca's A1 change does
MARGIN = 0.2  # this much more than Orca's chute and tower together
LEAST = 100.0  # mm3: what Orca flushes at least, with a prime tower
PRIME = 45.0  # mm3: what the tower takes of the new filament after that
GRAB = 2.4  # mm3 per mm the printer itself pushes out while it loads (Orca's own number)

_E = re.compile(r"\bE\s*([-+]?\d*\.?\d+)")
_SHAKE = re.compile(r"G1 X(-?[\d.]+)(?: F[\d.]+)?\s*(?:;.*)?$")


def needed(volume: float, grab: float = 0.0) -> float:
    """mm3 a change without a tower has to push out, where Orca's flushing volume for these two colours is ``volume``.
    ``grab``: mm the printer pushes out while it loads."""
    return (1.0 + MARGIN) * (max(volume - GRAB * grab, LEAST) + PRIME)


def _pieces(src: list) -> list:
    """[(first line, last line, mm pushed out)] of the change's FLUSH sections."""
    out, at, mm = [], None, 0.0
    for i, ln in enumerate(src):
        t = ln.strip()
        if t.startswith("; FLUSH_START"):
            at, mm = i, 0.0
        elif at is not None and t.startswith("; FLUSH_END"):
            out.append((at, i, mm))
            at = None
        elif at is not None and t.startswith("G1"):
            ev = _E.search(t.split(";", 1)[0])
            mm += max(float(ev.group(1)), 0.0) if ev else 0.0
    return out


def _by_itself(src: list) -> bool:
    """The printer flushes by itself, as far as M620.10 says (H2D, H2S, P2S...)."""
    return any(ln.strip().startswith("; VFLUSH_START") for ln in src)


def _length(src: list) -> float:
    for ln in src:
        m = re.match(r"\s*M620\.10\s+A1\b.*?\bL([\d.]+)", ln)
        if m:
            return float(m.group(1))
    return 0.0


def flushed(src: list) -> float:
    """mm of filament the change ``src`` purges."""
    return _length(src) if _by_itself(src) else sum(mm for _a, _b, mm in _pieces(src))


def _between(src: list, pieces: int) -> list:
    """What gets one purge out of the way of the next: the printer's own shake over its wiper, where that stands beside the
    purge (A1, A1 mini: only X moves on the way to it), or a step aside in the chute (X1, P1), up to Orca's four pieces."""
    at = next((i for i in range(len(src) - 1, -1, -1) if "ompensate" in src[i]), None)
    run: list = []
    for ln in src[at + 1:] if at is not None else []:
        t = ln.strip()
        if _SHAKE.match(t):
            run.append(t)
        elif re.match(r"G[0-3] .*[XYZ]", t):
            break
    if len(run) >= 4 and len({_SHAKE.match(t).group(1) for t in run}) == 2:
        return ["M400", "M106 P1 S178", "M400 S3", *run[:6], "M400", "M106 P1 S60"]
    aside = next((ln.strip() for ln in src if "move aside to extrude" in ln), "G1 X3 F12000; move aside to extrude")
    return ["G91", aside, "G90", "M83"] if pieces < 4 else []


def _virtual(src: list, total: float) -> list:
    """The change of a printer that flushes by itself, told to flush ``total`` mm. Its ;VG1 and SYNC lines are for the time and
    the filament used."""
    out, was, inside = [], _length(src), False
    for ln in src:
        t = ln.strip()
        if re.match(r"M620\.10\s+A[01]\b", t):
            ln = re.sub(r"\bL[\d.]+", f"L{fmt(total, 4)}", ln, count=1)
        elif t.startswith("; VFLUSH_START"):
            inside = True
        elif t.startswith("; VFLUSH_END"):
            inside = False
        elif inside and t.startswith(";VG1 E"):
            feed = re.search(r"\bF([\d.]+)", t)
            if inside is True:
                out.append(f";VG1 E{fmt(total, 4)}" + (f" F{feed.group(1)}" if feed else ""))
            inside = "said"
            continue
        elif inside and inside != "synced" and re.match(r"SYNC T[\d.]+$", t):
            ln, inside = f"SYNC T{fmt(float(t[6:]) + 5 * (math.ceil(total / 125) - math.ceil(was / 125)), 2)}", "synced"
        out.append(ln)
    return out


def more(src: list, total: float, why: str) -> tuple[list, float]:
    """(the change ``src`` purging ``total`` mm in all, how much that is more than Orca's). The rest goes where the change
    purges, at its flush temperature (when it purged nothing yet) and speed. ``why``: the comment on it."""
    have = flushed(src)
    extra = total - have
    if extra <= 0.05:
        return list(src), 0.0
    if _by_itself(src):
        return (_virtual(src, total), extra) if any(re.match(r"\s*M620\.10\s+A1\b.*\bL", ln) for ln in src) else (list(src), 0.0)
    feed, temp = 300.0, None
    for ln in src:  # the new filament's comes last
        m = re.match(r"M620\.(?:10\s+A1|1\s+E)\b(.*)", ln.strip(), re.I)
        if m:
            fm, tm = re.search(r"\bF([\d.]+)", m.group(1)), re.search(r"\bT(\d+)", m.group(1))
            feed = float(fm.group(1)) if fm else feed
            temp = int(tm.group(1)) if tm else temp
    pieces = _pieces(src)
    # the X1's and P1's last piece only makes up for what drips while it waits for the temperature
    drip = next((p for p in reversed(pieces) if any("ompensate" in ln for ln in src[p[0]:p[1]])), None)
    done = [p for p in pieces if p is not drip]
    at = next((i for i in range(len(src) - 1, -1, -1) if re.match(r"M629\s*(?:;|$)", src[i].strip())), None)
    if at is None:
        at = drip[0] if drip else done[-1][1] + 1 if done else None
    if at is None:
        at = next((i for i, ln in enumerate(src) if re.match(r"M621\s+S", ln.strip())), len(src))
    add = [f"; non-planar: purge into the chute ({fmt(extra, 1)} mm more than Orca's change here: {why})", "M400"]
    if temp is not None and not done:
        add.append(f"M109 S{temp}")
    add.append("M106 P1 S60")
    left, n = extra, len(done)
    while left > 0.05:
        c = min(left, CHUNK)
        if n:
            add += _between(src, n)
        add.append("; FLUSH_START")
        for _ in range(5):
            add += [f"G1 E{fmt(c * 0.18, 4)} F{fmt(feed, 3)}", f"G1 E{fmt(c * 0.02, 4)} F50"]
        add += ["; FLUSH_END", "G1 E-2 F1800", "G1 E2 F300", "M400"]
        left -= c
        n += 1
    out = src[:at] + add + src[at:]
    return [re.sub(r"(\bL)[\d.]+", lambda q: q.group(1) + fmt(total, 4), ln, count=1)
            if re.match(r"M620\.10\s+A1\b", ln.strip(), re.I) else ln for ln in out], extra
