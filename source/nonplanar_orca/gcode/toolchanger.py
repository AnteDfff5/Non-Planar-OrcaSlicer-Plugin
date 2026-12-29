"""Tool changes the plugin adds on printers with a tool per filament (Snapmaker U1, Prusa XL, IDEX).

Support printed in another filament than the one loaded, in a layer where Orca has no section in it (an interface
against tilted layers or a curved bottom), needs a change there and back. Orca's own change to that tool is copied:
its lines from the retraction before ``T<n>`` to its next move, lifted over everything printed.

A docked tool keeps its filament pulled back (Orca's toolchange retraction) and Orca pushes it back when it thinks it
is due. The plugin's use of a tool in between is settled at the end (``settle``), from the E moves really written.
The tool's first plastic goes on the prime tower where there is one: Orca's lines for that change, a layer over the
tower, or only a thin wipe on its top where Orca still prints there."""

from __future__ import annotations

import math
import re

import numpy as np

from .scan import fmt

_E = re.compile(r"\bE\s*([-+]?\d*\.?\d+)")
_AXES = re.compile(r"([XYZ])\s*([-+]?\d*\.?\d+)")
_HEAT = re.compile(r"^M10[49]\b(.*)$", re.I)
_MOVES = ("G0", "G1", "G2", "G3")
#: where Orca's change ends if no move does: its next object, feature or tower part
_NEXT = ("; printing object", "; CP TOOLCHANGE WIPE", "; CP_TOOLCHANGE_WIPE", "; WIPE_TOWER", ";TYPE:", "; FEATURE:")
#: lines of a change that belong to its place in Orca's file
_ONCE = ("M73", "SET_PRINT_STATS_INFO", "EXCLUDE_OBJECT", "TIMELAPSE", "M486", "M624", "M625")


def moves_after_tool(template: str | None) -> bool:
    """The printer's change G-code moves the nozzle sideways after its tool command (docking written out as G-code): the
    end of a change can't be told from Orca's next move then."""
    t = str(template or "").replace("\\n", "\n")
    tools = [m.end() for m in re.finditer(r"(?m)^\W*T\s*(?:\d|\[|\{|\"\s*\+)", t)]
    return bool(tools) and re.search(r"(?m)^\W*G[0-3]\b[^;\n]*[XY]", t[tools[-1]:]) is not None


def _axes(code: str) -> dict:
    return {k: float(v) for k, v in _AXES.findall(code)}


class ToolChanges:
    IN, OUT = "; non-planar: [own tool change", "; non-planar: own tool change]"  # (taken out by ``settle``)
    LEAVE = "; non-planar: pulled back for the change: "
    WIPE_MM3 = 10.0  # plastic of a wipe on the tower's top
    WIPE_GAP = 0.05  # mm over it
    WIPES = 2  # per tool and tower layer (Orca prints its next one over them)

    def __init__(self, rw):
        self.rw, lines = rw, rw.lines
        self.first = next((i for i, ln in enumerate(lines) if ln.startswith("; printing object")), len(lines))
        self.start_tool = rw._tool_line[self.first] if self.first < len(lines) else 0
        self.blocks: dict = {}  # (from, to) -> (how good a copy, lines)
        self.length: dict[int, float] = {}  # tool -> how far Orca pulls its filament back before it is docked
        self.heats: list = []  # (line, tool, temperature) as Orca sets them
        self.wipes: dict = {}
        self._read()

    # ------------------------------------------------------------------ Orca's file
    def _read(self) -> None:
        rw, lines, tools = self.rw, self.rw.lines, self.rw._tool_line
        debt: dict[int, float] = {}
        early = rw.ann[self.first].layer + 1 if self.first < len(lines) else 0  # (the first two layers')
        for i, raw in enumerate(lines):
            code = raw.split(";", 1)[0].strip()
            if not code:
                continue
            h = _HEAT.match(code)
            if h:
                sv, tv = (re.search(rf"\b{c}\s*(\d+\.?\d*)", h.group(1), re.I) for c in "ST")
                if sv:
                    self.heats.append((i, int(float(tv.group(1))) if tv else tools[i], float(sv.group(1))))
                continue
            if i <= self.first:
                continue
            if code[:2] in _MOVES:
                e = _E.search(code)
                if e:
                    t, v = tools[i], float(e.group(1))
                    debt[t] = max(debt.get(t, 0.0) - v, 0.0)
            elif tools[i] != tools[i - 1]:
                frm, to = tools[i - 1], tools[i]
                self.length[frm] = max(self.length.get(frm, 0.0), debt.get(frm, 0.0))
                b, body = self._block(i, to)
                rank = (rw.ann[i].layer <= early, len(body), -i)
                if (frm, to) not in self.blocks or rank < self.blocks[(frm, to)][0]:
                    self.blocks[(frm, to)] = (rank, body)
                    rw._tower_src[(frm, to)] = rw._tower_section(i, b + 1)

    def _block(self, at: int, to: int) -> tuple[int, list[str]]:
        """Orca's change with its tool command at line ``at``: (its last line, what a copy needs of it)."""
        lines = self.rw.lines
        a = at
        while a - 1 > max(self.first, at - 150):
            s = lines[a - 1].strip()
            if s.startswith(_NEXT) or s[:2] in _MOVES and _E.search(s.split(";", 1)[0]):
                break  # (Orca's retraction, or what it printed last)
            a -= 1
        body, relative, b = [], False, at
        for i in range(a, min(at + 80, len(lines))):
            s = lines[i].strip()
            code = s.split(";", 1)[0].strip()
            head = code.split(None, 1)[0].upper() if code else ""
            w = _axes(code) if head in _MOVES else {}
            if i > at and (s.startswith(_NEXT) or not relative and ("X" in w or "Y" in w)):
                break
            b = i
            if not code or head.startswith(_ONCE):
                continue
            if head in ("G90", "G91"):
                relative = head == "G91"
            if not relative and "Z" in w and ("X" in w or "Y" in w):
                continue  # Orca's spiral lift, around where it was
            h = _HEAT.match(code)
            if h:
                t = re.search(r"\bT\s*(\d+)", h.group(1), re.I)
                if (int(t.group(1)) if t else to if i > at else -1) != to:
                    continue  # the other tool's standby: it is back in a moment
            body.append(code)
        return b, body

    def _copy(self, frm: int, to: int) -> list[str] | None:
        got = self.blocks.get((frm, to)) or min((v for (_f, t), v in self.blocks.items() if t == to),
                                                key=lambda v: v[0], default=None)
        return got[1] if got else None

    def _heat(self, tool: int) -> tuple[float | None, float]:
        """(the temperature Orca has ``tool`` at by now, None: not set yet; the one it prints with)."""
        now, prints = None, 0.0
        for li, t, s in self.heats:
            if t == tool:
                if li < self.rw.li:
                    now = s
                elif prints > 0:
                    break
                if s >= 150:
                    prints = s
        return now, prints

    # ------------------------------------------------------------------ the plugin's changes
    def run(self, out: list[str], group, t: int, tool: int, off, lz: float, z_shift: float, layer: int) -> bool:
        """Print ``group`` with tool ``t`` and go back to ``tool``; False when Orca's file has no change to copy."""
        rw = self.rw
        st, s = rw.st, rw.s
        if self._copy(tool, t) is None or self._copy(t, tool) is None or not st.relative_e or s.firmware_retract:
            return False
        tz = rw._tower_heights(t, tool)
        held = rw.temps.held.get(tool, 0.0)
        was, _prints = self._heat(t)
        out.append(self.IN)
        self._change(out, tool, t, tz[0] if tz else None)
        s.use_tool(t)
        rw._emit(out, rw._shells(group, off, lz, z_shift, layer, back=False, loaded=False), fix=False)
        self._change(out, t, tool, tz[1] if tz else None)
        s.use_tool(tool)
        out.append(self.OUT)
        if was is not None:
            out.append(f"M104 S{was:.0f} T{t} ; non-planar: that tool as Orca had it")
        if held:  # over an overhang: this nozzle as cool as before the change
            rw.temps.held[tool] = 0.0
            out += rw.temps.hold(tool, held)
        rw.bump("filament_changes_added", 2)
        if tz:
            rw.tower_top = max(rw.tower_top, *tz)
            rw.bump("tower_layers_added", 1 if tz[0] == tz[1] else 2)
        out += rw._accelerate(None)
        fan = rw._fan_now or rw._fan
        if fan is not None:
            out.append(fan + " ; non-planar: the fan as before the change")
        return True

    def _change(self, out: list[str], frm: int, to: int, tower_z: float | None) -> None:
        rw = self.rw
        st, s = rw.st, rw.s
        rw.raised._flush()
        top = max(float(np.max(rw.raised.h)) if rw.raised.h is not None else 0.0, st.z)
        high = top + max(s.travel_lift, 2.0)
        if s.printable_height > 0:
            high = max(min(high, s.printable_height), top + 0.2)
        body = self._copy(frm, to)
        out += [f"; non-planar: filament change to T{to}, copied from Orca's, for support in that filament",
                f"{self.LEAVE}{fmt(self.length.get(frm) or s.retract_length, 5)}"]
        lines, relative = [rw._zmove(high, "over everything printed, for the tool change")], False
        for code in body:
            head = code.split(None, 1)[0].upper()
            if head in ("G90", "G91"):
                relative = head == "G91"
            w = _axes(code) if head in _MOVES and not relative else {}
            if "Z" in w and w["Z"] < high:
                code = re.sub(r"(Z\s*)[-+]?\d*\.?\d+", lambda q: q.group(1) + fmt(high), code, count=1)
            lines.append(code)
        now, prints = self._heat(to)
        if prints > 0 and not any(c.upper().startswith("M109") for c in body) and (now is None or now < prints - 5):
            lines.append(f"M109 S{prints:.0f} T{to} ; non-planar: heated for printing")  # (Orca had it parked)
        # the printer has moved the nozzle to its dock and back: the plugin says where it is
        lines += ["G90", rw._zmove(high)]
        rw._emit(out, lines, fix=False)
        rw._accel_lost(lines)
        st.real_z = high
        if not self._on_tower(out, frm, to, tower_z, high):
            rw._emit(out, [f"G1 X{fmt(st.x)} Y{fmt(st.y)} F{fmt(s.travel_speed * 60, 0)}"], fix=False)
        out.append(f"; non-planar: end of filament change to T{to}")

    def _on_tower(self, out: list[str], frm: int, to: int, tower_z: float | None, high: float) -> bool:
        """The tool's first plastic, on the prime tower; False without a tower the head can reach."""
        rw = self.rw
        st, s = rw.st, rw.s
        src = rw._tower_src.get((frm, to)) or next((v for (_f, t), v in rw._tower_src.items() if t == to and v), None)
        if src is None or not s.tower_prime or not math.isfinite(rw.tower_top):
            return False
        sec, z0, box, width = src
        share, h = 1.0, rw._tower_layer()
        if tower_z is None:  # Orca prints there later: a thin wipe only, on the tower's top
            key = (to, round(rw.tower_top, 3))
            z = rw.tower_top + self.WIPE_GAP
            if self.wipes.get(key, 0) >= self.WIPES or not rw._head_clear(box, z):
                return False
            total = sum(float(e.group(1)) for ln in sec for e in [_E.search(ln.split(";", 1)[0])]
                        if e and re.search(r"[XY]", ln.split(";", 1)[0]) and float(e.group(1)) > 0) * s.filament_area
            if total <= 0:
                return False
            self.wipes[key] = self.wipes.get(key, 0) + 1
            share, tower_z, h = min(self.WIPE_MM3 / total, 1.0), z, self.WIPE_GAP
            rw.bump("tower_wipes")
        lines = [f"; non-planar: Orca's prime tower lines for this change, {'a layer over' if share == 1.0 else 'a thin wipe on'}"
                 f" the tower ({fmt(tower_z)})",
                 *(["; FEATURE: Prime tower", f"; LINE_WIDTH: {fmt(width)}", f"; LAYER_HEIGHT: {fmt(h)}"] if s.bbl_tags else
                   [";TYPE:Prime tower", f";WIDTH:{fmt(width)}", f";HEIGHT:{fmt(h)}"])]
        x = y = None
        cur = high
        for ln in sec:
            code = ln.split(";", 1)[0].strip()
            head = code.split(None, 1)[0].upper() if code else ""
            if head not in _MOVES:
                if code and not head.startswith(_ONCE) and head != "M220":
                    lines.append(code)
                continue
            w, e = _axes(code), _E.search(code)
            goal = cur
            if "Z" in w:  # the tower's layer and the hops over it go up with it; a higher lift goes over the print
                goal = w["Z"] - z0 + tower_z if w["Z"] <= z0 + 0.6 else max(w["Z"] - z0 + tower_z, high)
                code = re.sub(r"\s*Z\s*[-+]?\d*\.?\d+", "", code, count=1).strip()
            moves = "X" in w or "Y" in w
            if e and not moves and x is None:
                continue  # Orca's push back: ``settle`` knows how much is due
            if moves:
                if e and float(e.group(1)) > 0 and cur > tower_z + 0.6:
                    lines.append(rw._zmove(tower_z))
                    cur = goal = tower_z
                if e and float(e.group(1)) > 0 and share < 1.0:
                    code = f"{code[:e.start(1)]}{fmt(float(e.group(1)) * share, 5)}{code[e.end(1):]}"
                x, y = w.get("X", x), w.get("Y", y)
            if len(code) > 2:
                lines.append(code)
            if abs(goal - cur) > 1e-6 and x is not None:  # (down only once it is over the tower)
                lines.append(rw._zmove(goal))
                cur = goal
        rw._emit(out, lines, fix=False)
        st.x, st.y, st.real_z = x if x is not None else st.x, y if y is not None else st.y, cur
        return True

    # ------------------------------------------------------------------ each tool's filament
    def settle(self, out: list[str]) -> None:
        """Write the plugin's retractions before its changes, and push a tool's filament back at its next line that
        prints, by as much as it is pulled back more than Orca thinks (or by all of it, in the plugin's own part).
        Orca's own push after a change waits for that line too where the travel before it was left out (it dripped
        wherever the printer had left the tool)."""
        rw = self.rw
        if not rw.st.relative_e or rw.s.firmware_retract:
            return
        res, seen, owed, inside, cur, on, docked = [], {}, {}, False, self.start_tool, False, False
        back = f"F{fmt(rw.s.deretract_speed * 60, 0)}"
        for ln in out:
            if ln == self.IN or ln == self.OUT:
                inside = ln == self.IN
                continue
            if ln.startswith(self.LEAVE):
                want = float(ln[len(self.LEAVE):])
                due = want - seen.get(cur, 0.0) - owed.get(cur, 0.0)
                if due > 1e-4:
                    res.append(f"G1 E-{fmt(due, 5)} F{fmt(rw.s.retract_speed * 60, 0)} ; non-planar: pulled back for the change")
                    owed[cur] = owed.get(cur, 0.0) + due
                continue
            on = on or ln.startswith("; printing object")
            code = ln.split(";", 1)[0].strip()
            if on and code[:2] in _MOVES:
                e = _E.search(code)
                if docked and re.search(r"[XY]", code):
                    docked = False
                if docked and not inside and e and float(e.group(1)) > 0:
                    v = min(float(e.group(1)), seen.get(cur, 0.0))
                    seen[cur], owed[cur] = seen.get(cur, 0.0) - v, owed.get(cur, 0.0) + v
                    continue
                if e:
                    v, was, more = float(e.group(1)), seen.get(cur, 0.0), owed.get(cur, 0.0)
                    xy = re.search(r"[XY]", code)
                    if v > 0 and xy:
                        due = was + more if inside else more
                        if due > 1e-4:
                            res.append(f"G1 E{fmt(due, 5)} {back} ; non-planar: back after the filament change")
                            more -= due
                    elif v < 0 and not xy and not inside and more > 1e-4:  # Orca pulls it back: it is already
                        done = min(-v, more)
                        seen[cur], owed[cur] = was - v, more - done
                        if -v - done > 1e-4:
                            res.append(f"{ln[:e.start(1)]}{fmt(v + done, 5)}{ln[e.end(1):]}")
                        continue
                    if inside:
                        more = max(was + more - v, 0.0) - was
                    else:
                        was = max(was - v, 0.0)
                    seen[cur], owed[cur] = was, more
            elif code[:1] == "T":
                m = rw._TOOL.match(code)
                if m:
                    docked = docked or on and int(m.group(1)) != cur
                    cur = int(m.group(1))
            res.append(ln)
        out[:] = res
