"""By group: the finished G-code printed one group of parts after the other.

Orca prints layer by layer, all parts in every layer, so three colours cost two or three filament changes a layer.
This pass takes the finished file apart into sections (one part, one layer, one filament) and puts them together
again group by group (groups.py says which part is in which group). Lines that print are kept as Orca, or the plugin
before this pass, wrote them; what lies between the sections (travels, lifts, retractions, filament changes, layer
marks) is written anew:

- groupplan.py works out how far each group can go while the head and the gantry still clear the others. Groups that
  stand far enough apart print from bottom to top in one go; others in steps as tall as the head allows.
- no travel leads over what another group has printed: it goes round, or, where there is no way round, over it with
  room to spare (counted, and said).
- filament changes are Orca's own from the same file, only between groups, with their lifts raised over everything
  printed, along a line across the bed on which nothing stands.
- a group alone has shorter layers: slowed down and cooled as Orca would for those layers.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass, field, replace

import numpy as np

from ..geometry.raster import Grid
from ..grouporder import View, best, told
from ..groupplan import PURGE, Body, Clearance, Router, head_for_groups
from ..groups import Item, blocked, inside, make, pieces, shaking, why
from . import flush, start, vase
from .purge import spot_of
from .scan import LABEL_START, LABEL_STOP, RESUMED, annotate, fmt, move_points, moves_points, parse_words, scan_moves

_TOOL = re.compile(r"^T(\d{1,2})(?:\s+[A-Z][-+]?\d*\.?\d*)*\s*(?:;|$)")
_CUT_BACK = re.compile(r"^M620\.11 .*\bE-([\d.]+)")
_E = re.compile(r"\bE[-+]?\d*\.?\d+")
_MARK_ON = re.compile(r"^(?:; start printing object, unique label id|M624\b|EXCLUDE_OBJECT_START\b|M486 S\d)")
_MARK_OFF = re.compile(r"^(?:; stop printing object, unique label id|M625\b|EXCLUDE_OBJECT_END\b|M486 S-1)")
_UNIQUE = re.compile(r"^; start printing object, unique label id:\s*(\d+)")
_WIPE = ("; WIPE_START", "; WIPE_END", ";WIPE_START", ";WIPE_END")
_TAGS = {"feature": ("; FEATURE:", ";TYPE:"), "width": ("; LINE_WIDTH:", ";WIDTH:"),
         "height": ("; LAYER_HEIGHT:", ";HEIGHT:")}
_LAYER = ("; CHANGE_LAYER", ";LAYER_CHANGE")
#: what a print stops for in the middle: parts printed one after the other would stop for it once each
_PAUSE = re.compile(r"^(?:;\s*(?:PAUSE_PRINT(?:ING)?|COLOR_CHANGE|CUSTOM_GCODE)\b|M600\b|M601\b|M400 U1\b|PAUSE\b)")
_COUNT = ((re.compile(r"^(; layer num/total_layer_count: )\d+/\d+"), "{0}/{1}"),
          (re.compile(r"^(M73 L)\d+"), "{0}"), (re.compile(r"^(M991 S0 P)\d+"), "{2}"),
          (re.compile(r"^(SET_PRINT_STATS_INFO CURRENT_LAYER=)\d+"), "{0}"),
          (re.compile(r"^(SET_PRINT_STATS_INFO TOTAL_LAYER=)\d+ CURRENT_LAYER=\d+"), "{1} CURRENT_LAYER={0}"))
_TOTAL = re.compile(r"^(; total layer number: |; total layers count = |SET_PRINT_STATS_INFO TOTAL_LAYER=)\d+")
_NOT_COPIED = ("TIMELAPSE_TAKE_FRAME", "M73 P", "M73 Q", "; object ids", "; SKIP")
_COOLDOWN = re.compile(r"^M104 S(\d+\.?\d*) T(\d+)\b.*;\s*cooldown")
_HEATS = re.compile(r"^M10[49] (?=.*\bT(\d+))")
RES = 1.0  # mm, the cells of the clearance check
_SPIRAL = 3.0  # mm a spiral lift may swing out of a part's own box


class CannotGroup(Exception):
    """Why this file stays as it is."""


@dataclass
class Section:
    """Printing moves in a row: one part, one layer, one filament."""

    part: tuple | None  # (name, label id, copy); None: a skirt
    labelled: bool
    layer: int
    tool: int
    a: int  # its first and last printing line
    b: int
    ka: int = 0  # the same, as moves
    kb: int = 0
    state: dict = field(default_factory=dict)  # fan, temperature, acceleration... in force at its first line
    tags: dict = field(default_factory=dict)
    tail: list = field(default_factory=list)  # Orca's retraction and wipe after it: line numbers
    item: int = -1


@dataclass
class Block:
    """One of Orca's filament changes."""

    lines: list
    frm: int
    to: int
    pre: float  # retracted before it (mm)
    post: float  # pushed back after it
    push: float  # filament flushed
    first: bool = False  # the filament's first use in the file
    prime: float = 0.0  # filament primed on the prime tower after it
    # one nozzle for all filaments: its lines on the tower before the change (ramming, unloading) and after it (loading,
    # flushing), [(x, y, mm of filament, feed) or a line], the box they fill and their height
    before: list = field(default_factory=list)
    after: list = field(default_factory=list)
    box: tuple | None = None
    z: float = 0.0
    waste: float = 0.0  # filament its own lines push out, not onto the tower (Bambu: out the back)


@dataclass
class Params:
    """What the pass needs to know of the printer and the settings."""

    clearance: dict | None
    travel_feed: object  # tool -> mm/min
    z_feed: object
    retract: object  # tool -> mm
    retract_feed: object
    deretract_feed: object
    lift: float = 0.6
    min_travel: float = 1.0
    relative_e: bool = True
    firmware_retract: bool = False
    rod_height: float = 0.0
    rod_reach: float = 0.0
    radius: float = 0.0
    nozzle_height: float = 0.0
    bed: tuple | None = None  # (x0, y0, x1, y1)
    bambu: bool = False
    by_object: bool = False
    one_nozzle: bool = False  # it unloads and loads its filaments over the prime tower
    layer_height: float = 0.2
    pause: str = ""  # the printer's Pause G-code
    moving: bool = False  # the bed moves under the parts
    cooling: object = None  # vase.VaseParams with the filaments' cooling settings
    any_support: bool = False  # supports print in whatever filament is loaded (Support filament: Default)
    model: object = None  # (name, Orca's id of the instance or "") -> groups.Item.model
    starts: object = None  # (Orca's first filament, those used) -> which of them the start G-code can load instead
    flush: object = None  # (from, to) -> mm3 a change flushes
    change_time: float = 0.0  # seconds
    colours: tuple = ()  # the filaments'
    search: float = 6.0  # seconds to look for the best order, at most
    plastic: object = None  # tool -> (flow ratio / mm2 of the filament, most mm3/s or 0, the nozzle's diameter)
    nozzle: object = None  # tool -> its nozzle (0-based)


def _state_key(code: str) -> str | None:
    """Commands that hold until the next one of their kind, by kind; None: not one of them."""
    head = code.split(None, 1)[0].upper()
    if head in ("M106", "M107"):
        m = re.search(r"\bP(\d+)", code)
        return "fan" if head == "M107" or m is None or m.group(1) in ("0", "1") else f"fan {m.group(1)}"
    if head in ("M104", "M109"):
        m = re.search(r"\bT(\d+)", code)
        return f"heat {m.group(1)}" if m else "heat"
    if head in ("M140", "M190"):
        return "bed"
    if head in ("M204", "M205", "M201", "M203"):
        return head + "".join(sorted(set(re.findall(r"\b([A-Z])[-\d.]", code[4:]))))
    if head == "M900" and re.search(r"\bK", code) or head in ("M572", "SET_PRESSURE_ADVANCE"):
        return "advance"
    if head == "SET_VELOCITY_LIMIT":
        return head + " ".join(sorted(re.findall(r"(\w+)=", code)))
    if head == "M221":
        return head
    return None


def _fan_value(line: str | None) -> float | None:
    if line is None:
        return None
    if line.upper().startswith("M107"):
        return 0.0
    m = re.search(r"\bS(\d+\.?\d*)", line)
    return float(m.group(1)) if m else None


def _heat(line: str | None) -> float | None:
    m = re.search(r"\b[SR](\d+\.?\d*)", line or "")
    return float(m.group(1)) if m else None


class GFile:
    """The finished G-code taken apart."""

    def __init__(self, lines: list, relative_e: bool, bambu: bool):
        self.lines = lines
        self.ann = annotate(lines)
        self.mv = scan_moves(lines, relative_e)
        self.k_of = self.mv.at_line()
        self.feeds = vase._feeds(self.mv)
        self.first_layer = next((i for i, ln in enumerate(lines) if ln.startswith(_LAYER)), None)
        if self.first_layer is None:
            raise CannotGroup("the file has no layer marks")
        self._tools()
        self.spans = self._change_spans(bambu)
        self._skipped()
        self._sections()
        self._states()
        self._tails()
        self._marks()

    def _tools(self) -> None:
        cur, self.tool = 0, []
        for ln in self.lines:
            t = ln.lstrip()
            if t[:1] == "T":
                m = _TOOL.match(t)
                cur = int(m.group(1)) if m else cur
            self.tool.append(cur)

    def _change_spans(self, bambu: bool) -> list:
        """(first line, last line, from, to) of every filament change after the first layer has begun."""
        from .rewrite import GcodeRewriter

        lines = self.lines
        rw = object.__new__(GcodeRewriter)  # its reading of Orca's change G-code, nothing of its state
        out = []
        # (from the first layer on: the first change can come before the first part, after a skirt)
        for a, b, n, _own in rw._change_spans(lines, 600, True, start=self.first_layer) if bambu else ():
            if a > self.first_layer:
                out.append((a, b, self.tool[a - 1], n))
        inside = {i for a, b, _f, _t in out for i in range(a, b + 1)}
        for i in range(self.first_layer + 1, len(lines)):
            if i in inside or lines[i][:1] != "T" or not _TOOL.match(lines[i]) or self.tool[i] == self.tool[i - 1]:
                continue
            a = i
            while a - 1 > self.first_layer and a - 1 not in self.k_of and not lines[a - 1].startswith(
                    (*_WIPE, *_LAYER, "; stop printing object", "; printing object")):
                a -= 1  # what Orca writes for the change before its T command (no moves of its own)
            b = rw._template_end(lines, i + 1) - 1
            out.append((a, b, self.tool[i - 1], self.tool[i]))
        return sorted(out)

    def _skipped(self) -> None:
        """Lines that belong to a layer of the whole plate: timelapse pictures, the printer's own checks."""
        lines, n = self.lines, len(self.lines)
        self.skip = skip = bytearray(n)
        self.at_tower = bytearray(n)  # Orca's prime tower, and its changes there
        self.whole = bytearray(n)  # the changes of a printer with one nozzle, all of each (_whole_block)
        on = False
        for i in range(self.first_layer, n):
            t = lines[i]
            if t.startswith(("; CP TOOLCHANGE START", ";TYPE:Prime tower", "; FEATURE: Prime tower")):
                on = True
            elif on and (t.startswith((*_LAYER, *_TAGS["feature"])) or LABEL_START.match(t)):
                on = False
            self.at_tower[i] = on
        self.in_change = bytearray(n)
        for a, b, _f, _t in self.spans:
            self.in_change[a:b + 1] = b"\1" * (b + 1 - a)
        block, cond, after = False, 0, False
        for i in range(self.first_layer, n):
            t = lines[i].strip()
            if self.in_change[i]:
                after = False
                continue
            if t.startswith("; SKIPPABLE_START"):
                block = True
            if re.match(r"M622 J", t):
                cond += 1
            drop = block or cond > 0 or after and t.startswith(("M624", "M625"))
            after = t.startswith("; object ids of")
            if drop or after:
                skip[i] = 1
            if t.startswith("; SKIPPABLE_END"):
                block = False
            if t.startswith("M623") and cond:
                cond -= 1

    def _sections(self) -> None:
        mv, ann = self.mv, self.ann
        moved = np.hypot(mv.end[:, 0] - mv.start[:, 0], mv.end[:, 1] - mv.start[:, 1]) > 1e-9
        self.prints = (mv.de > 0) & (moved | (mv.arc > 0))
        self.tower: list = []  # the prime tower's lines
        self.sections: list = []
        loose: list = []  # brims Orca writes before the part's own label
        cur = None
        for k in np.nonzero(self.prints & (mv.line > self.first_layer))[0].tolist():
            li = int(mv.line[k])
            if self.skip[li] or self.in_change[li]:
                self.prints[k] = False
                continue
            an = ann[li]
            what = an.feature.lower()
            if "tower" in what:
                self.tower.append(k)
                self.prints[k] = False
                cur = None
                continue
            skirt = an.obj is None and what.startswith(("skirt", "draft"))
            key = (an.obj, skirt, an.layer, self.tool[li])
            if cur is None or cur[0] != key:
                s = Section(an.obj, an.obj is not None, an.layer, self.tool[li], li, li, k, k)
                self.sections.append(s)
                cur = (key, s)
                if an.obj is None and not skirt:
                    loose.append(len(self.sections) - 1)
            cur[1].b, cur[1].kb = li, k
        for n in loose:
            s = self.sections[n]
            after = next((q for q in self.sections[n + 1:] if q.part is not None and q.layer == s.layer), None)
            near = after or next((q for q in reversed(self.sections[:n]) if q.part is not None and q.layer == s.layer), None)
            s.part = near.part if near is not None else None
        if not self.sections:
            raise CannotGroup("nothing is printed in it")

    def _states(self) -> None:
        """What is in force where each section starts."""
        at = {s.a: s for s in self.sections}
        state: dict = {}
        tags: dict = {}
        starts = tuple(p for ps in _TAGS.values() for p in ps)
        for i, ln in enumerate(self.lines):
            s = at.get(i)
            if s is not None:
                s.state, s.tags = dict(state), dict(tags)
            c = ln[:1]
            if c == ";":
                if ln.startswith(starts):
                    for key, ps in _TAGS.items():
                        if ln.startswith(ps):
                            tags[key] = ln
            elif c in ("M", "S") and not self.skip[i]:
                code = ln.split(";", 1)[0].strip()
                key = _state_key(code) if code else None
                if key is not None:
                    state[key] = code

    def _tails(self) -> None:
        """Orca's retraction and wipe after each section (it writes them with the next one)."""
        secs = self.sections
        stops = {a for a, _b, _f, _t in self.spans}
        self.tail_end = 0
        for n, s in enumerate(secs):
            end = secs[n + 1].a if n + 1 < len(secs) else min(s.b + 60, len(self.lines))
            wiping = False  # (a wipe on a bent layer has moves in Z only)
            for i in range(s.b + 1, end):
                if i in stops:
                    break
                if self.skip[i]:
                    continue
                t = self.lines[i]
                k = self.k_of.get(i)
                if k is None:
                    if t.startswith(_WIPE) or re.match(r"G10\s*(?:;|$)", t):
                        s.tail.append(i)
                        wiping = "WIPE_START" in t
                    continue
                st, en = self.mv.start[k], self.mv.end[k]
                if self.mv.de[k] < 0 or wiping and self.mv.de[k] == 0:
                    s.tail.append(i)
                elif self.mv.de[k] > 0 or abs(en - st).max() > 1e-9 or self.mv.arc[k]:
                    break
            if n + 1 == len(secs):
                self.tail_end = max([s.b, *s.tail])

    def _marks(self) -> None:
        """How the file tells the printer which part it is on (to leave one out while printing), per part."""
        self.on, self.off, self.uid = {}, {}, {}
        secs = self.sections
        for n, s in enumerate(secs):
            if not s.labelled or s.part in self.on and s.part in self.off:
                continue
            before = secs[n - 1].b if n else self.first_layer
            on: list = []
            for i in range(before + 1, s.a):
                if self.skip[i]:
                    continue
                if _MARK_OFF.match(self.lines[i]):
                    on = []
                elif _MARK_ON.match(self.lines[i]):
                    on.append(self.lines[i])
                    m = _UNIQUE.match(self.lines[i])
                    if m:
                        self.uid[s.part] = m.group(1)
            self.on.setdefault(s.part, on)
            end = secs[n + 1].a if n + 1 < len(secs) else min(s.b + 60, len(self.lines))
            off = [self.lines[i] for i in range(s.b + 1, end) if not self.skip[i] and _MARK_OFF.match(self.lines[i])]
            if off or not on:
                self.off.setdefault(s.part, off)

    # ---------------------------------------------------------------- pieces
    def level(self, secs: list) -> bool:
        """All of these print at one height, so it doesn't matter which goes first. (A shell or a bent layer goes over
        what the same layer has printed before it.)"""
        z = np.concatenate([self.mv.end[s.ka:s.kb + 1][self.prints[s.ka:s.kb + 1], 2] for s in secs])
        return float(np.ptp(z)) < 0.02

    def header(self, layer: int) -> list:
        """What Orca writes at a layer's start, without its moves and what this pass tells again."""
        if not hasattr(self, "_layer_at"):
            self._layer_at = {self.ann[i].layer: i for i, ln in enumerate(self.lines) if ln.startswith(_LAYER)}
        i0, out = self._layer_at[layer], []
        for i in range(i0, len(self.lines)):
            t = self.lines[i].strip()
            if i > i0 and (LABEL_START.match(t) or self.in_change[i] or t.startswith(_LAYER)
                           or i in self.k_of and self.prints[self.k_of[i]]
                           or not self.at_tower[i] and (t.startswith("; filament end gcode") or _COOLDOWN.match(t))):
                break  # (a change that begins here is told by change(), whole or not at all: R175)
            if self.skip[i] or self.at_tower[i] or not t or i in self.k_of or t.startswith((*_WIPE, *_NOT_COPIED)) or LABEL_STOP.match(t) \
                    or _MARK_ON.match(t) or _MARK_OFF.match(t) or t.startswith(("; FEATURE", ";TYPE", "; LINE_WIDTH", ";WIDTH")):
                continue
            code = t.split(";", 1)[0].strip()
            if code and (_state_key(code) or code.split()[0] in ("G92", "G17", "G10", "G11", "G90", "G91", "M82", "M83")):
                continue  # (its moves are left out: a G91 for them would stay on for the rest of the print)
            out.append(self.lines[i])
        return out

    def items(self) -> list:
        """The parts of the file, and ``self.parts``: their labels in the same order."""
        mv = self.mv
        self.parts = list(dict.fromkeys(s.part for s in self.sections if s.part is not None))
        at = {p: n for n, p in enumerate(self.parts)}
        for s in self.sections:
            s.item = at.get(s.part, -1)
        n = len(self.parts)
        low: list = [None] * n  # the first layer, with its brim: what holds the part on the bed
        lo, hi, used = np.full((n, 3), np.inf), np.full((n, 3), -np.inf), [{} for _ in range(n)]
        plastic = [0.0] * n
        for s in self.sections:
            if s.item < 0:
                continue
            ks = np.arange(s.ka, s.kb + 1)
            ks = ks[self.prints[ks]]
            plastic[s.item] += float(mv.de[ks].sum())
            for k in ks.tolist():  # (its supports count where it has nothing else: they may be in any filament)
                far = 1e-6 if self.ann[int(mv.line[k])].support else 1.0
                used[s.item][s.tool] = used[s.item].get(s.tool, 0.0) + float(mv.de[k]) * far
            if low[s.item] is None or low[s.item][0] == s.layer:
                P = np.concatenate([mv.start[ks, :2], mv.end[ks, :2]]) if len(ks) else np.zeros((0, 2))
                if len(P):
                    a, b = P.min(axis=0), P.max(axis=0)
                    was = low[s.item]
                    low[s.item] = (s.layer, *((a, b) if was is None else (np.minimum(was[1], a), np.maximum(was[2], b))))
            own = [k for k in ks.tolist() if not self.ann[int(mv.line[k])].support
                   and self.ann[int(mv.line[k])].feature.lower() != "brim"]
            if own:
                pts = np.concatenate([mv.start[own], mv.end[own]])
                lo[s.item], hi[s.item] = np.minimum(lo[s.item], pts.min(axis=0)), np.maximum(hi[s.item], pts.max(axis=0))
        out = []
        for n, p in enumerate(self.parts):
            ok = np.isfinite(lo[n]).all()
            a, b = (lo[n], hi[n]) if ok else (np.zeros(3), np.zeros(3))
            out.append(Item(p[0], self.uid.get(p, ""), p[1], float(a[0] + b[0]) / 2, float(a[1] + b[1]) / 2,
                            (float(b[0] - a[0]), float(b[1] - a[1]), float(b[2])),
                            max(used[n], key=used[n].get) if used[n] else 0, plastic[n],
                            tuple(float(v) for v in low[n][2] - low[n][1]) if low[n] else None))
        return out

    def supports_in_own(self, tools: list, plastic) -> int:
        """Supports without a filament of their own print in whatever Orca has loaded as a layer starts, so a part's
        change color from layer to layer. By group they print in the part's filament (``tools``): no change for them.
        Returns how many sections."""
        first: dict = {}
        for s in self.sections:
            first.setdefault(s.layer, s.tool)
        mv, odd, kept = self.mv, {}, set()
        for s in self.sections:
            if s.item < 0 or s.tool == tools[s.item]:
                continue
            ks = np.arange(s.ka, s.kb + 1)
            ks = ks[self.prints[ks]]
            if s.tool != first[s.layer] or plastic(s.tool)[2] != plastic(tools[s.item])[2] \
                    or not all(self.ann[int(mv.line[k])].support for k in ks.tolist()):
                kept.add(s.item)  # painted, a modifier, or supports with a filament (or a nozzle size) chosen for them
            odd.setdefault(s.item, []).append((s, ks))
        n = 0
        self.lines = list(self.lines)  # (the file stays as it is if it can't be grouped after all)
        for item, some in odd.items():
            if item in kept:
                continue
            new = tools[item]
            own = [s for s in self.sections if s.tool == new]
            for s, ks in some:
                like = min(own, key=lambda q: (abs(q.layer - s.layer), q.item != item)) if own else s
                for key in {k for k in (*s.state, *like.state) if k == "advance" or k in ("heat", f"heat {s.tool}", f"heat {new}")}:
                    s.state.pop(key, None)
                    if key in like.state:
                        s.state[key] = like.state[key]
                was, now, most = plastic(s.tool)[0], *plastic(new)[:2]
                if abs(now / was - 1.0) > 1e-4:
                    mv.de[ks] *= now / was
                    for k in ks.tolist():
                        i = int(mv.line[k])
                        self.lines[i] = _E.sub(f"E{fmt(float(mv.de[k]), 5)}", self.lines[i], count=1)  # (absolute E: see Pen.move)
                if most > 0:
                    lens = _lengths(self, ks)
                    top = np.where(mv.de[ks] > 0, most * now * 60.0 * lens / np.maximum(mv.de[ks], 1e-9), np.inf)
                    self.feeds[ks] = np.where(self.feeds[ks] > top, np.floor(top), self.feeds[ks])
                s.tool = new
                n += 1
        return n

    def _change_lines(self, a: int, b: int) -> list:
        """A change's lines to copy: without the plugin's own travel in it, which leads to a place in that layer (R159)."""
        return [t for t in self.lines[a:b + 1] if not t.endswith(RESUMED)]

    def _waste(self, a: int, b: int, back: float) -> float:
        """mm of filament a change's own lines push out, beyond what was pulled back (``back``: before it). Bambu pulls the old
        filament back before it cuts it (M620.11 ... E-18): the first 18 mm of the new one only take its place."""
        out = 0.0
        for i in range(a, b + 1):
            k = self.k_of.get(i)
            if k is None:
                m = _CUT_BACK.match(self.lines[i])
                back += float(m.group(1)) if m else 0.0
            else:
                de = float(self.mv.de[k])
                put = min(back, de)  # (pulled back: below 0)
                back -= put
                out += max(de - put, 0.0)
        return out

    def blocks(self, one_nozzle: bool = False) -> list:
        """Orca's filament changes, each with the retraction before it and the push after it."""
        out = self._blocks(one_nozzle)
        for q, (a, b, _frm, _to) in zip(out, self.spans):
            q.waste = self._waste(a, b, max(q.pre, 0.0))
        return out

    def _blocks(self, one_nozzle: bool) -> list:
        out, used = [], {self.tool[self.first_layer]}
        for a, b, frm, to in self.spans:
            if self.at_tower[a]:
                out.append((self._whole_block if one_nozzle else self._tower_block)(a, b, frm, to, to not in used))
                used |= {frm, to}
                continue
            prev = next((s for s in reversed(self.sections) if s.b < a), None)
            # (all of it since the last line printed: at a layer change Orca goes up between two retractions, R156)
            before = range(max(prev.b + 1 if prev else self.first_layer, *(q + 1 for _a, q, _f, _t in self.spans if q < a), 0), a)
            pre = -sum(float(self.mv.de[self.k_of[i]]) for i in before if i in self.k_of and not self.skip[i])
            post = 0.0
            for i in range(b + 1, min(b + 80, len(self.lines))):
                k = self.k_of.get(i)
                if k is None:
                    continue
                if self.mv.de[k] > 0 and np.allclose(self.mv.start[k][:2], self.mv.end[k][:2]):
                    post += float(self.mv.de[k])
                elif self.mv.de[k] != 0:
                    break
            push = sum(max(float(self.mv.de[self.k_of[i]]), 0.0) for i in range(a, b + 1) if i in self.k_of)
            out.append(Block(self._change_lines(a, b), frm, to, pre, post, push, to not in used))
            used |= {frm, to}
        return out


    def _tower_block(self, a: int, b: int, frm: int, to: int, first: bool) -> Block:
        """A change over the prime tower: what the printer's change G-code does, without Orca's lines on the tower. How
        far the old filament is pulled back before it, the new one pushed after it, and how much is primed then."""
        pre = post = prime = 0.0
        for i in range(a - 1, max(a - 120, 0), -1):
            de = float(self.mv.de[self.k_of[i]]) if i in self.k_of else 0.0
            if de > 0:
                break
            pre -= de
        back = 0.0
        for i in range(b + 1, len(self.lines)):
            t = self.lines[i]
            if t.startswith("; CP TOOLCHANGE END") or not self.at_tower[i]:
                break
            k = self.k_of.get(i)
            if k is None:
                continue
            de = float(self.mv.de[k])
            if np.allclose(self.mv.start[k][:2], self.mv.end[k][:2]):
                if not prime and de > 0:
                    post += de
                else:
                    back -= de  # (a wipe on the way, pushed back after it)
            elif de > 0:
                prime += de
        return Block(self._change_lines(a, b), frm, to, pre, post, prime, first, prime)

    def _whole_block(self, a: int, b: int, frm: int, to: int, first: bool) -> Block:
        """A change of a printer with one nozzle: everything Orca does over the tower for it, to be moved to another
        layer and place."""
        start = next((i for i in range(a, max(a - 400, 0), -1) if self.lines[i].startswith("; CP TOOLCHANGE START")), a)
        end = next((i for i in range(b, min(b + 1200, len(self.lines))) if self.lines[i].startswith("; CP TOOLCHANGE END")), b)
        ends = next((i for i in range(start, a) if self.lines[i].startswith("; filament end gcode")), a)
        spans, box, z, net = ([], []), [], 0.0, 0.0
        self.whole[start:end + 1] = b"\1" * (end + 1 - start)
        for i in [*range(start + 1, ends), *range(b + 1, end)]:
            t, k = self.lines[i], self.k_of.get(i)
            got = spans[i > b]
            if k is None:
                code = t.split(";", 1)[0].strip()
                if code and not code.startswith(("M73", "G92", "M104.1")) or t.startswith(("; Ramming", *_TAGS["width"])):
                    got.append(t)
                continue
            w, de, e = self.mv.words[k], float(self.mv.de[k]), self.mv.end[k].tolist()
            net += de
            if "X" in w or "Y" in w:
                if de > 0 and not any(isinstance(q, tuple) and q[0] is not None for q in got):
                    got.append((*self.mv.start[k][:2].tolist(), 0.0, 0.0))  # where its first line starts
                got.append((e[0], e[1], de, float(self.feeds[k])))
                if de > 0:
                    box += [self.mv.start[k][:2].tolist(), e[:2]]
                    z = max(z, e[2])
            elif "E" in w:
                got.append((None, None, de, float(self.feeds[k])))
            elif "Z" in w:
                got.append(None)  # down onto the tower, at the height it has now
        P = np.array(box or [[0.0, 0.0]])
        lines = [t for i, t in enumerate(self.lines[ends:a], ends) if i not in self.k_of] + self._change_lines(a, b)
        return Block(lines, frm, to, 0.0, 0.0, net, first, net, *spans, (*P.min(axis=0).tolist(), *P.max(axis=0).tolist()) if box else None, z)

    def standby(self) -> dict:
        """The temperature Orca lets each idle nozzle cool to, by tool."""
        out: dict = {}
        for ln in self.lines[self.first_layer:]:
            m = _COOLDOWN.match(ln)
            if m:
                out.setdefault(int(m.group(2)), m.group(1))
        return out


def _like(have: list, frm: int, fresh: bool, bambu: bool) -> Block:
    """Orca's change that suits best here. A tool of its own (not Bambu's one nozzle) is parked pulled back, so its first
    use is pushed less than the later ones; then the same filament before it (the purge goes by that); then the most
    usual retraction and push (the first change of a file can lack one); then the longest purge."""
    if not bambu:
        have = [b for b in have if b.first == fresh] or have
    have = [b for b in have if b.frm == frm] or have
    ends = [(round(b.pre, 2), round(b.post, 2)) for b in have]
    usual = max(ends, key=lambda q: (ends.count(q), q))
    return max((b for b, q in zip(have, ends) if q == usual), key=lambda q: q.push)


class Pen:
    """Writes the new file and knows where the nozzle is in it."""

    def __init__(self, f: GFile, p: Params, router: Router | None):
        self.f, self.p, self.router = f, p, router
        self.out: list = []
        self.x = self.y = self.z = self.e = self.feed = 0.0
        self.abs_xyz, self.rel_e = True, p.relative_e
        self.back = 0.0  # mm of filament pulled back
        self.fw_back = False  # the same, by the printer itself (G10)
        self.state: dict = {}
        self.tags: dict = {}
        self.tool = 0
        self.max_z = 0.0
        self.own: np.ndarray | None = None  # what the group being printed has laid so far
        self.group = -1
        self.lifted = 0
        self.used: set = set()  # filaments that have printed
        self.holds: dict = {}  # nozzle -> the filament in it

    # ----------------------------------------------------------------- lines
    def raw(self, line: str) -> None:
        """A line as it is, read for what it changes."""
        self.out.append(line)
        c = line[:1]
        if c == ";" or c == "":
            for key, ps in _TAGS.items():
                if line.startswith(ps):
                    self.tags[key] = line
            return
        code = line.split(";", 1)[0].strip()
        if not code:
            return
        head = code.split(None, 1)[0].upper()
        if head in ("G0", "G1", "G2", "G3"):
            w = parse_words(code[len(head):])
            x, y, z = ((w.get("X", self.x), w.get("Y", self.y), w.get("Z", self.z)) if self.abs_xyz else
                       (self.x + w.get("X", 0.0), self.y + w.get("Y", 0.0), self.z + w.get("Z", 0.0)))
            if "E" in w:
                self._pushed(w["E"] if self.rel_e else w["E"] - self.e, (x, y) != (self.x, self.y))
            self.feed = w.get("F", self.feed)
            self.x, self.y, self.z = x, y, z
        elif head in ("G90", "G91"):
            self.abs_xyz = head == "G90"
        elif head in ("M82", "M83"):
            self.rel_e = head == "M83"
        elif head == "G92":
            self.e = parse_words(code[3:]).get("E", self.e)
        elif code in ("G10", "G11"):
            self.fw_back = code == "G10"
        elif c == "T":
            m = _TOOL.match(code)
            self.tool = int(m.group(1)) if m else self.tool
        else:
            key = _state_key(code)
            if key is not None:
                self.state[key] = code

    def _pushed(self, de: float, moved: bool) -> None:
        self.e += de
        self.back = 0.0 if de > 0 and moved else max(self.back - de, 0.0)

    def _word(self, de: float) -> str:
        return f"E{fmt(de, 5) if self.rel_e else fmt(self.e + de, 5)}"

    def move(self, k: int, feed: float, less: float = 0.0) -> None:
        """Move ``k`` of the file, at ``feed``, pulled back ``less`` mm less."""
        mv, line = self.f.mv, self.f.lines[int(self.f.mv.line[k])]
        w, de = mv.words[k], float(mv.de[k]) + less
        if "E" in w and (less or not self.rel_e):
            line = _E.sub(self._word(de), line, count=1)
        if "F" in w:
            if feed != w["F"]:
                line = re.sub(r"\bF[-+]?\d*\.?\d+", f"F{fmt(feed)}", line, count=1)
        elif feed != self.feed and feed > 0:
            self.out.append(f"G1 F{fmt(feed)}")
        self.feed = feed
        self.out.append(line)
        x, y, z = mv.end[k].tolist()
        if "E" in w:
            self._pushed(de, (x, y) != (self.x, self.y))
        if de > 0 and z > self.max_z:
            self.max_z = z
        self.x, self.y, self.z = x if "X" in w else self.x, y if "Y" in w else self.y, z if "Z" in w else self.z

    # --------------------------------------------------------------- travels
    def pull(self, upto: float | None = None) -> None:
        """Retract to ``upto`` mm in all (the filament's own retraction)."""
        if self.p.firmware_retract:
            if not self.fw_back:
                self.raw("G10")
            return
        want = self.p.retract(self.tool) if upto is None else upto
        if want - self.back > 0.01:
            self.raw(f"G1 {self._word(self.back - want)} F{fmt(self.p.retract_feed(self.tool), 0)}")

    def push(self) -> None:
        if self.fw_back:
            self.raw("G11")
        if self.back > 1e-4:
            self.raw(f"G1 {self._word(self.back)} F{fmt(self.p.deretract_feed(self.tool), 0)}")
        self.back = 0.0

    def _under(self, pts) -> float:
        """The highest thing printed right under a way: by this group, and by the others where the way starts or ends
        on their parts (off the last part of the group before; beside a neighbour)."""
        top = -math.inf
        for H in (self.own, self.router.others):
            if H is None:
                continue
            for a, b in zip(pts[:-1], pts[1:]):
                i, j = self.router._cells_on(a, b)
                for di, dj in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
                    top = max(top, float(H[np.clip(j + dj, 0, H.shape[0] - 1), np.clip(i + di, 0, H.shape[1] - 1)].max()))
        return top

    def goto(self, to, key=None, down: bool = True) -> None:
        """Travel: retracted, lifted, round what the other groups have printed, down to ``to``."""
        a = (self.x, self.y)
        far = math.hypot(to[0] - a[0], to[1] - a[1])
        if far > 1e-6:
            if far > self.p.min_travel:
                self.pull()
            z = under = max(self.z, to[2] + (self.p.lift if down else 0.0))
            while True:  # (higher up another way can be free, over something else)
                way, zt, _over = self.router.route(a, (to[0], to[1]), under, key)
                under = self._under([a, *way]) + self.p.lift
                if under <= zt + 1e-6:
                    break
            if zt > z + 1e-6:
                self.lifted += 1
            if zt > self.z + 1e-6:
                self.raw(f"G1 Z{fmt(zt)} F{fmt(self.p.z_feed(self.tool), 0)}")
            for x, y in way:
                self.raw(f"G1 X{fmt(x)} Y{fmt(y)} F{fmt(self.p.travel_feed(self.tool), 0)}")
        if down and abs(self.z - to[2]) > 1e-6:
            self.raw(f"G1 Z{fmt(to[2])} F{fmt(self.p.z_feed(self.tool), 0)}")

    # -------------------------------------------------------------- sections
    def sync(self, want: dict) -> None:
        """The fan, temperatures, accelerations... a section was sliced with, where they aren't in force."""
        for key, code in want.items():
            now = self.state.get(key)
            if now == code:
                continue
            if key.startswith("heat ") and key != f"heat {self.tool}":
                continue  # an idle nozzle: change() cools it, and the change that brings it back heats it
            if key.startswith("heat") or key == "bed":
                new, old = _heat(code), _heat(now)
                if new is None or new == old:
                    continue
                up = old is not None and new > old
                head = ("M190" if up else "M140") if key == "bed" else ("M109" if up else "M104")
                code = f"{head}{code[4:]}"
            self.raw(code)

    def section(self, s: Section, speed: dict, fan: tuple | None) -> None:
        """One section, from travelling there to its wipe."""
        f, mv = self.f, self.f.mv
        name = f"{s.part[0]} id:{s.part[1]} copy {s.part[2]}" if s.labelled else ""
        if s.labelled:
            self.raw(f"; printing object {name}")
            for ln in f.on.get(s.part, ()):
                self.out.append(ln)
        start = mv.start[s.ka]
        self.goto(start, key=(self.group, self.last_part, s.part))
        self.push()
        want = dict(s.state)
        if fan is not None and "fan" in want:
            want["fan"] = self._fan(want["fan"], fan)
        self.sync(want)
        for key in ("height", "width", "feature"):
            if key in s.tags and self.tags.get(key) != s.tags[key]:
                self.raw(s.tags[key])
        clear = self._clear_over(s)
        wait: list = []
        for i in range(s.a, s.b + 1):
            if f.skip[i]:
                continue
            k = f.k_of.get(i)
            if k is None:
                t = f.lines[i]
                if t.startswith(("M73 P", "M73 Q", "G92", "M625", "M624", "M104.1")):
                    continue
                m = _HEATS.match(t)
                if m and int(m.group(1)) != s.tool:
                    continue  # another nozzle, heated in time for Orca's next change
                if fan is not None and t[:3] == "M10" and _state_key(t.split(";", 1)[0].strip() or "M10") == "fan":
                    t = self._fan(t, fan)
                wait.append(t)
            elif f.prints[k]:
                if wait:
                    self._between(wait, k, clear)
                    wait = []
                self.move(k, speed.get(k, float(f.feeds[k])))
            elif len(mv.words[k]) > ("F" in mv.words[k]):  # (a lone feed is written with the next move)
                wait.append(k)
        if s.labelled:
            self.raw(f"; stop printing object {name}")
        less = self._shorter([f.k_of[i] for i in s.tail if i in f.k_of])
        for i in s.tail:
            k = f.k_of.get(i)
            if k is None:
                self.raw(f.lines[i])
            elif len(mv.words[k]) > ("F" in mv.words[k]) and not (k in less and less[k] is None):
                self.move(k, float(f.feeds[k]), less.get(k, 0.0))
        for ln in f.off.get(s.part, ()) if s.labelled else ():
            self.out.append(ln)
        self.last_part = s.part

    last_part: tuple | None = None

    def _shorter(self, ks: list) -> dict:
        """What to leave out of a pull-back that Orca made longer for a filament change (10 mm to park on a U1): that change
        may be gone, and change() pulls back the rest itself. {move: mm less, None: all of it}; off the wipe last."""
        mv = self.f.mv
        over = self.back - sum(float(mv.de[k]) for k in ks) - self.p.retract(self.tool)
        out: dict = {}
        if self.p.firmware_retract or over <= 0.01:
            return out
        still = [k for k in ks if np.allclose(mv.start[k][:2], mv.end[k][:2])]
        for k in still + [k for k in ks if k not in still]:
            cut = min(-float(mv.de[k]), over)
            if cut > 1e-6:
                out[k] = None if k in still and cut > -float(mv.de[k]) - 1e-4 and "Z" not in mv.words[k] else cut
                over -= cut
        return out

    def _fan(self, line: str, fan: tuple) -> str:
        """Orca's fan line raised to what this layer needs now that it is shorter."""
        old, new = fan
        v = _fan_value(line)
        if v is None or old is None or v < old - 1e-6 or v >= new:
            return line
        return re.sub(r"\bS\d+\.?\d*", f"S{int(new)}", line, count=1) if "S" in line.upper()[4:] else f"M106 S{int(new)}"

    def _clear_over(self, s: Section) -> bool:
        """No travel inside this section can meet another group: nothing of it in the section's own box."""
        r = self.router
        if r.top == -math.inf:
            return True
        ks = slice(s.ka, s.kb + 1)
        pts = np.concatenate([self.f.mv.start[ks], self.f.mv.end[ks]])
        i0, j0 = r.grid.cell_of(pts[:, 0].min() - _SPIRAL, pts[:, 1].min() - _SPIRAL)
        i1, j1 = r.grid.cell_of(pts[:, 0].max() + _SPIRAL, pts[:, 1].max() + _SPIRAL)
        z = float(self.f.mv.start[s.ka][2])
        box = np.s_[int(j0):int(j1) + 1, int(i0):int(i1) + 1]
        return not (r.over[box].any() or (r.low[box] > z + 1e-6).any())

    def _between(self, wait: list, nxt: int, clear: bool) -> None:
        """What lies between two printing moves of a section: as Orca wrote it, unless it leads over another group."""
        mv, f = self.f.mv, self.f
        if not clear:
            x, y = self.x, self.y
            for w in wait:
                if isinstance(w, int) and mv.de[w] >= 0:
                    e = mv.end[w].tolist()
                    z = min(e[2], float(mv.start[w][2]))
                    way = [(e[0], e[1])] if not mv.arc[w] else move_points(  # (a lift that turns, 2.4 mm across)
                        int(mv.arc[w]), mv.ij[w], (x, y), e, 0.5)[1:].tolist()
                    for q in way:
                        if tuple(q) != (x, y) and not self.router.straight((x, y), tuple(q), z):
                            break
                        x, y = q
                    else:
                        continue
                    break
            else:
                clear = True
        if clear:
            for w in wait:
                self.move(w, float(f.feeds[w])) if isinstance(w, int) else self.raw(w)
            return
        for w in wait:  # Orca's retraction and wipe, then a way of our own
            if not isinstance(w, int):
                if w.strip() not in ("G10", "G11", "G17"):
                    self.raw(w)
            elif mv.de[w] < 0:
                self.move(w, float(f.feeds[w]))
        self.goto(mv.start[nxt], key=None)
        self.push()

    # ------------------------------------------------------ filament changes
    def change(self, to: int, blocks: list, everything: np.ndarray) -> Block | None:
        """Orca's change to filament ``to``: over everything printed, along a free line. None: none in the file."""
        have = [b for b in blocks if b.to == to]
        if not have:
            return None
        b = _like(have, self.tool, to not in self.used, self.p.bambu)
        self.used |= {self.tool, to}
        safe = max(self.max_z, self.z) + 3.0
        self.pull(b.pre if b.pre > 0 else None)
        bed = self.p.bed
        row = self.router.free_row(self.y, everything, *(bed[1] + 1.0, bed[3] - 1.0) if bed else (-math.inf, math.inf))
        self.raw(f"G1 Z{fmt(safe)} F{fmt(self.p.z_feed(self.tool), 0)}")
        if row is not None and abs(row - self.y) > 1e-6:
            self.goto((self._beside(row, bed), row, safe), down=False)
        else:
            self.crossed += row is None
        frm, self.tool = self.tool, to
        b = self._purged(b, frm, to)
        self.out.append(f"; non-planar: by group, filament {frm + 1} to {to + 1}")
        if frm in self.standby:
            self.raw(f"M104 S{self.standby[frm]} T{frm}")
        for ln in b.lines:
            if ln[:2] in ("G0", "G1") and "Z" in ln and self.abs_xyz:
                w = parse_words(ln.split(";", 1)[0][2:])
                if "Z" in w and w["Z"] < safe:
                    ln = re.sub(r"\bZ[-+]?\d*\.?\d+", f"Z{fmt(safe)}", ln, count=1)
            elif b.frm != frm and ln.startswith("M620.11"):  # the old filament, pulled back after the cut
                ln = re.sub(rf"\bI{b.frm}\b", f"I{frm}", ln)
            if not ln.startswith(("M73 P", "M73 Q")):
                self.raw(ln)
        self.absolute()
        self.tool = to
        self.back = b.post
        if self.z < safe - 1e-6:
            self.raw(f"G1 Z{fmt(safe)} F{fmt(self.p.z_feed(to), 0)}")
        return b

    def _purged(self, b: Block, frm: int, to: int) -> Block:
        """R176. Orca's change on a Bambu printer, purging out the back all these two colours need. Orca's own leaves a part of
        it to the prime tower, support or infill (nearly all of it at its usual flush multiplier), or is for another pair of
        colours. A nozzle that still holds this filament needs nothing."""
        n = self.p.nozzle or (lambda _t: 0)
        self.holds.setdefault(n(frm), frm)
        was = self.holds.get(n(to))
        self.holds[n(to)] = to
        if not self.p.bambu or self.p.flush is None or was is None or was == to:
            return b
        lines, extra = flush.more(b.lines, self.p.flush(was, to) / flush.AREA, "all of it here, there is no prime tower after it")
        return replace(b, lines=lines, waste=b.waste + extra)

    standby: dict = {}  # what an idle nozzle cools to, by tool

    def tower(self, spot, upto: int, solid: bool) -> None:
        """The purge spot's next layers: solid ones after a change (the filament primed), or sparse ones to raise it."""
        c = self.p.cooling
        self.out.append(f"; non-planar: by group, {'priming' if solid else 'raising the purge spot'}")
        while spot.done < upto:
            n = spot.done + 1
            path, z, epm = spot.path(n, solid), spot.z(n), spot.epm(n)
            if math.dist((self.x, self.y), path[0]) > math.dist((self.x, self.y), path[-1]):
                path = path[::-1]
            self.goto((*path[0], z), key=None)
            for key, val in (("feature", "Prime tower"), ("width", fmt(spot.width)), ("height", fmt(spot.first if n == 1 else spot.height))):
                line = _TAGS[key][1] + val
                if self.tags.get(key) != line:
                    self.raw(line)
            self.push()
            length = sum(math.dist(p, q) for p, q in zip(path, path[1:]))
            slow, fast = spot.feeds
            if n == 1:
                fast = min(fast, 1800.0)
            elif not solid:
                least = float(c.at("slow_down_layer_time", self.tool, 6.0)) if c is not None else 6.0
                fast = min(fast, max(60.0 * length / min(max(least, 4.0), 8.0), 600.0))  # a layer this small needs its time to set
            if c is not None and n > 1:
                line = vase._fan_line(c, vase._fan(c, self.tool, n, 60.0 * length / fast))
                if (_fan_value(line) or 0.0) > (_fan_value(self.state.get("fan")) or 0.0):
                    self.raw(line)
            gone = 0.0
            for p, q in zip(path, path[1:]):
                d = math.dist(p, q)
                gone += d
                feed = slow if solid and gone < 0.15 * length else fast
                self.raw(f"G1 X{fmt(q[0])} Y{fmt(q[1])} {self._word(d * epm)}" + (f" F{fmt(feed, 0)}" if feed != self.feed else ""))
            spot.done = n
            self.max_z = max(self.max_z, z)
            self.primed += length * epm

    def swap(self, to: int, blocks: list, spot) -> Block | None:
        """A change of a printer with one nozzle, on the purge spot: Orca's own (ramming, unloading, loading, flushing),
        moved onto its next layer; sparse lines where the largest change would reach further."""
        have = [b for b in blocks if b.to == to and b.box]
        if not have:
            return None
        b = _like([q for q in have if q.z > spot.first + 0.5 * spot.height] or have, self.tool, to not in self.used, True)
        if not spot.done:
            self.tower(spot, 1, True)
        n = spot.done + 1
        z, dx, dy = spot.z(n), spot.box[0] - b.box[0], spot.box[3] - b.box[3]
        self.used |= {self.tool, to}

        def put(steps):
            for s in steps:
                if isinstance(s, str):
                    self.raw(s)
                elif s is None:
                    self.raw(f"G1 Z{fmt(z)} F{fmt(self.p.z_feed(self.tool), 0)}")
                else:
                    x, y, de, feed = s
                    words = "" if x is None else f" X{fmt(x + dx)} Y{fmt(y + dy)}"
                    self.raw(f"G1{words}" + (f" {self._word(de)}" if de else "") + (f" F{fmt(feed)}" if feed > 0 else ""))
                    self.primed += de

        def tags(width):
            for key, val in (("feature", "Prime tower"), ("width", fmt(width)), ("height", fmt(spot.height))):
                if self.tags.get(key) != _TAGS[key][1] + val:
                    self.raw(_TAGS[key][1] + val)

        first = next((s for s in b.before if isinstance(s, tuple) and s[0] is not None), None)
        self.goto((first[0] + dx, first[1] + dy, z) if first else (spot.box[0], spot.box[3], z), key=None)
        self.push()
        tags(spot.width)
        put(b.before)
        safe = max(self.max_z, self.z) + 3.0
        self.raw(f"G1 Z{fmt(safe)} F{fmt(self.p.z_feed(self.tool), 0)}")
        self.out.append(f"; non-planar: by group, filament {self.tool + 1} to {to + 1}")
        for ln in b.lines:
            if ln[:2] in ("G0", "G1") and "Z" in ln and self.abs_xyz:
                w = parse_words(ln.split(";", 1)[0][2:])
                if "Z" in w and w["Z"] < safe:
                    ln = re.sub(r"\bZ[-+]?\d*\.?\d+", f"Z{fmt(safe)}", ln, count=1)
            if not ln.startswith(("M73 P", "M73 Q")):
                self.raw(ln)
        self.absolute()
        self.tool = to
        put(b.after)
        self.back = 0.0
        low = b.box[1] + dy
        if low - spot.box[1] > 2.0:
            path = spot.path(n, False, (spot.box[0], spot.box[1], spot.box[2], low - spot.space))
            self.goto((*path[0], z), key=None)
            self.push()
            tags(spot.width)
            for p, q in zip(path, path[1:]):
                self.raw(f"G1 X{fmt(q[0])} Y{fmt(q[1])} {self._word(math.dist(p, q) * spot.epm(n))} F{fmt(spot.feeds[1], 0)}")
                self.primed += math.dist(p, q) * spot.epm(n)
        spot.done = n
        self.max_z = max(self.max_z, z)
        return b

    def absolute(self) -> None:
        """After G-code of the printer's own, of which a copied piece can end before its G90: every move here is absolute (R175)."""
        if not self.abs_xyz:
            self.raw("G90")

    def pause(self, code: list) -> None:
        """As Orca's Add Pause, but above everything printed: the printer drives off to where it parks, and this group may
        be lower than one before it."""
        self.pull()
        up = f"G1 Z{fmt(max(self.max_z, self.z) + 3.0)} F{fmt(self.p.z_feed(self.tool), 0)}"
        self.raw(up)
        self.out.append("; non-planar: by group, this group is finished")
        for ln in ("; PAUSE_PRINTING" if self.p.bambu else ";PAUSE_PRINT", *code):
            self.raw(ln)
        self.absolute()
        self.raw(up)  # (the height again: it may come back lower)

    primed = 0.0  # mm of filament on the purge spot
    crossed = 0  # changes that had to cross the bed over a part (3 mm above it)

    def _beside(self, row: float, bed) -> float:
        """Where along the free line to: straight ahead when nothing is in the way, else what route() finds."""
        return min(max(self.x, bed[0] + 1.0), bed[2] - 1.0) if bed else self.x


def _bodies(f: GFile, groups: list, grid: Grid) -> list:
    """Each piece's cells (groupplan.Body), and its layers as Orca numbers them."""
    of = {k: n for n, g in enumerate(groups) for k in g.parts}
    mv = f.mv
    want = f.prints.copy()
    who = np.full(len(want), -1)
    lay = np.zeros(len(want), dtype=np.int64)
    for s in f.sections:
        who[s.ka:s.kb + 1] = of.get(s.item, -1)
        lay[s.ka:s.kb + 1] = s.layer
    out = []
    for n in range(len(groups)):
        ks = np.nonzero(want & (who == n))[0]
        P, counts = moves_points(mv.arc[ks], mv.ij[ks], mv.start[ks], mv.end[ks], 0.7 * grid.res)
        first = np.cumsum(counts) - counts
        t = (np.arange(len(P)) - np.repeat(first, counts)) / np.repeat(np.maximum(counts - 1, 1), counts)
        z = np.repeat(mv.start[ks, 2], counts) * (1 - t) + np.repeat(mv.end[ks, 2], counts) * t
        i, j = grid.cell_of(P[:, 0], P[:, 1])
        numbers = np.unique(lay[ks])
        layer = np.repeat(np.searchsorted(numbers, lay[ks]), counts)
        zs = np.full(len(numbers), -np.inf)
        np.maximum.at(zs, layer, z)
        body = Body.of(j * grid.nx + i, z, layer, zs.tolist())
        body.numbers = numbers.tolist()
        out.append(body)
    return out


def _lengths(f: GFile, ks: np.ndarray) -> np.ndarray:
    mv = f.mv
    d = np.hypot(mv.end[ks, 0] - mv.start[ks, 0], mv.end[ks, 1] - mv.start[ks, 1])
    for n in np.nonzero(mv.arc[ks])[0].tolist():
        k = int(ks[n])
        P, _c = moves_points(mv.arc[k:k + 1], mv.ij[k:k + 1], mv.start[k:k + 1], mv.end[k:k + 1], 0.5)
        d[n] = float(np.hypot(*np.diff(P, axis=0).T).sum())
    return d


def _cooled(f: GFile, secs: list, p: Params) -> tuple[dict, dict]:
    """({move: slower feed}, {section number: (Orca's fan there, the fan it needs)}) for one group's layer: Orca
    cooled the layer of the whole plate, which took longer."""
    c = p.cooling
    if c is None or not secs:
        return {}, {}
    ks = np.concatenate([np.arange(s.ka, s.kb + 1) for s in secs])
    tools = np.concatenate([np.full(s.kb + 1 - s.ka, s.tool) for s in secs])
    ok = f.prints[ks] & (f.feeds[ks] > 0)
    ks, tools = ks[ok], tools[ok]
    if not len(ks):
        return {}, {}
    lens, feeds = _lengths(f, ks), f.feeds[ks] / 60.0
    tool, layer = secs[0].tool, secs[0].layer
    speed: dict = {}
    if c.at("slow_down_for_layer_cooling", tool, 1):
        can = np.ones(len(ks), dtype=bool)
        if c.at("dont_slow_down_outer_wall", tool, 0):
            can = np.array([f.ann[int(f.mv.line[k])].feature.lower() not in vase._WALL for k in ks.tolist()])
        slow = vase._slow_down(lens, feeds, can, float(c.at("slow_down_layer_time", tool, 6.0)),
                               float(c.at("slow_down_min_speed", tool, 20.0)))
        speed = {int(k): round(float(v) * 60.0, 3) for k, v, w in zip(ks, slow, feeds) if v < w - 1e-6}
        feeds = slow
    time = float((lens / feeds).sum())
    fans = {}
    for n, s in enumerate(secs):
        pct = vase._fan(c, s.tool, layer, time)
        new = _fan_value(vase._fan_line(c, pct)) or 0.0
        fans[n] = (_fan_value(s.state.get("fan")), new) if new > 0 else None
    return speed, fans


def apply(lines: list, cfg: dict, p: Params) -> tuple[list, dict, list]:
    """(the file by group, what was done, notes). The lines as they were, with a note why, where it can't."""
    try:
        return _apply(lines, cfg, p)
    except CannotGroup as why:
        return lines, {}, [f"By group: {why}, so the plate prints layer by layer as Orca sliced it"]


def _pause_code(cfg: dict, p: Params) -> tuple[list, str]:
    """(the lines that stop the printer after a group, why there are none though they were asked for)."""
    if not cfg.get("pause"):
        return [], ""
    code = [ln.strip() for ln in p.pause.replace("\\n", "\n").splitlines() if ln.strip()]
    if not code:
        return [], "the printer has no Pause G-code (Orca: Printer settings, Machine G-code), so there is no pause after a group"
    if any("{" in ln or "[" in ln for ln in code):
        return [], ("the printer's Pause G-code has placeholders, which only Orca can fill in, so there is no pause after a "
                    "group")
    return code, ""


def _apply(lines: list, cfg: dict, p: Params) -> tuple[list, dict, list]:
    if p.by_object:
        raise CannotGroup("Orca's Print sequence is By object (set it to By layer)")
    f = GFile(lines, p.relative_e, p.bambu)
    if any(_PAUSE.match(lines[i]) and not f.in_change[i] for i in range(f.first_layer, f.sections[-1].b)):
        raise CannotGroup("the plate has a pause, a colour change or custom G-code at a layer")
    items = f.items()
    for it in items if p.model else ():
        it.model = p.model(it.name, it.uid)
    if p.any_support and p.plastic is not None:
        f.supports_in_own([it.tool for it in items], p.plastic)
    groups = make(items, {**cfg, "order": []} if cfg.get("best_order") else cfg)
    if len(groups) < 2:
        raise CannotGroup("all parts on the plate are in one group" if len(items) != 1 else "there is only one part on the plate")
    skirts = [s for s in f.sections if s.item < 0]
    low = max((float(f.mv.end[s.kb][2]) for s in skirts), default=0.0)
    if low > 1.5:
        raise CannotGroup("the skirt is a draft shield as tall as the parts")
    parts = pieces(items, groups)
    tools = sorted({s.tool for s in f.sections})
    tower = len(tools) > 1 and bool(f.tower) and not p.bambu  # each change primes on it
    blocks = f.blocks(tower and p.one_nozzle) if len(tools) > 1 else []
    head = head_for_groups(p.clearance, p.rod_height, p.rod_reach, p.radius, p.nozzle_height)
    ks = f.prints
    lo = np.minimum(f.mv.start[ks].min(axis=0), f.mv.end[ks].min(axis=0))[:2]
    hi = np.maximum(f.mv.start[ks].max(axis=0), f.mv.end[ks].max(axis=0))[:2]
    if p.bed:
        lo, hi = np.minimum(lo, p.bed[:2]), np.maximum(hi, p.bed[2:])
    grid = Grid.around(lo[0], lo[1], hi[0], hi[1], RES if max(hi - lo) < 320 else 1.5, pad=55.0)
    of = {k: n for n, g in enumerate(parts) for k in g.parts}
    if tower:
        odd = next((s for s in f.sections if s.item >= 0 and s.tool != parts[of[s.item]].tool), None)
        if odd is not None:
            raise CannotGroup(f"{odd.part[0]} prints in several filaments, and this printer primes each change on the prime "
                              "tower, layer by layer")
    bodies = _bodies(f, parts, grid)
    clear = Clearance(head, grid)
    spot = spot_of(f, blocks, p.layer_height, p.one_nozzle) if tower else None
    first = f.tool[f.first_layer]

    def view() -> View:
        v = View(items, groups, parts, bodies, clear, grid)
        v.first, v.step, v.each, v.colours, v.moving = first, p.layer_height, p.change_time, list(p.colours), p.moving
        v.starts = p.starts(first, tools) if p.starts else v.starts
        v.never = frozenset(tools) - {b.to for b in blocks}
        v.flush = p.flush or v.flush
        v.firsts = bool(cfg.get("first_layers"))
        if spot:
            v.purge = lambda: spot.purge(grid)
        return v

    look = view()
    if cfg.get("best_order"):  # found for this file: the one saved is for the plate as it was in the window then
        found = best(look, p.search)["order"]
        groups = [next(g for g in groups if g.key == k) for k in found]
        of_parts = {tuple(q.parts): b for q, b in zip(parts, bodies)}
        parts = pieces(items, groups)
        bodies = [of_parts[tuple(q.parts)] for q in parts]
        of = {k: n for n, g in enumerate(parts) for k in g.parts}
        look = view()
    main = look.tools
    todo = look.plan()
    if spot and todo.purge_high:
        raise CannotGroup("the parts stand too close to the prime tower to change filament there group by group (move the tower "
                          "or the parts, or turn the tower off)")
    if spot and todo.changes(main, first) >= len(f.spans):
        raise CannotGroup("that makes no fewer filament changes than Orca's order: the groups stand too close together")
    by_layer: dict = {}
    for s in f.sections:
        if s.item >= 0:
            by_layer.setdefault((of[s.item], s.layer), []).append(s)
    total = sum(r.b - r.a for r in todo.runs if r.group != PURGE)
    opening = lines[:f.first_layer]
    one = next(r for r in todo.runs if r.group != PURGE)
    begin = [s.tool for s in by_layer[(one.group, bodies[one.group].numbers[one.a])]]
    if first not in begin and begin[0] in look.starts:
        other = start.load(opening, first, begin[0])
        if other is not None:
            opening, first = other, begin[0]

    router = Router(grid, clear)
    pen = Pen(f, p, router)
    for ln in opening:
        pen.raw(_TOTAL.sub(lambda m: f"{m.group(1)}{total}", ln))
    pen.tool = first
    pen.used = {pen.tool}
    pen.standby = f.standby()
    for t in sorted(set(tools) & set(pen.standby) - {first}):  # heated for a change soon after the start
        pen.raw(f"M104 S{pen.standby[t]} T{t}")
    printed = [-1] * len(parts)
    marks = [(0, -1)]  # (line of the new file, group it belongs to from there on)
    flushed: list = []  # (group, filament, mm on the prime tower, mm its own lines push out) of every change
    changes = 0

    def standing(but: int | None = None) -> np.ndarray:
        """Everything printed so far, without one piece, or without the purge spot (on the way to it)."""
        M = np.full(grid.shape, -np.inf)
        for n, (b, k) in enumerate(zip(bodies, printed)):
            if n != but and k > 0:
                M = np.maximum(M, b.material(grid, k))
        if spot and spot.done and but != PURGE:
            M = np.maximum(M, spot.purge(grid).material(grid, spot.done))
        return M

    def change(to: int, group: int, inside: bool = False) -> None:
        """``inside``: the piece that is printing goes on in another filament."""
        nonlocal changes
        marks.append((len(pen.out), group))
        was = pen.primed
        if not inside:
            router.set(standing(PURGE))  # (the piece that is next stands there too, until its own first line)
        b = pen.swap(to, blocks, spot) if spot and spot.own else pen.change(to, blocks, standing())
        if b is None:
            raise CannotGroup(f"Orca never changes to filament {to + 1} in this file (it starts with it), and the order "
                              "asked for needs that change")
        if spot and not spot.own:
            pen.tower(spot, spot.done + spot.each, True)
        if not inside:
            router.set(others)
        changes += 1
        flushed.append((group, to, pen.primed - was, b.waste))

    count = 0
    stop, no_stop = _pause_code(cfg, p)
    ends = {parts[r.group].group: n for n, r in enumerate(todo.runs) if r.group != PURGE}  # where each group is finished
    pauses = set(ends.values()) - {max(ends.values())} if stop else set()
    waits = False  # a group is finished: the pause goes where Orca writes its own, after the next layer's lines
    for at, r in enumerate(todo.runs):
        if r.group == PURGE:
            router.set(standing(PURGE))
            pen.tower(spot, r.b, False)
            continue
        body, group = bodies[r.group], parts[r.group].group
        others = standing(r.group)
        router.set(others)
        marks.append((len(pen.out), group))
        pen.group = r.group
        pen.own = body.material(grid, r.a)
        own = pen.own.reshape(-1)
        for q in range(r.a, r.b):
            layer = body.numbers[q]
            secs = by_layer[(r.group, layer)]
            if len({s.tool for s in secs}) > 1 and f.level(secs):
                now = pen.tool if any(s.tool == pen.tool for s in secs) else secs[0].tool
                secs = sorted(secs, key=lambda s: s.tool != now)  # the loaded filament first, the rest as Orca has them
            count += 1
            for ln in f.header(layer):
                for pat, new in _COUNT:
                    ln = pat.sub(lambda m, new=new: m.group(1) + new.format(count, total, count - 1), ln)
                pen.raw(ln)
            if waits:
                pen.pause(stop)
                waits = False
            due, skirts = [s for s in skirts if s.layer == layer], [s for s in skirts if s.layer != layer]
            if due and secs[0].tool != pen.tool:
                change(secs[0].tool, group, inside=q > r.a)
            for s in due:  # once, before the first layer printed of that height
                pen.section(s, {}, None)
            n0, n1 = body.first[q], body.first[q + 1]  # (counted before it prints: a bent layer rises beside itself)
            np.maximum.at(own, body.cell[n0:n1], body.z[n0:n1])
            speed, fans = _cooled(f, secs, p)
            for n, s in enumerate(secs):
                if s.tool != pen.tool:
                    change(s.tool, group, inside=q > r.a or n > 0)
                pen.section(s, speed, fans.get(n))
            printed[r.group] = q + 1
        waits = waits or at in pauses
    _finish(pen, f, grid, standing())
    shown = told(look, todo, list(range(len(groups))))
    shown.update(before=len(f.spans), after=changes, first=first if first not in begin and changes else None,
                 mixed=any(s.item >= 0 and s.tool != items[s.item].tool for s in f.sections))
    stats = {"groups": len(groups), "group_runs": len(todo.turns), "changes": changes, "changes_before": len(f.spans),
             "firsts": bool(todo.firsts), "pauses": len(pauses), "no_pause": no_stop, "went_round": router.went_round, "passed_over": router.passed_over + pen.crossed,
             "marks": marks, "numbers": _amounts(f, groups, blocks, flushed, pen.primed), "check": shown, "items": items}
    return pen.out, stats, _notes(items, groups, parts, todo, stats, router, f, spot, p.moving)


def _amounts(f: GFile, groups: list, blocks: list, flushed: list, primed: float) -> dict:
    """mm of filament by filament: each group's parts and what is flushed for its changes, and Orca's own order."""
    of = {k: n for n, g in enumerate(groups) for k in g.parts}
    parts: list = [{} for _ in groups]
    for s in f.sections:
        if s.item >= 0:
            ks = np.arange(s.ka, s.kb + 1)
            got = parts[of[s.item]]
            got[s.tool] = got.get(s.tool, 0.0) + float(f.mv.de[ks[f.prints[ks]]].sum())
    flush: list = [{} for _ in groups]
    for g, tool, there, beside in flushed:
        flush[g][tool] = flush[g].get(tool, 0.0) + there + beside
    before: dict = {}
    for b in blocks:
        there = b.prime if b.before or b.after else 0.0  # one nozzle: less what the change pulled back
        before[b.to] = before.get(b.to, 0.0) + b.waste + there
    for k in f.tower:
        i = int(f.mv.line[k])
        if not f.whole[i]:
            before[f.tool[i]] = before.get(f.tool[i], 0.0) + float(f.mv.de[k])
    raised = max(primed - sum(there for _g, _t, there, _b in flushed), 0.0) if f.tower and primed else 0.0
    return {"parts": parts, "flush": flush, "before": before, "raised": raised,
            "keys": [g.key for g in groups], "names": [g.name for g in groups]}


def _finish(pen: Pen, f: GFile, grid: Grid, everything: np.ndarray) -> None:
    """Up and round the parts to where the printer's end G-code goes, then that as it is."""
    rest, tail = [], {i for i in f.sections[-1].tail}
    last = f.sections[-1]
    lift = True  # Orca's lift off its last part: this file ends on another one
    blocks = [i for i in range(last.b + 1, len(f.lines)) if f.lines[i].startswith(("; SKIPPABLE_END", "; filament end gcode"))]
    shown = next((i for i in reversed(blocks) if "SKIPPABLE" in f.lines[i] and not any(
        "end gcode" in f.lines[j] for j in blocks if j < i)), -1)  # the last layer's picture and checks end here
    # Orca finishes its last layer on the prime tower: none of that, nor of the way there
    done = max([int(f.mv.line[k]) for k in f.tower if f.mv.line[k] > last.b], default=-1)
    while 0 <= done < len(f.lines) - 1 and f.at_tower[done + 1]:
        done += 1
    for i in range(last.b + 1, len(f.lines)):
        t = f.lines[i]
        if i <= shown and f.skip[i]:
            continue
        if i <= done:
            if (_state_key(t.split(";", 1)[0].strip() or ";") or "").startswith("fan"):
                rest.append(t)
            continue
        if i in tail or i < last.b + 60 and (LABEL_STOP.match(t) or _MARK_OFF.match(t)):
            continue
        lift = lift and re.match(r"G17\s*$|G[23] Z[^XY]*$|G1 Z[-\d.]+(?: F[\d.]+)?\s*$", t) is not None
        if lift:
            continue
        rest.append(t)
    pen.pull()
    safe = max(pen.max_z, pen.z) + 1.0
    pen.raw(f"G1 Z{fmt(safe)} F{fmt(pen.p.z_feed(pen.tool), 0)}")
    pen.router.set(everything)
    first = None
    absolute = True
    for t in rest:
        code = t.split(";", 1)[0].strip()
        if code in ("G90", "G91"):
            absolute = code == "G90"
        if code[:3] in ("G0 ", "G1 "):
            w = parse_words(code[2:])
            if "X" in w or "Y" in w:
                first = (w.get("X", pen.x), w.get("Y", pen.y)) if absolute else None
                break
    if first is not None:
        inside = grid.x0 < first[0] < grid.x0 + grid.nx * grid.res and grid.y0 < first[1] < grid.y0 + grid.ny * grid.res
        if inside:
            pen.goto((first[0], first[1], safe), down=False)
    if not pen.rel_e:
        k = last.kb
        orca_e = float(f.mv.words[k].get("E", 0.0)) + sum(float(f.mv.de[f.k_of[i]]) for i in tail if i in f.k_of)
        pen.raw(f"G92 E{fmt(orca_e, 5)}")
    pen.out += rest


def _notes(items, groups, parts, todo, stats, router, f, spot, moving) -> list:
    out = []
    if not todo.whole:
        text = why(groups, todo)
        out.append(f"By group: {text[0].lower()}{text[1:]}")
    text = inside(groups, todo)
    if text:
        out.append(f"By group: {text[0].lower()}{text[1:]}")
    if todo.blocked is not None:
        out.append(f"By group: {blocked(groups, todo)}")
    text = shaking(items, groups, parts, todo) if moving else ""
    if text:
        out.append(f"By group: {text}")
    if stats["no_pause"]:
        out.append(f"By group: {stats['no_pause']}")
    if stats["passed_over"]:
        out.append(f"By group: {stats['passed_over']} travels go over printed parts, above them, because there is no way round")
    if stats["changes"] and stats["changes"] >= stats["changes_before"]:
        out.append("By group: that makes no fewer filament changes than Orca's order: parts print in several filaments, or the "
                   "groups stand too close together")
    if spot is not None and stats["changes"]:
        out.append(f"By group: the prime tower is a small one, {spot.z(spot.done):.3g} mm high, on Orca's spot")
    elif f.tower and stats["changes"]:
        out.append("By group: the prime tower is left out (too few changes to build it), each change purges all it needs out the back. "
                   "Turned off in Orca, its place is free too; turn it on again for prints without By group")
    first = stats["check"]["first"]
    if first is not None:
        out.append(f"By group: Orca starts the print with filament {first + 1}, so there is one more change before the "
                   f"first layer to start with {groups[0].name}")
    return out


def summary(stats: dict) -> str:
    """For the export's message."""
    n, runs = stats["groups"], stats["group_runs"]
    out = f"printed by group: {n} groups" + ("" if runs == n else f" in {runs} steps")
    if stats["firsts"]:
        out += ", all first layers first"
    if stats["pauses"]:
        out += f", {stats['pauses']} pause{'s' if stats['pauses'] != 1 else ''}"
    if stats["changes_before"]:
        out += f", {stats['changes']} filament change{'s' if stats['changes'] != 1 else ''} (Orca's order: {stats['changes_before']})"
    return out
