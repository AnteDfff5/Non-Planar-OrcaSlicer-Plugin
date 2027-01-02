"""The "Non-planar preview" tab in Orca's top bar: the sliced plate as it will print, on every printer.

Orca reads the G-code again after the plugin only on Bambu printers; on the others its own Preview keeps showing the flat
slice, and the plugin works at the export. This tab does the export's work on what it read of the sliced file, in memory,
and draws the result. It never writes a file, so what Orca exports is the same with the tab as without it. It works once
the tab has been opened, on a thread of its own: a slice takes no longer for those who don't look.
"""

from __future__ import annotations

import base64
import math
import os
import re
import threading
import time
import traceback
from types import SimpleNamespace

import numpy as np

import orca

from . import lang, presetstore
from .gcode import PROCESSED_MARKER
from .gcode.scan import _WORD
from .notify import no_bytecode, page_message, trace

Base = getattr(getattr(orca, "pages", None), "PagesPluginCapabilityBase", None)  # None: an Orca without tabs for plugins
#: lines the page draws without getting slow; above it the lines are made simpler
MOST_POINTS = 1_500_000
_TOOL = re.compile(r"T(\d{1,2})(?:\s+[A-Z][-+]?\d*\.?\d*)*\s*(?:;|$)")


def sliced_files() -> list[str]:
    """Where Orca keeps the sliced file (its temp folder, as wxWidgets finds it), to ask for leave to read there."""
    base = next((d for d in map(os.environ.get, ("TMPDIR", "TMP", "TEMP")) if d and os.path.isdir(d)), "" if os.name == "nt" else "/tmp")
    if not base:
        return []
    if os.name != "nt":  # a folder for each user
        base = os.path.join(base, f"orcaslicer_{os.getuid()}")
    return [os.path.join(base, "orcaslicer_model", "*")]


def settings_in(text: str):
    """The settings Orca writes into the file, as ``get(key)``: those the export hands to the plugin."""
    a = text.find("; CONFIG_BLOCK_START")
    b = text.find("; CONFIG_BLOCK_END", a)
    pairs = (ln[2:].partition(" = ") for ln in text[a:b if b > 0 else None].splitlines()[1:] if ln.startswith("; ")) if a >= 0 else ()
    return {k.strip(): v for k, eq, v in pairs if eq}.get


# ------------------------------------------------------------------ the lines
def lines_of(text: str) -> dict:
    """The printed lines: points (n, 3), and for each line of connected points where it starts and what it is
    (line type, filament, width, height), and the first line of every layer. The printer's own lines (its start, purge
    and end G-code) are left out."""
    pts: list = []
    start, kind, tool, wide, high, layers = [], [], [], [], [], []
    kinds: list[str] = []
    x = y = z = e = 0.0
    rel_e = rel = joined = False
    now, t, w, h = -1, 0, 0.42, 0.2
    was = None  # what the open line is

    def go(nx, ny, nz):
        nonlocal joined, was
        what = (now, t, w, h, len(layers))
        if not joined or what != was:
            start.append(len(pts))
            kind.append(now), tool.append(t), wide.append(w), high.append(h)
            pts.append((x, y, z))
            joined, was = True, what
        pts.append((nx, ny, nz))

    for ln in text.split("\n"):
        c = ln[:1]
        if c == "G":
            code = ln[1:3].rstrip(" ;\r")
            if code in ("0", "1", "2", "3"):
                v = {k.upper(): float(q) for k, q in _WORD.findall(ln.partition(";")[0])}
                nx, ny, nz = v.get("X"), v.get("Y"), v.get("Z")
                if rel:
                    nx, ny, nz = x + (nx or 0.0), y + (ny or 0.0), z + (nz or 0.0)
                else:
                    nx, ny, nz = x if nx is None else nx, y if ny is None else ny, z if nz is None else nz
                push = v.get("E", 0.0 if rel_e else e) - (0.0 if rel_e else e)
                if "E" in v and not rel_e:
                    e = v["E"]
                if push > 0 and now >= 0 and layers:
                    if code in "23" and ("I" in v or "J" in v):
                        for q in _arc(x, y, z, nx, ny, nz, v.get("I", 0.0), v.get("J", 0.0), code == "3"):
                            go(*q)
                    elif nx != x or ny != y or nz != z:
                        go(nx, ny, nz)
                elif nx != x or ny != y or nz != z:
                    joined = False
                x, y, z = nx, ny, nz
            elif code == "90":
                rel = False
            elif code == "91":
                rel = True
            elif ln.startswith("G92"):
                for k, q in _WORD.findall(ln[3:].partition(";")[0]):
                    if k in "Ee":
                        e = float(q)
        elif c == ";":
            key, _, value = ln[1:].strip().partition(":")
            if key in ("TYPE", "FEATURE"):
                name = value.strip()
                if name in ("Custom", "Undefined", ""):
                    now = -1
                else:
                    if name not in kinds:
                        kinds.append(name)
                    now = kinds.index(name)
            elif key in ("LAYER_CHANGE", "CHANGE_LAYER"):
                layers.append(len(start))
                joined = False
            elif key in ("WIDTH", "LINE_WIDTH", "HEIGHT", "LAYER_HEIGHT"):
                try:
                    if key.endswith("WIDTH"):
                        w = float(value)
                    else:
                        h = float(value)
                except ValueError:
                    pass
        elif c == "T":
            m = _TOOL.match(ln)
            if m:
                t = int(m.group(1))
        elif c == "M":
            if ln.startswith("M83"):
                rel_e = True
            elif ln.startswith("M82"):
                rel_e = False
    return {"points": np.array(pts, dtype=float).reshape(-1, 3), "start": np.array(start, dtype=np.int64), "kind": np.array(kind, dtype=np.int64),
            "tool": np.array(tool, dtype=np.int64), "width": np.array(wide), "height": np.array(high),
            "layers": np.array(layers, dtype=np.int64), "kinds": kinds}


def _arc(x, y, z, nx, ny, nz, i, j, left: bool, off: float = 0.02):
    """The points of a G2 / G3 move, at most ``off`` from its circle."""
    cx, cy, r = x + i, y + j, math.hypot(i, j)
    a, b = math.atan2(y - cy, x - cx), math.atan2(ny - cy, nx - cx)
    turn = (b - a) % (2 * math.pi) if left else -((a - b) % (2 * math.pi))
    if abs(turn) < 1e-9:  # a whole circle
        turn = 2 * math.pi if left else -2 * math.pi
    n = max(1, math.ceil(abs(turn) / (2 * math.acos(max(0.0, 1 - off / max(r, off))))))
    for k in range(1, n):
        s = k / n
        yield cx + r * math.cos(a + turn * s), cy + r * math.sin(a + turn * s), z + (nz - z) * s
    yield nx, ny, nz


def simpler(ln: dict, off: float = 0.01) -> dict:
    """The same lines with fewer points: those in the middle of a straight stretch go (the plugin cuts long moves up)."""
    P, start = ln["points"], ln["start"]
    for _ in range(8):
        n = len(P)
        if n < 3:
            break
        of = np.zeros(n, dtype=np.int64)
        of[start] = 1
        of = np.cumsum(of) - 1
        place = np.arange(n) - start[of]
        mid = np.zeros(n, dtype=bool)
        mid[1:-1] = (of[:-2] == of[1:-1]) & (of[2:] == of[1:-1]) & (place[1:-1] % 2 == 1)
        at = np.flatnonzero(mid)
        d = P[at + 1] - P[at - 1]
        s = np.clip(np.einsum("ij,ij->i", P[at] - P[at - 1], d) / np.maximum(np.einsum("ij,ij->i", d, d), 1e-12), 0, 1)
        gone = at[np.linalg.norm(P[at - 1] + s[:, None] * d - P[at], axis=1) < off]
        if not len(gone):
            break
        keep = np.ones(n, dtype=bool)
        keep[gone] = False
        start = (np.cumsum(keep) - 1)[start]
        P = P[keep]
    return {**ln, "points": P, "start": start}


def packed(ln: dict) -> dict:
    """The lines as the page reads them: numbers as base64 of little-endian arrays."""
    off = 0.01
    ln = simpler(ln, off)
    while len(ln["points"]) > MOST_POINTS and off < 0.3:
        off *= 2
        ln = simpler(ln, off)
    P, layers = ln["points"], ln["layers"]
    if not len(P):
        return {"count": 0}
    lo, hi = P.min(axis=0), P.max(axis=0)
    mid = np.round((lo + hi) / 2, 2)
    unit = max(0.01, float((hi - lo).max()) / 65000)
    ends = np.append(ln["start"][1:], len(P))
    low, top = np.minimum.reduceat(P[:, 2], ln["start"]), np.maximum.reduceat(P[:, 2], ln["start"])
    some = np.append(layers, len(ends))
    tops = [round(float(top[a:b].max()), 2) if b > a else None for a, b in zip(some[:-1], some[1:])]
    lows = [round(float(low[a:b].min()), 2) if b > a else None for a, b in zip(some[:-1], some[1:])]

    def b64(a, kind):
        return base64.b64encode(np.asarray(a).astype(kind).tobytes()).decode("ascii")

    return {"count": len(P), "mid": mid.tolist(), "unit": unit, "min": lo.tolist(), "max": hi.tolist(),
            "points": b64(np.round((P - mid) / unit), "<i2"), "ends": b64(ends, "<u4"),
            "kind": b64(ln["kind"], "u1"), "tool": b64(ln["tool"], "u1"),
            "width": b64(np.clip(np.round(ln["width"] * 100), 1, 255), "u1"), "height": b64(np.clip(np.round(ln["height"] * 100), 1, 255), "u1"),
            "layers": layers.tolist(), "tops": tops, "lows": lows, "kinds": ln["kinds"]}


# ------------------------------------------------------------------ the picture
def picture(path: str, last: dict | None = None) -> dict:
    """What the page shows of the sliced file at ``path``. ``last``: what the plugin's step said about it, where it has run."""
    from . import adapter

    with open(path, encoding="utf-8", errors="surrogateescape") as fh:
        text = fh.read()
    get = settings_in(text)
    summary, took, notes, why = "", "", [], ""
    if PROCESSED_MARKER in text[:4096]:  # a Bambu printer: Orca had the plugin work on this file already
        last = last or adapter.LAST_GCODE[0] or {}
        summary, took, notes = last.get("summary") or "", last.get("took") or "", last.get("notes") or []
    elif not presetstore.selected_in(get(presetstore.PIPELINE_KEY)):
        why = "Non-planar isn't selected in this process preset, so the plate prints as Orca sliced it. Saving in Non-planar settings selects it."
    elif not adapter.INSTANCES:
        why = "Orca hasn't loaded Non-planar for slicing: this is the plate as Orca sliced it."
    else:
        done = adapter.INSTANCES[-1].rewrite(SimpleNamespace(config_value=get, gcode_path=path), text)
        if isinstance(done, adapter.Export):
            text = done.gcode or text
            summary, took, notes = done.summary, done.took, done.notes
        elif done.status == orca.PluginResult.Skipped:
            why = "Every part on this plate is flat (Off), so it prints as Orca sliced it."
        else:
            why = str(done.message).removeprefix("non-planar: ")
    corners = [q.split("x") for q in str(get("printable_area") or "").split(",") if "x" in q]
    try:
        P = np.array([[float(a), float(b)] for a, b in corners])
        bed = [*P.min(axis=0).tolist(), *P.max(axis=0).tolist()] if len(P) >= 3 else None
    except ValueError:
        bed = None
    m = re.match(r", prints about (.*?) \(", took)
    return {"type": "picture", "lines": packed(lines_of(text)), "bed": bed, "summary": summary.removesuffix(took), "time": m.group(1) if m else "", "notes": notes,
            "why": why, "colours": re.findall(r"#[0-9A-Fa-f]{6}", str(get("filament_colour") or "")),
            "names": [s.strip('" ') for s in str(get("filament_type") or "").split(";")]}


class Preview:
    """The tab's work: which file, and what the page is told. Each plate has a file of its own."""

    KEPT = 6  # pictures: going back to a plate shows its own at once, a big one takes 20 MB

    def __init__(self, post):
        self.post = post
        self.opened = False
        self.turn = 0  # a newer slice makes the work on the one before it useless
        self.thread: threading.Thread | None = None
        self._forget()

    def _forget(self) -> None:
        self.plate = self.slicing = 0  # the plate looked at, the plate being sliced (Orca starts on the first)
        self.files: dict[int, str] = {}  # each plate's sliced file
        self.said: dict[str, dict | None] = {}  # what the plugin's step said about a file (Bambu printers)
        self.shown: dict[str, dict] = {}  # each file's picture

    @property
    def path(self) -> str:
        return self.files.get(self.plate, "")

    def event(self, name: str, ctx) -> None:
        """What Orca is doing, on any of its threads. It is done with a file when the job is complete: on a Bambu printer
        the plugin's own step comes between."""
        ok = str(ctx.code).rpartition(".")[2] == "Ok"
        if name == "SliceStarted":
            self.turn += 1
            self.slicing = self.plate
            self._tell("slicing")
        elif name == "GCodeExportFinished" and ok and ctx.msg:
            self.files[self.slicing] = path = str(ctx.msg)
            self.shown.pop(path, None)
            self.said.pop(path, None)
        elif name == "SlicingJobComplete":
            path = self.files.get(self.slicing, "")
            if ok and path not in self.said:
                from . import adapter

                self.said[path] = adapter.LAST_GCODE[0]
            if self.slicing != self.plate:
                pass  # shown when that plate is picked
            elif path in self.shown:  # an export of the same file, or a slice that was stopped: the picture still holds
                self._tell("old")
            elif ok:
                self.look()
            else:
                self._tell("empty")
        elif name == "PlateSelected":
            self.plate = ctx.index
            self._show()
        elif name == "PlateDeleted":  # the ones after it move up; Orca has picked another by now
            self.files = {k - (k > ctx.index): v for k, v in self.files.items() if k != ctx.index}
            self._show()
        elif name in ("ProjectClosed", "NewProject"):
            self.turn += 1
            self._forget()
            self._tell("empty")

    def page(self, data) -> None:
        data = page_message(data)
        if data is not None and data.get("cmd") == "hello":
            self.opened = True
            self._show()

    def _show(self) -> None:
        """The plate looked at: its picture, or the work on it."""
        if not self.opened:
            return
        if self.path in self.shown:
            self.turn += 1  # nothing else comes over it
            self.post(self.shown[self.path])
        elif self.path:
            self.look()
        else:
            self.turn += 1
            self._tell("empty")

    def _tell(self, state: str, text: str = "") -> None:
        if self.opened:
            self.post({"type": "state", "state": state, "text": text})

    def look(self) -> None:
        if not self.opened or not self.path:
            return
        self.turn += 1
        self._tell("working")
        self.thread = threading.Thread(target=self._work, args=(self.turn, self.path), name="nonplanar-preview", daemon=True)
        self.thread.start()

    def _work(self, turn: int, path: str) -> None:
        t0, said = time.monotonic(), None
        try:
            with no_bytecode():
                got = picture(path, self.said.get(path))
        except FileNotFoundError:  # Orca has cleared it away
            got = None
        except PermissionError:
            got, said = None, "Orca didn't let Non-planar read the sliced file. Allow it in Plugins > Non-planar > Permissions, then slice again."
        except Exception as err:  # never more than an empty tab
            trace("preview: " + traceback.format_exc())
            got, said = None, f"The preview couldn't be made ({type(err).__name__}: {err}). The export isn't affected."
        trace(f"preview: {time.monotonic() - t0:.1f} s")
        if turn != self.turn:  # sliced again meanwhile
            return
        if got is None:
            self._tell("error" if said else "empty", said or "")
            return
        self.shown[path] = got
        for old in list(self.shown)[:-self.KEPT]:
            del self.shown[old]
        self.post(got)


if Base is None:
    NonPlanarPreview = None
else:
    class NonPlanarPreview(Base):
        """Pages capability: a tab in Orca's top bar."""

        def __init__(self):
            super().__init__()
            self.preview = Preview(self._post)

        def get_name(self):
            return "Non-planar preview"

        def get_icon(self):
            lang.orca_language()  # (on Orca's main thread, before any window of the plugin opens)
            return "tab_preview_active"  # Orca's own Preview's

        def get_ui(self):
            return lang.page("ui/preview.html")

        def on_message(self, message):
            self.preview.page(message)

        def on_lifecycle_event(self, event, ctx):
            try:
                self.preview.event(str(event).rpartition(".")[2], ctx)
            except Exception as err:  # Orca is slicing: never in its way
                trace(f"preview: {type(err).__name__}: {err}")

        def _post(self, message: dict) -> None:
            try:
                self.post_message(message)
            except Exception as err:
                trace(f"preview: the page can't be told: {type(err).__name__}: {err}")
