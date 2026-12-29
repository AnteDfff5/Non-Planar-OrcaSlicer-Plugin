"""Which part were these settings made for?

A part's own settings (``objects``) and its cut planes (``cut_planes``) are stored by object name: the only thing
about a part that lasts when a project is saved and opened again, or a process preset is used another day. By name
alone, a part deleted and imported again got the deleted part's mode, and so did any later part with that file name.

So every entry also says which part it was set for (``_part``): Orca's object id and the Orca session it is from (ids
start over in every session). What Orca 2.5 does with the ids: undo brings a deleted part back with its id, *Reload
from disk* keeps it, a copy gets an id of its own beside the first part, an import always gets a new one. A part of an
opened project has a new id too, but its file is the project (.3mf): there the name decides, as before.

Parts that share a name (R149) get an entry each as soon as one of them has something of its own: "clip #1", "clip #2",
with the name, the number in Orca's object list and the place on the plate in ``_part``. An entry with nothing in it
says that this one follows Global. In an opened project the place tells which is which, else the number. A copy made
later starts with what the parts beside it have, where they agree, else with Global.

An entry of another part is never deleted here: the slice leaves it out, and the windows offer it again."""

from __future__ import annotations

import json
import re
import sys
import threading
import uuid
from contextlib import contextmanager
from typing import NamedTuple

#: in an entry: {"session", "ids"}, with "aside": true once a save has set it aside; or true: any part of that name.
#: For one of several parts of a name also {"of": name, "n": its number, "at": [x, y]}
KEY = "_part"
#: files whose parts carry on where a saved project left off
_PROJECTS = (".3mf", ".amf")
#: a part this close to where an entry says it stood is that part (mm)
_SPOT = 0.05
_LOCK = threading.RLock()


class Part(NamedTuple):
    id: int
    file: str | None  # None where Orca doesn't tell
    at: tuple | None = None  # its first instance's place, as Orca's Move panel shows it


def _memory() -> dict:
    """This Orca session's mark, and what was found out about its parts: whose entry a part without one of its own
    uses (kind, name -> {id: that entry's mark, or None: Global}), and the key each part has in the windows. Kept outside the plugin's
    modules: installing the plugin again loads those anew, and the parts stay the same."""
    m = sys.__dict__.get("_nonplanar_parts")
    if not isinstance(m, dict):
        m = {"session": uuid.uuid4().hex[:12]}
        sys.__dict__["_nonplanar_parts"] = m
    m.setdefault("bound", {})
    m.setdefault("keys", {})
    return m


def here(objects) -> dict:
    """``{name: [Part, ...]}`` of model objects, in Orca's order, each once."""
    out: dict = {}
    seen = set()
    for mo in objects:
        try:
            name, oid = str(mo.name), int(mo.id())
        except Exception:
            continue
        if oid in seen:
            continue
        seen.add(oid)
        file = getattr(mo, "input_file", None)
        try:
            m = mo.instances()[0].matrix()
            at = (round(float(m[0][3]), 2), round(float(m[1][3]), 2))
        except Exception:
            at = None
        out.setdefault(name, []).append(Part(oid, None if file is None else str(file), at))
    return out


# ------------------------------------------------------------------------------------------- the parts in the windows
def titles(parts: dict, places: bool = False) -> dict:
    """``{id: text}``: a part's name, with its number (and place) where several share it."""
    out = {}
    for name, now in parts.items():
        for n, p in enumerate(now, 1):
            at = f" (X {round(p.at[0])}, Y {round(p.at[1])})" if places and p.at else ""
            out[p.id] = f"{name} #{n}{at}" if len(now) > 1 else name
    return out


def page_keys(parts: dict) -> dict:
    """``{key: (name, id)}``: what the settings window calls each part. A part keeps its key while Orca runs, whatever is
    added or deleted beside it: the first one of a name is called by it, the others "name [id]"."""
    out: dict = {}
    with _LOCK:
        held = _memory()["keys"]
        for name, now in parts.items():
            names = {held.get(p.id) for p in now}
            for p in now:
                k, own = held.get(p.id), f"{name} [{p.id}]"
                if k not in (name, own) or k in out:
                    k = own if name in out or name in names else name
                    while k in out or (k != name and k in parts):
                        k += "'"
                held[p.id] = k
                out[k] = (name, p.id)
    return out


def labels(parts: dict) -> dict:
    """``{key: text}`` for the parts whose text isn't their key."""
    text = titles(parts, places=True)
    return {k: text[i] for k, (_name, i) in page_keys(parts).items() if text[i] != k}


def targets(key: str, parts: dict) -> list | None:
    """The parts a window's key is for, ``[(name, id), ...]``; None when no part of that name is in the model, [] when
    the part itself is gone. A bare name nobody has as a key (written by hand) is for all its parts."""
    keys = page_keys(parts)
    if key in keys:
        return [keys[key]]
    if key in parts:  # (one that is gone had it: a change meant for that one is for nobody)
        with _LOCK:
            return [] if key in _memory()["keys"].values() else [(key, p.id) for p in parts[key]]
    m = re.fullmatch(r"(.*) (?:#(\d+)|\[(\d+)\]'*)", key, flags=re.S)
    if m and m[1] in parts:
        now = parts[m[1]]
        if m[2]:
            return [(m[1], now[int(m[2]) - 1].id)] if 0 < int(m[2]) <= len(now) else []
        return [(m[1], p.id) for p in now if p.id == int(m[3])]
    return None


# ------------------------------------------------------------------------------------------------- whose entry is it?
def _rec(entry) -> dict:
    return entry[KEY] if isinstance(entry, dict) and isinstance(entry.get(KEY), dict) else {}


def name_of(key: str, entry) -> str:
    """The name of the part(s) a stored entry is for."""
    return str(_rec(entry).get("of", key))


def _token(entry) -> tuple:
    r = _rec(entry)
    return r.get("session"), r.get("n"), tuple(r.get("ids") or ())


def bare(entry: dict) -> dict:
    """The entry without this module's mark."""
    return {k: v for k, v in entry.items() if k != KEY}


def assign(store: dict, name: str, parts: dict, kind: str = "objects") -> dict:
    """``{part id: the key of its entry in the store, or None}`` for the parts of this name."""
    now = parts.get(name) or []
    out: dict = {p.id: None for p in now}
    mine = {k: e for k, e in store.items() if isinstance(e, dict) and name_of(k, e) == name}
    with _LOCK:
        mem = _memory()
        bound = mem["bound"].setdefault((kind, name), {})
        if not mine:
            for i in out:  # seen, and nothing set: what a part beside it gets later isn't its own
                bound.setdefault(i, None)
            return out
        for p in now:  # set for this very part, or found out before
            for k, e in mine.items():
                if _rec(e).get("session") == mem["session"] and p.id in (_rec(e).get("ids") or ()):
                    out[p.id] = k
            if out[p.id] is None and bound.get(p.id) is not None:
                was = bound[p.id]
                out[p.id] = next((k for k, e in mine.items() if _token(e) == was or (
                    was[0] == _rec(e).get("session") == mem["session"] and set(was[2]) & set(_rec(e).get("ids") or ()))), None)
        _from_project(out, now, mine)
        got = [k for k in out.values() if k is not None]
        plain = any(k is None and i in bound for i, k in out.items())  # one of them follows Global
        if got and not plain and all(bare(mine[k]) == bare(mine[got[0]]) for k in got):  # a copy of one of them
            out.update({i: got[0] for i, k in out.items() if k is None and i not in bound})
        for i, k in out.items():
            if k is None:  # it follows Global, whoever is beside it later
                bound.setdefault(i, None)
            elif i not in (_rec(mine[k]).get("ids") or ()) or _rec(mine[k]).get("session") != mem["session"]:
                bound[i] = _token(mine[k])
    return out


def _from_project(out: dict, now: list, mine: dict) -> None:
    """The parts of an opened project (or that don't say where they are from), whose ids tell nothing."""
    taken = {k for k in out.values() if k is not None}
    free = {k: e for k, e in mine.items() if k not in taken and not _rec(e).get("aside")}
    for k, e in free.items():
        if e.get(KEY) is True:  # any part of that name
            out.update({i: k for i, v in out.items() if v is None})
    each = {k: e for k, e in free.items() if "n" in _rec(e)}
    many = sum(1 for e in mine.values() if "n" in _rec(e) and not _rec(e).get("aside"))
    left = [(n, p) for n, p in enumerate(now, 1)
            if out[p.id] is None and (p.file is None or p.file.lower().endswith(_PROJECTS))]

    def near(p, e):
        at = _rec(e).get("at")
        return bool(at and p.at) and max(abs(at[0] - p.at[0]), abs(at[1] - p.at[1])) <= _SPOT

    for test in (lambda n, p, e: near(p, e),  # where it stood
                 lambda n, p, e: len(now) >= many and _rec(e)["n"] == n):  # moved since: its number, if none is gone
        for n, p in list(left):
            fit = [k for k, e in each.items() if test(n, p, e)]
            if len(fit) == 1:
                out[p.id] = fit[0]
                del each[fit[0]]
                left.remove((n, p))
    whole = [k for k, e in free.items() if "n" not in _rec(e) and e.get(KEY) is not True]
    if not whole and each and all(bare(e) == bare(next(iter(each.values()))) for e in each.values()):
        whole = list(each)  # some are gone, but all of them had the same
    if whole:  # one entry for all parts of the name
        out.update({p.id: whole[-1] for _n, p in left})


# ------------------------------------------------------------------------------------------------------------ storing
@contextmanager
def trial():
    """Settings made in here aren't stored: nothing of it is remembered."""
    with _LOCK:
        mem = _memory()
        kept = {k: dict(v) for k, v in mem["bound"].items()}
    try:
        yield
    finally:
        mem["bound"] = kept


def stamp(entry: dict, name: str, parts: dict) -> dict:
    """The entry, marked as set for the part(s) of this name in the model."""
    now = parts.get(name) or []
    if any(p.file is not None for p in now):
        return {**bare(entry), KEY: {"session": _memory()["session"], "ids": sorted(p.id for p in now)}}
    return entry


def put(store: dict, name: str, pid: int, value: dict | None, parts: dict, kind: str = "objects") -> None:
    """Store what is set for one part (nothing: it follows Global). Parts that share its name keep what they have."""
    got = assign(store, name, parts, kind)
    has = {i: bare(store[k]) if k is not None else {} for i, k in got.items()}
    if pid in has:
        has[pid] = bare(value or {})
        _write(store, name, parts, got, has, kind)


def _write(store: dict, name: str, parts: dict, got: dict, has: dict, kind: str) -> None:
    now, session = parts[name], _memory()["session"]
    ids, bound = {p.id for p in now}, _memory()["bound"].setdefault((kind, name), {})
    was = {i: _token(store[k]) for i, k in got.items() if k is not None}
    for k in {k for k in got.values() if k is not None}:
        if _rec(store[k]).get("session") != session or set(_rec(store[k]).get("ids") or ()) <= ids:
            del store[k]  # (else it is still a deleted part's, whose copy used it: undo needs it)
    _mark_others(store, name, ())
    wrote = {}
    if any(has.values()):
        for k in [k for k, e in store.items() if isinstance(e, dict) and name_of(k, e) == name and "n" in _rec(e)
                  and _rec(e).get("session") != session and _token(e) not in bound.values()]:
            del store[k]  # parts of another day: no undo brings them back
        if len(now) == 1:
            wrote[now[0].id] = store[name] = stamp(has[now[0].id], name, parts)
        for n, p in enumerate(now if len(now) > 1 else (), 1):
            key = f"{name} #{n}"
            while key in store:
                key += "'"
            wrote[p.id] = store[key] = {**has[p.id], KEY: {
                "session": session, "ids": [p.id], "of": name, "n": n, **({"at": list(p.at)} if p.at else {})}}
    with _LOCK:
        for i, t in list(bound.items()):  # a deleted copy goes on with the entry of the one it was copied from
            source = next((j for j, w in was.items() if w == t and j in wrote), None) if t is not None else None
            if source is not None:
                bound[i] = _token(wrote[source])
        bound.update({p.id: None for p in now})  # their own entries say it now


def set_aside(cfg: dict, parts: dict) -> dict:
    """The settings to store: every part's entry as the parts are now, and the entries of earlier parts marked. Opened
    again, a project's parts all look like the ones their settings were made for, and only the mark says otherwise."""
    for kind in ("objects", "cut_planes"):
        store = cfg.get(kind)
        if not isinstance(store, dict):
            continue
        for name, now in parts.items():
            got = assign(store, name, parts, kind)
            if len(now) > 1 and any(got.values()):  # their numbers and places as they are now; a new copy gets its own
                _write(store, name, parts, got, {i: bare(store[k]) if k is not None else {} for i, k in got.items()}, kind)
                got = assign(store, name, parts, kind)
            _mark_others(store, name, got.values())
    return cfg


def _mark_others(store: dict, name: str, ours) -> None:
    """The entries of this name that are of parts no longer here."""
    for k, e in list(store.items()):
        if isinstance(e, dict) and name_of(k, e) == name and k not in ours:
            store[k] = {**e, KEY: {**_rec(e), "aside": True}}


# ----------------------------------------------------------------------------------------------------------- reading
def _earlier(cfg: dict, name: str, pid: int, parts: dict, cuts: dict) -> dict:
    """What earlier parts of this name had and nothing says about this one: ``{"own": {...}, "planes": n, "text":
    "conical, 2 cut planes"}``, or {}."""
    own, n = {}, 0
    for kind, store in (("objects", cfg.get("objects") or {}), ("cut_planes", cuts)):
        got = assign(store, name, parts, kind)
        if got.get(pid) is not None:
            continue
        for k, e in store.items():
            if isinstance(e, dict) and name_of(k, e) == name and k not in got.values() and bare(e):
                if kind == "objects":
                    own = bare(e)
                else:
                    n = len([p for p in e.get("planes") or [] if isinstance(p, dict)]) or n
    if not own and not n:
        return {}
    what = [str(own["mode"]).replace("_", " ")] if own.get("mode") else (["its own settings"] if own else [])
    return {"own": own, "planes": n, "text": ", ".join(what + ([f"{n} cut plane{'s' if n > 1 else ''}"] if n else []))}


def entry_of(store: dict, name: str, pid: int, parts: dict, kind: str = "objects") -> dict:
    """What is set for this part ({}: it follows Global)."""
    k = assign(store, name, parts, kind).get(pid)
    return bare(store[k]) if k is not None else {}


def mine(cfg: dict, name: str, pid: int, parts: dict, planes: dict | None = None) -> tuple[dict, dict]:
    """``(settings, earlier)`` for slicing one part: its own settings and cut planes under its name, and nothing of the
    parts that share the name; what an earlier part had. ``planes``: every saved cut plane entry, when some are not in
    ``cfg`` (the Cut planes tool's own copy)."""
    cuts = dict(cfg.get("cut_planes") or {}) if planes is None else planes
    own = entry_of(cfg.get("objects") or {}, name, pid, parts)
    cut = entry_of(cuts, name, pid, parts, "cut_planes")
    # its planes empty, not gone: the tool's own copy fills in what is missing
    return {**cfg, "objects": {name: own} if own else {}, "cut_planes": {name: cut}}, _earlier(cfg, name, pid, parts, cuts)


def for_page(cfg: dict, parts: dict) -> tuple[dict, dict]:
    """The settings a window shows (by its keys, without marks and private keys), and what earlier parts had."""
    out = {k: v for k, v in cfg.items() if not k.startswith("_")}
    keys, earlier = page_keys(parts), {}
    for kind in ("objects", "cut_planes"):
        store = {k: e for k, e in (cfg.get(kind) or {}).items() if isinstance(e, dict)}
        out[kind] = {k: bare(e) for k, e in store.items() if name_of(k, e) not in parts and bare(e)}  # not on the plate
        for key, (name, pid) in keys.items():
            own = entry_of(store, name, pid, parts, kind)
            if own:
                out[kind][key] = own
    for key, (name, pid) in keys.items():
        e = _earlier(cfg, name, pid, parts, cfg.get("cut_planes") or {})
        if e:
            earlier[key] = e
    return json.loads(json.dumps(out)), earlier
