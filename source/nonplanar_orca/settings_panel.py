"""The settings page, docked beside the plate (Space > Non-planar settings).

Saved from the docked panel, the settings go into the process preset
(:mod:`.presetstore`), so Orca knows the slice is out of date and saves them
with the project. The same page is Orca's config dialog for the plugin
(Plugins > Config), which saves the plugin's defaults through
``window.orca.saveConfig``.
"""

from __future__ import annotations

import json
import threading
import traceback

import orca

from . import HOME, IDEAS_FROM
from . import config as cfgmod
from . import cutplanes, heads, lang, ownership, presetstore
from .head import clearance_summary, head_from_clearance
from .notify import LAST_MESSAGES, page_message, trace, without_bytecode


#: settings panels that are open (the Cut planes tool tells them when it saved)
OPEN: list = []


def this_head() -> heads.Head:
    """The print head of the printer Orca has selected."""
    from .groupview import config

    return heads.of_printer(config)


def main_settings() -> dict:
    """The settings the next slice uses, with the print head of the printer in use."""
    return heads.resolve(stored_settings(), this_head())


def stored_settings() -> dict:
    """The settings as they are stored: the process preset's own, else the slicing
    capability's (the plugin's defaults)."""
    from .adapter import INSTANCES

    entry = presetstore.our_entry()
    if entry and isinstance(entry.get("cap_config"), dict):
        try:
            return cfgmod.load(entry["cap_config"])
        except (ValueError, TypeError):
            pass
    for cap in reversed(INSTANCES):
        try:
            return cfgmod.load(cap.get_config())
        except Exception:
            continue
    entry = presetstore.our_entry()  # no slicing capability yet: the preset's own settings
    try:
        return cfgmod.load(entry["cap_config"] if entry and isinstance(entry.get("cap_config"), dict) else None)
    except (ValueError, TypeError):
        return cfgmod.load(None)


def head_summary(clearance) -> dict | None:
    head = head_from_clearance(clearance)
    return clearance_summary(head) if head is not None else None


def page(cfg: dict, preset: str = "", dialog: bool = False) -> str:
    """The page with its data: the settings, the defaults, saved planes per object, the head summary."""
    parts = {} if dialog else plate_parts()
    shown, earlier = ownership.for_page(cfg, parts)
    planes, _ = ownership.for_page({"cut_planes": cutplanes.saved_objects(cfg.get("cut_planes"))}, parts)
    planes = {k: len(v.get("planes") or []) for k, v in planes["cut_planes"].items()}
    head = heads.Head("", dict(cfgmod.DEFAULTS["clearance"])) if dialog else this_head()  # (the dialog's are for any printer)
    names, texts = ([], {}) if dialog else plate_objects()
    if not dialog:
        with_sequence(shown)
    boot = {"config": shown, "earlier": earlier, "defaults": cfgmod.DEFAULTS, "printer": head.for_page(),
            "preset": preset, "dialog": dialog, "planes": planes, "head": head_summary(cfg.get("clearance")),
            "plate": names, "labels": texts, "selected": True if dialog else presetstore.is_selected(),
            "build": _build_label(), "home": HOME, "ideas": "; ".join(IDEAS_FROM), "translator": lang.translator(),
            "messages": list(LAST_MESSAGES)}
    # "</" in the data (an object name, say) would end the page's <script> early
    return lang.page("ui/settings.html").replace("__BOOT__", json.dumps(boot).replace("</", "<\\/"))


def _build_label() -> str:
    from . import BUILD, __version__

    return f"{__version__} · build {BUILD}"


def page_for_dialog(cfg: dict) -> str:
    return page(cfg, dialog=True)


def merged_for_store(saved: dict, current: dict, parts: dict | None = None) -> dict:
    """A whole config from the page (Apply JSON), keeping what the page doesn't
    edit: the cut planes are the Cut planes tool's, always the stored ones, and
    what an earlier part of a name had. ``parts``: the plate (:func:`plate_parts`);
    the objects' own settings are for the parts on it."""
    out = cfgmod.load(saved) if isinstance(saved, dict) else cfgmod.load(None)
    out["cut_planes"] = (current or {}).get("cut_planes") or {}
    parts, given, store = parts or {}, out["objects"], cfgmod.load(current)["objects"]
    ours: dict = {}  # (name, id) -> what the page has for that part
    for key, own in given.items():
        for part in ownership.targets(key, parts) or ():
            ours[part] = own
    for name, now in parts.items():
        for p in now:
            ownership.put(store, name, p.id, ours.get((name, p.id)), parts)
    for key in [k for k in store if ownership.name_of(k, store[k]) not in parts]:  # not on the plate: as the page has them
        own = store.pop(key)
        if key in given:
            store[key] = {**given[key], **({ownership.KEY: own[ownership.KEY]} if ownership.KEY in own else {})}
    for key, own in given.items():
        if key not in store and ownership.targets(key, parts) is None:
            store[key] = own
    out["objects"] = store
    return out


def with_changes(current: dict, changes: dict) -> dict:
    """The stored settings with what the page changed (``{"a.b": value}``) on top:
    the page sends only its changes, so it never undoes what was stored since it
    opened (the Cut planes tool's planes and its Off -> Tilted switch)."""
    out = json.loads(json.dumps(current or {}))
    for path, value in (changes or {}).items():
        ks = [k for k in str(path).split(".") if k]
        if not ks or ks[0] == "cut_planes" or ks[0].startswith("_"):
            continue
        o = out
        for k in ks[:-1]:
            if not isinstance(o.get(k), dict):
                o[k] = {}
            o = o[k]
        o[ks[-1]] = value
    return cfgmod.load(out)


def with_object_changes(current: dict, objects: dict, parts: dict | None = None) -> dict:
    """The stored settings with what the page changed for single objects:
    ``{key: {"changes": {"a.b": value}, "reset": bool}}``, by the window's keys
    (:func:`ownership.page_keys`). Reset drops the object's own settings; the
    print head and the limits stay global. ``parts``: the plate
    (:func:`plate_parts`). A new part of a name starts from Global, not from what
    the earlier one had; parts that share a name have settings each."""
    parts = parts or {}
    out = json.loads(json.dumps(current or {}))
    store = out.get("objects") if isinstance(out.get("objects"), dict) else {}
    out["objects"] = store
    for key, ch in (objects or {}).items():
        if not isinstance(ch, dict):
            continue
        key, reset, changes = str(key), ch.get("reset"), ch.get("changes") or {}
        found = ownership.targets(key, parts)
        if found is None:  # none of that name on the plate: the entry itself
            own = _changed({} if reset or not isinstance(store.get(key), dict) else store[key], changes)
            store.pop(key, None)
            if ownership.bare(own):
                store[key] = own
        for name, pid in found or ():
            own = {} if reset else json.loads(json.dumps(ownership.entry_of(store, name, pid, parts)))
            ownership.put(store, name, pid, _changed(own, changes), parts)
    return cfgmod.load(out)


def _changed(own: dict, changes: dict) -> dict:
    """An object's own settings with ``{"a.b": value}`` on top."""
    for path, value in changes.items():
        ks = [k for k in str(path).split(".") if k]
        if not ks or ks[0] in cfgmod.GLOBAL_ONLY or ks[0].startswith("_"):
            continue
        o = own
        for k in ks[:-1]:
            if not isinstance(o.get(k), dict):
                o[k] = {}
            o = o[k]
        o[ks[-1]] = value
    return own


def plate_objects() -> tuple[list, dict]:
    """``(keys, labels)``: what the window calls the parts of the model, and what it shows for those whose key isn't
    their text (several of one name: "clip #2 (X 85, Y 140)")."""
    parts = plate_parts()
    return list(ownership.page_keys(parts)), ownership.labels(parts)


def with_sequence(shown: dict) -> dict:
    """The page's settings with Orca's own Print sequence, which the By group tab switches too (``by_group.by_object``;
    never stored with the plugin's settings)."""
    if isinstance(shown.get("by_group"), dict):
        shown["by_group"] = {**shown["by_group"], "by_object": presetstore.by_object()}
    return shown


def sequence_asked(data: dict) -> bool | None:
    """What a save message wants of Orca's Print sequence: by object, by layer, or (None) nothing."""
    whole, changes = data.get("config"), data.get("changes")
    if isinstance(whole, dict):
        got = whole["by_group"].get("by_object") if isinstance(whole.get("by_group"), dict) else None
    else:
        got = changes.get("by_group.by_object") if isinstance(changes, dict) else None
    return got if isinstance(got, bool) else None


def with_page(current: dict, data: dict, parts: dict, head: heads.Head | None = None) -> dict:
    """The stored settings with what the page has changed (its save message, or what it would hold now). ``head``: the
    printer's, whose numbers the page has as ``clearance``."""
    whole, objects, head = data.get("config"), data.get("objects"), head or this_head()
    here = heads.resolve(current, head)
    out = merged_for_store(whole, here, parts) if isinstance(whole, dict) else with_changes(here, data.get("changes") or {})
    out = heads.store(out, current, head)
    if isinstance(objects, dict):
        out = with_object_changes(out, objects, parts)
    if isinstance(out.get("by_group"), dict):
        out["by_group"].pop("by_object", None)  # Orca's (with_sequence)
    return ownership.set_aside(out, parts)


def plate_parts() -> dict:
    """The objects on the plate as :mod:`ownership` needs them (UI thread)."""
    try:
        return ownership.here(orca.host.model().objects())
    except Exception:
        return {}


def slice_status() -> dict:
    try:
        from .adapter import slice_status as status

        return status()
    except Exception:
        return {"objects": [], "gcode": None}


def refresh_status() -> None:
    """Send what the last slice did to the open settings windows. They answer with a refresh (``pushed``): the plate
    may have changed since they last looked, and only then is it read on Orca's UI thread."""
    for sp in list(OPEN):
        sp._post({"type": "slice_status", "status": slice_status(), "selected": presetstore.is_selected(), "pushed": True})


def refresh_open_panels() -> None:
    """Send the stored settings to the open settings panels (after the Cut planes tool saved)."""
    for sp in list(OPEN):
        sp.push_config()


def defaults_for_store(current: dict) -> dict:
    """The defaults, keeping the mode, the cut planes, the groups, the parts' own settings and the measured print head
    (the default mode is Off: restoring defaults shouldn't switch the plugin off)."""
    out = cfgmod.load(None)
    for k in ("mode", "cut_planes", "objects", "by_group", "clearance", "heads", "max_tilt", "max_print_height"):
        if k in current:
            out[k] = current[k]
    return out


class SettingsPanel(orca.script.ScriptPluginCapabilityBase):
    """Script capability: the settings, docked beside the plate."""

    def __init__(self):
        super().__init__()
        self._panel = None
        self.store_thread = None
        self._plate = None  # groupview.Plate, as last read
        self._look = None  # (what it was made for, groupview.Look) of the last head check
        self._looking = threading.Lock()  # one question about the plate at a time
        self._drawing = threading.Lock()  # (the 3D view doesn't wait for the head check)
        self.check_thread = None

    def get_name(self):
        return "Non-planar settings"

    def get_default_config(self):
        return {}

    @without_bytecode
    def execute(self):
        try:
            if self._panel is not None and self._panel.is_open():
                self._panel.show()
                self.push_config()  # it may have been changed meanwhile (the Cut planes tool, another preset)
                return orca.ExecutionResult.success()
        except Exception:
            self._panel = None
        self._panel = orca.host.ui.create_dock_panel(page(main_settings(), presetstore.preset_name()),
                                                     title="Non-planar settings", width=470, height=820,
                                                     on_message=self._on_message, on_close=self._on_close, dock="right")
        if self not in OPEN:
            OPEN.append(self)
        return orca.ExecutionResult.success()

    def push_config(self):
        self._post({**self._for_page(stored_settings(), plate_parts(), this_head()), "preset": presetstore.preset_name()})
        self._post({"type": "pipeline", "selected": presetstore.is_selected()})

    @staticmethod
    def _for_page(cfg: dict, parts: dict, head: heads.Head) -> dict:
        """Stored settings as the page has them: this printer's head, the parts on the plate."""
        shown, earlier = ownership.for_page(heads.resolve(cfg, head), parts)
        return {"type": "config", "config": with_sequence(shown), "earlier": earlier, "printer": head.for_page()}

    def _post_plate(self):
        names, texts = plate_objects()
        self._post({"type": "plate_objects", "names": names, "labels": texts})

    @without_bytecode
    def _on_message(self, data):
        from . import groupview

        data = page_message(data)
        if data is None:
            return
        cmd = data.get("cmd")
        if cmd == "hello":
            lang.orca_language()  # (for the next window, should the preview tab not have been added)
            self._post({"type": "messages", "messages": list(LAST_MESSAGES)})
            self._post_plate()
            self._post({"type": "pipeline", "selected": presetstore.is_selected()})
            self._post({"type": "slice_status", "status": slice_status()})
        elif cmd == "refresh":
            self.push_config()
            self._post_plate()
            self._post({"type": "pipeline", "selected": presetstore.is_selected()})
            self._post({"type": "slice_status", "status": slice_status()})
        elif cmd == "select":
            def done_select(ok, msg):
                self._post({"type": "pipeline", "selected": bool(presetstore.is_selected()), "ok": ok, "message": msg})

            self.store_thread = presetstore.write_async(presetstore.select, done_select)
        elif cmd == "tool_page":  # the Cut planes tab: the tool's own page, run inside this panel
            self._post({"type": "tool_page", "html": lang.page("ui/cutplanes.html")})
        elif cmd == "tool":
            tool = cutplanes._TOOL

            def to_tab(reply):
                self._post({"type": "tool", "msg": reply})

            if tool is None:
                to_tab({"type": "error", "message": "The Cut planes tool isn't loaded: run it once from Space > Cut planes."})
                return
            tool.handle(data.get("msg"), to_tab)
        elif cmd == "groups":  # the By group tab: the plate, its groups, then what the head makes of them
            self._groups(data)
        elif cmd == "groups_place":
            self._groups_place(data)
        elif cmd == "groups_shapes":  # the parts' meshes for the tab's 3D view, those the page doesn't have yet
            plate = self._plate
            if plate is not None:
                self._ask_plate(lambda: groupview.shapes(plate, data.get("names") or []),
                                lambda got: self._post({"type": "groups_shapes", "shapes": got}), "The parts can't be drawn ({}).", self._drawing)
        elif cmd == "head":
            self._post({"type": "head", "summary": head_summary(data.get("clearance"))})
        elif cmd == "save" and any(isinstance(data.get(k), dict) for k in ("config", "changes", "objects")):
            # now, on Orca's UI thread: the settings are for the parts on the plate and the printer as the user saves
            parts, head = plate_parts(), this_head()

            def apply(cur):
                return with_page(cur, data, parts, head)

            try:  # refuse bad values before anything is written
                with ownership.trial():
                    apply(stored_settings())
            except (ValueError, TypeError) as exc:
                self._post({"type": "stored", "ok": False, "message": str(exc)})
                return
            result = {}

            def change(cur):
                result["config"] = apply(cur)
                return result["config"]

            def done(ok, msg):
                now = self._for_page(result["config"], parts, head) if ok and result.get("config") else {"config": None, "earlier": {}}
                self._post({**now, "type": "stored", "ok": ok, "message": msg, "selected": presetstore.is_selected()})

            base, by_object = stored_settings(), sequence_asked(data)

            def store():
                set_, said = presetstore.print_by_object(by_object) if by_object is not None else (True, "")
                if not set_ and isinstance(data.get("changes"), dict):
                    data["changes"].pop("by_group.on", None)  # (By object switches Print by group off)
                ok, msg = presetstore.update(change, base)
                return ok, msg + ("; " + said if ok and said else "")

            self.store_thread = presetstore.write_async(store, done)
        elif cmd == "defaults":
            kept, parts, head, base = {}, plate_parts(), this_head(), stored_settings()

            def reset(cur):
                kept["config"] = defaults_for_store(cur)
                return kept["config"]

            def done(ok, msg):
                self._done(ok, msg)
                if ok and "config" in kept:
                    self._post(self._for_page(kept["config"], parts, head))

            self.store_thread = presetstore.write_async(lambda: presetstore.update(reset, base), done)

    def _groups(self, data: dict):
        from . import grouporder, groupview
        from . import groups as grouping

        seq = data.get("seq")
        try:
            if data.get("read") == "changed":  # (the pointer is back from Orca's plate)
                if self._plate is not None and self._plate.stamp == groupview.stamp():
                    return
                self._plate = None
            if data.get("read") or self._plate is None:
                self._plate = groupview.read_plate()
            plate = self._plate
            want = grouping.settings_of({"by_group": data.get("by_group")})
            made = grouping.make(plate.items, want)
            cfg = self._settle(plate, data.get("page"))
            was = groupview.as_sliced(plate, made, {**cfg, "by_group": data.get("by_group")}) if cfg and len(made) > 1 else None
            self._post({"type": "groups", "seq": seq, "plate": groupview.picture(plate, made)})
        except Exception as err:
            trace("by group tab: " + traceback.format_exc())
            self._post({"type": "groups", "seq": seq, "plate": {"bed": [0, 0, 1, 1], "colours": [], "filaments": [], "elsewhere": 0,
                                                                "parts": [], "groups": []}})
            self._post({"type": "groups_check", "seq": seq, "check": {"error": f"The plate can't be read ({type(err).__name__}: {err})."}})
            return
        self._asked = seq

        def look():
            if self._asked != seq:
                return None  # (asked again meanwhile)
            if len(made) < 2 or data.get("by_object"):  # (one group; or Orca prints object by object: nothing to look for)
                return {"check": {"steps": len(made), "text": "", "ok": True}}
            if was is not None:  # sliced as it stands here: what the file does
                return {"best": {"order": was[0], "same": was[0] == [g.key for g in made], "text": ""} if want["best_order"] else None, "check": was[1]}
            view = self._look_at(plate, want, data)
            order, out = view.order([g.key for g in made]), {}
            if want["best_order"]:
                out["best"] = grouporder.best(view, now=order, stop=lambda: self._asked != seq)
                order = view.order(out["best"]["order"])
            return {**out, "check": groupview.check(plate, view.groups, None, view, order)}

        def tell(got):
            if self._asked == seq:
                self._post({"type": "groups_check", "seq": seq, **(got if "check" in got else {"check": got})})

        self._ask_plate(look, tell, "The head check failed ({}); the export checks again.")

    def _settle(self, plate, page):
        """The parts' layers for the head check, by the settings the window has now, saved or not (Orca's UI thread)."""
        from . import groupview

        parts = plate_parts()
        with ownership.trial():
            try:
                cfg = heads.resolve(with_page(stored_settings(), page if isinstance(page, dict) else {}, parts), this_head())
            except (ValueError, TypeError):  # (Save says what is wrong with it)
                cfg = main_settings()
            groupview.settle(plate, cfg)
        return cfg

    def _look_at(self, plate, want, data):
        """The head check's view of the plate's groups, whatever their order, kept for the next question about them."""
        from . import groups as grouping
        from . import groupview

        made = grouping.make(plate.items, {**want, "order": []})
        key = (id(plate), json.dumps([[g.key, g.name, g.parts] for g in made]), json.dumps(data.get("clearance"), sort_keys=True),
               [b and b[0] for b in plate.bent])
        if self._look is None or self._look[0] != key:
            self._look = (key, groupview.Look(plate, made, data.get("clearance")))
        self._look[1].firsts = want["first_layers"]
        return self._look[1]

    def _ask_plate(self, ask, tell, sorry: str, line=None):
        """Runs ``ask`` beside Orca's window, one at a time, and ``tell``s the page."""
        def run():
            with line or self._looking:
                try:
                    got = ask()
                except Exception as err:
                    trace("by group: " + traceback.format_exc())
                    got = {"error": sorry.format(f"{type(err).__name__}: {err}")}
            if got is not None:
                tell(got)

        self.check_thread = threading.Thread(target=run, daemon=True)
        self.check_thread.start()

    def _groups_place(self, data: dict):
        """Where to put the parts, for the groups as the page has them now."""
        from . import groupplace
        from . import groups as grouping

        seq, plate, want = data.get("seq"), self._plate, grouping.settings_of({"by_group": data.get("by_group")})

        def look():  # (an answer whatever happens: the page's button waits for it)
            made = grouping.make(plate.items, want) if plate is not None else []
            if len(made) < 2:
                return {"error": "The plate was read again meanwhile. Press it once more"}
            view = self._look_at(plate, want, data)
            return groupplace.place(view, now=view.order([g.key for g in made]))

        self._ask_plate(look, lambda got: self._post({"type": "groups_place", "seq": seq, "found": got}), "The search failed ({}).")

    def _post(self, data):
        if self._panel is not None:
            try:
                self._panel.post(data)
            except Exception:
                pass

    def _done(self, ok: bool, msg: str):
        self._post({"type": "stored", "ok": ok, "message": msg})

    def _on_close(self, *args):
        self._panel = None
        if self in OPEN:
            OPEN.remove(self)
