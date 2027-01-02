"""The plugin's windows in Orca's language.

Every text a page shows is marked where it is written:

* in a script: ``_L("Save")``, with values ``_L("{0} of {1} parts", a, b)`` (one plain string, or ``"a" + "b"``);
* in the page itself: an element with ``data-t`` is one text with what is inside it (``<p data-t>Press <b>Space</b></p>``),
  and so is every ``title``, ``aria-label`` and ``placeholder``.

:func:`marks` finds them. :func:`page` puts the translation in their place before Orca gets the page, and ``tools/texts.py``
makes the translators' list from the same marks, so what is on the list is what gets translated. Translations are ``.po``
files beside this one (``es.po``, ``pt_BR.po``), as Orca's own. A text without a translation, or with a broken one
(:func:`trouble`), stays in English.
"""

from __future__ import annotations

import json
import re

from .. import assets

#: a JavaScript string, or several joined with +
_STRING = r'"(?:[^"\\\n]|\\.)*"'
_CALL = re.compile(r"(?<![\w$.])_L\(\s*(" + _STRING + r"(?:\s*\+\s*" + _STRING + r")*)\s*(?=[,)])")
_ELEMENT = re.compile(r"<(\w+)(?:\s[^<>]*)?\sdata-t(?:\s[^<>]*)?>(.*?)</\1>", re.S)
_ATTRIBUTE = re.compile(r'\s(?:title|aria-label|placeholder)="([^"]+)"')
_TAG = re.compile(r"</?\w[^<>]*>")
_SPOT = re.compile(r"\{\d\}")
_UNIT = re.compile(r"\s\([^(){}]{1,12}\)$")


def _joined(strings: str) -> str:
    return "".join(json.loads(s) for s in re.findall(_STRING, strings))


def _flat(text: str) -> str:
    return re.sub(r"\s+", " ", text).strip()


def marks(source: str) -> list[tuple[int, int, str, str]]:
    """The marked texts of a page in their order: (from, to, the English text, "script", "element" or "attribute")."""
    out = [(m.start(1), m.end(1), _joined(m.group(1)), "script") for m in _CALL.finditer(source)]
    at = source.find("<body")
    for m in re.finditer(r"(.*?)(?:<script\b.*?</script>|$)", source[at:] if at >= 0 else "", re.S):  # the page without its scripts
        part, base = m.group(1), at + m.start(1)
        out += [(base + e.start(2), base + e.end(2), _flat(e.group(2)), "element") for e in _ELEMENT.finditer(part)]
        out += [(base + a.start(1), base + a.end(1), _flat(a.group(1)), "attribute") for a in _ATTRIBUTE.finditer(part)]
    return sorted(out)


def translated(source: str, words: dict[str, str]) -> str:
    """The page with each marked text in the other language, where there is one."""
    for start, end, text, kind in reversed(marks(source) if words else []):
        new = words.get(text)
        if not new:
            continue
        if kind == "script":
            new = json.dumps(new, ensure_ascii=False).replace("</", "<\\/")  # ("</script" would end the script)
        elif kind == "attribute":
            new = new.replace('"', "&quot;")
        source = source[:start] + new + source[end:]
    return source


def trouble(text: str, new: str) -> str:
    """What is wrong with a translation ("" when it can be used): it has to keep the values, the tags and the unit."""
    if sorted(_SPOT.findall(text)) != sorted(_SPOT.findall(new)):
        return "the values in { } are not the same"
    if sorted(_TAG.findall(text)) != sorted(_TAG.findall(new)) or text.count("<") != new.count("<"):
        return "the tags in < > are not the same"
    if _UNIT.search(text) and not re.search(r"\s\([^()]+\)$", new):
        return "the unit in ( ) at the end is missing"
    if text[:1].isspace() != new[:1].isspace() or text[-1:].isspace() != new[-1:].isspace():
        return "the space at the start or the end is missing"
    return ""


def parse(po: str) -> dict[str, str]:
    """A ``.po`` file: English text -> translation, without the empty and the unsure (``fuzzy``) ones."""
    out: dict[str, str] = {}
    entry: dict[str, str] = {}
    field, unsure = "", False

    def done():
        if entry.get("msgid") and entry.get("msgstr") and not unsure:
            out[entry["msgid"]] = entry["msgstr"]

    for line in po.splitlines() + [""]:
        line = line.strip().lstrip("\ufeff")
        m = re.match(r'(msgid|msgstr)\s+(".*")$', line)
        if m:
            field = m.group(1)
            if field == "msgid" and "msgid" in entry:  # no empty line between two entries
                done()
                entry, unsure = {}, False
            entry[field] = _said(m.group(2))
        elif line.startswith('"') and field:
            entry[field] += _said(line)
        elif not line or line.startswith("#"):
            if "msgstr" in entry:
                done()
                entry, field, unsure = {}, "", False
            if line.startswith("#,") and "fuzzy" in line:
                unsure = True
    return out


def _said(quoted: str) -> str:
    try:
        return json.loads(quoted)
    except ValueError:  # an escape JSON doesn't know
        return quoted[1:-1].replace('\\"', '"').replace("\\n", "\n").replace("\\\\", "\\")


def files() -> list[str]:
    """The languages there are: ``["es", "pt_BR"]``."""
    return assets.names("lang/", ".po")


def pick(language: str, there: list[str]) -> str:
    """The file for Orca's language ("es_ES" -> "es"; "pt_BR" -> "pt_BR", else "pt", else a "pt_…"), "" for English."""
    code = re.split(r"[.@]", str(language or ""))[0].replace("-", "_")
    short = code.split("_")[0].lower()
    if not short or short == "en":
        return ""
    by = {f.lower(): f for f in there}
    for name in (code.lower(), short):
        if name in by:
            return by[name]
    return next((by[f] for f in sorted(by) if f.split("_")[0] == short), "")


_orca = ""  # Orca's language, as it last told it


def orca_language() -> str:
    """Orca's language, such as "es_ES"; "" when it isn't known.

    Orca answers on its main thread only, and a window of the plugin is opened from another one (a script's ``execute``).
    So what it last said counts there: the plugin asks when Orca adds the preview tab (at the start, and anew after its
    language was changed) and with each page's first message."""
    global _orca
    try:
        import orca

        _orca = str(orca.host.app_info()["language"] or "")
    except Exception:  # not on that thread, or an Orca without it
        pass
    return _orca


_words: dict[str, dict[str, str]] = {}


def words(language: str | None = None) -> dict[str, str]:
    """English text -> translation for a language (Orca's now), only what can be used."""
    name = pick(orca_language() if language is None else language, files())
    if name and name not in _words:
        try:
            _words[name] = {k: v for k, v in parse(assets.read(f"lang/{name}.po")).items() if not trouble(k, v)}
        except Exception:
            _words[name] = {}
    return _words.get(name, {})


def translator() -> str:
    """Who translated what the windows show now: the file's Last-Translator, without an address."""
    name = pick(orca_language(), files()) if words() else ""
    m = re.search(r'"Last-Translator:([^<\\"]*)', assets.read(f"lang/{name}.po")) if name else None
    return m.group(1).strip() if m else ""


def say(text: str) -> str:
    """A text of the plugin itself that a page shows, in Orca's language."""
    return words().get(text, text)


def page(name: str) -> str:
    """A page for Orca, in its language; in English rather than not at all."""
    text = assets.read(name)
    try:
        return translated(text, words())
    except Exception:
        return text
