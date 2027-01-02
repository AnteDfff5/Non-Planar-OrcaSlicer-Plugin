"""UI files (HTML, JS, CSS) and translations (PO) under ``nonplanar_orca/``.

From a source checkout they are read from disk; the single-file build puts
them in :data:`EMBEDDED` (see ``build_plugin.py``).
"""

from __future__ import annotations

import os
import re

#: "ui/settings.html" -> text, filled by the single-file build
EMBEDDED: dict[str, str] = {}

_BASE = os.path.dirname(os.path.abspath(__file__))


def names(start: str, end: str) -> list[str]:
    """The assets ``start`` + name + ``end``: their names, sorted (``names("lang/", ".po")`` -> ``["es"]``)."""
    all_ = EMBEDDED or [start + f for f in os.listdir(os.path.join(_BASE, *start.strip("/").split("/")))]
    return sorted(f[len(start):-len(end)] for f in all_ if f.startswith(start) and f.endswith(end))


def read(name: str) -> str:
    """The asset ``name`` (a path relative to the package, e.g. ``"ui/settings.html"``). A page's scripts
    (``<script src="view3d.js">``, beside it) are put into it: Orca gets one text."""
    if name in EMBEDDED:
        text = EMBEDDED[name]
    else:
        with open(os.path.join(_BASE, *name.split("/")), encoding="utf-8") as fh:
            text = fh.read()
    if name.endswith(".html"):
        there = name.rpartition("/")[0]
        text = re.sub(r'<script src="([\w.-]+)"></script>', lambda m: "<script>\n" + read(f"{there}/{m.group(1)}") + "</script>", text)
    return text
