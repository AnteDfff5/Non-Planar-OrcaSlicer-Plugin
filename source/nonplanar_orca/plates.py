"""Which of the parts sliced so far is in this G-code file?

At the G-code step Orca hands the plugin a file, not the plate it is of (``ctx.print`` is None there). Several parts can
have the same name: on other plates, or sliced before the plate changed. Bambu's profiles write each instance's own id
(``unique label id``), the one the plugin sees while slicing. Elsewhere the outlines tell them apart: a few layers'
boxes from each part's toolpaths against the file's, and of plates that fit equally well the one sliced last."""

from __future__ import annotations

import math
import re

import numpy as np

from .gcode.match import first_layer_boxes
from .gcode.scan import annotate, scan_moves

#: where in the part's height the boxes are taken, beside its first and last printed layers
SHARES = (0.3, 0.55, 0.8, 0.92)
#: boxes this close are the same (mm): as match.py's first layers
SAME = 0.3

_LABEL = re.compile(r"^;\s*printing object (.*) id:(\d+) copy \d+\s*$")
_UNIQUE = re.compile(r"^;\s*start printing object, unique label id:\s*(\d+)\s*$")


def instance_ids(mo) -> frozenset:
    """The ids of a model object's instances, as Bambu's G-code labels them."""
    try:
        return frozenset(str(i.id()) for i in mo.instances())
    except Exception:
        return frozenset()


def sample_layers(n: int) -> list[int]:
    """Indices (of ``n`` printed layers) whose boxes tell parts apart."""
    if n <= 1:
        return []
    return sorted({min(max(int(round(s * (n - 1))), 1), n - 1) for s in SHARES} | {n - 1})


def unique_labels(text: str) -> dict:
    """(name, label id) -> the instances' own ids, where the file has them (Bambu)."""
    out: dict = {}
    last = None
    for m in re.finditer(r"^;\s*(?:start )?printing object.*$", text, flags=re.M):
        a = _LABEL.match(m.group(0))
        if a:
            last = (a.group(1), int(a.group(2)))
            out.setdefault(last, set())
            continue
        b = _UNIQUE.match(m.group(0))
        if b and last is not None:
            out[last].add(b.group(1))
    return out


def of_this_file(states: list, text: str, relative_e: bool) -> tuple[list, list]:
    """The states (flat ones among them) that belong to the parts in ``text``: for every name the parts of one plate;
    and notes where the file can't tell two plates apart."""
    names: dict = {}
    for s in states:
        names.setdefault(s.name, []).append(s)
    unsure = {n: ss for n, ss in names.items() if len(ss) > 1}
    notes: list = []
    if not unsure:
        return states, notes
    labels = unique_labels(text)
    drop: set = set()
    for name, ss in list(unsure.items()):
        ids = set().union(*[v for k, v in labels.items() if k[0] == name] or [set()])
        mine = [s for s in ss if s.instance_ids & ids]
        if not mine:
            continue  # no ids in the file, or a part the plugin didn't see: by its outlines
        newest: dict = {}  # an instance sliced again keeps its id: its last slice
        for s in mine:
            for i in s.instance_ids & ids:
                if i not in newest or (s.plate_seq, s.seq) > (newest[i].plate_seq, newest[i].seq):
                    newest[i] = s
        keep = {id(s) for s in newest.values()}
        drop |= {id(s) for s in ss if id(s) not in keep}
        del unsure[name]
    if unsure:
        file = _file_boxes(text, set(unsure), relative_e, {z for ss in unsure.values() for s in ss for z in s.layer_boxes})
        for name, ss in unsure.items():
            plates: dict = {}
            for s in ss:
                plates.setdefault(s.plate_ids if s.plate_ids is not None else id(s), []).append(s)
            if len(plates) < 2:
                continue  # parts of one plate that share a name: match.py tells them apart by their place
            mine = {k: v for k, v in file.items() if k[0] == name}
            fits = sorted(((_misfit(mine, g), -max(s.plate_seq for s in g), g) for g in plates.values()), key=lambda f: f[:2])
            best = fits[0][2]
            if any(f[0] == fits[0][0] and sorted(s.mode for s in f[2]) != sorted(s.mode for s in best) for f in fits[1:]):
                notes.append(f"parts named {name!r} on several plates look the same in the G-code but are set to print "
                             "differently: this one printed as on the plate sliced last. Slice its plate again right "
                             "before exporting it, or give the parts unique names (right click > Rename)")
            keep = {id(s) for s in best}
            drop |= {id(s) for s in ss if id(s) not in keep}
    return [s for s in states if id(s) not in drop], notes


def _file_boxes(text: str, names: set, relative_e: bool, zs: set) -> dict:
    """(name, label id) -> {layer z: box} of each label's first copy: its first printed layer (key None) and ``zs``."""
    lines = text.splitlines()
    ann, mv = annotate(lines), scan_moves(lines, relative_e)
    out: dict = {}
    for key, copies in first_layer_boxes(mv, ann, names).items():
        out[key] = {None: tuple(copies[min(copies)][1:])} if copies else {}
    if zs and len(mv.line):
        prints = np.nonzero(mv.de > 0)[0]
        z_of = np.array([ann[k].layer_z for k in mv.line[prints].tolist()])
        for z in zs:
            for key, copies in first_layer_boxes(mv, ann, names, prints[np.abs(z_of - z) <= 2e-3]).items():
                if copies and key in out:
                    out[key][z] = tuple(copies[min(copies)][1:])
    return out


def _apart(a, a0, b, b0) -> float:
    """Largest difference between two boxes, each measured from the middle of its own first layer."""
    ca, cb = (0.5 * (a0[0] + a0[2]), 0.5 * (a0[1] + a0[3])), (0.5 * (b0[0] + b0[2]), 0.5 * (b0[1] + b0[3]))
    return max(abs((a[i] - ca[i % 2]) - (b[i] - cb[i % 2])) for i in range(4))


def _misfit(file: dict, plate: list) -> tuple:
    """(labels no part of this plate fits, how far the fitting ones are off in all, 0.1 mm steps)."""
    left, missing, off = list(plate), 0, 0.0
    for boxes in file.values():
        first = boxes.get(None)
        if first is None:
            continue
        errs = []
        for s in left:
            if s.first_layer_bbox is None:
                continue
            worst = _apart(first, first, s.first_layer_bbox, s.first_layer_bbox)
            for z, b in s.layer_boxes.items():
                worst = max(worst, _apart(boxes[z], first, b, s.first_layer_bbox) if z in boxes else math.inf)
            errs.append((worst, -s.seq, s))
        errs.sort(key=lambda e: e[:2])
        if not errs or errs[0][0] > SAME:
            missing += 1
            continue
        off += errs[0][0]
        left.remove(errs[0][2])
    return missing, round(off, 1)
