"""Orca's own Z contouring (``zaa_enabled``) in the plugin's layers.

Orca moves points of top surfaces and walls up or down inside a layer (``G1 X.. Y.. Z.. E..``), by what a ray
from its flat layer finds on the model, and cuts or adds plastic to match. In the plugin's tilted, conical,
conformal and spherical layers that measure is wrong: the layer isn't flat, and the plugin reads a move's Z as a
height in its own layer space. Real Orca 2.5.3 on the test-kit dome (conformal): one top surface came out 0.03 mm
over the layer below, with a third of its plastic (R63).

So, where the plugin bends the layer, such moves go back to their layer, with Orca's plastic from before its
shift; the plugin's own Z contouring (``contouring.plugin_layers``) follows the real top there. Where the field
leaves the layer flat (below a cut plane, Flat + extras) Orca's shifts are right and kept.

Orca's plastic rule for a contoured move is not documented; on the dome it follows the thickness at the move's
end (``t / h``) except on the first and last move of a contoured stretch. So a stretch gets the plastic per mm of
the plain moves beside it in the same path, and only a stretch with none falls back to ``h / t``.
"""

from __future__ import annotations

import numpy as np

from .scan import cumlen, moves_points

#: Orca's shifts: up by at most its thinnest layer (``zaa_min_z``, + 0.03 it allows), down by less than a
#: layer; ironing up to a layer and down to a layer + 0.1 mm. Lifts are higher than a layer.
_DOWN_EXTRA, _EPS = 0.1, 5e-4


def level(rw) -> dict[int, float]:
    """Put Orca's contoured moves in the plugin's bent layers back on their layer (``rw.mv`` start / end Z, in
    place). Returns the plastic factor per move index for the extrusions among them."""
    mv, ann, s = rw.mv, rw.ann, rw.s
    n = len(mv.line)
    if not n:
        return {}
    xy = np.abs(mv.end[:, :2] - mv.start[:, :2]).max(axis=1) > 1e-9
    # a chain: from a shifted move with its own Z to the first move that sets another Z (its end kept): the moves
    # between have no Z, so they are at the shifted height too (a wipe, an unlifted hop)
    chains: list[dict] = []
    cur = None
    for k in range(n):
        if mv.relative[k]:
            cur = None
            continue
        w = mv.words[k]
        if "Z" not in w:
            if cur is not None:
                cur["ks"].append(k)
                cur["end"].append(True)
            continue
        a = ann[int(mv.line[k])]
        o = rw.tf(a.obj)
        lz = a.layer_z + s.z_offset
        dz = float(mv.end[k, 2]) - lz
        h = max(a.height, 1e-3)
        shifted = (o is not None and o.z_of is not None and not a.support and xy[k] and mv.de[k] != 0
                   and _EPS < abs(dz) and -(h + _DOWN_EXTRA) - 1e-3 <= dz <= h + 1e-3)
        if shifted and (cur is None or cur["lz"] != lz or cur["obj"] != a.obj):
            cur = {"ks": [], "end": [], "lz": lz, "h": h, "obj": a.obj, "o": o, "a": a}
            chains.append(cur)
        if cur is not None:
            cur["ks"].append(k)
            cur["end"].append(shifted)
        if not shifted:
            cur = None
    if not chains:
        return {}
    olds = {k: float(mv.end[k, 2]) for c in chains for k, e in zip(c["ks"], c["end"]) if e}
    factors: dict[int, float] = {}
    for c in chains:
        if _flat_here(c["o"], c["a"], mv, c["ks"], c["lz"], c["h"]):
            continue  # Orca's measure is right here: as it wrote it
        ks, lz = c["ks"], c["lz"]
        for i, k in enumerate(ks):
            if i:
                mv.start[k, 2] = lz
            if c["end"][i]:
                mv.end[k, 2] = lz
        run: list[int] = []  # one path's contoured extrusions in a row
        for k in ks + [-1]:
            ext = k >= 0 and bool(xy[k]) and mv.de[k] > 0
            if (ext and run and k == run[-1] + 1
                    and ann[int(mv.line[k])].feature == ann[int(mv.line[run[0]])].feature):
                run.append(k)
                continue
            if run:
                factors.update(_plastic(rw, run, olds, xy, lz, c["h"]))
            run = [k] if ext else []
    return factors


def _length(mv, ks) -> np.ndarray:
    K = np.asarray(ks, dtype=np.int64)
    P, cnt = moves_points(mv.arc[K], mv.ij[K], mv.start[K], mv.end[K], 1e9)
    out, i = np.empty(len(K)), 0
    for j, c in enumerate(cnt.tolist()):
        out[j] = float(cumlen(P[i:i + c])[-1])
        i += c
    return out


def _plastic(rw, run, olds, xy, lz, h) -> dict[int, float]:
    """The plastic factor of a contoured stretch of one path: the plain moves' beside it, per mm."""
    mv, ann = rw.mv, rw.ann
    a = ann[int(mv.line[run[0]])]
    L = _length(mv, run)
    per_mm = []
    for k in (run[0] - 1, run[-1] + 1):
        if not (0 <= k < len(mv.line)) or k in olds or not xy[k] or mv.de[k] <= 0 or mv.relative[k]:
            continue
        b = ann[int(mv.line[k])]
        if b.obj != a.obj or b.feature != a.feature or b.layer != a.layer or abs(mv.start[k, 2] - mv.end[k, 2]) > _EPS:
            continue
        lk = float(_length(mv, [k])[0])
        if lk > 0.05:
            per_mm.append(float(mv.de[k]) / lk)
    out = {}
    if per_mm:
        epm = float(np.mean(per_mm))
        for k, lk in zip(run, L.tolist()):
            out[k] = epm * lk / float(mv.de[k])
    else:
        for k in run:
            out[k] = h / max(h + olds.get(k, lz) - lz, 0.2 * h)
    rw.bump("orca_contours_leveled", len(run))
    return out


def _flat_here(o, a, mv, ks, lz, h) -> bool:
    """Whether the plugin's field leaves these moves' layer flat (its layer space is the real one there)."""
    off = o.offsets.get(a.obj[2], (0.0, 0.0)) if o.offsets else (0.0, 0.0)
    K = np.asarray(ks, dtype=np.int64)
    x = np.concatenate([mv.start[K, 0], mv.end[K, 0]]) - off[0]
    y = np.concatenate([mv.start[K, 1], mv.end[K, 1]]) - off[1]
    try:
        top = np.asarray(o.z_of(x, y, np.full_like(x, lz)), dtype=float)
        low = np.asarray(o.z_of(x, y, np.full_like(x, lz - h)), dtype=float)
    except Exception:
        return False
    return bool(np.all(np.abs(top - lz) < 1e-3) and np.all(np.abs(low - (lz - h)) < 1e-3))
