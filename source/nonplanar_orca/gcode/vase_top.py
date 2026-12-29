"""Single wall: where the rim splits, and what prints above it.

Orca's Spiral vase prints the largest outline of each layer. Where a rim ends in points (a scalloped, crowned or notched
top) that leaves out every point but one, runs its loop back along the inside of the part's wall with nothing under
it, and draws a line across the opening where another point becomes the largest. Here the spiral ends at such a layer.
Above it every part of the rim that stands on the printed wall goes on as a single wall in flat layers: its outside
only, back and forth, with a retraction and a lift between the parts.

Which side of the part's wall a line is on follows from the layer below: a stretch goes on the printed wall (``K``)
or on what was left out (``D``: the hole's wall, other bodies), whichever is nearer and faces the same way."""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import shapely

STEP = 0.4  # mm between the points compared
SHORT = 1.0  # mm; shorter stretches print nothing


@dataclass
class Path:
    """One of Orca's outer-wall lines in a layer; ``loop`` carries its corners, plastic and speed (vase._Loop)."""

    loop: object
    closed: bool
    poly: object = None  # what it encloses (closed ones)
    depth: int = 0  # how many of the layer's other loops it lies in: odd for a hole


def nest(paths: list[Path]) -> list[Path]:
    """Holes and outlines told apart by what lies in what (their direction is a setting in Orca)."""
    for p in paths:
        if p.closed and len(p.loop.pts) >= 3:
            p.poly = shapely.Polygon(p.loop.pts)
            if not p.poly.is_valid:
                p.poly = shapely.make_valid(p.poly)
    polys = [p for p in paths if p.poly is not None and p.poly.area > 0]
    for p in polys:
        q = p.poly.representative_point()
        p.depth = sum(o is not p and o.poly.area > p.poly.area and o.poly.contains(q) for o in polys)
    return paths


def _cut(p: Path):
    """The path in pieces up to ``STEP`` long: (starts, ends, middles, lengths, segment of each, faces: the unit
    vector away from the plastic of the part, 0 for an open line, which has none)."""
    P = p.loop.pts
    A, B = P, np.roll(P, -1, axis=0)
    if not p.closed:
        A, B = A[:-1], B[:-1]
    L = np.hypot(*(B - A).T)
    n = np.where(L > 1e-9, np.maximum(np.ceil(L / STEP), 1), 0).astype(int)
    seg = np.repeat(np.arange(len(A)), n)
    k = np.arange(len(seg)) - np.repeat(np.cumsum(n) - n, n)
    d = (B - A)[seg]
    a = A[seg] + d * (k / n[seg])[:, None]
    b = A[seg] + d * ((k + 1) / n[seg])[:, None]
    face = np.zeros_like(a)
    if p.closed:
        x, y = P[:, 0], P[:, 1]
        ccw = float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y)) > 0
        s = (1.0 if ccw else -1.0) * (-1.0 if p.depth % 2 else 1.0)
        face = s * np.column_stack([d[:, 1], -d[:, 0]]) / L[seg][:, None]
    return a, b, 0.5 * (a + b), L[seg] / n[seg], seg, face


def _dist(M, F, S):
    """From each point ``M`` to the nearest of ``S`` (points, faces): (facing the same way, any)."""
    if S is None or not len(S[0]):
        return np.full(len(M), np.inf), np.full(len(M), np.inf)
    same, near = [], []
    for m, f in zip(np.array_split(M, len(M) // 400 + 1), np.array_split(F, len(M) // 400 + 1)):
        d = np.hypot(m[:, None, 0] - S[0][None, :, 0], m[:, None, 1] - S[0][None, :, 1])
        blind = ~f.any(1)[:, None] | ~S[1].any(1)[None, :]
        near.append(d.min(1))
        same.append(np.where(blind | (f @ S[1].T > 0.3), d, np.inf).min(1))
    return np.concatenate(same), np.concatenate(near)


def _join(parts):
    parts = [s for s in parts if len(s[0])]
    return (np.vstack([s[0] for s in parts]), np.vstack([s[1] for s in parts])) if parts else None


def _runs(on: np.ndarray, closed: bool):
    """The stretches of ``on`` as index arrays, round the end of a closed path."""
    n = len(on)
    if on.all():
        return [np.arange(n)]
    first = int(np.argmin(on)) if closed else 0
    idx = (np.arange(n) + first) % n
    v = np.r_[False, on[idx], False].astype(int)
    lo, hi = np.nonzero(np.diff(v) == 1)[0], np.nonzero(np.diff(v) == -1)[0]
    return [idx[a:b] for a, b in zip(lo, hi)]


def surfaces(printed: list[Path], left: list[Path]):
    """(K, D) of a layer printed whole: its printed paths and the ones left out."""
    def of(ps):
        return _join([(c[2], c[5]) for c in map(_cut, ps)])
    return of(printed), of(left)


def on_the_wall(paths: list[Path], K, D, w: float):
    """The layer's lines that stand on the printed wall: (stretches [(path, corners, segment of each, closed)], this
    layer's K and D, mm along the inside of the part's wall, the outlines left out with nothing under them)."""
    out, kept, left, inside, bare = [], [], [], 0.0, []
    for p in paths:
        a, b, m, ln, seg, face = _cut(p)
        if not len(m):
            continue
        if p.depth % 2:
            left.append((m, face))
            continue
        dk, near = _dist(m, face, K)
        dd, _ = _dist(m, face, D)
        held = near <= 1.2 * w
        if float(ln[held].sum()) < SHORT:
            left.append((m, face))
            bare.append(p)
            continue
        drop = dd < dk
        for r in _runs(~drop, p.closed):  # a bit under 1 mm between two dropped stretches, or two kept: with them
            if len(r) < len(drop) and ln[r].sum() < SHORT:
                drop[r] = True
        for r in _runs(drop, p.closed):
            if ln[r].sum() < SHORT:
                drop[r] = False
        if not drop.any():
            out.append((p, None, None, p.closed))
            kept.append((m, face))
            continue
        inside += float(ln[drop].sum())
        use = np.zeros(len(m), dtype=bool)
        for r in _runs(~drop, p.closed):
            # its ends turn round the rim's edge towards the inside: back to where the wall below holds them
            ok = np.nonzero(held[r] & np.isfinite(dk[r]))[0]
            if not len(ok):
                continue
            r = r[ok[0]:ok[-1] + 1]
            if ln[r].sum() < SHORT:
                continue
            use[r] = True
            corner = np.r_[True, seg[r][1:] != seg[r][:-1]]  # the corners of Orca's line, not the cuts between
            out.append((p, np.vstack([a[r][corner], b[r[-1]]]), seg[r][corner], False))
        kept.append((m[use], face[use]))
        left.append((m[~use], face[~use]))
    return out, _join(kept), _join(left), inside, bare


def split(prev: list[Path], main: Path, paths: list[Path], w: float):
    """Does the rim split in this layer? ``main``: the loop printed in the layer below, ``prev``: all its lines. None,
    or how many parts of it go on."""
    isl = [p for p in paths if p.depth % 2 == 0 and (p.poly is None or p.poly.area > 0)]
    solid = shapely.union_all([p.poly for p in isl if p.poly is not None] or [shapely.Polygon()])
    # the hollow opens to the side: over most of the hole below there is no more outline round it
    opened = any(h.depth == 1 and h.poly is not None and h.poly.area >= 0.1 * main.poly.area
                 and shapely.difference(h.poly, solid).area > 0.5 * h.poly.area
                 and main.poly.contains(h.poly.representative_point()) for h in prev)
    if not opened and len(isl) < 2:
        return None  # a ring on a ring: nearly every layer
    K, D = surfaces([main], [p for p in prev if p is not main])
    pieces, _, _, inside, _ = on_the_wall(paths, K, D, w)
    on = list({id(p): p for p, *_ in pieces}.values())
    if on and opened and inside > 3.0:
        return len(on)
    # several parts and none is the rim: the largest is not most of them, or much of the layer below ends here
    size = [p.poly.area if p.poly is not None else p.loop.width * float(np.hypot(*np.diff(p.loop.pts, axis=0).T).sum())
            for p in on]
    if len(on) > 1 and (max(size) < 0.6 * sum(size) or (max(size) < 0.9 * sum(size) and shapely.difference(
            main.poly, solid).area > 0.25 * main.poly.area)):
        return len(on)
    return None


def inset_line(P: np.ndarray, d: float) -> np.ndarray:
    """The open line ``P`` moved ``d`` mm to its left."""
    E = np.diff(P, axis=0)
    n = np.column_stack([-E[:, 1], E[:, 0]]) / np.maximum(np.hypot(E[:, 0], E[:, 1]), 1e-12)[:, None]
    a, b = np.vstack([n[:1], n]), np.vstack([n, n[-1:]])
    m = (a + b) / np.maximum(1.0 + (a * b).sum(1), 0.2)[:, None]
    return P + d * m


def order(pieces, at):
    """The pieces nearest first from ``at``, open ones from either end: [(index, turned round)]."""
    left, out, at = set(range(len(pieces))), [], np.asarray(at, dtype=float)
    while left:
        _, i, turned = min(_ends(pieces, left, at))
        out.append((i, turned))
        left.discard(i)
        P, closed = pieces[i]
        at = P[int(np.argmin(np.hypot(*(P - at).T)))] if closed else (P[0] if turned else P[-1])
    return out


def _ends(pieces, left, at):
    for i in left:
        P, closed = pieces[i]
        if closed:
            yield float(np.hypot(*(P - at).T).min()), i, False
        else:
            yield float(math.hypot(*(P[0] - at))), i, False
            yield float(math.hypot(*(P[-1] - at))), i, True
