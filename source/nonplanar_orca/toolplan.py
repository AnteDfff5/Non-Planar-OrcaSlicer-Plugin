"""Which filament prints each toolpath the plugin adds, and how Orca is made to load it there.

Orca changes filament (tool, nozzle) in a layer only when something of the object prints in it there. The layers
beside the curved top shells are cut away, so a top surface in its own filament, or a top in two colours, had no
change to go with. The plugin leaves Orca a small patch of top surface in each filament the shells need
(``Carrier``), in the area cut away: Orca plans the change itself, with its prime tower, purge, heating and ooze
handling, on any printer. The rewrite leaves the patch out and prints the shells there."""

from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numpy as np
import shapely

from .nozzles import object_filaments, region_filament

PATCH = 3.0  # mm: a carrier's side
PATCH_MIN = 1.2  # narrower and Orca may print nothing in it
SHORT_RUN = 1.0  # mm of a line in another filament than both sides: not worth a colour


@dataclass
class Carrier:
    layer: int
    region: int
    tool: int  # 0-based
    area: object  # shapely, object frame


def filaments_in_print(layers, get) -> set[int]:
    """Every filament (1-based) the object prints with, its supports too."""
    used = object_filaments(layers)
    if str(get("enable_support") or "0").strip().lower() in ("1", "true"):
        for key in ("support_filament", "support_interface_filament"):
            try:
                f = int(float(str(get(key) or 0)))
            except ValueError:
                f = 0
            if f > 0:
                used.add(f)
    return used


def _regions_in_use(layers) -> list[int]:
    n = len(layers[0].regions())
    return [k for k in range(n) if n == 1 or any(not L.regions()[k].slices.empty() for L in layers)]


def _label_cells(grid, mask, Z, snap, tops, nreg: int) -> np.ndarray:
    """The region (index) that holds each cell of ``mask`` in Orca's flat slices at height ``Z`` there; cells no
    region holds (the slices' edge) take their neighbour's. -1 outside the mask."""
    lab = np.full(grid.shape, -2, dtype=np.int64)
    lab[mask] = -1
    X, Y = grid.centers()
    xs, ys, zs = X[mask], Y[mask], Z[mask]
    layer = np.clip(np.searchsorted(tops, zs, side="left"), 0, len(tops) - 1)
    got = np.full(len(xs), -1, dtype=np.int64)
    for li in np.unique(layer):
        sel = np.nonzero(layer == li)[0]
        for r, g in enumerate(snap[li][:nreg]):
            if g is None or not len(sel):
                continue
            hit = shapely.contains_xy(g, xs[sel], ys[sel])
            got[sel[hit]] = r
            sel = sel[~hit]
    lab[mask] = got
    for _ in range(max(grid.shape)):
        todo = lab == -1
        if not todo.any() or not (lab >= 0).any():
            break
        P = np.pad(lab, 1, constant_values=-2)
        for dy, dx in ((0, 1), (0, -1), (1, 0), (-1, 0)):
            nb = P[1 + dy:1 + dy + lab.shape[0], 1 + dx:1 + dx + lab.shape[1]]
            fill = todo & (nb >= 0)
            lab = np.where(fill, nb, lab)
            todo &= ~fill
    # the paths' ends lie a little past the cells
    for _ in range(4):
        out = lab == -2
        P = np.pad(lab, 1, constant_values=-2)
        for dy, dx in ((0, 1), (0, -1), (1, 0), (-1, 0)):
            nb = P[1 + dy:1 + dy + lab.shape[0], 1 + dx:1 + dx + lab.shape[1]]
            fill = out & (nb >= 0)
            lab = np.where(fill, nb, lab)
            out &= ~fill
    return np.maximum(lab, -1)


def _runs(tool: np.ndarray, seg: np.ndarray) -> list[tuple[int, int, int]]:
    """(first segment, one past the last, tool) of a path whose segments print in ``tool``; a run shorter than
    SHORT_RUN goes with the one before it (the first with the one after)."""
    cut = np.nonzero(np.diff(tool))[0] + 1
    b = [0, *cut.tolist(), len(tool)]
    runs = [[i, j, int(tool[i])] for i, j in zip(b[:-1], b[1:])]
    k = 0
    while len(runs) > 1 and k < len(runs):
        i, j, _t = runs[k]
        if float(seg[i:j].sum()) >= SHORT_RUN:
            k += 1
            continue
        if k:
            runs[k - 1][1] = j
        else:
            runs[1][0] = i
        del runs[k]
        k = max(k - 1, 0)
        while k + 1 < len(runs) and runs[k][2] == runs[k + 1][2]:
            runs[k][1] = runs[k + 1][1]
            del runs[k + 1]
    return [tuple(r) for r in runs]


def split_shells(shells: list, tool_of) -> list:
    """Each shell as one shell per filament: its paths cut where ``tool_of`` (x, y -> 0-based filament) changes."""
    out = []
    for sh in shells:
        by_tool: dict[int, list] = {}
        for path in sh.paths:
            p = np.asarray(path.points, dtype=float)
            if len(p) < 2:
                continue
            mid = 0.5 * (p[1:, :2] + p[:-1, :2])
            tool = np.asarray(tool_of(mid[:, 0], mid[:, 1]), dtype=np.int64)
            runs = _runs(tool, np.hypot(*np.diff(p[:, :2], axis=0).T))
            if len(runs) == 1:
                by_tool.setdefault(runs[0][2], []).append(path)
                continue
            for i, j, t in runs:
                by_tool.setdefault(t, []).append(replace(path, points=p[i:j + 1], flow=np.asarray(path.flow)[i:j],
                                                         closed=False))
        out += [replace(sh, paths=paths, tool=t) for t, paths in sorted(by_tool.items())]
    return out


def top_filaments(plan, layers, tops, snap, get, z_real=None) -> tuple[list[Carrier], int]:
    """Give the curved top shells of ``plan`` their filaments (each point the top surface filament of the part, modifier
    or colour it belongs to) and plan the carriers that make Orca load them. ``layers``: Orca's, before the plugin's
    cuts; ``snap``: Orca's regions per layer (None: one); ``z_real``: the shells' real top per cell where the plan is
    in layer space. Returns the carriers and how many filaments the tops print in (0: nothing to do)."""
    if plan.empty or len(filaments_in_print(layers, get)) < 2:
        return [], 0
    regions = layers[0].regions()
    fil = [region_filament(r, "top") for r in regions]
    in_use = _regions_in_use(layers)
    tops_in = sorted({fil[k] for k in in_use if fil[k]})
    if not tops_in:
        return [], 0
    region_of = {}
    for k in in_use:
        if fil[k]:
            region_of.setdefault(fil[k] - 1, k)
    if len(tops_in) > 1 and snap is not None:
        t = float(plan.shells[0].thickness)
        Z = np.asarray(plan.H if z_real is None else z_real, dtype=float) - 0.6 * t
        lab = _label_cells(plan.grid, plan.region & np.isfinite(Z), Z, snap, tops, len(regions))
        first = in_use[0]
        tool = np.array([max(f, fil[first], 1) - 1 if not f else f - 1 for f in fil])[np.where(lab >= 0, lab, first)]

        def tool_of(x, y):
            i, j = plan.grid.cell_of(x, y)
            return tool[np.clip(j, 0, tool.shape[0] - 1), np.clip(i, 0, tool.shape[1] - 1)]

        plan.shells[:] = split_shells(plan.shells, tool_of)
    else:
        for sh in plan.shells:
            sh.tool = tops_in[0] - 1
    need: dict[int, list[int]] = {}
    for sh in plan.shells:
        got = need.setdefault(sh.insert_after_layer, [])
        if sh.tool not in got:
            got.append(sh.tool)
    carriers = []
    for L, tools in sorted(need.items()):
        for tool, area in zip(tools, patches(plan.layer_cuts.get(L), len(tools))):
            carriers.append(Carrier(L, region_of[tool], tool, area))
    return carriers, len({sh.tool for sh in plan.shells})


def patches(free, n: int) -> list:
    """``n`` patches side by side in the widest place of ``free``; [] where they don't fit."""
    if free is None or free.is_empty or n < 1:
        return []
    circle = shapely.maximum_inscribed_circle(free, tolerance=0.1)  # a line: the middle to the nearest edge
    r = float(circle.length)
    (cx, cy) = circle.coords[0]
    r -= 0.3  # clear of what prints around it
    if r <= 0:
        return []
    h = min(PATCH, 2.0 * r / math.sqrt(2.0))
    w = min(n * PATCH, 2.0 * math.sqrt(max(r * r - 0.25 * h * h, 0.0)))
    if h < PATCH_MIN or w / n < PATCH_MIN:
        return []
    step = w / n
    return [shapely.box(cx - 0.5 * w + k * step + 0.05, cy - 0.5 * h, cx - 0.5 * w + (k + 1) * step - 0.05, cy + 0.5 * h)
            for k in range(n)]


def shell_filaments(shells: list, layers, snap, get, at_layer=None, in_order: bool = False) -> None:
    """Overhang lines and curved bottoms: each shell prints with the wall filament of the part, modifier or colour
    most of it lies in (``at_layer``: shell -> the layer to look in; default the one it follows). ``in_order``: only
    after the shells before it, whatever filament is loaded."""
    if not shells or len(filaments_in_print(layers, get)) < 2:
        return
    regions = layers[0].regions()
    in_use = _regions_in_use(layers)
    fil = [region_filament(r, "wall") for r in regions]
    for sh in shells:
        if sh.tool is not None or sh.is_support:
            continue
        best = in_use[0] if in_use else 0
        if snap is not None and len(in_use) > 1:
            L = at_layer(sh) if at_layer is not None else sh.insert_after_layer
            P = np.vstack([np.asarray(p.points, dtype=float)[:, :2] for p in sh.paths if len(p.points)] or [np.zeros((1, 2))])
            P = P[::max(1, len(P) // 400)]
            for LL in (L, L + 1, L - 1):  # the layer it hangs in, else the ones beside it
                if not 0 <= LL < len(snap):
                    continue
                hits = [int(shapely.contains_xy(g, P[:, 0], P[:, 1]).sum()) if g is not None else 0 for g in snap[LL]]
                if any(hits):
                    best = max(range(len(hits)), key=lambda k: hits[k])
                    break
        if fil[best]:
            sh.tool, sh.in_order = fil[best] - 1, in_order
