"""Curved bottom shells: the first shells over a gently curved underside follow it.

PancakeSlicer's "curved bottom shells" (independent code). The underside of a
part that sits on support (a shallow vault, a lid, the bottom of a cap) is
normally printed as flat steps on the support's flat steps. Here the first
``shells`` shells above such an underside follow the real surface:

1. Rasterise the part's bottom surface ``B(x, y)`` (lowest skin above each XY).
2. Regions: gently sloped undersides (``max_angle``) that are curved, away
   from the bed, with enough material above them.
3. Each region is printed as one curved piece when the print head allows it:
   after the layer that finishes the support under its highest point, the
   curved support interface (one layer), then the shells, then the part's
   flat layers that waited for it. The part's layers over the piece, and
   beside its low edges as far as the nozzle needs (a 45 deg ramp past the
   nozzle tip), wait: Orca's moves there are left out and the plugin prints
   those layers flat, solid, right after the piece. Where the head would still
   hit something printed before, the region is split into height bands, as
   few as the head allows (at the least, bands thin enough that the shells
   alone fill them: nothing waits).
4. Orca's slicing is left alone (so its supports still reach the real
   underside); the planar moves inside a piece are removed from the G-code
   instead, and the piece is inserted after the layer that finishes the
   support. Later travels that cross a finished piece are lifted over it.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import shapely
from shapely.geometry import LineString, MultiLineString, MultiPolygon

from .collision import ClearanceMap
from .toolpaths import Shell, ShellPath
from .head import CLEARANCE_DEFAULTS, HeadEnvelope
from .geometry.raster import Grid, binary_dilate, binary_erode, label_components, rasterize, sample
from .geometry.mesh import Mesh, MeshSlicer, as_multipolygon
from .geometry.paths import (flow_mm3_per_mm, mask_to_polygons, polygons_to_mask, rectilinear_fill, resample,
                             rings_of, smooth_mask_outline)


@dataclass
class BottomParams:
    shells: int = 2
    thickness: float = 0.2
    max_angle: float = 10.0
    min_angle: float = 1.0
    min_area: float = 10.0
    resolution: float = 0.25
    line_width: float = 0.42
    fill_angle: float = 45.0
    max_segment: float = 0.4
    perimeters: int = 1
    collision_check: bool = True
    collision_resolution: float = 0.5
    min_flow: float = 0.4
    max_flow: float = 1.8
    #: one curved piece per underside where the head allows it (False: bands the shells fill alone, nothing waits)
    whole_pieces: bool = True
    #: the curved support interface: one layer under each piece, printed with it
    interface: bool = False
    gap: float = 0.2  # between the interface and the part (Orca's top Z distance)
    interface_thickness: float = 0.2
    interface_pitch: float = 0.92  # line to line (width + Orca's interface spacing)
    interface_width: float = 0.42
    interface_tool: int | None = None  # Orca's interface filament when it is another one
    interface_speed: float | None = None
    fill_speed: float | None = None  # the part's layers printed after a piece
    wall_speed: float | None = None


@dataclass
class Obstacle:
    after_layer: int  # printed after this planar layer
    footprint: object  # shapely, object frame
    z_top: float  # highest shell point
    component: int = 0


@dataclass
class BottomPlan:
    grid: Grid
    region: np.ndarray
    B: np.ndarray
    shells: list[Shell] = field(default_factory=list)
    clips: dict[int, object] = field(default_factory=dict)  # planar layer -> area whose moves are removed
    obstacles: list[Obstacle] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    #: per underside: (pieces, its rise in mm)
    pieces: list[tuple[int, float]] = field(default_factory=list)
    #: where the plugin prints the support interface itself: the interface's underside, NaN elsewhere (Orca's
    #: support under it ends there)
    interface_floor: np.ndarray | None = None
    waiting_layers: int = 0  # flat layers (one per piece and Orca layer) printed after their piece

    @property
    def empty(self) -> bool:
        return not self.shells


#: the nozzle cone, as head.py builds it: 0.3 mm + 0.7 mm per mm up, from 0.3 mm over the tip
_TIP_R = 0.5


def _cone_height(head: HeadEnvelope | None) -> float:
    """How far up only the nozzle is there (below the heater block)."""
    if head is None:
        return float(CLEARANCE_DEFAULTS["nozzle_height"])
    lows = [b.min[2] for b in head.boxes if not b.nozzle and not (b.infinite_x or b.infinite_y)] + \
        [b.min[2] for b in head.boxes if b.block]
    return float(min(lows)) if lows else float(CLEARANCE_DEFAULTS["nozzle_height"])


def _ramp(dz):
    """How far from a piece the part waits for it, ``dz`` over the piece's underside there: past the nozzle's flat
    tip, then 45 deg (the cone is steeper, 55 deg: the layer edges a ramp leaves stay out of it)."""
    return _TIP_R + 0.25 + np.maximum(np.asarray(dz, dtype=float), 0.0)


def _nearest(cells: np.ndarray, B: np.ndarray, res: float, reach: float):
    """For cells near ``cells``: the distance to them (mm, chamfer) and the underside height of the nearest."""
    dist = np.where(cells, 0.0, np.inf)
    bn = np.where(cells, B, np.nan)
    steps = [(0, 1, 1.0), (0, -1, 1.0), (1, 0, 1.0), (-1, 0, 1.0),
             (1, 1, math.sqrt(2)), (1, -1, math.sqrt(2)), (-1, 1, math.sqrt(2)), (-1, -1, math.sqrt(2))]
    ny, nx = cells.shape
    for _ in range(int(math.ceil(reach / res)) + 1):
        changed = False
        for dj, di, w in steps:
            src_d = np.full(cells.shape, np.inf)
            src_b = np.full(cells.shape, np.nan)
            ys = slice(max(dj, 0), ny + min(dj, 0))
            yd = slice(max(-dj, 0), ny + min(-dj, 0))
            xs = slice(max(di, 0), nx + min(di, 0))
            xd = slice(max(-di, 0), nx + min(-di, 0))
            src_d[yd, xd] = dist[ys, xs] + w * res
            src_b[yd, xd] = bn[ys, xs]
            better = src_d < dist - 1e-9
            if better.any():
                dist = np.where(better, src_d, dist)
                bn = np.where(better, src_b, bn)
                changed = True
        if not changed:
            break
    return dist, bn


def shell_count(params: BottomParams) -> int:
    """The shells planned: at least 2 (R87). The first lies a uniform layer over the underside; the last meets the
    first kept flat layer, whose bottom steps a layer at a time, so its top steps too. With one shell that step was
    the visible bottom layer (0.1 to 0.3 mm thick in steps); one shell asked is that shell and a filler above it."""
    return max(2, int(params.shells))


class _Planner:
    """One plan: its rasters and layers, and what pieces already took (a layer's cells print once)."""

    def __init__(self, mesh, grid, B, H, valid, layer_tops, layer_heights, params, head):
        self.mesh, self.grid, self.B, self.H, self.valid = mesh, grid, B, H, valid
        self.tops = layer_tops
        self.hs = layer_heights
        self.bottoms = layer_tops - layer_heights
        self.mids = layer_tops - 0.5 * layer_heights
        self.p, self.head = params, head
        # the head without its nozzle cone: the waiting ramp keeps what is printed before out of the cone, which a
        # height map of 0.5 mm cells can't show (a cell holds its highest point: the ramp reads half a cell closer)
        self.body = None if head is None else HeadEnvelope(
            head.id, head.name, [b for b in head.boxes if not (b.nozzle and not b.block)], head.tip_flat_radius,
            head.allowance_radius, head.allowance_height, head.margin, head.lateral_margin, head.provenance)
        self.n = shell_count(params)
        self.t = params.thickness
        self.h = float(np.median(layer_heights)) if len(layer_heights) else params.thickness
        self.max_rise = max(0.5, _cone_height(head) - 0.3)  # higher, the heater block comes down beside a piece
        self._slicer = None
        self._sec: dict[int, object] = {}
        self._secm: dict[int, np.ndarray] = {}
        self.taken: dict[int, object] = {}  # layer -> where an earlier piece already left Orca's moves out

    def section(self, L: int):
        if L not in self._sec:
            if self._slicer is None:
                self._slicer = MeshSlicer(self.mesh)
            self._sec[L] = as_multipolygon(shapely.make_valid(self._slicer.slice(float(self.mids[L]))))
            self._secm[L] = polygons_to_mask(self._sec[L], self.grid)
        return self._sec[L], self._secm[L]

    # ------------------------------------------------------------ pieces
    def bands(self, m: np.ndarray, hb: float) -> list[np.ndarray]:
        """``m`` cut into height bands ``hb`` tall, each connected piece of a band on its own."""
        p, res, B = self.p, self.grid.res, self.B
        bmin = float(B[m].min())
        band = np.floor(np.where(m, B - bmin, 0.0) / hb).astype(np.int64)
        out = []
        for j in np.unique(band[m]):
            sub, ns = label_components(m & (band == j))
            for q in range(1, ns + 1):
                cell = sub == q
                if cell.sum() * res * res >= 0.25 * p.min_area:
                    out.append(cell)
        return out

    def piece(self, cells: np.ndarray, pid: int, taken: dict, later: np.ndarray | None = None,
              done: np.ndarray | None = None) -> dict | None:
        """A piece's shells, the layers that wait for it and the moves left out for it; ``taken`` grows. ``later``
        and ``done``: the cells of the underside's pieces printed after it and before it."""
        p, g, B, n, t, h = self.p, self.grid, self.B, self.n, self.t, self.h
        later = later if later is not None and later.any() else None
        done = done if done is not None and done.any() else None
        geom = smooth_mask_outline(cells, g)
        if geom.is_empty:
            return None
        bmin, bmax = float(B[cells].min()), float(B[cells].max())
        after = min(int(np.searchsorted(self.tops, bmax, side="left")), len(self.tops) - 1)
        comp = 1000 + pid
        # kept planar layers: layer L stays at a cell when its bottom is at or above the shells' top less half a
        # layer; the ceiling C is the bottom of the first kept layer
        grown = binary_dilate(cells, 3) & self.valid
        idx = np.searchsorted(self.bottoms, np.where(grown, B + n * t - 0.5 * h, np.inf), side="left")
        ceiling = np.where(grown & (idx < len(self.bottoms)), self.bottoms[np.clip(idx, 0, len(self.bottoms) - 1)], np.nan)
        w = p.line_width
        shells: list[Shell] = []
        if p.interface:  # the support's top as one curved layer, under the shells, a gap below the part
            wi, ti = p.interface_width, p.interface_thickness
            sh = Shell(comp, n + 1, after, wi, ti, flow_mm3_per_mm(wi, ti), role="Support interface",
                       speed=p.interface_speed, kind="curved support interface, one layer", tool=p.interface_tool)
            for xy in rectilinear_fill(self._interface_area(geom, cells, later, done).buffer(-0.5 * wi),
                                       p.interface_pitch, p.fill_angle):
                q = resample(xy, p.max_segment)
                if len(q) < 2:
                    continue
                b = sample(B, g, q[:, 0], q[:, 1])
                if np.isnan(b).any():
                    continue
                sh.paths.append(ShellPath(np.column_stack([q, b - p.gap]), np.ones(len(q) - 1), "fill", False))
            if sh.paths:
                shells.append(sh)
        for k in range(1, n + 1):  # k = 1 lies on the support
            shell = Shell(comp, n + 1 - k, after, w, t, flow_mm3_per_mm(w, t),
                          role="Bottom surface" if k == 1 else "Internal solid infill", kind="curved bottom shell")
            lines = []
            for pr in range(p.perimeters):
                for ring in rings_of(geom.buffer(-(pr + 0.5) * w, join_style="mitre", mitre_limit=2.0)):
                    lines.append(("perimeter", ring, True))
            inner = geom.buffer(-(p.perimeters * w + 0.35 * w), join_style="mitre", mitre_limit=2.0)
            for line in rectilinear_fill(inner, w, p.fill_angle + (90.0 if k % 2 else 0.0)):
                lines.append(("fill", line, False))
            for role, xy, closed in lines:
                pts2 = resample(xy, p.max_segment)
                if len(pts2) < 2:
                    continue
                b = sample(B, g, pts2[:, 0], pts2[:, 1])
                if np.isnan(b).any():
                    continue
                z = b + k * t
                if k == n:  # the last shell meets the first kept planar layer
                    c = sample(ceiling, g, pts2[:, 0], pts2[:, 1])
                    z = np.where(np.isfinite(c), c, z)
                below = b + (k - 1) * t
                mid_t = 0.5 * ((z - below)[1:] + (z - below)[:-1])
                flow = np.clip(mid_t / t, p.min_flow, p.max_flow)
                shell.paths.append(ShellPath(np.column_stack([pts2, z]), flow, role, closed))
            if shell.paths:
                shells.append(shell)
        if not any(not s.is_support for s in shells):
            return None
        # the part's layers that wait for the piece: over it above its shells, and beside its low edges as far as
        # the nozzle needs; Orca's moves there are left out and printed flat here, after the shells
        clips: dict[int, object] = {}
        waits: dict[int, np.ndarray] = {}
        low = p.gap + p.interface_thickness if any(s.is_support for s in shells) else 0.0  # the lowest path's top
        L0 = int(np.searchsorted(self.mids, bmin - low, side="right"))
        reach = float(_ramp(self.tops[after] - bmin + low))
        dist, bnear = _nearest(cells, B, g.res, reach)
        outline_cells = polygons_to_mask(geom, g) | cells
        others = None if later is None else binary_dilate(later, 1)
        others_poly = None if others is None else mask_to_polygons(others, g)
        fill_idx = -1
        for L in range(L0, len(self.tops)):
            mid = float(self.mids[L])
            band = grown & (mid > B) & (mid < np.nan_to_num(ceiling, nan=-np.inf))
            clip = bp = None
            if band.any():
                bp = mask_to_polygons(band, g)
                c = as_multipolygon(shapely.make_valid(geom.intersection(bp)))
                c = MultiPolygon([q for q in c.geoms if q.area > 0.01])
                clip = None if c.is_empty else c
            if L <= after:
                sec, secm = self.section(L)
                over = outline_cells & (mid > B) & (self.bottoms[L] >= np.nan_to_num(ceiling, nan=np.inf) - 1e-6)
                beside = ~outline_cells & (dist <= _ramp(mid - bnear + low)) & (mid > bnear - low)
                zone = (over | beside) & secm
                if others is not None:
                    zone &= ~others
                parts = [mask_to_polygons(zone, g)] if zone.any() else []
                if bp is not None:  # the band's cells past the piece's smooth outline: no seam of Orca's moves left
                    parts.append(bp.difference(geom) if others_poly is None else
                                 bp.difference(geom).difference(others_poly))
                zp = as_multipolygon(shapely.make_valid(shapely.union_all(parts))) if parts else MultiPolygon()
                if L in taken:  # an earlier piece's: as it left them out, to the bead (cells would leave seams), and
                    # overlapping it by 10 micron (an edge both share leaves hairlines of Orca's moves between them)
                    zp = as_multipolygon(shapely.make_valid(zp.difference(taken[L].buffer(-0.01))))
                zp = MultiPolygon([q for q in zp.geoms if q.area > 1e-4])
                if not zp.is_empty:
                    region = as_multipolygon(shapely.make_valid(zp.intersection(sec)))
                    if region.area > 0.05:
                        fill_idx = self._wait_layer(shells, comp, fill_idx, after, L, region, sec, clip)
                        waits[L] = zone | polygons_to_mask(zp, g)
                    clip = zp if clip is None else as_multipolygon(shapely.union_all([clip, zp]))
            elif clip is None:
                if L > after + 4 * n + 4:
                    break
                continue
            if clip is not None:
                clips[L] = clip
                taken[L] = clip if L not in taken else as_multipolygon(shapely.union_all([taken[L], clip]))
        z_top = max(s.max_z for s in shells)
        foot = shapely.union_all([geom] + [mask_to_polygons(z, g) for z in waits.values()])
        return dict(pid=pid, cells=cells, comp=comp, after=after, bmin=bmin, bmax=bmax, shells=shells, clips=clips,
                    waits=waits, ceiling=ceiling, obstacle=Obstacle(after, foot.buffer(0.5 * w), z_top, comp))

    def _interface_area(self, geom, cells, later, done):
        """Where a piece's interface goes: its own outline, less a strip along pieces printed before it (their shells
        would stand in the nozzle's way), plus that strip of the pieces printed after it (their support is printed
        by then: the strip is no higher than this piece's top edge)."""
        p, g, B = self.p, self.grid, self.B
        reach = float(_ramp(self.n * self.t + 0.5 * self.h + p.gap))  # shells' top over the interface's bead
        area = geom
        near_done = None
        if done is not None:
            dd, _ = _nearest(done, B, g.res, reach)
            near_done = dd <= reach
            area = area.difference(mask_to_polygons(near_done, g))
        if later is not None:
            ds, _ = _nearest(cells, B, g.res, reach)
            ext = later & (ds <= reach)
            if near_done is not None:
                ext &= ~near_done
            if ext.any():
                ext_poly = mask_to_polygons(ext, g).intersection(smooth_mask_outline(later, g))
                area = shapely.union_all([area, ext_poly]).buffer(0.15).buffer(-0.15)
        return as_multipolygon(shapely.make_valid(area))

    def _wait_layer(self, shells, comp, idx, after, L, region, sec, taller=None) -> int:
        """Orca layer ``L`` where it waited for the piece: flat, solid, its walls where the part's outline is.
        ``taller``: where the piece's shells stand above this layer."""
        p, w = self.p, self.p.line_width
        z, hL = float(self.tops[L]), float(self.hs[L])
        walls = Shell(comp, idx, after, w, hL, flow_mm3_per_mm(w, hL), role="Outer wall", speed=p.wall_speed,
                      kind="the part's layer that waited for the curved bottom", inside=True)
        # the nozzle keeps off the part printed before (Orca's layers beyond the wait, two layers up 0.4 mm further
        # out: inside the cone if the lines ran up to it); the beads still meet, Orca's ending half a line past it.
        # Beside shells taller than the layer its lines stop a bead short of them (the beads just meet)
        keep_out = sec.difference(region).buffer(0.4)
        if taller is not None and not taller.is_empty:
            keep_out = keep_out.union(taller.buffer(0.5 * w))
        edge = shapely.intersection(as_multipolygon(sec.buffer(-0.5 * w)).boundary, region.buffer(1e-6)).difference(keep_out)
        for ln in getattr(edge, "geoms", [edge]):
            if isinstance(ln, LineString) and ln.length > 2 * w:
                q = np.asarray(ln.coords)[:, :2]
                walls.paths.append(ShellPath(np.column_stack([q, np.full(len(q), z)]), np.ones(len(q) - 1), "perimeter",
                                             bool(ln.is_ring)))
        fill = Shell(comp, idx - 1, after, w, hL, flow_mm3_per_mm(w, hL), role="Internal solid infill",
                     speed=p.fill_speed, kind="the part's layer that waited for the curved bottom", inside=True)
        inner = region.intersection(sec.buffer(-0.85 * w)).difference(keep_out)
        for xy in rectilinear_fill(inner, w, p.fill_angle + (90.0 if L % 2 else 0.0)):
            if len(xy) >= 2:
                fill.paths.append(ShellPath(np.column_stack([xy, np.full(len(xy), z)]), np.ones(len(xy) - 1), "fill",
                                            False))
        for s in (walls, fill):
            if s.paths:
                shells.append(s)
        return idx - 2

    # ------------------------------------------------------------ head
    def material(self, pc: dict, later: np.ndarray) -> np.ndarray:
        """Height of what is printed when piece ``pc`` starts (fine grid): the part up to its layer, support under
        pieces not printed yet, the part beside this piece only up to where it waits."""
        B, H, p = self.B, self.H, self.p
        z_after = float(self.tops[pc["after"]])
        M = np.where(np.isfinite(H), np.minimum(H, z_after), -np.inf)
        sup = (pc["cells"] | later) & np.isfinite(B)
        M = np.where(sup, B - p.gap, M)
        floor = np.full(B.shape, np.inf)
        for L, zone in pc["waits"].items():
            floor = np.where(zone, np.minimum(floor, self.bottoms[L]), floor)
        return np.minimum(M, floor)

    def hits(self, pc: dict, later: np.ndarray) -> bool:
        """Would the head hit what is printed before the piece's paths (the waiting layers: also its shells)?"""
        head, g, p = self.body, self.grid, self.p
        if head is None:
            return False
        M = self.material(pc, later)
        cres = max(p.collision_resolution, g.res)
        pad = min(head.reach(), 120.0)
        cg = Grid.around(g.x0, g.y0, g.x0 + g.nx * g.res, g.y0 + g.ny * g.res, cres, pad=pad)
        X, Y = g.centers()
        i, j = cg.cell_of(X.ravel(), Y.ravel())

        def coarse(F):
            C = np.full(cg.shape, -np.inf)
            np.maximum.at(C, (j, i), np.where(np.isfinite(F.ravel()), F.ravel(), -np.inf))
            return C

        curved = [s for s in pc["shells"] if s.index > 0]
        flat = [s for s in pc["shells"] if s.index <= 0]
        P = np.vstack([q.points for s in curved for q in s.paths])
        if ClearanceMap(head, coarse(M), cg, min_tip_z=float(P[:, 2].min())).check(P).any:
            return True
        if not flat:
            return False
        top = np.full(M.shape, -np.inf)  # the shells, done before the waiting layers
        Z = np.vstack([q.points for s in curved if not s.is_support for q in s.paths])
        ci, cj = g.cell_of(Z[:, 0], Z[:, 1])
        np.maximum.at(top, (cj, ci), Z[:, 2])
        F = np.vstack([q.points for s in flat for q in s.paths])
        return bool(ClearanceMap(head, coarse(np.maximum(M, top)), cg, min_tip_z=float(F[:, 2].min())).check(F).any)


def plan_curved_bottoms(mesh: Mesh, layer_tops, layer_heights, params: BottomParams,
                        head: HeadEnvelope | None = None, block=None) -> BottomPlan:
    """``head``: pieces are made as large as it allows (and, with ``params.collision_check``, those it would still
    hit are left out); None: as large as the nozzle cone's height allows."""
    layer_tops = np.asarray(layer_tops, dtype=float)
    layer_heights = np.asarray(layer_heights, dtype=float)
    lo, hi = mesh.bounds
    res = params.resolution
    grid = Grid.around(lo[0], lo[1], hi[0], hi[1], res, pad=2 * res)
    B, Nz = rasterize(mesh, grid, "bottom")
    H, _ = rasterize(mesh, grid, "top")
    valid = np.isfinite(B) & np.isfinite(H)
    slope = np.degrees(np.arccos(np.clip(Nz, 0.0, 1.0)))
    t = params.thickness
    h = float(np.median(layer_heights)) if len(layer_heights) else t
    n = shell_count(params)
    first_top = float(layer_tops[0]) if len(layer_tops) else h
    cand = valid & (slope <= params.max_angle) & (B >= first_top + 0.5 * h) & (H - B >= (n + 1) * t + h)
    if block is not None and not block.is_empty:
        cand &= ~polygons_to_mask(block, grid)
    cand = binary_erode(cand, max(1, int(round(params.line_width / res))))
    plan = BottomPlan(grid=grid, region=np.zeros(grid.shape, bool), B=B)
    labels, nlab = label_components(cand)
    region = np.zeros(grid.shape, bool)
    for lab in range(1, nlab + 1):
        m = labels == lab
        if m.sum() * res * res < params.min_area:
            continue
        if slope[m].max() < params.min_angle and np.ptp(B[m]) < 0.5 * h:
            continue  # flat underside: planar is already right
        region |= m
    plan.region = region
    if not region.any():
        return plan
    pl = _Planner(mesh, grid, B, H, valid, layer_tops, layer_heights, params, head)
    thin = max(0.25 * h, n * t - 0.75 * h)  # bands the shells alone fill: nothing waits
    labels, nlab = label_components(region)
    kept: list[dict] = []
    dropped = 0
    pid = 1
    for lab in range(1, nlab + 1):
        m = labels == lab
        rise = float(np.ptp(B[m]))
        tries: list[float | None] = []
        if params.whole_pieces:
            k0 = max(1, math.ceil(rise / pl.max_rise - 1e-9))
            for k in (k0, k0 + 1, k0 + 2, 2 * k0 + 2, 3 * k0 + 3):
                if rise / k > thin and rise / k not in tries:
                    tries.append(rise / k)
        tries.append(None)
        for hb in tries:
            cells = pl.bands(m, hb + 1e-6) if hb is not None else pl.bands(m, thin)
            built, bad = _build(pl, cells, pid)
            if not bad or hb is None:
                break
        if bad and params.collision_check:  # the thinnest bands still hit: those pieces stay flat
            dropped += len(bad)
            cells = [c for i, c in enumerate(cells) if i not in bad]
            built, _ = _build(pl, cells, pid, check=False)
        pid += len(cells) + 1
        for pc in built:
            pl.taken = pc.pop("_taken", pl.taken)
        kept.extend(built)
        if built:
            plan.pieces.append((len(built), rise))
    if dropped:
        plan.warnings.append(f"curved bottoms: dropped {dropped} patch(es) the head would hit")
    region = np.zeros(grid.shape, bool)
    floor = np.full(grid.shape, np.nan)
    for pc in kept:
        region |= pc["cells"]
        plan.shells.extend(pc["shells"])
        plan.obstacles.append(pc["obstacle"])
        plan.waiting_layers += len(pc["waits"])
        for L, c in pc["clips"].items():
            plan.clips[L] = c if L not in plan.clips else as_multipolygon(shapely.union_all([plan.clips[L], c]))
        if params.interface and any(s.is_support for s in pc["shells"]):
            floor = np.where(pc["cells"], B - params.gap - params.interface_thickness, floor)
    plan.region = region
    if params.interface and np.isfinite(floor).any():
        plan.interface_floor = floor
    return plan


def _build(pl: _Planner, cells: list[np.ndarray], pid: int, check: bool = True) -> tuple[list[dict], set]:
    """The pieces of one underside, in print order; which of them the head would hit."""
    order = sorted(range(len(cells)), key=lambda i: (float(pl.B[cells[i]].max()), i))
    taken = dict(pl.taken)
    built, bad = [], set()
    done = np.zeros(pl.grid.shape, bool)
    for rank, i in enumerate(order):
        later = np.zeros(pl.grid.shape, bool)
        for j in order[rank + 1:]:
            later |= cells[j]
        pc = pl.piece(cells[i], pid + rank, taken, later, done)  # ids in print order (pieces after one layer)
        if pc is None:
            continue
        done |= cells[i]
        if check and pl.hits(pc, later):
            bad.add(i)
        built.append(pc)
    if built:
        built[-1]["_taken"] = taken
    return built, bad
