"""Layer fields: non-planar layers as level sets of a scalar field phi(x, y, z).

1. Orca slices the object as usual, but the plugin replaces every layer's
   outline with the XY section of the level set ``phi = layer value``
   ("layer space"). XY stays real; only the height is reinterpreted.
2. Orca plans walls, infill, overhangs... in layer space.
3. Every toolpath point ``(x, y, phi)`` is mapped back to its real height by
   solving ``phi(x, y, z) = phi``, and its plastic is scaled to the real
   layer thickness.

Every field here has ``dphi/dz > 0`` (each vertical line crosses each layer
once) and ``phi <= z`` (the layers fit in the object's own layer stack: stock
Orca makes layers only up to the part's real height).

This module has the smooth fields (slant, conical, spherical, conformal, waves); cut
planes are in :mod:`.planes`.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .geometry.mesh import Mesh, MeshSlicer
from .geometry.raster import (Grid, binary_dilate, gaussian_smooth, label_components, max_filter_1d, max_filter_rect,
                              rasterize, sample)
from .waves import WavePattern



def _footprint_points(mesh: Mesh, n: int):
    """XY of the vertices, then of an n x n grid over the footprint's box."""
    v = mesh.vertices
    lo, hi = v[:, :2].min(axis=0), v[:, :2].max(axis=0)
    gx, gy = np.meshgrid(np.linspace(lo[0], hi[0], n), np.linspace(lo[1], hi[1], n))
    return np.concatenate([v[:, 0], gx.ravel()]), np.concatenate([v[:, 1], gy.ravel()])

class Field:
    """Base class: subclasses implement :meth:`phi` and :meth:`grad`."""

    #: True when slicing needs the mesh subdivided first (the map isn't affine)
    nonlinear: bool = True

    def phi(self, x, y, z) -> np.ndarray:
        raise NotImplementedError

    def grad(self, x, y, z) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        raise NotImplementedError

    def z_of(self, x, y, phi, **_) -> np.ndarray:
        raise NotImplementedError

    def thickness_factor(self, x, y, z) -> np.ndarray:
        """Plastic multiplier for a layer-space bead: the real vertical layer
        thickness per unit of phi, ``1 / (dphi/dz)``. The material between
        layers ``phi`` and ``phi + d`` over an XY area ``A`` is ``A d / phi_z``
        whatever the tilt, so a bead keeps its XY width and length and only
        scales by ``1 / phi_z``."""
        return 1.0 / np.maximum(self.grad(x, y, z)[2], 1e-6)

    def slope_deg(self, x, y, z) -> np.ndarray:
        """Tilt of the layer surface from horizontal, in degrees."""
        gx, gy, gz = self.grad(x, y, z)
        return np.degrees(np.arctan2(np.hypot(gx, gy), gz))

    def tilt_deg(self) -> float:
        """The steepest tilt of the layers (an upper bound is fine)."""
        return 0.0

    def slicer(self, mesh: Mesh, max_edge: float = 1.0):
        return FieldSlicer(self, mesh, max_edge)


class PlanarField(Field):
    nonlinear = False

    def phi(self, x, y, z):
        return np.asarray(z, dtype=float)

    def grad(self, x, y, z):
        z = np.asarray(z, dtype=float)
        return np.zeros_like(z), np.zeros_like(z), np.ones_like(z)

    def z_of(self, x, y, phi, **_):
        return np.asarray(phi, dtype=float)


class RampedField(Field):
    """``phi = z - s(z) g(x, y)``, ``g >= 0`` where it thickens, ``s`` ramping 0 -> 1.

    Flat layers below ``start``, fully shaped above ``start + ramp``. While
    morphing, a point with lift ``g`` gains ``g / ramp`` per mm, so its layers
    are ``1 / (1 - g / ramp)`` times thicker there: :meth:`ensure_monotonic`
    lengthens the ramp to keep that under a limit."""

    start: float = 1.0
    ramp: float = 5.0

    def g(self, x, y):
        raise NotImplementedError

    def g_grad(self, x, y):
        raise NotImplementedError

    def s(self, z):
        z = np.asarray(z, dtype=float)
        if self.ramp <= 0:
            return (z >= self.start).astype(float)
        return np.clip((z - self.start) / self.ramp, 0.0, 1.0)

    def s_d(self, z):
        z = np.asarray(z, dtype=float)
        if self.ramp <= 0:
            return np.zeros(z.shape)
        return np.where((z > self.start) & (z < self.start + self.ramp), 1.0 / self.ramp, 0.0)

    def phi(self, x, y, z):
        return np.asarray(z, dtype=float) - self.s(z) * self.g(x, y)

    def z_of(self, x, y, phi, **_):
        """Closed-form inverse (piecewise linear in z for a linear ramp)."""
        x, y, phi = np.broadcast_arrays(*(np.asarray(t, dtype=float) for t in (x, y, phi)))
        g = np.asarray(self.g(x, y), dtype=float)
        a, r = self.start, self.ramp
        if r <= 0:
            return np.where(phi <= a, phi, phi + g)
        k = g / r  # < 1 (ensure_monotonic)
        mid = (phi - a * k) / np.maximum(1.0 - k, 1e-9)
        return np.where(phi <= a, phi, np.where(phi >= a + r - g, phi + g, mid))

    def grad(self, x, y, z):
        gx, gy = self.g_grad(x, y)
        s = self.s(z)
        return -s * gx, -s * gy, 1.0 - self.s_d(z) * self.g(x, y)

    def _g_samples(self, mesh: Mesh, n: int = 161) -> np.ndarray:
        """g at the vertices and on a grid over the XY footprint (its extremes
        are often between vertices: a cone's apex over a box)."""
        return np.asarray(self.g(*_footprint_points(mesh, n)), dtype=float)

    def ensure_monotonic(self, mesh: Mesh, max_thickness_ratio: float = 1.6, min_thickness_ratio: float = 0.5) -> None:
        """Lengthen the ramp so morphing layers stay within
        [min, max] x the layer height (g > 0 thickens, g < 0 thins)."""
        if not len(mesh.vertices):
            return
        g = self._g_samples(mesh)
        gpos, gneg = float(max(g.max(), 0.0)), float(max(-g.min(), 0.0))
        need = 0.0
        if gpos > 0:
            need = gpos / (1.0 - 1.0 / max(max_thickness_ratio, 1.05))
        if gneg > 0:
            need = max(need, gneg / (1.0 / min(max(min_thickness_ratio, 0.05), 0.95) - 1.0))
        need *= 1.01  # a sampled extreme can sit a little under the true one
        if self.ramp < need:
            self.ramp = need


@dataclass
class SlantField(RampedField):
    """Planar layers tilted by ``angle``, sloping *down* towards ``direction``.

    ``direction`` (degrees, 0 = +X) is the way an overhang leans; tilting the
    layers down that way reduces the overhang by ``angle``. The layer at phi
    is ``z = phi + s * (d_max - d) tan(angle)``, ``d`` the coordinate along
    ``direction``. Past the part's far side (``d < d_min``) the layers stay
    level: a tilted surface extended sideways would keep rising (travels from
    a neighbour 140 mm away climbed to 175 mm over a 20 mm part)."""

    start: float = 2.0
    ramp: float = 0.0
    angle: float = 15.0
    direction: float = 0.0
    d_max: float = 0.0  # set by fit()
    d_min: float = -math.inf

    def _u(self):
        a = math.radians(self.direction)
        return math.cos(a), math.sin(a)

    def _d(self, x, y):
        ux, uy = self._u()
        return np.asarray(x, dtype=float) * ux + np.asarray(y, dtype=float) * uy

    def g(self, x, y):
        span = self.d_max - self.d_min
        return np.clip(self.d_max - self._d(x, y), 0.0, span) * math.tan(math.radians(self.angle))

    def g_grad(self, x, y):
        ux, uy = self._u()
        t = math.tan(math.radians(self.angle))
        d = self._d(x, y)
        live = (d < self.d_max) & (d > self.d_min)
        return np.where(live, -ux * t, 0.0), np.where(live, -uy * t, 0.0)

    def fit(self, mesh: Mesh, max_thickness_ratio: float = 1.6) -> "SlantField":
        v = mesh.vertices
        if len(v):
            d = self._d(v[:, 0], v[:, 1])
            self.d_max, self.d_min = float(d.max()), float(d.min())
        self.ensure_monotonic(mesh, max_thickness_ratio)
        return self

    def tilt_deg(self) -> float:
        return float(self.angle)


@dataclass
class ConicalField(RampedField):
    """Cone-shaped layers around a vertical axis at ``center``.

    ``outward``: layers fall away from the axis (a tent), for overhangs that
    grow outwards (mushrooms, flared rims). Inward: layers rise away from the
    axis (a bowl), for overhangs that grow inwards (domes closing over a
    cavity). Beyond the part's radius ``r_max`` both stay level."""

    start: float = 1.0
    ramp: float = 0.0
    angle: float = 20.0
    center: tuple[float, float] = (0.0, 0.0)
    outward: bool = True
    r_max: float = math.inf  # set by fit()

    def _r(self, x, y):
        return np.hypot(np.asarray(x, dtype=float) - self.center[0], np.asarray(y, dtype=float) - self.center[1])

    def g(self, x, y):
        r = np.minimum(self._r(x, y), self.r_max)
        depth = (self.r_max - r) if self.outward else r
        return np.maximum(depth, 0.0) * math.tan(math.radians(self.angle))

    def g_grad(self, x, y):
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        r = np.maximum(self._r(x, y), 1e-9)
        t = math.tan(math.radians(self.angle)) * (-1.0 if self.outward else 1.0)
        live = r < self.r_max
        return np.where(live, t * (x - self.center[0]) / r, 0.0), np.where(live, t * (y - self.center[1]) / r, 0.0)

    def fit(self, mesh: Mesh, max_thickness_ratio: float = 1.6) -> "ConicalField":
        v = mesh.vertices
        if len(v):
            self.r_max = float(np.max(self._r(v[:, 0], v[:, 1])))
        self.ensure_monotonic(mesh, max_thickness_ratio)
        return self

    def tilt_deg(self) -> float:
        return float(self.angle)



@dataclass
class SphericalField(RampedField):
    """Layers shaped like a sphere cap around a vertical axis at ``center``.

    ``outward`` (dome): the layers are highest on the axis and fall away from it, for overhangs that
    grow outwards (mushroom caps, bells, lamp shades). Inward (bowl): lowest on the axis, for overhangs
    growing inwards (the closing top of a hollow dome). Unlike a cone there is no point on the axis:
    the layers are level there and lean more towards the rim. Where the sphere would get steeper than
    ``max_slope`` they carry on as its tangent cone, so no layer leans more than that; beyond the
    part's radius ``r_max`` they stay level. A 3-axis version of spherical slicing (stacked caps of one
    sphere, not onion shells: those need a tilting nozzle)."""

    start: float = 1.0
    ramp: float = 0.0
    radius: float = 60.0  # mm, the sphere's radius (fit() can choose it)
    max_slope: float = 30.0  # deg
    center: tuple[float, float] = (0.0, 0.0)
    outward: bool = True
    r_max: float = math.inf  # set by fit()

    def _r(self, x, y):
        return np.hypot(np.asarray(x, dtype=float) - self.center[0], np.asarray(y, dtype=float) - self.center[1])

    @property
    def r_tangent(self) -> float:
        """Where the sphere reaches ``max_slope``; a cone beyond."""
        return self.radius * math.sin(math.radians(min(max(self.max_slope, 0.1), 89.0)))

    def _p(self, r):
        """Drop of the cap below its top at radius ``r`` (grows with r)."""
        r = np.asarray(r, dtype=float)
        R, rt = self.radius, self.r_tangent
        pt = R - math.sqrt(max(R * R - rt * rt, 0.0))
        sph = R - np.sqrt(np.maximum(R * R - np.minimum(r, rt) ** 2, 0.0))
        return np.where(r <= rt, sph, pt + (r - rt) * math.tan(math.radians(self.max_slope)))

    def _dp(self, r):
        r = np.asarray(r, dtype=float)
        R, rt = self.radius, self.r_tangent
        inner = np.minimum(r, rt)
        return np.where(r <= rt, inner / np.sqrt(np.maximum(R * R - inner ** 2, 1e-12)),
                        math.tan(math.radians(self.max_slope)))

    def g(self, x, y):
        r = np.minimum(self._r(x, y), self.r_max)
        if self.outward:
            return np.maximum(self._p(self.r_max) - self._p(r), 0.0)
        return self._p(r)

    def g_grad(self, x, y):
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        r = self._r(x, y)
        rr = np.maximum(r, 1e-9)
        d = self._dp(r) * (-1.0 if self.outward else 1.0)
        live = r < self.r_max
        return np.where(live, d * (x - self.center[0]) / rr, 0.0), np.where(live, d * (y - self.center[1]) / rr, 0.0)

    def fit(self, mesh: Mesh, max_thickness_ratio: float = 1.6, radius: float | None = None) -> "SphericalField":
        """``radius`` None or <= 0: the sphere that reaches ``max_slope`` right at the part's edge
        (the most curve the head allows over the whole part)."""
        v = mesh.vertices
        if len(v):
            self.r_max = float(np.max(self._r(v[:, 0], v[:, 1])))
        if radius is None or radius <= 0:
            if math.isfinite(self.r_max) and self.r_max > 0:
                self.radius = self.r_max / math.sin(math.radians(min(max(self.max_slope, 0.5), 89.0)))
        else:
            self.radius = float(radius)
        self.ensure_monotonic(mesh, max_thickness_ratio)
        return self

    def tilt_deg(self) -> float:
        r = min(self.r_max, self.r_tangent) if math.isfinite(self.r_max) else self.r_tangent
        return float(math.degrees(math.atan(float(self._dp(r)))))

@dataclass
class WaveField(RampedField):
    """Whole-object waves: ``phi = z - s(z) A (1 + w(x, y))``, flat below ``start``."""

    start: float = 1.0
    ramp: float = 0.0
    wave: WavePattern | None = None

    def g(self, x, y):
        return self.wave.amplitude * (1.0 + self.wave.unit(x, y))

    def g_grad(self, x, y):
        gx, gy = self.wave.unit_grad(x, y)
        return self.wave.amplitude * gx, self.wave.amplitude * gy

    def tilt_deg(self) -> float:
        return float(math.degrees(math.atan(self.wave.amplitude * self.wave.k)))

    def fit(self, mesh: Mesh, max_thickness_ratio: float = 1.6) -> "WaveField":
        self.ensure_monotonic(mesh, max_thickness_ratio)
        return self


@dataclass
class ConformalField(RampedField):
    """Layers that morph from flat into copies of the part's top surface.

    ``g(x, y)`` is the top's height above its lowest point, slope-limited (so
    the head can follow) and smoothed. Above ``start + ramp`` every layer is
    the top shifted down: the top is flat in layer space, Orca plans normal
    top layers, and they print following the curve. Where the top is steeper
    than ``max_angle`` the layers stay under it (see :func:`conformal_notes`)."""

    start: float = 0.0
    ramp: float = 0.0
    grid: Grid | None = None
    G: np.ndarray | None = None  # slope-limited lift map (mm)
    max_angle: float = 25.0
    foot: np.ndarray | None = None  # grid cells under the part
    top_H: np.ndarray | None = field(default=None, repr=False, compare=False)  # the part's top
    shape: np.ndarray | None = field(default=None, repr=False, compare=False)  # the lift map before the offset
    rel: np.ndarray | None = field(default=None, repr=False, compare=False)  # the top above its own area's lowest point
    patch: np.ndarray | None = field(default=None, repr=False, compare=False)  # each top cell's area (see _top_patches)

    def _g_samples(self, mesh: Mesh, n: int = 161) -> np.ndarray:
        """g where the part is (a round part's bounding-box corners mean nothing)."""
        if self.foot is None:
            return super()._g_samples(mesh, n)
        xs, ys = _footprint_points(mesh, n)
        keep = np.isfinite(sample(np.where(self.foot, 1.0, np.nan), self.grid, xs, ys))
        keep[: len(mesh.vertices)] = True
        return np.asarray(self.g(xs[keep], ys[keep]), dtype=float)

    def g(self, x, y):
        v = sample(self.G, self.grid, x, y, fill=0.0)
        return np.where(np.isfinite(v), v, 0.0)

    def g_grad(self, x, y):
        h = 0.5 * self.grid.res
        x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
        return (self.g(x + h, y) - self.g(x - h, y)) / (2 * h), (self.g(x, y + h) - self.g(x, y - h)) / (2 * h)

    def tilt_deg(self) -> float:
        return float(self.max_angle)

    @staticmethod
    def build(mesh: Mesh, start: float | None = None, max_angle: float = 25.0, resolution: float = 0.25,
              max_thickness_ratio: float = 1.6, min_thickness_ratio: float = 0.5, smooth: float = 0.35,
              top: float | None = None, head=None, head_at=None, head_reach: float = 2.5) -> "ConformalField":
        """Fit to a part: the lift map from its top, offset so the morph
        thickens high areas and thins low ones within the given ratios.

        Each top is measured from its own lowest point (R91): tops that walls
        separate (a step, a boss, pillars) are followed each on its own level,
        and flat tops are held exactly flat. One lift map for the whole part
        bent a flat top beside a rounded edge or a step, and a tall top beside
        a low one, to keep the slope limit.

        With ``head`` (a ``HeadEnvelope``: the head check set to avoid) the
        layers also keep under what that head clears: a point of a layer may
        stand at most a head box's clearance over any point printed from which
        that box reaches over it. Near the nozzle its cone allows the slope
        limit; further out the heater block and fan duct allow less. With
        ``head_at`` (x, y points: where the head check found the head in the
        print) only the nozzle positions within ``head_reach`` mm of them are
        held so: the rest is followed as before (a low area still in the ramp
        leans less than its lift map, so the head clears more there)."""
        lo, hi = mesh.bounds
        top = float(hi[2]) if top is None else float(top)
        grid = Grid.around(lo[0], lo[1], hi[0], hi[1], resolution, pad=4 * resolution)
        H, _ = rasterize(mesh, grid, "top")
        foot = np.isfinite(H)
        if not foot.any():
            raise ValueError("conformal layers: the part has no top")
        res = grid.res
        tan_a = math.tan(math.radians(max_angle))
        rel, walls, flat, patch, curved_lows = _top_patches(mesh, grid, H, foot, max_angle)
        at = foot
        if head is not None and head_at is not None:  # only where the head was found in the print
            pts = np.asarray(head_at, dtype=float).reshape(-1, 2)
            near = np.zeros(foot.shape, dtype=bool)
            if len(pts):
                i, j = grid.cell_of(pts[:, 0], pts[:, 1])
                near[j, i] = True
                near = binary_dilate(near, max(1, int(round(head_reach / res))))
            at = foot & near
        boxes = _head_boxes(head, res, tan_a, float(np.ptp(H[foot]))) if head is not None and at.any() else ()
        lim = _Limits(res, tan_a, at, boxes)
        pins, floor = _flat_pins(rel, flat, H, lim)
        rel0, rel = rel, np.where(flat, pins, rel)  # a flat top lifted as a whole is still followed (no easing)
        want = np.where(flat, pins, np.maximum(rel, floor))
        want = np.where(foot & ~walls, want, np.inf)  # outside the part and on walls nothing limits the slope
        G = lim.below(want)
        if smooth > 0:  # flat tops stay exact
            soft = gaussian_smooth(np.where(np.isfinite(G), G, 0.0), smooth / res, mask=foot & ~walls)
            G = lim.below(np.where(foot & ~walls, np.where(flat, G, np.maximum(soft, floor)), np.inf))
        if (foot & walls).any():  # a steep side between two tops: as level as the tops beside it allow
            low = -lim.below(np.where(foot & ~walls, -G, np.inf), mirror=True)
            G = np.where(foot & walls, np.clip(0.0, low, G), G)
        # past the edge it carries on from the edge (samples at the edge blend with it): from the walls too, which
        # the limits above leave free (beside a wall at the edge it came from the far top: 4.9 mm next to 0)
        G = np.where(foot, G, _slope_limit(np.where(foot & np.isfinite(G), G, np.inf), res, tan_a))
        G = np.where(np.isfinite(G), G, 0.0)
        head_eased = None
        if lim.boxes:  # where the head, not the slope limit, keeps the layers off the top
            free = _Limits(res, tan_a, foot)
            p0, f0 = _flat_pins(rel0, flat, H, free)
            ref = free.below(np.where(foot & ~walls, np.where(flat, p0, np.maximum(rel0, f0)), np.inf))
            head_eased = foot & ~walls & ~flat & (np.abs(ref - G) > 0.15)
        g0 = float(G[foot].min())
        G, rel = G - g0, rel - g0
        gmax = float(G[foot].max())
        a = 1.0 - 1.0 / max(max_thickness_ratio, 1.05)  # thickening per mm of ramp
        b = 1.0 / min(max(min_thickness_ratio, 0.05), 0.95) - 1.0  # thinning per mm of ramp
        f = ConformalField(grid=grid, G=G - gmax * b / (a + b), max_angle=max_angle, foot=foot)  # shortest ramp
        f.top_H, f.shape, f.rel, f.patch = H, G.copy(), np.where(foot, rel, np.nan), patch
        f.head_eased, f.head_name = head_eased, (getattr(head, "name", None) if head is not None else None)
        f.ensure_monotonic(mesh, max_thickness_ratio, min_thickness_ratio)
        low = min(curved_lows) if curved_lows else float(H[foot].min())  # flat tops need no ramp under them
        f.start = float(max(1.0, low - f.ramp) if start is None else start)  # conformal by the lowest curved top
        v = mesh.subdivided(2.0).vertices
        excess = float(np.max(f.phi(v[:, 0], v[:, 1], v[:, 2]))) - top
        if excess > 1e-6:  # must fit in Orca's layer stack: pull everything down (thickens, never thins)
            f.G = f.G + excess
            f.ramp = 0.0
            f.ensure_monotonic(mesh, max_thickness_ratio, min_thickness_ratio)
        return f


def _flat_pins(rel: np.ndarray, flat: np.ndarray, H: np.ndarray, lim: "_Limits", passes: int = 20):
    """Each flat top's lift (one value: it stays flat) and the lowest lift around them that leaves them flat.

    A flat top is held at its height above its top's lowest point. Where two flat tops lie too close for the
    slope limit (the floor of a hole inside a flat ring), the lower one is lifted as a whole to the other's
    reach: it stays flat, and the upper one isn't bent down to it."""
    if not flat.any():
        return np.full(rel.shape, -np.inf), np.full(rel.shape, -np.inf)
    lab, n = _flat_labels(flat, H)
    pins = np.where(flat, rel, -np.inf)
    for _ in range(passes):
        floor = lim.above(pins)
        top = np.full(n + 1, -np.inf)
        np.maximum.at(top, lab[flat], floor[flat])
        new = np.where(flat, top[lab], -np.inf)
        if np.allclose(np.where(flat, new, 0.0), np.where(flat, pins, 0.0), atol=1e-6):
            break
        pins = new
    return pins, lim.above(pins)


class _Limits:
    """How steep a lift map may be: the slope limit, and with a head, what its boxes clear (``_head_boxes``)."""

    def __init__(self, res: float, tan_a: float, foot: np.ndarray, boxes=()):
        self.res, self.tan_a, self.foot, self.boxes = res, tan_a, foot, list(boxes)

    def below(self, G: np.ndarray, mirror: bool = False, rounds: int = 30) -> np.ndarray:
        """The largest map <= G within the limits (``mirror``: for -G, i.e. the smallest map >= G, negated)."""
        out = _slope_limit(G, self.res, self.tan_a)
        if not self.boxes:
            return out
        for _ in range(rounds):
            nxt = _slope_limit(_head_limit(out, self.foot, self.boxes, mirror), self.res, self.tan_a)
            if np.allclose(nxt, out, atol=1e-6):
                return nxt
            out = nxt
        return out

    def above(self, P: np.ndarray) -> np.ndarray:
        """The smallest map >= P within the limits."""
        return -self.below(-P, mirror=True)


def _head_boxes(head, res: float, tan_a: float, relief: float) -> list:
    """The head's boxes that can limit a lift map: ``(kind, cells, clearance)``, as the head check reads them
    (``collision.ClearanceMap``), leaving out those the slope limit or the part's height keep clear anyway."""
    out: dict = {}
    lm = head.lateral_margin
    for b in head.boxes:
        lo_x, lo_y, hi_x, hi_y = b.min[0] - lm, b.min[1] - lm, b.max[0] + lm, b.max[1] + lm
        thr = b.min[2] - (0.0 if b.nozzle else head.margin)
        corners = [(lo_x, lo_y), (lo_x, hi_y), (hi_x, lo_y), (hi_x, hi_y)]
        far = max(math.hypot(cx, cy) for cx, cy in corners)
        if far <= head.allowance_radius + 1e-9:
            thr = max(thr, head.allowance_height)
        if thr >= relief + 1e-6:
            continue  # the whole top rises less than its clearance
        if b.infinite_x or b.infinite_y:
            kind = "row" if b.infinite_x and not b.infinite_y else "col" if b.infinite_y and not b.infinite_x else "all"
            key = (kind, int(math.floor(lo_y / res)), int(math.ceil(hi_y / res)), int(math.floor(lo_x / res)),
                   int(math.ceil(hi_x / res)))
        else:
            if tan_a * far * 1.09 <= thr:  # within the slope limit (8-neighbour steps: up to 8 % longer)
                continue
            key = ("box", int(math.floor(lo_x / res)), int(math.ceil(hi_x / res)), int(math.floor(lo_y / res)),
                   int(math.ceil(hi_y / res)))
        if key not in out or thr < out[key]:
            out[key] = thr
    return sorted(out.items(), key=lambda kv: kv[1])


def _head_limit(G: np.ndarray, foot: np.ndarray, boxes: list, mirror: bool = False) -> np.ndarray:
    """One pass: a point may stand at most a box's clearance over each point printed (``foot``) from which that
    box reaches over it. ``mirror`` bounds -G the other way: each printed point at most a clearance under every
    point its boxes reach over (the smallest map over given values)."""
    out = G.copy()
    for (kind, a, b, c, d), thr in boxes:
        if mirror:  # bound the printed points by everything their boxes cover
            src = out
            if kind == "box":
                low = -max_filter_rect(-src, a, b, c, d, fill=-np.inf)
            elif kind == "row":
                low = np.broadcast_to(-max_filter_1d(-src.min(axis=1), a, b, axis=0, fill=-np.inf)[:, None], G.shape)
            elif kind == "col":
                low = np.broadcast_to(-max_filter_1d(-src.min(axis=0), c, d, axis=0, fill=-np.inf)[None, :], G.shape)
            else:
                low = np.full(G.shape, float(src.min()))
            out = np.where(foot, np.minimum(out, low + thr), out)
        else:  # bound every point by the printed points whose boxes cover it
            src = np.where(foot, out, np.inf)
            if kind == "box":
                low = -max_filter_rect(-src, -b, -a, -d, -c, fill=-np.inf)
            elif kind == "row":
                low = np.broadcast_to(-max_filter_1d(-src.min(axis=1), -b, -a, axis=0, fill=-np.inf)[:, None], G.shape)
            elif kind == "col":
                low = np.broadcast_to(-max_filter_1d(-src.min(axis=0), -d, -c, axis=0, fill=-np.inf)[None, :], G.shape)
            else:
                low = np.full(G.shape, float(src.min()))
            out = np.minimum(out, low + thr)
    return out


def _slope_limit(G: np.ndarray, res: float, tan_a: float, iterations: int = 400) -> np.ndarray:
    """The largest function <= G with slope at most ``tan_a`` (8-neighbour min-plus passes)."""
    out = G.astype(float).copy()
    d1, d2 = tan_a * res, tan_a * res * math.sqrt(2.0)
    for _ in range(iterations):
        prev = out
        p = np.pad(out, 1, mode="edge")
        out = np.minimum(out, np.minimum.reduce([
            p[1:-1, :-2] + d1, p[1:-1, 2:] + d1, p[:-2, 1:-1] + d1, p[2:, 1:-1] + d1,
            p[:-2, :-2] + d2, p[:-2, 2:] + d2, p[2:, :-2] + d2, p[2:, 2:] + d2]))
        if np.allclose(out, prev):
            break
    return out


def _wall_cells(mesh: Mesh, grid: Grid, H: np.ndarray, steep_deg: float = 80.0, tol: float = 0.05) -> np.ndarray:
    """Cells a wall of the part (faces steeper than ``steep_deg``) crosses where it rises to the top there:
    a step, the side of a boss, the steep side of a branch. Walls under an overhang don't count."""
    V, F = np.asarray(mesh.vertices, dtype=float), np.asarray(mesh.faces, dtype=np.int64)
    walls = np.zeros(H.shape, dtype=bool)
    if not len(F):
        return walls
    T = V[F]
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    nn = np.linalg.norm(n, axis=1)
    keep = (nn > 1e-12) & (np.abs(n[:, 2]) < math.cos(math.radians(steep_deg)) * np.maximum(nn, 1e-12))
    T = T[keep]
    if not len(T):
        return walls
    zmax = T[:, :, 2].max(axis=1)
    a = T[:, [0, 1, 2], :2].reshape(-1, 2)
    b = T[:, [1, 2, 0], :2].reshape(-1, 2)
    ztop = np.repeat(zmax, 3)
    length = np.hypot(*(b - a).T)
    k = np.ceil(length / (0.5 * grid.res)).astype(np.int64) + 1
    k = np.minimum(k, 4000)
    edge = np.repeat(np.arange(len(a)), k)
    first = np.cumsum(k) - k
    t = (np.arange(int(k.sum())) - first[edge]) / np.maximum(k[edge] - 1, 1)
    p = a[edge] + (b[edge] - a[edge]) * t[:, None]
    i, j = grid.cell_of(p[:, 0], p[:, 1])
    h = H[j, i]
    hit = np.isfinite(h) & (ztop[edge] >= h - tol)
    walls[j[hit], i[hit]] = True
    return walls


def _nearest_patch(lab: np.ndarray, foot: np.ndarray, H: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Each unlabelled cell of the top joins the neighbouring top nearest its own height, growing out one
    cell at a time. Returns the labels and, per cell, how far it was from that neighbour's height (0 for
    the cells already labelled)."""
    out, gap = lab.copy(), np.zeros(H.shape)
    ny, nx = out.shape
    for _ in range(2 * max(ny, nx)):
        todo = foot & (out == 0)
        if not todo.any():
            break
        best, best_lab = np.full(H.shape, np.inf), np.zeros_like(out)
        for dj in (-1, 0, 1):
            for di in (-1, 0, 1):
                if dj == 0 and di == 0:
                    continue
                nb_lab, nb_h = np.zeros_like(out), np.full(H.shape, np.nan)
                ys, yd = slice(max(0, -dj), ny - max(0, dj)), slice(max(0, dj), ny - max(0, -dj))
                xs, xd = slice(max(0, -di), nx - max(0, di)), slice(max(0, di), nx - max(0, -di))
                nb_lab[ys, xs], nb_h[ys, xs] = out[yd, xd], H[yd, xd]
                with np.errstate(invalid="ignore"):
                    d = np.abs(H - nb_h)
                take = todo & (nb_lab > 0) & (d < best)
                best[take], best_lab[take] = d[take], nb_lab[take]
        grew = todo & (best_lab > 0)
        if not grew.any():
            break
        out[grew], gap[grew] = best_lab[grew], best[grew]
    return out, gap

def _top_patches(mesh: Mesh, grid: Grid, H: np.ndarray, foot: np.ndarray, max_angle: float = 25.0,
                 flat_deg: float = 1.0, min_flat: float = 4.0, min_area: float = 1.0, curved: float = 0.05):
    """The part's tops: the top surface split where walls (steeper than 45 deg, or 15 deg past the layers'
    limit) rise through it, each top measured from its own lowest point. Gentler slopes don't split it: the
    layers follow them as far as the limit lets them.

    Returns ``(rel, walls, flat, patch, curved_lows)``: every cell's height above its top's lowest point
    (a cell on a wall counts from the top beside it nearest its height), the cells on the wall faces
    themselves (no top: the layers there only keep the slope limit), the cells of flat tops (level within
    ``flat_deg``, ``min_flat`` mm2 or more, held exactly), each cell's top label and the lowest point of
    every top that isn't flat."""
    res = grid.res
    steep = max(45.0, max_angle + 15.0)
    walls = foot & _wall_cells(mesh, grid, H, steep_deg=steep)
    jump = 2.0 * res * math.tan(math.radians(steep))  # the top drops at an edge with no wall under it (an overhang)
    for ax in (0, 1):
        d = np.abs(np.diff(np.where(foot, H, np.nan), axis=ax))
        big = np.nan_to_num(d, nan=0.0) > jump
        if ax == 0:
            walls[:-1] |= big
            walls[1:] |= big
        else:
            walls[:, :-1] |= big
            walls[:, 1:] |= big
    walls &= foot
    lab, n = label_components(foot & ~walls)
    base = np.zeros(n + 1)
    curved_lows = []
    for k in range(1, n + 1):
        sel = lab == k
        if sel.sum() * res * res < min_area:  # a speck between walls: it counts from its neighbour
            lab[sel] = 0
            continue
        base[k] = float(H[sel].min())
        if float(H[sel].max()) - base[k] > curved:
            curved_lows.append(base[k])
    patch, gap = _nearest_patch(lab, foot, H)
    on_wall = walls & (gap > 1.5 * res * math.tan(math.radians(max_angle)))  # the wall face itself: not a top
    ref = np.where(patch > 0, base[patch], float(H[foot].min()))
    rel = np.where(foot, H - ref, 0.0)
    Hn = np.where(foot & ~walls, H, np.nan)  # level with its neighbours on the same top (walls and the edge aside)
    pad = np.pad(Hn, 1, constant_values=np.nan)
    near = np.stack([pad[1 + dj:pad.shape[0] - 1 + dj, 1 + di:pad.shape[1] - 1 + di]
                     for dj in (-1, 0, 1) for di in (-1, 0, 1)])
    with np.errstate(invalid="ignore"):
        rise = np.fmax.reduce(near, axis=0) - np.fmin.reduce(near, axis=0)
    level = foot & ~walls & (np.nan_to_num(rise, nan=np.inf) <= 2.0 * res * math.tan(math.radians(flat_deg)))
    flab, m = label_components(level)
    flat = np.zeros(H.shape, dtype=bool)
    for k in range(1, m + 1):
        sel = flab == k
        if sel.sum() * res * res >= min_flat and float(np.ptp(H[sel])) < 0.05:
            flat |= sel
    flat = _grow_flat(flat, foot, H)
    return rel, on_wall & ~flat, flat, patch, curved_lows


def _flat_labels(flat: np.ndarray, H: np.ndarray, tol: float = 0.05) -> tuple[np.ndarray, int]:
    """The flat tops one by one: two that touch across a drop (a ring round a hole and the hole's floor) stay
    apart. A cell beside a drop joins the flat top beside it at its own height."""
    Hf = np.where(flat, H, np.nan)
    pad = np.pad(Hf, 1, constant_values=np.nan)
    steps = ((-1, 0), (1, 0), (0, -1), (0, 1))

    def nb(a, dj, di):
        return a[1 + dj:a.shape[0] - 1 + dj, 1 + di:a.shape[1] - 1 + di]

    edge = np.zeros(flat.shape, dtype=bool)
    with np.errstate(invalid="ignore"):
        for dj, di in steps:
            edge |= np.abs(Hf - nb(pad, dj, di)) > tol
    lab, n = label_components(flat & ~edge)
    for _ in range(2):
        pl = np.pad(lab, 1)
        with np.errstate(invalid="ignore"):
            for dj, di in steps:
                take = flat & (lab == 0) & (nb(pl, dj, di) > 0) & (np.abs(Hf - nb(pad, dj, di)) <= tol)
                lab = np.where(take, nb(pl, dj, di), lab)
    rest = flat & (lab == 0)
    if rest.any():
        more, m = label_components(rest)
        lab, n = np.where(rest, more + n, lab), n + m
    return lab, n


def _grow_flat(flat: np.ndarray, foot: np.ndarray, H: np.ndarray, tol: float = 0.02, rings: int = 2) -> np.ndarray:
    """Flat tops with their rim: a cell beside a wall, a drop or a slope is part of the flat top when its top is
    level with it (the test above looks at the neighbours and leaves the rim out)."""
    for _ in range(rings):
        lab, m = _flat_labels(flat, H, tol)
        if not m:
            break
        n = np.bincount(lab[flat], minlength=m + 1)
        level = np.bincount(lab[flat], weights=H[flat], minlength=m + 1) / np.maximum(n, 1)
        pad = np.pad(lab, 1)
        out = flat.copy()
        for dj in (-1, 0, 1):
            for di in (-1, 0, 1):
                nb = pad[1 + dj:pad.shape[0] - 1 + dj, 1 + di:pad.shape[1] - 1 + di]
                with np.errstate(invalid="ignore"):
                    out |= foot & (nb > 0) & (np.abs(H - level[nb]) < tol)
        if (out == flat).all():
            break
        flat = out
    return flat


class FieldSlicer:
    """Slices the layer-space image of a mesh, ``T(p) = (x, y, phi(p))``."""

    def __init__(self, fld: Field, mesh: Mesh, max_edge: float = 1.0):
        m = mesh.subdivided(max_edge) if fld.nonlinear else mesh
        self.mesh_phi = m.mapped(lambda v: np.stack([v[:, 0], v[:, 1], fld.phi(v[:, 0], v[:, 1], v[:, 2])], 1))
        self._slicer = MeshSlicer(self.mesh_phi)
        self.overlaps: list[float] = []

    def slice(self, phi: float):
        return self._slicer.slice(phi)
