"""Geometry acquisition and radial level sets. Units in millimeters.
AGPL-3.0-or-later. Experimental curved insert support, 2026-12-26.
"""

from math import pi

import numpy as np

from ..geometry.mesh import MeshSlicer
from ..geometry.raster import Grid, rasterize, sample

TAU = 2 * pi


def require(ok, why):
    if not ok:
        raise ValueError("Continuous Solid Spiral stopped. " + why)


def ease(t):
    t = np.clip(t, 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def smooth(v, w=3, cycle=False):
    if w < 1:
        return v
    q = np.arange(-w, w + 1)
    k = np.exp(-0.5 * (q / (w * 0.52)) ** 2)
    return np.convolve(np.pad(v, (w, w), mode="wrap" if cycle else "edge"), k / k.sum(), mode="valid")


def unit(a):
    return np.stack([np.cos(a), np.sin(a)], axis=-1)


def lookup(r, a):
    t = np.mod(a / TAU, 1) * len(r)
    i = t.astype(int) if hasattr(t, "astype") else int(t)
    return r[i % len(r)] + (t - i) * (r[(i + 1) % len(r)] - r[i % len(r)])


def radial(poly, ctr, angles):
    pts = np.asarray(poly.exterior.coords)[:-1] - ctr
    return np.interp(angles, np.arctan2(pts[:, 1], pts[:, 0]), np.linalg.norm(pts, axis=1), period=TAU)


def check_section(sl, h):
    g = sl.slice(h)
    require(g.is_valid and not g.is_empty, "No closed outline at Z%.3f." % h)
    p = max(g.geoms, key=lambda a: a.area)
    require(
        g.area - p.area < 0.015
        and sum(
            abs(
                float(
                    np.dot(np.asarray(r.coords)[:-1, 0], np.asarray(r.coords)[1:, 1])
                    - np.dot(np.asarray(r.coords)[1:, 0], np.asarray(r.coords)[:-1, 1])
                )
            )
            * 0.5
            for r in p.interiors
        )
        < 0.015,
        "Section has islands or holes at Z%.3f." % h,
    )
    require(p.area / p.convex_hull.area > 0.975, "Concave or divided section at Z%.3f." % h)
    return p


class Profile:
    """A single-valued surface measured from the original triangle positions."""

    def __init__(self, mesh, heights):
        lo, hi = mesh.bounds
        self.top = float(hi[2])
        self.size = hi - lo
        require(
            len(mesh.faces) <= 1100000 and len(mesh.faces) > 20,
            "Expected a closed triangulated insert below 1.1 M faces.",
        )
        require(
            np.all(np.isfinite(mesh.vertices)) and abs(lo[2]) < 0.015,
            "Place the insert upright on its flat bottom.",
        )
        require(
            np.all((self.size[:2] >= 12) & (self.size[:2] <= 48)) and 0.95 < self.top < 12,
            "Trial accepts 12–48 mm in X and Y and 0.95–12 mm in Z.",
        )
        require(max(self.size[:2]) / min(self.size[:2]) < 1.64, "Insert too elongated.")
        # Require oriented manifold edges. Euler count alone would accept a
        # damaged or disconnected mesh. Check the input before rasterization.
        F = np.asarray(mesh.faces, dtype=np.int64)
        nv = len(mesh.vertices)
        edges = F.ravel() * nv + F[:, [1, 2, 0]].ravel()
        twin = (edges % nv) * nv + edges // nv
        edges.sort()
        twin.sort()
        require(
            np.array_equal(edges, twin) and not (np.diff(edges) == 0).any(),
            "Open, non-manifold or misoriented mesh.",
        )
        used = np.unique(F)
        euler = len(used) - len(F) // 2
        del edges, twin
        # Require one connected surface independently of the Euler check.
        # Tiny extra closed shells can otherwise evade sparse section tests.
        labels = np.arange(nv)
        for _ in range(48):
            current = labels[F]
            low = current.min(axis=1)
            parent = labels.copy()
            for column in current.T:
                np.minimum.at(parent, column, low)
            labels = parent[parent]
            if labels[used].min() == labels[used].max():
                break
        else:
            require(False, "Separate shells or disconnected fragments. Use one continuous mesh.")
        del used, labels, current, parent, low
        g = Grid.around(*lo[:2], *hi[:2], 0.062, pad=0.186)
        H, N = rasterize(mesh, g, "top", chunk=100000)
        B, _ = rasterize(mesh, g, "bottom", chunk=100000)
        valid = np.isfinite(H)
        require(
            np.mean(valid) > 0.48
            and np.percentile(B[valid], 99.45) < 0.045
            and np.sum(valid & (B > 0.08)) * g.res**2 < 0.45,
            "The bottom must be flat and supported.",
        )
        X, Y = g.centers()
        # Check vertical folds or concealed features by integrating the
        # envelope against signed volume; ignore only raster edge noise.
        tri = mesh.vertices[F]
        vol = np.sum(np.einsum("ij,ij->i", tri[:, 0], np.cross(tri[:, 1], tri[:, 2]))) / 6
        est = float(H[valid].sum() * g.res**2)
        require(vol > 0 and abs(vol - est) < max(0.009 * vol, 0.45), "Overhang, internal void or invalid volume.")
        down = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])[:, 2]
        fold = float(-down[(tri[:, :, 2].min(axis=1) > 0.05) & (down < 0)].sum() * 0.5)
        sl = MeshSlicer(mesh)
        foot = check_section(sl, 0.32)
        if fold > 0.02 or euler != 2:
            # A tessellated vertical skirt can contain microscopic slivers.
            # Only tolerate these within a 0.15 mm band at its perimeter.
            import shapely

            mask = (tri[:, :, 2].min(axis=1) > 0.05) & (down < 0)
            xy = tri[mask, :, :2].mean(axis=1)
            inner_fold = -down[mask][shapely.contains_xy(foot.buffer(-0.15), *xy.T)].sum() * 0.5
            require(fold < 0.006 * foot.area and inner_fold < 0.008, "Underside or fold inside the part.")
            require(
                euler == 2
                or (
                    fold > 0.02
                    and float(np.sum(~valid & shapely.contains_xy(foot.buffer(-0.15), X, Y)) * g.res**2) < 0.01
                ),
                "Bore, separate shell or internal hole.",
            )

        del down, tri
        self.volume = float(vol)
        high = H >= self.top - 0.012
        require(np.any(high), "Peak is sharper than the raster.")
        self.C = np.array([np.mean(X[high]), np.mean(Y[high])])
        ctr = self.C
        require(
            np.linalg.norm(ctr - 0.5 * (lo[:2] + hi[:2])) < 0.225 * min(self.size[:2]),
            "Apex too far from the center.",
        )
        self.grid = g
        self.H = H
        require(self.top - self.height(ctr[None, :])[0] < 0.012, "Multiple peaks or a central depression.")
        self.foot = np.array(foot.bounds)
        self.a = np.arange(512) * TAU / 512
        self.d = unit(self.a)
        base_r = smooth(radial(foot, ctr, self.a), 2, True)
        require(base_r.min() > 4.5, "Narrow base or offset peak.")
        ray = np.arange(0, base_r.max() + 0.5, 0.024)
        P = ctr + ray[None, :, None] * self.d[:, None, :]
        h = self.height(P.reshape(-1, 2)).reshape(P.shape[:2])
        inner = ray[None, :] < base_r[:, None] - 0.24
        require(np.isfinite(h[inner]).all(), "Missing surface on radial profile.")
        # Unfiltered adverse motion identifies two-lobed and dimpled caps.
        clean = np.where(np.isfinite(h), h, 0.0)
        env = np.minimum.accumulate(clean, axis=1)
        loss = clean - env
        require(float(loss[inner].max()) < 0.052, "Multiple peaks, grooves or non-monotone slopes.")
        self.rr = ray
        self.dep = self.top - env
        self.br = base_r
        # Stable vertical-to-top break. Excludes isolated sub-nozzle edge flecks.
        inset = self.height(ctr + self.d * (base_r - 0.16)[:, None])
        self.rim = float(np.percentile(inset, 2.5))
        require(
            self.rim > 0.80 and self.top - self.rim > 0.17,
            "A vertical seating rim and a measurable curved face are required.",
        )
        require(
            (self.top - self.rim) / min(self.size[:2]) <= 0.225, "This dome is too steep for the current trial."
        )
        for z in [
            self.rim * 0.69,
            self.rim + (self.top - self.rim) * 0.43,
            self.rim + (self.top - self.rim) * 0.81,
        ]:
            section = check_section(sl, z)
            require(section.difference(foot.buffer(0.115)).area < 0.02, "Overhanging section.")
        require(
            np.max(abs(radial(check_section(sl, self.rim * 0.62), ctr, self.a) - base_r)) < 0.24,
            "Base sides must be nearly vertical.",
        )
        # Evaluate crown depth from the mesh, staying out of steep regions.
        depth = min(0.948, self.top - self.rim - 0.052)
        while depth > 0.125:
            m = H > self.top - depth - 0.01
            slope = float(np.percentile(np.degrees(np.arccos(np.clip(N[m], 0, 1))), 99.9))
            rad = self.radii(self.top - depth)
            # Check whether even the longest available radius can carry a
            # return to the intended support level. Reserve the same entry
            # footprint, center runout and height buffer used by grade().
            # Raise the join on compact domes rather than steepening the
            # ramp or allowing a larger unsupported height under the skin.
            reach = np.minimum(rad, base_r - 0.565).max()
            budget = 0.132 * max(0.0, reach - 0.935 - 1.76) + 0.114 - 0.013
            if slope < 12.9 and rad.min() > 3.6 and rad.max() < 1.75 * rad.min() and depth <= budget:
                break
            depth -= 0.025
        require(depth > 0.125 and rad.min() > 3.6, "No sufficiently broad and gentle single crown.")
        self.angle = slope
        self.join = self.top - depth
        self.depth = depth
        self.crown = np.minimum(self.radii(self.join), base_r - 0.565)
        require(self.crown.min() > 3.55, "Crown too narrow for this nozzle.")
        # Pick an existing Orca layer inside the straight skirt. Leave room
        # for several connected increasing wall passes, even on low caps.
        cut = min(self.rim - 0.045, self.join - 0.34)
        layers = np.array(heights)
        eligible = np.flatnonzero((layers > 0.53) & (layers <= cut + 0.00001))
        require(len(eligible) > 0, "Too little seating base.")
        self.base_index = int(eligible[-1])
        self.base = float(layers[self.base_index])
        # The sloping connector runs down one of the long radii. Very
        # similar directions prefer the front of the part.
        score = smooth(self.crown, 7, True) - 0.045 * self.crown.max() * np.sin(self.a)
        self.seam = float(self.a[np.argmax(score)])
        self.v = unit(self.seam)
        self.t = unit(self.seam + pi / 2)
        self.R = float(lookup(self.crown, self.seam))
        self.start = ctr + self.v * self.R
        self.info = dict(
            base_z=round(self.base, 5),
            join_z=round(self.join, 5),
            top_z=round(self.top, 5),
            peak_xy=ctr.round(3).tolist(),
            rim_sample_mm=round(self.rim, 3),
            cap_depth=round(depth, 4),
            slope_999_degrees=round(slope, 2),
            size_mm=self.size.round(3).tolist(),
            volume_mm3=round(float(vol), 3),
        )

    def height(self, p):
        return sample(self.H, self.grid, p[:, 0], p[:, 1])

    def radii(self, z):
        # Invert Z along all rays. Linear interpolation of a monotone profile.
        d = self.top - z
        vals = np.array([np.interp(d, h, self.rr) for h in self.dep])
        return smooth(np.minimum(vals, self.br), 3, True)
