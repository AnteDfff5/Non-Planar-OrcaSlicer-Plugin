"""Regression tests for spiral wall spacing and limited radial return travel."""

import unittest

import numpy as np
from nonplanar_orca.geometry.mesh import Mesh
from nonplanar_orca.solid_spiral.headguard import Measurements
from nonplanar_orca.solid_spiral.planning import plan
from nonplanar_orca.solid_spiral.profile import Profile

# Synthetic fixture for tests only. No printer measurements are supplied.
HEAD = Measurements.read(
    {
        "head_check": "avoid",
        "curved_tops": {"tip_diameter": 1.2},
        "clearance": {
            "angle_xpos": 12.0,
            "angle_xneg": 12.0,
            "angle_ypos": 12.0,
            "angle_yneg": 12.0,
            "envelope_radius": 60.0,
            "nozzle_height": 1.0,
            "gantry_height": 20.0,
        },
    }
)


def dome(width, depth, rise, skirt):
    """Closed elliptical paraboloid with a flat bottom. Dimensions in mm."""
    n = 192
    t = np.arange(n) * (2 * np.pi / n)
    edge = np.stack((width * np.cos(t), depth * np.sin(t)), axis=1) / 2
    xyz = [[0, 0, 0], [0, 0, skirt + rise]]
    triangles = []
    for k, r in enumerate(np.r_[1.0, np.arange(48, 0, -1) / 48]):
        h = 0.0 if k == 0 else skirt + rise * (1 - r**2)
        start = len(xyz)
        xyz.extend([[x, y, h] for x, y in edge * r])
        for i in range(n):
            a, b = start + i, start + (i + 1) % n
            if k == 0:
                triangles.append([0, b, a])
            else:
                triangles.extend([[a - n, b - n, b], [a - n, b, a]])
            if k == 48:
                triangles.append([1, a, b])
    return Mesh(np.asarray(xyz), np.asarray(triangles))


class AdaptiveWalls(unittest.TestCase):
    def checked(self, width, depth, rise, skirt):
        surface = Profile(dome(width, depth, rise, skirt), 0.2 + 0.12 * np.arange(100))
        _, rows = plan(surface, HEAD)
        info = surface.info
        self.assertLess(info["max_retreat_mm"], 0.61)
        self.assertLess(info["last_wall_step_mm"], 0.62)
        self.assertLess(info["deep_cells_fraction"], 0.045)
        self.assertLessEqual(info["crown_residual_max_mm"], 0.065)
        self.assertLessEqual(info["clearance"]["prior_overlap_mm"], 1e-7)
        self.assertLessEqual(info["clearance"]["fresh_overlap_mm"], 0.115)
        self.assertEqual(rows[-1][2][-1][0], "skin")
        return info

    def test_wide_shallow_crown_distributes_retreat(self):
        info = self.checked(32.0, 34.5, 0.33, 2.71)
        self.assertGreater(info["wall_redistribution_mm"], 0)
        self.assertLessEqual(info["wall_redistribution_mm"], 0.205)

    def test_short_return_raises_join(self):
        info = self.checked(18.8, 18.6, 1.14, 1.45)
        self.assertLess(info["cap_depth"], 0.948)
        self.assertLessEqual(info["under_peak_mm"], 0.12)

    def test_standard_crown_needs_no_inset(self):
        info = self.checked(18.0, 18.0, 0.84, 2.0)
        self.assertEqual(info.get("wall_redistribution_mm", 0), 0)

    def test_overlarge_correction_is_rejected(self):
        surface = Profile(dome(44.0, 43.0, 0.34, 2.0), 0.2 + 0.12 * np.arange(100))
        with self.assertRaisesRegex(ValueError, "half a bead"):
            plan(surface, HEAD)

    def test_steep_cap_still_rejected(self):
        with self.assertRaisesRegex(ValueError, "steep"):
            Profile(dome(18.0, 18.0, 6.0, 2.0), 0.2 + 0.12 * np.arange(100))


if __name__ == "__main__":
    unittest.main()
