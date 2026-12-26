"""Exercise the first 0.30 mm of taper below the upstream cone boxes."""

import unittest

import numpy as np
from nonplanar_orca.solid_spiral.headguard import Measurements


def return_path(spacing):
    """Finish a graded return beside a bead printed 0.2 mm higher."""
    corners = np.array(
        [
            [0.0, 0.0, 1.4],
            [8.0, 0.0, 1.4],
            [8.0, 3.0, 1.4],
            [6.0, 3.0, 1.4],
            [4.0, 3.0, 1.2],
            [0.0, 3.0, 1.2],
            [0.0, spacing, 1.2],
        ]
    )
    pieces = []
    for a, b in zip(corners, corners[1:]):
        n = int(np.ceil(np.linalg.norm(a - b) / 0.10))
        pieces.append(np.linspace(a, b, n, endpoint=False))
    return np.vstack([*pieces, corners[-1]])


class TipTaper(unittest.TestCase):
    @staticmethod
    def screen(spacing, face=1.2):
        head = Measurements.read(
            {
                "head_check": "avoid",
                "curved_tops": {"tip_diameter": face},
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
        xyz = return_path(spacing)
        return head.screen(xyz, np.full(len(xyz) - 1, 0.4), 0.8)

    def test_dip_below_first_cone_box(self):
        # Flat face + bead = 0.80 mm. At 0.20 mm, taper adds about 0.14 mm.
        with self.assertRaisesRegex(ValueError, "nozzle taper"):
            self.screen(0.89)

    def test_wider_face_changes_clearance(self):
        self.assertEqual(self.screen(0.99)["prior_overlap_mm"], 0.0)
        with self.assertRaisesRegex(ValueError, "nozzle taper"):
            self.screen(0.99, face=1.4)

    def test_clear_segment_is_allowed(self):
        result = self.screen(1.10)
        self.assertEqual(result["prior_overlap_mm"], 0.0)
        self.assertLess(result["fresh_overlap_mm"], 0.115)
