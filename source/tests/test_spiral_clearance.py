"""Numerical checks for the swept nozzle. AGPL-3.0-or-later."""

import unittest

import numpy as np
from nonplanar_orca.solid_spiral.clearance import _pair_peak, check_path


def _path(a, w=0.4, base=0.2, **kw):
    return check_path(a, np.full(len(a) - 1, w), base, **kw)


class TipSweep(unittest.TestCase):
    def test_nondecreasing(self):
        a = [[0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 0, 1], [1, 0, 1.2]]
        report = _path(a)
        self.assertEqual(report["candidate_pairs"], 0)
        self.assertEqual(report["fresh_contact_segments"], 0)
        self.assertEqual(report["prior_overlap_mm"], 0.0)

    def test_fresh_only(self):
        a = [[0, 0, 1], [0.5, 0, 0.95], [1, 0, 0.9], [2, 0, 0.8]]
        report = _path(a)
        self.assertAlmostEqual(report["fresh_overlap_mm"], 0.08)
        self.assertAlmostEqual(report["max_global_drop_mm"], 0.20)
        self.assertAlmostEqual(report["min_body_gap_mm"], 0.80)
        self.assertEqual(report["prior_overlap_mm"], 0.0)
        self.assertAlmostEqual(_path(a, tip_radius=0.45)["fresh_overlap_mm"], 0.065)

    def test_drop_with_no_global_contact(self):
        # Plenty of lateral separation, but the whole-body assumption fails.
        with self.assertRaisesRegex(ValueError, "Tool body"):
            _path([[0, 0, 2], [10, 0, 1.099]])

    def test_decline(self):
        with self.assertRaisesRegex(ValueError, "decline|descends"):
            _path([[0, 0, 2], [1, 0, 1.8499]])

    def test_fresh_rejected(self):
        with self.assertRaisesRegex(ValueError, "Fresh trail"):
            _path([[0, 0, 2], [2, 0, 1.704]])

    def test_same_level_touch_allowed(self):
        a = [[0, 0, 1], [0.5, 0, 1], [3, 0, 1], [3, 1, 1], [3, 3, 0.8], [3, 4, 0.8]]
        self.assertEqual(_path(a)["prior_overlap_mm"], 0.0)

    def test_older_bead(self):
        with self.assertRaisesRegex(ValueError, "older material"):
            _path([[0, 0, 1], [1, 0, 1], [0, 0, 0.9]])

    def test_clear_and_nearly_tangent(self):
        # Earlier strand runs along y=0. Last move is reached far past
        # its endpoints in time. Include the 0.010 mm XY padding.
        a = [[0, 0, 1], [4, 0, 1], [4, 5, 1], [2, 5, 1], [2, 4, 1], [2, 2, 0.8], [2, 0.811, 0.8]]
        self.assertEqual(_path(a)["prior_overlap_mm"], 0.0)
        a[-1][1] = 0.809
        with self.assertRaisesRegex(ValueError, "older material"):
            _path(a)
        self.assertEqual(_path(a, w=0.39)["prior_overlap_mm"], 0.0)
        widths = np.full(len(a) - 1, 0.39)
        widths[0] = 0.41
        with self.assertRaisesRegex(ValueError, "older material"):
            check_path(a, widths, 0.2)

    def test_segment_intersection_away_from_endpoints(self):
        # A crossing near the middle of both segments is invisible to a
        # test that checks only starts/ends of long moves.
        with self.assertRaisesRegex(ValueError, "older material"):
            _path([[0, 0, 1], [6, 0, 1], [6, 4, 1], [3, 4, 0.8], [3, 3, 0.8], [3, -3, 0.8]])

    def test_exact_nonparallel_tangency(self):
        # Last segment crosses the first at right angles. The highest
        # height difference occurs inside both domains on the XY circle.
        xyz = np.array([[-5.0, 0.0, 0.5], [5.0, 0.0, 1.5], [0.0, -5.0, 0.9], [0.0, 5.0, 0.4]])
        delta = np.diff(xyz, axis=0)
        lengths = np.linalg.norm(delta[:, :2], axis=1)
        peak = _pair_peak(
            xyz,
            delta / lengths[:, None],
            lengths,
            np.r_[0.0, np.cumsum(lengths)],
            np.full(3, 0.8),
            np.array([2]),
            np.array([0]),
            False,
        )
        self.assertAlmostEqual(peak[0], 0.35 + 0.81 * np.hypot(0.10, 0.05), places=10)

    def test_dense_reference_lower_bound(self):
        # Independent sample grid must never find a higher overlap than
        # the continuous analytic optimization. Include arbitrary rotations.
        rng = np.random.default_rng(204)
        xyz = np.cumsum(rng.uniform([-0.7, -0.7, -0.15], [0.7, 0.7, 0.15], size=(98, 3)), axis=0)
        delta = np.diff(xyz, axis=0)
        lengths = np.linalg.norm(delta[:, :2], axis=1)
        traveled = np.r_[0.0, np.cumsum(lengths)]
        radii = rng.uniform(0.71, 0.86, len(lengths))
        q, p = np.tril_indices(len(lengths))
        m = q - p <= 5
        q, p = q[m], p[m]
        s = np.linspace(0.0, 1.0, 51)
        U = s[None, :, None]
        V = s[None, None, :]
        for fresh in [False, True]:
            exact = _pair_peak(xyz, delta / lengths[:, None], lengths, traveled, radii, q, p, fresh)
            for i in range(0, len(q), 64):
                u, v = q[i : i + 64], p[i : i + 64]
                ramp = (
                    traveled[u, None, None]
                    - traveled[v, None, None]
                    + U * lengths[u, None, None]
                    - V * lengths[v, None, None]
                )
                ok = ((ramp >= 0) & (ramp <= 1)) if fresh else (ramp >= 1)

                def diff(k):
                    return (
                        (xyz[v, k] - xyz[u, k])[:, None, None]
                        + V * delta[v, k, None, None]
                        - U * delta[u, k, None, None]
                    )

                hit = (np.hypot(diff(0), diff(1)) <= radii[v, None, None] + (0.0 if fresh else 0.01)) & ok
                sample = np.max(np.where(hit, diff(2), 0.0), axis=(1, 2))
                self.assertTrue(np.all(sample <= exact[i : i + 64] + 1.0e-9))

    def test_bad_input(self):
        for pts, ws, base in [
            ([], [], 0),
            ([[0, 0, 0.1], [1, 0, 0.3]], [0.4], 0.2),
            ([[0, 0, 0.2], [1, 0, 0.3]], [-0.4], 0.2),
            ([[0, 0, 0.2], [1, 0, 0.3]], [], 0.2),
            ([[0, 0, 0.2], [0, 0, 0.3]], [0.4], 0.2),
            ([[0, 0, 0.2], [1, 0, np.inf]], [0.4], 0.2),
        ]:
            with self.assertRaises(ValueError):
                check_path(pts, ws, base)
