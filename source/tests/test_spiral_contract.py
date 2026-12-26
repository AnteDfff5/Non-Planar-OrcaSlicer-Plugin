"""Opt-in, machine-state and geometry guard tests. No Orca host required."""

import copy
import unittest
from types import SimpleNamespace

import numpy as np
from nonplanar_orca import config
from nonplanar_orca.geometry.mesh import Mesh
from nonplanar_orca.solid_spiral import selected
from nonplanar_orca.solid_spiral.export import (
    _check_commands,
    _outer_bounds,
    prepare,
    validate_options,
)
from nonplanar_orca.solid_spiral.profile import Profile
from test_spiral_geometry import HEAD, dome


def settings():
    return config.load(
        {
            "mode": "curved_tops",
            "curved_tops": {"top_pattern": "solid_spiral", "tip_diameter": 1.2},
            "head_check": "avoid",
            "clearance": dict(HEAD.sides),
        }
    )


class Contract(unittest.TestCase):
    def test_opt_in_only(self):
        self.assertFalse(selected(config.load(None)))
        original = copy.deepcopy(config.DEFAULTS)
        for pattern in ("lines", "concentric", "spiral", "auto"):
            self.assertFalse(
                selected(config.load({"mode": "curved_tops", "curved_tops": {"top_pattern": pattern}}))
            )
        cfg = settings()
        self.assertTrue(selected(cfg))
        self.assertFalse(selected({**cfg, "mode": "off"}))
        cfg["objects"] = {"sample.stl": {"curved_tops": {"top_pattern": "spiral"}}}
        self.assertFalse(selected(config.object_settings(cfg, [], "sample.stl")))
        self.assertEqual(config.DEFAULTS, original)

    def test_missing_or_disabled_measurements(self):
        cfg = settings()
        self.assertEqual(validate_options(cfg), HEAD)
        for key, value in (
            ("envelope_radius", 0),
            ("nozzle_height", 0),
            ("gantry_height", 0),
            ("angle_yneg", float("nan")),
            ("angle_xpos", 99),
        ):
            bad = copy.deepcopy(cfg)
            bad["clearance"][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                validate_options(bad)
        for diameter in (0, 0.4, 1.41, float("nan")):
            bad = copy.deepcopy(cfg)
            bad["curved_tops"]["tip_diameter"] = diameter
            with self.assertRaises(ValueError):
                validate_options(bad)
        for override in [
            {"clearance": config.DEFAULTS["clearance"]},
            {"head_check": "off"},
            {"head_check": "warn"},
            {"bridges": {"enabled": True}},
            {"curved_bottoms": {"shells": 2}},
            {"waves": {"mode": "infill"}},
        ]:
            with self.assertRaises(ValueError):
                validate_options({**cfg, **override})

    def test_read_flat_face_and_gantry(self):
        xyz = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.90]])
        w = np.array([0.40])
        self.assertAlmostEqual(HEAD.screen(xyz, w, 0.20)["fresh_overlap_mm"], 0.080)
        cfg = settings()
        cfg["curved_tops"]["tip_diameter"] = 1.4
        self.assertAlmostEqual(validate_options(cfg).screen(xyz, w, 0.20)["fresh_overlap_mm"], 0.090)
        cfg["clearance"]["gantry_height"] = 0.40
        with self.assertRaisesRegex(ValueError, "Tool body"):
            validate_options(cfg).screen(np.array([[0.0, 0.0, 1.0], [5.0, 0.0, 0.6]]), w, 0.2)

    def test_no_injected_commands_or_temperature_change(self):
        s = {"nozzle_temperature": "210", "nozzle_temperature_initial_layer": "220"}
        valid = "M104 S210 ; set nozzle temperature\nG1 X1 Y2 E.02\nM400 P100\n"
        _check_commands(valid, s, valid)
        for op in ("M221S101", "M220 S110", "m82", "G91", "T0", "M104 S0", "M109 S230", "M400 U1", "G92 X0"):
            with self.subTest(op=op), self.assertRaises(ValueError):
                _check_commands(valid + op, s, valid)
        with self.assertRaises(ValueError):
            _check_commands(valid, s, "G1 X1")

    def test_extrema_inside_arcs(self):
        layer = "G1 X0 Y1\n; FEATURE: Outer wall\nG2 X0 Y-1 I0 J-1 E.2\nG2 X0 Y1 I0 J1 E.2\n"
        np.testing.assert_allclose(_outer_bounds(layer), [-1, -1, 1, 1], atol=1e-7)

    def test_base_height_and_single_instance(self):
        mesh = dome(18.0, 18.0, 0.84, 2.0)
        for step in [0.08, 0.12, 0.16, 0.20]:
            h = np.arange(0.2, 2.84 + step * 0.5, step)
            st = SimpleNamespace(
                name="insert",
                world_xy=[[128.0, 128.0]],
                plate_models={"one"},
                layer_print_z=h,
                layer_heights=np.diff(h, prepend=0.0),
                raft=0.0,
            )
            insert = prepare(mesh, st, ["insert"], settings(), h)
            self.assertIn(insert.profile.base, h)
            with self.assertRaises(ValueError):
                prepare(mesh, st, ["one", "two"], settings(), h)
            st.world_xy.append([40.0, 40.0])
            with self.assertRaises(ValueError):
                prepare(mesh, st, ["insert"], settings(), h)
            st.world_xy.pop()
            st.layer_heights[3] += 0.03
            with self.assertRaises(ValueError):
                prepare(mesh, st, ["insert"], settings(), h)

    def test_open_or_detached(self):
        mesh = dome(18.0, 18.0, 0.84, 2.0)
        heights = 0.2 + 0.12 * np.arange(100)
        with self.assertRaisesRegex(ValueError, "Open"):
            Profile(Mesh(mesh.vertices, mesh.faces[1:]), heights)
        small = Mesh(mesh.vertices * 0.02 + [0.0, 0.0, 0.6], mesh.faces)
        with self.assertRaisesRegex(ValueError, "Separate"):
            Profile(Mesh.concat([mesh, small]), heights)
