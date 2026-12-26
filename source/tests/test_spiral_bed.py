"""Temperature regression tests for the X1 Carbon adapter."""

import unittest

from nonplanar_orca.solid_spiral.export import _check_bed, _heater_commands


class TestBedTemperature(unittest.TestCase):
    @staticmethod
    def preset(t):
        return {
            "textured_plate_temp": str(t),
            "textured_plate_temp_initial_layer": str(t),
            "temperature_vitrification": "45",
            "chamber_temperature": "0",
            "activate_chamber_temp_control": "0",
        }

    def test_verified_start_profiles(self):
        for t in (44, 55):
            header = f"; machine_start_gcode = M140 S0\nM140 S{t} ;set\nM190 S{t} ;wait\n"
            _check_bed(header, self.preset(t))

    def test_mixed_first_layer(self):
        cfg = {**self.preset(44), "textured_plate_temp_initial_layer": "55"}
        with self.assertRaises(ValueError):
            _check_bed("M140 S55\nM190 S55", cfg)

    def test_unsupported_temperature(self):
        for t in (0, 35, 43, 45, 65):
            with self.assertRaises(ValueError):
                _check_bed(f"M140 S{t}\nM190 S{t}", self.preset(t))

    def test_threshold_and_chamber(self):
        for field, val in [
            ("temperature_vitrification", "0"), ("temperature_vitrification", "60"),
            ("chamber_temperature", "45"), ("activate_chamber_temp_control", "1"),
        ]:
            with self.assertRaises(ValueError):
                _check_bed("M140 S44\nM190 S44", {**self.preset(44), field: val})

    def test_actual_temperature_commands(self):
        for command in ("M140 S44", "M140 S55\nM190 S55", "M140 S44\nM190 S44\nM141 S45",
                        " M140 S44\nM190 S44\nm140 S70", "M140 S55\nM140 S44\nM190 S44"):
            with self.assertRaises(ValueError):
                _check_bed(command, self.preset(44))

    def test_shutdown_only(self):
        self.assertEqual(_heater_commands("; M140 S65\n M140 S0 ; off\nM106 S0"), [["M140", "S0"]])
