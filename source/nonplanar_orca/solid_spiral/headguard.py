"""Use the plugin's measured print head and the separate nozzle face.

All dimensions in mm. AGPL-3.0-or-later.
"""

import math
from dataclasses import dataclass

import numpy as np

from ..head import CLEARANCE_DEFAULTS, NOZZLE_HALF_ANGLE, head_from_clearance
from .clearance import _FRESH, _MAX_TRAIL, _Z_EPS, _candidates, _pair_peak, check_path
from .profile import require


@dataclass(frozen=True)
class Measurements:
    sides: tuple
    face: float
    lift: float
    height_limit: float

    @classmethod
    def read(cls, cfg):
        require(cfg.get("head_check") == "avoid", "Select Avoid on the Print head tab.")
        c = cfg.get("clearance", {})
        require(
            all(k in c and math.isfinite(float(c[k])) for k in CLEARANCE_DEFAULTS),
            "Enter the complete measured print head.",
        )
        values = {k: float(c[k]) for k in CLEARANCE_DEFAULTS}
        require(values != CLEARANCE_DEFAULTS, "Replace the stock A1 example with your measured head.")
        require(
            0.30 <= values["nozzle_height"] <= values["envelope_radius"] <= 500
            and 0.30 <= values["gantry_height"] <= 500
            and all(1 <= v <= 90 for k, v in values.items() if k.startswith("angle_")),
            "Check head radius, four angles, nozzle height and gantry height.",
        )
        diameter = float(cfg["curved_tops"].get("tip_diameter", 0))
        require(0.4 < diameter <= 1.4, "Enter the measured flat tip diameter, over 0.4 and at most 1.4 mm.")
        lift, limit = float(cfg.get("travel_lift", 0.6)), float(cfg.get("max_print_height", 0))
        require(0 <= lift <= 10 and math.isfinite(limit) and limit >= 0, "Check the travel lift and height limit.")
        return cls(tuple(values.items()), diameter, max(0.6, lift), limit)

    def screen(self, xyz, widths, base):
        c = dict(self.sides)
        head = head_from_clearance(c)
        require(head is not None, "Missing print-head envelope.")
        # A body spanning all XY directions deliberately overestimates the
        # reach of the heater, shroud and gantry. No directional gap can
        # override this lower bound. Use the entered face, with the same
        # minimum screening radius as the original X1C experiment.
        radius = max(0.6, self.face / 2)
        body = min(c["nozzle_height"], head.gantry_clearance())
        result = check_path(xyz, widths, base, radius, body)
        result.update(
            measured_tip_diameter_mm=self.face,
            nozzle_boxes=_check_cone(xyz, widths, head, radius, result["max_global_drop_mm"]),
        )
        return result


def _check_cone(xyz, widths, head, tip, dip):
    """Bound swept 3D nozzle boxes against all earlier segments.

    Above the flat disk, conservative XY interval intersections include
    both segment endpoints, the entire bead radius and the nozzle taper.
    A box whose underside stays above the maximum dip cannot touch. The
    global body check already encloses every non-nozzle component.
    """
    boxes = [b for b in head.finite_boxes() if not b.block and b.nozzle and b.min[2] <= dip + 0.01]
    if dip <= _Z_EPS:
        return 0
    a, b = xyz[:-1], xyz[1:]
    mid = 0.5 * (a[:, :2] + b[:, :2])
    half = np.abs(b[:, :2] - a[:, :2]) * 0.5
    lengths = np.linalg.norm(b[:, :2] - a[:, :2], axis=1)
    lo = np.minimum(a[:, 2], b[:, 2])
    hi = np.maximum(a[:, 2], b[:, 2])
    # The upstream cone starts at a 0.3 mm radius. Extend it to enclose
    # the independently specified flat tip before expanding for bead width.
    extra = max(0.0, tip - 0.3) + 0.01
    boxes.sort(key=lambda box: box.min[2])
    # The upstream cone boxes start at Z +0.30. Bound the taper below
    # them by expanding the flat disk by the largest possible height
    # difference in each segment pair. Reuse the continuous disk test,
    # which separates the last 1 mm of fresh extrusion from older passes.
    slope = math.tan(math.radians(NOZZLE_HALF_ANGLE))
    band = min(0.30, dip)
    face = tip + 0.5 * widths
    unit = (b - a) / lengths[:, None]
    traveled = np.r_[0.0, np.cumsum(lengths)]
    outer = tip + band * slope
    for box in boxes:
        rx = max(abs(box.min[0]), abs(box.max[0])) + extra
        ry = max(abs(box.min[1]), abs(box.max[1])) + extra
        outer = max(outer, math.hypot(rx, ry))
    reach = outer + 0.5 * widths
    for q, p in _candidates(mid, lengths, reach, lo, hi, xyz[:, 2]):
        dz = hi[p] - lo[q]
        for fresh, limit in ((False, 0.0), (True, _MAX_TRAIL)):
            possible = (
                (traveled[q] - traveled[p + 1] <= _FRESH + 1.0e-10)
                if fresh
                else (traveled[q + 1] - traveled[p] >= _FRESH - 1.0e-10)
            )
            possible &= dz > limit + _Z_EPS
            if not possible.any():
                continue
            excess = np.minimum(band, dz[possible]) - limit
            for _ in range(3):
                peak = _pair_peak(
                    xyz, unit, lengths, traveled, face, q[possible], p[possible], fresh, slope * excess
                )
                if not (peak > limit + _Z_EPS).any():
                    break
                # Each pass bounds the feasible height more tightly.
                excess = np.minimum(excess, np.maximum(0.0, peak - limit))
            else:
                require(False, "The nozzle taper immediately above the tip may touch deposited material.")
        diff = mid[p] - mid[q]
        span = half[p] + half[q] + (0.5 * widths[p] + extra)[:, None]
        for box in boxes:
            high = dz >= box.min[2] - 0.01
            if not high.any():
                break
            hit = high & np.all(diff + span >= box.min[:2], axis=1) & np.all(diff - span <= box.max[:2], axis=1)
            require(not hit.any(), "The nozzle cone may touch the previously deposited material.")
    return len(boxes)
