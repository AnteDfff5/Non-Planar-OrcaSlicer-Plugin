"""Swept tip check for a continuous solid spiral. Geometry in mm. AGPL-3.0-or-later.

The nominal bead is a horizontal disk of half the supplied width at each
deposition point on a straight move. The last 1 mm of XY motion is tracked
separately as fresh plastic. The body test pessimistically spans the entire
object. Neither model accounts for pressure, warping, or real toolhead shape.
"""

import math

import numpy as np

# Experimental screening limits, not hardware specifications.
_FRESH = 1.0
_MAX_TRAIL = 0.115
_MAX_FALL = 0.15
_BODY_MARGIN = 0.10
_MAX_DIP = 0.90
_PAD = 0.010
_Z_EPS = 1.0e-7


def _pair_peak(xyz, unit, lengths, traveled, radius, q, p, fresh, extra_radius=0.0):
    """Maximize prior height minus tip height over two continuous segments.

    Use u and v for distances along the later and earlier segment. The
    feasible set is a rectangle clipped by the 1 mm trail line and an XY
    disk inequality. A linear height function has a maximum on a clipped
    edge or where its gradient is normal to the disk. Adjacent and same
    segment cases are included. No temporal or spatial sampling is used.
    """
    x, y, h = (xyz[q] - xyz[p]).T
    h = -h
    a, b, c = unit[q].T
    e, f, g = unit[p].T
    Q, P = lengths[q], lengths[p]
    # At a point (u,v), the trail boundary is v = u + gap.
    gap = traveled[q] - traveled[p] - _FRESH
    R = radius[p] + (0.0 if fresh else _PAD) + extra_radius
    peak = np.zeros(len(q))

    def edge(rx, ry, dx, dy, lo, hi, z0, z1):
        # Intersect a line with the footprint disk and the finite edge.
        # Separate the constant-XY case for collinear motion.
        norm = dx * dx + dy * dy
        fixed = norm < 1.0e-24
        safe = np.where(fixed, 1.0, norm)
        mid = -(rx * dx + ry * dy) / safe
        slack = R * R - np.where(fixed, rx * rx + ry * ry, (rx * dy - ry * dx) ** 2 / safe)
        dr = np.sqrt(np.maximum(slack, 0.0) / safe)
        left = np.where(fixed, lo, np.maximum(lo, mid - dr))
        right = np.where(fixed, hi, np.minimum(hi, mid + dr))
        val = z0 + z1 * np.where(z1 >= 0.0, right, left)
        np.maximum(peak, np.where((slack >= -1.0e-11) & (left <= right + 1.0e-10), val, 0.0), out=peak)

    # Rectangle edges clipped at delta = 1. The delta = 0 boundary has
    # zero penetration for consecutive moves on the same continuous line.
    for u in (0.0, Q):
        if fresh:
            lo, hi = np.maximum(0.0, gap + u), np.minimum(P, gap + u + _FRESH)
        else:
            lo, hi = 0.0, np.minimum(P, gap + u)
        edge(x + a * u, y + b * u, -e, -f, lo, hi, h - c * u, g)
    for v in (0.0, P):
        if fresh:
            lo, hi = np.maximum(0.0, v - gap - _FRESH), np.minimum(Q, v - gap)
        else:
            lo, hi = np.maximum(0.0, v - gap), Q
        edge(x - e * v, y - f * v, a, b, lo, hi, h + g * v, -c)
    edge(x - e * gap, y - f * gap, a - e, b - f, np.maximum(0.0, -gap), np.minimum(Q, P - gap), h + g * gap, g - c)

    # Smooth-boundary candidate. If the two axes are parallel, any
    # maximum is also on one of the edges already tested above.
    det = b * e - a * f
    invertible = np.abs(det) > 1.0e-12
    gx, gy = (c * f - g * b) * np.sign(det), (g * a - c * e) * np.sign(det)
    norm = np.hypot(gx, gy)
    k = R / np.where(norm > 0.0, norm, 1.0)
    dx, dy = k * gx - x, k * gy - y
    den = np.where(invertible, det, 1.0)
    u, v = (e * dy - f * dx) / den, (a * dy - b * dx) / den
    ok = invertible & (u >= -1.0e-10) & (u <= Q + 1.0e-10) & (v >= -1.0e-10) & (v <= P + 1.0e-10)
    if fresh:
        ok &= (v >= gap + u - 1.0e-10) & (v <= gap + u + _FRESH + 1.0e-10)
    else:
        ok &= v <= gap + u + 1.0e-10
    return np.maximum(peak, np.where(ok, h + g * v - c * u, 0.0))


def _groups(keys):
    order = np.argsort(keys, kind="stable")
    val = keys[order]
    bounds = np.r_[0, np.flatnonzero(val[1:] != val[:-1]) + 1, len(keys)]
    return {int(val[i]): order[i:j] for i, j in zip(bounds[:-1], bounds[1:])}


def _candidates(mid, lengths, reach, lo, hi, z):
    """Cull impossible intervals by Z order before using an XY cell index."""
    query = np.flatnonzero(np.maximum.accumulate(z[:-1]) > lo + _Z_EPS)
    if not len(query):
        return
    prior = np.flatnonzero(hi > np.minimum.accumulate(z[:0:-1])[::-1] + _Z_EPS)
    cell = float(reach.max() + lengths.max() + _PAD + 1.0e-6)
    grid = np.floor((mid - mid.min(axis=0)) / cell).astype(np.int64)
    stride = int(grid[:, 0].max()) + 3
    key = grid[:, 0] + stride * grid[:, 1]
    pool = _groups(key[prior])
    for k, loc in _groups(key[query]).items():
        near = [pool[m] for j in (k - stride, k, k + stride) for m in (j - 1, j, j + 1) if m in pool]
        if not near:
            continue
        pri = prior[np.concatenate(near)]
        qry = query[loc]
        # Bound the size of temporary matrices in dense regions.
        for i in range(0, len(pri), 4096):
            pp = pri[i : i + 4096]
            blk = max(1, 131072 // len(pp))
            for j in range(0, len(qry), blk):
                qq = qry[j : j + blk]
                qi, pi = np.nonzero((qq[:, None] >= pp) & (lo[qq, None] + _Z_EPS < hi[pp]))
                if len(qi):
                    q, p = qq[qi], pp[pi]
                    delta = mid[q] - mid[p]
                    r = reach[p] + _PAD + 0.5 * (lengths[q] + lengths[p])
                    use = np.einsum("ij,ij->i", delta, delta) <= r * r
                    if use.any():
                        yield q[use], p[use]


def check_path(xyz, widths, base_z, tip_radius=0.6, body_height=1.0):
    """Screen one continuous extrusion above a level base, raising ValueError on a failed check.

    Supply absolute XYZ points, one positive nominal width per segment, and
    the top Z of the completed base. Use coordinates rounded to export precision.
    Radii describe the nozzle face, not the diameter of the extrusion orifice.
    This function excludes the printer start, base toolpath and exit travel.
    """
    xyz = np.asarray(xyz, dtype=float)
    widths = np.asarray(widths, dtype=float)
    base_z, tip_radius, body_height = map(float, (base_z, tip_radius, body_height))
    if (
        xyz.ndim != 2
        or xyz.shape[1] != 3
        or len(xyz) < 2
        or widths.shape != (len(xyz) - 1,)
        or not np.isfinite(xyz).all()
        or not np.isfinite(widths).all()
        or not all(map(math.isfinite, (base_z, tip_radius, body_height)))
        or min(tip_radius, body_height, widths.min()) <= 0
        or base_z < 0
    ):
        raise ValueError(
            "Clearance check needs finite XYZ points, a positive width per move and valid nozzle dimensions."
        )
    z = xyz[:, 2]
    if z.min() < base_z - _Z_EPS:
        raise ValueError("The spiral moves below the completed base.")
    delta = np.diff(xyz, axis=0)
    lengths = np.hypot(delta[:, 0], delta[:, 1])
    if lengths.min() < 1.0e-7:
        raise ValueError("The spiral contains a vertical or zero-length extrusion.")
    fall = -delta[:, 2] / lengths
    dip = np.maximum.accumulate(z) - z
    max_dip = float(dip.max())
    if max_dip > min(body_height - _BODY_MARGIN, _MAX_DIP) + _Z_EPS:
        raise ValueError(
            "Tool body clearance failed at point %d. Drop %.4f mm against %.3f mm assumed height."
            % (int(np.argmax(dip)), max_dip, body_height)
        )
    if fall.max() > _MAX_FALL + _Z_EPS:
        raise ValueError(
            "Move %d descends %.4f mm/mm. The tested slope limit is %.3f."
            % (int(np.argmax(fall)) + 1, fall.max(), _MAX_FALL)
        )
    n = len(lengths)
    touched = np.zeros(n, dtype=bool)
    fresh_peak, old_peak, fresh_at, pairs = 0.0, 0.0, None, 0
    if max_dip > _Z_EPS:
        traveled = np.r_[0.0, np.cumsum(lengths)]
        unit = delta / lengths[:, None]
        mid = (xyz[:-1, :2] + xyz[1:, :2]) * 0.5
        lo, hi = np.minimum(z[:-1], z[1:]), np.maximum(z[:-1], z[1:])
        radius = tip_radius + widths * 0.5
        for q, p in _candidates(mid, lengths, radius, lo, hi, z):
            pairs += len(q)
            mask = traveled[q + 1] - traveled[p] >= _FRESH - 1.0e-10
            if mask.any():
                old = _pair_peak(xyz, unit, lengths, traveled, radius, q[mask], p[mask], False)
                v = float(old.max())
                old_peak = max(old_peak, v)
                if v > _Z_EPS:
                    j = int(np.argmax(old))
                    raise ValueError(
                        "Nozzle intersects older material by up to %.5f mm around move %d, earlier move %d (%.3f mm XY allowance)."
                        % (v, q[mask][j] + 1, p[mask][j] + 1, _PAD)
                    )
            mask = traveled[q] - traveled[p + 1] <= _FRESH + 1.0e-10
            if mask.any():
                fresh = _pair_peak(xyz, unit, lengths, traveled, radius, q[mask], p[mask], True)
                v = float(fresh.max())
                if v > fresh_peak:
                    fresh_peak = v
                    fresh_at = int(q[mask][np.argmax(fresh)]) + 1
                touched[q[mask][fresh > _Z_EPS]] = True
                if v > _MAX_TRAIL + _Z_EPS:
                    raise ValueError(
                        "Fresh trail overlap %.5f mm around move %d exceeds %.3f mm." % (v, fresh_at, _MAX_TRAIL)
                    )
    return dict(
        segments=n,
        tip_radius_mm=tip_radius,
        body_height_mm=body_height,
        prior_xy_padding_mm=_PAD,
        trail_window_mm=_FRESH,
        descending_segments=int(np.count_nonzero(delta[:, 2] < 0)),
        steepest_drop_mm_per_mm=max(0.0, float(fall.max())),
        max_global_drop_mm=max_dip,
        min_body_gap_mm=body_height - max_dip,
        prior_overlap_mm=old_peak,
        fresh_overlap_mm=fresh_peak,
        fresh_peak_move=fresh_at,
        fresh_contact_segments=int(touched.sum()),
        fresh_contact_length_upper_mm=float(lengths[touched].sum()),
        candidate_pairs=pairs,
    )
