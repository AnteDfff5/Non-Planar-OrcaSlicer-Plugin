"""Mesh-driven path construction. AGPL-3.0-or-later."""

from math import pi

import numpy as np

from .headguard import Measurements
from .profile import TAU, ease, lookup, require, smooth, unit

FIL = pi * 1.75**2 / 4


def arc(p):
    return np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p[:, :2], axis=0), axis=1))]


def resample(p, spacing=0.172, tight=0.063):
    a = arc(p)
    step = tight + (spacing - tight) * ease(np.minimum(a, a[-1] - a) / 3.5)
    s = np.r_[0.0, np.cumsum(np.diff(a) * 2 / (step[1:] + step[:-1]))]
    v = np.linspace(0, s[-1], max(2, round(s[-1]) + 1))
    return np.column_stack([np.interp(v, s, col) for col in p.T])


def link(a, b):
    n = max(1, round(np.linalg.norm(b[:2] - a[:2]) / 0.105))
    return np.linspace(a, b, n + 1)[1:]


def area(p):
    a = p - p.mean(0)
    b = np.roll(a, 1, axis=0)
    return 0.5 * abs(np.sum(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]))


def contour(r, c):
    return c + unit(TAU * np.arange(len(r)) / len(r)) * r[:, None]


def radial_norm(r):
    d = (np.roll(r, -1) - np.roll(r, 1)) * len(r) / (2 * TAU)
    return r / np.hypot(r, d)


def feed(p, speed, low=6.0):
    a = arc(p)
    return np.round(4 * (low + (speed - low) * ease(np.minimum(a[1:], a[-1] - a[1:]) / 4.0))) * 15


def assigned(p, q, speed):
    ds = np.diff(arc(p))
    return np.column_stack([p[1:], ds * q / FIL, speed])


def wall_radii(pr, extra=0, skin=None):
    base, join = pr.base, pr.join
    rise = join - base
    # A finer stack where contours recede rapidly. Avoid a short last step.
    h = np.linspace(base, join, 500)
    weight = 1 / (0.079 + 0.087 * ease((pr.top - h - 2.78) / 2.44))
    y = np.r_[0.0, np.cumsum((weight[1:] + weight[:-1]) * 0.5 * np.diff(h))]
    nz = max(3, round(y[-1])) + extra
    tops = np.interp(np.linspace(0, y[-1], nz + 1), y, h)
    radii = []
    for i, z in enumerate(tops[1:]):
        r = pr.radii((z + tops[i]) * 0.5)
        r -= 0.203 / np.clip(radial_norm(r), 0.74, 1)
        if radii:
            r = np.minimum(r, radii[-1])
        radii.append(r)
    # Finish the wall with one lane separating its end from the skin.
    final = np.minimum(pr.br - 0.203, pr.crown + 0.347 / np.clip(radial_norm(pr.crown), 0.78, 1))
    adj = final - radii[-1]
    for i in range(nz):
        radii[i] += adj * ease((i - nz + 5) / 4)
    radii = np.minimum(np.array(radii), pr.br - 0.203)
    radii = np.minimum.accumulate(np.array(radii)[::-1] * -1, axis=0)[::-1] * -1
    shrink = np.max(-np.diff(radii, axis=0))
    # Try progressively finer walls on broader caps without forcing a
    # sub-0.065 mm step, then decline if neighboring levels still separate.
    if shrink >= 0.61 and rise / (nz + 1) >= 0.065 and extra < 12:
        return wall_radii(pr, extra + 1, skin)
    if skin is not None:
        # The last wall follows the first crown revolution, whose actual
        # inward retreat is not included in the nominal wall-to-wall step.
        # Predict that retreat on the same angular grid, accounting for the
        # seam blend where the penultimate wall already follows its successor.
        phase = (pr.seam - pr.a) % TAU
        progress = phase / (TAU - 0.40 / lookup(final, pr.seam))
        retain = 1 - ease((progress - 0.74) / 0.26)
        target = crown_offset(pr, skin, pr.a, phase)[0]
        retreat = np.maximum(0.0, radii[-1] - target)
        step = retain * (radii[-2] - radii[-1]) + retreat
        if shrink >= 0.61 or step.max() >= 0.62:
            # Distribute the required inset backwards. Limit the correction
            # to half a bead and never move the seating or final contour.
            original = radii.copy()
            limit = np.maximum(0.0, 0.595 - retreat) / np.maximum(0.01, retain)
            for j in range(nz - 2, 0, -1):
                gap = np.minimum(0.595, limit) if j == nz - 2 else 0.595
                correction = np.maximum(0.0, radii[j] - radii[j + 1] - gap)
                correction = np.maximum(correction, smooth(correction, 4, True))
                radii[j] = np.maximum(radii[j + 1], radii[j] - correction)
            inset = float(np.max(original - radii))
            require(inset <= 0.205, "Wall support would require more than half a bead of inset.")
            pr.info.update(wall_redistribution_mm=round(inset, 5))
            shrink = np.max(-np.diff(radii, axis=0))
    require(shrink < 0.61, "Outer contour moves in by %.2f mm in one wall pass." % shrink)
    return tops, radii


def crown_offset(pr, skin, angle, phase):
    """Radius of a wall tracking the first revolution of the finish."""
    rel = skin[:-1, :2] - pr.C
    beta = np.unwrap(np.arctan2(rel[:, 1], rel[:, 0]))
    inside = np.interp(phase, beta[0] - beta, np.linalg.norm(rel, axis=1))
    normal = np.clip(lookup(radial_norm(pr.crown), angle), 0.77, 1.0)
    return inside + 0.347 / normal, inside, normal


def wall(pr, r, other, z0, z1, h0, first, skin=None):
    # A seam channel is reserved for the outbound material.
    n = round(TAU * np.mean(r) / 0.061)
    u = np.linspace(0, 1, n + 1)
    v = 0.78 * ease(u / 0.20) + 0.22 * u
    seam = 0.40 / lookup(other, pr.seam)
    a = pr.seam - (TAU - seam) * u
    # Transition between neighboring levels tangentially.
    delta = ease((u - 0.74) / 0.26)
    b = lookup(r, a) * (1 - delta) + lookup(other, a) * delta
    if skin is not None:
        # The skin retreats by a bead on the first trip around. Match its
        # actual radius at each angle to avoid a widening gap at the rim.
        target, inside, normal = crown_offset(pr, skin, a, pr.seam - a)
        b[1:] = np.minimum(b[1:], target[1:])
        radial = (b - inside) * normal
        require(radial.min() > 0.224 and radial.max() < 0.392, "Wall and crown spacing outside the trial range.")
        pr.info.update(join_pitch_mm=[round(float(radial.min()), 4), round(float(radial.max()), 4)])
    start = z0 + min(0.08, (z1 - z0) * 0.82) if first else z0
    z = start + (z1 - start) * v
    path = resample(np.c_[pr.C + b[:, None] * unit(a), z, v], 0.174, 0.106)
    v = path[1:, 3]
    dz = path[1:, 2] - z0 if first else (1 - v) * h0 + v * (z1 - z0)
    q = 0.98 * dz * (0.41 - (1 - pi / 4) * dz)
    w = path[:, :3]
    return w[0], assigned(w, q, feed(w, 18.0, 6.0))


def double_spiral(pr, r, other, entry, z, h):
    # Resample about the XY centroid of each layer to avoid crowding one
    # side when the apex is off-center. Approximate normal inset for one bead.
    norm = np.maximum(radial_norm(r), 0.65)
    aa = np.angle(np.exp(1j * (pr.a - pr.seam)))
    follow = np.where(
        aa < 0, 1 - ease(-aa / 0.265), 1 - ease(np.maximum(aa - 0.40 / np.mean(other), 0.0) / (0.26 * TAU))
    )
    rad = r - (r - other) * follow - 0.391 / norm
    shape = pr.C + pr.d * rad[:, None]
    ctr = pr.C + 2.0 / 3.0 * np.sum(pr.d * rad[:, None] ** 3, axis=0) / np.sum(rad**2)
    dv = shape - ctr
    t = np.arctan2(dv[:, 1], dv[:, 0])
    rc = np.interp(pr.a, t, np.linalg.norm(dv, axis=1), period=TAU)
    rc = smooth(rc, 2, True)
    nrm = radial_norm(rc)
    offset = entry[:2] - ctr
    a0 = np.arctan2(offset[1], offset[0])
    pitch = 0.352 if h < 0.117 else 0.382
    turns = max(4, round(np.mean(rc * nrm) / (2 * pitch)))
    require(
        np.min(rc * nrm) / (2 * turns) > 0.187 and np.max(rc) / (2 * turns) < 0.54, "Part too elongated to fill."
    )

    def arm(add):
        x = np.linspace(0.0, turns - add, round((turns - add) * 211) + 1)
        s = x - np.floor(x)
        t = x + (0.91 * (ease((s - 0.79) / 0.21) - s)) * (1 - ease(x / min(4.0, turns * 0.68)))
        a = a0 + x * TAU
        rm = lookup(rc, a)
        frac = np.clip(1 - (t + add) / turns, 0, 1)
        rm = rm + (np.mean(rc) - rm) * 0.56 * (1 - ease(frac / 0.31))
        return ctr + (rm * frac)[:, None] * unit(a)

    inward = resample(arm(0), 0.24, 0.066)
    outward = resample(arm(0.5), 0.24, 0.066)[::-1]
    # Keep the center join in one tangent direction. The two arms have
    # opposite angular phase and meet at exactly one point.
    start = entry[:2]
    ent = link(start, inward[0])
    a = len(ent) + len(inward) - 1
    end = pr.C + pr.v * lookup(other, pr.seam)
    bend = end - pr.v * 0.53 + pr.t * 0.015
    rim = np.vstack([link(outward[-1], bend), link(bend, end)])
    xy = np.vstack([start, ent, inward[1:], outward[1:], rim])
    p = np.c_[xy, np.full(len(xy), z)]
    mid = 0.5 * (xy[1:] + xy[:-1]) - ctr
    phi = np.arctan2(mid[:, 1], mid[:, 0])
    width = lookup(rc * nrm, phi) / (2 * turns)
    radius = np.linalg.norm(mid, axis=1)
    width = width + (0.33 - width) * (1 - ease(radius / 1.1))
    width[: len(ent)] = 0.30
    width[-len(rim) :] = 0.268
    d = np.diff(arc(p))
    boundary = pr.C + pr.d * (r - 0.19 / norm)[:, None]
    volume = 0.98 * h * area(boundary)
    q = width * volume / (d @ width)
    speed = min(35.0, 16.0 + 6.5 * (pr.top - z))
    f = np.minimum(feed(p, speed), 15 * np.round((6 + (speed - 6) * ease(radius / 4.0)) * 4))
    values = assigned(p, q, f)
    return [
        ("inward", values[:a], pitch + 0.025),
        ("outward", values[a : -len(rim)], pitch + 0.025),
        ("rim", values[-len(rim) :], 0.36),
    ]


def make_skin(pr):
    # Invert the full measured polar profiles at many heights, then place
    # revolutions according to area-equivalent radius instead of fixed dz.
    u = np.linspace(0, 1, 201)
    table = np.vstack([np.interp(pr.depth * u**2, row, pr.rr) for row in pr.dep])
    table = np.minimum(table, pr.crown[:, None])
    table = table[:, 43:44] * (u / 0.215) + (table - table[:, 43:44] * (u / 0.215)) * ease((u - 0.12) / 0.165)
    for j in range(12):
        table = 0.5 * table + 0.25 * (np.roll(table, 1, axis=0) + np.roll(table, -1, axis=0))
    for j in range(4):
        table[:, 1:-1] = 0.25 * table[:, :-2] + 0.5 * table[:, 1:-1] + 0.25 * table[:, 2:]
    table += ((pr.crown - table[:, -1])[:, None]) * ease((u - 0.89) / 0.11)
    table = np.maximum.accumulate(table, axis=1)
    eq = np.sqrt((table**2).mean(0))
    n = max(7, round(np.mean(pr.crown * radial_norm(pr.crown)) / 0.335))
    v = np.linspace(0, n, round(n * 289) + 1)
    phase = v - np.floor(v)
    # Avoid a large angular gap on entering the full curved face.
    progress = v + 0.64 * (ease((phase - 0.55) / 0.45) - phase) * (1 - ease(v / 3.0))
    f = np.interp((1 - progress / n) * eq[-1], eq, u)
    z = pr.top - pr.depth * f * f
    angle = pr.seam - v * TAU
    ind = np.mod(angle / TAU, 1) * len(pr.a)
    a = ind.astype(int)
    b = f * (len(u) - 1)
    i = np.minimum(b.astype(int), len(u) - 2)

    def get(k):
        return table[k % len(pr.a), i] * (1 - (b - i)) + table[k % len(pr.a), i + 1] * (b - i)

    rad = get(a) * (1 - (ind - a)) + get(a + 1) * (ind - a)
    xy = pr.C + rad[:, None] * unit(angle)
    raw = np.c_[xy, z]
    raw[0, :2] = pr.start
    raw[-1, :2] = pr.C
    p = resample(raw, 0.143, 0.054)
    # Compare neighboring revolutions along common bearings, excluding the
    # undefined angle at the apex. Stop on severe crowding or open tracks.
    polar = p[:-1, :2] - pr.C
    bearing = np.unwrap(-np.arctan2(polar[:, 1], polar[:, 0]))
    require(np.all(np.diff(bearing) > 0), "Reversed direction in the crown.")
    radius = np.linalg.norm(polar, axis=1)
    take = bearing + TAU <= bearing[-1]
    gap = radius[take] - np.interp(bearing[take] + TAU, bearing, radius)
    require(gap.min() > 0.12 and gap.max() < 0.56, "Crown track spacing exceeds the trial range.")
    pr.info.update(radial_pitch_min_mm=round(float(gap.min()), 4), radial_pitch_max_mm=round(float(gap.max()), 4))
    residual = pr.height(p[:, :2]) - p[:, 2]
    require(
        np.isfinite(residual).all() and np.max(np.abs(residual)) <= 0.065,
        "The face deviates from the intended spiral by over 0.065 mm.",
    )
    pr.info.update(
        crown_turns=n,
        crown_residual_max_mm=round(float(np.abs(residual).max()), 5),
        crown_length_mm=round(float(arc(p)[-1]), 3),
    )
    return p


def grade(pr, p):
    # Work from the real entry tangent. Find the lowest neighboring point
    # of the final skin within a padded tip footprint, at each ramp station.
    s = np.linspace(0.0, pr.R, round(pr.R / 0.018) + 1)
    rel = p[:, :2] - pr.start
    a = -rel @ pr.v
    b = rel @ pr.t
    lim = np.minimum(pr.height(pr.start - s[:, None] * pr.v), pr.top)
    for i in np.flatnonzero(abs(b) < 0.935):
        w = np.sqrt(0.935**2 - b[i] ** 2)
        j, k = np.searchsorted(s, [a[i] - w, a[i] + w])
        lim[j:k] = np.minimum(lim[j:k], p[i, 2])
    lim = np.maximum(pr.join, np.minimum.accumulate(lim[::-1])[::-1] - 0.013)
    # Prefer a shallow return if the measured crown leaves room to reach
    # the design height without sacrificing support around the peak.
    for slope in (0.077, 0.085, 0.092, 0.100, 0.109, 0.118, 0.126, 0.132):
        z = np.minimum.accumulate(lim - slope * s) + slope * s
        z = np.maximum.accumulate(z)
        if np.interp(pr.R - 1.76, s, z) >= pr.top - 0.111:
            break
    high = min(pr.top - 0.114, np.interp(pr.R - 1.55, s, z) - 0.003)
    require(
        np.isfinite(high) and high > pr.join + 0.042 and high > pr.top - 0.219,
        "Insufficient room for the hidden return.",
    )
    return s, z, high


def shelf(pr, zz, ramp_cut, j, last):
    # Leave an unfilled lane under the descent and cap the radius to keep
    # the trailing side of the nozzle clear during the later finish.
    outer = pr.radii(zz + 0.015)
    r = np.minimum(pr.radii(zz + 0.094), outer - 0.864 / np.maximum(radial_norm(outer), 0.67))
    if j:
        dot = pr.d @ pr.v * ramp_cut
        det = dot**2 - ramp_cut**2 + 0.934**2
        mask = (det > 0) & (dot > 0)
        r[mask] = np.minimum(r[mask], dot[mask] - np.sqrt(det[mask]))
    else:
        y = np.angle(np.exp(1j * (pr.a - pr.seam))) * pr.R
        r -= 0.55 * np.exp(-((y / 0.765) ** 2))
    require(r.min() > 0.42, "Too little room above the last shelf.")
    # Bound the derivative of log radius on either side of the notch.
    step = np.exp(1.18 * TAU / len(r))
    for k in range(60):
        nxt = np.minimum(r, step * np.minimum(np.roll(r, 1), np.roll(r, -1)))
        if np.all(r == nxt):
            break
        r = nxt
    ctr = pr.C - pr.v * min(0.40, 0.071 * max(0, j - 1))
    q = pr.C + pr.d * r[:, None] - ctr
    theta = np.arctan2(q[:, 1], q[:, 0])
    rho = np.interp(pr.a, theta, np.linalg.norm(q, axis=1), period=TAU)
    n = max(3, round(np.mean(rho) / 0.348 + 0.35))
    angle = pr.seam + (0.67 / max(lookup(rho, pr.seam), 1.0) if not last else -0.032)
    u = np.linspace(0, 1, n * 200 + 1)
    a = angle + TAU * n * u
    shape = lookup(rho, a)
    blend = np.clip((1 - u) * 1.13, 0, 1)
    rad = (1 - u) * (shape * blend + np.minimum(np.mean(rho), shape * 1.36) * (1 - blend))
    xy = resample(ctr + rad[:, None] * unit(a), 0.148, 0.066)
    if j % 2:
        xy = xy[::-1]
        xy = xy[np.linalg.norm(xy - ctr, axis=1) > 0.245]
    return np.c_[xy, np.full(len(xy), zz)]


def build_end(pr, end, skin):
    s, z, high = grade(pr, skin)
    count = max(2, 2 * round((1 + (high - pr.join) / 0.084) / 2))
    levels = np.linspace(pr.join, high, count)
    decks = []
    last = end
    for j, level in enumerate(levels):
        cut = float(np.interp(level, z, s))
        ring = shelf(pr, level, pr.R - cut, j, j == len(levels) - 1)
        decks.append(np.vstack([link(last, ring[0]), ring[1:]]))
        last = decks[-1][-1]
    xs = np.linspace(cut, 0, round(cut / 0.09) + 1)
    pts = np.c_[pr.start - pr.v * xs[:, None], np.minimum(np.interp(xs, s, z), high)]
    pts[-1] = skin[0]
    conn = np.vstack([link(last, pts[0]), pts[1:]])
    pr.info.update(
        terraces=count, under_peak_mm=round(pr.top - high, 4), return_length_mm=round(float(arc(conn)[-1]), 4)
    )
    return decks, conn


def measure_tracks(points, r, origin, stride, step):
    # Allocate material cells to their nearest short extrusion segment.
    # Local stencil, no full mesh-distance matrix. Positive-E segments only.
    a = points[:-1, :2]
    d = points[1:, :2] - a
    d2 = np.sum(d * d, axis=1)
    require(np.all(d2 > 1e-7) and d2.max() < 0.43**2, "Degenerate sample")
    m = (a + 0.5 * d - origin) / step
    Q = np.rint(m).astype(np.int32)
    span = int(np.ceil(r / step + 0.5 + np.sqrt(d2.max()) * 0.5 / step))
    iy, ix = np.mgrid[-span : span + 1, -span : span + 1]
    ix = ix.ravel()
    iy = iy.ravel()
    # Chunking limits peak temporary allocation on the desktop.
    best = np.full(stride * stride, 1e6)
    idx = np.full(len(best), -1, "i")
    for start in range(0, len(a), 450):
        h0 = slice(start, start + 450)
        X = Q[h0, 0, None] + ix
        Y = Q[h0, 1, None] + iy
        dx = (X - m[h0, 0, None]) * step
        dy = (Y - m[h0, 1, None]) * step
        u = np.clip((dx * d[h0, 0, None] + dy * d[h0, 1, None]) / d2[h0, None], -0.5, 0.5)
        val = (dx - u * d[h0, 0, None]) ** 2 + (dy - u * d[h0, 1, None]) ** 2
        ii, jj = np.nonzero(val < r * r)
        key = Y[ii, jj] * stride + X[ii, jj]
        require(key.min() >= 0 and key.max() < len(best), "Cell outside bounds")
        dist = val[ii, jj]
        np.minimum.at(best, key, dist)
        take = dist == best[key]
        idx[key[take]] = start + ii[take]
    keys = np.flatnonzero(idx >= 0)
    return keys, idx[keys], step**2


def flow_decks(pr, base, end, decks, conn, skin):
    step = 0.044
    combined = np.vstack([end, *decks, conn, skin])
    origin = combined[:, :2].min(0) - 1.0
    stride = int(np.ceil((np.ptp(combined[:, :2], axis=0).max() + 2.0) / step))
    floor = np.full(stride**2, base)
    last = end
    paths = []
    for j, p in enumerate(decks + [conn, skin[1:]]):
        top = j == len(decks) + 1
        back = j == len(decks)
        a = np.vstack([last, p])
        last = p[-1]
        dist = np.diff(arc(a))
        ctr = (a[1:] + a[:-1]) * 0.5
        cells, owner, cell_area = measure_tracks(a, 0.225 if not back else 0.164, origin, stride, step)
        height = ctr[owner, 2] - floor[cells]
        if not top and not back:
            height = np.clip(height, 0.013, a[-1, 2] - (base if not j else decks[j - 1][-1, 2]))
        elif back:
            height = np.clip(height, 0.018, 0.159)
        else:
            frac = float(np.mean(height > 0.28))
            pr.info.update(
                deep_cells_fraction=round(frac, 5), skin_gap_p95_mm=round(float(np.percentile(height, 95)), 4)
            )
            require(frac < 0.045, "Insufficient support under the top skin.")
            height = np.clip(height, 0.058, 0.215)
        volume = np.bincount(owner, weights=height * cell_area, minlength=len(dist))
        floor[cells] = np.maximum(floor[cells], ctr[owner, 2])
        rho = smooth(volume / dist, 3 if not top else 4)
        radius = np.linalg.norm(ctr[:, :2] - pr.C, axis=1)
        if not top and not back:
            rho = np.clip(0.986 * rho, 0.010, 0.046)
            f = np.minimum(feed(a, 16.0 - (j >= 5) * 2.0), 60 * (6 + 6 * radius))
        elif back:
            rho = np.clip(0.82 * rho, 0.009, 0.035)
            f = np.full(len(dist), 360.0)
        else:
            d = arc(a)
            left = d[-1] - d[1:]
            rho = np.clip(rho * 0.972, 0.022, 0.078)
            # Limit the area assigned to the open end of the last turn.
            # A gentle metering reduction unloads pressure before lift.
            nominal = (pr.top - decks[-1][-1, 2]) * 0.298
            lim = nominal + 0.047 * ease((radius - 0.35) / 1.16)
            rho = np.minimum(rho, lim)
            blend = ease((3.6 - left) / 3.6)
            rho = (1 - blend) * rho + blend * (0.019 + 0.012 * ease(left / 2.7))
            entry = ease(1.0 - d[1:] / 1.35)
            rho = (1 - entry) * rho + entry * 0.030
            f = np.minimum(feed(a, 13.5, 4.5), 60 * (4.5 + radius * 5.5))
        paths.append(assigned(a, rho, 15 * np.rint(f / 15)))
    return paths


def plan(pr, head: Measurements):
    """Return the initial XYZ and grouped XYZ, relative E and feed moves.

    Each group describes one role. One row corresponds to one set of Orca
    progress markers. No travel interrupting the continuous path is allowed.
    """
    skin = make_skin(pr)
    tops, rs = wall_radii(pr, skin=skin)
    rows = []
    for j, r in enumerate(rs):
        z = tops[j + 1]
        other = rs[min(j + 1, len(rs) - 1)]
        origin, w = wall(
            pr, r, other, tops[j], z, tops[j] - tops[j - 1], j == 0, skin if j == len(rs) - 1 else None
        )
        if not j:
            start = origin
        else:
            require(
                np.linalg.norm(origin - rows[-1][2][-1][1][-1, :3]) < 0.0001, "Internal wall continuity error."
            )
        if j == len(rs) - 1:
            prev = rows[-1][2][0][1][:, :2] - pr.C
            curr = w[:, :2] - pr.C
            theta = np.arctan2(curr[:, 1], curr[:, 0])
            space = np.interp(
                theta, np.arctan2(prev[:, 1], prev[:, 0]), np.linalg.norm(prev, axis=1), period=TAU
            ) - np.linalg.norm(curr, axis=1)
            pr.info.update(last_wall_step_mm=round(float(space.max()), 4))
            require(space.max() < 0.62, "Insufficient support at the crown perimeter.")
        groups = [("wall", w, 0.41)]
        if j < len(rs) - 1:
            groups.extend(double_spiral(pr, r, other, w[-1, :3], z, z - tops[j]))
        rows.append((j + 1, float(z), groups))
    end = w[-1, :3]
    decks, conn = build_end(pr, end, skin)
    tracks = flow_decks(pr, tops[-2], end, decks, conn, skin)
    groups.append(("terrace", tracks[0], 0.37))
    for tr in tracks[1:-2]:
        groups = [("terrace", tr, 0.37)]
        rows.append((0, float(tr[-1, 2]), groups))
    groups.append(("ramp", tracks[-2], 0.34))
    rows.append((len(rs) + 1, pr.top, [("skin", tracks[-1], 0.3492)]))
    start = np.array([round(float(q), 5 if i == 2 else 4) for i, q in enumerate(start)])
    widths = []
    arrays = []
    for n, z, groups in rows:
        for role, tr, width in groups:
            tr[:, :2] = tr[:, :2].round(4)
            tr[:, 2] = tr[:, 2].round(5)
            tr[:, 3] = tr[:, 3].round(7)
            arrays.append(tr)
            widths.append(np.full(len(tr), width))
    data = np.vstack(arrays)
    xyz = np.vstack([start, data[:, :3]])
    ds = np.diff(arc(xyz))
    require(
        np.all(np.isfinite(data)) and np.all(data[:, 3:] > 0) and ds.min() > 0.012 and ds.max() < 0.43,
        "Malformed or tiny extrusion move.",
    )
    v = data[:, 4] / (60 * ds)
    flow = float(np.max(v * data[:, 3]) * FIL)
    vz = float(np.max(v * abs(np.diff(xyz[:, 2]))))
    require(flow < 5 and vz < 4, "Excessive extrusion or vertical speed (%.3f, %.3f)." % (flow, vz))
    pr.info.update(
        wall_turns=len(rs),
        max_retreat_mm=round(float(np.max(-np.diff(rs, axis=0))), 4),
        max_flow_mm3_s=round(flow, 4),
        max_z_speed_mm_s=round(vz, 4),
        part_E_mm=round(float(data[:, 3].sum()), 3),
        motion_s=round(float(np.sum(1 / v)), 2),
    )
    pr.info["clearance"] = head.screen(xyz, np.concatenate(widths), pr.base)
    return start, rows
