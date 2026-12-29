"""Planar objects with extras: curved-bottom clipping, curved support interface, waves, catenary bridges.

Each handler gets one of Orca's moves and returns replacement lines, or None
to leave the move to the normal handling."""

from __future__ import annotations

import math

import numpy as np
import shapely

from .motion import hold, simplify
from .scan import Ann, move_points, rebuild

_NO_CLIP = ("support", "brim", "skirt", "prime", "wipe")


def planar_move(rw, k: int, o, a: Ann, line: str) -> list[str] | None:
    if o.helical is not None:
        res = helical(rw, k, o, a)
        if res is not None:
            return res
    if o.curved_interface is not None:
        res = curved_interface(rw, k, o, a)
        if res is not None:
            return res
    if o.clip_by_z:
        res = clip(rw, k, o, a)
        if res is not None:
            return res
    if o.bridge_params is not None:
        res = bridges(rw, k, o, a)
        if res is not None:
            return res
    if o.wave is not None:
        return waves(rw, k, o, a)
    return None


def _xy_extrusion(rw, k: int, level: bool = True) -> bool:
    """A move that extrudes and changes XY (and, with ``level``, stays at its layer's Z)."""
    st, mv = rw.st, rw.mv
    s, e = mv.start[k], mv.end[k]
    return (mv.de[k] > 0 and (abs(e[0] - s[0]) > 1e-9 or abs(e[1] - s[1]) > 1e-9)
            and not (level and "Z" in mv.words[k] and abs(e[2] - st.cmd_z) > 1e-9))


def _clip_path(rw, k: int, o, a: Ann, travel: bool = False):
    """The clip area of move ``k``'s layer and the move along its path (object frame), or None where the clip
    doesn't apply (``travel``: a travel too)."""
    st, mv = rw.st, rw.mv
    area = o.clip_by_z.get(round(a.layer_z, 3)) if o.clip_by_z else None
    if area is None or any(t in a.feature.lower() for t in _NO_CLIP):
        return None
    if not _xy_extrusion(rw, k, level=False):  # (Z contouring moves too)
        e0, e1 = mv.start[k], mv.end[k]
        if not (travel and mv.de[k] == 0 and "Z" not in mv.words[k] and (e0[0], e0[1]) != (e1[0], e1[1])):
            return None
    off = o.offsets.get(a.obj[2])
    if off is None:
        return None
    P = move_points(int(mv.arc[k]), mv.ij[k], (st.x, st.y, st.cmd_z), mv.end[k], 0.25)[:, :2] - np.asarray(off, dtype=float)
    seg = shapely.LineString([tuple(q) for q in P])
    return (area, seg, off, P) if seg.length > 1e-9 else None


def _cuts(seg, area) -> list[tuple[float, float]]:
    """The stretches of ``seg`` inside ``area``, as distances along it. None where it only touches the edge."""
    inter, cuts = seg.intersection(area), []
    for g in getattr(inter, "geoms", [inter]):
        if isinstance(g, shapely.LineString) and g.length > 1e-6:
            cuts.append(tuple(sorted((seg.project(shapely.Point(g.coords[0])), seg.project(shapely.Point(g.coords[-1]))))))
    return cuts


def clip_state(rw, k: int, o, a: Ann) -> str | None:
    """Move ``k`` (an extrusion or a travel) where its layer is left out: "whole", "part" (an extrusion only, which
    :func:`clip` then splits) or None. While the nozzle waits after left-out moves it stays there: one travel later,
    to where Orca prints again."""
    got = _clip_path(rw, k, o, a, travel=True)
    if got is None:
        return None
    area, seg = got[0], got[1]
    shapely.prepare(area)
    if area.contains(seg):
        return "whole"
    # a line that only touches the edge is printed whole: "part" would leave its travel to clip, which has nothing to
    # leave out there, and the nozzle printed on from where it waited (R141)
    return "part" if rw.mv.de[k] > 0 and area.intersects(seg) and _cuts(seg, area) else None


def clip(rw, k: int, o, a: Ann) -> list[str] | None:
    """Leave out the part of a planar extrusion inside a curved-bottom band, or where the part's layers wait for a
    curved bottom piece (the plugin prints them after it). An arc is followed along its circle; a move left out
    whole waits for the next one printed (one travel for a run of them)."""
    st, s, mv = rw.st, rw.s, rw.mv
    got = _clip_path(rw, k, o, a)
    if got is None:
        return None
    area, seg, off, P = got
    w, tgt, de = mv.words[k], mv.end[k], float(mv.de[k])
    if not seg.intersects(area):
        return None
    shapely.prepare(area)
    if area.contains(seg):
        out = rw._skip(k, de, "moves_clipped")
        rw.clip_wait = rw.skip_from
        return out
    cuts = _cuts(seg, area)
    if not cuts:
        return None
    L = seg.length
    stops, kinds, cur = [0.0], [], 0.0
    for a0, a1 in sorted(cuts):
        if a0 > cur + 1e-6:
            stops.append(a0)
            kinds.append("out")
        stops.append(max(a1, cur))
        kinds.append("in")
        cur = max(a1, cur)
    if cur < L - 1e-6:
        stops.append(L)
        kinds.append("out")
    cum = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(P[:, 0]), np.diff(P[:, 1])))])

    def along(sa, sb):  # the polyline's corners between two places on it, and where it ends
        inner = [P[i] for i in np.nonzero((cum > sa + 1e-9) & (cum < sb - 1e-9))[0]]
        end = np.asarray(seg.interpolate(sb).coords[0])
        return inner + [end]

    runs = [((sa, sb), kind) for (sa, sb), kind in zip(zip(stops[:-1], stops[1:]), kinds) if sb - sa >= 1e-9]
    pre = []
    if rw.skip_from is not None:  # the nozzle waits after moves left out: one travel from there, past this
        to = None                 # move's own left-out start if it has one
        if runs and runs[0][1] == "in":
            (sa, sb), _ = runs.pop(0)
            q = np.asarray(seg.interpolate(sb).coords[0])
            to = (float(q[0] + off[0]), float(q[1] + off[1]))
            st.emit_e(0.0, de * (sb - sa) / max(L, 1e-12))  # Orca's E moves on, ours doesn't
        pre += rw._resume(to)
    if st.real_z is not None:  # lifted by a travel of the plugin's: down to the layer first, as Orca's moves
        pre.append(rw._zmove(st.cmd_z, "restore height"))
        st.real_z = None
    out, feed = [], w.get("F")
    can_retract = s.retract_length > 0 or s.firmware_retract
    for i, ((sa, sb), kind) in enumerate(runs):
        pts = along(sa, sb)
        if kind == "out":
            prev, lens = np.asarray(seg.interpolate(sa).coords[0]), []
            for q in pts:
                lens.append(math.hypot(q[0] - prev[0], q[1] - prev[1]))
                prev = q
            for q, ln in zip(pts, lens):
                share = ln / max(L, 1e-12)
                out.append(rebuild("G1", q[0] + off[0], q[1] + off[1], None, st.emit_e(de * share, de * share), feed))
                feed = None
            continue
        # no plastic here: a travel, over finished shells if needed
        ps = np.asarray(seg.interpolate(sa).coords[0])
        gx, gy, share = pts[-1][0] + off[0], pts[-1][1] + off[1], (sb - sa) / max(L, 1e-12)
        if i == len(runs) - 1 and sb >= L - 1e-6 and i > 0:  # left out to the move's end: the nozzle waits
            st.emit_e(0.0, de * share)
            rw.skip_from = rw.clip_wait = (float(ps[0] + off[0]), float(ps[1] + off[1]))
            continue
        safe = rw.obstacle_height(ps[0] + off[0], ps[1] + off[1], gx, gy, st.cmd_z)
        need = rw.raised.max_along(ps[0] + off[0], ps[1] + off[1], gx, gy)
        if need is not None and need > st.cmd_z + 0.05:  # lines of a curved skin, printed higher than this layer
            safe = max(safe if safe is not None else st.cmd_z, need + s.travel_lift)
        long_gap = (sb - sa) > 1.0 and can_retract
        if long_gap:
            out.append(rw._retract())
        if safe is not None:
            out.append(rw._zmove(safe))
        out.append(rebuild("G1", gx, gy, None, st.emit_e(0.0, de * share) if not st.relative_e else None, None))
        if safe is not None:
            out.append(rw._zmove(st.cmd_z))
        if long_gap:
            out.append(rw._unretract())
        feed = w.get("F")
    st.moved(tgt)
    rw.bump("moves_clipped")
    return pre + out


def waves(rw, k: int, o, a: Ann) -> list[str] | None:
    """Ripple a top-surface (or sparse-infill) extrusion."""
    st, s, mv = rw.st, rw.s, rw.mv
    feat = a.feature.lower()
    if (o.wave_mode == "top" and feat != "top surface") or \
            (o.wave_mode == "infill" and feat not in ("sparse infill", "internal infill")):
        return None
    if not _xy_extrusion(rw, k):
        return None
    off = o.offsets.get(a.obj[2])
    if off is None:
        return None
    w, tgt, de = mv.words[k], mv.end[k], float(mv.de[k])
    h = max(a.height, 1e-3)
    fn = o.wave.top_dz(h) if o.wave_mode == "top" else o.wave.infill_dz(h)
    pts = move_points(int(mv.arc[k]), mv.ij[k], (st.x, st.y, st.cmd_z), tgt,
                      min(s.max_segment, max(o.wave.wavelength / 16.0, 0.1)))
    dz = np.asarray(fn(pts[:, 0] - off[0], pts[:, 1] - off[1]), dtype=float)
    z = st.cmd_z + dz
    seg_xy = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1]))
    share = seg_xy / max(seg_xy.sum(), 1e-12)
    # top: the bead is h + dz high; infill: every layer rides the same wave, nested, same thickness
    fl = np.clip((h + 0.5 * (dz[1:] + dz[:-1])) / h, 0.3, 2.0) if o.wave_mode == "top" else np.ones(len(seg_xy))
    des = de * share * fl
    keep = simplify(np.column_stack([pts[:, 0], pts[:, 1], z]), fl, tol=s.z_tolerance)
    out, cur = [], st.z
    z0 = hold(cur, float(z[0]), s.z_hold)
    if abs(cur - z0) > 1e-9:
        out.append(rw._zmove(z0))
    cur, feed = z0, w.get("F")
    for a_i, b_i in zip(keep[:-1], keep[1:]):
        e_mm = float(des[a_i:b_i].sum())
        e_word = st.emit_e(e_mm, float((de * share)[a_i:b_i].sum()))
        cur = hold(cur, float(z[b_i]), s.z_hold)
        f = rw.flow_feed(e_mm, math.hypot(float(seg_xy[a_i:b_i].sum()), float(z[b_i] - z[a_i])), feed if a_i == keep[0] else None)
        out.append(rebuild("G1", pts[b_i, 0], pts[b_i, 1], cur, e_word, f))
    st.real_z = cur if abs(cur - tgt[2]) > 1e-6 else None
    st.moved(tgt)
    rw.raised.add(pts[:, 0], pts[:, 1], z)
    rw.record(a.layer, pts[:, 0], pts[:, 1], z, False)
    rw.bump("wave_moves")
    return out


def bridges(rw, k: int, o, a: Ann) -> list[str] | None:
    """Catenary bridges, and extra plastic in the layer above over the dip."""
    from ..bridges import DipMap, dip_points

    st, s, mv = rw.st, rw.s, rw.mv
    key, lz = a.obj, round(a.layer_z, 3)
    dips = rw.__dict__.setdefault("_dips", {})  # label -> {"z": layer, "map": this layer's, "active": the one below}
    rec = dips.get(key)
    if rec is None or rec["z"] != lz:
        prev = rec["map"] if rec is not None and rec["map"] is not None and rec["map"].any else None
        rec = dips[key] = {"z": lz, "map": None, "active": prev}
    if mv.arc[k] or st.real_z is not None or not _xy_extrusion(rw, k):
        return None
    off = o.offsets.get(key[2])
    if off is None:
        return None
    tgt, de, feed = mv.end[k], float(mv.de[k]), mv.words[k].get("F")
    p0, p1 = (st.x - off[0], st.y - off[1]), (tgt[0] - off[0], tgt[1] - off[1])
    air = o.bridge_air.get(lz)
    feat = a.feature.lower()
    if "bridge" in feat and "internal" not in feat and air is not None:
        pts = dip_points(p0, p1, air, a.height, o.bridge_params)
        if pts is None:
            return None
        if rec["map"] is None:
            rec["map"] = DipMap.around(air.bounds, 0.5)
        rec["map"].add(pts, a.width)
        share = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1]))
        share = share / max(share.sum(), 1e-12)
        out = [rebuild("G1", pts[i, 0] + off[0], pts[i, 1] + off[1], st.cmd_z + pts[i, 2],
                       st.emit_e(float(de * share[i - 1]), float(de * share[i - 1])), feed if i == 1 else None)
               for i in range(1, len(pts))]
        st.moved(tgt)
        rw.bump("bridges_curved")
        return out
    active = rec["active"]
    if active is None:
        return None
    # the layer above a curved bridge: fill the dip with extra plastic
    n = max(2, int(math.ceil(math.hypot(p1[0] - p0[0], p1[1] - p0[1]) / s.max_segment)) + 1)
    t = np.linspace(0.0, 1.0, n)
    xs, ys = p0[0] + (p1[0] - p0[0]) * t, p0[1] + (p1[1] - p0[1]) * t
    depth = active.sample(0.5 * (xs[1:] + xs[:-1]), 0.5 * (ys[1:] + ys[:-1]))
    if not np.any(depth > 1e-4):
        return None
    h = max(a.height, 1e-3)
    fac = np.minimum((h + depth) / h, 2.0)
    part, step = de / (n - 1), math.hypot(p1[0] - p0[0], p1[1] - p0[1]) / (n - 1)
    out = [rebuild("G1", xs[i] + off[0], ys[i] + off[1], None, st.emit_e(float(part * fac[i - 1]), float(part)),
                   rw.flow_feed(float(part * fac[i - 1]), step, feed if i == 1 else None)) for i in range(1, n)]
    st.moved(tgt)
    rw.bump("bridge_fill_moves")
    return out


def curved_interface(rw, k: int, o, a: Ann) -> list[str] | None:
    """Orca's support under a curved bottom: its top layers bend up to where the plugin's own curved interface
    layer starts (``S``: that layer's underside, or the underside less the gap when Orca's interface is kept).
    Orca's flat support steps under the curve, leaving up to a layer of air; the top ``n`` layers share the
    missing height: at a point where the step leaves ``d`` (0 <= d < layer height), the top layer rises by d,
    the next by d (n - 1) / n... so each is d / n thicker and the top meets ``S``; plastic follows the thicker
    bead. Orca's support above ``S`` (its top layer, where the plugin prints the interface) is left out."""
    from ..geometry.raster import sample
    from .motion import bead_ratio

    st, s, mv = rw.st, rw.s, rw.mv
    if "support" not in a.feature.lower() or not _xy_extrusion(rw, k):
        return None
    off = o.offsets.get(a.obj[2])
    if off is None:
        return None
    grid, S, n = o.curved_interface
    w, tgt, de = mv.words[k], mv.end[k], float(mv.de[k])
    h = max(a.height, 1e-3)
    pts = move_points(int(mv.arc[k]), mv.ij[k], (st.x, st.y, st.cmd_z), tgt, s.max_segment)
    top = np.asarray(sample(S, grid, pts[:, 0] - off[0], pts[:, 1] - off[1]), dtype=float) + o.z_shift
    gap = top - st.cmd_z  # from this layer's top up to where the support should end here
    over = np.isfinite(gap) & (gap < -1e-4)  # this layer reaches above it: left out
    rank = np.floor(gap / h + 1e-6)
    live = np.isfinite(gap) & (gap > 1e-4) & (rank >= 0) & (rank < n)
    if not live.any() and not over.any():
        return None
    seg_xy = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1]))
    if over.all():
        return rw._skip(k, de, "interface_moves_left_out")
    d = np.where(live, gap - rank * h, 0.0)
    dz = np.where(live, d * (n - rank) / n, 0.0)
    z = st.cmd_z + dz
    share = seg_xy / max(seg_xy.sum(), 1e-12)
    thick = np.where(live, d / n, 0.0)
    fl = np.asarray(bead_ratio(np.clip((h + 0.5 * (thick[1:] + thick[:-1])) / h, 1.0, 2.0), h, a.width), dtype=float)
    gone = over[1:] | over[:-1]  # a segment touching a left-out point prints nothing
    fl = np.where(gone, 0.0, fl)
    des = de * share * fl
    keep = simplify(np.column_stack([pts[:, 0], pts[:, 1], z]), np.where(gone, -1.0, fl), tol=s.z_tolerance)
    out, cur = [], st.z
    z0 = min(hold(cur, float(z[0]), s.z_hold), float(z[0]))
    if abs(cur - z0) > 1e-9:
        out.append(rw._zmove(z0))
    cur, feed = z0, w.get("F")
    can_retract = s.retract_length > 0 or s.firmware_retract
    retracted = False  # over a long run of left-out support
    f_next = feed  # the speed goes on the first printing move (and the first after a run left out)
    for a_i, b_i in zip(keep[:-1], keep[1:]):
        empty = bool(gone[a_i:b_i].all())
        if empty and not retracted and can_retract and seg_xy[a_i:b_i].sum() > 1.0:
            out.append(rw._retract())
            retracted = True
        elif not empty and retracted:
            out.append(rw._unretract())
            retracted = False
        cur = min(hold(cur, float(z[b_i]), s.z_hold), float(z[b_i]))  # held only lower: never into the gap
        orca = float((de * share)[a_i:b_i].sum())
        if empty:
            out.append(rebuild("G1", pts[b_i, 0], pts[b_i, 1], cur, None if st.relative_e else st.emit_e(0.0, orca), None))
            f_next = feed
            continue
        e_mm = float(des[a_i:b_i].sum())
        f = rw.flow_feed(e_mm, math.hypot(float(seg_xy[a_i:b_i].sum()), float(z[b_i] - z[a_i])), f_next)
        out.append(rebuild("G1", pts[b_i, 0], pts[b_i, 1], cur, st.emit_e(e_mm, orca), f))
        f_next = None
    if retracted:
        out.append(rw._unretract())
    st.real_z = cur if abs(cur - tgt[2]) > 1e-6 else None
    st.moved(tgt)
    printed = ~over
    rw.raised.add(pts[printed, 0], pts[printed, 1], z[printed])
    rw.record(a.layer, pts[printed, 0], pts[printed, 1], z[printed], True)
    rw.bump("interface_moves_curved")
    if over.any():
        rw.bump("interface_moves_left_out")
    return out


_WALLS = ("outer wall", "overhang wall")


def _move_length(mv, k: int) -> float:
    pts = move_points(int(mv.arc[k]), mv.ij[k], mv.start[k], mv.end[k], 0.5)
    return float(np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1])).sum())


def _loop_xy(mv, ks) -> np.ndarray:
    """A loop's outline, arcs along their circles (Orca writes round walls as a few arcs on Bambu printers:
    their end points alone make a square inside the circle)."""
    parts = [move_points(int(mv.arc[k]), mv.ij[k], mv.start[k], mv.end[k], 0.5)[:, :2] for k in ks]
    return np.vstack([parts[0][:1]] + [q[1:] for q in parts]).astype(float)


def _area(p: np.ndarray) -> float:
    return 0.5 * float(np.dot(p[:-1, 0], p[1:, 1]) - np.dot(p[1:, 0], p[:-1, 1]))


def _resample(p: np.ndarray, step: float) -> np.ndarray:
    L = np.hypot(np.diff(p[:, 0]), np.diff(p[:, 1]))
    s = np.concatenate([[0.0], np.cumsum(L)])
    t = np.linspace(0.0, s[-1], max(2, int(s[-1] / step) + 1))
    return np.column_stack([np.interp(t, s, p[:, 0]), np.interp(t, s, p[:, 1])])


def _at_along(p: np.ndarray, q) -> float:
    """How far along the polyline ``p`` the point nearest ``q`` is."""
    a, b = p[:-1], p[1:]
    d = b - a
    L = np.hypot(d[:, 0], d[:, 1])
    t = np.clip(((q[0] - a[:, 0]) * d[:, 0] + (q[1] - a[:, 1]) * d[:, 1]) / np.maximum(L * L, 1e-12), 0.0, 1.0)
    e = np.hypot(a[:, 0] + d[:, 0] * t - q[0], a[:, 1] + d[:, 1] * t - q[1])
    i = int(np.argmin(e))
    return float(L[:i].sum() + L[i] * t[i])


def _gap(p: np.ndarray, q: np.ndarray) -> float:
    """The closest two resampled polylines come."""
    best = math.inf
    for c in range(0, len(p), 256):
        blk = p[c:c + 256]
        best = min(best, float(np.sqrt(((blk[:, None, :] - q[None, :, :]) ** 2).sum(-1)).min()))
    return best


def _helix_runs(rw) -> dict:
    """move -> (distance along its loop where it starts, where it ends, the loop's length) for every closed
    wall loop that can rise one layer along its length and meet the next layer's loop at the seam: those
    whose start is near the start of a loop under it (Orca's seam Aligned). Outer wall: only the outer walls.
    All walls: the inner ones too, each measured from the seam of the outer wall beside it, so loops side by
    side are at the same height; a loop running the other way round from a wall beside it stays flat."""
    cached = rw.__dict__.get("_helix")
    if cached is not None:
        return cached
    mv, ann = rw.mv, rw.ann
    runs, loops, cur = {}, [], []
    which: dict = {}
    inner_at = set()  # (object, layer) with an inner wall or infill: not one wall thick

    def mode(obj):
        if obj not in which:
            o = rw.tf(obj) if obj is not None else None
            hp = o.helical if o is not None else None
            which[obj] = None if hp is None else (hp[4] if len(hp) > 4 else "outer")
        return which[obj]

    def flush():
        if len(cur) >= 2:
            ks = [k for k, _, _ in cur]
            p0, p1 = mv.start[ks[0]], mv.end[ks[-1]]
            a = ann[int(mv.line[ks[0]])]
            if math.hypot(p1[0] - p0[0], p1[1] - p0[1]) <= max(1.0, 2.5 * a.width):
                loops.append((a.obj, a.layer, ks, [ln for _, ln, _ in cur], (float(p0[0]), float(p0[1])),
                              cur[0][2], a.width))
        cur.clear()

    prev = None
    for k in range(len(mv.line)):
        a = ann[int(mv.line[k])]
        s_, e_ = mv.start[k], mv.end[k]
        moves_xy = abs(e_[0] - s_[0]) > 1e-9 or abs(e_[1] - s_[1]) > 1e-9
        if not moves_xy and mv.de[k] == 0:
            continue  # a feed or a pure E line: not a break in the loop
        f = a.feature.lower()
        if mv.de[k] > 0 and (f == "inner wall" or ("infill" in f and "gap" not in f) or "surface" in f):
            inner_at.add((a.obj, a.layer))
        every = f == "inner wall" and mode(a.obj) == "all"
        wall = ((f in _WALLS or every) and mv.de[k] > 0 and moves_xy and "Z" not in mv.words[k]
                and not mv.relative[k])
        key = (a.obj, a.layer)
        kind = "inner" if f == "inner wall" else "outer"
        if wall and cur and key == prev and (f == "overhang wall" or kind == cur[0][2]):
            cur.append((k, _move_length(mv, k), kind))
        else:
            flush()
            if wall and f != "overhang wall":
                cur.append((k, _move_length(mv, k), kind))
        prev = key
    flush()
    by_obj: dict = {}
    for obj, layer, ks, lens, start, kind, width in loops:
        by_obj.setdefault(obj, {}).setdefault(layer, []).append((ks, lens, start, kind, width))
    skipped = reversed_ = one_wall = 0
    zs = {}
    for obj, layer, ks, *_ in loops:
        zs.setdefault((obj, layer), ann[int(mv.line[ks[0]])].layer_z)
    for obj, per_layer in by_obj.items():
        spun = set()
        o = rw.tf(obj) if obj is not None else None
        jump = o.helical[3] if o is not None and o.helical is not None else 2.0
        layers = sorted(per_layer)
        for i, layer in enumerate(layers):
            below = per_layer[layers[i - 1]] if i > 0 and layers[i - 1] == layer - 1 else []
            here = per_layer[layer]
            shift = [0.0] * len(here)
            flat = [False] * len(here)
            if mode(obj) == "all" and len(here) > 1:
                xy = [_loop_xy(mv, ks) for ks, *_ in here]
                sign = [_area(p) > 0 for p in xy]
                fine = [_resample(p, 0.25) for p in xy]
                box = [np.concatenate([p.min(0), p.max(0)]) for p in xy]
                reach = o.helical[5] if len(o.helical) > 5 else 0.5  # the nozzle's flat tip, radius

                def gap(n, m, within=math.inf):
                    b, c = box[n], box[m]
                    if b[0] - c[2] > within or c[0] - b[2] > within or b[1] - c[3] > within or c[1] - b[3] > within:
                        return math.inf
                    return _gap(fine[n], fine[m])

                # outer walls first, the largest first: where two walls side by side would climb opposite ways
                # round (Orca prints the walls around a hole clockwise, the outline's counter-clockwise) the
                # second stays flat; the tip of a nozzle on one would press into the other
                spiral = []
                for n in sorted(range(len(here)), key=lambda n: (here[n][3] != "outer", -abs(_area(xy[n])))):
                    near = reach + 0.5 * here[n][4]
                    if any(sign[m] != sign[n] and gap(n, m, near) < near for m in spiral):
                        flat[n] = True
                        reversed_ += 1
                    else:
                        spiral.append(n)
                for n, (ks, lens, start, kind, width) in enumerate(here):
                    if flat[n] or kind != "inner":
                        continue
                    outer = [m for m in range(len(here)) if here[m][3] == "outer" and sign[m] == sign[n]]
                    if not outer:
                        continue
                    ref = min(outer, key=lambda m: gap(n, m))  # measured from the seam of the outer wall beside it
                    total = float(sum(lens))
                    d = (total - _at_along(xy[n], here[ref][2])) % total  # its start, after the outer seam
                    shift[n] = d - total if d > 0.5 * total else d
            for n, (ks, lens, start, kind, width) in enumerate(here):
                if flat[n]:
                    continue
                # the first helical layer has no loop under it to meet; later ones need one nearby
                if below and min(math.hypot(start[0] - b[2][0], start[1] - b[2][1]) for b in below) > jump:
                    skipped += 1
                    continue
                if abs(shift[n]) > jump:  # its seam is not beside the outer wall's
                    skipped += 1
                    continue
                total, s0 = float(sum(lens)), 0.0
                if total < 3.0:
                    continue
                for k, ln in zip(ks, lens):
                    runs[k] = (s0, s0 + ln, total, shift[n])
                    s0 += ln
                spun.add(layer)
        # (R110) one wall thick (no inner wall, no infill) where it spirals: what Orca's Spiral vase prints, without
        # the retraction and lift at each layer change
        hp = o.helical if o is not None else None
        spun = [ly for ly in spun if hp is None or hp[0] < zs[(obj, ly)] < hp[1]]
        clean = sum((obj, ly) not in inner_at for ly in spun)  # a floor or a lid may reach a little way in
        if clean >= 5 and clean >= 0.9 * len(spun):
            one_wall += 1
    rw.__dict__["_helix"] = runs
    if skipped:
        rw.bump("helical_loops_skipped", skipped)
    if reversed_:
        rw.bump("helical_loops_reversed", reversed_)
    if one_wall:
        rw.bump("helical_one_wall", one_wall)
    return runs


def _helix_amp(hp, z: float, h: float) -> float:
    """How much of a layer's rise a loop at ``z`` takes: 0 below the start and above the stop, 1 between,
    ramping over the transition layers."""
    z0, z1, n = hp[0], hp[1], max(int(hp[2]), 1)
    return float(min(max(min((z - z0) / (n * h), (z1 - z) / (n * h)), 0.0), 1.0))


def helical(rw, k: int, o, a: Ann) -> list[str] | None:
    """A wall rises one layer height along each loop: from half a layer under its layer at the seam to
    half a layer over it at the loop's end, where the next layer's loop starts. No step at the seam; beside
    a flat wall it is never more than half a layer off (as Z anti-aliasing), beside a spiralling one level."""
    from .motion import bead_ratio

    st, s, mv = rw.st, rw.s, rw.mv
    if a.feature.lower() not in _WALLS and a.feature.lower() != "inner wall":  # inner: only with All walls
        return None
    r = _helix_runs(rw).get(k)
    if r is None:
        return None
    h = max(a.height, 1e-3)
    amp = _helix_amp(o.helical, st.cmd_z, h)
    if amp <= 0:
        return None
    amp_below = _helix_amp(o.helical, st.cmd_z - h, h)
    s0, s1, total, shift = r
    w, tgt, de = mv.words[k], mv.end[k], float(mv.de[k])
    pts = move_points(int(mv.arc[k]), mv.ij[k], (st.x, st.y, st.cmd_z), tgt, s.max_segment)
    seg_xy = np.hypot(np.diff(pts[:, 0]), np.diff(pts[:, 1]))
    along = s0 + np.concatenate([[0.0], np.cumsum(seg_xy)]) * ((s1 - s0) / max(float(seg_xy.sum()), 1e-12))
    frac = np.clip((along + shift) / total, -0.5, 1.5)  # an inner wall's seam a little off the outer one's
    pin = np.ones_like(frac)
    if a.feature.lower() == "inner wall":
        # an inner wall (hidden) stays at its layer near its seam: the outer wall starting half a layer down beside
        # its end would put the nozzle's flat tip a whole layer into it; this way half a layer, as beside a flat one
        reach = (o.helical[5] if len(o.helical) > 5 else 0.5) + a.width + abs(shift)
        pin = np.clip(np.minimum(along, total - along) / max(reach, 1e-6) - 1.0, 0.0, 1.0)  # level, then easing in
    z = st.cmd_z + amp * h * (frac - 0.5) * pin
    share = seg_xy / max(seg_xy.sum(), 1e-12)
    fm = 0.5 * (frac[1:] + frac[:-1])
    pm = 0.5 * (pin[1:] + pin[:-1])
    thick = h + (amp - amp_below) * h * (fm - 0.5) * pm  # the loop under it rose less while the rise fades in
    fl = np.asarray(bead_ratio(np.clip(thick / h, 0.3, 2.0), h, a.width), dtype=float)
    des = de * share * fl
    keep = simplify(np.column_stack([pts[:, 0], pts[:, 1], z]), fl, tol=s.z_tolerance)
    out, cur = [], st.z
    if abs(cur - float(z[0])) > 1e-9:
        out.append(rw._zmove(float(z[0])))
    cur, feed = float(z[0]), w.get("F")
    for a_i, b_i in zip(keep[:-1], keep[1:]):
        e_mm = float(des[a_i:b_i].sum())
        e_word = st.emit_e(e_mm, float((de * share)[a_i:b_i].sum()))
        cur = float(z[b_i])  # no holding: the rise is the point
        f = rw.flow_feed(e_mm, math.hypot(float(seg_xy[a_i:b_i].sum()), float(z[b_i] - z[a_i])), feed if a_i == keep[0] else None)
        out.append(rebuild("G1", pts[b_i, 0], pts[b_i, 1], cur, e_word, f))
    st.real_z = cur if abs(cur - tgt[2]) > 1e-6 else None
    st.moved(tgt)
    rw.raised.add(pts[:, 0], pts[:, 1], z)
    rw.record(a.layer, pts[:, 0], pts[:, 1], z, False)
    rw.bump("helical_wall_moves")
    return out
