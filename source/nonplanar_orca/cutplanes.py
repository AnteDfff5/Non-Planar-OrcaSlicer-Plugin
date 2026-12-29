"""Cut planes placed with the Cut planes tool (Unlayered-style multiplanar).

A plane is stored per object, relative to the object (XY from the centre of
its bounding box, Z from its bottom), so it survives moving the object on the
plate::

    {"x": 0, "y": 0, "z": 8,      # a point on the plane (its centre)
     "ax": 0, "ay": 25,           # slope front to back (+ faces the front), left to right (+ faces the right)
     "tilt": 25, "dir": 0,        # the same as tilt and direction (older versions stored only these)
     "split": true,               # each separate piece above it is its own part
     "shape": "rect", "w": 30, "l": 20,   # optional: a rectangle (w along X, l along Y) or "circle" with "d";
                                          # without it the plane reaches across the whole object
     "spin": 30,                  # optional: a rectangle's sides turned from X and Y (0-90 deg; it turned with its object)
     "intersect": true,           # optional: goes through other planes (else it stops where it meets one)
     "parts": [{"at": [x, y, z], "build": "plane" | "vertical" | "lean" | {"tilt": t, "dir": d}}]}

A plane cuts only inside its shape, and where it meets another plane both
stop at the line they meet on: each keeps the side of the other its centre
is on (unless it is "intersect"). Past that line a plane is gone: it stops
no third plane there (R92). Both limits are an XY footprint on its
segments: everything above the plane over that footprint is the segment,
except a piece the plane cuts all of (a branch whose whole cross-section is
inside the shape): that piece is the segment to its tip, past the shape.

Everything above a plane is printed after the material below its cut face,
in layers perpendicular to its build direction. ``build``:

* ``"plane"``     layers parallel to the cut plane (default)
* ``"vertical"``  flat layers: the part is kept flat (unticked in the tool); its layers wait for the plane's
  cut parts, so it never stands above a tilted branch beside it
* ``"lean"``      layers perpendicular to the way the part leans
* ``{"tilt", "dir"}`` any direction

Parts are matched to their saved settings by the point ``at`` (the part's
centre when it was set), so editing the model a little keeps them.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field

import numpy as np
import shapely

from .planes import Segment
from .geometry.mesh import Mesh


def normal_from(tilt: float, direction: float) -> tuple[float, float, float]:
    """Unit vector tilted ``tilt`` degrees from vertical towards ``direction``
    (degrees, 0 = +X, 90 = +Y)."""
    t, d = math.radians(float(tilt)), math.radians(float(direction))
    return (math.sin(t) * math.cos(d), math.sin(t) * math.sin(d), math.cos(t))


def normal_from_angles(ax: float, ay: float) -> tuple[float, float, float]:
    """The plane with slope ``ax`` front to back (+: its face turns towards the viewer at
    -Y, the back edge rises) and ``ay`` left to right (+: its face turns to the right, the
    left edge rises): ``z = tan(ax) y - tan(ay) x``, normal ~ ``(tan ay, -tan ax, 1)``.
    The two are independent: changing one turns the plane about its own line along the other."""
    v = np.array([math.tan(math.radians(float(ay))), -math.tan(math.radians(float(ax))), 1.0])
    v /= np.linalg.norm(v)
    return float(v[0]), float(v[1]), float(v[2])


def angles_of(n) -> tuple[float, float]:
    """(ax, ay) of a plane's normal (it must point up)."""
    n = np.asarray(n, dtype=float)
    nz = max(float(n[2]), 1e-9)
    return math.degrees(math.atan(-float(n[1]) / nz)), math.degrees(math.atan(float(n[0]) / nz))


def plane_normal(p: dict) -> tuple[float, float, float]:
    """A stored plane's normal: from its two angles, or (older planes) its tilt and direction."""
    if p.get("ax") is not None or p.get("ay") is not None:
        return normal_from_angles(float(p.get("ax") or 0.0), float(p.get("ay") or 0.0))
    return normal_from(float(p.get("tilt", 0.0)), float(p.get("dir", 0.0)))


def tilt_dir_of(v) -> tuple[float, float]:
    v = np.asarray(v, dtype=float)
    v = v / max(np.linalg.norm(v), 1e-12)
    tilt = math.degrees(math.acos(max(-1.0, min(1.0, float(v[2])))))
    direction = math.degrees(math.atan2(float(v[1]), float(v[0]))) % 360.0 if tilt > 1e-6 else 0.0
    return tilt, direction


@dataclass
class Part:
    """A connected piece of the object above a cut plane."""

    vertices: np.ndarray  # indices into the mesh
    footprint: object  # shapely polygon (XY)
    centroid: tuple[float, float, float]
    base: tuple[float, float, float]  # centre of where it meets the plane
    lean: tuple[float, float]  # (tilt, direction) from base to centroid
    height: float = 0.0
    #: the plane's footprint cuts all of this piece (its whole cross-section lies inside it): its tilt follows the
    #: piece past the footprint (R92), and ``footprint`` is the whole piece's outline
    whole: bool = False


def _components(n: int, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Connected-component labels of a graph (edges a-b) by min-label hooking
    and pointer jumping (numpy only)."""
    lab = np.arange(n)
    if not len(a):
        return lab
    for _ in range(200):
        m = lab.copy()
        np.minimum.at(m, a, lab[b])
        np.minimum.at(m, b, lab[a])
        for _ in range(8):
            m2 = m[m]
            if np.array_equal(m2, m):
                break
            m = m2
        if np.array_equal(m, lab):
            break
        lab = m
    return lab


def _whole_pieces(v, edges, s, over, footprint, min_vertices: int) -> np.ndarray:
    """Vertices of the pieces over the plane that it cuts all of: every place where they cross the plane is inside
    ``footprint`` (R92). Shells that touch (an L made of two boxes; Orca splits a shared edge into two shells) or a
    corner of another shell beside it count as one piece; small corners (fewer than ``min_vertices``) never stop
    a piece being whole."""
    whole = np.zeros(len(v), dtype=bool)
    if not over.any():
        return whole
    up = over[edges[:, 0]] & over[edges[:, 1]]
    lab = _components(len(v), edges[up, 0], edges[up, 1])
    ce = edges[over[edges[:, 0]] != over[edges[:, 1]]]
    top = np.where(over[ce[:, 0]], ce[:, 0], ce[:, 1])
    bot = np.where(over[ce[:, 0]], ce[:, 1], ce[:, 0])
    t = s[top] / np.maximum(s[top] - s[bot], 1e-12)
    xp = (v[top] + t[:, None] * (v[bot] - v[top]))[:, :2]
    roots = np.unique(lab[over])
    if len(roots) > 2000:  # thousands of shells: leave them to the footprint
        return whole
    sizes = np.bincount(lab[over], minlength=len(v))
    hulls = []
    for r in roots:
        pts = np.vstack([v[over & (lab == r), :2], xp[lab[top] == r]])
        hulls.append(shapely.MultiPoint(pts).convex_hull.buffer(0.5))
    group = list(range(len(roots)))

    def find(a):
        while group[a] != a:
            group[a] = group[group[a]]
            a = group[a]
        return a

    tree = shapely.STRtree(hulls)
    for a, b in zip(*tree.query(hulls, predicate="intersects")):
        ra, rb = find(int(a)), int(find(int(b)))
        if ra != rb:
            group[ra] = rb
    near = footprint.buffer(1e-3)
    xin = shapely.contains_xy(near, xp[:, 0], xp[:, 1]) if len(xp) else np.zeros(0, dtype=bool)
    gid = np.array([find(k) for k in range(len(roots))])
    for g in np.unique(gid):
        members = roots[gid == g]
        big = members[sizes[members] >= min_vertices]
        mine = np.isin(lab[top], big)
        if mine.any() and xin[mine].all():
            whole |= over & np.isin(lab, members)
    return whole


def find_parts(mesh: Mesh, origin, normal, footprint=None, eps: float = 1e-6, min_vertices: int = 3) -> list[Part]:
    """Separate pieces of ``mesh`` above the plane (inside ``footprint``). A piece whose whole cross-section on the
    plane lies inside ``footprint`` (a branch the plane cuts through) is taken whole, past the footprint
    (``Part.whole``): its tilt goes on to its tip (R92)."""
    v, f = mesh.vertices, mesh.faces
    if not len(v):
        return []
    n = np.asarray(normal, dtype=float)
    n = n / np.linalg.norm(n)
    o = np.asarray(origin, dtype=float)
    s = (v - o) @ n
    over = s > eps
    edges = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    whole = np.zeros(len(v), dtype=bool)
    above = over.copy()
    if footprint is not None:
        whole = _whole_pieces(v, edges, s, over, footprint, min_vertices)
        above = over & (shapely.contains_xy(footprint, v[:, 0], v[:, 1]) | whole)
    if not above.any():
        return []
    up = above[edges[:, 0]] & above[edges[:, 1]]
    lab = _components(len(v), edges[up, 0], edges[up, 1])
    # where each piece meets the plane: the edges crossing it (not those that only leave the footprint: their
    # "crossing" was a point far off, R92)
    cross = (above[edges[:, 0]] != above[edges[:, 1]]) & (over[edges[:, 0]] != over[edges[:, 1]])
    ce = edges[cross]
    top = np.where(above[ce[:, 0]], ce[:, 0], ce[:, 1])
    bot = np.where(above[ce[:, 0]], ce[:, 1], ce[:, 0])
    t = s[top] / np.maximum(s[top] - s[bot], 1e-12)
    xpts = v[top] + t[:, None] * (v[bot] - v[top])
    parts, small = [], []
    for root in np.unique(lab[above]):
        idx = np.nonzero(above & (lab == root))[0]
        mine = lab[top] == root
        if len(idx) < min_vertices:
            if mine.any():
                small.append((idx, shapely.MultiPoint(np.vstack([v[idx, :2], xpts[mine][:, :2]])).convex_hull.buffer(0.5)))
            continue
        pts = v[idx]
        base_pts = xpts[mine] if mine.any() else pts[np.argsort(s[idx])[:3]]
        hull = shapely.MultiPoint(np.vstack([pts[:, :2], base_pts[:, :2]])).convex_hull.buffer(0.5)
        c = pts.mean(axis=0)
        b = base_pts.mean(axis=0)
        lean = tilt_dir_of(c - b) if np.linalg.norm(c - b) > 1e-6 else (0.0, 0.0)
        parts.append(Part(idx, hull, tuple(c.tolist()), tuple(b.tolist()), lean, float(s[idx].max()),
                          whole=bool(whole[idx].all())))
    # A corner of another shell over the plane (the Y's trunk under a branch: its top edge, 2 vertices) is too small
    # for a part, but left out it stays in the flat base beside the part it touches, printed to its top before that
    # part's tilted layers start right beside it (R84). It joins that part; its lean stays the part's.
    for idx, hull in small:
        for k, p in enumerate(parts):
            if p.footprint.intersection(hull).area > 1e-3:
                parts[k] = Part(np.concatenate([p.vertices, idx]), p.footprint.union(hull).convex_hull, p.centroid,
                                p.base, p.lean, max(p.height, float(s[idx].max())), whole=p.whole)
                break
    return _merge_overlapping(parts, v, n, o)


def _merge_overlapping(parts: list[Part], v, n, o) -> list[Part]:
    """Parts whose outlines overlap at all, seen from above, can't have
    separate layers (membership is by outline): merge them. Even a sliver
    counts: an L-part made of two touching boxes (two shells in one STL) gave
    two parts overlapping along their 1 mm seam, each starting its layers at
    another height, and both printed that strip (10 mm deep plough)."""
    merged = True
    while merged and len(parts) > 1:
        merged = False
        for i in range(len(parts)):
            for j in range(i + 1, len(parts)):
                a, b = parts[i].footprint, parts[j].footprint
                if a.intersection(b).area > 1e-3:
                    idx = np.concatenate([parts[i].vertices, parts[j].vertices])
                    pts = v[idx]
                    c = pts.mean(axis=0)
                    base = 0.5 * (np.asarray(parts[i].base) + np.asarray(parts[j].base))
                    lean = tilt_dir_of(c - base) if np.linalg.norm(c - base) > 1e-6 else (0.0, 0.0)
                    parts[i] = Part(idx, a.union(b).convex_hull, tuple(c.tolist()), tuple(base.tolist()), lean,
                                    max(parts[i].height, parts[j].height), whole=parts[i].whole and parts[j].whole)
                    del parts[j]
                    merged = True
                    break
            if merged:
                break
    return parts


def _build_vector(build, plane_n, part: Part | None, max_tilt: float):
    if build in (None, "", "plane"):
        return None
    if build == "vertical":
        return (0.0, 0.0, 1.0)
    if build == "lean":
        if part is None:
            return None
        tilt, d = part.lean
        return normal_from(min(tilt, max_tilt), d)
    if isinstance(build, dict):
        return normal_from(float(build.get("tilt", 0.0)), float(build.get("dir", 0.0)))
    return None


@dataclass
class PlanePlan:
    """What one stored plane turns into: segments and the parts they print."""

    index: int
    normal: tuple[float, float, float]
    origin: tuple[float, float, float]
    parts: list[Part] = field(default_factory=list)
    segments: list[Segment] = field(default_factory=list)
    builds: list = field(default_factory=list)  # stored build per part (for the tool)
    disabled: bool = False  # switched off in the Cut planes tool: kept, but not used


def plan_planes(mesh: Mesh, planes: list[dict], offset=(0.0, 0.0, 0.0), max_tilt: float = 80.0,
                name: str = "cut") -> tuple[list[PlanePlan], list[str]]:
    """Segments for stored planes. ``offset`` turns plane coordinates
    (relative to the object) into ``mesh`` coordinates."""
    plans, warnings = [], []
    ox, oy, oz = (float(t) for t in offset)
    reaches = plane_reaches(mesh, planes, offset)
    solid = None
    for i, p in enumerate(planes or []):
        try:
            nrm = plane_normal(p)
            org = (float(p.get("x", 0.0)) + ox, float(p.get("y", 0.0)) + oy, float(p.get("z", 0.0)) + oz)
        except (TypeError, ValueError):
            warnings.append(f"cut plane {i + 1}: unreadable settings, skipped")
            continue
        plan = PlanePlan(i, nrm, org)
        if p.get("enabled", True) is False:
            plan.disabled = True
            plans.append(plan)
            continue
        reach = reaches[i]
        if len(mesh.vertices):
            side = (mesh.vertices - np.asarray(org)) @ np.asarray(nrm)
            if side.max() <= 1e-6 or side.min() >= -1e-6:
                plans.append(plan)  # the plane doesn't cut the object: no segments (the caller says so)
                continue
            if reach is not None:  # a sized plane, or one stopped by another: it has to meet the part where it reaches
                if solid is None:
                    from .geometry.mesh import SolidColumns
                    solid = SolidColumns(mesh)
                if not _cuts_inside(mesh, solid, np.asarray(nrm), np.asarray(org), reach):
                    plans.append(plan)
                    continue
        parts = find_parts(mesh, org, nrm, footprint=reach) if p.get("split", True) else []
        stored = list(p.get("parts") or [])
        plane_build = p.get("build")  # one build for an unsplit plane
        if len(parts) <= 1:
            part = parts[0] if parts else None
            entry = _match(stored, part, offset) if part is not None else None
            build = plane_build if plane_build is not None else (entry["build"] if entry else None)
            plan.parts = [part] if part is not None else []
            plan.builds = [build]
            fp = part.footprint if reach is not None and part is not None and part.whole else reach  # R92
            try:
                plan.segments = [Segment(origin=org, normal=nrm, footprint=fp, name=f"{name} {i + 1}",
                                         build=_build_vector(build, nrm, part, max_tilt))]
            except ValueError as exc:
                warnings.append(f"cut plane {i + 1}: {exc}")
                plan.segments = [Segment(origin=org, normal=nrm, footprint=fp, name=f"{name} {i + 1}")]
            plan.segments[0].filament = filament_of(p.get("filament") if p.get("filament") is not None
                                                    else (entry or {}).get("filament"))
        else:
            plan.parts = parts
            for k, part in enumerate(parts):
                entry = _match(stored, part, offset)
                build = entry["build"] if entry else None
                plan.builds.append(build)
                # a point on the plane under the part keeps nesting unambiguous
                b = np.asarray(part.base)
                po = tuple((b - np.dot(b - np.asarray(org), nrm) * np.asarray(nrm)).tolist())
                label = f"{name} {i + 1}{chr(ord('a') + k) if k < 26 else k}"
                # no further than the plane, unless it cuts all of the part: then its tilt follows the part (R92)
                fp = part.footprint if reach is None or part.whole else part.footprint.intersection(reach)
                try:
                    seg = Segment(origin=po, normal=nrm, footprint=fp, name=label,
                                  build=_build_vector(build, nrm, part, max_tilt))
                except ValueError as exc:
                    warnings.append(f"{label}: {exc}")
                    seg = Segment(origin=po, normal=nrm, footprint=fp, name=label)
                seg.group, seg.waits = f"{name} {i + 1}", build == "vertical"  # unticked in the tool: kept flat
                seg.filament = filament_of((entry or {}).get("filament"))
                plan.segments.append(seg)
        plans.append(plan)
    return plans, warnings


SHAPES = ("rect", "circle")  # sized planes; without "shape" a plane reaches across the whole object
SIZE_MIN, SIZE_MAX = 1.0, 2000.0  # mm


def plane_axes(nrm, spin: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
    """The plane's two edge directions as the tool draws it: along X and along Y (turned by ``spin`` degrees), lifted
    onto the plane."""
    n = np.asarray(nrm, dtype=float)
    nz = max(1e-6, float(n[2]))
    c, s = math.cos(math.radians(spin)), math.sin(math.radians(spin))
    u, v = np.array([c, s, -(c * n[0] + s * n[1]) / nz]), np.array([-s, c, (s * n[0] - c * n[1]) / nz])
    return u / np.linalg.norm(u), v / np.linalg.norm(v)


def shape_outline(p: dict, nrm, org, points: int = 96) -> np.ndarray | None:
    """The outline of a sized plane (points on it, around its centre ``org``); None: the whole object."""
    try:
        shape = p.get("shape")
        o = np.asarray(org, dtype=float)
        if shape == "rect":
            w, l = float(p.get("w")) / 2.0, float(p.get("l")) / 2.0
            u, v = plane_axes(nrm, float(p.get("spin") or 0.0))
            return np.array([o + a * w * u + b * l * v for a, b in ((1, 1), (1, -1), (-1, -1), (-1, 1))])
        if shape == "circle":
            r = float(p.get("d")) / 2.0
            u, _ = plane_axes(nrm)
            w = np.cross(np.asarray(nrm, dtype=float), u)
            t = np.arange(points) * (2.0 * math.pi / points)
            return o + r * np.cos(t)[:, None] * u + r * np.sin(t)[:, None] * w
    except (TypeError, ValueError):
        pass
    return None


def _line_coefs(ni, oi, nj, oj) -> tuple[float, float, float]:
    """``A + B x + C y``: how far plane j's side the point of plane i over (x, y) is (times |n_j|; 0 on their line)."""
    ni, oi, nj, oj = (np.asarray(t, dtype=float) for t in (ni, oi, nj, oj))
    k = nj[2] / ni[2]
    B, C = nj[0] - k * ni[0], nj[1] - k * ni[1]
    A = -nj[0] * oj[0] - nj[1] * oj[1] + nj[2] * (oi[2] - oj[2]) + k * (ni[0] * oi[0] + ni[1] * oi[1])
    return float(A), float(B), float(C)


def _meet(fi, fj, coefs, box) -> bool:
    """Whether two crossing planes meet: their line crosses both shapes (XY footprints; None: unbounded)."""
    if fi is None and fj is None:
        return True
    A, B, C = coefs
    L = math.hypot(B, C)
    if L < 1e-12:
        return False
    p0 = np.array([-A * B, -A * C]) / (L * L)
    d = np.array([-C, B]) / L
    b = box.bounds
    reach = math.hypot(b[2] - b[0], b[3] - b[1]) + float(np.hypot(*p0)) + 1.0
    line = shapely.LineString([p0 - reach * d, p0 + reach * d])
    on = line
    for f in (fi, fj):
        if f is not None:
            on = on.intersection(f)
            if on.is_empty:
                return False
    return on.length > 1e-6


def plane_reaches(mesh: Mesh, planes: list[dict], offset=(0.0, 0.0, 0.0)) -> list:
    """Per plane, the XY region it cuts (None: everywhere, as before shapes and the meeting rule): its shape, then,
    unless it is "intersect", the side of each plane it meets that its centre is on. Off or unreadable planes:
    None (they take no part).

    Two planes meet only where their line crosses both as they are, each already stopped by the others: past the
    line where a plane stops it is gone, and a third plane crossing where it would have gone on is not stopped
    there (R92: "ghost planes"). Found by stopping every pair whose shapes meet, then dropping the
    meetings that lie where one of the two is gone, until nothing changes."""
    ox, oy, oz = (float(t) for t in offset)
    geo = []
    for p in planes or []:
        try:
            nrm = np.asarray(plane_normal(p), dtype=float)
            org = np.array([float(p.get("x", 0.0)) + ox, float(p.get("y", 0.0)) + oy, float(p.get("z", 0.0)) + oz])
        except (TypeError, ValueError):
            geo.append(None)
            continue
        if p.get("enabled", True) is False:
            geo.append(None)
            continue
        out = shape_outline(p, nrm, org)
        fp = shapely.Polygon(out[:, :2]) if out is not None else None
        geo.append((nrm, org, fp if fp is None or fp.is_valid else fp.buffer(0), bool(p.get("intersect"))))
    if not any(g is not None and (g[2] is not None or not g[3]) for g in geo):
        return [None] * len(geo)
    lo, hi = (mesh.bounds if len(mesh.vertices) else (np.zeros(3), np.zeros(3)))
    pts = [np.asarray(lo)[:2], np.asarray(hi)[:2]] + [g[1][:2] for g in geo if g is not None]
    big = float(np.max(np.ptp(np.array(pts), axis=0))) + 50.0
    c = (np.asarray(lo)[:2] + np.asarray(hi)[:2]) / 2.0
    box = shapely.box(c[0] - 4 * big, c[1] - 4 * big, c[0] + 4 * big, c[1] + 4 * big)
    from .planes import _halfplane
    part_box = shapely.box(float(lo[0]) - 1.0, float(lo[1]) - 1.0, float(hi[0]) + 1.0, float(hi[1]) + 1.0)
    # every crossing pair whose shapes reach their line, with the side of the other each keeps
    coefs, half, pairs = {}, {}, []
    for i, g in enumerate(geo):
        for j in range(i + 1, len(geo)):
            h = geo[j]
            if g is None or h is None or np.linalg.norm(np.cross(g[0], h[0])) <= 1e-4:
                continue  # parallel: they never meet
            coefs[(i, j)] = _line_coefs(g[0], g[1], h[0], h[1])
            if not _meet(g[2], h[2], coefs[(i, j)], box):
                continue
            pairs.append((i, j))
            for a, b in ((i, j), (j, i)):
                (na, oa, _f, _t), (nb, ob, _f2, _t2) = geo[a], geo[b]
                cf = _line_coefs(na, oa, nb, ob)
                keep = 1.0 if float(np.dot(nb, oa - ob)) >= 0 else -1.0  # the side of plane b its centre is on
                hp = _halfplane(keep * cf[0], keep * cf[1], keep * cf[2], box)
                half[(a, b)] = hp if hp is not None else shapely.Polygon()

    def reach_of(i, meet, skip=-1):
        """Plane i stopped by every plane it meets but ``skip``."""
        _n, _o, r, through = geo[i]
        if through:
            return r
        for a, b in meet:
            j = b if a == i else a if b == i else -1
            if j >= 0 and j != skip:
                r = half[(i, j)] if r is None else r.intersection(half[(i, j)])
        return r

    meet = set(pairs)
    for _ in range(2 * len(geo) + 2):
        now = {(i, j) for i, j in pairs if _meet(reach_of(i, meet, j), reach_of(j, meet, i), coefs[(i, j)], box)}
        if now == meet:
            break
        meet = now
    out = []
    for i, g in enumerate(geo):
        if g is None:
            out.append(None)
            continue
        reach = reach_of(i, meet)
        if reach is not None and len(mesh.vertices) and reach.covers(part_box):
            reach = None  # it reaches past the whole part anyway: the plane as before, exactly
        out.append(reach)
    return out


def _cuts_inside(mesh: Mesh, solid, nrm, org, reach, step: float = 0.5) -> bool:
    """Whether the plane meets the solid somewhere over ``reach`` (sampled on a grid, at most about 20 000 points)."""
    if reach is None or reach.is_empty:
        return reach is None
    b = reach.bounds
    step = max(step, math.sqrt(max((b[2] - b[0]) * (b[3] - b[1]), 1e-9) / 20000.0))
    xs, ys = np.arange(b[0] + step / 2, b[2], step), np.arange(b[1] + step / 2, b[3], step)
    if not len(xs) or not len(ys):
        xs, ys = np.array([(b[0] + b[2]) / 2]), np.array([(b[1] + b[3]) / 2])
    X, Y = (a.ravel() for a in np.meshgrid(xs, ys))
    keep = shapely.contains_xy(reach, X, Y)
    X, Y = X[keep], Y[keep]
    if not len(X):
        return False
    Z = org[2] - (nrm[0] * (X - org[0]) + nrm[1] * (Y - org[1])) / nrm[2]
    return bool(solid.inside(X, Y, Z).any())


def filament_of(v) -> int:
    """A stored part's filament (1-based), or 0: none set (it prints as Orca has it)."""
    try:
        f = int(v)
    except (TypeError, ValueError):
        return 0
    return f if 1 <= f <= 64 else 0


def _match(stored: list[dict], part: Part, offset=(0.0, 0.0, 0.0)) -> dict | None:
    """The stored part entry nearest to this part (within its outline or 5 mm).
    Stored points are relative to the object; ``offset`` moves them into the
    mesh frame, as in plan_planes."""
    best, best_d = None, math.inf
    c = np.asarray(part.centroid)
    for e in stored:
        at = e.get("at")
        try:
            at = [float(at[k]) + float(offset[k]) for k in range(3)]
        except (TypeError, ValueError, IndexError):
            continue
        d = float(np.linalg.norm(np.asarray(at) - c))
        inside = bool(part.footprint.contains(shapely.Point(at[0], at[1])))
        if (inside or d < 5.0) and d < best_d:
            best, best_d = e, d
    return best


# ------------------------------------------------------------------ display
def decimate(mesh: Mesh, max_faces: int = 24000) -> Mesh:
    """Fewer triangles for the tool's 3D view (vertex clustering). Points facing different ways stay apart: the top and
    the bottom of a thin sheet would become one, with holes in it (R153)."""
    if len(mesh.faces) <= max_faces:
        return mesh
    v, f = mesh.vertices, mesh.faces
    lo, hi = v.min(axis=0), v.max(axis=0)
    diag = float(np.linalg.norm(hi - lo)) or 1.0
    cell = diag / 400.0
    out = np.zeros_like(v)  # which way each point faces
    n = np.cross(v[f[:, 1]] - v[f[:, 0]], v[f[:, 2]] - v[f[:, 0]])
    for k in range(3):
        np.add.at(out, f[:, k], n)
    axis = np.argmax(np.abs(out), axis=1)
    side = 2 * axis + (out[np.arange(len(v)), axis] > 0)
    for _ in range(12):
        q = np.column_stack([np.floor((v - lo) / cell).astype(np.int64), side])
        keys, inv = np.unique(q, axis=0, return_inverse=True)
        inv = inv.reshape(-1)
        nf = inv[f]
        ok = (nf[:, 0] != nf[:, 1]) & (nf[:, 1] != nf[:, 2]) & (nf[:, 0] != nf[:, 2])
        nf = nf[ok]
        if len(nf) <= max_faces:
            sums = np.zeros((len(keys), 3))
            np.add.at(sums, inv, v)
            cnt = np.bincount(inv, minlength=len(keys))[:, None]
            nv = sums / np.maximum(cnt, 1)
            nf = np.unique(np.sort(nf, axis=1), axis=0, return_index=True)[1]
            faces = inv[f][ok][np.sort(nf)]
            return Mesh(nv, faces)
        cell *= 1.35
    return mesh


# ------------------------------------------------------------------ storage
#: the Cut planes tool (a Script capability); its config holds the planes
_TOOL = None


def register_tool(cap) -> None:
    global _TOOL
    _TOOL = cap


def saved_objects(primary: dict | None = None) -> dict:
    """``{object name: {"size": [x, y, z], "planes": [...], "frame": ...}}``.

    ``primary`` is the ``cut_planes`` entry of the effective main settings
    (the process preset's, when it has its own): where the Cut planes tool
    stores planes, and what wins. The tool's own store is a fallback for
    planes saved before that, or when the preset could not be written."""
    out = {}
    if _TOOL is not None:
        try:
            data = json.loads(_TOOL.get_config() or "{}")
            objs = data.get("objects") if isinstance(data, dict) else None
            if isinstance(objs, dict):
                out.update(objs)
        except Exception:  # an unreadable tool config must not stop slicing
            pass
    if isinstance(primary, dict):
        out.update(primary)
    return out


def frame_of(linear, origin) -> dict:
    """What the planes are relative to: the object's rotation/scale on the
    plate (3x3) and where its own origin is, in plane coordinates."""
    return {"linear": np.round(np.asarray(linear, dtype=float)[:3, :3], 6).tolist(),
            "origin": np.round(np.asarray(origin, dtype=float).reshape(3), 4).tolist()}


def _z_turn(m: np.ndarray, tol: float = 1e-3, scale_tol: float = 0.03) -> float | None:
    """The angle (degrees) when ``m`` only turns about Z, else None. Scaling
    by a few percent is allowed (filament shrinkage compensation)."""
    if np.abs(m[2, :2]).max() > tol or np.abs(m[:2, 2]).max() > tol or abs(m[2, 2] - 1.0) > scale_tol:
        return None
    r = m[:2, :2]
    sx, sy = float(np.linalg.norm(r[:, 0])), float(np.linalg.norm(r[:, 1]))
    if abs(sx - 1.0) > scale_tol or abs(sy - 1.0) > scale_tol or np.linalg.det(r) < 0:
        return None
    if abs(float(np.dot(r[:, 0] / sx, r[:, 1] / sy))) > tol:
        return None
    return math.degrees(math.atan2(r[1, 0], r[0, 0]))


def _turn_build(b, turn: float):
    if isinstance(b, dict):
        return dict(b, dir=round((float(b.get("dir", 0.0)) + turn) % 360.0, 4))
    return b


def reframe(entry: dict | None, linear=None, origin=None, vertices=None) -> tuple[list[dict], str | None]:
    """The saved planes of one object, moved to where the object is now.

    ``linear`` is the object's current 3x3 rotation/scale, ``origin`` where
    its own origin is now and ``vertices`` its mesh, both in plane coordinates
    (XY centred on the bounding box, bottom at 0). Turning the object about Z
    (by hand or by Arrange) turns its planes with it. Returns ``(planes,
    problem)``; problem is "size" when the object changed size or shape and
    "turned" when it was tilted, mirrored or scaled since, and then no planes.
    """
    entry = entry or {}
    planes = list(entry.get("planes") or [])
    size, fr = entry.get("size"), entry.get("frame")
    v = None if vertices is None else np.asarray(vertices, dtype=float)
    if not fr or linear is None or origin is None:  # saved before frames were stored
        if v is not None and len(v) and not size_matches(size, v.max(axis=0) - v.min(axis=0)):
            return [], "size"
        return planes, None
    try:
        l0 = np.asarray(fr["linear"], dtype=float).reshape(3, 3)
        o0 = np.asarray(fr["origin"], dtype=float).reshape(3)
        m = np.asarray(linear, dtype=float)[:3, :3] @ np.linalg.inv(l0)
    except (KeyError, TypeError, ValueError, np.linalg.LinAlgError):
        return [], "turned"
    turn = _z_turn(m)
    if turn is None:
        return [], "turned"
    o1 = np.asarray(origin, dtype=float).reshape(3)
    if v is not None and len(v):
        back = (v - o1) @ np.linalg.inv(m).T + o0
        if not size_matches(size, back.max(axis=0) - back.min(axis=0)):
            return [], "size"

    def move(pt):
        return [round(float(t), 4) for t in m @ (np.asarray(pt, dtype=float) - o0) + o1]

    out = []
    for p in planes:
        q = dict(p)
        q["x"], q["y"], q["z"] = move([p.get("x", 0.0), p.get("y", 0.0), p.get("z", 0.0)])
        q["dir"] = round((float(p.get("dir", 0.0)) + turn) % 360.0, 4)
        if p.get("ax") is not None or p.get("ay") is not None:  # the normal turns about Z with the object
            c, sn = math.cos(math.radians(turn)), math.sin(math.radians(turn))
            n = plane_normal(p)
            q["ax"], q["ay"] = (round(v, 4) for v in angles_of((c * n[0] - sn * n[1], sn * n[0] + c * n[1], n[2])))
        if "build" in p:
            q["build"] = _turn_build(p["build"], turn)
        if p.get("shape") == "rect":  # its sides turn too: whole quarters swap them, the rest is its spin
            quarters, spin = divmod(float(p.get("spin") or 0.0) + turn, 90.0)
            if spin > 89.95:
                quarters, spin = quarters + 1, 0.0
            if int(quarters) % 2:
                q["w"], q["l"] = p.get("l"), p.get("w")
            q.pop("spin", None)
            if spin >= 0.05:
                q["spin"] = round(spin, 4)
        q["parts"] = [dict(e, at=move(e["at"]), build=_turn_build(e.get("build"), turn))
                      for e in p.get("parts") or [] if isinstance(e, dict) and len(e.get("at") or ()) == 3]
        out.append(q)
    return out, None


def size_matches(saved_size, size, rel: float = 0.02, abs_tol: float = 0.5) -> bool:
    """Planes are kept only for the object size they were placed on."""
    if saved_size is None:
        return True
    try:
        a = np.asarray(saved_size, dtype=float)
        b = np.asarray(size, dtype=float)
    except (TypeError, ValueError):
        return False
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= np.maximum(abs_tol, rel * np.abs(b))))
