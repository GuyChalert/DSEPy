"""Rock block geometry (E3a core, E3b windows + subdivision, E3c finite facets + mesh ground;
dev/DESIGN_E3.md 2.1-2.5). Pure numpy/scipy, no pycc.

Conventions (DSEPy, tests/synthetic.py): x = East, y = North, z = Up, metres. A plane is
n.x + D = 0 with n the unit upward normal and D = -n.centroid (stereonet.merge_coplanar_clusters).
A half-space row is [a, b, c, d] with inside a.x + d <= 0 (scipy HalfspaceIntersection form).

Piece = dict(halfspaces (m, 4), labels (m,), vertices (v, 3), faces [dict(label, row, vertices
(k,) int, outward CCW)], volume, centroid). Labels index the discontinuities, or GROUND / BOX.
Block (fuse_pieces) = dict(id, pieces, faces [dict(label, polygon (k, 3) outward CCW, m = unit normal
INTO the block, area, free)], volume, centroid, sets, open); it may be non-convex.
Other numerical tolerances (1e-9 adjacency / coverage, 1e-12 dual and parallel tests): own choice,
float64 round-off guards (to confirm).
"""

import logging
import time

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection, QhullError, cKDTree
from scipy.spatial.distance import pdist

from facet_export import _plane_basis, best_fit_plane, mesh_points, touching_patches

GROUND, BOX, FOOTPRINT = -1, -2, -3  # FOOTPRINT: prism side of a mesh triangle (open edge of the mesh, s29)
LOG = logging.getLogger(__name__)
# Pieces dropped inside convex_from_halfspaces (U57): solver failures (chebyshev, qhull) and slivers.
# find_blocks logs the change per window. shortcut: module-level counter, not thread-safe; pass a dict if
# two block searches ever run at once.
SOLVER_DROPS = dict(chebyshev=0, qhull=0, sliver=0)
EPS_R = 1e-4  # sliver radius (m), own choice (to confirm, U40 of DESIGN_E3)
REL_TOL = 1e-9  # one tolerance scale x piece size (DESIGN_E3 section 8)
# s42 (U75): True = cut convex pieces directly (cut_convex); False = the old core, one LP + Qhull per piece
# (reference for the equality tests and benchmark dev/bench_block_core.py)
FAST_CORE = True
MAX_PLANES, MAX_PIECES = 60, 20000  # caps per window, own choice (to confirm, U40 of DESIGN_E3)
MAX_MESH_POINTS = 1000  # ground mesh points per window (~2 000 triangles), own choice (DESIGN_E3 8, to confirm U62)
# s34, user answer U62 "if topo doesn't close increase mesh points number": a window whose mesh cut leaves blocks open
# at the mesh footprint is re-run with 2x the mesh points, at most MESH_RETRIES times (8 000 points), own choice (U81)
MESH_RETRIES = 3
WINDOW_BUDGET_S = 120.0  # wall time per window (s), own choice (to confirm, U73): over it the window is split like over a cap
# s37 (U73 answer): the default stays; the caller may pass any value or None (no time budget, never split for time).
# s37 (U76 answer): planes of one set closer than this (m) are merged before the block search (merge_near_planes).
# Default = DSEPy spacing tool "Minimum spacing" (stereonet.calculate_spacing minimum_spacing=0.01, main_gui
# "gui.spacing_minimum"); user-editable.
MIN_BLOCK_THICKNESS = 0.01
# s60 (U92 answer): planes of one set whose normals are within this angle (deg) are merge candidates; user-editable.
# Replaces the s37 exact-parallel test (PARALLEL_TOL 1e-12, U91), which merged only planes with the set normal.
MERGE_ANGLE_DEG = 5.0
# s60 (U82 answer): blocks smaller than this (m3) are dropped at the end of find_blocks, logged; user-editable.
MIN_BLOCK_VOLUME = 1e-4
# s80 (U184 answer): a block with a free (GROUND) face is kept only if a scanned point lies within this many point
# spacings (median nearest-neighbour distance) of the face's centre, measured along the face (sideways), so blocks the
# big windows build past the scan's edge are dropped. Own choice of 2 spacings (user ok U184); 0 / None = off.
OFF_SCAN_SPACINGS = 2.0
# s37 (U76): last-resort plane cap of a window at the minimum size (W/8), retried once and logged, own choice (U90)
FLOOR_MAX_PLANES = 120
F_MIN = 0.95  # min facet coverage of a shared face to separate two pieces, own choice (to confirm, U39 of DESIGN_E3)


class CapError(RuntimeError):
    """A window exceeds a cap: it is skipped and logged, never truncated (DESIGN_E3 2.1)."""


class BudgetError(CapError):
    """A window ran past its time budget (s31): handled like a cap (split / covered by the previous scale), logged."""


def _check(deadline):
    if deadline is not None and time.perf_counter() > deadline:
        raise BudgetError("over the time budget")


def halfspaces_from_planes(normals, offsets, sides):
    """Half-space rows for planes n.x + D = 0; side -1 keeps n.x + D <= 0 (below), +1 keeps >= 0."""
    n = np.atleast_2d(np.asarray(normals, float))
    D = np.atleast_1d(np.asarray(offsets, float))
    s = np.atleast_1d(np.asarray(sides, float))[:, None]
    return np.column_stack([-s * n, -s[:, 0] * D])


def chebyshev_centre(H):
    """(centre, radius) of the largest ball inside {a.x + d <= 0}; None if empty.

    LP: maximise r s.t. a.x + d + r|a| <= 0, r >= 0 (scipy HalfspaceIntersection docs, "interior point").
    Raises ValueError if the radius is unbounded (open region).
    """
    H = np.asarray(H, float)
    A = np.column_stack([H[:, :3], np.linalg.norm(H[:, :3], axis=1)])
    res = linprog([0, 0, 0, -1], A_ub=A, b_ub=-H[:, 3],
                  bounds=[(None, None)] * 3 + [(0, None)], method="highs")
    if res.status == 2:
        return None
    if res.status == 3:
        raise ValueError("unbounded half-space intersection (add BOX planes)")
    if res.status != 0:
        SOLVER_DROPS["chebyshev"] += 1
        return None
    return res.x[:3], float(res.x[3])


def convex_from_halfspaces(H, labels=None, eps_r=EPS_R):
    """Convex piece bounded by half-spaces H (m, 4); None if empty or a sliver (Chebyshev radius < eps_r).

    Interior point by chebyshev_centre, vertices by scipy HalfspaceIntersection, faces by ConvexHull
    (Qhull: Barber, Dobkin & Huhdanpaa 1996, ACM TOMS 22(4):469-483). Each hull triangle gets the row
    whose plane fits its 3 vertices best (first row wins for coplanar duplicates); triangles of one
    row are merged into one polygon. Redundant rows give no face.
    Raises ValueError for an unbounded region (DESIGN_E3 says Piece|None: an open region is a caller
    error, not an empty piece).
    """
    H = np.asarray(H, float)
    labels = np.arange(len(H)) if labels is None else np.asarray(labels)
    cc = chebyshev_centre(H)
    if cc is None:
        return None
    if cc[1] < eps_r:
        SOLVER_DROPS["sliver"] += 1
        return None
    try:
        with np.errstate(divide="ignore", invalid="ignore"):  # open region: vertices at infinity, caught below
            hs = HalfspaceIntersection(H, cc[0])
    except QhullError:
        SOLVER_DROPS["qhull"] += 1
        return None
    if np.any(hs.dual_equations[:, -1] > -1e-12):  # origin of the dual not strictly inside
        raise ValueError("unbounded half-space intersection (add BOX planes)")
    hull = ConvexHull(hs.intersections)
    verts = hull.points[hull.vertices]
    remap = np.full(len(hull.points), -1)
    remap[hull.vertices] = np.arange(len(verts))
    unit = H / np.linalg.norm(H[:, :3], axis=1)[:, None]
    faces = {}
    for tri in remap[hull.simplices]:
        resid = np.abs(verts[tri] @ unit[:, :3].T + unit[:, 3]).max(axis=0)
        faces.setdefault(int(np.argmin(resid)), set()).update(tri.tolist())
    out = []
    for row, ids in sorted(faces.items()):
        ids = np.array(sorted(ids))
        u, v = _plane_basis(unit[row, :3])
        p = verts[ids] - verts[ids].mean(axis=0)
        order = np.argsort(np.arctan2(p @ v, p @ u))  # CCW seen from the outward normal (u x v = n)
        out.append(dict(label=int(labels[row]), row=row, vertices=ids[order]))
    volume, centroid = polyhedron_volume(verts, [f["vertices"] for f in out])
    return dict(halfspaces=H, labels=labels, vertices=verts, faces=out,
                volume=volume, centroid=centroid)


def clip_mesh_by_plane(piece, normal, offset, label):
    """Split a convex piece by the plane n.x + D = 0 -> (part below n.x + D <= 0, part above); None = empty.

    U2 replaceable primitive (DESIGN_E3 2.3): a trimesh / manifold3d version only has to keep this signature.
    """
    if piece is None:
        return None, None
    if FAST_CORE:
        return tuple(cut_convex(piece, halfspaces_from_planes(normal, offset, s)[0], label) for s in (-1, 1))
    H, lab = piece["halfspaces"], np.append(piece["labels"], label)
    return tuple(convex_from_halfspaces(np.vstack([H, halfspaces_from_planes(normal, offset, s)]), lab)
                 for s in (-1, 1))


def cut_convex(piece, row, label, eps_r=EPS_R):
    """Part of a convex piece inside the half-space row [a, d] (a.x + d <= 0) -> Piece or None (s42, U75 speed).

    Same result as convex_from_halfspaces(vstack([piece halfspaces, row])) without an LP and Qhull per piece:
    every face loop is clipped by the plane (one Sutherland-Hodgman step, Sutherland & Hodgman 1974, CACM
    17(1):32-42, on vertex indices; an edge's cut point is computed once and shared by its two faces) and the
    cut points close the new face (label, outward normal a, CCW). Vertices within _scale(piece) of the plane
    count as on it (no new point). The row is appended even when it misses the piece (redundant row, no face),
    so face rows index the same stacked half-spaces as the old core.
    Sliver test without the LP: for a convex body V / S <= r <= 3 V / S (r inradius, V volume, S area; lower
    bound: V = integral over t in [0, r] of the area of the inner parallel body at depth t, each <= S; upper
    bound: V = sum h_i A_i / 3 with h_i >= r the distances from the incentre to the face planes). 3V/S < eps_r
    -> sliver; V/S < eps_r <= 3V/S -> chebyshev_centre decides (the old test).
    """
    a = np.asarray(row, float)
    H, lab = np.vstack([piece["halfspaces"], a]), np.append(piece["labels"], label)
    V = piece["vertices"]
    s = V @ (a[:3] / np.linalg.norm(a[:3])) + a[3] / np.linalg.norm(a[:3])
    s[np.abs(s) <= _scale(piece)] = 0.0
    if s.max() <= 0:
        return dict(piece, halfspaces=H, labels=lab)
    if s.min() >= 0:
        return None
    new, at, faces, cap = [], {}, [], []
    for f in piece["faces"]:
        loop, out = f["vertices"], []
        for k, i in enumerate(loop):
            j = loop[k + 1 - len(loop)]
            if s[i] <= 0:
                out.append(i)
                if s[i] == 0:
                    cap.append(i)
            if s[i] * s[j] < 0:
                e = (i, j) if i < j else (j, i)
                if e not in at:
                    at[e] = len(V) + len(new)
                    new.append(V[e[0]] + s[e[0]] / (s[e[0]] - s[e[1]]) * (V[e[1]] - V[e[0]]))
                    cap.append(at[e])
                out.append(at[e])
        if len(out) >= 3:
            faces.append(dict(label=f["label"], row=f["row"], vertices=np.array(out)))
    P = np.vstack([V, np.reshape(new, (-1, 3))])
    cap = np.unique(cap)
    u, v = _plane_basis(a[:3] / np.linalg.norm(a[:3]))
    p = P[cap] - P[cap].mean(axis=0)
    faces.append(dict(label=int(label), row=len(H) - 1, vertices=cap[np.argsort(np.arctan2(p @ v, p @ u))]))
    used = np.unique(np.concatenate([f["vertices"] for f in faces]))
    remap = np.full(len(P), -1)
    remap[used] = np.arange(len(used))
    faces = [dict(f, vertices=remap[f["vertices"]]) for f in faces]
    P = P[used]
    area = np.array([polygon_area(P[f["vertices"]]) for f in faces])
    faces = [f for f, A in zip(faces, area) if A > 0.0]
    volume, centroid = polyhedron_volume(P, [f["vertices"] for f in faces])
    S = area.sum()
    if 3 * volume < eps_r * S or (volume < eps_r * S and (chebyshev_centre(H) or (0, 0.0))[1] < eps_r):
        SOLVER_DROPS["sliver"] += 1
        return None
    return dict(halfspaces=H, labels=lab, vertices=P, faces=faces, volume=volume, centroid=centroid)


def clip_polygon(poly_a, poly_b, normal):
    """Intersection of two coplanar convex polygons (k, 3) -> (j, 3), empty (0, 3) if they do not overlap.

    Sutherland-Hodgman clipping (Sutherland & Hodgman 1974, CACM 17(1):32-42) of a by b in 2D
    coordinates of the plane of `normal`, lifted back onto the plane of poly_a.
    """
    a, b = np.asarray(poly_a, float), np.asarray(poly_b, float)
    u, v = _plane_basis(normal)
    o = a.mean(axis=0)
    out, clip = _to2d(a, o, u, v), _to2d(b, o, u, v)
    for c0, c1 in zip(clip, clip[1:] + clip[:1]):
        out = _clip_halfplane(out, c0, c1 - c0)
        if not out:
            return np.zeros((0, 3))
    return _lift(out, o, u, v)


def _to2d(p, o, u, v):
    """Points p (k, 3) in the plane frame (o, u, v) as a CCW list of 2D points (positive shoelace area)."""
    q = list(np.column_stack([(p - o) @ u, (p - o) @ v]))
    return q if _area2d(q) >= 0 else q[::-1]


def _lift(q, o, u, v):
    q = np.array(q)
    return o + q[:, :1] * u + q[:, 1:] * v


def _area2d(q):
    """Signed shoelace area of a 2D polygon (list of points)."""
    if len(q) < 3:
        return 0.0
    x, y = np.array(q).T
    return 0.5 * float((x * np.roll(y, -1) - np.roll(x, -1) * y).sum())


def _clip_halfplane(poly, c0, e):
    """Part of a 2D polygon (list) left of the directed line c0 + t e: one Sutherland-Hodgman step."""
    side = lambda p: e[0] * (p[1] - c0[1]) - e[1] * (p[0] - c0[0])  # >= 0: inside (left)
    out = []
    for p, q in zip(poly, poly[1:] + poly[:1]):
        sp, sq = side(p), side(q)
        if sp >= 0:
            out.append(p)
        if (sp >= 0) != (sq >= 0):
            out.append(p + (q - p) * sp / (sp - sq))
    return out


def polygon_area(poly):
    """Area of a planar 3D polygon (k, 3): half the norm of the vector area sum p_i x p_i+1."""
    p = np.asarray(poly, float)
    return 0.5 * float(np.linalg.norm(np.cross(p, np.roll(p, -1, axis=0)).sum(axis=0))) if len(p) >= 3 else 0.0


def polyhedron_volume(vertices, faces):
    """(volume, centroid) of a closed polyhedron; faces = vertex index lists, CCW seen from outside.

    Divergence theorem applied to a fan of tetrahedra (o, a, b, c) from an inner reference point o:
    V = sum det[a - o, b - o, c - o] / 6, centroid = sum V_t (o + a + b + c) / 4 / V
    (zeroth and first moments of Mirtich 1996, "Fast and accurate computation of polyhedral mass
    properties", J. Graphics Tools 1(2):31-50 [V page]; exact for any closed, consistently oriented,
    possibly non-convex surface). Cross-checked in tests with ConvexHull.volume.
    """
    P = np.asarray(vertices, float)
    o = P.mean(axis=0)
    tris = np.array([(f[0], f[i], f[i + 1]) for f in faces for i in range(1, len(f) - 1)], int)
    if len(tris) == 0:
        return 0.0, o
    a, b, c = (P[tris[:, k]] - o for k in range(3))
    vt = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0
    V = float(vt.sum())
    if abs(V) < 1e-300:
        return 0.0, o
    return V, o + (vt[:, None] * (a + b + c)).sum(axis=0) / (4.0 * V)


def default_sizes(max_spacing=None):
    """(W, H_max): window side 4 x and max block depth 2 x the max mean set spacing (m).

    Own choice (to confirm, U40 of DESIGN_E3 2.1); no spacing -> W = 10 m (H_max = 5 m).
    """
    s = 2.5 if max_spacing is None else float(max_spacing)
    return 4.0 * s, 2.0 * s


def make_windows(points, W, overlap=None, min_points=3):
    """Square windows of side W in the global mean plane of `points`, overlapping by `overlap` (W/2).

    Frame: best_fit_plane of all points, (u, v) in that plane, n its upward normal. A window is kept
    when it holds at least min_points points (3 = a plane fit; own choice, to confirm U43).
    Returns [dict(centre (3,), axes (3, 3) rows u, v, n, half = W/2, idx (point indices))].
    """
    P = np.asarray(points, float)
    c, n = best_fit_plane(P)
    u, v = _plane_basis(n)
    uv = (P - c) @ np.array([u, v]).T
    step = W - (W / 2 if overlap is None else overlap)
    lo, hi = uv.min(axis=0), uv.max(axis=0)
    count = np.maximum(1, np.ceil((hi - lo - W) / step).astype(int) + 1)
    out = []
    for i in range(count[0]):
        for j in range(count[1]):
            a0 = lo + step * np.array([i, j])
            idx = np.flatnonzero(np.all((uv >= a0) & (uv <= a0 + W), axis=1))
            if len(idx) >= min_points:
                m = a0 + W / 2
                out.append(dict(centre=c + m[0] * u + m[1] * v, axes=np.array([u, v, n]),
                                half=W / 2, idx=idx))
    return out


def domain_halfspaces(window, ground, H_max):
    """(H (6, 4), labels) of a window's rock domain (DESIGN_E3 2.1-2.2, plane mode).

    4 BOX sides normal to the window axes u, v (|e.(x - centre)| <= W/2), below the ground plane
    (centroid, upward normal) = GROUND, above the ground pushed inward by H_max = BOX.
    """
    c, h = np.asarray(window["centre"], float), window["half"]
    u, v = window["axes"][:2]
    gc, gn = (np.asarray(a, float) for a in ground)
    e = np.array([u, v, u, v])
    off = -(e @ c) + np.array([-h, -h, h, h])
    H = np.vstack([halfspaces_from_planes(e, off, [-1, -1, 1, 1]),
                   halfspaces_from_planes(gn, -gn @ gc, -1),
                   halfspaces_from_planes(gn, -gn @ gc + H_max, 1)])
    return H, np.array([BOX] * 4 + [GROUND, BOX])


def _scale(piece):
    return REL_TOL * max(np.ptp(piece["vertices"], axis=0).max(), 1.0)


def planes_cutting(piece, disc):
    """Indices of the discontinuity planes with piece vertices strictly on both sides."""
    s = piece["vertices"] @ np.asarray(disc["normals"], float).T + np.asarray(disc["offsets"], float)
    tol = _scale(piece)
    return np.flatnonzero((s.min(axis=0) < -tol) & (s.max(axis=0) > tol))


def subdivide(domain_piece, disc, idx, max_pieces=MAX_PIECES, deadline=None):
    """Sequential subdivision (Warburton 1985, C&G 11(6):707-712; DESIGN_E3 2.1): cut every convex
    piece by each plane idx in turn (label = plane index); pieces a plane misses are kept whole.
    Raises CapError above max_pieces, BudgetError after `deadline` (time.perf_counter() value, None = none).
    """
    pieces, tol = [domain_piece], _scale(domain_piece)
    for i in idx:
        n, D = disc["normals"][i], disc["offsets"][i]
        out = []
        for p in pieces:
            s = p["vertices"] @ n + D
            if s.min() >= -tol or s.max() <= tol:
                out.append(p)
            else:
                _check(deadline)
                out += [q for q in clip_mesh_by_plane(p, n, D, int(i)) if q is not None]
        if len(out) > max_pieces:
            raise CapError(f"more than {max_pieces} pieces")
        pieces = out
    return pieces


def is_open(piece):
    """True if the piece has a BOX face: it is not closed by real surfaces (DESIGN_E3 2.1)."""
    return any(f["label"] == BOX for f in piece["faces"])


def block_key(piece, disc):
    """Identity of a closed piece across windows: sorted (plane, side) of its discontinuity faces.

    Same faces on the same sides = same cell of the plane arrangement, whatever the local ground
    plane of the window (own choice instead of rounded centroid/volume, to confirm U42).
    """
    key = []
    for f in piece["faces"]:
        if f["label"] >= 0:
            row = piece["halfspaces"][f["row"], :3]
            key.append((f["label"], -int(np.sign(row @ disc["normals"][f["label"]]))))
    return tuple(sorted(key))


def block_faces_key(block, disc):
    """Identity of a Block across windows, scales and ground modes (U42 "match by faces"): sorted (plane, side)
    of its exterior joint faces, side = sign(m . n_plane) (as block_key). s29: replaces the tuple of piece
    keys, which differed between the mesh parts, the second-pass copy and the plane-mode copy of one block."""
    n = np.asarray(disc["normals"], float)
    return tuple(sorted({(f["label"], int(np.sign(f["m"] @ n[f["label"]]))) for f in block["faces"] if f["label"] >= 0}))


def pieces_in_windows(points, disc, W=None, H_max=None, max_spacing=None,
                      max_planes=MAX_PLANES, max_pieces=MAX_PIECES):
    """Closed convex pieces of a plane-ground slope: windows -> domain -> subdivide -> drop open -> dedup.

    disc: dict(normals (N, 3), offsets (N,)) planes n.x + D = 0. Ground of a window = best-fit plane
    of its points (DESIGN_E3 2.2 plane mode). A piece found in several windows is kept from the
    window whose centre is closest to its centroid. Windows above a cap are skipped and logged.
    Returns (pieces, log): one log dict per window (n_points, skipped reason or n_planes, n_pieces,
    n_closed, domain_volume, pieces_volume for the volume conservation check).
    """
    P = np.asarray(points, float)
    W0, H0 = default_sizes(max_spacing)
    W, H_max = W or W0, H_max or H0
    best, log = {}, []
    for k, win in enumerate(make_windows(P, W)):
        entry = dict(window=k, n_points=len(win["idx"]))
        log.append(entry)
        pieces = _window_pieces(win, best_fit_plane(P[win["idx"]]), H_max, disc, max_planes, max_pieces, entry)
        if pieces is None:
            continue
        closed = [p for p in pieces if not is_open(p)]
        entry["n_closed"] = len(closed)
        for p in closed:
            key, d = block_key(p, disc), np.linalg.norm(p["centroid"] - win["centre"])
            if key not in best or d < best[key][0]:
                best[key] = (d, p)
    return [p for _, p in best.values()], log


def _window_pieces(win, ground, H_max, disc, max_planes, max_pieces, entry, deadline=None):
    """Subdivided convex pieces of one window domain, or None if the window is skipped (reason in entry)."""
    dom = convex_from_halfspaces(*domain_halfspaces(win, ground, H_max))
    if dom is None:
        entry["skipped"] = "empty domain"
        return None
    idx = planes_cutting(dom, disc)
    if len(idx) > max_planes:
        entry["skipped"] = f"{len(idx)} planes > {max_planes}"
        return None
    try:
        pieces = subdivide(dom, disc, idx, max_pieces, deadline)
    except CapError as e:
        entry["skipped"] = str(e)
        return None
    entry.update(n_planes=len(idx), n_pieces=len(pieces), domain_volume=dom["volume"],
                 pieces_volume=sum(p["volume"] for p in pieces))
    return pieces


def facet_polygons(groups, per_patch=False):
    """Extent polygons of each plane group (actual persistence, DESIGN_E3 1 and 2.4) -> per group a (k, 3)
    array (one outline) or, per_patch=True, a list of (k, 3) arrays (one per touching patch, 'as seen').

    As stereonet.analyze_persistence: points in 2D coordinates of their plane, 2D convex hull, lifted back
    (here onto the plane n.x + D = 0 itself). Convex hull, no dilation: own choice (to confirm, U39 of DESIGN_E3).
    per_patch (K1, U200, DESIGN_K1): one hull per touching patch (facet_export.touching_patches, U183) = only the
    joint seen (lower bound); the default one hull over the whole group fills the rock bridges between patches
    (Perozzo 20 m crop: 37 of 40 groups have several patches, hulls 5748 m2 for 1372 m2 scanned, FINDINGS §52).
    groups: dicts with normal, D, points (_cluster_plane_groups). A patch with fewer than 3 points or collinear
    points covers nothing (dropped); no patch left -> empty (0, 3).
    """
    out = []
    for g in groups:
        n = np.asarray(g["normal"], float)
        n = n / np.linalg.norm(n)
        P = np.asarray(g["points"], float).reshape(-1, 3)
        P = P - (P @ n + g["D"])[:, None] * n
        u, v = _plane_basis(n)
        labels = touching_patches(P) if per_patch else np.zeros(len(P), int)
        hulls = []
        for k in np.unique(labels):
            Q = P[labels == k]
            try:
                hulls.append(Q[ConvexHull(np.column_stack([Q @ u, Q @ v])).vertices])
            except (QhullError, ValueError):
                pass
        out.append(hulls[0] if len(hulls) == 1 else hulls if hulls else np.zeros((0, 3)))
    return out


def piece_adjacency(pieces, deadline=None, keep=None):
    """Shared faces of convex pieces (DESIGN_E3 2.4 step 2) -> list of (p, i, q, j, shared (k, 3)), p < q.

    Face i of piece p and face j of piece q are on the same plane with opposite outward normals
    (unit rows [n, d / L] equal and opposite within 1e-9, L = coordinate scale) and their polygons
    overlap by more than 1e-9 of the smaller face (edge contacts are not neighbours).
    Shared face = clip_polygon of the two faces. s31: candidate faces whose bounding boxes are apart by more
    than 1e-9 x L (3D, then 2D in the plane) cannot overlap and are not clipped (same result; the all-pairs clipping per plane was
    quadratic: 125 000 clips, 54 s for 665 Ouray pieces).
    keep(p, i) -> bool (s42, None = all): only faces it keeps are paired (fuse_pieces skips faces that cannot matter).
    """
    ids, rows, polys = [], [], []
    for p, pc in enumerate(pieces):
        for i, f in enumerate(pc["faces"]):
            if keep is not None and not keep(p, i):
                continue
            r = pc["halfspaces"][f["row"]]
            ids.append((p, i))
            rows.append(r / np.linalg.norm(r[:3]))
            polys.append(pc["vertices"][f["vertices"]])
    if not rows:
        return []
    R = np.array(rows)
    L = max(1.0, max(np.abs(pc["vertices"]).max() for pc in pieces))
    R[:, 3] /= L
    lo, hi = np.array([q.min(axis=0) for q in polys]), np.array([q.max(axis=0) for q in polys])
    owner, tol = np.array([p for p, _ in ids]), 1e-9 * L
    area = [polygon_area(q) for q in polys]
    out = []
    for a, near in enumerate(cKDTree(R).query_ball_point(-R, 1e-9)):
        _check(deadline)
        near = np.array(near, int)
        near = near[(owner[near] > owner[a]) & np.all(lo[near] <= hi[a] + tol, axis=1)
                    & np.all(hi[near] >= lo[a] - tol, axis=1)]
        if len(near):
            uv = np.array(_plane_basis(R[a, :3])).T  # 2D boxes in the common plane: tighter than 3D boxes
            qa = polys[a] @ uv
            la, ha = qa.min(axis=0) - tol, qa.max(axis=0) + tol
        for b in near:
            (p, i), (q, j) = ids[a], ids[b]
            qb = polys[b] @ uv
            if p < q and np.all(qb.min(axis=0) <= ha) and np.all(qb.max(axis=0) >= la):
                s = clip_polygon(polys[a], polys[b], R[a, :3])
                if polygon_area(s) > 1e-9 * min(area[a], area[b]):
                    out.append((p, i, q, j, s))
    return out


def _difference(poly, hole, normal):
    """Convex pieces of the planar polygon poly minus the coplanar convex polygon hole, CCW seen from
    `normal` (the outward normal): poly is cut successively by the outer side of each hole edge."""
    u, v = _plane_basis(normal)
    o = poly.mean(axis=0)
    rest, h, out = _to2d(poly, o, u, v), _to2d(hole, o, u, v), []
    tiny = 1e-12 * _area2d(rest)
    short = 1e-9 * np.sqrt(abs(_area2d(rest)))
    for c0, c1 in zip(h, h[1:] + h[:1]):
        if np.hypot(*(c1 - c0)) <= short:  # s25: a (near-)duplicate hole vertex has no outer side; it kept the whole face
            continue
        outside = _clip_halfplane(rest, c1, c0 - c1)
        if _area2d(outside) > tiny:
            out.append(_lift(outside, o, u, v))
        rest = _clip_halfplane(rest, c0, c1 - c0)
        if _area2d(rest) <= tiny:
            break
    return out


def fuse_pieces(pieces, disc, f_min=F_MIN, deadline=None):
    """Blocks from convex pieces: glue neighbours across rock bridges (DESIGN_E3 2.4 steps 2-4) -> list[Block].

    Clustering of sub-blocks across fictitious joints (Warburton 1985, C&G 11(6):707-712; Yu et al.
    2009, C&G 36(6):953-959). Coverage of a shared face = area(shared ∩ facet polygon) / area(shared),
    facet polygon = disc["polygons"][label] (None or no "polygons" key = infinite persistence, coverage 1; a list of
    polygons = one per touching patch, K1: areas summed, capped at 1). disc["f_min"] (optional, per plane, NaN =
    the f_min argument): the coverage threshold of that plane's set (U200: user-tunable per set).
    Artificial shared faces (BOX, e.g. the prism sides of cut_by_ground_mesh) have coverage 0.
    Coverage < f_min (own choice 0.95, to confirm U39) -> same block (union-find).
    Block faces = piece faces minus the parts shared inside the block (convex fragments, outward CCW);
    volume and centroid = polyhedron_volume over these union faces (equal to the sum over the pieces,
    checked in tests). open = an exterior face is BOX or FOOTPRINT. sets = sorted disc["set_ids"] of the joint faces
    (plane indices if no set_ids).
    """
    polygons, sids, fmins = disc.get("polygons"), disc.get("set_ids"), disc.get("f_min")
    parent = list(range(len(pieces)))
    boxes = {}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    # s42 (U75): a shared face of infinite persistence has coverage 1 and glues nothing (f_min <= 1), so only the
    # other faces are paired for the union; then all faces of pieces in multi-piece blocks for the holes (same result).
    glue = None if f_min > 1 or not FAST_CORE else lambda p, i: (
        pieces[p]["faces"][i]["label"] < 0 or (polygons is not None and polygons[pieces[p]["faces"][i]["label"]] is not None))
    for p, i, q, j, s in piece_adjacency(pieces, deadline, glue):
        lab = pieces[p]["faces"][i]["label"]
        facet = None if lab < 0 or polygons is None else polygons[lab]
        if lab < 0:
            cover = 0.0
        elif facet is None:
            cover = 1.0
        else:  # K1: a list = one hull per touching patch; overlapping hulls could count twice, so capped at 1
            n = pieces[p]["halfspaces"][pieces[p]["faces"][i]["row"], :3]
            if lab not in boxes:  # hulls whose bounding box misses the shared face's cannot overlap it (same result)
                hs = [f for f in ([facet] if isinstance(facet, np.ndarray) else facet) if len(f) >= 3]
                boxes[lab] = (hs, np.array([f.min(axis=0) for f in hs]).reshape(-1, 3),
                              np.array([f.max(axis=0) for f in hs]).reshape(-1, 3))
            hs, lo, hi = boxes[lab]
            tol = 1e-9 * max(1.0, float(np.abs(s).max()))
            near = np.flatnonzero(np.all((lo <= s.max(axis=0) + tol) & (hi >= s.min(axis=0) - tol), axis=1))
            cover = min(1.0, sum(polygon_area(clip_polygon(s, hs[h], n)) for h in near) / polygon_area(s))
        f = f_min if lab < 0 or fmins is None or not np.isfinite(fmins[lab]) else fmins[lab]
        if cover < f:
            parent[find(p)] = find(q)
    size = {}
    for p in range(len(pieces)):
        size[find(p)] = size.get(find(p), 0) + 1
    adj = piece_adjacency(pieces, deadline, (lambda p, i: size[find(p)] > 1) if FAST_CORE else None)
    holes = {}
    for p, i, q, j, s in adj:
        if find(p) == find(q):
            holes.setdefault((p, i), []).append(s)
            holes.setdefault((q, j), []).append(s)
    comps = {}
    for p in range(len(pieces)):
        comps.setdefault(find(p), []).append(p)
    blocks = []
    for k, members in enumerate(comps.values()):
        faces = []
        for p in members:
            pc = pieces[p]
            for i, f in enumerate(pc["faces"]):
                n = pc["halfspaces"][f["row"], :3]
                n = n / np.linalg.norm(n)
                frags = [pc["vertices"][f["vertices"]]]
                for s in holes.get((p, i), []):
                    frags = [g for fr in frags for g in _difference(fr, s, n)]
                faces += [dict(label=f["label"], polygon=fr, m=-n, area=polygon_area(fr),
                               free=f["label"] == GROUND) for fr in frags]
        sizes = np.cumsum([0] + [len(f["polygon"]) for f in faces])
        volume, centroid = polyhedron_volume(np.vstack([f["polygon"] for f in faces]),
                                             [range(a, b) for a, b in zip(sizes[:-1], sizes[1:])])
        joints = {f["label"] for f in faces if f["label"] >= 0}
        blocks.append(dict(id=k, pieces=[pieces[p] for p in members], faces=faces, volume=volume,
                           centroid=centroid, open=any(f["label"] in (BOX, FOOTPRINT) for f in faces),
                           sets=tuple(sorted({int(sids[j]) if sids is not None else j for j in joints}))))
    return blocks


def cut_by_ground_mesh(piece, vertices, triangles, frame):
    """Convex parts of a piece below a height-field ground mesh (DESIGN_E3 2.2 mesh mode) -> list[Piece].

    frame = (centre, axes rows u, v, n) of the mean plane (a window's centre and axes); the mesh
    (facet_export.mesh_points) is a height field w = g(u, v) over it. For each triangle whose (u, v)
    footprint box meets the piece's: piece ∩ triangular prism (3 side planes parallel to n, label
    FOOTPRINT) ∩ below the triangle plane (label GROUND). Half-space intersections only, so every part is
    convex; fuse_pieces glues the parts of one piece back (BOX shared faces have coverage 0).
    Parts outside the mesh footprint are dropped (their prism sides stay FOOTPRINT faces: the block is
    open; find_blocks closes it in a second pass, DESIGN_E3 2.2, U49).
    Limit: no overhangs (height field). Triangles vertical in the frame are skipped.
    """
    c, ax = np.asarray(frame[0], float), np.asarray(frame[1], float)
    n = ax[2]
    V, T = np.asarray(vertices, float), np.asarray(triangles, int)
    uv = (V - c) @ ax[:2].T
    puv = (piece["vertices"] - c) @ ax[:2].T
    lo, hi = puv.min(axis=0), puv.max(axis=0)
    out = []
    for tri in T:
        t = uv[tri]
        if np.any(t.max(axis=0) < lo) or np.any(t.min(axis=0) > hi):
            continue
        a, b, d = V[tri]
        tn = np.cross(b - a, d - a)
        if abs(tn @ n) <= 1e-12 * np.linalg.norm(tn):
            continue
        tn = tn / np.linalg.norm(tn) * np.sign(tn @ n)
        rows = [halfspaces_from_planes(tn, -tn @ a, -1)]
        for k in range(3):
            i, j = sorted((tri[k], tri[(k + 1) % 3]))  # same edge order in both triangles: exactly opposite rows
            m = np.cross(V[j] - V[i], n)
            m /= np.linalg.norm(m)
            D = -m @ V[i]
            rows.append(halfspaces_from_planes(m, D, np.sign(m @ V[tri[(k + 2) % 3]] + D)))
        if FAST_CORE:
            q = piece
            for r, lab in zip(rows, [GROUND] + [FOOTPRINT] * 3):
                q = None if q is None else cut_convex(q, r[0], lab)
        else:
            q = convex_from_halfspaces(np.vstack([piece["halfspaces"], *rows]),
                                       np.append(piece["labels"], [GROUND] + [FOOTPRINT] * 3))
        if q is not None:
            out.append(q)
    return out


# ---------------------------------------------------------------- pipeline (E3e; DESIGN_E3 1, 2.1-2.2, 5)

def planes_from_groups(groups, polygons=None):
    """Discontinuities from the spacing-tool plane groups (stereonet._cluster_plane_groups, one per (set, D);
    DESIGN_E3 1) -> dict(normals, offsets, set_ids, plane_ids, polygons, phi_deg, c_kpa).

    groups: flat list over all sets (dicts with family_id, plane_id, normal, D). Normals are flipped
    upward with their D (same plane n.x + D = 0). polygons: facet_polygons(groups) for actual
    persistence, None = infinite persistence. phi_deg / c_kpa start NaN (= set / global value).
    """
    n = np.array([g["normal"] for g in groups], float).reshape(-1, 3)
    D = np.array([g["D"] for g in groups], float)
    s = np.where(n[:, 2] < 0, -1.0, 1.0) / np.linalg.norm(n, axis=1)
    N = len(groups)
    return dict(normals=n * s[:, None], offsets=D * s,
                set_ids=np.array([g["family_id"] for g in groups], int),
                plane_ids=np.array([g.get("plane_id", 0) for g in groups], int),
                polygons=[None] * N if polygons is None else list(polygons),
                phi_deg=np.full(N, np.nan), c_kpa=np.full(N, np.nan))


def merge_near_planes(groups, min_thickness=MIN_BLOCK_THICKNESS, angle_tol_deg=MERGE_ANGLE_DEG):
    """Global pre-merge of near planes, infinite persistence only (s37 U76, s60 U92) -> (groups, log).

    Only planes of one set (family_id) are compared. A plane joins the first class (in input order) whose
    reference normal is within angle_tol_deg of its own (|n.ref| >= cos(angle_tol), sign aligned; user answer
    U92, default 5 deg; greedy first-fit classes, own choice U149). Its offset along the class reference is
    d = -ref.c, c = mean of its points (origin without points) projected on the plane; for planes with
    the set normal (DSEPy fix_orientation=True) d is the aligned D, as in s37. Per class,
    planes sorted by d are chained while the gap to the next one is <= min_thickness (single linkage, own
    choice U89: every gap left is then > min_thickness, the spacing tool's own filter "spacing >
    minimum_spacing", stereonet.analyze_normal_spacing). A chain of 2+ becomes one group: normal of its largest
    member, D = -n.c with c = point-weighted mean of the members' c (the point-weighted mean D for parallel
    planes), points / global_indices / cluster_ids concatenated (kept for later metrics). Lone planes are
    returned unchanged. plane_id renumbered 1.. by D within each set (as stereonet._cluster_plane_groups).
    log = dict(before, after, max_span (m, widest merged chain), angle_tol_deg), LOG.info.
    """
    out, span, cos_tol = [], 0.0, np.cos(np.radians(angle_tol_deg)) - 1e-12  # 1e-12: float64 round-off guard (U91)
    for f in sorted({g["family_id"] for g in groups}):
        classes = []  # [reference normal, [(group, D aligned with it)]]
        for g in groups:
            if g["family_id"] != f:
                continue
            nr = np.asarray(g["normal"], float)
            n = nr / np.linalg.norm(nr)
            c = next((c for c in classes if abs(n @ c[0]) >= cos_tol), None)
            if c is None:
                classes.append(c := [n, []])
            m = np.mean(g["points"], axis=0) if len(g.get("points", ())) else np.zeros(3)
            foot = m - (nr @ m + g["D"]) * nr / (nr @ nr)  # points' mean projected on the plane
            c[1].append((g, float(-c[0] @ foot), foot))
        fam = []
        for ref, members in classes:
            members.sort(key=lambda m: m[1])
            D = np.array([m[1] for m in members])
            for chain in np.split(np.arange(len(D)), np.flatnonzero(np.diff(D) > min_thickness) + 1):
                ms = [members[i][0] for i in chain]
                if len(ms) == 1:
                    fam.append(dict(ms[0]))
                    continue
                w = np.array([max(len(g.get("points", ())), 1) for g in ms], float)
                big = ms[int(np.argmax(w))]
                foot = w @ np.array([members[i][2] for i in chain]) / w.sum()
                g = dict(big, D=float(-np.asarray(big["normal"], float) @ foot))
                span = max(span, float(np.ptp(D[chain])))
                for key in ("points", "global_indices"):
                    if all(key in m for m in ms):
                        g[key] = np.concatenate([np.asarray(m[key]) for m in ms])
                if all("cluster_ids" in m for m in ms):
                    g["cluster_ids"] = [c for m in ms for c in m["cluster_ids"]]
                fam.append(g)
        fam.sort(key=lambda g: g["D"])
        out += [dict(g, plane_id=i) for i, g in enumerate(fam, start=1)]
    log = dict(before=len(groups), after=len(out), max_span=span, angle_tol_deg=angle_tol_deg)
    LOG.info("pre-merge of planes within %g deg and closer than %g m: %d -> %d planes (widest chain %g m)",
             angle_tol_deg, min_thickness, len(groups), len(out), span)
    return out, log


def dip_dipdir(normal):
    """(dip, dip direction) in degrees of a plane normal (x East, y North, z Up)."""
    n = np.asarray(normal, float) / np.linalg.norm(normal)
    n = n if n[2] >= 0 else -n
    return float(np.degrees(np.arccos(min(n[2], 1.0)))), float(np.degrees(np.arctan2(n[0], n[1])) % 360.0)


def _local_plane(block, P, tree, fallback, label=GROUND):
    """Best-fit plane (centroid, normal) of the cloud points within r = 0.5 x block max Feret length (own choice,
    U40) of the area-weighted centre of the block faces with `label`; >= 10 points, else `fallback`.
    shortcut: distance taken to that centre, not to the faces themselves; upgrade if long thin faces give
    wrong local planes."""
    g = [f for f in block["faces"] if f["label"] == label]
    if g:
        r = 0.5 * pdist(np.vstack([f["polygon"] for f in block["faces"]])).max()
        c = sum(f["area"] * f["polygon"].mean(axis=0) for f in g) / max(sum(f["area"] for f in g), 1e-300)
        idx = tree.query_ball_point(c, r)
        if len(idx) >= 10:
            return best_fit_plane(P[idx])
    return fallback


def _slope_face(block, P, tree, fallback):
    """Local slope face (dip, dipdir) of a block (DESIGN_E3 2.2): _local_plane of its GROUND faces."""
    return dip_dipdir(_local_plane(block, P, tree, fallback)[1])


def _close_open(block, parents, P, tree, fallback, disc, f_min):
    """Second pass (DESIGN_E3 2.2, U49): the parent pieces of a block open only at the mesh footprint, cut by
    the local ground plane fitted near its FOOTPRINT faces -> closed blocks flagged closed_by "second pass".
    shortcut: that plane replaces the mesh over the whole block top (U71); upgrade = keep the mesh parts."""
    c, n = _local_plane(block, P, tree, fallback, FOOTPRINT)
    cut = [clip_mesh_by_plane(p, n, -n @ c, GROUND)[0] for p in parents]
    out = [b for b in fuse_pieces([q for q in cut if q is not None], disc, f_min) if not b["open"]]
    for b in out:
        b["closed_by"] = "second pass"
    return out


def split_window(win, P):
    """3 x 3 sub-windows of side W/2 at steps of W/4 (overlap half their side) of a window over a cap
    (DESIGN_E3 2.1b): same frame, points of the parent window only."""
    c, ax, h = win["centre"], win["axes"], win["half"]
    uv = (P[win["idx"]] - c) @ ax[:2].T
    out = []
    for du in (-h / 2, 0.0, h / 2):
        for dv in (-h / 2, 0.0, h / 2):
            idx = win["idx"][np.all(np.abs(uv - (du, dv)) <= h / 2, axis=1)]
            if len(idx) >= 3:
                out.append(dict(centre=c + du * ax[0] + dv * ax[1], axes=ax, half=h / 2, idx=idx))
    return out


def find_blocks(points, disc, mode="plane", W=None, H_max=None, max_spacing=None, max_planes=MAX_PLANES,
                max_pieces=MAX_PIECES, f_min=F_MIN, max_mesh_points=MAX_MESH_POINTS, W_max=None, progress=None,
                window_budget_s=WINDOW_BUDGET_S, mesh_retries=MESH_RETRIES, floor_max_planes=FLOOR_MAX_PLANES,
                min_volume=MIN_BLOCK_VOLUME, off_scan_spacings=OFF_SCAN_SPACINGS):
    """Closed blocks of a slope cloud, multi-scale (DESIGN_E3 2.1-2.4, 2.1b) -> (blocks, log).

    Passes k = 0, 1, ...: windows of side W_k = 2^k W and depth H_k = 2^k H_max (start W, H_max default
    half of default_sizes: 2 x and 1 x the max spacing, own choice U70). Per window: rock domain below the
    local ground, subdivide by the planes that cut it, in mode "mesh" cut every piece by the window's ground
    mesh (facet_export.mesh_points of at most max_mesh_points points, cut_by_ground_mesh; domain top = mean
    plane raised to the highest mesh point, depth H_k below the lowest, own choice U62), fuse_pieces (actual
    persistence when disc["polygons"] are set). Blocks open only at the mesh footprint get the second pass
    (_close_open, U49); other open blocks are dropped. A window over a cap is split (split_window, pass 0,
    down to side W/8) or covered by the previous pass (k >= 1), never skipped silently. Stop after the pass
    with W_k >= cloud extent, before W_k > W_max, or after a pass where no window fitted under the caps.
    Copies with the same faces (block_faces_key): regular before second pass, smaller window, then nearest window
    centre; a bigger-scale block overlapping a kept smaller-scale one is dropped (overlap_dropped).
    Each block gets id, slope_face (_slope_face), window, scale (window side), closed_by. log: one dict per
    window (scale, side, n_points, n_planes, n_pieces, n_blocks, n_second_pass, over_cap, split, skipped,
    dropped_solver) and, after each pass, one summary dict (pass_index, side, windows, fitted, overlap_dropped).
    progress(percent, text) returning False raises stereonet.CalculationCancelledException.
    s31: a window still running after window_budget_s seconds (None = no limit) is handled like a window over a
    cap (split / covered by the previous scale) and flagged over_budget in its log entry, with a warning; the
    budget makes the result depend on the machine speed only for such windows. Sub-windows already queued (the
    3 x 3 children of two neighbour windows overlap) are not run twice.
    s34 (U62): in mode "mesh" a window with blocks open at the mesh footprint is re-run with 2x the mesh points
    (up to mesh_retries times or all its points) before their second pass; it stops when a retry does not lower
    the number of open blocks (then the open edge is the cloud's border, not a mesh gap) and keeps the try with
    fewer. mesh_tries in its log entry lists (mesh points, blocks open at the footprint) per try. A retry over a
    cap / the budget keeps the previous try (mesh_retry_failed).
    s37 (U73): window_budget_s takes any value, None = no time budget (no window is split for time).
    s37 (U76): a window at the minimum size (W/8) over the plane cap is retried once with floor_max_planes
    (last resort, warning, its first reason kept in floor_retry); only if that fails too is it skipped.
    Infinite persistence: merge near planes first (merge_near_planes, kinematics_cc.disc_from_cloud).
    s60 (U82): blocks with volume < min_volume (m3, default MIN_BLOCK_VOLUME 1e-4; None or 0 = keep all) are
    dropped after the last pass; a last log dict(small_dropped=count, small_volume=total m3, min_volume), LOG.info.
    s80 (U184): blocks whose free face has no scanned point near it (on_scan, off_scan_spacings x the median point
    spacing) are dropped per window (off_scan_dropped in its entry; totals off_scan_dropped / off_scan_gap_m in the
    last log dict). Blocks of one pass that overlap (a centroid inside the other, windows of one size overlap) keep
    the better rank only (same_scale_dropped in the pass summary).
    """
    if mode not in ("plane", "mesh"):
        raise ValueError(f"mode must be 'plane' or 'mesh', not {mode!r}")
    P = np.asarray(points, float)
    W0, H0 = (x / 2 for x in default_sizes(max_spacing))
    W, H_max = W or W0, H_max or H0
    c, n = best_fit_plane(P)
    extent = np.ptp((P - c) @ np.array(_plane_basis(n)).T, axis=0).max()
    tree, best, log, seen = cKDTree(P), {}, [], set()
    gap, off_total = 0.0, 0
    if off_scan_spacings and len(P) > 1:
        sample = P[::max(1, len(P) // 20000)]
        gap = off_scan_spacings * float(np.median(tree.query(sample, k=2)[0][:, 1]))
    for k in range(64):
        Wk, Hk = W * 2 ** k, H_max * 2 ** k
        queue, fitted, before = make_windows(P, Wk), 0, set(best)
        total = len(queue)
        while queue:
            win = queue.pop()
            if progress is not None and progress(100.0 * (1 - len(queue) / max(total, 1)),
                                                 f"pass {k + 1}, side {Wk:g} m, {len(queue)} windows left") is False:
                from stereonet import CalculationCancelledException  # lazy: stereonet pulls in matplotlib
                raise CalculationCancelledException("cancelled")
            entry = dict(window=len(log), scale=k, side=2 * win["half"], n_points=len(win["idx"]))
            log.append(entry)
            drops0 = dict(SOLVER_DROPS)
            deadline = None if window_budget_s is None else time.perf_counter() + window_budget_s
            blocks = _window_blocks(win, P, tree, mode, Hk * 2 * win["half"] / Wk, disc, max_planes, max_pieces,
                                    f_min, max_mesh_points, entry, deadline, mesh_retries)
            floor = k == 0 and win["half"] < W / 8 * (1 - 1e-9)
            if blocks is None and floor and " planes > " in entry.get("over_cap", "") and floor_max_planes > max_planes:
                entry["floor_retry"] = entry.pop("over_cap")
                LOG.warning("window %d (side %g m, minimum size): %s, retried with up to %d planes", entry["window"],
                            2 * win["half"], entry["floor_retry"], floor_max_planes)
                deadline = None if window_budget_s is None else time.perf_counter() + window_budget_s
                blocks = _window_blocks(win, P, tree, mode, Hk * 2 * win["half"] / Wk, disc, floor_max_planes,
                                        max_pieces, f_min, max_mesh_points, entry, deadline, mesh_retries)
            if entry.get("over_cap") == "over the time budget":
                entry["over_cap"] = f"over the time budget of {window_budget_s:g} s"
                entry["over_budget"] = True
                LOG.warning("window %d (side %g m): over the time budget of %g s", entry["window"],
                            2 * win["half"], window_budget_s)
            d = {key: v - drops0[key] for key, v in SOLVER_DROPS.items() if v > drops0[key]}
            if d:
                entry["dropped_solver"] = d
                if d.keys() - {"sliver"}:
                    LOG.warning("window %d: pieces dropped by solver failures %s", entry["window"], d)
            if blocks is None:
                if "over_cap" not in entry:
                    continue
                if k > 0:
                    entry["split"] = "covered by the previous scale"
                elif win["half"] >= W / 8 * (1 - 1e-9):  # children side (= this half side) >= W/8
                    subs = []
                    for s in split_window(win, P):  # neighbour windows share children: run each once
                        key = tuple(np.round(np.append(s["centre"], s["half"]) / (1e-6 * W)).astype(int))
                        if key not in seen:
                            seen.add(key)
                            subs.append(s)
                    entry["split"] = len(subs)
                    queue += subs
                    total += len(subs)
                else:
                    entry["skipped"] = "over caps at the minimum size"
                    LOG.warning("window %d: over caps at the minimum size %g m", entry["window"], 2 * win["half"])
                continue
            fitted += 1
            if gap:
                kept = [b for b in blocks if on_scan(b, tree, gap)]
                entry["off_scan_dropped"] = len(blocks) - len(kept)
                off_total += len(blocks) - len(kept)
                blocks = kept
            plane = best_fit_plane(P[win["idx"]]) if blocks else None
            for b in blocks:
                key = block_faces_key(b, disc)
                rank = (b.get("closed_by") is not None, 2 * win["half"], np.linalg.norm(b["centroid"] - win["centre"]))
                if key not in best or rank < best[key][0]:
                    b.update(window=entry["window"], scale=2 * win["half"], closed_by=b.get("closed_by"),
                             slope_face=_slope_face(b, P, tree, plane))
                    best[key] = (rank, b)
        new = [key for key in best if key not in before]
        same = _overlapping(sorted(new, key=lambda key: best[key][0]), best)
        for key in same:
            del best[key]
        new = [key for key in new if key not in same]
        old = [best[key][1] for key in before]
        dropped = 0
        if old and new:
            nb = [best[key][1] for key in new]
            tmp = lambda bs: [dict(id=i, pieces=b["pieces"]) for i, b in enumerate(bs)]
            hit = point_block_ids(np.array([b["centroid"] for b in nb]), tmp(old)) >= 0
            for i in point_block_ids(np.array([b["centroid"] for b in old]), tmp(nb)):
                if i >= 0:
                    hit[i] = True
            for key, h in zip(new, hit):
                if h:
                    del best[key]
                    dropped += 1
        log.append(dict(pass_index=k, side=Wk, windows=total, fitted=fitted, overlap_dropped=dropped,
                        same_scale_dropped=len(same)))
        if Wk >= extent or (W_max is not None and 2 * Wk > W_max) or fitted == 0:
            break
    blocks = [b for _, b in best.values()]
    blocks, small = drop_small_blocks(blocks, min_volume)
    small.update(off_scan_dropped=off_total, off_scan_gap_m=gap)
    if off_total:
        LOG.info("%d blocks dropped: no scanned point within %.3g m of their free face", off_total, gap)
    log.append(small)
    for i, b in enumerate(blocks):
        b["id"] = i
    return blocks, log


def on_scan(block, tree, gap):
    """True if the block has no free (GROUND) face, or a scanned point (cKDTree tree) lies within gap (m) of the
    area-weighted centre of its free faces, measured along them (sideways), with at most the block's size off
    them (a window's fitted ground can sit that far from the rough real surface). U184, s80."""
    G = [f for f in block["faces"] if f["label"] == GROUND]
    if not G:
        return True
    A = np.array([polygon_area(f["polygon"]) for f in G])
    if not A.sum() > 0:
        return True
    c = sum(a * f["polygon"].mean(axis=0) for a, f in zip(A, G)) / A.sum()
    n = sum(a * np.asarray(f["m"], float) for a, f in zip(A, G))
    n = n / np.linalg.norm(n)
    V = np.vstack([f["polygon"] for f in block["faces"]])
    H = max(float(np.ptp(V, axis=0).max()), gap)
    idx = tree.query_ball_point(c, np.hypot(gap, H))
    if not idx:
        return False
    Q = tree.data[idx] - c
    w = Q @ n
    lat = np.linalg.norm(Q - w[:, None] * n, axis=1)
    return bool(np.any((lat <= gap) & (np.abs(w) <= H)))


def _overlapping(keys, best):
    """Keys (best rank first) whose block overlaps a better one of the same list: its centroid inside the other or
    the other's inside it (point_block_ids rule). s80: windows of one size overlap, so their local grounds can cut
    the same rock into two different blocks."""
    bs = [best[key][1] for key in keys]
    if len(bs) < 2:
        return set()
    C = np.array([b["centroid"] for b in bs])
    inside = np.zeros((len(bs), len(bs)), bool)  # inside[i, j]: centroid i inside block j
    for j, b in enumerate(bs):
        inside[:, j] = point_block_ids(C, [dict(id=0, pieces=b["pieces"])]) == 0
    np.fill_diagonal(inside, False)
    kept, out = [], set()
    for i, key in enumerate(keys):
        if any(inside[i, j] or inside[j, i] for j in kept):
            out.add(key)
        else:
            kept.append(i)
    return out


def drop_small_blocks(blocks, min_volume=MIN_BLOCK_VOLUME):
    """Blocks with volume >= min_volume (m3; None or 0 = all kept; s60, user answer U82, default 1e-4)
    -> (kept, dict(small_dropped=count, small_volume=total m3 dropped, min_volume)), LOG.info when any is dropped."""
    small = [b["volume"] for b in blocks if min_volume and b["volume"] < min_volume]
    if small:
        blocks = [b for b in blocks if not b["volume"] < min_volume]  # NaN volume: kept, as it is not counted
        LOG.info("%d blocks below %g m3 dropped (total %g m3)", len(small), min_volume, sum(small))
    return blocks, dict(small_dropped=len(small), small_volume=float(sum(small)), min_volume=min_volume)


def _window_blocks(win, P, tree, mode, H, disc, max_planes, max_pieces, f_min, max_mesh_points, entry, deadline=None,
                   mesh_retries=0):
    """Closed blocks of one window (plane or mesh ground, DESIGN_E3 2.1-2.4, second pass 2.2), or None if the
    window is empty or over a cap (reason in entry: skipped / over_cap). Mode "mesh": retries with 2x the mesh
    points while blocks stay open at the mesh footprint (U62, s34; see find_blocks)."""
    Q = P[win["idx"]]
    if mode == "plane":
        return _window_try(win, P, tree, mode, H, disc, max_planes, max_pieces, f_min, Q, entry, deadline)
    prev, tries = None, entry.setdefault("mesh_tries", [])
    for r in range(mesh_retries + 1):
        Qm = Q[::-(-len(Q) // (max_mesh_points * 2 ** r))]
        blocks = _window_try(win, P, tree, mode, H, disc, max_planes, max_pieces, f_min, Qm, entry, deadline)
        if blocks is None:
            if prev is None:
                return None
            entry["mesh_retry_failed"] = entry.pop("over_cap", entry.pop("skipped", "?"))
            entry.update(prev[1])
            return prev[0]
        tries.append((len(Qm), entry["n_open_mesh"]))
        if prev is not None and entry["n_open_mesh"] >= prev[1]["n_open_mesh"]:
            if entry["n_open_mesh"] > prev[1]["n_open_mesh"]:
                entry.update(prev[1])
                blocks = prev[0]
            return blocks  # more points did not help: the open edge is the cloud's own border (own choice, U81)
        if not entry["n_open_mesh"] or len(Qm) == len(Q) or r == mesh_retries:
            return blocks
        LOG.info("window %d: %d blocks open at the mesh footprint with %d mesh points, retry with up to %d", entry["window"],
                 entry["n_open_mesh"], len(Qm), max_mesh_points * 2 ** (r + 1))
        prev = blocks, {key: entry[key] for key in ("n_blocks", "n_second_pass", "n_open_mesh")}


def _window_try(win, P, tree, mode, H, disc, max_planes, max_pieces, f_min, Q, entry, deadline):
    """One try of _window_blocks: Q = the ground points (all of the window's, or the mesh subsample)."""
    ground = window_plane = best_fit_plane(Q)
    if mode == "mesh":
        V, T = mesh_points(Q)
        w = (V - ground[0]) @ ground[1]
        frame = (ground[0], np.array([*_plane_basis(ground[1]), ground[1]]))
        ground, H = (ground[0] + w.max() * ground[1], ground[1]), H + np.ptp(w)
    pieces = _window_pieces(win, ground, H, disc, max_planes, max_pieces, entry, deadline)
    if pieces is None:
        if entry.get("skipped") != "empty domain":
            entry["over_cap"] = entry.pop("skipped")
        return None
    try:
        return _fuse_window(pieces, P, tree, mode, disc, f_min, entry, deadline,
                            *((V, T, frame, window_plane) if mode == "mesh" else (None, None, None, window_plane)))
    except BudgetError as e:
        entry["over_cap"] = str(e)
        return None


def _fuse_window(pieces, P, tree, mode, disc, f_min, entry, deadline, V, T, frame, window_plane):
    """Mesh cut (mode "mesh"), fuse_pieces and second pass of one window's pieces -> closed blocks."""
    if mode == "mesh":
        parents = pieces
        pieces = []
        for i, p in enumerate(parents):
            _check(deadline)
            for q in cut_by_ground_mesh(p, V, T, frame):
                q["parent"] = i
                pieces.append(q)
    blocks, second, n_open = [], 0, 0
    for b in fuse_pieces(pieces, disc, f_min, deadline):
        if not b["open"]:
            blocks.append(b)
        elif mode == "mesh" and not any(f["label"] == BOX for f in b["faces"]):
            n_open += 1
            closed = _close_open(b, [parents[i] for i in sorted({p["parent"] for p in b["pieces"]})],
                                 P, tree, window_plane, disc, f_min)
            second += len(closed)
            blocks += closed
    entry.update(n_blocks=len(blocks), n_second_pass=second, **({"n_open_mesh": n_open} if mode == "mesh" else {}))
    return blocks


def point_block_ids(points, blocks, tol=1e-6):
    """Block id of each cloud point, -1 = none: the point satisfies every non-GROUND half-space of one of
    the block's convex pieces within tol (m). GROUND rows are ignored because the cloud IS the ground
    (best-fit or mesh, so points sit +- noise around it): a point counts for the block below or above it."""
    P = np.asarray(points, float)
    out = np.full(len(P), -1, int)
    for b in blocks:
        for p in b["pieces"]:
            H = p["halfspaces"][p["labels"] != GROUND]
            out[np.all(P @ H[:, :3].T + H[:, 3] <= tol * np.linalg.norm(H[:, :3], axis=1), axis=1)] = b["id"]
    return out


def block_mesh(block):
    """(vertices (v, 3), triangles (t, 3)) of a block's closed surface: fan of each convex face fragment
    (outward CCW, so the triangles face outward)."""
    V, T, k = [], [], 0
    for f in block["faces"]:
        m = len(f["polygon"])
        V.append(f["polygon"])
        T += [(k, k + i, k + i + 1) for i in range(1, m - 1)]
        k += m
    return np.vstack(V), np.array(T, int).reshape(-1, 3)
