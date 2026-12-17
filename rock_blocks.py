"""Rock block geometry (E3a core, E3b windows + subdivision; dev/DESIGN_E3.md 2.1-2.5). Pure numpy/scipy, no pycc.

Conventions (DSEPy, tests/synthetic.py): x = East, y = North, z = Up, metres. A plane is
n.x + D = 0 with n the unit upward normal and D = -n.centroid (stereonet.merge_coplanar_clusters).
A half-space row is [a, b, c, d] with inside a.x + d <= 0 (scipy HalfspaceIntersection form).

Piece = dict(halfspaces (m, 4), labels (m,), vertices (v, 3), faces [dict(label, row, vertices
(k,) int, outward CCW)], volume, centroid). Labels index the discontinuities, or GROUND / BOX.
"""

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection, QhullError

from facet_export import _plane_basis, best_fit_plane

GROUND, BOX = -1, -2
EPS_R = 1e-4  # sliver radius (m), own choice (to confirm, U40 of DESIGN_E3)
REL_TOL = 1e-9  # one tolerance scale x piece size (DESIGN_E3 section 8)
MAX_PLANES, MAX_PIECES = 60, 20000  # caps per window, own choice (to confirm, U40 of DESIGN_E3)


class CapError(RuntimeError):
    """A window exceeds a cap: it is skipped and logged, never truncated (DESIGN_E3 2.1)."""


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
    if cc is None or cc[1] < eps_r:
        return None
    try:
        with np.errstate(divide="ignore", invalid="ignore"):  # open region: vertices at infinity, caught below
            hs = HalfspaceIntersection(H, cc[0])
    except QhullError:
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
    H, lab = piece["halfspaces"], np.append(piece["labels"], label)
    return tuple(convex_from_halfspaces(np.vstack([H, halfspaces_from_planes(normal, offset, s)]), lab)
                 for s in (-1, 1))


def clip_polygon(poly_a, poly_b, normal):
    """Intersection of two coplanar convex polygons (k, 3) -> (j, 3), empty (0, 3) if they do not overlap.

    Sutherland-Hodgman clipping (Sutherland & Hodgman 1974, CACM 17(1):32-42) of a by b in 2D
    coordinates of the plane of `normal`, lifted back onto the plane of poly_a.
    """
    a, b = np.asarray(poly_a, float), np.asarray(poly_b, float)
    n = np.asarray(normal, float) / np.linalg.norm(normal)
    u, v = _plane_basis(n)
    o = a.mean(axis=0)

    def to2d(p):
        q = np.column_stack([(p - o) @ u, (p - o) @ v])
        x, y = q[:, 0], q[:, 1]  # make CCW (positive shoelace area)
        return q if (x * np.roll(y, -1) - np.roll(x, -1) * y).sum() >= 0 else q[::-1]

    out, clip = list(to2d(a)), to2d(b)
    for c0, c1 in zip(clip, np.roll(clip, -1, axis=0)):
        e = c1 - c0
        side = lambda p: e[0] * (p[1] - c0[1]) - e[1] * (p[0] - c0[0])  # >= 0: inside (left of edge)
        src, out = out, []
        for p, q in zip(src, src[1:] + src[:1]):
            sp, sq = side(p), side(q)
            if sp >= 0:
                out.append(p)
            if (sp >= 0) != (sq >= 0):
                out.append(p + (q - p) * sp / (sp - sq))
        if not out:
            return np.zeros((0, 3))
    q = np.array(out)
    return o + q[:, :1] * u + q[:, 1:] * v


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


def subdivide(domain_piece, disc, idx, max_pieces=MAX_PIECES):
    """Sequential subdivision (Warburton 1985, C&G 11(6):707-712; DESIGN_E3 2.1): cut every convex
    piece by each plane idx in turn (label = plane index); pieces a plane misses are kept whole.
    Raises CapError above max_pieces.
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
        dom = convex_from_halfspaces(*domain_halfspaces(win, best_fit_plane(P[win["idx"]]), H_max))
        if dom is None:
            entry["skipped"] = "empty domain"
            continue
        idx = planes_cutting(dom, disc)
        if len(idx) > max_planes:
            entry["skipped"] = f"{len(idx)} planes > {max_planes}"
            continue
        try:
            pieces = subdivide(dom, disc, idx, max_pieces)
        except CapError as e:
            entry["skipped"] = str(e)
            continue
        closed = [p for p in pieces if not is_open(p)]
        entry.update(n_planes=len(idx), n_pieces=len(pieces), n_closed=len(closed),
                     domain_volume=dom["volume"], pieces_volume=sum(p["volume"] for p in pieces))
        for p in closed:
            key, d = block_key(p, disc), np.linalg.norm(p["centroid"] - win["centre"])
            if key not in best or d < best[key][0]:
                best[key] = (d, p)
    return [p for _, p in best.values()], log
