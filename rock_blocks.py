"""Rock block geometry core (E3a, dev/DESIGN_E3.md sections 2.3-2.5). Pure numpy/scipy, no pycc.

Conventions (DSEPy, tests/synthetic.py): x = East, y = North, z = Up, metres. A plane is
n.x + D = 0 with n the unit upward normal and D = -n.centroid (stereonet.merge_coplanar_clusters).
A half-space row is [a, b, c, d] with inside a.x + d <= 0 (scipy HalfspaceIntersection form).

Piece = dict(halfspaces (m, 4), labels (m,), vertices (v, 3), faces [dict(label, row, vertices
(k,) int, outward CCW)], volume, centroid). Labels index the discontinuities, or GROUND / BOX.
"""

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection, QhullError

from facet_export import _plane_basis

GROUND, BOX = -1, -2
EPS_R = 1e-4  # sliver radius (m), own choice (to confirm, U40 of DESIGN_E3)
REL_TOL = 1e-9  # one tolerance scale x piece size (DESIGN_E3 section 8)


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
