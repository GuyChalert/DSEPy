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

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection, QhullError, cKDTree
from scipy.spatial.distance import pdist

from facet_export import _plane_basis, best_fit_plane, mesh_points

GROUND, BOX = -1, -2
EPS_R = 1e-4  # sliver radius (m), own choice (to confirm, U40 of DESIGN_E3)
REL_TOL = 1e-9  # one tolerance scale x piece size (DESIGN_E3 section 8)
MAX_PLANES, MAX_PIECES = 60, 20000  # caps per window, own choice (to confirm, U40 of DESIGN_E3)
MAX_MESH_POINTS = 1000  # ground mesh points per window (~2 000 triangles), own choice (DESIGN_E3 8, to confirm U62)
F_MIN = 0.95  # min facet coverage of a shared face to separate two pieces, own choice (to confirm, U39 of DESIGN_E3)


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


def _window_pieces(win, ground, H_max, disc, max_planes, max_pieces, entry):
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
        pieces = subdivide(dom, disc, idx, max_pieces)
    except CapError as e:
        entry["skipped"] = str(e)
        return None
    entry.update(n_planes=len(idx), n_pieces=len(pieces), domain_volume=dom["volume"],
                 pieces_volume=sum(p["volume"] for p in pieces))
    return pieces


def facet_polygons(groups):
    """Extent polygon of each plane group (actual persistence, DESIGN_E3 1 and 2.4) -> list of (k, 3).

    As stereonet.analyze_persistence: the group points in 2D coordinates of their plane, 2D convex
    hull, lifted back (here onto the plane n.x + D = 0 itself). Convex hull, no dilation: own choice
    (to confirm, U39 of DESIGN_E3). groups: dicts with normal, D, points (_cluster_plane_groups).
    Fewer than 3 points or collinear points -> empty (0, 3): the facet covers nothing.
    """
    out = []
    for g in groups:
        n = np.asarray(g["normal"], float)
        n = n / np.linalg.norm(n)
        P = np.asarray(g["points"], float).reshape(-1, 3)
        P = P - (P @ n + g["D"])[:, None] * n
        u, v = _plane_basis(n)
        try:
            out.append(P[ConvexHull(np.column_stack([P @ u, P @ v])).vertices])
        except (QhullError, ValueError):
            out.append(np.zeros((0, 3)))
    return out


def piece_adjacency(pieces):
    """Shared faces of convex pieces (DESIGN_E3 2.4 step 2) -> list of (p, i, q, j, shared (k, 3)), p < q.

    Face i of piece p and face j of piece q are on the same plane with opposite outward normals
    (unit rows [n, d / L] equal and opposite within 1e-9, L = coordinate scale) and their polygons
    overlap by more than 1e-9 of the smaller face (edge contacts are not neighbours).
    Shared face = clip_polygon of the two faces.
    """
    ids, rows, polys = [], [], []
    for p, pc in enumerate(pieces):
        for i, f in enumerate(pc["faces"]):
            r = pc["halfspaces"][f["row"]]
            ids.append((p, i))
            rows.append(r / np.linalg.norm(r[:3]))
            polys.append(pc["vertices"][f["vertices"]])
    if not rows:
        return []
    R = np.array(rows)
    R[:, 3] /= max(1.0, max(np.abs(pc["vertices"]).max() for pc in pieces))
    out = []
    for a, near in enumerate(cKDTree(R).query_ball_point(-R, 1e-9)):
        for b in near:
            (p, i), (q, j) = ids[a], ids[b]
            if p < q:
                s = clip_polygon(polys[a], polys[b], R[a, :3])
                if polygon_area(s) > 1e-9 * min(polygon_area(polys[a]), polygon_area(polys[b])):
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


def fuse_pieces(pieces, disc, f_min=F_MIN):
    """Blocks from convex pieces: glue neighbours across rock bridges (DESIGN_E3 2.4 steps 2-4) -> list[Block].

    Clustering of sub-blocks across fictitious joints (Warburton 1985, C&G 11(6):707-712; Yu et al.
    2009, C&G 36(6):953-959). Coverage of a shared face = area(shared ∩ facet polygon) / area(shared),
    facet polygon = disc["polygons"][label] (None or no "polygons" key = infinite persistence, coverage 1).
    Artificial shared faces (BOX, e.g. the prism sides of cut_by_ground_mesh) have coverage 0.
    Coverage < f_min (own choice 0.95, to confirm U39) -> same block (union-find).
    Block faces = piece faces minus the parts shared inside the block (convex fragments, outward CCW);
    volume and centroid = polyhedron_volume over these union faces (equal to the sum over the pieces,
    checked in tests). open = an exterior face is BOX. sets = sorted disc["set_ids"] of the joint faces
    (plane indices if no set_ids).
    """
    polygons, sids = disc.get("polygons"), disc.get("set_ids")
    parent = list(range(len(pieces)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    adj = piece_adjacency(pieces)
    for p, i, q, j, s in adj:
        lab = pieces[p]["faces"][i]["label"]
        facet = None if lab < 0 or polygons is None else polygons[lab]
        if lab < 0:
            cover = 0.0
        elif facet is None:
            cover = 1.0
        else:
            n = pieces[p]["halfspaces"][pieces[p]["faces"][i]["row"], :3]
            cover = polygon_area(clip_polygon(s, facet, n)) / polygon_area(s) if len(facet) >= 3 else 0.0
        if cover < f_min:
            parent[find(p)] = find(q)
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
                           centroid=centroid, open=any(f["label"] == BOX for f in faces),
                           sets=tuple(sorted({int(sids[j]) if sids is not None else j for j in joints}))))
    return blocks


def cut_by_ground_mesh(piece, vertices, triangles, frame):
    """Convex parts of a piece below a height-field ground mesh (DESIGN_E3 2.2 mesh mode) -> list[Piece].

    frame = (centre, axes rows u, v, n) of the mean plane (a window's centre and axes); the mesh
    (facet_export.mesh_points) is a height field w = g(u, v) over it. For each triangle whose (u, v)
    footprint box meets the piece's: piece ∩ triangular prism (3 side planes parallel to n, label
    BOX) ∩ below the triangle plane (label GROUND). Half-space intersections only, so every part is
    convex; fuse_pieces glues the parts of one piece back (BOX shared faces have coverage 0).
    Parts outside the mesh footprint are dropped (their prism sides stay BOX faces: the block is open).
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
        q = convex_from_halfspaces(np.vstack([piece["halfspaces"], *rows]),
                                   np.append(piece["labels"], [GROUND, BOX, BOX, BOX]))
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


def dip_dipdir(normal):
    """(dip, dip direction) in degrees of a plane normal (x East, y North, z Up)."""
    n = np.asarray(normal, float) / np.linalg.norm(normal)
    n = n if n[2] >= 0 else -n
    return float(np.degrees(np.arccos(min(n[2], 1.0)))), float(np.degrees(np.arctan2(n[0], n[1])) % 360.0)


def _slope_face(block, P, tree, fallback):
    """Local slope face of a block (DESIGN_E3 2.2): best-fit plane of the cloud points within r_face =
    0.5 x block max Feret length (own choice, U40) of its GROUND faces, >= 10 points, else `fallback`.
    shortcut: distance taken to the area-weighted centre of the GROUND faces, not to the faces themselves;
    upgrade if long thin ground faces give wrong local faces."""
    g = [f for f in block["faces"] if f["free"]]
    n = fallback
    if g:
        r = 0.5 * pdist(np.vstack([f["polygon"] for f in block["faces"]])).max()
        c = sum(f["area"] * f["polygon"].mean(axis=0) for f in g) / max(sum(f["area"] for f in g), 1e-300)
        idx = tree.query_ball_point(c, r)
        if len(idx) >= 10:
            n = best_fit_plane(P[idx])[1]
    return dip_dipdir(n)


def find_blocks(points, disc, mode="plane", W=None, H_max=None, max_spacing=None, max_planes=MAX_PLANES,
                max_pieces=MAX_PIECES, f_min=F_MIN, max_mesh_points=MAX_MESH_POINTS, progress=None):
    """Closed blocks of a slope cloud (DESIGN_E3 2.1-2.4) -> (blocks, log).

    Per window (make_windows, W / H_max from default_sizes): rock domain below the local ground,
    subdivide by the planes that cut it, in mode "mesh" cut every piece by the window's ground mesh
    (facet_export.mesh_points of at most max_mesh_points points, cut_by_ground_mesh), fuse_pieces
    (actual persistence when disc["polygons"] are set), drop open blocks. Mode "mesh": the domain top
    is the mean plane raised to the highest mesh point and its depth is H_max below the lowest one
    (own choice, to confirm U62). A block found in several windows (same set of piece keys) is kept
    from the window whose centre is closest to its centroid. Each block gets id (0..), slope_face
    (dip, dipdir; _slope_face) and window. log: pieces_in_windows entries + n_blocks per window.
    progress(percent, text) returning False raises stereonet.CalculationCancelledException.
    """
    if mode not in ("plane", "mesh"):
        raise ValueError(f"mode must be 'plane' or 'mesh', not {mode!r}")
    P = np.asarray(points, float)
    W0, H0 = default_sizes(max_spacing)
    W, H_max = W or W0, H_max or H0
    tree, best, log = cKDTree(P), {}, []
    windows = make_windows(P, W)
    for k, win in enumerate(windows):
        if progress is not None and progress(100.0 * k / len(windows), f"window {k + 1}/{len(windows)}") is False:
            from stereonet import CalculationCancelledException  # lazy: stereonet pulls in matplotlib
            raise CalculationCancelledException("cancelled")
        Q = P[win["idx"]]
        entry = dict(window=k, n_points=len(Q))
        log.append(entry)
        ground, h = best_fit_plane(Q), H_max
        if mode == "mesh":
            Q = Q[::-(-len(Q) // max_mesh_points)]
            ground = best_fit_plane(Q)
            V, T = mesh_points(Q)
            w = (V - ground[0]) @ ground[1]
            frame = (ground[0], np.array([*_plane_basis(ground[1]), ground[1]]))
            ground, h = (ground[0] + w.max() * ground[1], ground[1]), H_max + np.ptp(w)
        pieces = _window_pieces(win, ground, h, disc, max_planes, max_pieces, entry)
        if pieces is None:
            continue
        if mode == "mesh":
            pieces = [q for p in pieces for q in cut_by_ground_mesh(p, V, T, frame)]
        blocks = [b for b in fuse_pieces(pieces, disc, f_min) if not b["open"]]
        entry["n_blocks"] = len(blocks)
        for b in blocks:
            key = tuple(sorted({block_key(p, disc) for p in b["pieces"]}))
            d = np.linalg.norm(b["centroid"] - win["centre"])
            if key not in best or d < best[key][0]:
                b["window"] = k
                b["slope_face"] = _slope_face(b, P, tree, ground[1])
                best[key] = (d, b)
    blocks = [b for _, b in best.values()]
    for i, b in enumerate(blocks):
        b["id"] = i
    return blocks, log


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
