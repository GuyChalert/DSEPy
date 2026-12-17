"""U2 (s64): own geometry code vs trimesh 5.2.5 / manifold3d 4.0.0, equality and timing.

User answer U2: replace own geometry / ray code by the libraries where they are equal AND faster or more robust,
keeping the function names. Each test below holds the library version (tm_* / mf_*) equal to the own function
(the reference) within the stated tolerance on synthetic cases, a degenerate case and a real Perozzo crop.
Timing table: `python tests/test_u2_equality.py` from the repo root (numbers in the s64 report).
Libraries not used (absent in .venv AND CloudCompare's Python): rtree (trimesh ray queries, RayMeshIntersector),
shapely (trimesh slice_mesh_plane cap=True), embreex.
"""

import sys
import time
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import ConvexHull, Delaunay

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # for `python tests/test_u2_equality.py`
import rock_blocks as rb  # noqa: E402
import rockfall as rf
from facet_export import _plane_basis, best_fit_plane

trimesh = pytest.importorskip("trimesh")
m3 = pytest.importorskip("manifold3d")

PEROZZO = Path(r"~\AppData\Local\claude-dsepy-chain\data\perozzo2024\Pointcloud-Subsampled-10cm-forROKA.txt").expanduser()


# ------------------------------------------------------------------ library versions (candidates)
def _tris(faces):
    return np.array([(f[0], f[i], f[i + 1]) for f in faces for i in range(1, len(f) - 1)], int)


def tm_volume(P, faces):
    """trimesh candidate for rock_blocks.polyhedron_volume -> (volume, centroid)."""
    m = trimesh.Trimesh(P, _tris(faces), process=False)
    return float(m.volume), m.center_mass


def _mf_parts(piece, normal, offset):
    F = _tris([f["vertices"] for f in piece["faces"]])
    m = m3.Manifold(m3.Mesh64(vert_properties=piece["vertices"], tri_verts=F.astype(np.uint64)))
    above, below = m.split_by_plane(np.asarray(normal, float), -float(offset))
    return below, above


def mf_split(piece, normal, offset):
    """manifold3d split core for rock_blocks.clip_mesh_by_plane -> volumes (below n.x + D <= 0, above).
    Mesh64 (float64): float32 Mesh gives volume 0 on a 1 m cube at UTM coordinates (shown in a test)."""
    return tuple(part.volume() for part in _mf_parts(piece, normal, offset))


def mf_clip(piece, normal, offset, label):
    """Full drop-in candidate for clip_mesh_by_plane: manifold split, then the Piece (labelled faces) rebuilt as
    convex_from_halfspaces does (each triangle -> best-fitting row, polygons CCW). No sliver rule (manifold keeps
    slivers), so it is only compared on cuts through the piece's middle."""
    out = []
    for s, part in zip((-1, 1), _mf_parts(piece, normal, offset)):
        if part.is_empty():
            out.append(None)
            continue
        H = np.vstack([piece["halfspaces"], rb.halfspaces_from_planes(normal, offset, s)])
        lab = np.append(piece["labels"], label)
        mg = part.to_mesh64()
        P, T = np.asarray(mg.vert_properties)[:, :3], np.asarray(mg.tri_verts).astype(int)
        unit = H / np.linalg.norm(H[:, :3], axis=1)[:, None]
        row = (np.abs(np.einsum("kvj,rj->kvr", P[T], unit[:, :3]) + unit[:, 3]).max(axis=1)).argmin(axis=1)
        faces = []
        for r in np.unique(row):
            ids = np.unique(T[row == r])
            u, v = _plane_basis(unit[r, :3])
            p = P[ids] - P[ids].mean(axis=0)
            faces.append(dict(label=int(lab[r]), row=int(r), vertices=ids[np.argsort(np.arctan2(p @ v, p @ u))]))
        V, c = rb.polyhedron_volume(P, [f["vertices"] for f in faces])
        out.append(dict(halfspaces=H, labels=lab, vertices=P, faces=faces, volume=V, centroid=c))
    return tuple(out)


def tm_edge_adjacency(T):
    """trimesh.graph.face_adjacency in rockfall.edge_adjacency's (m,3) per-edge format."""
    T = np.asarray(T, int)
    pairs, edges = trimesh.graph.face_adjacency(T, return_edges=True)
    adj = np.full((len(T), 3), -1)
    es = np.sort(edges, axis=1)
    for f, g in (pairs.T, pairs.T[::-1]):
        loc = np.sort(np.stack([T[f], np.roll(T[f], -1, axis=1)], axis=2), axis=2)  # (k,3,2) edges of f
        e = np.argmax((loc == es[:, None, :]).all(axis=2), axis=1)
        adj[f, e] = g
    return adj


def tm_ray_tris(o, u, A, B, C):
    """trimesh planes_lines + points_to_barycentric (the tree-free core of ray_triangle_id) as rockfall._ray_tris."""
    n = np.cross(B - A, C - A)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    k = len(A)
    P, valid, dist = trimesh.intersections.planes_lines(A, n, np.tile(o, (k, 1)), np.tile(u, (k, 1)),
                                                        return_distance=True)
    t = np.full(k, np.inf)
    bc = trimesh.triangles.points_to_barycentric(np.stack([A, B, C], axis=1)[valid], P)
    ok = (bc >= -rf.BARY_TOL).all(axis=1) & (dist >= 0)
    t[np.flatnonzero(valid)[ok]] = dist[ok]
    return t


# ------------------------------------------------------------------ cases
def _random_piece(rng, n=30, off=0.0):
    hull = ConvexHull(rng.normal(size=(n, 3)) + off)
    eq = hull.equations[np.unique(hull.equations.round(9), axis=0, return_index=True)[1]]
    return rb.convex_from_halfspaces(eq)


def _cube(off=0.0):
    H = np.array([[-1, 0, 0, 0], [1, 0, 0, -1], [0, -1, 0, 0], [0, 1, 0, -1], [0, 0, -1, 0], [0, 0, 1, -1.0]])
    H[:, 3] -= H[:, :3] @ [off, off, 0]
    return rb.convex_from_halfspaces(H)


def _perozzo_mesh(rows=20000):
    """Real ground: first rows of the Perozzo (2024) 10 cm cloud (CC BY 4.0), Delaunay in its best-fit plane,
    shifted to its mean (as CloudCompare's global shift)."""
    if not PEROZZO.is_file():
        pytest.skip("Perozzo cloud not on this PC")
    P = np.loadtxt(PEROZZO, delimiter=",", max_rows=rows, usecols=(0, 1, 2))
    P -= P.mean(axis=0)
    n, _ = best_fit_plane(P)
    u, v = _plane_basis(n)
    return P, Delaunay(np.column_stack([P @ u, P @ v])).simplices


def _random_mesh(npts=3000, seed=3):
    rng = np.random.default_rng(seed)
    xy = rng.uniform(0, 100, (npts, 2))
    z = 5 * np.sin(xy[:, 0] / 7) * np.cos(xy[:, 1] / 9) - 0.4 * xy[:, 0] + rng.normal(0, 0.3, npts)
    return np.column_stack([xy, z]), Delaunay(xy).simplices


# ------------------------------------------------------------------ polyhedron_volume
def test_volume_trimesh_equals_own():
    """trimesh volume / center_mass = polyhedron_volume, rel 1e-9 / abs 1e-9 m (30 random pieces + cube at UTM)."""
    rng = np.random.default_rng(0)
    for piece in [_random_piece(rng) for _ in range(30)] + [_cube(4.89e6)]:
        faces = [f["vertices"] for f in piece["faces"]]
        V0, c0 = rb.polyhedron_volume(piece["vertices"], faces)
        V1, c1 = tm_volume(piece["vertices"], faces)
        assert V1 == pytest.approx(V0, rel=1e-9) and np.allclose(c1, c0, rtol=0, atol=1e-9 * max(1, abs(c0).max()))


# ------------------------------------------------------------------ clip_mesh_by_plane
def test_split_manifold_equals_own_random_cuts():
    """manifold3d split_by_plane volumes = clip_mesh_by_plane volumes, rel 1e-9 (60 random cuts of random pieces)."""
    rng = np.random.default_rng(1)
    for _ in range(60):
        piece = _random_piece(rng)
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        D = -n @ piece["centroid"] + rng.uniform(-0.5, 0.5)
        own = [0.0 if p is None else p["volume"] for p in rb.clip_mesh_by_plane(piece, n, D, 99)]
        assert mf_split(piece, n, D) == pytest.approx(own, rel=1e-9, abs=1e-12)


def test_clip_manifold_piece_equals_own():
    """Drop-in mf_clip = clip_mesh_by_plane on 60 mid cuts of random pieces: same face rows and labels, volume and
    centroid rel/abs 1e-9. (Own merges vertices within _scale of the plane; manifold may keep one more vertex.)"""
    rng = np.random.default_rng(2)
    for _ in range(60):
        piece = _random_piece(rng)
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        D = -n @ piece["centroid"]
        for a, b in zip(rb.clip_mesh_by_plane(piece, n, D, 99), mf_clip(piece, n, D, 99)):
            assert b["volume"] == pytest.approx(a["volume"], rel=1e-9)
            assert np.allclose(b["centroid"], a["centroid"], rtol=0, atol=1e-9)
            assert sorted((f["row"], f["label"]) for f in a["faces"]) == sorted((f["row"], f["label"]) for f in b["faces"])


def test_split_degenerate_cases():
    """Plane on a face / through vertices: both give (all, empty). UTM coordinates: manifold Mesh64 within
    rel 1e-7 of own (own float64 cut = exact 0.37 within 1e-9), float32 Mesh loses the cut (volume 0)."""
    cube = _cube()
    for n, D, want in (([0, 0, 1], -1.0, (1.0, 0.0)), ([1, 1, 0], -2.0, (1.0, 0.0)), ([1, 1, 0], -1.0, (0.5, 0.5))):
        n = np.asarray(n, float) / np.linalg.norm(n)
        D = D / np.linalg.norm([1.0, 1.0, 0.0]) if n[0] else D
        own = [0.0 if p is None else p["volume"] for p in rb.clip_mesh_by_plane(cube, n, D, 99)]
        assert own == pytest.approx(want, abs=1e-12) and mf_split(cube, n, D) == pytest.approx(want, abs=1e-12)
    off = 4.89e6
    utm = _cube(off)
    n = np.array([0.3, 0.2, 1.0]) / np.linalg.norm([0.3, 0.2, 1.0])
    D = -n @ [off + 0.5, off + 0.5, 0.37]
    own = rb.clip_mesh_by_plane(utm, n, D, 99)[0]["volume"]
    assert own == pytest.approx(0.37, rel=1e-9)
    assert mf_split(utm, n, D)[0] == pytest.approx(own, rel=1e-7)
    F = _tris([f["vertices"] for f in utm["faces"]]).astype(np.uint32)
    lo32 = m3.Manifold(m3.Mesh(vert_properties=utm["vertices"], tri_verts=F)).split_by_plane(n, -D)[1].volume()
    assert abs(lo32 - 0.37) > 0.1  # float32 vertices at 4.9e6 m: about 0.5 m resolution


def test_split_real_perozzo_planes():
    """Real case: a 2 m box around the Perozzo crop centre cut in turn by the planes of 40 real mesh triangles
    near it; every kept side agrees rel 1e-9; a side own drops as a sliver has manifold volume < EPS_R x parent area;
    the pieces still sum to the box volume (rel 1e-4: the slivers own drops, 1.8e-4 m3 in total)."""
    V, T = _perozzo_mesh()
    N, d = rf.triangle_normals(V, T)
    c = V[T].mean(axis=1)
    pick = np.argsort(np.linalg.norm(c, axis=1))[:40]
    H = rb.halfspaces_from_planes(np.vstack([np.eye(3), np.eye(3)]), np.r_[[1.0] * 3, [-1.0] * 3], [1] * 3 + [-1] * 3)
    pieces, slivers = [rb.convex_from_halfspaces(H)], []
    for i in pick:
        out = []
        for p in pieces:
            own = rb.clip_mesh_by_plane(p, N[i], d[i], int(i))
            for q, vm in zip(own, mf_split(p, N[i], d[i])):
                if q is not None:
                    assert vm == pytest.approx(q["volume"], rel=1e-9)
                elif vm > 1e-12:  # own drops a sliver (inradius < EPS_R, kept rule); manifold keeps it
                    S = sum(rb.polygon_area(p["vertices"][f["vertices"]]) for f in p["faces"])
                    slivers.append(vm / (rb.EPS_R * S))  # own drop rule V < EPS_R S_side, S_side <= S_parent
            out += [q for q in own if q is not None]
        pieces = out
    assert max(slivers, default=0) < 1.0
    assert sum(p["volume"] for p in pieces) == pytest.approx(8.0, rel=1e-4)


# ------------------------------------------------------------------ edge_adjacency
@pytest.mark.parametrize("real", [False, True])
def test_edge_adjacency_trimesh_equals_own(real):
    """trimesh face_adjacency = edge_adjacency exactly (random Delaunay mesh; real Perozzo crop)."""
    V, T = _perozzo_mesh() if real else _random_mesh()
    assert np.array_equal(tm_edge_adjacency(T), rf.edge_adjacency(T))


# ------------------------------------------------------------------ ray vs triangles
def test_ray_tris_trimesh_equals_own():
    """trimesh planes_lines + barycentric = rockfall._ray_tris: same hits, t rel 1e-9 (200 slanted rays, random
    mesh). Grazing ray (n.u = 1e-6): own hits, trimesh drops it (|n.u| > 1e-5 absolute cut in planes_lines)."""
    V, T = _random_mesh()
    A, B, C = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    rng = np.random.default_rng(5)
    O = np.column_stack([rng.uniform(5, 95, (200, 2)), np.full(200, V[:, 2].max() + 2)])
    D = np.column_stack([rng.uniform(-1, 1, (200, 2)), -np.ones(200)])
    for o, u in zip(O, D):
        t0, t1 = rf._ray_tris(o, u, A, B, C), tm_ray_tris(o, u, A, B, C)
        j = int(np.argmin(t0))
        assert int(np.argmin(t1)) == j and t1[j] == pytest.approx(t0[j], rel=1e-9)
    tri = np.array([[0.0, 0, 0], [10, 0, 0], [0, 10, 0]])
    o, u = np.array([1.0, 1, 1e-6]), np.array([1.0, 0, -1e-6])
    assert np.isfinite(rf._ray_tris(o, u, *tri[:, None]))[0] and not np.isfinite(tm_ray_tris(o, u, *tri[:, None]))[0]


# ------------------------------------------------------------------ timing (not a test)
def _t(f, n=1):
    t = time.perf_counter()
    for _ in range(n):
        f()
    return (time.perf_counter() - t) / n


def bench():
    rng = np.random.default_rng(0)
    pieces = [_random_piece(rng) for _ in range(200)]
    faces = [[f["vertices"] for f in p["faces"]] for p in pieces]
    rows = [("polyhedron_volume x200", _t(lambda: [rb.polyhedron_volume(p["vertices"], f) for p, f in zip(pieces, faces)]),
             _t(lambda: [tm_volume(p["vertices"], f) for p, f in zip(pieces, faces)]))]
    cuts = [(p, n / np.linalg.norm(n), -(n / np.linalg.norm(n)) @ p["centroid"]) for p, n in
            zip(pieces, rng.normal(size=(200, 3)))]
    own = _t(lambda: [rb.clip_mesh_by_plane(p, n, D, 9) for p, n, D in cuts])
    rows.append(("clip_mesh_by_plane x200, volumes only", own, _t(lambda: [mf_split(p, n, D) for p, n, D in cuts])))
    rows.append(("clip_mesh_by_plane x200, Piece out", own, _t(lambda: [mf_clip(p, n, D, 9) for p, n, D in cuts])))
    n = 354
    i = (np.arange(n)[:, None] * (n + 1) + np.arange(n)[None, :]).ravel()
    T = np.vstack([np.column_stack([i, i + n + 1, i + n + 2]), np.column_stack([i, i + n + 2, i + 1])])
    rows.append(("edge_adjacency 250k tris", _t(lambda: rf.edge_adjacency(T), 3), _t(lambda: tm_edge_adjacency(T), 3)))
    V, T = _random_mesh(100_000)
    A, B, C = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    o, u = np.array([50.0, 50, 100]), np.array([0.1, 0.2, -1])
    rows.append(("ray vs 200k tris (brute) x10", _t(lambda: rf._ray_tris(o, u, A, B, C), 10),
                 _t(lambda: tm_ray_tris(o, u, A, B, C), 10)))
    print("| candidate | own s | library s | own / library |\n|---|---|---|---|")
    for name, a, b in rows:
        print(f"| {name} | {a:.4f} | {b:.4f} | {a / b:.2f} |")


if __name__ == "__main__":
    bench()
