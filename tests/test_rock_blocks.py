"""Known-answer tests of rock_blocks.py geometry (dev/DESIGN_E3.md section 6, tests 1-2, 3-5 geometry part, 7-8).

Tolerances: volumes and centroids 1e-9 (absolute, sizes ~1-10 m) against analytic values and
scipy ConvexHull.volume; polygon areas 1e-12.
"""

import numpy as np
import pytest
from scipy.spatial import ConvexHull, cKDTree

from facet_export import _plane_basis
from facet_export import best_fit_plane
import rock_blocks
from rock_blocks import (BOX, GROUND, CapError, block_key, chebyshev_centre, clip_mesh_by_plane,
                         clip_polygon, convex_from_halfspaces, cut_by_ground_mesh, default_sizes,
                         domain_halfspaces, facet_polygons, find_blocks, block_faces_key, fuse_pieces, halfspaces_from_planes, is_open,
                         make_windows, piece_adjacency, pieces_in_windows, planes_cutting, polygon_area,
                         polyhedron_volume, subdivide)
from tests.synthetic import key_block, planar_block, plane_normal, wedge_block

TOL = 1e-9


def same_blocks(b0, b1, disc, rtol=1e-9):
    """True if two block lists match (s42 old vs new core): same count, same face keys (block_faces_key) and open flag,
    volume within rtol relative, area of the faces of each label within rtol x the block area S (fragments may split
    differently, their sums may not), plus a vertex shift e = 1e-12 x max(|coordinate|, 1 m) (volume tol += e S,
    area tol += 8 e sqrt(S)). Own choice (to confirm, U104): the old core's vertices come from Qhull's dual hull and
    differ by ~1e-13 m on the Ouray windows (|x| ~ 35 m); mm-size blocks (1e-10 m3) differ by ~1e-8 relative and
    sub-mm faces between nearly parallel planes by ~1e-6 relative (2e-14 m2) between the two cores."""
    e = 1e-12 * max([1.0] + [np.abs(f["polygon"]).max() for b in list(b0) + list(b1) for f in b["faces"]])

    def sig(b):
        area = {}
        for f in b["faces"]:
            area[f["label"]] = area.get(f["label"], 0.0) + f["area"]
        return block_faces_key(b, disc), b["open"], b["volume"], area
    s0 = sorted((sig(b) for b in b0), key=lambda x: (x[0], x[1], x[2]))
    s1 = sorted((sig(b) for b in b1), key=lambda x: (x[0], x[1], x[2]))
    return len(s0) == len(s1) and all(
        k0 == k1 and o0 == o1 and abs(v0 - v1) <= rtol * abs(v0) + e * sum(a0.values()) and a0.keys() == a1.keys()
        and all(abs(a0[l] - a1[l]) <= rtol * sum(a0.values()) + 8 * e * np.sqrt(sum(a0.values())) for l in a0)
        for (k0, o0, v0, a0), (k1, o1, v1, a1) in zip(s0, s1))


def box_H(lo=(0, 0, 0), hi=(1, 1, 1)):
    """6 half-spaces of an axis-aligned box: planes n.x + D = 0 with upward/positive normals."""
    eye = np.eye(3)
    return np.vstack([halfspaces_from_planes(eye, -np.asarray(hi, float), [-1] * 3),   # x <= hi
                      halfspaces_from_planes(eye, -np.asarray(lo, float), [1] * 3)])   # x >= lo


def test_halfspace_sides_follow_dsepy_convention():
    n, D = np.array([0.0, 0.0, 1.0]), -2.0  # plane z = 2
    below, above = halfspaces_from_planes(n, D, -1)[0], halfspaces_from_planes(n, D, 1)[0]
    x = np.array([0.0, 0.0, 1.0])
    assert below[:3] @ x + below[3] <= 0 < above[:3] @ x + above[3]


def test_unit_cube_volume_centroid_faces():
    p = convex_from_halfspaces(box_H())
    assert abs(p["volume"] - 1.0) < TOL
    assert np.allclose(p["centroid"], 0.5, atol=TOL)
    assert len(p["vertices"]) == 8 and sorted(f["label"] for f in p["faces"]) == list(range(6))
    assert all(len(f["vertices"]) == 4 for f in p["faces"])


def test_prism_volume_centroid():
    # triangular prism: x >= 0, y >= 0, x + y <= 2, 0 <= z <= 3 -> V = 2 * 3 = 6, centroid (2/3, 2/3, 1.5)
    s = 1 / np.sqrt(2)
    H = np.array([[-1, 0, 0, 0], [0, -1, 0, 0], [s, s, 0, -2 * s], [0, 0, -1, 0], [0, 0, 1, -3]], float)
    p = convex_from_halfspaces(H)
    assert abs(p["volume"] - 6.0) < TOL
    assert np.allclose(p["centroid"], [2 / 3, 2 / 3, 1.5], atol=TOL)


def test_key_block_tetrahedron_matches_generator():
    ans = key_block(pts_per_m2=1)[2]
    V0 = ans["vertices"]
    # each plane i: side away from it is where vertex i lies (vertex i is not on plane i)
    rows = []
    for i, pl in enumerate(ans["planes"]):
        n = plane_normal(pl["dip"], pl["dipdir"])
        D = -n @ np.asarray(pl["point"], float)
        rows.append(halfspaces_from_planes(n, D, np.sign(n @ V0[i] + D)))
    p = convex_from_halfspaces(np.vstack(rows))
    assert abs(p["volume"] - ans["volume"]) < TOL and 90 < ans["volume"] < 100
    assert np.allclose(p["centroid"], ans["centroid"], atol=TOL)
    assert abs(p["volume"] - ConvexHull(V0).volume) < TOL


def test_polyhedron_volume_equals_convexhull_random():
    rng = np.random.default_rng(1)
    pts = rng.normal(size=(40, 3)) * [3, 2, 1]
    hull = ConvexHull(pts)
    faces = []
    for s, eq in zip(hull.simplices, hull.equations):  # orient each triangle outward
        a, b, c = pts[s]
        faces.append(s if np.cross(b - a, c - a) @ eq[:3] > 0 else s[::-1])
    V, G = polyhedron_volume(pts, faces)
    assert abs(V - hull.volume) < TOL
    # centroid cross-check: same formula from a different reference point gives the same answer
    V2, G2 = polyhedron_volume(pts + 10.0, faces)
    assert abs(V2 - V) < TOL and np.allclose(G2 - 10.0, G, atol=TOL)


@pytest.mark.parametrize("n,D", [((0, 0, 1), -0.3), ((1, 1, 1), -1.2), ((0.2, -0.7, 0.4), 0.1)])
def test_split_cube_conserves_volume(n, D):
    n = np.asarray(n, float) / np.linalg.norm(n)
    cube = convex_from_halfspaces(box_H(), labels=[BOX] * 6)
    lo, hi = clip_mesh_by_plane(cube, n, D, label=7)
    assert abs(lo["volume"] + hi["volume"] - 1.0) < TOL
    assert any(f["label"] == 7 for f in lo["faces"]) and any(f["label"] == 7 for f in hi["faces"])


def test_split_cube_horizontal_analytic():
    cube = convex_from_halfspaces(box_H())
    lo, hi = clip_mesh_by_plane(cube, [0, 0, 1], -0.3, label=9)  # plane z = 0.3
    assert abs(lo["volume"] - 0.3) < TOL and abs(hi["volume"] - 0.7) < TOL
    assert abs(lo["centroid"][2] - 0.15) < TOL and abs(hi["centroid"][2] - 0.65) < TOL
    # diagonal plane x + y + z = 1 cuts a corner tetrahedron of volume 1/6
    n = np.ones(3) / np.sqrt(3)
    lo, hi = clip_mesh_by_plane(cube, n, -1 / np.sqrt(3), label=9)
    assert abs(lo["volume"] - 1 / 6) < TOL and abs(hi["volume"] - 5 / 6) < TOL
    assert np.allclose(lo["centroid"], 0.25, atol=TOL)


def test_plane_missing_the_piece_gives_none_side():
    cube = convex_from_halfspaces(box_H())
    lo, hi = clip_mesh_by_plane(cube, [0, 0, 1], -5.0, label=1)  # z = 5, above the cube
    assert hi is None and abs(lo["volume"] - 1.0) < TOL
    assert clip_mesh_by_plane(None, [0, 0, 1], 0.0, 1) == (None, None)


def test_empty_sliver_coplanar_unbounded():
    assert convex_from_halfspaces(np.vstack([box_H(), [[0, 0, 1, 1.0]]])) is None    # z <= -1: empty
    assert chebyshev_centre(np.vstack([box_H(), [[0, 0, 1, 1.0]]])) is None
    assert convex_from_halfspaces(box_H((0, 0, 0), (1, 1, 1e-5))) is None            # sliver r < 1e-4
    assert convex_from_halfspaces(box_H((0, 0, 0), (1, 1, 0))) is None                # zero radius
    # coplanar duplicate (same plane given twice, other label): volume unchanged, one face per plane
    H = np.vstack([box_H(), box_H()[[0]]])
    p = convex_from_halfspaces(H, labels=[0, 1, 2, 3, 4, 5, 6])
    assert abs(p["volume"] - 1.0) < TOL and len(p["faces"]) == 6
    with pytest.raises(ValueError):
        convex_from_halfspaces(box_H()[:5])  # open box
    with pytest.raises(ValueError):
        convex_from_halfspaces(box_H()[[0, 1, 2, 3]])  # unbounded slab-like region


def test_clip_polygon_two_squares():
    sq = np.array([[0, 0, 0], [2, 0, 0], [2, 2, 0], [0, 2, 0]], float)
    out = clip_polygon(sq, sq[::-1] + [1, 1, 0], [0, 0, 1])  # other orientation on purpose
    xy = out[:, :2]
    area = 0.5 * abs((xy[:, 0] * np.roll(xy[:, 1], -1) - np.roll(xy[:, 0], -1) * xy[:, 1]).sum())
    assert abs(area - 1.0) < 1e-12 and np.allclose(out[:, 2], 0.0)
    assert np.allclose(np.sort(xy, axis=0), [[1, 1], [1, 1], [2, 2], [2, 2]])
    assert clip_polygon(sq, sq + [5, 0, 0], [0, 0, 1]).shape == (0, 3)
    # tilted plane: lift back onto the plane of poly_a
    n = np.array([0, -1, 1]) / np.sqrt(2)
    t = sq * [1, 1, 0] + np.column_stack([np.zeros(4), np.zeros(4), sq[:, 1]])  # z = y
    out = clip_polygon(t, t + [1, 1, 1], n)
    assert np.allclose(out @ n, 0.0, atol=1e-12) and len(out) == 4


def test_repeated_cuts_conserve_domain_volume():
    """Test 2 in small: sequential cuts of a 4 x 3 x 2 box by 3 oblique sets, sum of pieces = domain (1e-9 rel)."""
    pieces = [convex_from_halfspaces(box_H((0, 0, 0), (4, 3, 2)), labels=[BOX] * 6)]
    rng = np.random.default_rng(3)
    for k in range(9):
        n = rng.normal(size=3)
        n /= np.linalg.norm(n)
        D = -n @ rng.uniform([0, 0, 0], [4, 3, 2])
        pieces = [q for p in pieces for q in clip_mesh_by_plane(p, n, D, k) if q is not None]
    assert len(pieces) > 9
    assert abs(sum(p["volume"] for p in pieces) - 24.0) < 24.0 * TOL


def disc_from(planes):
    """Discontinuities dict (normals, offsets) from generator planes (dip, dipdir, point)."""
    n = np.array([plane_normal(p["dip"], p["dipdir"]) for p in planes])
    return dict(normals=n, offsets=-np.einsum("ij,ij->i", n, [p["point"] for p in planes]))


def block_from_generator(ans, ground_ids, disc_ids):
    """Window domain on the generator's slope face (ground_ids[0]), extra ground planes clipped as
    GROUND, subdivided by the disc_ids planes; returns (closed piece nearest the block, all pieces, domain)."""
    disc, V = disc_from(ans["planes"]), ans["vertices"]
    n0, D0 = disc["normals"][ground_ids[0]], disc["offsets"][ground_ids[0]]
    inside = V.mean(axis=0)
    centre = inside - (n0 @ inside + D0) * n0
    win = dict(centre=centre, axes=np.array([*_plane_basis(n0), n0]),
               half=2 * np.abs(V - centre).max())
    H_max = 1.5 * np.max(-(V @ n0 + D0))
    dom = convex_from_halfspaces(*domain_halfspaces(win, (centre, n0), H_max))
    for g in ground_ids[1:]:
        dom = clip_mesh_by_plane(dom, disc["normals"][g], disc["offsets"][g], GROUND)[0]
    idx = [i for i in planes_cutting(dom, disc) if i in disc_ids]
    assert sorted(idx) == sorted(disc_ids)
    pieces = subdivide(dom, disc, idx)
    assert abs(sum(p["volume"] for p in pieces) - dom["volume"]) < dom["volume"] * TOL
    closed = [p for p in pieces if not is_open(p)]
    best = min(closed, key=lambda p: np.linalg.norm(p["centroid"] - inside))
    assert {f["label"] for f in best["faces"]} == {GROUND, *disc_ids}
    return best, pieces, dom


# Volumes: the generators give exact analytic answers; asserted at 1e-6 relative (spec: <= 1 %).
def test_planar_block_volume():  # test 3 geometry: face + top ground, base, 2 sides, back joint
    ans = planar_block(pts_per_m2=1)[2]
    p = block_from_generator(ans, [0, 5], [1, 2, 3, 4])[0]
    assert abs(p["volume"] - ans["volume"]) < 1e-6 * ans["volume"]
    assert abs(p["volume"] - ConvexHull(ans["vertices"]).volume) < 1e-6 * ans["volume"]


def test_wedge_block_volume():  # test 4 geometry: face 70/180 + crest ground, planes 60/135 and 60/225
    ans = wedge_block(pts_per_m2=1)[2]
    p = block_from_generator(ans, [0, 3], [1, 2])[0]
    assert abs(p["volume"] - ans["volume"]) < 1e-6 * ans["volume"]
    assert abs(ans["trend"] - 180) < 0.5 and abs(ans["plunge"] - 50.77) < 0.5


def test_key_block_volume_from_subdivision():  # test 5 geometry: face ground, base + 2 sides
    ans = key_block(pts_per_m2=1)[2]
    p = block_from_generator(ans, [0], [1, 2, 3])[0]
    assert abs(p["volume"] - ans["volume"]) < 1e-6 * ans["volume"]
    assert np.allclose(p["centroid"], ans["centroid"], atol=1e-6)


def test_default_sizes_and_windows():
    assert default_sizes(3.0) == (12.0, 6.0) and default_sizes() == (10.0, 5.0)
    rng = np.random.default_rng(0)
    n = plane_normal(60, 180)
    u, v = _plane_basis(n)
    ab = rng.uniform([-15, -10], [15, 10], (3000, 2))
    pts = ab[:, :1] * u + ab[:, 1:] * v
    wins = make_windows(pts, 10.0)  # 30 x 20, step 5 -> 5 x 3
    assert len(wins) == 15 and all(w["half"] == 5.0 for w in wins)
    assert abs(abs(wins[0]["axes"][2] @ n) - 1) < 1e-9
    covered = np.zeros(len(pts), bool)
    for w in wins:
        covered[w["idx"]] = True
    assert covered.all()


def slope_case(spacings=(2.0, 1.5, 3.0)):
    """Plane slope face 60/180 (14 x 10 m of points) cut by 3 joint sets of parallel planes."""
    rng = np.random.default_rng(1)
    n = plane_normal(60, 180)
    u, v = _plane_basis(n)
    ab = rng.uniform([-7, -5], [7, 5], (2000, 2))
    pts = ab[:, :1] * u + ab[:, 1:] * v
    normals, offsets = [], []
    for (dip, dd), s in zip([(70, 0), (45, 90), (80, 300)], spacings):
        for j in range(-12, 13):
            normals.append(plane_normal(dip, dd))
            offsets.append(-j * s)
    return pts, dict(normals=np.array(normals), offsets=np.array(offsets))


def test_windows_conserve_volume_drop_open_dedup():  # test 2 (full) + open drop + dedup
    pts, disc = slope_case()
    pieces, log = pieces_in_windows(pts, disc, W=6.0, H_max=2.5)
    assert len(log) == 12 and not any("skipped" in e for e in log)
    for e in log:
        assert abs(e["pieces_volume"] - e["domain_volume"]) < e["domain_volume"] * TOL
    assert pieces and not any(is_open(p) for p in pieces)
    keys = [block_key(p, disc) for p in pieces]
    assert len(set(keys)) == len(keys) < sum(e["n_closed"] for e in log)  # overlap found duplicates
    # same blocks as one window covering everything (same plane ground, same depth)
    big, blog = pieces_in_windows(pts, disc, W=16.0, H_max=2.5, max_planes=200)
    assert len(blog) == 1 and "skipped" not in blog[0] and len(big) > len(pieces)
    ref = {block_key(p, disc): p["volume"] for p in big}
    for k, p in zip(keys, pieces):
        assert abs(ref[k] - p["volume"]) < ref[k] * TOL


def test_caps_skip_window():
    pts, disc = slope_case()
    _, log = pieces_in_windows(pts, disc, W=6.0, H_max=2.5, max_planes=5)
    assert all("planes >" in e["skipped"] for e in log)
    _, log = pieces_in_windows(pts, disc, W=6.0, H_max=2.5, max_pieces=10)
    assert all("pieces" in e["skipped"] for e in log)
    with pytest.raises(CapError):
        dom = convex_from_halfspaces(box_H((0, 0, 0), (4, 4, 4)), [BOX] * 6)
        subdivide(dom, dict(normals=np.eye(3)[[0, 0, 1]], offsets=[-1.0, -2.0, -1.0]), [0, 1, 2], 4)


# --- E3c: finite facets (test 7) and mesh ground (test 8) ---

def rect_x(x, y0, y1, z0=-0.5, z1=1.5):
    """Facet polygon on the plane x = const."""
    return np.array([[x, y0, z0], [x, y1, z0], [x, y1, z1], [x, y0, z1]], float)


def rect_y(y, x0, x1, z0=-0.5, z1=1.5):
    return np.array([[x0, y, z0], [x1, y, z0], [x1, y, z1], [x0, y, z1]], float)


def cut_box(hi, normals, offsets):
    dom = convex_from_halfspaces(box_H((0, 0, 0), hi), [BOX] * 6)
    return subdivide(dom, dict(normals=np.array(normals, float), offsets=np.array(offsets, float)),
                     range(len(offsets)))


def test_facet_polygons_hull_on_plane():
    n = plane_normal(60, 180)
    u, v = _plane_basis(n)
    c = np.array([1.0, 2.0, 3.0])
    ab = np.array([[a, b] for a in np.linspace(0, 2, 21) for b in np.linspace(0, 3, 31)])  # s84: one touching patch
    pts = c + ab @ np.array([u, v]) + 0.01 * n  # 1 cm off
    poly, empty = facet_polygons([dict(normal=n, D=-n @ c, points=pts),
                                  dict(normal=n, D=0.0, points=pts[:2])])
    assert len(poly) == 4 and abs(polygon_area(poly) - 6.0) < 1e-12
    assert np.allclose(poly @ n - n @ c, 0.0, atol=1e-12) and empty.shape == (0, 3)


def test_facet_polygons_one_hull_per_patch_k1_s84():
    """K1: two 1 x 1 m patches of one plane group 3 m apart -> two hulls (area 1 m2 each, 1e-12), not one
    4 x 1 m hull; a shared face over both patches and the gap is covered 2/4 (fuse_pieces, 1e-12)."""
    g = np.linspace(0, 1, 11)
    sq = np.array([[x, y, 0.0] for x in g for y in g])
    pts = np.vstack([sq, sq + [3.0, 0, 0]])
    assert len(facet_polygons([dict(normal=[0, 0, 1.0], D=0.0, points=pts)])[0]) == 4     # default: one outline
    hulls = facet_polygons([dict(normal=[0, 0, 1.0], D=0.0, points=pts)], per_patch=True)[0]
    assert isinstance(hulls, list) and len(hulls) == 2
    assert all(abs(polygon_area(h) - 1.0) < 1e-12 for h in hulls)
    pieces = cut_box((4, 1, 2), [[0, 0, 1]], [-1.0])  # shared face z = 1, x 0-4, y 0-1
    lifted = [h + [0, 0, 1.0] for h in hulls]
    assert len(fuse_pieces(pieces, dict(polygons=[lifted]), 0.95)) == 1      # 50 % covered: glued
    assert len(fuse_pieces(pieces, dict(polygons=[lifted]), 0.49)) == 2      # 50 % >= 0.49: separate
    assert len(fuse_pieces(pieces, dict(polygons=[lifted], f_min=np.array([0.4])), 0.95)) == 2  # per-set threshold


def test_adjacency_two_cubes():
    pieces = cut_box((2, 1, 1), [[1, 0, 0]], [-1.0])
    adj = piece_adjacency(pieces)
    assert len(adj) == 1 and abs(polygon_area(adj[0][4]) - 1.0) < 1e-12
    p, i = adj[0][:2]
    assert pieces[p]["faces"][i]["label"] == 0


@pytest.mark.parametrize("y1, f_min, n_blocks", [(1.2, 0.95, 2), (0.5, 0.95, 1), (0.96, 0.95, 2),
                                                 (0.96, 0.97, 1), (None, 0.95, 2)])
def test_fuse_two_cubes_by_coverage(y1, f_min, n_blocks):  # test 7: facet covers 100 % / 50 % / 96 %
    pieces = cut_box((2, 1, 1), [[1, 0, 0]], [-1.0])
    disc = dict(polygons=[None if y1 is None else rect_x(1, -0.2, y1)])
    blocks = fuse_pieces(pieces, disc, f_min)
    assert len(blocks) == n_blocks
    for b in blocks:
        assert abs(b["volume"] - sum(p["volume"] for p in b["pieces"])) < TOL
        assert abs(sum(f["area"] for f in b["faces"]) - (6.0 if n_blocks == 2 else 10.0)) < 1e-12
        assert b["open"] and b["sets"] == (0,)[:n_blocks - 1]  # fused: the joint face is internal
    if n_blocks == 1:
        assert np.allclose(blocks[0]["centroid"], [1, 0.5, 0.5], atol=TOL)


def test_fuse_l_shaped_block():  # test 7: joint y = 1 ends on joint x = 1, which ends on y = 1
    pieces = cut_box((2, 2, 1), [[1, 0, 0], [0, 1, 0]], [-1.0, -1.0])
    assert len(pieces) == 4
    disc = dict(polygons=[rect_x(1, -0.5, 1), rect_y(1, -0.5, 1)], set_ids=np.array([3, 7]))
    blocks = sorted(fuse_pieces(pieces, disc), key=lambda b: b["volume"])
    assert [len(b["pieces"]) for b in blocks] == [1, 3]
    L = blocks[1]
    # union faces (divergence theorem) = sum of the 3 unit cubes; centroid of the 3 cube centres
    assert abs(L["volume"] - 3.0) < TOL and abs(sum(p["volume"] for p in L["pieces"]) - 3.0) < TOL
    assert np.allclose(L["centroid"], [7 / 6, 7 / 6, 0.5], atol=TOL)
    assert abs(sum(f["area"] for f in L["faces"]) - 14.0) < 1e-12  # 3 + 3 + perimeter 8 x 1
    verts = np.vstack([f["polygon"] for f in L["faces"]])
    assert abs(ConvexHull(verts).volume - 3.5) < TOL  # non-convex: hull cuts the corner at (1, 1)
    joint = [f for f in L["faces"] if f["label"] >= 0]
    assert sorted((f["label"], round(f["area"], 9)) for f in joint) == [(0, 1.0), (1, 1.0)] and L["sets"] == (3, 7)
    for f in joint:  # m points into the L, i.e. away from the cube Q00 at the origin
        assert f["m"] @ (f["polygon"].mean(axis=0) - [0.5, 0.5, 0.5]) > 0


def test_mesh_ground_plane_as_two_triangles():  # test 8: same volumes as plane mode (1e-9)
    pts, disc = slope_case()
    win = make_windows(pts, 6.0)[4]
    gc, gn = best_fit_plane(pts[win["idx"]])
    H, lab = domain_halfspaces(win, (gc, gn), 2.5)
    plane_pieces = subdivide(convex_from_halfspaces(H, lab), disc, planes_cutting(convex_from_halfspaces(H, lab), disc))
    H[4] = halfspaces_from_planes(gn, -gn @ gc - 1.0, -1)[0]  # ground row -> BOX 1 m higher
    lab = lab.copy()
    lab[4] = BOX
    dom = convex_from_halfspaces(H, lab)
    u, v = win["axes"][:2]
    o = win["centre"] - (gn @ win["centre"] - gn @ gc) * gn
    mesh = o + np.array([[-9, -9], [9, -9], [9, 9], [-9, 9]], float) @ np.array([u, v])
    parts = [q for p in subdivide(dom, disc, planes_cutting(dom, disc))
             for q in cut_by_ground_mesh(p, mesh, [[0, 1, 2], [0, 2, 3]], (win["centre"], win["axes"]))]
    blocks = fuse_pieces(parts, disc)
    assert len(parts) > len(blocks) == len(plane_pieces)  # the diagonal split some pieces, fused back
    vb = np.sort([b["volume"] for b in blocks])
    assert np.allclose(vb, np.sort([p["volume"] for p in plane_pieces]), rtol=0, atol=TOL)
    assert np.allclose(vb, np.sort([sum(p["volume"] for p in b["pieces"]) for b in blocks]), rtol=0, atol=TOL)


def test_mesh_ground_valley_prism():  # test 8: kinked (2-step) ground z = 1 + |x - 1| on a 2 x 1 x 3 box
    dom = convex_from_halfspaces(box_H((0, 0, 0), (2, 1, 3)), [BOX] * 6)
    V = np.array([[0, 0, 2], [1, 0, 1], [2, 0, 2], [0, 1, 2], [1, 1, 1], [2, 1, 2]], float)
    parts = cut_by_ground_mesh(dom, V, [[0, 1, 4], [0, 4, 3], [1, 2, 5], [1, 5, 4]], (np.zeros(3), np.eye(3)))
    assert len(parts) == 4 and abs(sum(p["volume"] for p in parts) - 3.0) < TOL
    (b,) = fuse_pieces(parts, {})
    # V = int_0^2 (1 + |x - 1|) dx = 3; z_c = int h^2 / 2 dx / V = (7 / 3) / 3 = 7 / 9
    assert abs(b["volume"] - 3.0) < TOL and np.allclose(b["centroid"], [1, 0.5, 7 / 9], atol=TOL)
    ground = [f for f in b["faces"] if f["free"]]
    assert abs(sum(f["area"] for f in ground) - 2 * np.sqrt(2)) < 1e-12
    assert all(f["m"][2] < 0 for f in ground)  # into the rock: downward


def test_difference_ignores_duplicate_hole_vertex():  # s25 regression: a zero-length hole edge kept the whole face
    from rock_blocks import _difference
    sq = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0.0]])
    hole = np.vstack([sq[:1], sq])  # clip_polygon output can repeat a vertex
    assert _difference(sq, hole, np.array([0, 0, 1.0])) == []
    half = np.array([[0, 0, 0], [0.5, 0, 0], [0.5, 0, 0], [0.5, 1, 0], [0, 1, 0.0]])
    assert abs(sum(polygon_area(f) for f in _difference(sq, half, np.array([0, 0, 1.0]))) - 0.5) < 1e-12


# ------------------------------------------------------------------ s29: multi-scale search (2.1b), second pass (2.2), U57
def test_multiscale_finds_bigger_blocks_keeps_small_ones():
    """Passes 6, 12, 24 m (stop: side >= 14 m extent); the single 6 m pass finds 2 blocks, the passes 25 with the
    off-scan filter off. s80 (U184): with it on (default) 19 of them, whose free face lies outside the cloud's
    14 x 5 m footprint, are dropped: 6 left, each with a cloud point within 2 spacings of its free face."""
    pts, disc = slope_case((4.0, 3.0, 6.0))
    small, _ = find_blocks(pts, disc, W=6.0, H_max=2.5, W_max=6.0, off_scan_spacings=0)
    multi, log = find_blocks(pts, disc, W=6.0, H_max=2.5, off_scan_spacings=0)
    on, on_log = find_blocks(pts, disc, W=6.0, H_max=2.5)
    assert len(on) == 6 and on_log[-1]["off_scan_dropped"] == 21  # counted per window: 19 distinct blocks, some found by two windows
    assert {block_faces_key(b, disc) for b in on} <= {block_faces_key(b, disc) for b in multi}
    assert [e["side"] for e in log if "pass_index" in e] == [6.0, 12.0, 24.0]
    keys = [block_faces_key(b, disc) for b in multi]
    assert len(set(keys)) == len(keys) and not any(b["open"] for b in multi)
    assert {block_faces_key(b, disc) for b in small} <= set(keys)
    assert len(multi) > len(small) and max(b["volume"] for b in multi) > 2 * max(b["volume"] for b in small)
    assert all(b["scale"] == 6.0 for b in multi if block_faces_key(b, disc) in {block_faces_key(s, disc) for s in small})
    assert len(small) == 2 and len(multi) == 25


def test_window_over_cap_is_split_not_skipped():
    """max_planes 5: pass-0 windows of 6 m over the cap split into 3 x 3 windows of 3 m; none skipped; the
    same 2 blocks as the uncapped 6 m pass."""
    pts, disc = slope_case((4.0, 3.0, 6.0))
    blocks, log = find_blocks(pts, disc, W=6.0, H_max=2.5, max_planes=5)
    win = [e for e in log if "window" in e]
    assert any(e["scale"] == 0 and isinstance(e.get("split"), int) and e["split"] > 0 for e in win)
    assert any(e["side"] == 3.0 and "n_blocks" in e for e in win)
    assert not any("skipped" in e and e["skipped"] != "empty domain" for e in win)
    assert all(e["split"] == "covered by the previous scale" for e in win if e["scale"] > 0 and "split" in e)
    assert all(e["n_planes"] <= 5 for e in win if "n_planes" in e)
    ref = find_blocks(pts, disc, W=6.0, H_max=2.5, W_max=6.0)[0]
    assert sorted(block_faces_key(b, disc) for b in blocks) == sorted(block_faces_key(b, disc) for b in ref)


def test_second_pass_closes_blocks_open_at_mesh_footprint():
    """Plane ground meshed; the window (16 m) passes the points' footprint: blocks cut by the footprint are
    closed by the local plane (here the exact ground) -> same volume as plane mode (1e-6), flagged."""
    pts, disc = slope_case((4.0, 3.0, 6.0))
    ref = {block_faces_key(b, disc): b["volume"] for b in find_blocks(pts, disc, W=16.0, H_max=2.5)[0]}
    blocks, log = find_blocks(pts, disc, mode="mesh", W=16.0, H_max=2.5, max_mesh_points=150)
    second = [b for b in blocks if b["closed_by"] == "second pass"]
    assert second and log[0]["n_second_pass"] >= len(second) and not any(b["open"] for b in blocks)
    for b in blocks:
        assert abs(ref[block_faces_key(b, disc)] - b["volume"]) < 1e-6 * b["volume"]


def test_solver_failures_are_counted_and_logged(monkeypatch, caplog):
    """U57: a Qhull failure drops the piece; find_blocks logs it per window."""
    def boom(*a, **k):
        raise rock_blocks.QhullError("test")
    monkeypatch.setattr(rock_blocks, "HalfspaceIntersection", boom)
    pts, disc = slope_case((4.0, 3.0, 6.0))
    with caplog.at_level("WARNING", logger="rock_blocks"):
        _, log = find_blocks(pts, disc, W=16.0, H_max=2.5)
    assert log[0]["dropped_solver"]["qhull"] >= 1 and "solver failures" in caplog.text


def test_window_time_budget_splits_logs_and_runs_shared_children_once(caplog):
    """s31: budget 0 s -> every window runs out of time; it is split like a window over a cap, flagged
    over_budget and warned; at the floor (side W/8) it is logged skipped. Children shared by neighbour windows
    run once (at most 7 x 7 windows of 4 m, not 9 x 9)."""
    pts, disc = slope_case((4.0, 3.0, 6.0))
    with caplog.at_level("WARNING", logger="rock_blocks"):
        blocks, log = find_blocks(pts, disc, W=16.0, H_max=2.5, window_budget_s=0)
    win = [e for e in log if "window" in e]
    assert blocks == [] and "time budget" in caplog.text
    assert all(e.get("over_budget") and "time budget of 0 s" in e["over_cap"] for e in win if "over_cap" in e)
    assert {e.get("skipped") for e in win if e["side"] == 2.0} == {"over caps at the minimum size"}
    assert all(isinstance(e.get("split"), int) for e in win if e["side"] > 2.0)
    assert 9 < sum(e["side"] == 4.0 for e in win) <= 49
    with pytest.raises(rock_blocks.BudgetError):
        piece_adjacency([convex_from_halfspaces(box_H((0, 0, 0), (1, 1, 1)), [BOX] * 6)], deadline=0)


def test_mesh_retry_with_more_points_closes_the_window(caplog):
    """s34, U62: a 6 m window of the slope case (326 points) meshed with at most 40 points (37 taken) leaves one
    block open at the mesh footprint (a mesh gap); the retry with 2x the points (66) leaves none, then stops."""
    pts, disc = slope_case((4.0, 3.0, 6.0))
    win = next(w for w in make_windows(pts, 6.0) if len(w["idx"]) == 326)
    run = lambda retries, e: rock_blocks._window_blocks(win, pts, cKDTree(pts), "mesh", 2.5, disc, 60, 20000,
                                                        rock_blocks.F_MIN, 40, e, None, retries)
    e0, e3 = dict(window=0), dict(window=0)
    run(0, e0)
    with caplog.at_level("INFO", logger="rock_blocks"):
        run(3, e3)
    assert e0["mesh_tries"] == [(37, 1)] and e0["n_open_mesh"] == 1
    assert e3["mesh_tries"] == [(37, 1), (66, 0)] and e3["n_open_mesh"] == 0 and "retry with up to 80" in caplog.text


# ------------------------------------------------------------------ s37: global pre-merge (U76), budget options (U73)
def _group(f, D, n_pts, normal=(0.0, 0.0, 1.0), cid=1):
    return dict(family_id=f, plane_id=0, normal=np.array(normal), D=D, cluster_ids=[cid],
                points=np.full((n_pts, 3), float(cid)), global_indices=np.arange(n_pts) + 100 * cid)


def test_merge_near_planes_chain_weighted_d_normals_unchanged():
    """Set 1: D 0, 0.008, 0.016 (gaps 0.008 <= 0.01, span 0.016) chain into one plane (U89), 0.5 stays alone.
    Set 2: three planes 0.003 apart merge; one plane stored with the flipped normal (D flipped) joins them.
    D = point-weighted mean (exact to 1e-12); normals = set normal unchanged; points concatenated."""
    n2 = np.array([0.6, 0.0, 0.8])
    g = [_group(1, 0.0, 1, cid=1), _group(1, 0.008, 2, cid=2), _group(1, 0.016, 1, cid=3), _group(1, 0.5, 5, cid=4),
         _group(2, 1.0, 3, n2, 5), _group(2, 1.003, 1, n2, 6), _group(2, -1.006, 1, -n2, 7)]
    out, log = rock_blocks.merge_near_planes(g, 0.01)
    assert log["before"] == 7 and log["after"] == 3 and abs(log["max_span"] - 0.016) < 1e-12
    a, b, c = out
    assert abs(a["D"] - 0.008) < 1e-12 and a["cluster_ids"] == [1, 2, 3] and len(a["points"]) == 4
    assert len(a["global_indices"]) == 4 and (a["plane_id"], b["plane_id"], c["plane_id"]) == (1, 2, 1)
    assert b["D"] == 0.5 and b["cluster_ids"] == [4]
    assert abs(c["D"] - (3 * 1.0 + 1.003 + 1.006) / 5) < 1e-12 and np.allclose(c["normal"], n2)
    assert all(np.allclose(o["normal"], [0, 0, 1]) for o in (a, b))
    gap, _ = rock_blocks.merge_near_planes([_group(1, 0.0, 1), _group(1, 0.0101, 1)], 0.01)
    assert len(gap) == 2  # only gaps <= min thickness merge (spacing tool: spacing > minimum kept)


def test_merge_near_planes_angle_tolerance_u92(caplog):
    """U92: planes of one set 4 deg apart merge at the default 5 deg, 6 deg apart do not, at any offset gap.
    A (z normal, 2 points at the origin, D 0) and B (tilted a deg about x, 1 point at the origin, D -0.005):
    offsets along A's normal 0 and -0.005 cos(a) (gap <= 0.01). Merged: A's normal (more points),
    D = -(2 * 0 + 1 * 0.005 cos a) / 3. Exact to 1e-12. Another set at 4 deg is never merged."""
    def pair(a_deg, f2=1):
        nb = (0.0, np.sin(np.radians(a_deg)), np.cos(np.radians(a_deg)))
        return [_group(1, 0.0, 2, cid=0), _group(f2, -0.005, 1, nb, cid=0)]
    assert rock_blocks.MERGE_ANGLE_DEG == 5.0
    with caplog.at_level("INFO", logger="rock_blocks"):
        out, log = rock_blocks.merge_near_planes(pair(4), 0.01)
    assert log["after"] == 1 and log["angle_tol_deg"] == 5.0 and "within 5 deg" in caplog.text
    assert np.allclose(out[0]["normal"], [0, 0, 1]) and abs(out[0]["D"] + 0.005 * np.cos(np.radians(4)) / 3) < 1e-12
    assert len(out[0]["points"]) == 3
    assert len(rock_blocks.merge_near_planes(pair(6), 0.01)[0]) == 2
    assert len(rock_blocks.merge_near_planes(pair(6), 0.01, angle_tol_deg=7)[0]) == 1  # user-editable
    assert len(rock_blocks.merge_near_planes(pair(4, f2=2), 0.01)[0]) == 2  # other set
    far = pair(4)
    far[1]["D"] = -0.02  # offset gap 0.02 cos 4 deg > 0.01: kept apart
    assert len(rock_blocks.merge_near_planes(far, 0.01)[0]) == 2


def test_drop_small_blocks_u82(caplog):
    """U82: a 5e-5 m3 block is dropped at the default 1e-4 m3 and logged (count, total volume); 1e-4 is kept."""
    bs = [dict(volume=5e-5), dict(volume=1e-4), dict(volume=2.0), dict(volume=3e-5)]
    with caplog.at_level("INFO", logger="rock_blocks"):
        kept, log = rock_blocks.drop_small_blocks(bs)
    assert [b["volume"] for b in kept] == [1e-4, 2.0]
    assert log["small_dropped"] == 2 and abs(log["small_volume"] - 8e-5) < 1e-18 and log["min_volume"] == 1e-4
    assert "2 blocks below 0.0001 m3 dropped (total 8e-05 m3)" in caplog.text
    assert rock_blocks.drop_small_blocks(bs, None)[0] == bs and rock_blocks.drop_small_blocks(bs, 0)[1]["small_dropped"] == 0


def test_find_blocks_min_volume_drops_and_logs():
    """U82 in find_blocks: min_volume between the smallest and largest block drops exactly the smaller ones."""
    pts, disc = slope_case((4.0, 3.0, 6.0))
    allb, log0 = find_blocks(pts, disc, W=16.0, H_max=2.5, min_volume=0)
    v = sorted(b["volume"] for b in allb)
    assert log0[-1]["small_dropped"] == 0 and len(v) >= 2
    cut = (v[0] + v[-1]) / 2
    kept, log = find_blocks(pts, disc, W=16.0, H_max=2.5, min_volume=cut)
    small = [x for x in v if x < cut]
    assert len(kept) == len(v) - len(small) and log[-1]["small_dropped"] == len(small)
    assert abs(log[-1]["small_volume"] - sum(small)) < 1e-9 and [b["id"] for b in kept] == list(range(len(kept)))


def test_budget_none_never_splits_any_value_accepted():
    """U73: window_budget_s=None -> no window over budget nor split for time; a large value gives the same blocks."""
    pts, disc = slope_case((4.0, 3.0, 6.0))
    blocks, log = find_blocks(pts, disc, W=16.0, H_max=2.5, window_budget_s=None)
    assert blocks and not any(e.get("over_budget") or "split" in e for e in log)
    same, _ = find_blocks(pts, disc, W=16.0, H_max=2.5, window_budget_s=1e6)
    assert sorted(block_faces_key(b, disc) for b in same) == sorted(block_faces_key(b, disc) for b in blocks)


def test_floor_window_over_plane_cap_retried_with_raised_cap(caplog):
    """U76: max_planes 1 splits down to the floor (2 m = W/8); floor windows over the cap are retried with
    floor_max_planes (warned, floor_retry logged) and none is skipped; the default floor cap 120 > 1 is used."""
    pts, disc = slope_case((4.0, 3.0, 6.0))
    with caplog.at_level("WARNING", logger="rock_blocks"):
        _, log = find_blocks(pts, disc, W=16.0, H_max=2.5, max_planes=1, W_max=16.0)
    win = [e for e in log if "window" in e]
    retried = [e for e in win if "floor_retry" in e]
    assert retried and all(e["side"] == 2.0 and "n_planes" in e for e in retried) and "retried with" in caplog.text
    assert not any(e.get("skipped") == "over caps at the minimum size" for e in win)


# ---------------------------------------------------------------- s42 (U75): new core (cut_convex) = old core (LP + Qhull)

def _both_cores(monkeypatch, f):
    out = []
    for fast in (False, True):
        monkeypatch.setattr(rock_blocks, "FAST_CORE", fast)
        out.append(f())
    return out


def _piece_sig(p, disc):
    return block_key(p, disc), sorted(f["label"] for f in p["faces"]), p["volume"]


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_new_core_equals_old_core_random_planes(monkeypatch, seed):
    """Same pieces (block_key, face labels), volumes 1e-9 relative, and same fused blocks with finite facets."""
    rng = np.random.default_rng(seed)
    n = rng.normal(size=(12, 3))
    n /= np.linalg.norm(n, axis=1)[:, None]
    n[n[:, 2] < 0] *= -1
    disc = dict(normals=n, offsets=-(n * rng.uniform(0.5, 2.5, size=(12, 3))).sum(axis=1), set_ids=np.arange(12) % 3)
    dom = convex_from_halfspaces(box_H((0, 0, 0), (3, 3, 3)), labels=[BOX] * 5 + [GROUND])
    old, new = _both_cores(monkeypatch, lambda: subdivide(dom, disc, planes_cutting(dom, disc)))
    assert len(new) == len(old) > 12
    for a, b in zip(sorted(_piece_sig(p, disc) for p in old), sorted(_piece_sig(p, disc) for p in new)):
        assert a[:2] == b[:2] and abs(a[2] - b[2]) <= 1e-9 * a[2]
    assert abs(sum(p["volume"] for p in new) - 27.0) <= 1e-9 * 27
    sq = np.array([[0, 0], [1.5, 0], [1.5, 1.5], [0, 1.5]], float)  # even planes: facet over this xy square only
    disc["polygons"] = [None if i % 2 else np.column_stack([sq, -(sq @ n[i, :2] + disc["offsets"][i]) / n[i, 2]])
                        for i in range(12)]
    b_old, b_new = _both_cores(monkeypatch, lambda: fuse_pieces(subdivide(dom, disc, planes_cutting(dom, disc)), disc))
    assert len(b_old) < len(old) and same_blocks(b_old, b_new, disc)


def test_new_core_equals_old_core_mesh_cut(monkeypatch):
    rng = np.random.default_rng(3)
    xy = rng.uniform(-0.2, 2.2, size=(40, 2))
    V = np.column_stack([xy, 2.5 + 0.3 * np.sin(xy[:, 0]) + 0.1 * rng.normal(size=40)])
    from scipy.spatial import Delaunay
    T = Delaunay(xy).simplices
    piece = convex_from_halfspaces(box_H((0, 0, 0), (2, 2, 3)), labels=[BOX] * 6)
    frame = (np.zeros(3), np.eye(3))
    old, new = _both_cores(monkeypatch, lambda: cut_by_ground_mesh(piece, V, T, frame))
    key = lambda p: (tuple(sorted(f["label"] for f in p["faces"])), round(p["volume"], 6))
    assert len(old) == len(new) > 10
    for a, b in zip(sorted(old, key=key), sorted(new, key=key)):
        assert key(a)[0] == key(b)[0] and abs(a["volume"] - b["volume"]) <= 1e-9 * a["volume"]
        assert np.allclose(a["centroid"], b["centroid"], atol=1e-9)


@pytest.mark.parametrize("t, kept", [(1.5e-4, False), (2.5e-4, True), (5e-5, False)])
def test_cut_convex_sliver_radius(t, kept):
    """Slab of thickness t from a unit cube: inradius t / 2 vs EPS_R = 1e-4 (V/S bounds, then the LP)."""
    cube = convex_from_halfspaces(box_H(), labels=[BOX] * 6)
    lo, hi = clip_mesh_by_plane(cube, [0, 0, 1], -t, label=3)
    assert (lo is not None) == kept and hi is not None
    if kept:
        assert abs(lo["volume"] - t) <= 1e-12 and abs(hi["volume"] - (1 - t)) <= 1e-12


def test_drop_small_blocks_nan_volume_kept_s66():
    """s66: a NaN volume is not 'small' (not counted), so it is kept, also when another block is dropped."""
    bs = [dict(volume=np.nan), dict(volume=1e-6), dict(volume=1.0)]
    kept, log = rock_blocks.drop_small_blocks(bs, 1e-4)
    assert len(kept) == 2 and log["small_dropped"] == 1


def test_same_scale_overlap_keeps_the_better_rank():
    """s80: blocks of one pass that overlap (centroid of one inside the other) keep the first (best rank) only;
    a separate block stays. Boxes A [0,2]^3, B [0.5,2.5]^3 (overlaps A), C [5,6]^3."""
    from rock_blocks import _overlapping, convex_from_halfspaces, halfspaces_from_planes

    def box(lo, hi):
        N = np.repeat(np.eye(3), 2, axis=0)
        p = convex_from_halfspaces(halfspaces_from_planes(N, [-lo, -hi] * 3, [1, -1] * 3), [0, 1, 2, 3, 4, 5])
        return dict(pieces=[p], centroid=p["centroid"])

    best = {"A": (0, box(0.0, 2.0)), "B": (1, box(0.5, 2.5)), "C": (2, box(5.0, 6.0))}
    assert _overlapping(["A", "B", "C"], best) == {"B"}
    assert _overlapping(["B", "A", "C"], best) == {"A"}
    assert _overlapping(["C"], best) == set()
