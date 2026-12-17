"""Known-answer tests of rock_blocks.py geometry primitives (dev/DESIGN_E3.md section 6, tests 1-2).

Tolerances: volumes and centroids 1e-9 (absolute, sizes ~1-10 m) against analytic values and
scipy ConvexHull.volume; polygon areas 1e-12.
"""

import numpy as np
import pytest
from scipy.spatial import ConvexHull

from rock_blocks import (BOX, chebyshev_centre, clip_mesh_by_plane, clip_polygon,
                         convex_from_halfspaces, halfspaces_from_planes, polyhedron_volume)
from tests.synthetic import key_block, plane_normal

TOL = 1e-9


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
