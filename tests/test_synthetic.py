"""Checks that tests/synthetic.py clouds match their own known answers.

Planes are fitted the way DSEPy does it (SVD of the centred points, `stereonet.py`
compute_cluster_planes) and turned into (dip direction, dip) with DSEPy's own
`stereonet.f_vnorm2clar_v02`. Tolerances: 1e-6 deg / 1e-6 m without noise;
1 deg / 0.05 m with 2 cm point noise.
"""

import numpy as np
import pytest
from scipy.spatial import ConvexHull

from stereonet import f_vnorm2clar_v02
from tests.synthetic import (key_block, line_orientation, planar_slope, plane_normal,
                             save_xyz, toppling_column, wedge)


def fit_normal(pts):
    """Upward unit normal of the best-fit plane (SVD, as in stereonet.py)."""
    n = np.linalg.svd(pts - pts.mean(axis=0), full_matrices=False)[2][-1]
    return n if n[2] >= 0 else -n


def angle_deg(n1, n2):
    """Angle between two plane normals (sign ignored)."""
    return np.degrees(np.arccos(np.clip(abs(np.dot(n1, n2)), 0.0, 1.0)))


@pytest.mark.parametrize("dip,dipdir", [(10, 0), (45, 90), (60, 160), (80, 300), (89, 359)])
def test_plane_normal_matches_dsepy_convention(dip, dipdir):
    dd, d = f_vnorm2clar_v02(plane_normal(dip, dipdir))
    assert d[0] == pytest.approx(dip, abs=1e-9)
    assert dd[0] == pytest.approx(dipdir, abs=1e-9)


@pytest.mark.parametrize("noise,tol_deg,tol_m", [(0.0, 1e-6, 1e-6), (0.02, 1.0, 0.05)])
def test_planar_slope_sets_and_spacing(noise, tol_deg, tol_m):
    xyz, nrm, ans = planar_slope(noise=noise, normal_noise_deg=2.0 * (noise > 0), seed=1)
    label, plane = ans["label"], ans["plane"]
    face = fit_normal(xyz[label == -1])
    assert angle_deg(face, plane_normal(ans["face"]["dip"], ans["face"]["dipdir"])) < tol_deg
    for k, s in enumerate(ans["sets"]):
        n_true = plane_normal(s["dip"], s["dipdir"])
        offsets = []
        for j in np.unique(plane[label == k]):
            pts = xyz[(label == k) & (plane == j)]
            n = fit_normal(pts)
            dd, d = f_vnorm2clar_v02(n)
            assert d[0] == pytest.approx(s["dip"], abs=tol_deg)
            assert (dd[0] - s["dipdir"] + 180) % 360 - 180 == pytest.approx(0, abs=tol_deg)
            offsets.append(pts.mean(axis=0) @ n_true)
        assert np.diff(offsets) == pytest.approx(s["spacing"], abs=tol_m)
    # given normals are the set normals (noise-free case) or close to them
    for k, s in enumerate(ans["sets"]):
        mean_n = nrm[label == k].mean(axis=0)
        assert angle_deg(mean_n / np.linalg.norm(mean_n), plane_normal(s["dip"], s["dipdir"])) < tol_deg


def test_wedge_intersection_line():
    xyz, _, ans = wedge()
    # hand value: apparent dip of a 60 deg plane 45 deg off its dip direction
    assert ans["trend"] == pytest.approx(180.0, abs=1e-9)
    assert ans["plunge"] == pytest.approx(np.degrees(np.arctan(np.tan(np.radians(60)) * np.cos(np.radians(45)))), abs=1e-9)
    na, nb = fit_normal(xyz[ans["label"] == 0]), fit_normal(xyz[ans["label"] == 1])
    trend, plunge = line_orientation(np.cross(na, nb))
    assert trend == pytest.approx(ans["trend"], abs=1e-6)
    assert plunge == pytest.approx(ans["plunge"], abs=1e-6)
    # each face lies on the upper side of the other plane (wedge base)
    assert (xyz[ans["label"] == 0] @ nb).min() > -1e-9
    assert (xyz[ans["label"] == 1] @ na).min() > -1e-9


def test_wedge_noisy_within_one_degree():
    xyz, _, ans = wedge(plane_a=(50.0, 120.0), plane_b=(65.0, 230.0), noise=0.02, seed=3)
    trend, plunge = line_orientation(np.cross(fit_normal(xyz[ans["label"] == 0]),
                                              fit_normal(xyz[ans["label"] == 1])))
    assert (trend - ans["trend"] + 180) % 360 - 180 == pytest.approx(0, abs=1.0)
    assert plunge == pytest.approx(ans["plunge"], abs=1.0)


def test_toppling_column_geometry_and_flag():
    xyz, _, ans = toppling_column()
    base = fit_normal(xyz[ans["label"] == 0])
    dd, d = f_vnorm2clar_v02(base)
    assert (d[0], dd[0]) == pytest.approx((30.0, 180.0), abs=1e-6)
    block = xyz[ans["label"] > 0]
    ax = ans["axes"]
    assert np.ptp(block @ ax["down"]) == pytest.approx(ans["b"], abs=0.01)
    assert np.ptp(block @ ax["normal"]) == pytest.approx(ans["h"], abs=0.01)
    assert ans["topples"]  # b/h = 0.25 < tan 30 = 0.577
    assert not toppling_column(b=3.0, h=4.0)[2]["topples"]  # 0.75 > 0.577


def test_key_block_vertices_volume_and_faces():
    xyz, _, ans = key_block()
    verts = ans["vertices"]
    for i, p in enumerate(ans["planes"]):
        n = plane_normal(p["dip"], p["dipdir"])
        on = [j for j in range(4) if j != i]
        assert verts[on] @ n == pytest.approx(np.full(3, n @ np.asarray(p["point"])), abs=1e-9)
        dd, d = f_vnorm2clar_v02(fit_normal(xyz[ans["label"] == i]))
        assert d[0] == pytest.approx(p["dip"], abs=1e-6)
    assert ConvexHull(verts).volume == pytest.approx(ans["volume"], rel=1e-9)
    assert ConvexHull(xyz).volume == pytest.approx(ans["volume"], rel=0.02)  # sampled surface


def test_seeded_and_save_xyz_roundtrip(tmp_path):
    a = planar_slope(noise=0.01, seed=7)
    b = planar_slope(noise=0.01, seed=7)
    assert np.array_equal(a[0], b[0])
    path = tmp_path / "slope.xyz"
    save_xyz(path, a[0], a[1], a[2]["label"])
    assert path.read_text().startswith("//X Y Z Nx Ny Nz Label")
    back = np.loadtxt(path, skiprows=1)
    assert back[:, :3] == pytest.approx(a[0], abs=1e-6)
    assert np.array_equal(back[:, 6].astype(int), a[2]["label"])
