"""Tests of facet_export.py (SPEC E1) on synthetic facets with known answers.

Tolerances: exact geometry 1e-6 relative; roughness std of a plane with Gaussian noise sigma
within 5 % of sigma (5000 points: the std estimate has a relative standard error ~ 1/sqrt(2N) = 1 %).
"""

import csv

import numpy as np
import pytest

from facet_export import CSV_COLUMNS, export_facets, mesh_points, strike_dip_vectors
from stereonet import f_vnorm2clar_v02
from tests.synthetic import plane_normal

DIP, DIPDIR = 35.0, 120.0
A, B = 4.0, 2.5  # strike length, down-dip length (m)


def rect_grid(a=A, b=B, step=0.1, noise=0.0, seed=0):
    """Regular grid on an a x b rectangle of the plane (DIP, DIPDIR), corners included."""
    s, d = strike_dip_vectors(DIP, DIPDIR)
    u, v = np.meshgrid(np.linspace(0, a, round(a / step) + 1), np.linspace(0, b, round(b / step) + 1))
    pts = np.array([10.0, 20.0, 5.0]) + u.reshape(-1, 1) * s + v.reshape(-1, 1) * d
    if noise:
        pts += np.random.default_rng(seed).normal(0, noise, len(pts))[:, None] * plane_normal(DIP, DIPDIR)
    return pts


def info_of(dip=DIP, dipdir=DIPDIR):
    return {"normal": tuple(plane_normal(dip, dipdir)), "dip": dip, "dipdir": dipdir}


def read_dxf(path):
    """Tiny DXF reader: list of (group code, value) pairs."""
    lines = open(path, encoding="ascii").read().splitlines()
    return [(int(lines[i]), lines[i + 1]) for i in range(0, len(lines) - 1, 2)]


def test_strike_dip_vectors_match_dsepy_convention():
    s, d = strike_dip_vectors(DIP, DIPDIR)
    n = plane_normal(DIP, DIPDIR)
    assert abs(s @ n) < 1e-12 and abs(d @ n) < 1e-12 and abs(s @ d) < 1e-12
    dipdir, dip = f_vnorm2clar_v02(n)
    assert np.allclose([dipdir[0], dip[0]], [DIPDIR, DIP])
    assert np.isclose(np.degrees(np.arcsin(-d[2])), DIP)  # down-dip plunges by the dip


@pytest.mark.parametrize("mode", ["points", "planar"])
def test_rectangle_exact_metrics(tmp_path, mode):
    pts = rect_grid()
    csv_path, rows = export_facets([("J_1", "CL_3", pts, info_of())], tmp_path, mode=mode)
    r = rows[0]
    for key, want in (("area_m2", A * B), ("L_strike_m", A), ("L_dip_m", B), ("L_max_m", np.hypot(A, B))):
        assert r[key] == pytest.approx(want, rel=1e-6), key
    assert r["roughness_std_m"] < 1e-9 and r["roughness_p2v_m"] < 1e-9
    assert (r["dip"], r["dip_dir"], r["n_points"]) == (DIP, DIPDIR, len(pts))
    assert np.allclose([r["cx"], r["cy"], r["cz"]], pts.mean(axis=0))


def test_dsepy_facet_polygon_is_used(tmp_path):
    facet = {"vertices": np.array([[0, 0, 0], [2, 0, 0], [2, 3, 0], [0, 3, 0]], float),
             "triangles": np.array([[0, 1, 2], [0, 2, 3]])}
    _, rows = export_facets([("J_2", "CL_1", rect_grid(), info_of(), facet)], tmp_path, mode="planar")
    assert rows[0]["area_m2"] == pytest.approx(6.0, rel=1e-12)


def test_trimming_removes_bay():
    """An L-shaped grid: Delaunay fills the notch, trimming must cut it back to 3 squares."""
    g = np.array([(x, y) for x in np.arange(0, 2.01, 0.1) for y in np.arange(0, 2.01, 0.1)
                  if not (x > 1.05 and y > 1.05)])
    pts = np.column_stack([g, np.zeros(len(g))])
    v, t = mesh_points(pts)
    p = v[t]
    area = 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum()
    # 2x2 square minus the 1x1 notch = 3.0; untrimmed hull = 3.5. A few short-edged triangles
    # (edges <= 3 x 0.1 m) may stay in the inner corner: allow 0.05 m2.
    assert 3.0 <= area < 3.05


@pytest.mark.parametrize("n, keep", [(200, 0.85), (5000, 0.95)])
def test_trimming_keeps_random_points(n, keep):
    """Uniform random points (no holes): the trimmed mesh keeps most of the convex hull area."""
    from scipy.spatial import ConvexHull
    from facet_export import triangle_areas
    for seed in range(5):
        xy = np.random.default_rng(seed).uniform(0, 10, (n, 2))
        area = triangle_areas(*mesh_points(np.column_stack([xy, np.zeros(n)]))).sum()
        assert area >= keep * ConvexHull(xy).volume


def test_noisy_plane_roughness(tmp_path):
    sigma = 0.01
    rng = np.random.default_rng(1)
    s, d = strike_dip_vectors(DIP, DIPDIR)
    uv = rng.uniform(0, 5, (5000, 2))
    pts = uv[:, :1] * s + uv[:, 1:] * d + rng.normal(0, sigma, (5000, 1)) * plane_normal(DIP, DIPDIR)
    _, rows = export_facets([("J_1", "CL_1", pts, info_of())], tmp_path)
    assert rows[0]["roughness_std_m"] == pytest.approx(sigma, rel=0.05)
    assert 6 * sigma < rows[0]["roughness_p2v_m"] < 10 * sigma  # range of 5000 normal draws ~ 7.4 sigma


def test_csv_and_dxf_round_trip(tmp_path):
    pts = rect_grid(step=0.5)
    csv_path, rows = export_facets([("J_1", "CL_3", pts, info_of()), ("J_2", "CL_1", pts, info_of(60, 10))],
                                   tmp_path)
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        got = list(reader)
    assert reader.fieldnames == CSV_COLUMNS
    assert [g["file"] for g in got] == ["J_1_CL_3.dxf", "J_2_CL_1.dxf"]
    assert float(got[1]["dip"]) == 60.0 and float(got[0]["area_m2"]) == pytest.approx(A * B, rel=1e-6)

    pairs = read_dxf(tmp_path / "J_1_CL_3.dxf")
    assert pairs[-1] == (0, "EOF")
    assert (0, "APPID") in pairs and pairs[pairs.index((0, "APPID")) + 1] == (2, "DSEPY")
    faces = [i for i, p in enumerate(pairs) if p == (0, "3DFACE")]
    assert len(faces) > 0
    # Sum of face areas read back = area in the CSV.
    area = 0.0
    for i in faces:
        ent = dict(pairs[i + 1:i + 15])
        p = np.array([[float(ent[10 * g + k]) for g in (1, 2, 3)] for k in range(3)])
        area += 0.5 * np.linalg.norm(np.cross(p[1] - p[0], p[2] - p[0]))
        assert ent[8] == "J_1"
    assert area == pytest.approx(A * B, rel=1e-9)
    # XDATA of the first face: app, set, facet, and dip followed by its real value.
    i = pairs.index((1001, "DSEPY"))
    xd = pairs[i:faces[1]]
    assert (1000, "set=J_1") in xd and (1000, "facet=CL_3") in xd
    k = xd.index((1000, "dip"))
    assert xd[k + 1][0] == 1040 and float(xd[k + 1][1]) == DIP


def test_dxf_opens_with_ezdxf(tmp_path):
    ezdxf = pytest.importorskip("ezdxf")
    export_facets([("J_1", "CL_3", rect_grid(step=0.5), info_of())], tmp_path)
    doc = ezdxf.readfile(tmp_path / "J_1_CL_3.dxf")
    faces = doc.modelspace().query("3DFACE")
    assert len(faces) > 0 and faces[0].dxf.layer == "J_1"
    assert faces[0].has_xdata("DSEPY")


@pytest.mark.parametrize("mode", ["points", "planar"])
def test_degenerate_facet_is_skipped_not_fatal(tmp_path, mode):
    """Collinear points (>= 3, so gather_facets keeps them) have no surface: skipped, the others export."""
    line = np.outer(np.linspace(0, 1, 5), [1.0, 2.0, 0.0])
    csv_path, rows = export_facets([("J_1", "CL_1", line, info_of()), ("J_1", "CL_2", rect_grid(step=0.5), info_of())],
                                   tmp_path, mode=mode)
    assert [r["facet"] for r in rows] == ["CL_2"]
    assert not (tmp_path / "J_1_CL_1.dxf").exists()
    with open(csv_path, newline="") as f:
        assert [r["file"] for r in csv.DictReader(f)] == ["J_1_CL_2.dxf"]
