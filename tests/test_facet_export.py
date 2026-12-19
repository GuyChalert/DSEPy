"""Tests of facet_export.py (SPEC E1) on synthetic facets with known answers.

Tolerances: exact geometry 1e-6 relative; roughness std of a plane with Gaussian noise sigma
within 5 % of sigma (5000 points: the std estimate has a relative standard error ~ 1/sqrt(2N) = 1 %).
"""

import csv

import ezdxf
import numpy as np
import pytest

from facet_export import (CSV_COLUMNS, export_facet, jrc_barton_amplitude, jrc_tse_cruden, z2_profile,
                          facet_metrics)
from facet_export import export_facets, mesh_points, straight_edge_amplitude, strike_dip_vectors, write_facet_dxf
from stereonet import compute_cluster_convex_facet, f_vnorm2clar_v02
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


def convex(pts, info=None):
    """DSEPy's planar facet (convex shape) of pts on the plane of info."""
    return compute_cluster_convex_facet(pts, np.asarray((info or info_of())["normal"]), "convex")[0]


def faces_by_layer(path):
    """{layer: [(4 x 3 corners, XDATA list or None), ...]} of the 3DFACEs of a DXF, read with ezdxf."""
    out = {}
    for f in ezdxf.readfile(path).modelspace().query("3DFACE"):
        xd = [tuple(t) for t in f.get_xdata("DSEPY")] if f.has_xdata("DSEPY") else None
        out.setdefault(f.dxf.layer, []).append((np.array([f.dxf.get(f"vtx{i}") for i in range(4)]), xd))
    return out


def _own_write_facet_dxf(path, vertices, triangles, layer, xdata):
    """The own DXF R12 writer used up to s27 (one file per facet, XDATA on every face), kept here only as
    the reference of the old-vs-new equality test (U2)."""
    pairs = lambda *cv: "".join(f"{c}\n{v}\n" for c, v in cv)
    xd = [(1001, "DSEPY")]
    for key, val in xdata.items():
        if isinstance(val, str) or np.isfinite(val):
            xd += [(1000, f"{key}={val}")] if isinstance(val, str) else [(1000, key), (1040, repr(float(val)))]
    xd = pairs(*xd)
    head = pairs((0, "SECTION"), (2, "HEADER"), (9, "$ACADVER"), (1, "AC1009"), (0, "ENDSEC"),
                 (0, "SECTION"), (2, "TABLES"),
                 (0, "TABLE"), (2, "LTYPE"), (70, 1), (0, "LTYPE"), (2, "CONTINUOUS"), (70, 0),
                 (3, "Solid line"), (72, 65), (73, 0), (40, 0.0), (0, "ENDTAB"),
                 (0, "TABLE"), (2, "LAYER"), (70, 1), (0, "LAYER"), (2, layer), (70, 0), (62, 7),
                 (6, "CONTINUOUS"), (0, "ENDTAB"),
                 (0, "TABLE"), (2, "APPID"), (70, 1), (0, "APPID"), (2, "DSEPY"), (70, 0), (0, "ENDTAB"),
                 (0, "ENDSEC"), (0, "SECTION"), (2, "ENTITIES"))
    vertices = np.asarray(vertices, float)
    with open(path, "w", encoding="ascii", newline="\n") as f:
        f.write(head)
        for t in np.asarray(triangles, int):
            p = vertices[[t[0], t[1], t[2], t[2]]]
            f.write(pairs((0, "3DFACE"), (8, layer),
                          *[(10 * g + i, repr(float(p[i, j]))) for i in range(4) for j, g in enumerate((1, 2, 3))]))
            f.write(xd)
        f.write(pairs((0, "ENDSEC"), (0, "EOF")))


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
    csv_path, rows = export_facets([("J_1", "CL_3", pts, info_of(), convex(pts))], tmp_path, mode=mode)
    r = rows[0]
    for key, want in (("area_m2", A * B), ("L_strike_m", A), ("L_dip_m", B), ("L_max_m", np.hypot(A, B))):
        assert r[key] == pytest.approx(want, rel=1e-6), key
    assert r["roughness_std_m"] < 1e-9 and r["roughness_p2v_m"] < 1e-9 and r["roughness_p2v_nc_m"] < 1e-9
    assert r["jrc_barton_al"] < 1e-6 and r["waviness_i_deg"] < 1e-6  # flat facet -> JRC 0, i 0 (U6/U23, J3)
    assert r["waviness_base_m"] == 1.0
    assert np.isnan(r["jrc_z2_dip"])  # 0.1 m profile step > Z2_STEP_MAX: Tse & Cruden blank (s86 J2)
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
    """One DXF (named as the CSV) with one layer per facet (U5), XDATA once per facet on its first face (U21)."""
    pts = rect_grid(step=0.5)
    csv_path, rows = export_facets([("J_1", "CL_3", pts, info_of()), ("J_2", "CL_1", pts, info_of(60, 10))],
                                   tmp_path)
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        got = list(reader)
    assert reader.fieldnames == CSV_COLUMNS
    assert [(g["file"], g["layer"], g["status"]) for g in got] == [("facets.dxf", "J_1_CL_3", "ok"),
                                                                   ("facets.dxf", "J_2_CL_1", "ok")]
    assert float(got[1]["dip"]) == 60.0 and float(got[0]["area_m2"]) == pytest.approx(A * B, rel=1e-6)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["facets.csv", "facets.dxf"]

    doc = ezdxf.readfile(tmp_path / "facets.dxf")
    assert doc.dxfversion == "AC1009" and "DSEPY" in doc.appids
    layers = faces_by_layer(tmp_path / "facets.dxf")
    assert sorted(layers) == ["J_1_CL_3", "J_2_CL_1"] and all(lay in doc.layers for lay in layers)
    faces = layers["J_1_CL_3"]
    area = sum(0.5 * np.linalg.norm(np.cross(c[1] - c[0], c[2] - c[0])) for c, _ in faces)
    assert area == pytest.approx(A * B, rel=1e-9)  # faces read back = area in the CSV
    assert [xd is not None for _, xd in faces] == [True] + [False] * (len(faces) - 1)
    xd = faces[0][1]
    assert (1000, "set=J_1") in xd and (1000, "facet=CL_3") in xd
    k = xd.index((1000, "dip"))
    assert xd[k + 1] == (1040, DIP)


@pytest.mark.parametrize("mode", ["points", "planar"])
def test_ezdxf_writer_equals_own_writer(tmp_path, mode):
    """U2 old-vs-new: the ezdxf writer gives the same 3DFACE corners (exact) and the same XDATA as the own
    R12 writer, for both mesh modes; only the layout changes (one layer per facet, XDATA once)."""
    pts = rect_grid(step=0.5, noise=0.01)
    row, (layer, verts, tris, xdata) = export_facet(pts, info_of(), "J_1", "CL_3", mode=mode, facet=convex(pts))
    _own_write_facet_dxf(tmp_path / "old.dxf", verts, tris, "J_1", xdata)
    write_facet_dxf(tmp_path / "new.dxf", [(layer, verts, tris, xdata)])
    old, new = faces_by_layer(tmp_path / "old.dxf")["J_1"], faces_by_layer(tmp_path / "new.dxf")[layer]
    assert len(old) == len(new) == len(tris) > 0
    for (c_old, _), (c_new, _) in zip(old, new):
        np.testing.assert_array_equal(c_old, c_new)
    assert new[0][1] == old[0][1] and all(xd == old[0][1] for _, xd in old)


@pytest.mark.parametrize("mode", ["points", "planar"])
def test_degenerate_facet_is_skipped_not_fatal(tmp_path, mode):
    """Collinear points (>= 3, so gather_facets keeps them) have no surface: skipped and listed, the others export."""
    line = np.outer(np.linspace(0, 1, 5), [1.0, 2.0, 0.0])
    good = rect_grid(step=0.5)
    csv_path, rows = export_facets([("J_1", "CL_1", line, info_of(), compute_cluster_convex_facet(line, [0, 0, 1])[1]),
                                    ("J_1", "CL_2", good, info_of(), convex(good))], tmp_path, mode=mode)
    assert [(r["facet"], r["status"][:8]) for r in rows] == [("CL_1", "skipped:"), ("CL_2", "ok")]
    assert sorted(faces_by_layer(tmp_path / "facets.dxf")) == ["J_1_CL_2"]
    with open(csv_path, newline="") as f:
        assert [(r["layer"], r["status"][:8]) for r in csv.DictReader(f)] == [("", "skipped:"), ("J_1_CL_2", "ok")]


def test_nan_or_missing_shape_is_skipped_without_fallback(tmp_path):
    """U32 / U34: NaN values or a failed DSEPy shape -> skipped with the reason, no convex-hull fallback."""
    good = rect_grid(step=0.5)
    nan_pts = good.copy()
    nan_pts[3, 1] = np.nan
    nan_info = {**info_of(), "dip": float("nan")}
    _, rows = export_facets([("J_1", "CL_1", nan_pts, info_of(), convex(good)),
                             ("J_1", "CL_2", good, nan_info, convex(good)),
                             ("J_1", "CL_3", good, info_of(), "Projected points are collinear"),
                             ("J_1", "CL_4", good, info_of(), None),
                             ("J_1", "CL_5", good, info_of(), convex(good))], tmp_path, mode="planar")
    assert [r["status"] for r in rows] == ["skipped: NaN values", "skipped: NaN values",
                                           "skipped: Projected points are collinear",
                                           "skipped: no DSEPy facet shape", "ok"]
    assert sorted(faces_by_layer(tmp_path / "facets.dxf")) == ["J_1_CL_5"]
    with pytest.raises(ValueError):
        export_facets([("J_1", "CL_1", good, info_of())], tmp_path, mode="hull")


def test_z2_profile_hand_values():
    """Saw 0,1,2,1,0 at dx 1: every slope +-1 -> Z2 = 1 (exact). Sine A sin(2 pi x / lam) at dx << lam:
    Z2 -> RMS of the derivative = 2 pi A / (lam sqrt 2) (1e-4 relative, dx = lam / 1000)."""
    assert z2_profile([0, 1, 2, 1, 0], 1.0) == 1.0
    x = np.arange(0, 10, 0.001)
    assert z2_profile(0.01 * np.sin(2 * np.pi * x), 0.001) == pytest.approx(2 * np.pi * 0.01 / np.sqrt(2), rel=1e-4)


def test_jrc_known_values():
    """Tse & Cruden: Z2 0.2 -> 32.2 + 32.47 log10 0.2 = 9.5045 (1e-4); Z2 0.05 -> negative -> 0; Z2 0 -> 0.
    Barton straight edge: a 1.2 mm over 0.1 m -> 400 x 0.012 = 4.8 (1e-9); 1 m, 10 mm -> 450 x 0.01 = 4.5;
    chart point read on Hoek PRE Fig. 6 p. 8: JRC 0.5 line at 10 m <-> 10 mm (+-0.05, reading)."""
    assert jrc_tse_cruden(0.2) == pytest.approx(9.5045, abs=1e-4)
    assert jrc_tse_cruden(0.05) == 0.0 and jrc_tse_cruden(0.0) == 0.0
    assert jrc_barton_amplitude(1.2e-3, 0.1) == pytest.approx(4.8, rel=1e-9)
    assert jrc_barton_amplitude(0.010, 1.0) == pytest.approx(4.5, rel=1e-9)
    assert jrc_barton_amplitude(0.010, 10.0) == pytest.approx(0.5, abs=0.05)


def test_sine_facet_z2_along_dip():
    """Grid 4 x 2.5 m step h 0.05, waviness A sin(2 pi v / lam), A 0.02, lam 1 m, along dip only. Hand Z2 at
    the profile step D = 0.1 m on 2-point cell means: (A / sqrt 2) (2 sin(pi D / lam) / D) cos(pi h / lam)
    = 0.0863; measured within 5 % (median filter and cell binning, own steps U87/U88). JRC from that Z2;
    J3: with a window W longer than the facet (capped at L_dip) the 1 m sine is mostly unevenness: Barton a ~ 2 A
    over L_dip (20 %: the local quadratic over 2.5 m still bends with the wave); with W = 1 m (one wavelength) the local quadratic takes most of it as waviness (U213)."""
    A_, lam = 0.02, 1.0
    pts = rect_grid(step=0.05)
    v = (pts - pts[0]) @ strike_dip_vectors(DIP, DIPDIR)[1]
    pts = pts + (A_ * np.sin(2 * np.pi * v / lam))[:, None] * info_of()["normal"]
    r = facet_metrics(pts, DIP, DIPDIR, *mesh_points(pts), W=10.0)
    D, h = 0.1, 0.05
    z2 = A_ / np.sqrt(2) * 2 * np.sin(np.pi * D / lam) / D * np.cos(np.pi * h / lam)
    assert r["z2_dip"] == pytest.approx(z2, rel=0.05)
    assert np.isnan(r["jrc_z2_dip"])  # step 0.1 m > Z2_STEP_MAX (s86 J2)
    assert r["jrc_barton_al"] == pytest.approx(jrc_barton_amplitude(2 * A_, r["L_dip_m"]), rel=0.2)
    r1 = facet_metrics(pts, DIP, DIPDIR, *mesh_points(pts), W=1.0)
    assert r1["jrc_barton_al"] < 0.5 * jrc_barton_amplitude(2 * A_, 1.0)
    assert r1["waviness_i_deg"] == pytest.approx(np.degrees(np.arctan(2 * 0.8 * A_)), abs=0.2)  # ~80 % of A kept


def test_scattered_cluster_roughness_per_patch_s81():
    """U183: two flat 1 x 1 m patches of one set, 10 m apart and 2 m offset along the normal (one DSE cluster
    on real data). Whole-cluster p2v would be ~2 m and JRC far above 20; per patch both are 0 (1e-9),
    n_patches 2, L_strike still the whole cluster's extent. A sine patch (A 0.2 m, lam 1 m = W): the ~20 % left in
    the residual still gives Barton JRC ~ 450 x 0.08 / 1 = 36 > 20 -> capped at 20, never blank (U201, J3)."""
    g = rect_grid(1.0, 1.0, step=0.05)
    nrm = np.asarray(info_of()["normal"])
    s, d = strike_dip_vectors(DIP, DIPDIR)
    pts = np.vstack([g, g + 10 * s + 2 * nrm])
    r = facet_metrics(pts, DIP, DIPDIR, *mesh_points(g))
    assert r["n_patches"] == 2
    assert r["roughness_p2v_m"] < 1e-9 and r["roughness_p2v_nc_m"] < 1e-9 and r["jrc_barton_al"] < 1e-6
    assert r["L_strike_m"] == pytest.approx(11.0, abs=0.06)
    v = (g - g[0]) @ d
    rough = g + (0.2 * np.sin(2 * np.pi * v))[:, None] * nrm
    r = facet_metrics(rough, DIP, DIPDIR, *mesh_points(g))
    assert r["n_patches"] == 1 and r["jrc_barton_al"] == 20.0
    assert r["z2_dip"] > 0.1


def test_straight_edge_amplitude_s86():
    """J1: a straight edge on a sine (amplitude A) rests on two crests: gap 2 A; on a single step of height H
    the edge from the foot to the top corner leaves a gap ~H just before the step; a straight line gives 0 (1e-12)."""
    x = np.linspace(0, 3, 601)
    assert straight_edge_amplitude(x, 0.01 * np.sin(2 * np.pi * x)) == pytest.approx(0.02, rel=1e-3)
    assert straight_edge_amplitude(x, np.where(x < 1.5, 0.0, 0.05)) == pytest.approx(0.05, rel=0.01)
    assert straight_edge_amplitude(x, 0.3 * x) < 1e-12


def test_barton_jrc_per_profile_not_whole_patch_s86():
    """J1 (research_s82 C I1): a flat plane with a gentle bend ACROSS strike (each down-dip profile straight,
    the profiles offset from each other by 0.2 m) had a 3D p2v ~0.2 m and Barton JRC ~ 450 x 0.2 / 2.5 = 36;
    per down-dip profile the straight edge sees no gap: JRC < 0.5. The p2v column still shows the bend."""
    g = rect_grid(step=0.05)
    s, _ = strike_dip_vectors(DIP, DIPDIR)
    u = (g - g[0]) @ s
    pts = g + (0.2 * (u / np.ptp(u)) ** 2)[:, None] * np.asarray(info_of()["normal"])
    r = facet_metrics(pts, DIP, DIPDIR, *mesh_points(g))
    assert r["roughness_p2v_nc_m"] > 0.02 and r["jrc_barton_al"] < 1.0  # J3: 1 m pieces, was < 0.5 over 2.5 m


def test_jrc_noise_floor_and_z2_fine_step_s86():
    """J2 (C I3): uniform noise +-5 mm (std 2.9 mm) on a flat 0.5 x 0.5 m patch at 5 mm spacing:
    filtered noise sigma_f ~ 0.42 x 2.9 mm, jrc_min_detectable = k(L) 3 sigma_f / L ~ 434 x 0.0036 / 0.5 ~ 3
    (between 1.5 and 6: residual std and median efficiency on uniform noise are approximate).
    C I4: at 1 mm spacing the profile step is 2 mm <= Z2_STEP_MAX, so the sine's Tse & Cruden JRC is given."""
    rng = np.random.default_rng(0)
    g = rect_grid(0.5, 0.5, step=0.005)
    nrm = np.asarray(info_of()["normal"])
    r = facet_metrics(g + rng.uniform(-0.005, 0.005, len(g))[:, None] * nrm, DIP, DIPDIR, *mesh_points(g))
    assert 1.5 < r["jrc_min_detectable"] < 6
    g = rect_grid(0.05, 0.05, step=0.001)
    v = (g - g[0]) @ strike_dip_vectors(DIP, DIPDIR)[1]
    r = facet_metrics(g + (0.0005 * np.sin(2 * np.pi * v / 0.02))[:, None] * nrm, DIP, DIPDIR, *mesh_points(g))
    assert r["jrc_z2_dip"] == pytest.approx(jrc_tse_cruden(r["z2_dip"])) and r["jrc_z2_dip"] > 0


def test_profile_waviness_split_j3():
    """1l-J3 (DESIGN_J3 §3): long wave lam 4 m, A 0.2 m + unevenness lam 0.1 m, A 1 mm, W 1 m, 12 m profile.
    Residual = the short wave: JRC of a = 2 mm over 1 m (10 %). i: on each 1 m piece where the long wave rises,
    arctan(rise / 1 m) by hand from the long sine (median, 0.5 deg); falling pieces ignored. Flat: JRC 0, i 0."""
    from facet_export import profile_jrc_waviness
    v = np.linspace(0, 12, 6001)
    lw = 0.2 * np.sin(2 * np.pi * v / 4)
    jrcs, lengths, i = profile_jrc_waviness(v, lw + 0.001 * np.sin(2 * np.pi * v / 0.1), 1.0)
    assert np.median(jrcs) == pytest.approx(jrc_barton_amplitude(0.002, 1.0), rel=0.1)
    e = np.arange(13.0)
    rise = np.diff(0.2 * np.sin(2 * np.pi * e / 4))
    assert i == pytest.approx(np.median(np.degrees(np.arctan(rise[rise > 0]))), abs=0.5)
    jrcs, _, i = profile_jrc_waviness(v, np.zeros_like(v), 1.0)
    assert max(jrcs) < 1e-9 and i == 0.0


def test_waviness_counts_only_rising_against_sliding_j3():
    """Saw teeth of 10 deg, 4 m period, on an 8 m facet, W 1 m: the 1 m pieces rising down-dip (toward the block
    side) give i ~ 10 deg (1 deg: the local quadratic rounds the tooth tips), falling pieces are ignored; a uniform
    ramp is taken by the best-fit plane (i ~ 0)."""
    g = rect_grid(4.0, 8.0, step=0.05)
    s, d = strike_dip_vectors(DIP, DIPDIR)
    up = np.cross(d, s)
    v = (g - g[0]) @ d
    tooth = np.tan(np.radians(10)) * np.minimum(v % 4.0, 4.0 - v % 4.0)  # up 2 m, down 2 m
    r = facet_metrics(g + tooth[:, None] * up, DIP, DIPDIR, *mesh_points(g), W=1.0)
    assert r["waviness_i_deg"] == pytest.approx(10.0, abs=1.0)
    ramp = np.tan(np.radians(10)) * v
    r = facet_metrics(g - ramp[:, None] * up, DIP, DIPDIR, *mesh_points(g), W=1.0)
    assert r["waviness_i_deg"] < 0.5  # best-fit plane takes out a uniform ramp: no waviness either way
    r = facet_metrics(g + tooth[:, None] * up, DIP, DIPDIR, *mesh_points(g), W=2.0)
    assert r["waviness_base_m"] == 2.0
