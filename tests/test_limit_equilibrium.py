"""E5a/E5b limit equilibrium tests (dev/DESIGN_E5.md 6: T1a-c, T2-T6, T10, T12). Pure numpy, no CloudCompare.

Sources (public Rocscience manuals, cached in src-cache/s18): RocPlane Verification Manual 2022 [RPv],
SWedge Verification Manual [SWv]. Each test states its tolerance.
"""

import numpy as np
import pytest

import limit_equilibrium as le
from rock_blocks import BOX, GROUND, convex_from_halfspaces, halfspaces_from_planes
from tests.synthetic import plane_normal


# ------------------------------------------------------------------ T1 Sau Mau Ping ([RPv] P1 pp. 5-9)
SMP = dict(H=60.0, psi_f=50.0, psi_p=35.0, c=0.10, phi=35.0, gamma=0.027, gamma_w=0.01, alpha=0.08)  # MN, m


def test_t1a_sau_mau_ping_no_crack():
    """[RPv] p. 8 (Hoek [PRE] eqs. 1-4): Hw = H -> FS 0.8184254, tolerance 5e-7 (printed digits)."""
    assert le.planar_fs_2d(**SMP, Hw=60.0) == pytest.approx(0.8184254, abs=5e-7)


def test_t1b_sau_mau_ping_crack():
    """[RPv] pp. 8-9: z = 14.0092 m (eq. 6), zw = 0.9 z -> FS 1.0654738, tolerance 5e-7.

    The page prints zw = 16.6082, U = 4.4932, V = 0.6280: U and V are the zw = 0.8 z values; only
    zw = 0.9 z = 12.608 m gives the printed FS (s18 notes.txt, rechecked s20).
    """
    z = le.critical_crack_depth(60.0, 50.0, 35.0)
    assert z == pytest.approx(14.0092, abs=5e-5)
    assert le.planar_fs_2d(**SMP, z=z, zw=0.9 * z) == pytest.approx(1.0654738, abs=5e-7)


# ------------------------------------------------------------------ T2 Watts & West 1985 ([RPv] P8 pp. 45-48)
@pytest.mark.parametrize("c, phi, rocplane, watts_west", [
    (0.0, 20.0, 0.36397, 0.364), (1.1025, 20.0, 0.64361, 0.644), (2.2051, 35.0, 1.25951, 1.260)])
def test_t2_watts_west(c, phi, rocplane, watts_west):
    """psi_f 85, H 95 ft, psi_p 45, dry, no crack, gamma 0.18192 t/ft3 ([RPv] Tables 1.8.1-1.8.3 p. 45, 48).

    Tolerance: RocPlane's 5 printed decimals (5e-6), Watts & West's 3 (5e-4).
    """
    fs = le.planar_fs_2d(95.0, 85.0, 45.0, c, phi, 0.18192, 0.0)
    assert fs == pytest.approx(rocplane, abs=5e-6)
    assert fs == pytest.approx(watts_west, abs=5e-4)


# ------------------------------------------------------------------ T3, T4 Priest 1993 wedges ([SWv] P6, P7)
def priest_wedge(j1, j2, upper, slope, height):
    """Tetrahedral wedge, toe at the origin, labels J1 = 0, J2 = 1, slope and upper faces free.

    SWedge "wedge height" = height of the corner J1 / slope / upper face above the toe (user answer U50),
    checked by the published volumes of both problems (1e-3).
    """
    N = np.array([plane_normal(*j1), plane_normal(*j2), plane_normal(*slope), plane_normal(*upper)])
    def build(h):
        D = np.array([0.0, 0.0, 0.0, -N[3, 2] * h])
        return convex_from_halfspaces(halfspaces_from_planes(N, D, [1, 1, -1, -1]), [0, 1, GROUND, GROUND])
    unit = build(1.0)
    H = unit["halfspaces"] / np.linalg.norm(unit["halfspaces"][:, :3], axis=1)[:, None]
    on = np.abs(unit["vertices"] @ H[:, :3].T + H[:, 3]) < 1e-9
    corner = unit["vertices"][on[:, 0] & on[:, 2] & on[:, 3]]
    assert len(corner) == 1
    return build(height / corner[0, 2])


def _check(block, published, gamma, water, props, external=()):
    V, A1, A2, N1, N2, D, FS, mode, faces = published
    f = {x["label"]: x["area"] for x in le.contact_faces(block)}
    assert block["volume"] == pytest.approx(V, rel=1e-3)
    assert f[0] == pytest.approx(A1, rel=1e-3) and f[1] == pytest.approx(A2, rel=1e-3)
    L = le.loads(block, gamma, water=water, external=external)
    r = le.factor_of_safety(block, L["A"], props)
    assert r["mode"] == mode and r["faces"] == faces
    assert r["N"] == pytest.approx([N1, N2], abs=1.0)  # printed to 1 kN
    assert r["D"] == pytest.approx(D, abs=1.0)
    assert r["FS"] == pytest.approx(FS, abs=1e-4)  # printed to 4 decimals
    return r


def test_t3_priest_double_face():
    """[SWv] P6 pp. 34-37 (tables checked on the page image p. 34, s20): J1 47/203 c 10 kPa phi 40,
    J2 52/287 c 20 kPa phi 35, upper 5/225, slope 60/230, height 6.7978 m, gamma 26, u 5 / 15 kPa,
    180 kN at 168/70. Published: V 45.201, A 41.147 / 20.428, N 407 / 251 kN, D 893 kN, R 1337 kN,
    FS 1.4966, sliding on joints 1&2."""
    b = priest_wedge((47, 203), (52, 287), (5, 225), (60, 230), 6.7978)
    r = _check(b, (45.201, 41.147, 20.428, 407, 251, 893, 1.4966, "double", (0, 1)), 26.0, {0: 5.0, 1: 15.0},
               {0: (40.0, 10.0), 1: (35.0, 20.0)}, [180.0 * le.line_vector(168, 70)])
    assert r["R"] == pytest.approx(1337, abs=1.0)


def test_t4_priest_single_face():
    """[SWv] P7 pp. 38-41 (orientations read on the page image p. 38, s20: J1 74/065, J2 41/186,
    bench 11/122, slope 65/134; c 15 / 5 kPa, phi 32 / 40): height 6.8471 m, gamma 25, u 25 / 15 kPa.
    Published: V 81.741, A 34.393 / 56.613, N 0 / 793 kN, D 1117 kN, R 949 kN, FS 0.8493, sliding on J2."""
    b = priest_wedge((74, 65), (41, 186), (11, 122), (65, 134), 6.8471)
    r = _check(b, (81.741, 34.393, 56.613, 0, 793, 1117, 0.8493, "single", (1,)), 25.0, {0: 25.0, 1: 15.0},
               {0: (32.0, 15.0), 1: (40.0, 5.0)})
    assert r["R"] == pytest.approx(949, abs=1.0)


# ------------------------------------------------------------------ T10 seismic worst direction
def planar_prism(H=60.0, psi_f=50.0, psi_p=35.0, dipdir=180.0, width=1.0, crack=None):
    """Sau Mau Ping prism: base joint (label 0), slope face, flat top at H, vertical free sides `width` apart.
    crack: horizontal distance behind the crest of a vertical tension crack (joint face, label 1)."""
    s = np.radians(dipdir)
    side = np.array([np.cos(s), -np.sin(s), 0.0])  # horizontal, along strike
    N = [plane_normal(psi_p, dipdir), plane_normal(psi_f, dipdir), [0, 0, 1], side, side]
    D, sides, labels = [0.0, 0.0, -H, width / 2, -width / 2], [1, -1, -1, 1, -1], [0, GROUND, GROUND, BOX, BOX]
    if crack is not None:
        N.append(plane_normal(90.0, dipdir))
        D.append(H / np.tan(np.radians(psi_f)) + crack)
        sides.append(1)
        labels.append(1)
    return convex_from_halfspaces(halfspaces_from_planes(np.array(N), np.array(D), sides), labels)


@pytest.mark.parametrize("dipdir", [180.0, 63.0])
def test_t10_seismic_worst_direction(dipdir):
    """Worst horizontal azimuth = base dip direction (+-0.5 deg) and FS = [PRE] eq. 1 with alpha = kh,
    dry, no crack (planar_fs_2d, 1e-6 relative: 1 m prism, free vertical sides)."""
    b = planar_prism(dipdir=dipdir)
    gamma, kh, props = 27.0, 0.1, {0: (35.0, 100.0)}
    L = le.loads(b, gamma)
    static = le.factor_of_safety(b, L["A"], props)
    assert static["mode"] == "single"
    assert static["FS"] == pytest.approx(le.planar_fs_2d(60, 50, 35, 100, 35, gamma, 0.0), rel=1e-6)
    fs, trend, kv = le.worst_seismic(b, L["A"], L["weight"], props, kh)
    assert abs((trend - dipdir + 180) % 360 - 180) <= 0.5
    assert fs["FS"] == pytest.approx(le.planar_fs_2d(60, 50, 35, 100, 35, gamma, 0.0, alpha=kh), rel=1e-6)


def test_lifting_and_held():
    """Mode edge cases: force pulling off the base -> lifting, FS 0; force into the base -> no mode, FS inf."""
    b = planar_prism()
    assert le.factor_of_safety(b, [0, 0, 100.0], {0: (35.0, 0.0)})["FS"] == 0.0
    m = le.contact_faces(b)[0]["m"]
    assert le.factor_of_safety(b, -100.0 * m, {0: (35.0, 0.0)})["FS"] == np.inf


def test_t3_on_fused_block():
    """s23: E5 takes the E3 Block dict (DESIGN_E5 1); a fuse_pieces Block gives the [SWv] P6 values too."""
    from rock_blocks import fuse_pieces
    b = fuse_pieces([priest_wedge((47, 203), (52, 287), (5, 225), (60, 230), 6.7978)], {})[0]
    _check(b, (45.201, 41.147, 20.428, 407, 251, 893, 1.4966, "double", (0, 1)), 26.0, {0: 5.0, 1: 15.0},
           {0: (40.0, 10.0), 1: (35.0, 20.0)}, [180.0 * le.line_vector(168, 70)])


def test_worst_seismic_refines_each_kv_sign(monkeypatch):
    """s23: kv > 0 coarse/refined minimum 1.0 at 100 deg; kv < 0 minimum 0.99 at 202.5 deg (between coarse
    points, where it is 1.015). The refine of kv < 0 must be around 202.5, not 100: FS 0.99 (exact)."""
    def fake_fs(block, A, props):
        t = np.degrees(np.arctan2(A[0], A[1])) % 360.0
        fs = 1.0 + 0.001 * abs(t - 100.0) if A[2] > 0 else 0.99 + 0.01 * abs(t - 202.5)
        return dict(FS=fs)
    monkeypatch.setattr(le, "factor_of_safety", fake_fs)
    fs, trend, kv = le.worst_seismic(None, np.zeros(3), 1.0, {}, kh=1.0, kv=0.5)
    assert fs["FS"] == pytest.approx(0.99, abs=1e-9) and trend == pytest.approx(202.5, abs=1e-6) and kv == -0.5


# ------------------------------------------------------------------ E5b water (DESIGN_E5 2, 6)
def _crack_distance(H, psi_f, psi_p, z):
    """Horizontal distance behind the crest of a vertical crack of depth z (upper slope flat)."""
    return (H - z) / np.tan(np.radians(psi_p)) - H / np.tan(np.radians(psi_f))


def _fs_3d(b, gamma, props, water, **kw):
    return le.factor_of_safety(b, le.loads(b, gamma, water=water, **kw)["A"], props)["FS"]


@pytest.mark.parametrize("fused", [False, True])
def test_t1c_sau_mau_ping_prism(fused):
    """1 m prism through rock_blocks + "hoek_bray" water + seismic 0.08 out of the slope = [RPv] P1 FS
    0.8184254 (Hw = H) and 1.0654738 (crack z = 14.0092, zw = 0.9 z), 5e-7; also on a fuse_pieces Block."""
    from rock_blocks import fuse_pieces
    z = le.critical_crack_depth(60.0, 50.0, 35.0)
    for crack, fill, published in ((None, 1.0, 0.8184254), (_crack_distance(60, 50, 35, z), 0.9, 1.0654738)):
        b = planar_prism(crack=crack, dipdir=63.0)
        if fused:
            b = fuse_pieces([b], {})[0]
        w = le.water_forces(b, fill=fill, gamma_w=10.0, crack=None if crack is None else 1)
        fs = _fs_3d(b, 27.0, {0: (35.0, 100.0)}, w, seismic=(0.08, 0.0, 63.0))
        assert fs == pytest.approx(published, abs=5e-7)


def test_t5_kliche_planar_bolt():
    """[RPv] P7 pp. 40-43 (tables read on the page image p. 41, s26): slope 50, H 30 m, plane 35, upper 0,
    vertical crack 9 m behind the crest, c 7 t/m2, phi 30, gamma 2.79, gw 0.981 t/m3, crack 51 % full
    (peak at the crack base), seismic 0.10 g, external 37 t/m at 90 deg, active bolt 111 t/m at 30 deg.
    Angles per [RPt] 2.2-2.4 figures pp. 13-14 (page image): external delta and bolt Delta_a below the
    horizontal, bolt pointing into the slope; seismic horizontal out of the slope. Units t, m.
    Published FS 1.22233 / 1.50059 (printed 5 decimals, 5e-6). External force up instead gives 1.2626."""
    b = planar_prism(30.0, 50.0, 35.0, dipdir=0.0, crack=9.0)
    w = le.water_forces(b, fill=0.51, gamma_w=0.981, crack=1)
    kw = dict(seismic=(0.10, 0.0, 0.0), external=[37.0 * le.line_vector(0.0, 90.0)])
    assert _fs_3d(b, 2.79, {0: (30.0, 7.0)}, w, **kw) == pytest.approx(1.22233, abs=5e-6)
    kw["external"].append(111.0 * le.line_vector(180.0, 30.0))
    assert _fs_3d(b, 2.79, {0: (30.0, 7.0)}, w, **kw) == pytest.approx(1.50059, abs=5e-6)


def test_t6_priest_planar_crack():
    """[RPv] P6 pp. 35-38 (tables read on the page image p. 36, s26): plane 30, H 30 m, slope 60, upper 0,
    vertical crack 8.660 m behind the crest (z = 15 m), c 2 t/m2, phi 30, gamma 2.5, gw 0.981, 25 % full,
    peak at the crack base. Published 1.04898 (RocPlane, 5e-6) = Priest 1.049 (5e-4), 2D helper and 3D prism."""
    assert le.planar_fs_2d(30, 60, 30, 2, 30, 2.5, 0.981, z=15.0, zw=3.75) == pytest.approx(1.04898, abs=5e-6)
    b = planar_prism(30.0, 60.0, 30.0, crack=8.660)
    fs = _fs_3d(b, 2.5, {0: (30.0, 2.0)}, le.water_forces(b, fill=0.25, gamma_w=0.981, crack=1))
    assert fs == pytest.approx(1.04898, abs=5e-6) and fs == pytest.approx(1.049, abs=5e-4)


def _quadrature(polys, u, n=200):
    """Brute check: centroid rule on n^2 sub-triangles of each fan triangle (1.2e5 points for a quad)."""
    i, j = np.meshgrid(np.arange(n), np.arange(n))
    up = (i + j) < n
    ab = np.vstack([np.c_[i[up] + 1 / 3, j[up] + 1 / 3], np.c_[i[(i + j) < n - 1] + 2 / 3, j[(i + j) < n - 1] + 2 / 3]]) / n
    total = 0.0
    for P in polys:
        for k in range(1, len(P) - 1):
            e1, e2 = P[k] - P[0], P[k + 1] - P[0]
            pts = P[0] + ab[:, :1] * e1 + ab[:, 1:] * e2
            total += 0.5 * np.linalg.norm(np.cross(e1, e2)) * u(pts[:, 2]).mean()
    return total


def test_t12_water_methods():
    """T12: hydrostatic exact integral = brute quadrature (1e-4 relative); hoek_bray planar = [PRE] eqs. 4,
    10, 11 (1e-9); hydrostatic = 2x eq. 4 on a planar block; wedge = (1/6) p^3 gw Hw per unit area [SWt] p. 8;
    "constant" by label and by set."""
    gw = 9.81
    b = priest_wedge((47, 203), (52, 287), (5, 225), (60, 230), 6.7978)
    faces = le.contact_faces(b)
    zs = b["vertices"][:, 2]
    zw = zs.min() + 0.6 * (zs.max() - zs.min())
    w = le.water_forces(b, "hydrostatic", fill=0.6, gamma_w=gw)
    for f in faces:
        ref = _quadrature(f["polygons"], lambda z: gw * np.maximum(0.0, zw - z))
        assert w[f["label"]] * f["area"] == pytest.approx(ref, rel=1e-4)
    # wedge pyramid: Hw = height of the line of intersection (toe at the origin, top = highest shared vertex)
    on = [np.abs(b["vertices"] @ (h[:3] / np.linalg.norm(h[:3])) + h[3] / np.linalg.norm(h[:3])) < 1e-9
          for h in b["halfspaces"][:2]]
    Hw = np.ptp(b["vertices"][on[0] & on[1]][:, 2])
    assert Hw > 1.0
    w = le.water_forces(b, fill=0.7, gamma_w=gw)
    assert w == pytest.approx({0: 0.7 ** 3 * gw * Hw / 6, 1: 0.7 ** 3 * gw * Hw / 6}, rel=1e-9)
    # planar, per metre ([PRE] eqs. 4, 10, 11)
    H, pf, pp = 60.0, 50.0, 35.0
    b = planar_prism(H, pf, pp)
    A = H / np.sin(np.radians(pp))
    for fill in (0.3, 1.0):
        u = le.water_forces(b, fill=fill, gamma_w=gw)[0] * A
        assert u == pytest.approx(gw * (fill * H) ** 2 / (4 * np.sin(np.radians(pp))), rel=1e-9)
    assert le.water_forces(b, "hydrostatic", fill=1.0, gamma_w=gw)[0] * A == pytest.approx(
        gw * H ** 2 / (2 * np.sin(np.radians(pp))), rel=1e-9)
    z = 14.0
    b = planar_prism(H, pf, pp, crack=_crack_distance(H, pf, pp, z))
    w = le.water_forces(b, fill=0.5, gamma_w=gw, crack=1)
    zw, A = 0.5 * z, (H - z) / np.sin(np.radians(pp))
    assert w[0] * A == pytest.approx(0.5 * gw * zw * A, rel=1e-9)
    assert w[1] * z == pytest.approx(0.5 * gw * zw ** 2, rel=1e-9)
    assert le.water_forces(b, "constant", pressures={0: 5.0}) == {0: 5.0, 1: 0.0}
    assert le.water_forces(b, "constant", pressures={7: 3.0}, set_ids=[7, 8]) == {0: 3.0, 1: 0.0}
    with pytest.raises(ValueError):
        le.water_forces(b, "nope")


def test_auto_tension_crack_face(caplog):
    """U64/U65: the vertical back joint of a planar prism is found as the crack (same water as crack=1, exact);
    the user override wins (crack=None = no crack); a wedge without steep back face gets no crack (logged)."""
    import logging
    caplog.set_level(logging.INFO, logger="limit_equilibrium")
    b = planar_prism(crack=_crack_distance(60.0, 50.0, 35.0, 14.0))
    auto = le.water_forces(b, fill=0.5)
    assert auto == le.water_forces(b, fill=0.5, crack=1)
    assert "face 1 chosen automatically" in caplog.text
    over = le.water_forces(b, fill=0.5, crack=None)
    assert over[0] != pytest.approx(auto[0])  # override honoured: no crack face, read as a 2-joint block
    assert "set by the user" in caplog.text
    w = priest_wedge((47, 203), (52, 287), (5, 225), (60, 230), 6.7978)
    assert le.find_crack_face(le.contact_faces(w)) is None
    assert "no crack" in caplog.text
    assert le.find_crack_face(le.contact_faces(planar_prism())) is None  # base only
