"""E5a limit equilibrium tests (dev/DESIGN_E5.md 6: T1a-b, T2, T3, T4, T10). Pure numpy, no CloudCompare.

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

    SWedge "wedge height" is read as the height of the corner J1 / slope / upper face above the toe:
    own inference, checked by the published volumes of both problems (1e-3).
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
def planar_prism(H=60.0, psi_f=50.0, psi_p=35.0, dipdir=180.0, width=1.0):
    """Sau Mau Ping prism: base joint (label 0), slope face, flat top at H, vertical free sides `width` apart."""
    s = np.radians(dipdir)
    side = np.array([np.cos(s), -np.sin(s), 0.0])  # horizontal, along strike
    N = np.array([plane_normal(psi_p, dipdir), plane_normal(psi_f, dipdir), [0, 0, 1], side, side])
    D = np.array([0.0, 0.0, -H, width / 2, -width / 2])
    return convex_from_halfspaces(halfspaces_from_planes(N, D, [1, -1, -1, 1, -1]), [0, GROUND, GROUND, BOX, BOX])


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
