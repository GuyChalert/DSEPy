"""E5c tests (dev/DESIGN_E5.md 3.2, 4, 5, 6 T8/T9/T11; user answers U10/U24/U25/U44/U46/U51).

Sources: Hoek, Practical Rock Engineering [PRE] (src-cache/s18/hoek_pre_full.pdf), RocPlane Verification
Manual [RPv], Goodman & Bray 1976 (src-cache/s32/gb1976.pdf). Each test states its tolerance.
"""

import logging

import numpy as np
import pytest

import limit_equilibrium as le
from rock_blocks import BOX, GROUND, convex_from_halfspaces, halfspaces_from_planes
from tests.synthetic import plane_normal
from tests.test_limit_equilibrium import planar_prism, priest_wedge


def test_defaults_and_classify():
    """U44: gamma 27 kN/m3 by default; U10/U45: target 1.5, marginal for 1 <= FS < target."""
    b = planar_prism()
    assert le.loads(b)["weight"] == pytest.approx(27.0 * b["volume"], rel=1e-12)
    assert [le.classify(f) for f in (0.99, 1.0, 1.49, 1.5)] == ["unstable", "marginal", "marginal", "stable"]
    assert le.classify(1.2, target=1.2) == "stable"


# ------------------------------------------------------------------ Barton-Bandis (U8, U24, U25)
HOEK_FIG9 = [(0.360, 0.989), (0.720, 1.538), (1.440, 2.476), (2.880, 4.073), (5.759, 6.779), (11.518, 11.344),
             (23.036, 18.973), (46.073, 31.533)]


@pytest.mark.parametrize("sig, tau", HOEK_FIG9)
def test_barton_bandis_hoek_spreadsheet(sig, tau):
    """[PRE] "Shear strength of rock discontinuities" Figure 9 p. 13 (PDF p. 87, page image s32): phi_r 29,
    JRC 16.9, JCS 96 MPa. tau printed to 3 decimals, sigma too: tolerance 2e-3 MPa (dtau/dsigma <= 1.7).
    Caps off except the 70 deg one (SIGNMIN 0.360 is the 70 deg point of the sheet)."""
    phi = le.barton_bandis_phi(sig, 29.0, 16.9, 96.0, ratio_cap=np.inf)
    assert sig * np.tan(np.radians(phi)) == pytest.approx(tau, abs=2e-3)


def test_barton_bandis_caps():
    """U25: JCS/sigma_n capped at 100 (29 + 16.9 x 2 = 62.8 deg at sigma 0.5 MPa, ratio 192), total <= 70 deg,
    waviness i only against the residual angle (1l-J3, ISRM 1978 p. 345-346): max(peak, phi_r + i), both branches
    (exact)."""
    assert le.barton_bandis_phi(0.5, 29.0, 16.9, 96.0) == pytest.approx(62.8, abs=1e-12)
    assert le.barton_bandis_phi(9.6, 29.0, 16.9, 96.0, i=5.0) == pytest.approx(45.9, abs=1e-12)  # peak governs
    assert le.barton_bandis_phi(9.6, 29.0, 16.9, 96.0, i=20.0) == pytest.approx(49.0, abs=1e-12)  # phi_r + i
    assert le.barton_bandis_phi(0.5, 29.0, 20.0, 96.0, i=5.0) == 69.0
    assert le.barton_bandis_phi(0.5, 29.0, 20.0, 96.0, i=50.0) == 70.0
    assert le.barton_bandis_phi(0.0, 29.0, 16.9, 96.0) == pytest.approx(62.8, abs=1e-12)


def test_barton_bandis_fs_and_fallback(caplog):
    """T11: FS on the Sau Mau Ping prism with JRC 10, JCS 20 MPa (JCS/sigma_n about 84, under the cap),
    phi_r 30 = hand computation (1e-9):
    sigma_n = W cos(psi_p) / A, phi = 30 + 10 log10(JCS / sigma_n), FS = W cos tan(phi) / (W sin).
    U24: a set missing JCS falls back to its Mohr-Coulomb (phi, c), is logged and listed in `fallback`."""
    b = planar_prism()
    A = le.loads(b, 27.0)["A"]
    W, p = -A[2], np.radians(35.0)
    area = le.contact_faces(b)[0]["area"]
    sig = W * np.cos(p) / area
    phi = 30.0 + 10.0 * np.log10(20e3 / sig)
    r = le.factor_of_safety(b, A, {0: dict(phi=35.0, c=100.0, phi_r=30.0, jrc=10.0, jcs=20e3)})
    assert r["FS"] == pytest.approx(np.tan(np.radians(phi)) / np.tan(p), rel=1e-9)
    assert r["phi_eff"][0] == pytest.approx(phi, rel=1e-9) and r["fallback"] == ()
    with caplog.at_level(logging.WARNING, logger="limit_equilibrium"):
        r = le.factor_of_safety(b, A, {0: dict(phi=35.0, c=100.0, phi_r=30.0, jrc=10.0, jcs=None)})
    assert r["fallback"] == (0,) and "fallback" in caplog.text
    assert r["FS"] == pytest.approx(le.factor_of_safety(b, A, {0: (35.0, 100.0)})["FS"], rel=1e-12)


# ------------------------------------------------------------------ U51 bolt term in planar_fs_2d
def test_planar_2d_bolt_kliche():
    """[RPv] P7 pp. 40-43 (inputs read on the page image p. 41, s26), now in 2D: crack 9 m behind the crest
    (z from the geometry), zw = 0.51 z, alpha 0.10, vertical external 37 t/m (theta 90), bolt 111 t/m at
    RocPlane plunge 30 deg. Published FS 1.22233 / 1.50059 (5e-6); same as the 3D test T5."""
    H, f, p = 30.0, 50.0, 35.0
    z = H - (9.0 + H / np.tan(np.radians(f))) * np.tan(np.radians(p))
    kw = dict(c=7.0, phi=30.0, gamma=2.79, gamma_w=0.981, z=z, zw=0.51 * z, alpha=0.10)
    assert le.planar_fs_2d(H, f, p, T=37.0, theta=90.0, **kw) == pytest.approx(1.22233, abs=5e-6)
    assert le.planar_fs_2d(H, f, p, T=[37.0, 111.0], theta=[90.0, 30.0], **kw) == pytest.approx(1.50059, abs=5e-6)


def test_wedge_height_is_corner_height():
    """U50 (user answer): SWedge wedge height = corner J1 / slope / upper above the toe -> [SWv] P6 V 45.201 m3
    (1e-3 relative), helper priest_wedge."""
    b = priest_wedge((47, 203), (52, 287), (5, 225), (60, 230), 6.7978)
    assert b["volume"] == pytest.approx(45.201, rel=1e-3)


# ------------------------------------------------------------------ required force (DESIGN_E5 5, T8)
def test_required_force_single_face():
    """T8: FS(A + T*) = F* (1e-9); T* lies at beta below the up-dip direction, tan beta = tan phi / F*
    (1e-9); turning T* by +-2 deg at the same size gives FS < F* (minimum); FS0 >= F* -> 0."""
    b = planar_prism(dipdir=63.0)
    A = le.loads(b, 27.0)["A"]
    props = {0: (35.0, 100.0)}
    for target in (1.8, 2.0, 3.0):  # dry FS0 1.637
        r = le.required_force(b, A, props, target)
        assert r["FS0"] < target and r["magnitude"] > 0
        assert le.factor_of_safety(b, A + r["T"], props)["FS"] == pytest.approx(target, rel=1e-9)
        m, up = le.contact_faces(b)[0]["m"], -le.line_vector(63.0, 35.0)
        u = r["T"] / r["magnitude"]
        beta = np.degrees(np.arctan2(-u @ m, u @ up))
        assert np.tan(np.radians(beta)) == pytest.approx(np.tan(np.radians(35.0)) / target, rel=1e-9)
        ax = np.cross(up, m)
        for d in (-2.0, 2.0):
            t = np.radians(d)
            v = u * np.cos(t) + np.cross(ax, u) * np.sin(t)
            assert le.factor_of_safety(b, A + r["magnitude"] * v, props)["FS"] < target
    assert le.required_force(b, A, props, 1.5)["magnitude"] == 0.0


def test_required_force_double_face():
    """T8 on [SWv] P6 (FS 1.4966): FS(A + T*) = 1.5 and 2.0 (1e-9), mode stays double."""
    b = priest_wedge((47, 203), (52, 287), (5, 225), (60, 230), 6.7978)
    A = le.loads(b, 26.0, water={0: 5.0, 1: 15.0}, external=[180.0 * le.line_vector(168, 70)])["A"]
    props = {0: (40.0, 10.0), 1: (35.0, 20.0)}
    for target in (1.5, 2.0):
        r = le.required_force(b, A, props, target)
        fs = le.factor_of_safety(b, A + r["T"], props)
        assert fs["mode"] == "double" and fs["FS"] == pytest.approx(target, rel=1e-9)


def test_required_force_face_labels_not_positions():
    """s78 walk bug: real blocks have joint labels like 7, 12 (not 0, 1). Relabelled [SWv] P6 wedge gives the same
    T* as the 0 / 1 labels (1e-12); before the fix it raised IndexError ("list index out of range")."""
    b = priest_wedge((47, 203), (52, 287), (5, 225), (60, 230), 6.7978)
    A = le.loads(b, 26.0, water={0: 5.0, 1: 15.0}, external=[180.0 * le.line_vector(168, 70)])["A"]
    ref = le.required_force(b, A, {0: (40.0, 10.0), 1: (35.0, 20.0)}, 2.0)["T"]
    new = {0: 12, 1: 7}
    b2 = dict(b, faces=[dict(f, label=new.get(f["label"], f["label"])) for f in b["faces"]])
    T = le.required_force(b2, A, {12: (40.0, 10.0), 7: (35.0, 20.0)}, 2.0)["T"]
    assert np.allclose(T, ref, rtol=0, atol=1e-12 * np.linalg.norm(ref))


# ------------------------------------------------------------------ toppling (DESIGN_E5 3.2, T9; U46)
def rect_block(b, h, psi, dipdir=180.0, w=1.0):
    """b (down-dip) x h x w box resting on a joint (label 0) dipping psi."""
    n = plane_normal(psi, dipdir)
    d = -np.cross(n, np.cross([0, 0, 1.0], n))
    d /= np.linalg.norm(d)  # down-dip unit vector
    e = np.cross(n, d)
    N = np.array([n, n, d, d, e, e])
    D = np.array([0.0, -h, -b / 2, b / 2, -w / 2, w / 2])
    return convex_from_halfspaces(halfspaces_from_planes(N, D, [1, -1, -1, 1, -1, 1]),
                                  [0, GROUND, GROUND, GROUND, BOX, BOX])


@pytest.mark.parametrize("bh, psi", [(0.3, 20.0), (0.5, 30.0), (1.0, 40.0), (0.8, 38.6598)])
def test_toppling_fs_rectangle(bh, psi):
    """T9: weight only, FS_topple = (b/h) / tan psi (1e-9; the last case sits on the U7 chart line, FS 1)."""
    blk = rect_block(bh * 4.0, 4.0, psi, dipdir=75.0)
    W = le.loads(blk, 27.0)["W"]
    base = le.contact_faces(blk)[0]
    assert le.toppling_fs(blk, [W], base)["FS"] == pytest.approx(bh / np.tan(np.radians(psi)), rel=1e-9)
    assert le.governing(1.3, 0.9) == (0.9, "toppling") and le.governing(0.8, 0.9) == (0.8, "sliding")


# ------------------------------------------------------------------ Goodman & Bray 1976 Example 1 (U46)
GB_Y = [4.0 * n for n in range(1, 11)] + [34.0, 28.0, 22.0, 16.0, 10.0, 4.0]  # Table 1 p. 217
GB = dict(y=GB_Y, dx=10.0, psi_p=30.0, a1=5.0, a2=5.0, crest=10, gamma=25.0)


def test_goodman_bray_table1():
    """Goodman & Bray 1976 Example 1a, Table 1 p. 217 (mu 0.7855, page image s32): P_{n-1} printed to 0.1 kN
    (tolerance 0.15 kN); modes: 14-16 stable, 4-13 toppling, 2-3 sliding; toe support ~0 (paper 0.5 kN).
    The text p. 219 reads a2 = 5.2 m in the s32 rendering of the scan, but the printed M_n (y_n - 5) and P values
    need a2 = 5.0: user answer U77 (2026-12-17), 5.2 is a misprint, test against Table 1 with a2 = 5.0."""
    r = le.goodman_bray(phi=np.degrees(np.arctan(0.7855)), **GB)
    for n, P in ((13, 292.5), (12, 825.7), (11, 1556.0), (10, 2826.7), (9, 3922.1), (7, 4837.0), (4, 2825.6),
                 (3, 1413.5), (2, 472.2)):
        assert r["P"][n - 1] == pytest.approx(P, abs=0.15)
    assert r["mode"][13:] == ["stable"] * 3 and set(r["mode"][3:13]) == {"toppling"}
    assert r["mode"][1:3] == ["sliding"] * 2 and r["T_toe"] < 0.5


@pytest.mark.parametrize("phi, T, fs", [(38.15, 0.5, 1.00), (33.02, 2013.0, 1.00), (38.66, 0.5, 1.02),
                                        (38.66, 2013.0, 1.23)])
def test_goodman_bray_fs_roctopple(phi, T, fs):
    """[RTv] P1 Tables 1.1.1-1.1.2 pp. 6, 9 (= Goodman & Bray Examples 1a-1d, eq. 15 p. 222): horizontal toe
    support T through block 1. FS printed to 2 decimals: tolerance 0.005."""
    assert le.goodman_bray_fs(phi=phi, T=T, **GB) == pytest.approx(fs, abs=0.005)


def test_goodman_bray_toe_force():
    """Example 1b (p. 219): mu 0.650 needs 2013 kN horizontal at the toe (4 digits printed; tolerance 0.1 %)."""
    assert le.goodman_bray(phi=np.degrees(np.arctan(0.650)), **GB)["T_toe"] == pytest.approx(2013.0, rel=1e-3)
