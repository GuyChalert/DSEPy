"""E5d tests (dev/DESIGN_E5.md 5; user answers U77, U80): required force with Barton-Bandis faces (fixed point +
SLSQP fallback), toppling required force, Goodman & Bray side friction and toe-block toppling (eq. 11).

Sources: Goodman & Bray 1976 (src-cache/s32/gb1976.pdf, page images s38: eqs. 4-7 p. 213, 10-12 p. 215,
Table 1 p. 217), DESIGN_E5 5 (Sau Mau Ping check). Each test states its tolerance.
"""

import logging

import numpy as np
import pytest

import limit_equilibrium as le
from tests.test_limit_equilibrium import planar_prism
from tests.test_limit_equilibrium_e5c import GB, rect_block

C30, S30 = np.cos(np.radians(30.0)), 0.5
BB = {0: dict(phi=35.0, c=0.0, phi_r=30.0, jrc=10.0, jcs=15000.0)}  # kPa; sigma_n ~ 220-300 kPa, JCS/sigma_n < 100 (no cap)


def _rotated(u, ax, deg):
    t = np.radians(deg)
    return u * np.cos(t) + np.cross(ax, u) * np.sin(t)


# ------------------------------------------------------------------ required force, Barton-Bandis (DESIGN_E5 5)
@pytest.mark.parametrize("target", [2.0, 2.5])  # FS0 1.702
def test_required_force_barton_bandis(target):
    """Barton-Bandis base: FS(A + T*) = F* (1e-6), mode unchanged; T* is a minimum (same size turned +-2 deg about
    either axis normal to it gives FS < F*); the T = 0 linearisation alone misses F*."""
    b = planar_prism(dipdir=63.0)
    A = le.loads(b, 27.0)["A"]
    r = le.required_force(b, A, BB, target)
    fs = le.factor_of_safety(b, A + r["T"], BB)
    assert r["FS0"] < target and r["method"] == "closed form" and r["iterations"] > 2
    assert fs["mode"] == "single" and fs["FS"] == pytest.approx(target, rel=1e-6)
    u = r["T"] / r["magnitude"]
    for ax in (np.cross(u, [0, 0, 1.0]), np.cross(u, np.cross(u, [0, 0, 1.0]))):
        ax /= np.linalg.norm(ax)
        for d in (-2.0, 2.0):
            assert le.factor_of_safety(b, A + r["magnitude"] * _rotated(u, ax, d), BB)["FS"] < target
    one = le.required_force(b, A, BB, target, max_iter=1)  # SLSQP fallback after one round, logged
    assert one["method"] == "slsqp"
    assert le.factor_of_safety(b, A + one["T"], BB)["FS"] == pytest.approx(target, rel=1e-5)
    assert one["magnitude"] == pytest.approx(r["magnitude"], rel=1e-4)


def test_required_force_slsqp_logged(caplog):
    b = planar_prism(dipdir=63.0)
    with caplog.at_level(logging.WARNING, logger="limit_equilibrium"):
        le.required_force(b, le.loads(b, 27.0)["A"], BB, 2.0, max_iter=1)
    assert "SLSQP fallback" in caplog.text


def test_required_force_sau_mau_ping():
    """DESIGN_E5 5 check (own computation, not published): Sau Mau Ping no crack, Hw = H, seismic 0.08 (FS0
    0.8184254), F* = 1.5 -> |T*| = 7.533 MN/m (4 digits printed: 0.5 kN), beta = 25.02 deg below the up-dip
    direction (0.005 deg), i.e. 35 - 25.02 = 9.98 deg above the horizontal."""
    b = planar_prism(dipdir=63.0)
    w = le.water_forces(b, fill=1.0, gamma_w=10.0, crack=None)
    A = le.loads(b, 27.0, water=w, seismic=(0.08, 0.0, 63.0))["A"]
    r = le.required_force(b, A, {0: (35.0, 100.0)}, 1.5)
    assert r["FS0"] == pytest.approx(0.8184254, abs=5e-7)
    assert r["magnitude"] == pytest.approx(7533.0, abs=0.5)
    assert 35.0 + r["plunge"] == pytest.approx(25.02, abs=0.005) and r["trend"] == pytest.approx(243.0, abs=1e-6)


# ------------------------------------------------------------------ toppling required force (DESIGN_E5 5)
@pytest.mark.parametrize("b_, h, psi", [(2.0, 3.0, 40.0), (1.5, 3.0, 35.0)])
def test_required_topple_force_rectangle(b_, h, psi):
    """Hand example: box b x h (w = 1) on psi, weight only. About the down-dip edge M_over = W sin psi h/2,
    M_res = W cos psi b/2, |r_perp| = hypot(b/2, h/2): |T| = (F* M_over - M_res) / |r_perp| (1e-9);
    toppling FS with T = F* (1e-9)."""
    blk = rect_block(b_, h, psi)
    W = le.loads(blk, 27.0)["W"]
    base = le.contact_faces(blk)[0]
    r = le.required_topple_force(blk, [W], base, 1.5)
    Wm, p = 27.0 * b_ * h, np.radians(psi)
    hand = (1.5 * Wm * np.sin(p) * h / 2 - Wm * np.cos(p) * b_ / 2) / np.hypot(b_ / 2, h / 2)
    assert r["FS0"] < 1.5 and r["method"] == "closed form" and r["magnitude"] == pytest.approx(hand, rel=1e-9)
    assert r["FS"] == pytest.approx(1.5, rel=1e-9)
    assert le.required_topple_force(blk, [W], base, 0.5)["magnitude"] == 0.0


def test_required_topple_force_other_edge(caplog):
    """Slender box 1 x 4 on 30 deg: the down-dip closed form (hand value as above) tips the box about the
    up-dip edge (FS 1.489); the SLSQP fallback is logged and reaches FS 1.5 (1e-6) with |T| >= the hand value."""
    blk = rect_block(1.0, 4.0, 30.0)
    W, base = le.loads(blk, 27.0)["W"], le.contact_faces(blk)[0]
    with caplog.at_level(logging.WARNING, logger="limit_equilibrium"):
        r = le.required_topple_force(blk, [W], base, 1.5)
    hand = (1.5 * 108 * 0.5 * 2 - 108 * C30 * 0.5) / np.hypot(0.5, 2.0)
    assert "another base edge governs" in caplog.text and r["method"] == "slsqp"
    assert r["FS"] == pytest.approx(1.5, rel=1e-6) and r["magnitude"] >= hand * (1 - 1e-9)


# ------------------------------------------------------------------ Goodman & Bray side friction (U80)
def test_goodman_bray_side_friction_default():
    """U80: phi_s = phi (default) gives Table 1 exactly (0 difference)."""
    phi = np.degrees(np.arctan(0.7855))
    r0, r1 = le.goodman_bray(phi=phi, **GB), le.goodman_bray(phi=phi, phi_s=phi, **GB)
    assert np.array_equal(r0["P"], r1["P"]) and r0["P"][8] == pytest.approx(3922.1, abs=0.15)


def test_goodman_bray_side_friction_hand():
    """mu_b = 0.7855, mu_s = 0.5. Block 13 (y 22, W 5500, L 22): P_12 = 2750 (22 sin30 - 10 cos30) / 22 (no mu_s,
    as P_13 = 0). Block 12 (y 28, W 7000, M 28 - 5 = 23, L 28): eq. 5 with mu_s:
    P_11,t = [P_12 (23 - 0.5 x 10) + 3500 (28 sin30 - 10 cos30)] / 28 = 855.48 (paper, mu_s = mu_b: 825.7);
    eq. 10 with 1 - mu_b mu_s: P_11,s < 0. Tolerance 1e-9 relative."""
    r = le.goodman_bray(phi=np.degrees(np.arctan(0.7855)), phi_s=np.degrees(np.arctan(0.5)), **GB)
    P12 = 2750.0 * (22 * S30 - 10 * C30) / 22
    P11 = (P12 * (23 - 0.5 * 10) + 3500.0 * (28 * S30 - 10 * C30)) / 28
    assert P12 - 7000.0 * (0.7855 * C30 - S30) / (1 - 0.7855 * 0.5) < 0
    assert r["P"][12] == pytest.approx(P12, rel=1e-9) and r["P"][11] == pytest.approx(P11, rel=1e-9)
    assert P11 == pytest.approx(855.48, abs=0.01)
    fs0 = le.goodman_bray_fs(phi=38.66, T=0.5, **GB)
    assert le.goodman_bray_fs(phi=38.66, phi_s=38.66, T=0.5, **GB) == fs0  # [RTv] P1 1.02 unchanged
    assert le.goodman_bray_fs(phi=38.66, phi_s=30.0, T=0.5, **GB) < fs0  # weaker sides, lower FS


# ------------------------------------------------------------------ Goodman & Bray toe block topples (eq. 11)
def test_goodman_bray_toe_topples(caplog):
    """Hand example: y = [10, 12], dx 2, psi 30, a1 = a2 = 0, crest 2, gamma 25, mu = tan 40.
    Block 2 (W 600, P_2 = 0): P_1 = 300 (12 sin30 - 2 cos30) / 12 (topples; P_1,s < 0).
    Block 1 (W 500) topples; cable at L1 = 8 m, delta = -30 (the eq. 11 optimum, p. 215):
    T_t = [250 (10 sin30 - 2 cos30) + P_1 (10 - 2 mu)] / (8 cos 0) = 213.11; T_s < 0 -> T_toe = T_t (1e-9)."""
    mu = np.tan(np.radians(40.0))
    kw = dict(y=[10.0, 12.0], dx=2.0, psi_p=30.0, a1=0.0, a2=0.0, crest=2, phi=40.0, gamma=25.0, delta=-30.0)
    r = le.goodman_bray(L1=8.0, **kw)
    P1 = 300.0 * (12 * S30 - 2 * C30) / 12
    Tt = (250.0 * (10 * S30 - 2 * C30) + P1 * (10 - 2 * mu)) / 8.0
    assert r["mode"] == ["toppling", "toppling"] and r["P"][1] == pytest.approx(P1, rel=1e-9)
    assert r["T_s"] < 0 and r["T_t"] == pytest.approx(Tt, rel=1e-9) and r["T_toe"] == pytest.approx(Tt, rel=1e-9)
    assert Tt == pytest.approx(213.11, abs=0.01)
    with caplog.at_level(logging.WARNING, logger="limit_equilibrium"):
        assert np.isnan(le.goodman_bray(**kw)["T_t"])
    assert "no cable height L1" in caplog.text


@pytest.mark.parametrize("lift, c", [(1.2, 0.0), (1.2, 100.0), (3.0, 0.0), (3.0, 100.0)])
def test_required_force_lifting_block(lift, c):
    """s39: a lifting block (FS 0) needs a force (DESIGN_E5 5 "lifting blocks are covered"; before s39 T* = 0).
    FS(A + T*) >= F* (1e-6) in single mode; T* turned +-2 deg at the same size falls below F* (minimum)."""
    b = planar_prism(dipdir=63.0)
    A = le.loads(b, 27.0)["A"]
    m = le.contact_faces(b)[0]["m"]
    A = A + lift * abs(A @ m) * m  # pulled off the joint
    props = {0: (35.0, c)}
    assert le.factor_of_safety(b, A, props)["mode"] == "lifting"
    r = le.required_force(b, A, props, 1.5)
    fs = le.factor_of_safety(b, A + r["T"], props)
    assert r["magnitude"] > 0 and r["method"] == "closed form"
    assert fs["mode"] == "single" and fs["FS"] >= 1.5 * (1 - 1e-6)
    u = r["T"] / r["magnitude"]
    for ax in (m, np.cross(m, u)):
        ax = ax - (ax @ u) * u
        ax /= np.linalg.norm(ax)
        for d in (-2.0, 2.0):
            assert le.factor_of_safety(b, A + r["magnitude"] * _rotated(u, ax, d), props)["FS"] < 1.5


def test_classify_nan_is_unknown(caplog):
    """s39: NaN FS (e.g. phi / c left NaN by planes_from_groups) was classed "stable"; now "unknown", logged."""
    with caplog.at_level(logging.WARNING, logger="limit_equilibrium"):
        assert le.classify(float("nan")) == "unknown"
    assert "NaN" in caplog.text
    assert le.factor_of_safety(planar_prism(), le.loads(planar_prism())["A"], {0: (np.nan, 0.0)})["status"] == "unknown"


def test_goodman_bray_fs_warns_past_mu_one(caplog):
    """s39: eqs. 10/12 divide by 1 - mu_b mu_s; a 50 deg base needs mu_b > 1 here, so the FS is flagged."""
    with caplog.at_level(logging.WARNING, logger="limit_equilibrium"):
        le.goodman_bray_fs(phi=38.66, T=0.5, **GB)
        assert "unreliable" not in caplog.text
        le.goodman_bray_fs(phi=40.0, T=0.0, **dict(GB, psi_p=50.0))
    assert "unreliable" in caplog.text
