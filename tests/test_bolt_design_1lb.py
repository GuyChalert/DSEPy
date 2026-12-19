"""1l-B bolt modes, capacities, kinds and limit-state design (dev/DESIGN_E7.md 3). Hand numbers per test.

Planar block of tests.test_bolt_design (10 x 2 x 1 m on psi 35 deg, phi 30, c 0, gamma 27). Bond per metre
q = min(pi d_bar tau_gb / 2, pi 2 d_bar tau_gr / 3) (NZGS 5.4.1.7; Schroeder & Swanston eq. 1); sandstone
tau_gr = 100 psi = 689.4757 kPa, cement tau_gb 2.0 MPa.
"""

import math

import numpy as np
import pytest

import bolt_catalogue as bc
import bolt_design as bd
import limit_equilibrium as le
from tests.test_bolt_design import PHI, PROPS, PSI, planar  # noqa: F401 (fixture)

TAU_GR = 100 * 6.894757


def _row(cat, typ, maker=None, d=None):
    return next(dict(r) for r in cat if r["type"] == typ and (maker is None or r["maker"] == maker)
                and (d is None or r["diameter_mm"] == d))


def _b(**kw):
    return dict(bd.BOLT_DEFAULTS, **kw)


def _hand_t(F, passive=False):
    """Horizontal bolt up-dip. Active: W (F sin psi - cos psi tan phi) / (F cos psi + sin psi tan phi); passive
    (bolt shear on the resisting side, Hoek PRE planar eq.): same numerator / (cos psi + sin psi tan phi)."""
    W = 27.0 * 20.0
    den = (1.0 if passive else F) * np.cos(PSI) + np.sin(PSI) * np.tan(PHI)
    return W * (F * np.sin(PSI) - np.cos(PSI) * np.tan(PHI)) / den


def test_kinds_and_temporary_rows():
    """Kinds from the type text; Split Set rows are temporary (Hoek PRE Table 1: SS-39 12.7 t = 124.5 kN, 0.1 kN)."""
    cat = bc.load_catalogue(user="")
    ss = _row(cat, "split set SS-39")
    assert ss["kind"] == "split_set" and not bc.permanent(ss) and ss["ultimate_kN"] == pytest.approx(124.5, abs=0.1)
    assert _row(cat, "self-drilling hollow bar R32N", "Minova")["kind"] == "hollow_bar"
    assert _row(cat, "cable bolt 15.2 mm plain 7-wire")["kind"] == "strand"
    assert bc.kind(dict(type="anything", kind="swellex")) == "swellex"
    assert bc.permanent(dict(type="split set X", kind="", permanent="yes"))
    with pytest.raises(ValueError):
        bc.kind(dict(type="x", kind="rope"))


def test_passive_capacity_hand_calc():
    """R32N hollow bar (yield 230 kN): steel 0.7 x 230 = 161; q = min(100.53, 46.21) = 46.21 kN/m (1e-9 rel);
    L_b = 161 / q = 3.484 m; grouted free length: stripping = q x through; free length as 1e / 1f."""
    cat = bc.load_catalogue(user="")
    r = _row(cat, "self-drilling hollow bar R32N", "Minova")
    q = min(math.pi * 0.032 * 2000.0 / 2.0, math.pi * 0.064 * TAU_GR / 3.0)
    assert bd.bond_per_m(r, _b()) == pytest.approx(q, rel=1e-9)
    pb = bd.per_bolt(r, _b(), np.array([0.5, 2.0]), 161.0)
    assert pb["steel"] == pytest.approx(161.0, rel=1e-12) and pb["bond"] == pytest.approx(161.0 / q, rel=1e-9)
    assert np.allclose(pb["inside"], q * np.array([0.5, 2.0]), rtol=1e-9)
    assert np.allclose(pb["R"], np.minimum(161.0, q * np.array([0.5, 2.0])), rtol=1e-9)
    assert np.allclose(pb["free"], [1.0, 2.5])
    # not grouted over the free length: the head plate is the stripping check (not checked without plate_kN)
    pb2 = bd.per_bolt(r, _b(grout_free=False), np.array([0.5]), 161.0)
    assert np.isinf(pb2["inside"][0]) and pb2["notes"]
    pb3 = bd.per_bolt(dict(r, plate_kN=100.0), _b(grout_free=False), np.array([0.5]), 161.0)
    assert pb3["R"][0] == 100.0
    # resin: maker bond 8.8 MPa, grout-rock still governs here
    resin = dict(r, kind="resin_bar")
    assert bd.bond_per_m(resin, _b()) == pytest.approx(q, rel=1e-9)
    assert bd.bond_per_m(resin, _b(rock="granite")) == pytest.approx(
        min(math.pi * 0.032 * 8800.0 / 2, math.pi * 0.064 * 200 * 6.894757 / 3), rel=1e-9)


def test_tensioned_lengths_and_warnings():
    """Tensioned R32N: steel 0.60 x 280 = 168 kN (PTI); free = max(3, through + 1.5); bond = max(3, 168 / q);
    strand free min 4.5 m; values under the NZGS minimums give a 'below code minimum' note."""
    cat = bc.load_catalogue(user="")
    r = _row(cat, "self-drilling hollow bar R32N", "Minova")
    b = _b(mode="tensioned")
    q = bd.bond_per_m(r, b)
    pb = bd.per_bolt(r, b, np.array([0.5, 2.0]), bd.steel_limit(r, b))
    assert pb["steel"] == pytest.approx(168.0, rel=1e-12) and pb["bond"] == pytest.approx(max(3.0, 168.0 / q))
    assert np.allclose(pb["free"], [3.0, 3.5]) and not pb["notes"][:-1]
    st = _row(cat, "cable bolt 15.2 mm plain 7-wire")
    assert np.allclose(bd.per_bolt(st, b, np.array([0.5]), 100.0)["free"], [4.5])
    low = bd.per_bolt(r, _b(mode="tensioned", t_free_min_bar=2.0), np.array([0.5]), 168.0)
    assert any("below code minimum" in n for n in low["notes"])


def test_split_set_whole_length_bonded():
    """SS-39 (temporary): steel 0.7 x 124.5 = 87.15 kN, q 16.3 kN/m (row), L_b = 87.15 / 16.3 = 5.347 m, free length
    = through (bonded), stripping = q x through (SWedge friction bolt model)."""
    cat = bc.load_catalogue(user="")
    r = _row(cat, "split set SS-39")
    pb = bd.per_bolt(r, _b(temporary=True), np.array([1.0]), bd.steel_limit(r, _b()))
    assert pb["steel"] == pytest.approx(87.15, rel=1e-12) and pb["bond"] == pytest.approx(87.15 / 16.3, rel=1e-12)
    assert pb["free"][0] == 1.0 and pb["inside"][0] == pytest.approx(16.3)


def test_temporary_and_mode_filters(planar):
    """Friction rows only with temporary=True; never as tensioned anchors."""
    blk, row, cat = planar
    kinds = lambda **kw: {o["kind"] for o in bd.design_block(blk, row, PROPS, cat, bolt=kw)}
    assert "split_set" not in kinds() and "split_set" in kinds(temporary=True)
    assert "split_set" not in kinds(temporary=True, mode="tensioned")


@pytest.mark.parametrize("share", ["equal", "sum"])
def test_share_rules(planar, share):
    """Every fitting option: FS_after = 1.5 (1e-6 rel); equal: n x min R_i >= t_req; sum: sum R_i >= t_req, so it
    never needs more bolts than equal; flat holes get the B3 grout-tube note."""
    blk, row, cat = planar
    eq = {(o["type"], o["maker"]): o for o in bd.design_block(blk, row, PROPS, cat)}
    for o in bd.design_block(blk, row, PROPS, cat, bolt=dict(share=share)):
        if not o["ok"]:
            continue
        assert o["FS_after"] == pytest.approx(1.5, rel=1e-6) and "grout tube" in o["note"]
        r = _row(cat, o["type"], o["maker"], o["diameter_mm"])
        r["kind"] = bc.kind(r)
        pb = bd.per_bolt(r, _b(share=share), np.zeros(1), o["design_load_kN"])  # bond does not depend on through
        if share == "equal":
            assert o["n"] * o["capacity_kN"] >= o["t_required_kN"] * (1 - 1e-9)
        else:
            assert o["n"] <= eq[(o["type"], o["maker"])]["n"] or not eq[(o["type"], o["maker"])]["ok"]
        assert pb["bond"] == pytest.approx(o["bond_length_m"])


def test_presets():
    """NTC: gamma_R 1.2 permanent / 1.1 temporary, xi_a3 1.80 (1 profile) / 1.70 (3) / 1.60 (>= 5); DA2* FS_d 1.485;
    France empty -> ValueError (U202)."""
    assert bd.preset("Italy NTC 2018")["gamma_a"] == 1.2 and bd.preset("Italy NTC 2018")["xi"] == 1.80
    it = bd.preset("Italy NTC 2018", temporary=True, profiles=3)
    assert it["gamma_a"] == 1.1 and it["xi"] == 1.70 and bd.preset("Italy NTC 2018", profiles=9)["xi"] == 1.60
    assert bd.preset("EN 1997-1 DA2*")["fs_d"] == pytest.approx(1.485, abs=1e-12)
    with pytest.raises(ValueError):
        bd.preset("France NF P94-282 / NF P94-270")


def test_factored_strength():
    """M2: tan phi / 1.25 and c / 1.4 for Mohr-Coulomb tuples and Barton-Bandis dicts (1e-12)."""
    fp = bd.factored_props({0: (30.0, 10.0)}, 1.25, 1.4)[0]
    assert math.tan(math.radians(fp[0])) == pytest.approx(math.tan(math.radians(30.0)) / 1.25, rel=1e-12)
    assert fp[1] == pytest.approx(10.0 / 1.4, rel=1e-12)
    bb = dict(phi=30.0, c=0.0, phi_r=25.0, jrc=8.0, jcs=50000.0)
    t0 = le._strength(0, bb, 100.0)[0]
    t1 = le._strength(0, bd.factored_props({0: bb}, 1.25, 1.4)[0], 100.0)[0]
    assert t1 == pytest.approx(t0 / 1.25, rel=1e-12)


@pytest.mark.parametrize("name, F, passive", [("EN 1997-1 DA1-C2", 1.25, False), ("EN 1997-1 DA2*", 1.485, True)])
def test_limit_state_force(planar, name, F, passive):
    """c = 0, passive dowel, horizontal bolt. DA1-C2: FS_d 1 with tan phi / 1.25; at FS 1 the passive and active forms
    coincide, so t = active hand formula with F 1.25. DA2*: unfactored, FS_d 1.485, passive hand formula (1e-6 rel).
    Steel yield / 1.15; R_d pull-out with gamma_a (1e-9 rel)."""
    blk, row, cat = planar
    b = dict(method="limit_state", **bd.preset(name))
    o = bd.design_block(blk, row, PROPS, cat, bolt=b, diameter_mm=32, type_text="R32N")[0]
    assert o["ok"] and o["plunge"] == 0.0 and o["t_required_kN"] == pytest.approx(_hand_t(F, passive), rel=1e-6)
    assert o["design_load_kN"] == pytest.approx(230.0 / 1.15, rel=1e-12)
    assert o["FS_after"] == pytest.approx(b["fs_d"], rel=1e-6)
    r = dict(_row(cat, "self-drilling hollow bar R32N", "Minova"), kind="hollow_bar")
    q = min(math.pi * 0.032 * 2000.0 / 2.0, math.pi * 0.064 * TAU_GR / (b["gamma_a"] * b["xi"]))
    assert bd.bond_per_m(r, dict(bd.BOLT_DEFAULTS, **b)) == pytest.approx(q, rel=1e-9)


def test_limit_state_marginal_block_needs_no_bolts():
    """A block with FS 1.3 (marginal at target 1.5) passes DA1-C2 (FS 1.3 / 1.25 >= 1): ok, 0 bolts."""
    from tests.test_limit_equilibrium_e5c import rect_block
    blk = dict(rect_block(10.0, 2.0, 35.0), id=0)
    phi = math.degrees(math.atan(1.3 * math.tan(math.radians(35.0))))
    props = {0: (phi, 0.0)}
    row = le.solve_block(blk, dict(id=0, mechanism="sliding", removable=True), props)
    assert row["status"] in ("marginal", "unstable")
    cat = bc.load_catalogue(user="")
    o = bd.design_block(blk, row, props, cat, bolt=dict(method="limit_state", **bd.preset("EN 1997-1 DA1-C2")))[0]
    assert o["ok"] and o["n"] == 0 and o["t_required_kN"] == 0.0


def test_per_block_mode(planar):
    """design_support per_block {id: dict(mode="tensioned")} turns that block's options to tensioned anchors."""
    blk, row, cat = planar
    out = bd.design_support([blk], [row], {0: PROPS}, cat, per_block={0: dict(mode="tensioned")})
    assert {o["mode"] for o in out[0]} == {"tensioned"}


def test_passive_statics_planar(planar):
    """U206: passive dowel, horizontal bolt (plunge clamped at 0): t = passive hand formula, F 1.5 (1e-6 rel), more
    than the active t; FS_after 1.5. Unclamped: least force at plunge phi - psi = -5 deg (bolt at phi to the plane,
    0.05 deg), with t = W (F sin psi - cos psi tan phi) cos phi (1e-4 rel)."""
    blk, row, cat = planar
    kw = dict(diameter_mm=32, type_text="R32N")
    o = bd.design_block(blk, row, PROPS, cat, **kw)[0]
    assert o["plunge"] == 0.0 and o["t_required_kN"] == pytest.approx(_hand_t(1.5, True), rel=1e-6)
    assert o["t_required_kN"] > _hand_t(1.5) and o["FS_after"] == pytest.approx(1.5, rel=1e-6)
    u = bd.design_block(blk, row, PROPS, cat, bolt=dict(plunge_min=-90.0), **kw)[0]
    assert u["plunge"] == pytest.approx(-5.0, abs=0.05)
    W = 27.0 * 20.0
    assert u["t_required_kN"] == pytest.approx(W * (1.5 * np.sin(PSI) - np.cos(PSI) * np.tan(PHI)) * np.cos(PHI),
                                               rel=1e-4)
