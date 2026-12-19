"""E7a bolt design (dev/DESIGN_E7.md 2). Worked examples, tolerances stated per test.

- Planar block 10 x 2 x 1 m on a joint psi 35 deg, phi 30, c 0, gamma 27 (tests.test_limit_equilibrium_e5c.rect_block,
  as the s67 pipeline tests): FS0 = tan phi / tan psi ([PRE] eq. 1 p. 5). Horizontal bolt up-dip (plunge clamped to 0):
  t = W (F sin psi - cos psi tan phi) / (F cos psi + sin psi tan phi) (statics of one plane, DESIGN_E7 2.2).
  Unclamped: t = |T*| of required_force (Hoek & Bray optimum angle, DESIGN_E5 5).
- Bond length L_b = FS_b P_d / (pi d tau) (Schroeder & Swanston 1992 eq. 1), hand numbers below.
- Goodman & Bray 1976 Example 1 (Table 1 p. 217) column: toe bolts for FS 1.5 with L1 from the bolt position (U96).
"""

import math

import numpy as np
import pytest

import bolt_catalogue as bc
import bolt_design as bd
import limit_equilibrium as le
from tests.test_limit_equilibrium_e5c import GB, rect_block

PSI, PHI, F = np.radians(35.0), np.radians(30.0), 1.5
PROPS = {0: (30.0, 0.0)}


@pytest.fixture(scope="module")
def planar():
    blk = dict(rect_block(10.0, 2.0, 35.0), id=0)
    row = le.solve_block(blk, dict(id=0, mechanism="sliding", removable=True), PROPS)
    return blk, row, bc.load_catalogue(user="")


def _bar(cat, typ, maker):
    return next(r for r in cat if r["type"] == typ and r["maker"] == maker)


def test_planar_bolts_reach_target(planar):
    """FS0 1e-9; t along the clamped horizontal line = hand formula 1e-6 rel; every option that fits gives
    FS_after = 1.5 with the lock-off t / n per bolt (1e-6 rel, checked again with factor_of_safety); n P_d >= t;
    bolt lines exit on the base. n P_d itself can lower FS (block pushed up-dip), hence the lock-off."""
    blk, row, cat = planar
    assert row["FS"] == pytest.approx(np.tan(PHI) / np.tan(PSI), rel=1e-9) and row["status"] == "unstable"
    opts = bd.design_block(blk, row, PROPS, cat, bolt=dict(statics="active"))  # active statics (U206: tensioned)
    assert len(opts) == sum(np.isfinite(r["yield_kN"]) for r in cat) and all(o["ok"] for o in opts)
    W = 27.0 * 20.0
    hand = W * (F * np.sin(PSI) - np.cos(PSI) * np.tan(PHI)) / (F * np.cos(PSI) + np.sin(PSI) * np.tan(PHI))
    A = le.loads(blk, 27.0)["A"]
    n_base = le.contact_faces(blk)[0]["m"]
    for o in opts:
        assert o["plunge"] == 0.0 and min(o["trend"], 360 - o["trend"]) == pytest.approx(0.0, abs=1e-9)
        assert o["t_required_kN"] == pytest.approx(hand, rel=1e-6)
        assert o["n"] >= math.ceil(hand / o["design_load_kN"]) and o["FS_after"] == pytest.approx(F, rel=1e-6)
        assert o["lock_off_kN"] <= o["design_load_kN"] and o["lock_off_kN"] * o["n"] == pytest.approx(hand, rel=1e-6)
        u = le.line_vector(o["trend"], o["plunge"])
        assert le.factor_of_safety(blk, A + o["n"] * o["lock_off_kN"] * u, PROPS)["FS"] == pytest.approx(F, rel=1e-6)
        exits = o["heads"] + (o["lengths"] - o["bond_length_m"] - o["free_margin_m"])[:, None] * u
        assert np.allclose(exits @ n_base, 0.0, atol=1e-9)  # base joint plane through the origin


def test_free_length_min_and_margin(planar):
    """Tasks 1e / 1f (user 2026-12-18): free length = max(free_min, distance to the rear joint face + free_margin),
    total = free + bond, so the grout starts free_margin past the joint (1e-9 m). Both 0 gives the s84 bolts; a large
    free_min governs over the joint distance."""
    blk, row, cat = planar
    kw = dict(diameter_mm=32, type_text="threadbar 500/550")
    s84 = bd.design_block(blk, row, PROPS, cat, bolt=dict(free_min=0.0, free_margin=0.0), **kw)[0]
    through = s84["lengths"] - s84["bond_length_m"]
    o = bd.design_block(blk, row, PROPS, cat, **kw)[0]
    assert o["free_min_m"] == 0.5 and o["free_margin_m"] == 0.5 and o["n"] == s84["n"]
    assert np.allclose(o["free_lengths"], np.maximum(0.5, through + 0.5), atol=1e-9)
    assert np.allclose(o["lengths"], o["free_lengths"] + o["bond_length_m"], atol=1e-9)
    big = bd.design_block(blk, row, PROPS, cat, bolt=dict(free_min=through.max() + 2.0, free_margin=0.0), **kw)[0]
    assert np.allclose(big["free_lengths"], through.max() + 2.0, atol=1e-9)


def test_unclamped_direction_is_required_force(planar):
    """Drilling limits wide open: direction = T* of required_force (1e-9 deg) and t = |T*| (1e-6 rel)."""
    blk, row, cat = planar
    o = bd.design_block(blk, row, PROPS, cat, bolt=dict(plunge_min=-90.0, statics="active"), diameter_mm=32,
                        type_text="R32N")[0]
    assert o["plunge"] == pytest.approx(row["force_plunge"], abs=1e-9)
    assert o["t_required_kN"] == pytest.approx(row["required_force_kN"], rel=1e-6)


def test_bond_length_hand_calc(planar):
    """R32 threadbar 500/550: P_d = 0.7 x 402 = 281.4 kN, d_hole = 64 mm, sandstone 100 psi = 689.48 kPa, FS_b 3:
    L_b = 3 x 281.4 / (pi x 0.064 x 689.48) = 6.0897 m (1e-3 m); minimum 1.524 m governs for a strong rock."""
    blk, row, cat = planar
    assert bd.bond_length(281.4, 0.064, 100 * 6.894757, 3.0) == pytest.approx(6.090, abs=1e-3)
    assert bd.bond_length(1.0, 0.064, 1379.0, 3.0, 1.524) == 1.524
    o = bd.design_block(blk, row, PROPS, cat, diameter_mm=32, type_text="threadbar 500/550")[0]
    assert o["design_load_kN"] == pytest.approx(281.4) and o["bond_length_m"] == pytest.approx(6.090, abs=1e-3)


def test_bond_for_required_force(planar):
    """bond_for "force" (user s80): L_b = FS_b (t / n) / (pi d tau), min 1.524 m; same bolt count and FS_after,
    bars shorter by the bond difference. R32 threadbar 500/550, sandstone 689.48 kPa, d_hole 64 mm (1e-9 m)."""
    blk, row, cat = planar
    kw = dict(diameter_mm=32, type_text="threadbar 500/550")
    bar = bd.design_block(blk, row, PROPS, cat, **kw)[0]
    frc = bd.design_block(blk, row, PROPS, cat, bolt=dict(bond_for="force"), **kw)[0]
    hand = max(1.524, 3.0 * frc["lock_off_kN"] / (math.pi * 0.064 * 100 * 6.894757))
    assert frc["ok"] and frc["n"] == bar["n"] and frc["FS_after"] == pytest.approx(bar["FS_after"], rel=1e-12)
    assert frc["bond_length_m"] == pytest.approx(hand, abs=1e-9) and frc["bond_length_m"] < bar["bond_length_m"]
    assert np.allclose(bar["lengths"] - frc["lengths"], bar["bond_length_m"] - frc["bond_length_m"], atol=1e-9)


def test_goal_and_filters(planar):
    """Least cost: priced options first in rising cost; cost = total length x EUR/m (1e-9); filters by diameter and
    type text; goal "length" sorts by total length."""
    blk, row, cat = planar
    opts = bd.design_block(blk, row, PROPS, cat)
    costs = [o["cost_eur"] for o in opts if not math.isnan(o["cost_eur"])]
    assert len(costs) == 3 and costs == sorted(costs) and all(not math.isnan(o["cost_eur"]) for o in opts[:3])
    o = opts[0]
    price = _bar(cat, o["type"], o["maker"])["unit_price_per_m"]
    assert o["cost_eur"] == pytest.approx(o["total_length_m"] * price, rel=1e-9) and o["price_status"] == "indicative"
    assert {o["diameter_mm"] for o in bd.design_block(blk, row, PROPS, cat, diameter_mm=51)} == {51.0}
    assert all("R38" in o["type"] for o in bd.design_block(blk, row, PROPS, cat, type_text="r38"))
    lengths = [o["total_length_m"] for o in bd.design_block(blk, row, PROPS, cat, goal="length")]
    assert lengths == sorted(lengths)


def test_spacing_and_no_fit():
    """Wide block 10 x 2 x 6 m: heads on one face at a spacing within [s_min, s_max] (grid: nearest pair = s, 1e-9);
    a weak bar (load factor 0.01) needs more bolts than fit at s_min -> ok False with a note."""
    blk = dict(rect_block(10.0, 2.0, 35.0, w=6.0), id=0)
    row = le.solve_block(blk, dict(id=0, mechanism="sliding", removable=True), PROPS)
    cat = [r for r in bc.load_catalogue(user="") if r["type"] == "self-drilling hollow bar R32N"]
    o = bd.design_block(blk, row, PROPS, cat, bolt=dict(s_min=1.0, s_max=2.0))[0]
    d = np.linalg.norm(o["heads"][:, None] - o["heads"][None], axis=2) + np.eye(o["n"]) * 1e9
    assert o["ok"] and 1.0 <= o["spacing_m"] <= 2.0 and d.min() == pytest.approx(o["spacing_m"], abs=1e-9)
    bad = bd.design_block(blk, row, PROPS, cat, bolt=dict(load_factor=0.01, s_min=1.5))[0]
    assert not bad["ok"] and bad["note"].startswith("does not fit")


def test_stable_block_needs_nothing():
    blk = dict(rect_block(10.0, 2.0, 20.0), id=0)
    row = le.solve_block(blk, dict(id=0, mechanism="sliding", removable=True), PROPS)
    assert row["status"] == "stable" and bd.design_block(blk, row, PROPS, bc.load_catalogue(user="")) == []
    assert bd.design_support([blk], [row], {0: PROPS}, []) == {}


def test_toe_bolts_goodman_bray():
    """U96: L1 from the bolt head (normal distance to the base of block 1, 1e-12); no L1 -> error (no default).
    T_toe for FS 1.5 brings goodman_bray_fs to 1.5 (5e-6, bisection 1e-10 on mu); n bolts of P_d give FS >= 1.5;
    T_t from eq. 11 scales as 1 / L1 (1e-9)."""
    L1 = bd.height_above_base([3.0, 0.0, 4.0], [0.0, 0.0, 1.0], [0.0, 0.0, 2.0])
    assert L1 == pytest.approx(3.0, abs=1e-12)
    gb = dict(GB, phi=38.15)
    with pytest.raises(ValueError):
        bd.toe_bolts(gb, None, 10.0, 441.0)
    r = bd.toe_bolts(gb, L1, 10.0, 441.0)
    assert r["n"] >= 1 and r["FS_after"] >= 1.5
    assert le.goodman_bray_fs(phi=38.15, T=r["T_toe"], delta=10.0, L1=L1, **GB) == pytest.approx(1.5, rel=5e-6)
    assert bd.toe_bolts(gb, 2 * L1, 10.0, 441.0)["T_t"] == pytest.approx(r["T_t"] / 2, rel=1e-9)


def test_zero_yield_bar_is_skipped(planar):
    """s74: a (user) bar with yield 0 has no design load; it is skipped, not a ZeroDivisionError for the block."""
    blk, row, cat = planar
    bad = dict(cat[0], yield_kN=0.0, type="zero yield")
    opts = bd.design_block(blk, row, PROPS, [bad, cat[0]])
    assert [o["type"] for o in opts] == [cat[0]["type"]]


def _split(P, depth=2):
    """Convex polygon -> fan triangles about its vertex mean, each cut into 4 depth times (a ground-mesh face)."""
    tris = [np.array([P.mean(axis=0), P[i], P[(i + 1) % len(P)]]) for i in range(len(P))]
    for _ in range(depth):
        tris = [np.array(q) for a, b, c in tris for ab, bc, ca in [((a + b) / 2, (b + c) / 2, (c + a) / 2)]
                for q in ([a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca])]
    return tris


def test_split_free_face_gets_the_same_bolts():
    """U179 (s76): every GROUND face cut into 64 triangles (as a ground mesh does) gives the same bolt count,
    spacing and heads (1e-9 m) as the whole faces; before s76 the largest triangle alone got 1 centre head
    ("does not fit"). Wide block 10 x 2 x 6 m, R32N, s 1-2 m (as test_spacing_and_no_fit)."""
    blk = dict(rect_block(10.0, 2.0, 35.0, w=6.0), id=0)
    row = le.solve_block(blk, dict(id=0, mechanism="sliding", removable=True), PROPS)
    bar = next(r for r in bc.load_catalogue(user="") if r["type"] == "self-drilling hollow bar R32N")
    bolt = dict(bd.BOLT_DEFAULTS, s_min=1.0, s_max=2.0, load_factor=0.1)
    fs_of = bd._fs_function(blk, row, PROPS, None)
    faces = bd._faces(blk)
    split = [dict(f, polygon=t) for f in faces for t in (_split(f["polygon"]) if f["label"] == bd.GROUND else [f["polygon"]])]
    assert len(split) > 3 * 64
    whole, mesh = (bd.design_option(dict(faces=fs), row, fs_of, bar, bolt) for fs in (faces, split))
    assert whole["ok"] and whole["n"] >= 2 and mesh["ok"] and mesh["n"] == whole["n"]
    assert mesh["spacing_m"] == whole["spacing_m"]
    key = lambda H: H[np.lexsort(np.round(H, 6).T)]
    assert np.allclose(key(mesh["heads"]), key(whole["heads"]), atol=1e-9)
    assert np.allclose(np.sort(mesh["lengths"]), np.sort(whole["lengths"]), atol=1e-9)


def test_free_face_groups():
    """Touching faces within MERGE_ANGLE_DEG (5 deg) of the largest join; a face tilted 10 deg or apart does not."""
    sq = lambda z, x0=0.0: dict(polygon=np.array([[x0, 0, z], [x0 + 1, 0, z], [x0 + 1, 1, z], [x0, 1, z]], float),
                                m=np.array([0, 0, 1.0]), label=bd.GROUND)
    a, b, far = sq(0.0), sq(0.0, 1.0), sq(0.0, 5.0)
    t = np.radians(10.0)
    tilt = dict(sq(0.0, -1.0), m=np.array([np.sin(t), 0, np.cos(t)]))
    groups = bd.free_face_groups([a, b, far, tilt])
    assert [len(g) for g in groups] == [2, 1, 1] and groups[0][0] is a and groups[0][1] is b
