"""E3d kinematics tests (dev/DESIGN_E3.md 6: tests 3-6 mechanism part, 9). Pure numpy, no CloudCompare.

Tolerances: orientation 0.5 deg (DESIGN_E3 6), mechanisms exact, orientation limits probed at +-0.1 deg.
"""

import numpy as np
import pytest

import kinematics as k
from rock_blocks import GROUND, convex_from_halfspaces, fuse_pieces
from tests.synthetic import key_block, plane_normal, planar_block, toppling_column, wedge_block
from tests.test_rock_blocks import block_from_generator


def gen_block(gen, ground_ids, disc_ids, **kw):
    """Block dict (fuse_pieces of the closed subdivision piece) of a synthetic generator."""
    return fuse_pieces([block_from_generator(gen(pts_per_m2=1, **kw)[2], ground_ids, disc_ids)[0]], {})[0]


def hs_block(H, labels):
    return fuse_pieces([convex_from_halfspaces(np.asarray(H, float), np.asarray(labels))], {})[0]


# ------------------------------------------------------------------ test 3 planar block
def test_planar_block_mechanism():
    """Face 60/180 + top ground, base 35/180, sides 80/090, 80/270, back 80/180: single face on the base,
    sliding direction = base dip vector (180, 35) (0.5 deg); planar at phi 30, stable at phi 40."""
    b = gen_block(planar_block, [0, 5], [1, 2, 3, 4])
    assert k.removable(b)
    r = k.block_mechanism(b, default=(30.0, 0.0))
    assert r["mechanism"] == "planar" and r["mode"]["mode"] == "single"
    assert [r["labels"][i] for i in r["mode"]["faces"]] == [1]
    assert np.allclose(k.line_orientation(r["mode"]["s"]), (180.0, 35.0), atol=0.5)
    assert k.block_mechanism(b, default=(40.0, 0.0))["mechanism"] == "stable"
    assert k.markland_planar((60, 180), (35, 180), 30) and not k.markland_planar((60, 180), (35, 180), 40)


# ------------------------------------------------------------------ test 4 two-plane wedge
def test_wedge_block_mechanism():
    """wedge_block 60/135 + 60/225, face 70/180, crest: double face on (A, B), s along (180, 50.77) (0.5 deg),
    Markland wedge true at phi 30; Hocking: intersection trend = face dip direction -> both planes."""
    b = gen_block(wedge_block, [0, 3], [1, 2])
    r = k.block_mechanism(b, default=(30.0, 0.0))
    assert r["mechanism"] == "wedge" and r["mode"]["mode"] == "double"
    assert sorted(r["labels"][i] for i in r["mode"]["faces"]) == [1, 2]
    assert np.allclose(k.line_orientation(r["mode"]["s"]), (180.0, 50.77), atol=0.5)
    assert k.markland_wedge((70, 180), (60, 135), (60, 225), 30)
    assert k.hocking_single_plane((70, 180), (60, 135), (60, 225)) is None


# ------------------------------------------------------------------ test 5 three-plane key block
def test_key_block_mode_by_hand():
    """key_block: base 35/180, sides 70/280 (x = -3), 70/080 (x = 3), face 70/180 free. By hand: the inward
    base normal m1 = (0, -sin 35, cos 35), so W.m1 = -cos 35 < 0 (W pushes on the base); the single-face
    direction s1 = base dip vector (0, -cos 35, -sin 35); the inward side normals are (+-sin70 cos10,
    -sin70 sin10, -cos70) = (+-0.9254, -0.1632, -0.3420), so s1.m = 0.1632 cos35 + 0.3420 sin35 = 0.3298 > 0
    on both sides: the block moves off them. -> single face on the base, planar if phi < 35."""
    b = gen_block(key_block, [0], [1, 2, 3])
    assert k.removable(b)
    r = k.block_mechanism(b, default=(30.0, 0.0))
    assert r["mechanism"] == "planar" and [r["labels"][i] for i in r["mode"]["faces"]] == [1]
    sides = [f["m"] for f in k.contact_faces(b) if f["label"] in (2, 3)]
    assert all(abs(r["mode"]["s"] @ m - 0.3298) < 1e-4 for m in sides)
    assert k.block_mechanism(b, default=(36.0, 0.0))["mechanism"] == "stable"


# ------------------------------------------------------------------ test 6 toppling column
def column(b=1.0, h=4.0, psi=30.0, depth=1.5):
    """toppling_column geometry as a Block: base label 0 (joint), the five other faces free."""
    ax = toppling_column(b=b, h=h, depth=depth, base=(psi, 180.0), base_size=1.0, pts_per_m2=1)[2]["axes"]
    d, s, n = ax["down"], ax["strike"], ax["normal"]
    H = [[*-n, 0], [*n, -h], [*d, -b], [*-d, 0], [*s, -depth], [*-s, 0]]
    return hs_block(H, [0] + [GROUND] * 5)


@pytest.mark.parametrize("b, phi, expected", [(1.0, 35.0, "toppling"), (1.0, 25.0, "sliding+toppling"),
                                              (3.0, 35.0, "stable"), (3.0, 25.0, "planar")])
def test_toppling_column(b, phi, expected):
    """b = 1, h = 4, base 30/180: b/h = 0.25 < tan 30 -> topples; b = 3: 0.75 > tan 30 = 0.577 -> no."""
    assert k.block_mechanism(column(b=b), default=(phi, 0.0))["mechanism"] == expected


def test_toppling_equals_block_on_incline_grid():
    """Weight-line rule (U41) = Hoek & Bray chart on a b/h x psi x phi grid (no point on a boundary)."""
    names = {"stable": "stable", "sliding": "planar", "toppling": "toppling",
             "sliding+toppling": "sliding+toppling"}
    for b in (0.3, 0.9, 1.7, 3.1):
        for psi in (12.0, 27.0, 41.0, 58.0):
            blk = column(b=b, h=2.0, psi=psi)
            for phi in (20.5, 33.5, 47.5):
                assert k.block_mechanism(blk, default=(phi, 0.0))["mechanism"] == \
                    names[k.block_on_incline(b, 2.0, psi, phi)], (b, psi, phi)


# ------------------------------------------------------------------ test 9 modes, removability, Markland limits
def test_lifting_overhang():
    """Cube hanging under a joint (top face the only contact): falling."""
    H = [[-1, 0, 0, 0], [1, 0, 0, -1], [0, -1, 0, 0], [0, 1, 0, -1], [0, 0, -1, 0], [0, 0, 1, -1]]
    blk = hs_block(H, [GROUND] * 5 + [0])
    assert k.block_mechanism(blk)["mechanism"] == "falling"


def test_removability():
    """Frustum: large joint base z = 0, small free top z = 1, sides leaning in -> tapered (not removable);
    upside down (small base, large free top) -> removable; all faces joints -> not removable."""
    sides = [[1, 0, 0.5, -1], [-1, 0, 0.5, -1], [0, 1, 0.5, -1], [0, -1, 0.5, -1]]  # |x| <= 1 - z/2
    H = [[0, 0, -1, 0], [0, 0, 1, -1]] + sides
    assert not k.removable(hs_block(H, [0, GROUND, 1, 2, 3, 4]))
    H2 = [[0, 0, -1, 0], [0, 0, 1, -1]] + [[a, b, -c, d + 0.5] for a, b, c, d in sides]  # |x| <= 0.5 + z/2
    assert k.removable(hs_block(H2, [0, GROUND, 1, 2, 3, 4]))
    assert not k.removable(hs_block(H, [0, 5, 1, 2, 3, 4]))


def test_mode_unique_on_random_tetrahedra():
    """Goodman & Shi: at most one valid mode on a removable block (0 = held); all modes occur."""
    rng = np.random.default_rng(1)
    seen = set()
    for _ in range(200):
        P = rng.normal(size=(4, 3))
        blk = fuse_pieces([convex_from_halfspaces(_tet_halfspaces(P), np.array([0, 1, 2, GROUND]))], {})[0]
        assert k.removable(blk)  # a tetrahedron with one free face always is
        faces = k.contact_faces(blk)
        for A in rng.normal(size=(5, 3)):
            m = k.mode_analysis(faces, A)
            assert m["n_valid"] <= 1
            seen.add(m["mode"])
    assert seen == {"lifting", "single", "double", "none"}


def _tet_halfspaces(P):
    H = []
    for i in range(4):
        q = P[[j for j in range(4) if j != i]]
        n = np.cross(q[1] - q[0], q[2] - q[0])
        n = n if n @ (P[i] - q[0]) < 0 else -n  # outward: away from the opposite vertex
        H.append([*n, -n @ q[0]])
    return np.array(H)


def test_markland_limits():
    """+-0.1 deg around each limit (DESIGN_E3 6 test 9)."""
    f = (60.0, 180.0)
    assert k.markland_planar(f, (35, 180), 34.9) and not k.markland_planar(f, (35, 180), 35.1)  # friction
    assert k.markland_planar(f, (35, 199.9), 30) and not k.markland_planar(f, (35, 200.1), 30)  # lateral 20
    assert k.markland_planar(f, (59.9, 180), 30) and not k.markland_planar(f, (60.1, 180), 30)  # daylight
    pl = 50.76847951640774  # wedge 60/135 x 60/225 plunge
    a, b = (60.0, 135.0), (60.0, 225.0)
    assert k.markland_wedge((70, 180), a, b, pl - 0.1) and not k.markland_wedge((70, 180), a, b, pl + 0.1)
    assert k.markland_wedge((pl + 0.1, 180), a, b, 30) and not k.markland_wedge((pl - 0.1, 180), a, b, 30)
    assert k.flexural_toppling(f, (60.1, 0), 30) and not k.flexural_toppling(f, (59.9, 0), 30)  # slip limit
    assert k.flexural_toppling(f, (70, 19.9), 30, 20) and not k.flexural_toppling(f, (70, 20.1), 30, 20)  # lateral
    assert k.flexural_toppling(f, (70, 9.9), 30) and not k.flexural_toppling(f, (70, 10.1), 30)  # default 10 (U38)
    assert abs(k.apparent_dip(60, 180, 180) - 60) < 1e-12 and abs(k.apparent_dip(60, 180, 90)) < 1e-9


def test_hocking_limits():
    """Plane a's dip direction just inside / outside the included angle (trend_I, face dipdir)."""
    a, b = (50.0, 150.0), (70.0, 250.0)
    trend = k.wedge_line(a, b)[0]
    side = np.sign((a[1] - trend + 180) % 360 - 180)
    assert k.hocking_single_plane((70, a[1] + 0.1 * side), a, b) == 0
    assert k.hocking_single_plane((70, a[1] - 0.1 * side), a, b) is None


def test_friction_resolution():
    """Facet override > set override > global; c follows the same order (DESIGN_E3 4)."""
    disc = dict(set_ids=np.array([1, 1, 2]), phi_deg=np.array([np.nan, 25.0, np.nan]),
                c_kpa=np.array([np.nan, np.nan, 10.0]))
    sets = {1: (33.0, 5.0)}
    assert k.friction({"label": 0}, None, disc, sets) == (33.0, 5.0)
    assert k.friction({"label": 1}, None, disc, sets) == (25.0, 5.0)
    assert k.friction({"label": 2}, None, disc, sets) == (k.PHI_DEFAULT, 10.0)
    assert k.friction({"label": GROUND}) == (k.PHI_DEFAULT, 0.0)


def test_removable_raises_on_lp_failure(monkeypatch):
    """s23: a solver failure must not read as "not removable" (tapered / stable)."""
    blk = fuse_pieces([convex_from_halfspaces(_tet_halfspaces(np.eye(4, 3)), np.array([0, 1, 2, GROUND]))], {})[0]
    monkeypatch.setattr(k, "linprog", lambda *a, **kw: type("R", (), {"status": 4, "message": "numerical"})())
    with pytest.raises(RuntimeError):
        k.removable(blk)


# ------------------------------------------------------------------ s29: wedge tipping (U53), defaults (U38, U44)
def corner_box(b, h, w=1.0, theta=10.0):
    """DESIGN_E3 3.4 hand example: base A dip 30/180 (label 0), face B perpendicular to A, its normal A's strike
    turned theta about m_A (label 1); box 0 <= e1 <= w, 0 <= e2 <= b, 0 <= e3 <= h, e1 = m_B, e3 = m_A."""
    mA = plane_normal(30.0, 180.0)
    t = np.radians(theta)
    e1 = np.cos(t) * np.array([1.0, 0, 0]) + np.sin(t) * np.cross(mA, [1.0, 0, 0])
    e2 = np.cross(mA, e1)
    H = [[*-mA, 0], [*-e1, 0], [*mA, -h], [*e1, -w], [*e2, -b], [*-e2, 0]]
    return hs_block(H, [0, 1] + [GROUND] * 4)


def test_wedge_tipping_hand_example():
    """DESIGN_E3 3.4: double-face mode, N_A = 0.8660, N_B = 0.0868, D = 0.4924 per unit weight (1e-4);
    tips iff b/h < 0.4924 / 0.8660 = 0.5686; slides iff phi < 27.33 deg."""
    blk = corner_box(1.0, 2.0)
    r = k.block_mechanism(blk, (0.0, 0.0, -1.0), default=(30.0, 0.0))
    m = r["mode"]
    assert m["mode"] == "double" and m["n_valid"] == 1
    assert np.allclose(sorted(m["N"]), [0.0868241, 0.8660254], atol=1e-4) and abs(m["D"] - 0.4924039) < 1e-4
    assert k.tipping_check(blk) and r["mechanism"] == "toppling"
    assert k.block_mechanism(blk, default=(25.0, 0.0))["mechanism"] == "sliding+toppling"
    blk = corner_box(1.2, 2.0)
    assert not k.tipping_check(blk)
    assert k.block_mechanism(blk, default=(30.0, 0.0))["mechanism"] == "stable"
    assert k.block_mechanism(blk, default=(25.0, 0.0))["mechanism"] == "wedge"
    assert k.tipping_check(corner_box(1.13, 2.0)) and not k.tipping_check(corner_box(1.145, 2.0))  # 0.5686 x 2 = 1.137


def test_tipping_check_equals_toppling_check_on_one_base():
    """3.4 on a single base face = the 3.3 weight-line rule (test 6 grid)."""
    for b in (0.3, 0.9, 1.7, 3.1):
        for psi in (12.0, 27.0, 41.0, 58.0):
            blk = column(b=b, h=2.0, psi=psi)
            base = k.contact_faces(blk)[0]
            assert k.tipping_check(blk) == k.toppling_check(blk, base), (b, psi)


def test_ambiguous_is_logged(caplog):
    """theta = 0: B holds the down-dip line, single on A and double are both valid -> 'ambiguous' + log (U54)."""
    with caplog.at_level("WARNING", logger="kinematics"):
        assert k.block_mechanism(corner_box(1.2, 2.0, theta=0.0))["mechanism"] == "ambiguous"
    assert "ambiguous" in caplog.text


def test_defaults_u38_u44():
    assert (k.PHI_DEFAULT, k.LAMBDA_DEFAULT, k.LAMBDA_TOPPLING, k.UNIT_WEIGHT) == (30.0, 20.0, 10.0, 27.0)
    blk = corner_box(1.2, 2.0)
    blk.update(id=7, sets=(0, 1), closed_by="second pass")
    row = k.analyse_blocks([blk])[0]
    assert abs(row["weight"] - 27.0 * 2.4) < 1e-9 and row["closed_by"] == "second pass"
    assert abs(k.analyse_blocks([blk], unit_weight=25.0)[0]["weight"] - 60.0) < 1e-9


def test_mode_does_not_depend_on_the_size_of_the_load():
    """s34: Ouray block 28055 (s31 bounded run, sets 1 3 4, volume 1.32e-10 m3, weight 3.58e-9 kN): its 3 contact
    normals gave 2 valid modes ('ambiguous') because the force tolerance had an absolute floor of 1e-9. Now the
    same mode (single on face 0, planar sliding) for any |A| from 1e-12 to 1e6."""
    faces = [dict(m=np.array(m)) for m in ([-0.5692416198362581, -0.22196063161207197, 0.7916422527003995],
                                           [-0.5809993464920121, 0.8086190904653544, -0.09260089584252465],
                                           [-0.8715908575477717, -0.04848504770385584, -0.48783047997054746])]
    for w in (1e-12, 27 * 1.3249453012613183e-10, 1.0, 1e6):
        m = k.mode_analysis(faces, (0.0, 0.0, -w))
        assert (m["mode"], m["faces"], m["n_valid"]) == ("single", (0,), 1), w
