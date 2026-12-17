"""E4a set-level key block theory (keyblock.py). Worked example: Goodman 1995, Geotechnique 45(3), Table 1 p. 394,
Fig. 24 and Fig. 26 p. 397. Exact (combinatorial) answers; FS tolerance 1e-9."""

import numpy as np
import pytest

import keyblock as kb
from kinematics import mode_analysis, plane_normal, removable
from rock_blocks import convex_from_halfspaces

GOODMAN = [(50.0, 220.0, 30.0), (40.0, 170.0, 25.0), (20.0, 70.0, 20.0)]  # Table 1 (+ Fig. 29 friction angles)
GOODMAN_FACE = [(48.0, 35.0)]  # p. 396: free surface dipping 48 deg to azimuth 35 deg


def by_code(res):
    return {r["code"]: r for r in res}


def test_goodman_1995_only_jp_110_removable():
    res = by_code(kb.analyse_sets(GOODMAN, GOODMAN_FACE))
    assert len(res) == 8
    assert [c for c, r in res.items() if r["type"] == "removable"] == ["110"]  # Fig. 24
    assert all(r["type"] == "infinite" for c, r in res.items() if c != "110")  # 3 sets: no empty JP


def test_goodman_1995_modes_under_gravity_fig26():
    # Fig. 26: each JP has one label among 0, 1, 2, 3, 12, 13, 23 (7 drawn) and one JP has no mode (held).
    labels = []
    for c in ("000", "001", "010", "011", "100", "101", "110", "111"):
        m = mode_analysis([dict(m=v) for v in kb.jp_normals(GOODMAN, c)], (0.0, 0.0, -1.0))
        assert m["n_valid"] <= 1
        labels.append({"lifting": "0", "none": "-"}.get(m["mode"], "".join(str(i + 1) for i in m["faces"])))
    assert sorted(labels) == sorted(["0", "1", "2", "3", "12", "13", "23", "-"])
    assert labels[7] == "0"  # 111: below all three joints, contains the downward vertical -> lifting (falls)


def test_goodman_1995_jp_110_slides_on_set_3():
    r = by_code(kb.analyse_sets(GOODMAN, GOODMAN_FACE))["110"]
    assert (r["mode"], r["label"]) == ("single", "3")
    assert r["s"] @ plane_normal(20.0, 70.0) == pytest.approx(0.0, abs=1e-12)  # slides in joint 3, down its dip
    assert r["s"][2] == pytest.approx(-np.sin(np.radians(20.0)), abs=1e-12)
    # single plane under gravity: FS = tan(phi) / tan(dip) (Hoek & Bray planar, dry, c = 0)
    for phi, cls in ((15.0, "key block"), (25.0, "potential key block")):
        s = [GOODMAN[0], GOODMAN[1], (20.0, 70.0, phi)]
        r = by_code(kb.analyse_sets(s, GOODMAN_FACE))["110"]
        assert r["fs"] == pytest.approx(np.tan(np.radians(phi)) / np.tan(np.radians(20.0)), abs=1e-9)
        assert r["cls"] == cls


def test_single_set_two_jps_both_infinite():
    res = kb.analyse_sets([(30.0, 0.0)], [(0.0, 0.0)])
    assert [r["code"] for r in res] == ["0", "1"]
    assert all(r["type"] == "infinite" for r in res)  # a half-space always reaches into the rock


def test_symmetric_corner_one_removable_jp_held():
    # three orthogonal sets, normals at equal angles to the vertical (dip 54.74), horizontal ground:
    # exactly one removable JP, 000 (apex-down tetrahedron below the ground); gravity is along the axis of
    # symmetry, inside the cone of the outward normals -> no mode, stable even without friction.
    d = np.degrees(np.arccos(1 / np.sqrt(3)))
    res = kb.analyse_sets([(d, 0.0), (d, 120.0), (d, 240.0)], [(0.0, 0.0)])
    rem = [r for r in res if r["type"] == "removable"]
    assert [r["code"] for r in rem] == ["000"]
    assert (rem[0]["mode"], rem[0]["cls"]) == ("none", "stable")
    # tilt the resultant (e.g. a horizontal seismic force) -> the same JP gets a sliding mode
    r = kb.analyse_jp([(d, 0.0), (d, 120.0), (d, 240.0)], "000", [(0.0, 0.0)], A=(0.0, -2.0, -1.0))  # 63 deg off vertical: out of the safe cone
    assert r["mode"] in ("single", "double")


def test_parallel_strike_planar_is_infinite_and_tapered():
    # base joint striking with the slope face, no lateral release: the block pyramid holds the strike line.
    faces = [(70.0, 180.0), (0.0, 0.0)]
    assert kb.analyse_jp([(35.0, 180.0)], "0", faces)["type"] == "infinite"
    # two parallel sets taken on opposite outer sides: empty JP -> tapered
    assert kb.analyse_jp([(35.0, 180.0), (35.0, 180.0)], "01", faces)["type"] == "tapered"


KEY = [(35.0, 180.0, 30.0), (70.0, 280.0, 30.0), (70.0, 80.0, 30.0)]  # tests/synthetic.DEFAULT_KEYBLOCK joints


def test_slope_with_crest_planar_key_block():
    res = by_code(kb.analyse_sets(KEY, [(70.0, 180.0), (0.0, 0.0)]))
    r = res["011"]  # above the base, between the two side joints
    assert r["type"] == "removable"
    assert (r["label"], r["cls"]) == ("1", "key block")  # slides on the base, FS = tan30/tan35 = 0.82
    assert r["fs"] == pytest.approx(np.tan(np.radians(30)) / np.tan(np.radians(35)), abs=1e-9)


def _block(sets, code, free_faces, h=5.0):
    """JP cone (apex at the origin) cut by the free faces through (0, 0, h): the real polyhedron, or None
    (empty) / "open" (unbounded)."""
    rows = [np.r_[-m, 0.0] for m in kb.jp_normals(sets, code)]  # m.x >= 0  <=>  -m.x <= 0
    rows += [np.r_[plane_normal(*f), -plane_normal(*f) @ (0.0, 0.0, h)] for f in free_faces]
    try:
        p = convex_from_halfspaces(np.array(rows), labels=list(range(len(sets))) + [-1] * len(free_faces))
    except ValueError:
        return "open"
    if p is None:
        return None
    H = p["halfspaces"]
    return dict(faces=[dict(label=f["label"], m=-H[f["row"], :3] / np.linalg.norm(H[f["row"], :3]), area=1.0,
                            polygon=p["vertices"][f["vertices"]]) for f in p["faces"]])


@pytest.mark.parametrize("sets, faces", [(GOODMAN, GOODMAN_FACE), (KEY, [(70.0, 180.0), (0.0, 0.0)])])
def test_shi_theorem_agrees_with_real_blocks_and_kinematics(sets, faces):
    # link to E4b: the set-level answer equals the geometry of the actual block, and kinematics' block-level
    # removable / mode_analysis (DESIGN_E3 2.6) give the same answer on that block.
    for r in kb.analyse_sets(sets, faces):
        blk = _block(sets, r["code"], faces)
        if r["type"] == "infinite":
            assert blk == "open", r["code"]
            continue
        assert r["type"] == "removable" and isinstance(blk, dict), r["code"]
        assert removable(blk)
        joint = [f for f in blk["faces"] if f["label"] >= 0]
        m = mode_analysis(joint, (0.0, 0.0, -1.0))
        assert m["mode"] == r["mode"]
        assert sorted(joint[i]["label"] for i in m["faces"]) == sorted(r["faces"])
