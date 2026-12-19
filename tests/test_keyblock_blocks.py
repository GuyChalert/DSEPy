"""E4b key-block check of E3's real blocks (keyblock.check_blocks / summary, design item 7). Synthetic E3 cases
(tests/synthetic: planar block, wedge, key block) through the E3e pipeline; exact class answers, volumes 1e-9."""

import numpy as np
import pytest

import keyblock as kb
import kinematics as k
from kinematics import plane_normal
from tests.synthetic import key_block, planar_block, wedge_block
from tests.test_blocks_pipeline import run_case
from tests.test_keyblock import KEY, _block


@pytest.mark.parametrize("gen, joints, code, mode, label", [
    (planar_block, [1, 2, 3, 4, 5], "01101", "single", "1"),  # above base, between sides, below back, below top
    (wedge_block, [1, 2, 3], "001", "double", "12"),  # above A and B, below the crest
    (key_block, [1, 2, 3], "011", "single", "1"),  # tests/test_keyblock KEY: JP 011 slides on the base
])
def test_synthetic_blocks_agree_with_set_level(gen, joints, code, mode, label):
    _, disc, blocks, b, _, _ = run_case(gen, 0, joints)
    checked = kb.check_blocks(blocks, k.analyse_blocks(blocks, disc), disc)
    c = next(c for c in checked if c["id"] == b["id"])
    assert (c["code"], c["both_sides"], c["cls"], c["mode"]) == (code, (), "key block", mode)
    assert (c["set_level"]["type"], c["set_level"]["label"], c["set_level"]["cls"]) == ("removable", label, "key block")
    assert all(c["agrees"] and c["note"] == "" for c in checked)  # every block of the run, incl. not removable ones


def test_summary_sums_and_e5_fs_override():
    _, disc, blocks, b, _, _ = run_case(planar_block, 0, [1, 2, 3, 4, 5])
    rows = k.analyse_blocks(blocks, disc)
    checked = kb.check_blocks(blocks, rows, disc)
    s = kb.summary(checked)
    assert [e["code"] for e in s] == sorted({c["code"] for c in checked})
    assert sum(e["n"] for e in s) == len(blocks)
    assert sum(e["volume"] for e in s) == pytest.approx(sum(b["volume"] for b in blocks), rel=1e-9)
    assert sum(sum(e["counts"].values()) for e in s) == len(blocks)
    # E5 FS (e.g. a Barton-Bandis strength) over 1 on the sliding block: potential key block, differs from the
    # set level (phi 30 on a 35 deg base: FS 0.82) with a note
    c = next(c for c in kb.check_blocks(blocks, rows, disc, fs={b["id"]: 1.2}) if c["id"] == b["id"])
    assert (c["cls"], c["agrees"]) == ("potential key block", False) and c["note"].startswith("mode or friction")


def test_step_block_removable_jp_but_not_removable():
    """A fused non-convex block (finite persistence, rock bridge glued by fuse_pieces) whose main corner is the
    removable key-block JP 011, plus a step: a second, non-persistent base-set plane facing down onto the block
    (label 3, m = -n_base). The set level (infinite planes, one corner) says key block; the real block has faces on
    both sides of the base set, so no translation leaves it (kinematics.removable false): "not removable",
    agrees False, note names the set. Faces only (the classification reads label, m, area)."""
    blk = _block(KEY, "011", [(70.0, 180.0), (0.0, 0.0)])
    n0 = plane_normal(*KEY[0][:2])
    step = dict(label=3, m=-n0, area=0.5, polygon=np.zeros((3, 3)), free=False)
    block = dict(id=7, faces=blk["faces"] + [step], volume=10.0, sets=(0, 1, 2), slope_face=(70.0, 180.0),
                 centroid=np.vstack([f["polygon"] for f in blk["faces"]]).mean(axis=0))
    disc = dict(normals=np.array([plane_normal(*s[:2]) for s in KEY] + [n0]), set_ids=np.array([0, 1, 2, 0]))
    rows = k.analyse_blocks([block], disc)
    (c,) = kb.check_blocks([block], rows, disc)
    assert (c["code"], c["both_sides"]) == ("011", (0,))  # base set: 1.0 above vs 0.5 below -> "0"
    assert (c["set_level"]["type"], c["set_level"]["cls"]) == ("removable", "key block")
    assert (c["cls"], c["agrees"]) == ("not removable", False) and "both sides of set(s) [0]" in c["note"]
    # without the step: the same corner is a key block and agrees
    block["faces"] = blk["faces"]
    (c,) = kb.check_blocks([block], k.analyse_blocks([block], disc), disc)
    assert (c["cls"], c["both_sides"], c["agrees"]) == ("key block", (), True)


def test_absent_set_is_x_and_left_out_of_the_set_level():
    blk = _block(KEY, "011", [(70.0, 180.0), (0.0, 0.0)])
    disc = dict(normals=np.array([plane_normal(*s[:2]) for s in KEY] + [plane_normal(10.0, 0.0)]),
                set_ids=np.array([0, 1, 2, 5]))
    block = dict(id=1, faces=blk["faces"], volume=1.0, sets=(0, 1, 2), slope_face=(70.0, 180.0),
                 centroid=np.vstack([f["polygon"] for f in blk["faces"]]).mean(axis=0))
    (c,) = kb.check_blocks([block], k.analyse_blocks([block], disc), disc)
    assert c["code"] == "011x" and c["set_level"]["code"] == "011" and c["agrees"]


def test_rotation_and_ambiguous_are_not_key_blocks_k3_s84():
    """K3 (Goodman 1995 pp. 400-401): key blocks are translational; toppling -> 'rotation', ambiguous ->
    'unresolved'; sliding+toppling still slides -> 'key block'."""
    row = dict(removable=True, mode="none")
    assert kb._block_class(dict(row, mechanism="toppling"), None) == "rotation"
    assert kb._block_class(dict(row, mechanism="ambiguous"), None) == "unresolved"
    assert kb._block_class(dict(row, mechanism="sliding+toppling"), None) == "key block"
