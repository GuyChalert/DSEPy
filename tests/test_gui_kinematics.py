"""E3f pure parts of gui_kinematics (no Tk window, no pycc): parameters, FS / status rows, table values.

Worked example: planar block (tests/synthetic.planar_block, base dip 35 deg, dry, c = 0) slides on one face:
FS = tan(phi) / tan(psi_p) (Hoek & Bray planar FS with c = 0, no water; [PRE] eq. 1 p. 5 of
limit_equilibrium). phi 30 -> 0.8245 unstable; set override phi 40 -> 1.1983 marginal (target 1.5).
Tolerance 1e-6 relative (exact geometry, noise 0).
E4c: Goodman 1995 Table 1 (Geotechnique 45(3) p. 396, Fig. 24 / 26): only JP 110 removable, slides on set 3,
FS = tan(phi3) / tan(20 deg) (dry, c = 0), phi3 = 20 -> 1.0000 (tolerance: 2 decimals as shown).
"""
import numpy as np
import pytest

import gui_kinematics as gk
from kinematics_cc import groups_from_cloud
from rock_blocks import find_blocks, planes_from_groups
from tests.synthetic import FakeCloud, planar_block, slope_cut_cloud


def test_parse_params_defaults():
    p = gk.parse_params(gk.DEFAULTS)
    assert p == dict(actual=False, mode="plane", phi=30.0, c=0.0, gamma=27.0, target=1.5, W=None, H_max=None,
                     window_budget_s=120.0, min_block_thickness=0.01, fill=0.0, merge_angle_deg=5.0, min_volume=1e-4,
                     paint=True, colour_by="mechanism", default_mode="unlimited", set_modes={}, set_coverage={},
                     f_min=0.95)


def test_parse_params_per_set_persistence_u200_s84():
    p = gk.parse_params(dict(gk.DEFAULTS, persistence="seen", coverage="80",
                             per_set={1: ("unlimited", ""), 3: ("", "60,5")}))
    assert p["default_mode"] == "seen" and p["f_min"] == 0.8
    assert p["set_modes"] == {1: "unlimited"} and p["set_coverage"] == {3: 0.605}
    for bad in (dict(coverage="0"), dict(coverage="101"), dict(per_set={2: ("", "x")})):
        with pytest.raises(ValueError, match="coverage"):
            gk.parse_params(dict(gk.DEFAULTS, **bad))


def test_parse_params_s63_fields():
    """s63: pre-merge angle 0-90 deg (U92), minimum block volume >= 0 m3 (U82, 0 = keep all), paint options."""
    p = gk.parse_params(dict(gk.DEFAULTS, merge_angle="12,5", min_volume="0", paint=False, colour_by="class"))
    assert p["merge_angle_deg"] == 12.5 and p["min_volume"] == 0.0 and not p["paint"] and p["colour_by"] == "class"
    for key, bad in (("merge_angle", "91"), ("merge_angle", "-1"), ("min_volume", "-1e-4"), ("min_volume", "x")):
        with pytest.raises(ValueError, match=key):
            gk.parse_params(dict(gk.DEFAULTS, **{key: bad}))


def test_parse_params_options_and_errors():
    raw = dict(gk.DEFAULTS, persistence="actual", ground="mesh", no_budget=True, budget="x", W="4,5", H_max="2")
    p = gk.parse_params(raw)
    assert p["actual"] and p["mode"] == "mesh" and p["window_budget_s"] is None
    assert p["min_block_thickness"] == 0.01 and p["W"] == 4.5 and p["H_max"] == 2.0  # U200: merge only unlimited sets
    assert p["default_mode"] == "outline"
    for key, bad in (("phi", "95"), ("gamma", "0"), ("target", "0.9"), ("fill", "1.2"), ("budget", "0"),
                     ("c", "abc"), ("W", "-1")):
        with pytest.raises(ValueError, match=key):
            gk.parse_params(dict(gk.DEFAULTS, **{key: bad}))


@pytest.fixture(scope="module")
def planar():
    xyz, _, ans = planar_block(seed=1)
    P, F = slope_cut_cloud(xyz, ans, 0, [1, 2, 3, 4, 5])
    disc = planes_from_groups(groups_from_cloud(FakeCloud(P, F)))
    blocks, _ = find_blocks(P, disc, W=21.0, H_max=12.0)
    b = min(blocks, key=lambda b: np.linalg.norm(b["centroid"] - ans["vertices"].mean(axis=0)))
    return disc, blocks, b


def test_rows_planar_fs_and_set_override(planar):
    disc, blocks, b = planar
    p = gk.parse_params(gk.DEFAULTS)
    row = next(r for r in gk.compute_rows(blocks, disc, p) if r["id"] == b["id"])
    psi = np.radians(35.0)
    assert row["mechanism"] == "planar"
    assert row["FS"] == pytest.approx(np.tan(np.radians(30)) / np.tan(psi), rel=1e-6) and row["status"] == "unstable"
    props = {int(s): (40.0, 0.0) for s in b["sets"]}
    row = next(r for r in gk.compute_rows(blocks, disc, p, props) if r["id"] == b["id"])
    assert row["mechanism"] == "stable"  # c = 0 kinematic test (U41), but the FS still shows 'marginal'
    assert row["FS"] == pytest.approx(np.tan(np.radians(40)) / np.tan(psi), rel=1e-6) and row["status"] == "marginal"
    v = gk.table_values(row, True, disc)
    assert v[0] == "☑" and v[1] == b["id"] and v[3] == "stable" and v[4] == f"{row['FS']:.2f}" and v[5] == "marginal"


def test_crack_override_and_stable_rows(planar):
    disc, blocks, b = planar
    p = gk.parse_params(gk.DEFAULTS)
    row = next(r for r in gk.compute_rows(blocks, disc, p, cracks={b["id"]: None}) if r["id"] == b["id"])
    assert row["crack"] is None and gk.table_values(row, False, disc)[7] == "-"
    stable = gk.block_fs(b, dict(mechanism="stable", removable=False), disc, p)
    assert stable["status"] == "not removable" and np.isnan(stable["FS"])  # K2 s84
    assert gk.block_fs(b, dict(mechanism="ambiguous", removable=True), disc, p)["status"] == "unknown"


def test_water_lowers_fs_and_field_labels(planar):
    disc, blocks, b = planar
    p = gk.parse_params(gk.DEFAULTS)
    dry = next(r for r in gk.compute_rows(blocks, disc, p) if r["id"] == b["id"])
    wet = next(r for r in gk.compute_rows(blocks, disc, dict(p, fill=0.5)) if r["id"] == b["id"])
    assert 0 < wet["FS"] < dry["FS"]  # water pushes the block off its base (U44 fill ratio)
    assert set(dict(gk.ENTRIES)) == set(gk.DEFAULTS) - {"persistence", "ground", "no_budget", "paint", "colour_by"}
    import json
    from pathlib import Path
    en = json.loads((Path(gk.__file__).parent / "locales" / "en.json").read_text(encoding="utf-8"))["messages"]
    used = [k for _, k in gk.ENTRIES] + [f"kinematics.col_{c}" for c in gk.COLUMNS] + [
        f"keyblocks.col_{c}" for c in gk.JP_COLUMNS + gk.SUMMARY_COLUMNS if c not in ("jp", "fs", "volume")] + [
        "kinematics.key_blocks", "keyblocks.title", "keyblocks.set_level", "keyblocks.summary", "keyblocks.sets",
        "keyblocks.empty", "kinematics.small_dropped", "kinematics.paint", "kinematics.colour_by",
        "kinematics.colour_mechanism", "kinematics.colour_class", "kinematics.painted"]
    assert all(k in en for k in used)


def test_error_row_is_unknown_not_stable(planar):
    """s48: analyse_blocks leaves removable None on an 'error' row; block_fs must not call it 'stable' (U97)."""
    disc, _, b = planar
    out = gk.block_fs(b, dict(mechanism="error", removable=None), disc, gk.parse_params(gk.DEFAULTS))
    assert out["status"] == "unknown" and np.isnan(out["FS"])


def test_previous_run_other_cloud_dropped():
    """s48: a result of cloud 1 is not shown when the window opens on cloud 2; its parameters are kept."""
    raw = dict(gk.DEFAULTS, phi="35")
    res = dict(rows=[], raw=raw, cloud_id=1)
    assert gk.previous_run(res, 1) == (res, raw)
    assert gk.previous_run(res, 2) == (None, raw)
    assert gk.previous_run(None, 2) == (None, gk.DEFAULTS)


def test_key_blocks_on_stored_run(planar):
    """E4c: the planar block (FS 0.82 < 1) is a key block; JP table has 2^n codes; summary counts it."""
    disc, blocks, b = planar
    p = gk.parse_params(gk.DEFAULTS)
    rows = gk.compute_rows(blocks, disc, p)
    kb = gk.key_blocks(blocks, rows, disc, p, face=(35.0, 180.0))
    n = len(kb["sets"])
    assert len(kb["jps"]) == 2 ** n and kb["jps"][0]["code"] == "0" * n
    c = kb["checked"][b["id"]]
    assert c["cls"] == "key block" and len(c["code"]) == n
    row = next(r for r in rows if r["id"] == b["id"])
    assert gk.table_values(row, False, disc, c)[-2:] == (c["code"], "key block")
    assert gk.table_values(row, False, disc)[-2:] == ("", "")
    assert gk.key_blocks(blocks, rows, disc, p)["jps"] == []  # no free face: no set-level table


def test_jp_and_summary_values_goodman():
    from keyblock import analyse_sets
    sets = [(50.0, 220.0, 30.0), (40.0, 170.0, 25.0), (20.0, 70.0, 20.0)]
    rows = {r[0]: r for r in map(gk.jp_values, analyse_sets(sets, [(48.0, 35.0)]))}
    assert rows["110"] == ("110", "removable", "3", "1.00", "potential key block")
    assert rows["000"] == ("000", "infinite", "", "-", "stable")
    e = dict(code="110", n=3, volume=1.23456, counts={"stable": 1, "key block": 2}, n_agree=2)
    assert gk.summary_values(e) == ("110", 3, "1.235", "key block 2, stable 1", "2/3")


def test_free_face_is_cloud_plane():
    from kinematics import plane_normal
    n = plane_normal(40.0, 120.0)
    u = np.cross(n, (0, 0, 1.0)); u /= np.linalg.norm(u); v = np.cross(n, u)
    g = np.random.default_rng(0).uniform(-5, 5, (200, 2))
    d, a = gk.free_face(g[:, :1] * u + g[:, 1:] * v + (1.0, 2.0, 3.0))
    assert (d, a) == pytest.approx((40.0, 120.0), abs=1e-6)


def test_table_words_translated(planar):
    disc, blocks, b = planar
    row = next(r for r in gk.compute_rows(blocks, disc, gk.parse_params(gk.DEFAULTS)) if r["id"] == b["id"])
    kb = dict(code="01", cls="potential key block")
    v = gk.table_values(row, False, disc, kb, word=lambda w: "<" + gk.word_key(w) + ">")
    assert v[3] == "<kinematics.word_planar>" and v[5] == "<kinematics.word_unstable>"
    assert v[-1] == "<kinematics.word_potential_key_block>" and gk.word_key("sliding+toppling") == "kinematics.word_sliding_toppling"


def test_paint_without_pycc_only_logs(monkeypatch):
    """s66: the 3D painting is documented as 'a failure only logs'; that includes a missing pycc module."""
    import sys
    import types
    monkeypatch.setitem(sys.modules, "pycc", None)  # import pycc -> ImportError
    logs = []
    app = types.SimpleNamespace(tr=lambda k, **kw: k, log=logs.append,
                                kinematics_result=dict(blocks=[], rows=[], kb=None, params=dict(colour_by="mechanism")))
    gk._KinematicsMixin._paint_kinematics(app, None)
    assert logs == ["kinematics.error"]
