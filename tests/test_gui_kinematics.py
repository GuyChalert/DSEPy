"""E3f pure parts of gui_kinematics (no Tk window, no pycc): parameters, FS / status rows, table values.

Worked example: planar block (tests/synthetic.planar_block, base dip 35 deg, dry, c = 0) slides on one face:
FS = tan(phi) / tan(psi_p) (Hoek & Bray planar FS with c = 0, no water; [PRE] eq. 1 p. 5 of
limit_equilibrium). phi 30 -> 0.8245 unstable; set override phi 40 -> 1.1983 marginal (target 1.5).
Tolerance 1e-6 relative (exact geometry, noise 0).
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
                     window_budget_s=120.0, min_block_thickness=0.01, fill=0.0)


def test_parse_params_options_and_errors():
    raw = dict(gk.DEFAULTS, persistence="actual", ground="mesh", no_budget=True, budget="x", W="4,5", H_max="2")
    p = gk.parse_params(raw)
    assert p["actual"] and p["mode"] == "mesh" and p["window_budget_s"] is None
    assert p["min_block_thickness"] == 0.0 and p["W"] == 4.5 and p["H_max"] == 2.0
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
    assert stable["status"] == "stable" and np.isnan(stable["FS"])
    assert gk.block_fs(b, dict(mechanism="ambiguous", removable=True), disc, p)["status"] == "unknown"


def test_water_lowers_fs_and_field_labels(planar):
    disc, blocks, b = planar
    p = gk.parse_params(gk.DEFAULTS)
    dry = next(r for r in gk.compute_rows(blocks, disc, p) if r["id"] == b["id"])
    wet = next(r for r in gk.compute_rows(blocks, disc, dict(p, fill=0.5)) if r["id"] == b["id"])
    assert 0 < wet["FS"] < dry["FS"]  # water pushes the block off its base (U44 fill ratio)
    assert set(dict(gk.ENTRIES)) == set(gk.DEFAULTS) - {"persistence", "ground", "no_budget"}
    import json
    from pathlib import Path
    en = json.loads((Path(gk.__file__).parent / "locales" / "en.json").read_text(encoding="utf-8"))["messages"]
    used = [k for _, k in gk.ENTRIES] + [f"kinematics.col_{c}" for c in gk.COLUMNS]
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
