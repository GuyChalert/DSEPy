"""E5d pipeline + outputs (dev/DESIGN_E5.md 7, slice E5d item 4): limit_equilibrium.solve_block /
analyse_stability, stability_export (CSV, DXF, scalar-field values), gui_stability pure parts. No Tk window, no pycc.

Worked examples (each test states its tolerance):
- Planar block (tests/synthetic.planar_block: base 35 deg to 180, dry, c = 0, exact geometry): FS = tan phi / tan psi
  ([PRE] eq. 1 p. 5, Hoek, Practical Rock Engineering 2007, with c = 0, U = V = T = 0).
- Minimum required active force on one plane (DESIGN_E5 5; Hoek & Bray 1981 ch. 7 optimum anchor angle [V]):
  |T*| = W (F* sin psi - cos psi tan phi) / sqrt(F*^2 + tan^2 phi), at beta below the up-dip direction with
  tan beta = tan phi / F*, i.e. plunge beta - psi (negative = upwards), trend = dip direction + 180.
- Pseudo-static: worst horizontal direction = dip direction, FS = (cos psi - kh sin psi) tan phi / (sin psi + kh cos psi)
  ([PRE] eq. 1 p. 5 with alpha = kh, c = 0).
- Barton-Bandis base: phi_eff = phi_r + JRC log10(JCS / sigma_n), sigma_n = W cos psi / A ([SWt] 5.2.2 p. 19).
- Toppling box b x h on psi: FS_topple = (b/h) / tan psi, |T| = (F* M_over - M_res) / |r_perp| (as test_e5d).
"""

import csv
import json
from pathlib import Path

import numpy as np
import pytest

import gui_stability as gs
import limit_equilibrium as le
import stability_export as se
from kinematics import analyse_blocks
from kinematics_cc import groups_from_cloud
from rock_blocks import block_mesh, find_blocks, planes_from_groups
from tests.synthetic import FakeCloud, planar_block, slope_cut_cloud
from tests.test_limit_equilibrium_e5c import rect_block

PSI, PHI = np.radians(35.0), np.radians(30.0)


@pytest.fixture(scope="module")
def planar():
    xyz, _, ans = planar_block(seed=1)
    P, F = slope_cut_cloud(xyz, ans, 0, [1, 2, 3, 4, 5])
    disc = planes_from_groups(groups_from_cloud(FakeCloud(P, F)))
    blocks, _ = find_blocks(P, disc, W=21.0, H_max=12.0)
    b = min(blocks, key=lambda b: np.linalg.norm(b["centroid"] - ans["vertices"].mean(axis=0)))
    return disc, blocks, b, analyse_blocks(blocks, disc, 27.0)


def _row(rows, b):
    return next(r for r in rows if r["id"] == b["id"])


def test_planar_fs_and_required_force(planar):
    """FS 1e-6 rel; |T*| 1e-6 rel; direction 1e-6 deg; FS(A + T*) = target 1e-6 (U45 active force)."""
    disc, blocks, b, rows = planar
    r = _row(le.analyse_stability(blocks, rows, disc), b)
    assert r["FS"] == pytest.approx(np.tan(PHI) / np.tan(PSI), rel=1e-6)
    assert r["status"] == "unstable" and r["governs"] == "sliding" and r["mode_faces"].startswith("single:")
    W, F = 27.0 * b["volume"], 1.5
    hand = W * (F * np.sin(PSI) - np.cos(PSI) * np.tan(PHI)) / np.hypot(F, np.tan(PHI))
    assert r["required_force_kN"] == pytest.approx(hand, rel=1e-6)
    assert min(r["force_trend"], 360 - r["force_trend"]) == pytest.approx(0.0, abs=1e-6)
    assert r["force_plunge"] == pytest.approx(np.degrees(np.arctan(np.tan(PHI) / F)) - 35.0, abs=1e-6)
    props = {f["label"]: (30.0, 0.0) for f in le.contact_faces(b)}
    A = le.loads(b, 27.0)["A"] + r["T"]
    assert le.factor_of_safety(b, A, props)["FS"] == pytest.approx(F, rel=1e-6)
    assert r["weight"] == pytest.approx(W) and r["target_FS"] == 1.5 and r["water_method"] == ""


def test_worst_seismic_and_user_trend(planar):
    """Worst trend = dip direction 180 (+-0.05 deg grid); FS = [PRE] eq. 1 with alpha = kh (1e-5 rel)."""
    disc, blocks, b, rows = planar
    kh = 0.1
    r = _row(le.analyse_stability(blocks, rows, disc, dict(kh=kh)), b)
    assert r["seismic_trend"] == pytest.approx(180.0, abs=0.05)
    hand = (np.cos(PSI) - kh * np.sin(PSI)) * np.tan(PHI) / (np.sin(PSI) + kh * np.cos(PSI))
    assert r["FS"] == pytest.approx(hand, rel=1e-5)
    up = _row(le.analyse_stability(blocks, rows, disc, dict(kh=kh, seismic_trend=0.0)), b)  # into the slope
    assert up["seismic_trend"] == 0.0 and up["FS"] > np.tan(PHI) / np.tan(PSI) > r["FS"]


def test_water_set_override_ignored_and_rules(planar):
    """Water lowers FS ("hydrostatic": base + back crack + 2 side joints = > 2 joint faces, DESIGN_E5 2); set override phi 40 -> marginal (1e-6 rel);
    ignored blocks skipped; not removable -> stable, FS not computed; ambiguous -> unknown."""
    disc, blocks, b, rows = planar
    dry = _row(le.analyse_stability(blocks, rows, disc), b)
    wet = _row(le.analyse_stability(blocks, rows, disc, dict(fill=0.5)), b)
    assert 0 < wet["FS"] < dry["FS"] and wet["water_method"] == "hydrostatic" and wet["fill"] == 0.5
    sp = {int(s): (40.0, 0.0) for s in b["sets"]}
    r = _row(le.analyse_stability(blocks, rows, disc, set_props=sp), b)
    assert r["FS"] == pytest.approx(np.tan(np.radians(40)) / np.tan(PSI), rel=1e-6) and r["status"] == "marginal"
    assert all(x["id"] != b["id"] for x in le.analyse_stability(blocks, rows, disc, ignored={b["id"]}))
    stable = le.solve_block(b, dict(id=b["id"], mechanism="stable", removable=False), {})
    assert stable["status"] == "not removable" and np.isnan(stable["FS"]) and stable["required_force_kN"] == 0.0
    assert le.solve_block(b, dict(id=b["id"], mechanism="ambiguous", removable=True), {})["status"] == "unknown"
    calls = []
    assert le.analyse_stability(blocks, rows, disc, progress=lambda i, n: calls.append(i) or False) == []


def test_barton_bandis_by_set(planar):
    """Barton-Bandis on the base set: phi_eff = phi_r + JRC log10(JCS / sigma_n) (1e-6 deg), FS = tan phi_eff /
    tan psi (1e-6 rel); sigma_n = W cos psi / A_base."""
    disc, blocks, b, rows = planar
    mc = _row(le.analyse_stability(blocks, rows, disc), b)
    base = next(f for f in le.contact_faces(b) if str(f["label"]) == mc["mode_faces"].split(":")[1])
    sig = 27.0 * b["volume"] * np.cos(PSI) / base["area"]
    bb = {int(s): dict(phi_r=25.0, jrc=8.0, jcs=50.0 * sig) for s in b["sets"]}  # JCS/sigma_n 50 < cap 100 (U25)
    r = _row(le.analyse_stability(blocks, rows, disc, bb_by_set=bb), b)
    phi_eff = 25.0 + 8.0 * np.log10(50.0)
    assert float(r["sigma_n_kPa"]) == pytest.approx(sig, rel=1e-3)  # CSV text, 4 significant digits
    assert float(r["phi_eff_deg"]) == pytest.approx(phi_eff, abs=0.006)  # CSV text, 2 decimals
    assert r["FS"] == pytest.approx(np.tan(np.radians(phi_eff)) / np.tan(PSI), rel=1e-6)


def test_toppling_row_and_force():
    """Box 2 x 3 on 40 deg, toppling: FS_topple = (b/h)/tan psi (1e-9), |T| hand value (1e-9), governs toppling."""
    blk, b_, h, p = rect_block(2.0, 3.0, 40.0), 2.0, 3.0, np.radians(40.0)
    blk["id"] = 7
    r = le.solve_block(blk, dict(id=7, mechanism="toppling", removable=True, sets=(1,)), {0: (30.0, 0.0)})
    assert r["FS"] == pytest.approx((b_ / h) / np.tan(p), rel=1e-9) and r["governs"] == "toppling"
    Wm = 27.0 * b_ * h
    hand = (1.5 * Wm * np.sin(p) * h / 2 - Wm * np.cos(p) * b_ / 2) / np.hypot(b_ / 2, h / 2)
    assert r["required_force_kN"] == pytest.approx(hand, rel=1e-9) and r["sets"] == "J1"


def test_csv_dxf_and_fields(planar, tmp_path):
    """CSV columns / values; DXF re-read (ezdxf): one 3DFACE per block_mesh triangle on E5_<STATUS>, XDATA id /
    FS / force on the first face; status filter; field values NaN off blocks, FS inf -> cap."""
    disc, blocks, b, rows = planar
    res = le.analyse_stability(blocks, rows, disc)
    pc, pd = se.export_stability(str(tmp_path), blocks, res)
    with open(pc, encoding="utf-8") as f:
        got = list(csv.DictReader(f))
    assert tuple(got[0]) == se.CSV_COLUMNS and len(got) == len(res)
    g = next(x for x in got if x["id"] == str(b["id"]))
    assert float(g["FS"]) == pytest.approx(np.tan(PHI) / np.tan(PSI), rel=1e-5) and g["status"] == "unstable"
    import ezdxf
    doc = ezdxf.readfile(pd)
    faces = doc.modelspace().query("3DFACE")
    assert len(faces) == sum(len(block_mesh(x)[1]) for x in blocks if any(r["id"] == x["id"] for r in res))
    assert {f.dxf.layer for f in faces} == {"E5_" + r["status"].upper().replace(" ", "_") for r in res}
    xd = [f.get_xdata("DSEPY") for f in faces if f.has_xdata("DSEPY")]
    assert len(xd) == len(res)
    _, pd2 = se.export_stability(str(tmp_path), blocks, res, ("stable",))
    assert all(f.dxf.layer == "E5_STABLE" for f in ezdxf.readfile(pd2).modelspace().query("3DFACE"))
    rows2 = [dict(r, FS=np.inf) if r["id"] == b["id"] else r for r in res]
    vals = se.field_values([-1, b["id"]], rows2)
    assert np.isnan(vals["E5 FS"][0]) and vals["E5 FS"][1] == se.FS_FIELD_CAP
    assert vals["E5 required force (kN)"][1] == pytest.approx(_row(res, b)["required_force_kN"])


def test_gui_parse_table_and_locale_keys(planar):
    params, statuses = gs.parse_params(gs.DEFAULTS)
    assert params == dict(gamma=27.0, fill=0.0, kh=0.0, kv=0.0, seismic_trend=None, target=1.5)
    assert statuses == se.STATUSES
    p, st = gs.parse_params(dict(gs.DEFAULTS, trend="185,5", kv="-0.05", export_stable=False))
    assert p["seismic_trend"] == 185.5 and p["kv"] == -0.05 and "stable" not in st
    for key, bad in (("gamma", "0"), ("fill", "1.1"), ("kh", "-0.1"), ("trend", "361"), ("target", "0.9")):
        with pytest.raises(ValueError, match=key):
            gs.parse_params(dict(gs.DEFAULTS, **{key: bad}))
    disc, blocks, b, rows = planar
    v = gs.table_values(_row(le.analyse_stability(blocks, rows, disc), b))
    assert v[0] == b["id"] and v[2] == "0.82" and v[3] == "unstable" and v[5] == "0"
    en = json.loads((Path(gs.__file__).parent / "locales" / "en.json").read_text(encoding="utf-8"))["messages"]
    used = [k for _, k in gs.ENTRIES] + [gs.column_key(c) for c in gs.COLUMNS] + [
        f"stability.{k}" for k in ("title", "note", "loads", "compute", "export", "no_run", "error", "done",
                                   "export_done")] + ["kinematics.word_" + s.replace(" ", "_") for s in se.STATUSES]
    assert all(k in en for k in used)


def test_section_takes_loads_of_the_kinematics_run():
    """U47 (s69): the Stability section has only kh / kv / trend; gamma / fill / target come from the run."""
    from types import SimpleNamespace
    app = gs._StabilityMixin()
    app.kinematics_result = dict(raw=dict(gamma="25", fill="0.5", target="1.3", phi="35"))
    app.stability_vars = {k: SimpleNamespace(get=lambda d=d: d) for k, d in dict(gs.DEFAULTS, kh="0.1").items()
                          if k not in gs.KIN_KEYS}
    p, _ = gs.parse_params(app._stability_raw())
    assert p == dict(gamma=25.0, fill=0.5, kh=0.1, kv=0.0, seismic_trend=None, target=1.3)
    app._refresh_stability()  # no section built: nothing to do, no error


def test_failed_refresh_drops_the_old_rows(monkeypatch):
    """s74: after a Kinematics Run / recompute, a Stability re-run that fails (here a bad kh entry) clears the old
    E5 rows (stability_result and kinematics_result["stability"], old block ids) instead of keeping them for the
    stability export and Tools > Support."""
    from types import SimpleNamespace
    app = gs._StabilityMixin()
    cloud = SimpleNamespace(getUniqueID=lambda: 7)
    app.stability_cloud, app.stability_window = cloud, None
    app.stability_tree = SimpleNamespace(winfo_exists=lambda: True, get_children=lambda: (), delete=lambda *a: None)
    app.stability_result = dict(rows=[dict(id=3)], params={}, cloud_id=7)
    app.kinematics_result = dict(cloud_id=7, raw={}, stability=[dict(id=3)])
    app.stability_vars = {k: SimpleNamespace(get=lambda d=d: d) for k, d in dict(gs.DEFAULTS, kh="x").items()
                          if k not in gs.KIN_KEYS}
    app.tr = lambda k, **kw: k
    monkeypatch.setattr(gs.messagebox, "showerror", lambda *a, **k: None)
    app._refresh_stability()
    assert app.stability_result is None and "stability" not in app.kinematics_result
