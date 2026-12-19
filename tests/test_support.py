"""E7b Support window pure parts (gui_support) and exports (support_export). Worked example: the planar block of
tests/test_bolt_design.py (10 x 2 x 1 m on a joint psi 35 deg, phi 30, c 0, gamma 27, FS0 = tan 30 / tan 35)."""

import csv
import math

import numpy as np
import pytest

import bolt_catalogue as bc
import bolt_design as bd
import gui_support as gs
import limit_equilibrium as le
import support_export as se
from tests.test_limit_equilibrium_e5c import rect_block

PROPS = {0: (30.0, 0.0)}


@pytest.fixture(scope="module")
def run():
    blk = dict(rect_block(10.0, 2.0, 35.0), id=0)
    row = le.solve_block(blk, dict(id=0, mechanism="sliding", removable=True), PROPS)
    cat = bc.load_catalogue(user="")
    results = {0: bd.design_block(blk, row, PROPS, cat)}
    return blk, row, cat, results


def test_parse_params_defaults_and_errors():
    """Defaults round-trip to BOLT_DEFAULTS (tau of sandstone 100 psi = 689.5 kPa, entry rounded to 1 kPa)."""
    p = gs.parse_params(gs.DEFAULTS)
    for k in ("load_factor", "plunge_min", "plunge_max", "s_min", "s_max", "fs_bond", "hole_factor", "rock",
              "free_min", "free_margin"):
        assert p["bolt"][k] == bd.BOLT_DEFAULTS[k]
    assert p["bolt"]["l_bond_min"] == pytest.approx(bd.BOLT_DEFAULTS["l_bond_min"], abs=1e-3)
    assert p["bolt"]["bond_table"]["sandstone"] == pytest.approx(689.5, abs=0.5)
    assert p["goal"] == "cost" and p["diameter_mm"] is None and p["type_text"] is None
    p = gs.parse_params(dict(gs.DEFAULTS, goal="length", diameter="32", type_text=" R32N ", tau="1000,5"))
    assert (p["goal"], p["diameter_mm"], p["type_text"], p["bolt"]["bond_table"]["sandstone"]) == (
        "length", 32.0, "R32N", 1000.5)
    for key, bad in (("load_factor", "0"), ("load_factor", "1.2"), ("plunge_max", "-10"), ("s_max", "0.5"),
                     ("tau", "0"), ("fs_bond", "x"), ("diameter", "-3"), ("free_min", "-0.1"),
                     ("free_margin", "x")):
        with pytest.raises(ValueError) as e:
            gs.parse_params(dict(gs.DEFAULTS, **{key: bad}))
        assert e.value.args[0] == key


def test_support_rows_filters(run):
    _, row, _, _ = run
    rows = [dict(row, id=1), dict(row, id=2, status="marginal"), dict(row, id=3, status="stable"),
            dict(row, id=4)]
    res = dict(cloud_id=7, stability=rows, ignored={4})
    assert [r["id"] for r in gs.support_rows(res, 7)] == [1, 2]
    assert gs.support_rows(res, 8) == [] and gs.support_rows(dict(cloud_id=7), 7) == [] and gs.support_rows(None, 7) == []


def test_block_props_global_and_set_override(run):
    blk = run[0]
    res = dict(params=dict(phi=30.0, c=0.0), disc=None, set_props={})
    assert gs.block_props(blk, res) == PROPS
    res = dict(params=dict(phi=30.0, c=0.0), disc=dict(set_ids=np.array([5])), set_props={5: (25.0, 10.0)})
    assert gs.block_props(blk, res) == {0: (25.0, 10.0)}


def test_set_user_price_add_change_remove(tmp_path, run):
    """Price saved to the user file -> load_catalogue shows status "user" and the price; an empty price removes it
    and the shipped status comes back."""
    cat = run[2]
    bar = next(r for r in cat if r["price_status"] == "none")
    path = str(tmp_path / "user.csv")
    rows = gs.set_user_price([], bar, "12,5", today="2026-12-17")
    bc.save_user_rows(rows, path)
    got = next(r for r in bc.load_catalogue(user=path) if bc._key(r) == bc._key(bar))
    assert (got["unit_price_per_m"], got["price_status"], got["date"]) == (12.5, "user", "2026-12-17")
    assert gs.catalogue_values(got)[4:] == ("12.5 EUR", "user 2026-12-17")
    rows = gs.set_user_price(bc._read(path), bar, "14")
    assert len(rows) == 1 and rows[0]["unit_price_per_m"] == "14"
    assert gs.set_user_price(rows, bar, " ") == []
    with pytest.raises(ValueError):
        gs.set_user_price([], bar, "-1")


def test_quote_items_and_text(run):
    """Per maker: its best fitting option per block, metres and bolts summed over blocks (two equal blocks = 2x)."""
    results = run[3]
    o = next(o for o in results[0] if o["ok"])
    items = gs.quote_items({0: results[0], 1: results[0]}, o["maker"])
    assert len(items) == 1 and items[0]["type"] == o["type"]
    assert items[0]["metres"] == pytest.approx(2 * o["total_length_m"], rel=1e-12) and items[0]["count"] == 2 * o["n"]
    assert gs.quote_items(results, "nobody") == []
    text = bc.quote_request(o["maker"], items)
    assert f"{2 * o['total_length_m']:.1f} m, {2 * o['n']} bolts" in text


def test_volume_and_bolt_rows(run):
    _, row, _, results = run
    o = results[0][0]
    v = se.volume_rows(results, [row])
    assert len(v) == 1 and v[0]["n"] == o["n"] and v[0]["FS_after"] == pytest.approx(1.5, rel=1e-6)
    vals = gs.volume_values(v[0])
    assert len(vals) == len(gs.RESULT_COLUMNS) and vals[4] == "passive"
    assert vals[0] == 0 and vals[3] == o["n"] and vals[7] == f"{o['total_length_m']:.1f}"
    b = se.bolt_rows(results)
    assert len(b) == o["n"] and [x["bolt"] for x in b] == list(range(1, o["n"] + 1))
    for x, h, e, L in zip(b, o["heads"], o["ends"], o["lengths"]):
        assert np.allclose([x["head_x"], x["head_y"], x["head_z"]], h)
        assert math.dist((x["head_x"], x["head_y"], x["head_z"]), (x["end_x"], x["end_y"], x["end_z"])) == \
            pytest.approx(L, rel=1e-12)
        assert x["free_length_m"] + x["bond_length_m"] == pytest.approx(L, rel=1e-12)
    assert v[0]["free_min_m"] == 0.5 and v[0]["free_margin_m"] == 0.5
    empty = se.volume_rows({0: []}, [row])
    assert empty[0]["n"] == 0 and gs.volume_values(empty[0])[3] == 0 and len(gs.volume_values(empty[0])) == len(gs.RESULT_COLUMNS) and se.bolt_rows({0: []}) == []


def test_export_files(tmp_path, run):
    ezdxf = pytest.importorskip("ezdxf")
    _, row, _, results = run
    o = results[0][0]
    vol, bolts, dxf = se.export_support(str(tmp_path), results, [row])
    with open(vol, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert tuple(rows[0]) == se.VOLUME_COLUMNS and rows[0]["n"] == str(o["n"])
    with open(bolts, encoding="utf-8") as f:
        assert len(list(csv.DictReader(f))) == o["n"]
    doc = ezdxf.readfile(dxf)
    lines = list(doc.modelspace().query("LINE"))
    assert len(lines) == o["n"] and {ln.dxf.layer for ln in lines} == {"E7_UNSTABLE"}
    L = [np.linalg.norm(np.subtract(ln.dxf.end, ln.dxf.start)) for ln in lines]
    assert np.allclose(sorted(L), sorted(o["lengths"]), rtol=1e-9)
    assert lines[0].get_xdata("DSEPY")[1].value == 0.0


def test_run_support_on_a_kinematics_run(monkeypatch, run):
    """_run_support on a fake app: designs the E5 row of the run's cloud with the run's strengths and the stability
    params (tau entry rounded to 689 kPa vs 689.48: lengths within 1e-3 rel), stores the result before the CloudCompare output (a pycc failure only logs, as gui_rockfall s66)."""
    import sys
    import types
    import gui_progress
    blk, row, cat, results = run

    class Dlg:
        lbl_title = types.SimpleNamespace(config=lambda **k: None)
        def __init__(self, *a): pass
        def update_progress(self, *a): return True
        def close(self): pass

    def boom(*a, **k):
        raise RuntimeError("cloud deleted")

    monkeypatch.setattr(gui_progress, "DSEProgressDialog", Dlg)
    monkeypatch.setitem(sys.modules, "pycc", types.SimpleNamespace(GetInstance=boom))
    logs = []
    cloud = types.SimpleNamespace(getUniqueID=lambda: 4, getName=lambda: "c")
    kin = dict(cloud_id=4, blocks=[blk], stability=[row], ignored=set(), disc=None, set_props={},
               params=dict(phi=30.0, c=0.0))
    app = types.SimpleNamespace(tr=lambda k, **kw: k, log=logs.append, root=None, support_window=None,
                                support_cloud=cloud, support_catalogue=cat, kinematics_result=kin,
                                stability_result=dict(cloud_id=4, params=dict(le.STABILITY_DEFAULTS)))
    app._fill_support_results = lambda: None
    app._paint_support = lambda c, b: gs._SupportMixin._paint_support(app, c, b)
    gs._SupportMixin._run_support(app, dict(gs.DEFAULTS))
    got = app.support_result["results"][0]
    assert [o["total_length_m"] for o in got] == pytest.approx([o["total_length_m"] for o in results[0]], rel=1e-3)
    assert app.support_result["cloud_id"] == 4 and "support.done" in logs and "support.error" in logs


def test_set_price_never_rewrites_an_unreadable_user_file(monkeypatch, tmp_path, run):
    """s74: a user file Set price cannot read (here: no "type" column) is reported and left byte for byte as it was;
    the catalogue then loads the shipped bars only (logged), so the window still opens."""
    import types
    _, _, cat, _ = run
    path = tmp_path / "DSE" / "bolt_catalogue_user.csv"
    path.parent.mkdir()
    path.write_bytes("Typ;Preis\nA;9\n".encode("cp1252"))
    monkeypatch.setenv("APPDATA", str(tmp_path))
    errors, logs = [], []
    monkeypatch.setattr(gs.messagebox, "showerror", lambda *a, **k: errors.append(a))
    app = types.SimpleNamespace(tr=lambda k, **kw: k, log=logs.append, support_window=None,
                                _selected_bar=lambda: cat[0])
    gs._SupportMixin._set_support_price(app, "12")
    assert errors and path.read_bytes() == "Typ;Preis\nA;9\n".encode("cp1252")
    tree = types.SimpleNamespace(selection=lambda: (), delete=lambda *a: None, get_children=lambda: (),
                                 insert=lambda *a, **k: None, exists=lambda i: False, selection_set=lambda s: None)
    app.support_cat_tree = tree
    gs._SupportMixin._load_support_catalogue(app)
    assert len(app.support_catalogue) == len(cat) and "support.error" in logs


def test_paint_support_skips_empty_group(monkeypatch):
    """s76 (s74 nit): no option fits -> the old "Support - <cloud>" group is removed and no empty one is added."""
    import sys
    import types
    old = types.SimpleNamespace(getName=lambda: "Support - c")
    kids, added, removed = [old], [], []
    root = types.SimpleNamespace(getChildrenNumber=lambda: len(kids), getChild=lambda i: kids[i])
    cc = types.SimpleNamespace(dbRootObject=lambda: root, removeFromDB=lambda o: (removed.append(o), kids.remove(o)),
                               addToDB=added.append, updateUI=lambda: None, redrawAll=lambda: None)
    monkeypatch.setitem(sys.modules, "pycc", types.SimpleNamespace(GetInstance=lambda: cc))
    cloud = types.SimpleNamespace(getName=lambda: "c")
    gs._SupportMixin._paint_support(None, cloud, {0: None, 1: dict(ok=False)})
    assert removed == [old] and added == []


def test_parse_params_1lb_fields_s90():
    """1l-B fields: defaults give BOLT_DEFAULTS (mode, share, ticks, method, preset, factors) and bolt_design.GROUT's
    grout-bar bonds; factors < 1, FS_d <= 0 and bond <= 0 are refused; resin bond goes to both resin keys."""
    b = gs.parse_params(gs.DEFAULTS)["bolt"]
    for k in ("mode", "share", "grout_free", "temporary", "method", "preset", "gamma_tanphi", "gamma_c", "fs_d",
              "gamma_a", "xi", "gamma_s"):
        assert b[k] == bd.BOLT_DEFAULTS[k], k
    for g in ("cement", "resin"):
        for k in ("tau_gb_kpa", "tau_gb_threadbar_kpa"):
            assert b["grout_table"][g][k] == bd.GROUT[g][k]
    b = gs.parse_params(dict(gs.DEFAULTS, mode="tensioned", share="sum", grout_free="0", temporary="1",
                             method="limit_state", tau_gb_resin="6000", gamma_c="1,4"))["bolt"]
    assert (b["mode"], b["share"], b["grout_free"], b["temporary"], b["method"], b["gamma_c"]) == (
        "tensioned", "sum", False, True, "limit_state", 1.4)
    assert b["grout_table"]["resin"]["tau_gb_kpa"] == b["grout_table"]["resin"]["tau_gb_threadbar_kpa"] == 6000.0
    for key, bad in (("gamma_c", "0.9"), ("gamma_s", "x"), ("fs_d", "0"), ("tau_gb_resin", "0"),
                     ("tau_gb_threadbar", "-1")):
        with pytest.raises(ValueError) as e:
            gs.parse_params(dict(gs.DEFAULTS, **{key: bad}))
        assert e.value.args[0] == key and key in gs.LABELS


def test_preset_values_s90():
    """Preset -> entry texts: DA2* FS_d 1.35 x 1.1 = 1.485 (SPEC s89); Italy temporary, 3 profiles: gamma_R 1.1,
    xi_a3 1.70 (NTC Tab. 6.6.I, 6.6.III); France empty (U202) and a bad profile count raise."""
    assert gs.preset_values("EN 1997-1 DA2*", False, "1")["fs_d"] == "1.485"
    it = gs.preset_values("Italy NTC 2018", True, " 3 ")
    assert (it["gamma_a"], it["xi"], it["gamma_c"], it["fs_d"]) == ("1.1", "1.7", "1.4", "1.1")
    assert gs.preset_values("Italy NTC 2018", False, "9")["xi"] == "1.6"
    with pytest.raises(ValueError) as e:
        gs.preset_values("France NF P94-282 / NF P94-270", False, "1")
    assert e.value.args[0] != "profiles"
    for bad in ("0", "x"):
        with pytest.raises(ValueError, match="profiles"):
            gs.preset_values("Italy NTC 2018", False, bad)
    p = gs.parse_params(dict(gs.DEFAULTS, **gs.preset_values("EN 1997-1 DA2*", False, "1")))["bolt"]
    assert p["fs_d"] == pytest.approx(1.485, abs=1e-12)


def _fake_run(monkeypatch, blk, row, cat, raw, tensioned=(None, set()), c=0.0, target=le.TARGET_FS):
    """_run_support on a fake app (no Tk, no pycc) with one block and its E5 row -> the app's support_result."""
    import types
    import gui_progress

    class Dlg:
        lbl_title = types.SimpleNamespace(config=lambda **k: None)
        def __init__(self, *a): pass
        def update_progress(self, *a): return True
        def close(self): pass

    monkeypatch.setattr(gui_progress, "DSEProgressDialog", Dlg)
    for name in ("showinfo", "showerror"):  # a real Tk box would hang pytest (s83c)
        monkeypatch.setattr(gs.messagebox, name, lambda *a, **k: None)
    cloud = types.SimpleNamespace(getUniqueID=lambda: 4, getName=lambda: "c")
    kin = dict(cloud_id=4, blocks=[blk], stability=[row], ignored=set(), disc=None, set_props={},
               params=dict(phi=30.0, c=c))
    app = types.SimpleNamespace(tr=lambda k, **kw: k, log=lambda *a: None, root=None, support_window=None,
                                support_cloud=cloud, support_catalogue=cat, kinematics_result=kin,
                                stability_result=dict(cloud_id=4, params=dict(le.STABILITY_DEFAULTS, target=target)),
                                support_tensioned=tensioned)
    app._fill_support_results = lambda: None
    app._paint_support = lambda c, b: None
    gs._SupportMixin._run_support(app, raw)
    return getattr(app, "support_result", None)


def test_run_support_per_block_tensioned_and_limit_state_s90(monkeypatch, run):
    """B1 per-block tick: block 0 in support_tensioned (same cloud) is designed tensioned in a passive run; a tick
    stored for another cloud is ignored. Limit state + preset reach the option and the volume CSV row."""
    blk, row, cat, _ = run
    design = lambda raw, tensioned: _fake_run(monkeypatch, blk, row, cat, raw, tensioned)["results"][0]

    assert {o["mode"] for o in design(dict(gs.DEFAULTS), (4, {0}))} == {"tensioned"}
    assert {o["mode"] for o in design(dict(gs.DEFAULTS), (5, {0}))} == {"passive"}
    raw = dict(gs.DEFAULTS, method="limit_state", preset="EN 1997-1 DA2*",
               **gs.preset_values("EN 1997-1 DA2*", False, "1"))
    opts = design(raw, (None, set()))
    o = opts[0]
    assert o["ok"] and o["method"] == "limit_state" and o["target_FS"] == pytest.approx(1.485, abs=1e-12)
    v = se.volume_rows({0: opts}, [row])[0]
    assert v["preset"] == "EN 1997-1 DA2*" and v["gamma_a"] == 1.1 and v["grout_free"] is True


def test_limit_state_rechecks_stable_blocks_s90(monkeypatch, run):
    """User 2026-12-19 (s90): in limit state the E5-stable blocks get the factored check too. Planar block 10 x 2 x 1 m
    (W 540 kN, base 10 m2) on psi 35, phi 30, E5 target 1.3. c 15 kPa: FS 1.309 'stable'; Italy NTC (tan phi / 1.25,
    c / 1.4) gives (W cos psi tan30 / 1.25 + 10 x 15 / 1.4) / (W sin psi) = 1.0056 < FS_d 1.1 -> bolted to >= 1.1
    (1e-9 on the factored FS, 1e-6 on FS_d). c 20 kPa: factored 1.121 >= 1.1 -> n 0, left out of the GUI table.
    FS method: a stable row gets no option."""
    blk, _, cat, _ = run
    psi, W = math.radians(35.0), 27.0 * 20.0
    italy = dict(method="limit_state", **bd.preset("Italy NTC 2018"))
    for c, fails in ((15.0, True), (20.0, False)):
        props = {0: (30.0, c)}
        row = le.solve_block(blk, dict(id=0, mechanism="sliding", removable=True), props, dict(target=1.3))
        assert row["status"] == "stable"
        opts = bd.design_block(blk, row, props, cat, dict(target=1.3), italy)
        hand = (W * math.cos(psi) * math.tan(math.radians(30.0)) / 1.25 + 10.0 * c / 1.4) / (W * math.sin(psi))
        assert opts and opts[0]["FS_before"] == pytest.approx(hand, rel=1e-9)
        assert opts[0]["ok"] and (opts[0]["n"] > 0) == fails
        if fails:
            assert hand < 1.1 and opts[0]["FS_after"] >= 1.1 * (1 - 1e-6)
        assert bd.design_block(blk, row, props, cat, dict(target=1.3)) == []
        raw = dict(gs.DEFAULTS, method="limit_state", preset="Italy NTC 2018",
                   **gs.preset_values("Italy NTC 2018", False, "1"))
        res = _fake_run(monkeypatch, blk, row, cat, raw, c=c, target=1.3)
        assert (0 in res["results"]) == fails and len(res["rows"]) == int(fails)
        assert _fake_run(monkeypatch, blk, row, cat, dict(gs.DEFAULTS), c=c, target=1.3) is None  # FS: no rows
    rows = [dict(row, id=1, status="stable"), dict(row, id=2, status="not removable")]
    assert [r["id"] for r in gs.support_rows(dict(cloud_id=7, stability=rows), 7, stable_too=True)] == [1]


def test_shell_length_field_s90():
    """U210 answered (user 2026-12-19): expansion shell anchored length is a Support field, default 0.3 m, > 0."""
    assert gs.parse_params(gs.DEFAULTS)["bolt"]["shell_length"] == bd.BOLT_DEFAULTS["shell_length"] == 0.3
    assert gs.parse_params(dict(gs.DEFAULTS, shell_length="0,5"))["bolt"]["shell_length"] == 0.5
    with pytest.raises(ValueError, match="shell_length"):
        gs.parse_params(dict(gs.DEFAULTS, shell_length="0"))
