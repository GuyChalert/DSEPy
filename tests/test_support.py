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
    assert vals[0] == 0 and vals[3] == o["n"] and vals[6] == f"{o['total_length_m']:.1f}"
    b = se.bolt_rows(results)
    assert len(b) == o["n"] and [x["bolt"] for x in b] == list(range(1, o["n"] + 1))
    for x, h, e, L in zip(b, o["heads"], o["ends"], o["lengths"]):
        assert np.allclose([x["head_x"], x["head_y"], x["head_z"]], h)
        assert math.dist((x["head_x"], x["head_y"], x["head_z"]), (x["end_x"], x["end_y"], x["end_z"])) == \
            pytest.approx(L, rel=1e-12)
        assert x["free_length_m"] + x["bond_length_m"] == pytest.approx(L, rel=1e-12)
    assert v[0]["free_min_m"] == 0.5 and v[0]["free_margin_m"] == 0.5
    empty = se.volume_rows({0: []}, [row])
    assert empty[0]["n"] == 0 and gs.volume_values(empty[0])[3] == 0 and se.bolt_rows({0: []}) == []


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
