"""E6d pure parts of gui_rockfall (no Tk window, no pycc): parameters, sources, result table.

Worked example (user source): Vol 1 m3, gamma 27 kN/m3 -> M = 27000 / 9.81 = 2752.29 kg, r = (3 / 4 pi)^(1/3)
= 0.62035 m (rockfall.sources_from_blocks, U44/U61); tolerance 1e-4 relative (closed form).
"""
import numpy as np
import pytest

import gui_rockfall as gr
import rockfall


def test_parse_params_defaults():
    p = gr.parse_params(gr.DEFAULTS)
    assert p["csf"] is None and p["smooth"] is None and p["seed"] == 0 and p["c_stat"] == 1.0 and p["gamma"] == 27.0
    assert p["params"] == dict(law="pb1989", rt_from="table", runs=100, v_slide=0.5, v_stop=0.1, rn_scaling=True,
                               r3d_energy_cap=True)
    assert gr.parse_params(dict(gr.DEFAULTS, r3d_energy_cap=False))["params"]["r3d_energy_cap"] is False
    # 1i default: RocFall short list, unzoned ground = class 2 = today's single material
    m = rockfall.MATERIALS_DEFAULT[rockfall.DEFAULT_MATERIAL]
    assert p["table"] == "rocfall" and p["zones"] == "none" and p["rapid"] is None and p["default"] == 2
    c2 = next(c for c in p["classes"] if c["index"] == 2)
    assert c2["name"] == rockfall.DEFAULT_MATERIAL and all(c2[k] == m[k] for k in m)


def test_parse_params_options_and_errors():
    assert gr.parse_params(gr.DEFAULTS)["flip_normals"] is False
    assert gr.parse_params(gr.DEFAULTS)["params"]["rn_scaling"] is True
    assert gr.parse_params(dict(gr.DEFAULTS, rn_scaling=False))["params"]["rn_scaling"] is False
    raw = dict(gr.DEFAULTS, csf=True, smooth="0,8", law="constant", csf_iterations="200", flip_normals=True)
    p = gr.parse_params(raw)
    assert p["csf"] == dict(scene="SLOPE", proc_slope=True, resolution=0.5, threshold=0.5, iterations=200)
    assert p["flip_normals"] is True
    assert p["smooth"] == 0.8 and p["params"]["law"] == "constant"
    for key, bad in (("runs", "0"), ("runs", "2.5"), ("seed", "-1"),
                     ("v_slide", "0"), ("c_stat", "0"), ("gamma", "x"), ("smooth", "0")):
        with pytest.raises(ValueError, match=key):
            gr.parse_params(dict(gr.DEFAULTS, **{key: bad}))
    with pytest.raises(ValueError, match="csf_resolution"):
        gr.parse_params(dict(gr.DEFAULTS, csf=True, csf_resolution="0"))
    gr.parse_params(dict(gr.DEFAULTS, csf_resolution="0"))  # CSF off: its fields are not read


def test_ground_class_fields_1i():
    """Table / law / zone fields, class validation and edits, library rows, class areas (task 1i)."""
    import ground_zones as gz
    r3 = gz.r3d_classes()
    p = gr.parse_params(dict(gr.DEFAULTS, table="rockyfor3d", law="rockyfor3d", rt_from="roughness", zones="field",
                             field="zone", outside="rapid_medium", default_class="6  bedrock", classes=r3))
    assert p["params"]["law"] == "rockyfor3d" and p["params"]["rt_from"] == "roughness" and p["rapid"] == "medium"
    assert p["default"] == 6 and p["zones"] == "field" and p["classes"][4]["rg"] == r3[4]["rg"]
    # RocFall table: no roughness Rt, no rapid rule (Rockyfor3D rows only)
    p = gr.parse_params(dict(gr.DEFAULTS, rt_from="roughness", outside="rapid_low"))
    assert p["params"]["rt_from"] == "table" and p["rapid"] is None
    for raw, key in ((dict(zones="field", field=" "), "field"), (dict(default_class="99  x"), "default_class")):
        with pytest.raises(ValueError, match=key):
            gr.parse_params(dict(gr.DEFAULTS, **raw))
    for key, bad in (("Rn", "1.2"), ("Rt", "-0.1"), ("phi", "90"), ("Rn_sd", "-1")):
        with pytest.raises(ValueError, match=key):
            gr.parse_classes([dict(r3[6], **{key: bad})])
    with pytest.raises(ValueError, match="rg20"):
        gr.parse_classes([dict(r3[6], rg=(0, 101, 0))])
    c = gr.set_class_value(r3[4], "rg20", "0,3")
    assert c["rg"] == (0.1, 0.3, 0.2) and gr.set_class_value(r3[4], "Rn", "2") is None
    assert gr.set_class_value(r3[4], "name", "my talus")["name"] == "my talus"
    assert gr.class_row_values(c, ("index", "Rn", "rg20")) == [4, 0.38, 0.3]
    assert gr.class_choices(r3)[6] == "6  bedrock"
    rows = gz.rocfall_classes()
    new = gr.library_class(next(r for r in gz.library() if r["name"] == "Chalk face"), rows)
    assert new["index"] == 13 and (new["Rn"], new["Rt_sd"], new["phi"]) == (0.276, 0.087, 30.0)
    V = np.array([[0, 0, 0], [2, 0, 0], [0, 1, 0], [2, 2, 0.0]])
    lines = gr.class_areas(V, [[0, 1, 2], [1, 3, 2]], r3, np.array([6, 4]))
    assert [(d["index"], d["triangles"], d["area"]) for d in lines] == [(4, 1, "2.0"), (6, 1, "1.0")]


@pytest.mark.parametrize("text", ["1 2 3.5", "1;2;3.5", "1, 2, 3.5", "1,2,3.5", "1 2 3,5"])
def test_parse_point(text):
    assert np.array_equal(gr.parse_point(text), [1, 2, 3.5])


@pytest.mark.parametrize("text", ["", "1 2", "1 2 3 4", "a b c", "1 2 nan"])
def test_parse_point_errors(text):
    with pytest.raises(ValueError, match="point"):
        gr.parse_point(text)


BLOCKS = [dict(id=i, volume=v, centroid=(i, 0, 0)) for i, v in ((1, 2.0), (2, 0.5), (5, 1.0))]
ROWS = [dict(id=1, mechanism="sliding"), dict(id=2, mechanism="stable"), dict(id=5, mechanism="toppling")]


def test_block_sources_defaults_and_ignore():
    res = dict(cloud_id=7, blocks=BLOCKS, rows=ROWS, ignored={5})
    src = gr.block_sources(res, 7, 27.0)
    assert [(s["id"], s["use"]) for s in src] == [(1, True), (2, False), (5, False)]
    assert gr.block_sources(res, 8, 27.0) == [] and gr.block_sources(None, 7, 27.0) == []
    assert {s["kind"] for s in src} == {"E3"}  # no Stability run yet
    res["stability"] = [dict(id=1, status="stable"), dict(id=2, status="unstable"), dict(id=5, status="unstable")]
    src = gr.block_sources(res, 7, 27.0)  # E5-unstable block 2 -> "E5" and used; ignored block 5 stays out
    assert [(s["id"], s["kind"], s["use"]) for s in src] == [(1, "E3", True), (2, "E5", True), (5, "E3", False)]


def test_user_source_worked_example():
    src = gr.user_source("1 2 3", "1", [dict(id=5), dict(id=2)], 27.0)
    assert src["id"] == 6 and src["kind"] == "user" and src["use"]
    assert src["M"] == pytest.approx(27000 / 9.81, rel=1e-4) and src["r"] == pytest.approx(0.62035, rel=1e-4)
    assert gr.user_source("0 0 0", "2", [], 27.0)["id"] == 1
    with pytest.raises(ValueError, match="volume"):
        gr.user_source("0 0 0", "0", [], 27.0)


def test_result_values_on_a_real_run():
    # 20 m x 20 m plane dipping 35 deg toward -x: blocks slide off the low edge or stop, never error
    x, y = np.meshgrid(np.arange(0, 21.0, 2), np.arange(0, 21.0, 2))
    P = np.column_stack([x.ravel(), y.ravel(), np.tan(np.radians(35)) * x.ravel()])
    V, T = rockfall.ground_mesh(P, 0.5)
    mesh = rockfall.make_mesh(V, T)
    src = rockfall.sources_from_blocks([dict(id=3, volume=1.0, centroid=(18, 10, 13), kind="user")], None)
    runs = rockfall.simulate(src, mesh, params=dict(runs=4), seed=1)
    (row,) = gr.result_values(runs)
    assert row[:3] == (3, "user", 4)
    assert sum(int(n) for n in row[3].split(" / ")) == 4
    assert float(row[4]) > 0 and float(row[5]) > 0


def test_merge_user_sources_renumbers_clashing_ids():
    """s66: user source 3 kept from an earlier window, then a new Kinematics run has blocks 0..4: the user source
    gets id 5 (no duplicate Treeview iid); a free id is kept."""
    blocks = [dict(id=i, kind="E3") for i in range(5)]
    out = gr.merge_user_sources(blocks, [dict(id=3, kind="user"), dict(id=9, kind="user")])
    assert [(s["id"], s["kind"]) for s in out[5:]] == [(5, "user"), (9, "user")]
    assert len({s["id"] for s in out}) == len(out)
    assert gr.merge_user_sources([], [dict(id=1, kind="user")]) == [dict(id=1, kind="user")]


def test_run_keeps_result_when_cloudcompare_output_fails(monkeypatch):
    """s66: the runs are stored (table, CSV export) before the CloudCompare output; a pycc failure only logs."""
    import sys
    import types
    import gui_progress
    import rockfall_cc

    class Dlg:
        cancelled = False
        lbl_title = types.SimpleNamespace(config=lambda **k: None)
        def __init__(self, *a): pass
        def update_progress(self, *a): return True
        def close(self): pass

    def boom(*a, **k):
        raise RuntimeError("cloud deleted")

    monkeypatch.setattr(gui_progress, "DSEProgressDialog", Dlg)
    monkeypatch.setitem(sys.modules, "pycc", types.SimpleNamespace(ccHObject=boom))
    monkeypatch.setattr(rockfall, "ground_mesh", lambda P, s: (P, np.array([[0, 1, 2]])))
    monkeypatch.setattr(rockfall, "make_mesh", lambda V, T, flip=False, mat=None: dict(V=V, T=T))
    def no_box(*a, **k):  # s91: a real Tk error box would hang pytest
        raise AssertionError(a)
    monkeypatch.setattr(gr.messagebox, "showerror", no_box)
    run = dict(source_id=1, kind="user", status="stopped", runout_m=1.0, max_E_kJ=1.0, max_h_m=0.0)
    monkeypatch.setattr(rockfall, "simulate", lambda *a: [run])
    monkeypatch.setattr(rockfall, "cell_stats", lambda *a: None)
    monkeypatch.setattr(rockfall_cc, "mesh_to_cc", boom)
    logs = []
    cloud = types.SimpleNamespace(points=lambda: np.eye(3), getUniqueID=lambda: 4, getName=lambda: "c")
    app = types.SimpleNamespace(tr=lambda k, **kw: k, log=logs.append, root=None, rockfall_window=None,
                                rockfall_cloud=cloud, rockfall_tree=None,
                                rockfall_sources=[dict(id=1, kind="user", vol=1.0, p0=np.zeros(3), use=True)])
    app._fill_rockfall_results = lambda: None
    gr._RockfallMixin._run_rockfall(app, dict(gr.DEFAULTS, smooth="1"))
    assert app.rockfall_result["runs"] == [run] and app.rockfall_result["cloud_id"] == 4
    assert "rockfall.error" in logs and "rockfall.done" in logs


def test_rockfall_window_ground_classes_offscreen_1i():
    """1i: the Rockfall window builds its Ground classes frame and both Classes dialogs with a fake app (real Tk, no
    CloudCompare): 8 Rockyfor3D rows with 3 roughness columns, 12 RocFall rows."""
    import types
    import tkinter as tk
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()

    class App(gr._RockfallMixin):
        def __init__(self):
            self.root, self.logs = root, []
            self.cloud = types.SimpleNamespace(getUniqueID=lambda: 3, getNumberOfScalarFields=lambda: 1,
                                               getScalarFieldName=lambda i: "zone")

        def tr(self, k, **kw):
            return k

        def log(self, text):
            self.logs.append(text)

        def get_selected_cloud(self):
            return self.cloud
    try:
        app = App()
        app.rockfall_raw = dict(gr.DEFAULTS, table="rockyfor3d", rt_from="roughness", outside="rapid_low")
        app.open_rockfall_tool()
        root.update_idletasks()
        assert gr.field_names(app.cloud) == ["zone"]
        for table in ("rockyfor3d", "rocfall"):
            app._rockfall_classes_dialog(table, lambda: None)
            root.update_idletasks()
        trees = [w for top in app.rockfall_window.winfo_children() if isinstance(top, tk.Toplevel)
                 for w in top.winfo_children() if w.winfo_class() == "Treeview"]
        assert [len(t.get_children()) for t in trees] == [8, 12] and len(trees[0]["columns"]) == 11
    finally:
        root.destroy()
