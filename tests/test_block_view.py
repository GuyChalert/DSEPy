"""1d Block window (dev/DESIGN_1d.md slice 1d-a): summary rows, mesh-name pick, stability colours. Worked example:
the planar box of tests/test_limit_equilibrium_e5c.rect_block, 10 (down-dip) x 2 (normal) x 1 m on psi 35 deg:
free faces = top 10 x 1 + two ends 2 x 1 = 14 m2, height = 10 sin 35 + 2 cos 35 (1e-9)."""
import math
import types

import pytest

import block_view as bv
import gui_block
import gui_kinematics as gk
import kinematics_cc as kc
import limit_equilibrium as le
from tests.test_limit_equilibrium_e5c import rect_block

PROPS = {0: (30.0, 0.0)}


@pytest.fixture(scope="module")
def kin():
    blk = dict(rect_block(10.0, 2.0, 35.0), id=0, sets=(1,))
    row = dict(id=0, sets=(1,), volume=20.0, weight=540.0, mechanism="planar", removable=True)
    st = le.solve_block(blk, dict(id=0, mechanism="sliding", removable=True), PROPS)
    return dict(cloud_id=3, blocks=[blk], rows=[row], stability=[st], kb=dict(checked={0: dict(cls="key block")}))


def _rows(out):
    return {(g, k): v for g, k, v in out}


def test_summary_geometry_and_steps(kin):
    s = _rows(bv.block_summary(0, kin))
    assert s[("geometry", "volume")] == "20" and s[("geometry", "sets")] == "J1" and s[("geometry", "joints")] == "0"
    g = bv.geometry(kin["blocks"][0])
    assert g["free_area_m2"] == pytest.approx(14.0, rel=1e-9)
    assert g["height_m"] == pytest.approx(10 * math.sin(math.radians(35)) + 2 * math.cos(math.radians(35)), rel=1e-9)
    assert s[("kinematics", "key_block")] == "key block" and s[("kinematics", "removable")] == "True"
    assert s[("stability", "status")] == "unstable"
    assert s[("stability", "fs")] == f"{math.tan(math.radians(30)) / math.tan(math.radians(35)):.3g}"
    assert ("support", "not_run") in s and ("rockfall", "not_run") in s
    support = dict(cloud_id=3, results={0: [dict(n=2, type="R32N", maker="M", diameter_mm=32.0, mode="passive",
                                                 total_length_m=9.04, cost_eur=float("nan"), note="")]})
    runs = [dict(source_id=0, kind="E5", runout_m=r, max_E_kJ=e, max_h_m=h) for r, e, h in ((5, 10, 1), (8, 4, 2))]
    runs.append(dict(source_id=0, kind="user", runout_m=99, max_E_kJ=99, max_h_m=99))  # a user point source, same id
    s = _rows(bv.block_summary(0, kin, support, dict(cloud_id=3, runs=runs)))
    assert (s[("support", "bolts")], s[("support", "length")], s[("support", "cost")]) == ("2", "9.0", "-")
    assert (s[("rockfall", "runs")], s[("rockfall", "runout")], s[("rockfall", "energy")]) == ("2", "8.0", "10")
    other = _rows(bv.block_summary(0, kin, dict(support, cloud_id=9), dict(cloud_id=9, runs=runs)))
    assert ("support", "not_run") in other and ("rockfall", "not_run") in other  # another cloud's results
    bare = dict(kin, stability=None, kb=None)
    assert ("stability", "not_run") in _rows(bv.block_summary(0, bare))
    assert {k for _, k, _ in bv.block_summary(0, kin, support, dict(cloud_id=3, runs=runs))} <= set(bv.KEYS)


def test_pick_by_mesh_name():
    assert bv.block_id("Block 12 planar") == 12 and bv.block_id("Block x") is None and bv.block_id("Bolt 1") is None
    ent = lambda name, parent: types.SimpleNamespace(getName=lambda: name, getParent=lambda: parent)
    grp = types.SimpleNamespace(getName=lambda: "Kinematics blocks - cloud")
    other = types.SimpleNamespace(getName=lambda: "Support - cloud")
    ents = [ent("Block 4 wedge", other), ent("cloud", None), ent("Block 7 planar", grp), ent("Block 9 planar", grp)]
    assert gui_block.selected_block_id(ents, {4, 7, 9}) == 7
    assert gui_block.selected_block_id(ents, {4}) is None and gui_block.selected_block_id([], {7}) is None


def test_stability_colours():
    rows = [dict(id=i, mechanism="planar") for i in range(6)]
    st = [dict(id=0, status="unstable"), dict(id=1, status="marginal"), dict(id=2, status="stable"),
          dict(id=3, status="not removable"), dict(id=4, status="unknown")]
    c = kc.block_colours(rows, by="stability", stability=st)
    assert [c[i] for i in range(6)] == [(214, 39, 40), (255, 127, 14), (31, 119, 180), (44, 160, 44),
                                        (255, 215, 0), (255, 215, 0)]
    assert kc.block_colours(rows, by="stability") == {i: (255, 215, 0) for i in range(6)}
    assert gk.parse_params(dict(gk.DEFAULTS, colour_by="stability"))["colour_by"] == "stability"
    assert gk.parse_params(dict(gk.DEFAULTS, colour_by="x"))["colour_by"] == "mechanism"


def test_front_view_basis_and_faces_1db(kin):
    """1d-b (DESIGN_1d §3): rect_block on psi 35, dip direction 180: largest free patch = the 10 x 1 top face,
    outward normal = the joint's upward normal n (1e-12); e1 horizontal, e2 up the face; the top and the joint face
    project to the same 1 x 10 rectangle (1e-9), the joint (set J1) lies farther than the top; set colours as the
    main window's tab10 order."""
    import numpy as np
    from tests.synthetic import plane_normal
    blk = kin["blocks"][0]
    b = bv.view_basis(blk)
    n = np.asarray(plane_normal(35.0, 180.0), float)
    assert np.allclose(b["m"], n / np.linalg.norm(n), atol=1e-12) and abs(b["e1"][2]) < 1e-12
    assert np.allclose([b["e1"] @ b["e2"], b["e1"] @ b["m"], b["e2"] @ b["m"]], 0, atol=1e-12) and b["e2"][2] > 0
    faces = bv.face_polygons_2d(blk, b, set_ids=[1])
    joint = next(f for f in faces if f["label"] == 0)
    top = max((f for f in faces if f["label"] != 0), key=lambda f: f["depth"])
    assert joint["set"] == 1 and joint["depth"] < top["depth"] and faces[0]["depth"] <= faces[-1]["depth"]
    for f in (joint, top):
        assert np.ptp(f["xy"][:, 0]) == pytest.approx(1.0, abs=1e-9) and np.ptp(f["xy"][:, 1]) == pytest.approx(10.0, abs=1e-9)
    pts = np.vstack([b["c"], b["c"] + 50 * b["m"]])
    assert len(bv.ground_points(pts, b, 5.0)) == 1
    assert bv.set_colour(1) == "C0" and bv.set_colour(11) == "C0" and bv.set_colour(3) == "C2" and bv.set_colour(None) == "0.5"


def test_block_window_front_view_offscreen_1db(kin):
    """1d-b: the Block window builds its front view with a fake app (no CloudCompare): one filled joint patch in
    J1's colour, ground points from the adopted cloud when its id matches the run's."""
    import numpy as np
    import tkinter as tk
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    try:
        cloud = types.SimpleNamespace(getUniqueID=lambda: 3, points=lambda: np.random.default_rng(1).normal(0, 3, (500, 3)))
        app = types.SimpleNamespace(root=root, tr=lambda k, **kw: k, log=lambda *_: None,
                                    kinematics_result=dict(kin, disc=dict(set_ids=np.array([1]))),
                                    get_selected_cloud=lambda verbose=True: cloud)
        win = gui_block.open_window(app, 0)
        ax = win.block_figure.axes[0]
        assert ax.get_title() == "block.front_view" and len(ax.collections) == 1
        filled = [p for p in ax.patches if p.get_fill() and p.get_facecolor()[3] > 0]
        assert len(filled) == 1 and [t.get_text() for t in ax.get_legend().get_texts()] == ["J1"]
    finally:
        root.destroy()
