"""E3g stereogram data (gui_stereogram, no Tk): projection of known planes / lines, zones vs the Markland tests
of kinematics.py, lateral limits lam / lam_t (U38/U112). Tolerance 1e-9 on positions (closed forms: equal-angle
r = tan(beta/2), equal-area r = sqrt(2) sin(beta/2), beta = angle from the centre; north up, east right)."""
import numpy as np
import pytest
from matplotlib.path import Path

import gui_stereogram as gs
import kinematics


def test_pole_line_great_circle_positions():
    x, y = gs.pole_xy(60.0, 90.0)  # pole trend 270 plunge 30: west, beta 60
    assert (x, y) == pytest.approx((-np.tan(np.radians(30)), 0.0), abs=1e-9)
    x, y = gs.pole_xy(60.0, 0.0, "Equal-area")  # pole south
    assert (x, y) == pytest.approx((0.0, -np.sqrt(2) * np.sin(np.radians(30))), abs=1e-9)
    assert gs.line_xy(90.0, 0.0) == pytest.approx((1.0, 0.0), abs=1e-9)  # horizontal line east on the primitive
    x, y = gs.great_circle(60.0, 90.0)  # dip line (90/60) in the middle, strike ends N and S
    assert (x[45], y[45]) == pytest.approx((np.tan(np.radians(15)), 0.0), abs=1e-9)
    assert (x[0], y[0]) == pytest.approx((0.0, 1.0), abs=1e-9) and (x[-1], y[-1]) == pytest.approx((0.0, -1.0), abs=1e-9)


def _inside(poly, dip, dipdir):
    return Path(np.c_[poly]).contains_point(gs.pole_xy(dip, dipdir))


@pytest.mark.parametrize("dip,dipdir", [(45, 90), (45, 105), (45, 115), (25, 90), (58, 90), (45, 130), (40, 75)])
def test_planar_zone_matches_markland(dip, dipdir):
    face = (60.0, 90.0)
    for lam in (20.0, 30.0):
        assert _inside(gs.planar_zone(face, 30.0, lam), dip, dipdir) == kinematics.markland_planar(face, (dip, dipdir), 30.0, lam)
    assert _inside(gs.planar_zone(face, 30.0, 30.0), 45, 115) and not _inside(gs.planar_zone(face, 30.0, 20.0), 45, 115)


@pytest.mark.parametrize("dip,dipdir", [(75, 270), (75, 275), (75, 290), (50, 270), (85, 262)])
def test_toppling_zone_matches_goodman(dip, dipdir):
    face = (60.0, 90.0)  # slip limit: dip >= 90 - (60 - 30) = 60
    assert _inside(gs.toppling_zone(face, 30.0, 10.0), dip, dipdir) == kinematics.flexural_toppling(face, (dip, dipdir), 30.0, 10.0)


def test_empty_zones_and_parse_lams():
    assert gs.planar_zone((25.0, 90.0), 30.0, 20.0) is None and gs.toppling_zone((25.0, 90.0), 30.0, 10.0) is None
    assert gs.parse_lams({"lam": "20", "lam_t": "10,5"}) == (20.0, 10.5)
    for bad, key in (({"lam": "x", "lam_t": "10"}, "lam"), ({"lam": "20", "lam_t": "95"}, "lam_t"),
                     ({"lam": "nan", "lam_t": "10"}, "lam")):
        with pytest.raises(ValueError, match=key):
            gs.parse_lams(bad)


def test_stereogram_data_sets_flags_and_block_poles():
    n = lambda dip, dd: kinematics.plane_normal(dip, dd)
    disc = dict(normals=np.array([n(45, 90), n(75, 270), n(20, 0)]), set_ids=np.array([1, 2, 3]))
    blocks = [dict(id=7, faces=[dict(label=0, m=-n(45, 90), area=1.0, polygon=np.zeros((3, 3))),
                                dict(label=-1, m=n(60, 90), area=1.0, polygon=np.zeros((3, 3)))]),
              dict(id=8, faces=[dict(label=1, m=n(75, 270), area=1.0, polygon=np.zeros((3, 3)))])]
    res = dict(blocks=blocks, ignored={8}, disc=disc, params=dict(phi=30.0), set_props={}, face=(60.0, 90.0),
               kb=dict(checked={7: dict(cls="key block")}))
    d = gs.stereogram_data(res)
    assert d["lam"] == 20.0 and d["lam_t"] == 10.0  # U112 defaults
    assert [(s["planar"], s["toppling"]) for s in d["sets"].values()] == [(True, False), (False, True), (False, False)]
    assert list(d["blocks"]) == ["key block"]  # free face and ignored block 8 left out
    assert np.ravel(d["blocks"]["key block"]) == pytest.approx(gs.pole_xy(45.0, 90.0), abs=1e-9)
    assert gs.stereogram_data(res, lam_t=0.0)["sets"][2]["toppling"]  # dipdir exactly opposite: passes at 0
    assert not gs.stereogram_data(dict(res, set_props={1: (50.0, 0.0)}))["sets"][1]["planar"]  # per-set phi > dip


def test_volume_filters_and_histogram():
    import gui_volume_plot as vp
    rows = [dict(id=1, volume=0.01, mechanism="planar", sets=[1, 2]), dict(id=2, volume=0.1, mechanism="stable", sets=[2]),
            dict(id=3, volume=1.0, mechanism="wedge", sets=[1, 3]), dict(id=4, volume=10.0, mechanism="planar", sets=[3])]
    res = dict(rows=rows, ignored={4})
    assert vp.filter_volumes(res).tolist() == [0.01, 0.1, 1.0]
    assert vp.filter_volumes(res, include_ignored=True, mechanisms={"planar"}).tolist() == [0.01, 10.0]
    assert vp.filter_volumes(res, sets=[3], include_ignored=True).tolist() == [1.0, 10.0]
    assert vp.filter_volumes(res, sets=[], mechanisms=None).size == 0  # no set ticked -> nothing
    assert vp.filter_volumes(res, vmin=0.1, vmax=1.0).tolist() == [0.1, 1.0]  # inclusive range
    edges, counts, cum = vp.histogram([0.01, 0.1, 1.0, 10.0], bins=3)  # log edges 0.01, 0.1, 1, 10
    assert edges == pytest.approx([0.01, 0.1, 1.0, 10.0], rel=1e-12) and counts.tolist() == [1, 1, 2]
    assert cum.tolist() == pytest.approx([25.0, 50.0, 100.0])
    assert vp.histogram([]) is None and vp.histogram([2.0])[1].sum() == 1


def test_stereogram_data_block_without_joint_face():
    """s66: a block with only ground faces (falling, 'lifting' mode) is left out instead of breaking the redraw."""
    disc = dict(normals=np.array([kinematics.plane_normal(45, 90)]), set_ids=np.array([1]))
    blocks = [dict(id=3, faces=[dict(label=-1, m=np.array([0.0, 0.0, 1.0]), area=1.0, polygon=np.zeros((3, 3)))])]
    res = dict(blocks=blocks, ignored=set(), disc=disc, params=dict(phi=30.0), set_props={}, face=(60.0, 90.0), kb=None)
    assert gs.stereogram_data(res)["blocks"] == {}
