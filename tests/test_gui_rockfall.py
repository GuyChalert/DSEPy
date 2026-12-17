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
    assert p["params"] == dict(law="pb1989", runs=100, v_slide=0.5, v_stop=0.1)
    m = rockfall.MATERIALS_DEFAULT[rockfall.DEFAULT_MATERIAL]
    assert p["material"] == dict(m, phi_sd=0.0)


def test_parse_params_options_and_errors():
    raw = dict(gr.DEFAULTS, csf=True, smooth="0,8", law="constant", csf_iterations="200")
    p = gr.parse_params(raw)
    assert p["csf"] == dict(scene="SLOPE", proc_slope=True, resolution=0.5, threshold=0.5, iterations=200)
    assert p["smooth"] == 0.8 and p["params"]["law"] == "constant"
    for key, bad in (("Rn", "1.2"), ("Rt", "-0.1"), ("phi", "90"), ("runs", "0"), ("runs", "2.5"), ("seed", "-1"),
                     ("v_slide", "0"), ("c_stat", "0"), ("gamma", "x"), ("smooth", "0"), ("Rn_sd", "-1")):
        with pytest.raises(ValueError, match=key):
            gr.parse_params(dict(gr.DEFAULTS, **{key: bad}))
    with pytest.raises(ValueError, match="csf_resolution"):
        gr.parse_params(dict(gr.DEFAULTS, csf=True, csf_resolution="0"))
    gr.parse_params(dict(gr.DEFAULTS, csf_resolution="0"))  # CSF off: its fields are not read


def test_material_values_round_trip():
    raw = dict(gr.DEFAULTS, **gr.material_values("limestone face"))
    m = gr.parse_params(raw)["material"]
    assert (m["Rn"], m["Rn_sd"], m["Rt"], m["Rt_sd"]) == (0.315, 0.064, 0.712, 0.116)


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
