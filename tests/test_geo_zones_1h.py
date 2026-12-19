"""1h geological zones (dev/DESIGN_1h.md): zone of a block from its centroid, strength precedence
facet > set-in-zone > zone > set > global (U211), zone unit weight / bond / rockfall ground class.

Worked example: planar block (tests/synthetic.planar_block, base 35 deg, c = 0): FS = tan phi / tan psi
([PRE] eq. 1 p. 5, Hoek 2007), so a zone phi of 40 deg gives tan 40 / tan 35 (1e-6 rel) and the weight follows the
zone unit weight (1e-9 rel).
"""
import copy

import numpy as np
import pytest

import bolt_design as bd
import geo_zones as gz
import kinematics
import limit_equilibrium as le
import rockfall
from tests.test_stability_pipeline import _row, planar  # noqa: F401 (fixture)

SQ = lambda h: np.array([[-h, -h, 0], [h, -h, 0], [h, h, 0], [-h, h, 0]], float)  # noqa: E731


def test_tag_blocks_centroid_smallest_zone_wins():
    """Nested squares in plan: the small zone wins inside it; outside both -> None, no gamma (exact)."""
    plane = np.random.default_rng(0).uniform(-20, 20, (200, 3)) * [1, 1, 0]
    zones = [gz.zone("limestone", gamma=26.0), gz.zone("marl", gamma=22.0)]
    blocks = [dict(id=1, centroid=[0.5, 0.5, 3.0]), dict(id=2, centroid=[7, 0, -2]), dict(id=3, centroid=[15, 0, 0])]
    count = gz.tag_blocks(blocks, zones, [(0, SQ(10)), (1, SQ(2))], plane)
    assert [b["zone"] and b["zone"]["name"] for b in blocks] == ["marl", "limestone", None]
    assert [b.get("gamma") for b in blocks] == [22.0, 26.0, None]
    assert count == {"marl": 1, "limestone": 1, None: 1}
    with pytest.raises(ValueError):
        gz.zone("x", phi_deg=30)


def test_friction_precedence_u211():
    """facet > set-in-zone > zone > set > global; phi and c fall through separately (exact)."""
    disc = dict(set_ids=np.array([1, 2]), phi_deg=np.array([np.nan, 45.0]), c_kpa=np.array([np.nan, np.nan]))
    sp, glob = {1: (32.0, 5.0), 2: (33.0, 6.0)}, (30.0, 0.0)
    f1, f2 = dict(label=0), dict(label=1)
    assert kinematics.friction(f1, None, disc, sp, glob) == (32.0, 5.0)  # set
    z = gz.zone("z", phi=36.0)
    assert kinematics.friction(f1, None, disc, sp, glob, z) == (36.0, 5.0)  # zone phi, set c
    z = gz.zone("z", phi=36.0, c=10.0, sets={1: (38.0, None)})
    assert kinematics.friction(f1, None, disc, sp, glob, z) == (38.0, 10.0)  # set-in-zone phi, zone c
    assert kinematics.friction(f2, None, disc, sp, glob, z) == (45.0, 10.0)  # facet phi wins
    assert kinematics.friction(dict(label=-1), None, disc, sp, glob, z) == glob  # ground / box face


def test_zone_strength_and_weight_in_stability(planar):  # noqa: F811
    """Zone phi 40 -> FS tan 40 / tan 35 (1e-6 rel); zone gamma 20 -> weight 20 V (1e-9 rel); a zone strength
    outranks a set Barton-Bandis input (U211)."""
    disc, blocks, b, rows = planar
    blocks = copy.deepcopy(blocks)
    bz = next(x for x in blocks if x["id"] == b["id"])
    bz["zone"], bz["gamma"] = gz.zone("z", phi=40.0, gamma=20.0), 20.0
    bb = {int(s): dict(phi_r=20.0, jrc=0.0, jcs=1e5) for s in set(disc["set_ids"])}
    r = _row(le.analyse_stability(blocks, rows, disc, bb_by_set=bb), b)
    assert r["FS"] == pytest.approx(np.tan(np.radians(40)) / np.tan(np.radians(35)), rel=1e-6)
    assert r["weight"] == pytest.approx(20.0 * b["volume"], rel=1e-9)
    assert _row(kinematics.analyse_blocks(blocks, disc, 27.0), b)["weight"] == pytest.approx(20.0 * b["volume"])


def test_zone_barton_bandis_inputs(planar):  # noqa: F811
    """Zone Barton-Bandis inputs (user s92) per set-in-zone: JRC 0 -> phi_eff = phi_r (Barton & Choubey 1977,
    log term x 0), so FS = tan 28 / tan 35 (1e-6 rel), even with the zone's own phi 40 (Barton-Bandis wins)."""
    disc, blocks, b, rows = planar
    blocks = copy.deepcopy(blocks)
    bz = next(x for x in blocks if x["id"] == b["id"])
    sets = {int(s): (None, None, 28.0, 0.0, 1e5) for s in set(disc["set_ids"])}
    bz["zone"] = gz.zone("z", phi=40.0, sets=sets)
    r = _row(le.analyse_stability(blocks, rows, disc), b)
    assert r["FS"] == pytest.approx(np.tan(np.radians(28)) / np.tan(np.radians(35)), rel=1e-6)


def test_bolt_bond_ground_class_and_rockfall_mass():
    """Zone bond -> bolt 'rock' = zone name in the table; ground class fills only unzoned triangles; rockfall mass
    uses the zone gamma (M = gamma 1000 / g V, 1e-12 rel)."""
    b = dict(id=1, volume=2.0, centroid=[0, 0, 0], zone=gz.zone("granite A", tau_rock=900.0), gamma=25.0)
    o = gz.bolt_overrides(b, bd.BOND_ULT_KPA)
    assert o["rock"] == "granite A" and o["bond_table"]["granite A"] == 900.0
    assert gz.bolt_overrides(dict(id=2), bd.BOND_ULT_KPA) == {}
    zones = [gz.zone("a", ground=4), gz.zone("b")]
    assert gz.ground_fill([3, -1, -1, -1], [0, 0, 1, -1], zones).tolist() == [3, 4, -1, -1]
    s = rockfall.sources_from_blocks([b], None, 27.0)[0]
    assert s["M"] == pytest.approx(25.0 * 1000.0 / rockfall.G * 2.0, rel=1e-12)


# ---------------------------------------------------------------- 1h-b GUI pure parts + dialog

def test_parse_rows_sets_json_roundtrip_1hb():
    """Cells -> zones (blank = None, decimal comma, J prefix), bad cells name row and field, JSON round trip."""
    import gui_zones as gzw
    rows = [dict(name="Limestone", gamma="26,5", phi="", c="10", tau_rock="", ground="4", sets="J1:38/5; 2:35/"),
            dict(name="  ")]
    z = gzw.parse_rows(rows)
    assert len(z) == 1 and z[0]["gamma"] == 26.5 and z[0]["phi"] is None and z[0]["ground"] == 4
    assert z[0]["sets"] == {1: (38.0, 5.0, None, None, None), 2: (35.0, None, None, None, None)}
    assert gzw.parse_sets("3:///8/5e4")[3] == (None, None, None, 8.0, 5e4)
    assert gzw.sets_text({3: (None, None, 28.0, 8.0, None)}) == "3://28/8"
    assert gzw.from_json(gzw.to_json(z)) == z
    assert gzw.parse_rows([gzw.row_text(z[0])]) == z
    for bad, field in ((dict(phi="95"), "zones.phi"), (dict(gamma="0"), "zones.gamma"), (dict(sets="x:1/2"), "zones.sets")):
        with pytest.raises(ValueError) as e:
            gzw.parse_rows([dict(name="a")] + [dict(name="b", **bad)])
        assert e.value.args == (2, field)
    with pytest.raises(ValueError) as e:
        gzw.parse_rows([dict(name="A"), dict(name="a")])
    assert e.value.args == (2, "zones.name")
    assert gzw.from_json("not json") == []


def test_zone_polygons_only_prefixed_1hb():
    """Only 'zone: <name>' polylines count (case-insensitive); unknown zone names are reported; 1i names skipped."""
    import gui_zones as gzw
    zones = [gz.zone("Limestone"), gz.zone("Marl")]
    found = [("zone: limestone", SQ(1)), ("Zone:Marl", SQ(2)), ("zone: granite", SQ(3)), ("4 talus", SQ(4))]
    polys, unmatched = gzw.zone_polygons(found, zones)
    assert [i for i, _ in polys] == [0, 1] and unmatched == ["zone: granite"]
    assert gzw.polyline_name("Marl") == "zone: Marl"


def test_zones_dialog_offscreen_1hb():
    """Dialog loads the saved zones, OK writes the metadata back (fake cloud, no CloudCompare)."""
    import types
    import tkinter as tk
    import gui_zones as gzw
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.withdraw()
    meta = {gzw.META_KEY: gzw.to_json([gz.zone("Marl", gamma=22.0, sets={1: (30.0, None)})])}
    cloud = types.SimpleNamespace(hasMetaData=lambda k: k in meta, getMetaData=lambda k: meta[k],
                                  setMetaData=lambda k, v: meta.__setitem__(k, v))
    app = types.SimpleNamespace(root=root, tr=lambda k, **kw: k, log=lambda *_: None)
    try:
        win = gzw.open_window(app, cloud)
        entries = [w for w in win.winfo_children() if isinstance(w, tk.Entry)]
        assert entries[0].get() == "Marl" and entries[1].get() == "22" and entries[-1].get() == "1:30/"
        entries[1].delete(0, tk.END)
        entries[1].insert(0, "23")
        ok = next(b for f in win.winfo_children() if isinstance(f, tk.Frame) for b in f.winfo_children()
                  if b.cget("text") == "OK")
        ok.invoke()
        assert gzw.from_json(meta[gzw.META_KEY])[0]["gamma"] == 23.0
    finally:
        root.destroy()
