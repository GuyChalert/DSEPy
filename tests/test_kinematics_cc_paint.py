"""E3g 3D painting (kinematics_cc.point_fields / block_colours / paint) with the pycc stand-in of
test_rockfall_cc, outside CloudCompare. Worked example: 3 blocks, 6 points (hand labels below), exact."""
import types

import numpy as np

import kinematics_cc as kcc
import rock_blocks
from test_rockfall_cc import _Cloud, _Mesh, _Obj, pycc as _pycc

ROWS = [dict(id=0, mechanism="planar"), dict(id=1, mechanism="stable"), dict(id=2, mechanism="wedge")]
KB = {0: dict(cls="key block"), 1: dict(cls="not removable")}  # block 2: no E4 class


def test_point_fields_and_colours():
    ids = np.array([-1, 0, 0, 1, 2, -1])
    f = kcc.point_fields(ids, ROWS, KB)
    assert list(f) == list(kcc.FIELDS) and f["Block id"] is ids
    planar, stable, wedge = (kcc.MECHANISMS.index(m) for m in ("planar", "stable", "wedge"))
    assert f["Mechanism"].tolist() == [-1, planar, planar, stable, wedge, -1]
    key, nrem = kcc.KB_CLASSES.index("key block"), kcc.KB_CLASSES.index("not removable")
    assert f["Key-block class"].tolist() == [-1, key, key, nrem, -1, -1]
    assert kcc.point_fields(ids, ROWS)["Key-block class"].tolist() == [-1] * 6  # no E4: no stale classes
    assert kcc.point_fields(np.array([-1, -1]), [])["Mechanism"].tolist() == [-1, -1]
    assert kcc.block_colours(ROWS) == {0: kcc.COLOURS["planar"], 1: kcc.COLOURS["stable"], 2: kcc.COLOURS["wedge"]}
    assert kcc.block_colours(ROWS, KB, "class") == {0: (214, 39, 40), 1: (150, 150, 150), 2: (0, 0, 0)}


class _Named(_Obj):
    def getName(self):
        return self.name


class _PaintCloud(_Cloud, _Named):
    def getName(self):
        return "slope"

    def setCurrentDisplayedScalarField(self, i):
        self.shown = i

    def showSF(self, on):
        pass


class _PMesh(_Mesh, _Named):
    def showColors(self, on):
        pass


class _CC:
    def __init__(self):
        self.root = _Named("root")

    def dbRootObject(self):
        return self.root

    def addToDB(self, obj):
        self.root.addChild(obj)

    def removeFromDB(self, obj):
        self.root.children.remove(obj)

    def updateUI(self):
        pass

    def redrawAll(self):
        pass


def _cube(i, x0):
    """Unit cube block x0..x0+1 (rock_blocks half-space pieces)."""
    H = np.array([[-1, 0, 0, x0], [1, 0, 0, -x0 - 1], [0, -1, 0, 0], [0, 1, 0, -1], [0, 0, -1, 0], [0, 0, 1, -1]], float)
    return dict(id=i, volume=1.0, pieces=[dict(halfspaces=H, labels=np.arange(6))])


def test_paint_replaces_fields_and_group(monkeypatch):
    cc = _CC()
    pycc = types.SimpleNamespace(**{**vars(_pycc), "GetInstance": lambda: cc, "ccHObject": _Named, "ccMesh": _PMesh,
                                    "ccPointCloud": _PaintCloud})
    colours = []
    monkeypatch.setattr(kcc, "set_point_cloud_colors", lambda v, rgb, *_: colours.append(rgb[0].tolist()))
    other = _Named("Kinematics blocks - other cloud")
    cc.addToDB(other)
    monkeypatch.setattr(rock_blocks, "block_mesh", lambda b: (np.eye(3), np.array([[0, 1, 2]])))
    cloud = _PaintCloud([0.5, 2.5, 9.0], [0.5, 0.5, 0.5], [0.5, 0.5, 0.5])
    blocks = [_cube(0, 0.0), _cube(1, 2.0)]
    rows = ROWS[:2]
    g1 = kcc.paint(pycc, cloud, blocks, rows, KB, "class")
    assert cloud.field("Block id").tolist() == [0, 1, -1]
    assert cloud.field("Key-block class").tolist() == [3, 0, -1] and cloud.shown == 2
    assert [m.name for m in g1.children] == ["Block 0 planar", "Block 1 stable"]
    assert colours == [[214, 39, 40], [150, 150, 150]]
    g2 = kcc.paint(pycc, cloud, blocks[:1], rows[:1])
    assert cc.root.children == [other, g2] and g2.name == "Kinematics blocks - slope"  # replaced, other kept
    assert list(cloud.sf) == list(kcc.FIELDS) and cloud.shown == 1  # same 3 fields, overwritten
    assert cloud.field("Block id").tolist() == [0, -1, -1] and cloud.field("Key-block class").tolist() == [-1] * 3
