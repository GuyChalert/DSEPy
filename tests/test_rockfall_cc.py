"""rockfall_cc (pycc adapter) with a pycc stand-in, outside CloudCompare. The real pycc run is
tests/smoke/smoke_rockfall.py."""
import os
import subprocess
import types

import numpy as np
import pytest

import rockfall as rf
import rockfall_cc as rcc


class _SF:
    def __init__(self, n):
        self.a = np.zeros(n, np.float32)

    def setValue(self, i, v):
        self.a[i] = v

    def asArray(self):
        return self.a

    def computeMinAndMax(self):
        pass


class _Obj:
    def __init__(self, name=""):
        self.name, self.children = name, []

    def setName(self, name):
        self.name = name

    def addChild(self, c):
        self.children.append(c)

    def getChild(self, i):
        return self.children[i]

    def getChildrenNumber(self):
        return len(self.children)

    def setEnabled(self, on):
        self.enabled = on


class _Cloud(_Obj):
    def __init__(self, x, y, z):
        super().__init__()
        self.P, self.sf = np.column_stack([x, y, z]).astype(float), {}

    def points(self):
        return self.P

    def size(self):
        return len(self.P)

    def getScalarFieldIndexByName(self, name):
        return list(self.sf).index(name) if name in self.sf else -1

    def addScalarField(self, name):
        self.sf[name] = _SF(len(self.P))
        return len(self.sf) - 1

    def getScalarField(self, i):
        return list(self.sf.values())[i]

    def field(self, name):
        return self.sf[name].a


class _Mesh(_Obj):
    def __init__(self, vertices):
        super().__init__()
        self.vertices, self.T = vertices, []

    def addTriangle(self, a, b, c):
        self.T.append((a, b, c))


class _Line(_Obj):
    def __init__(self, vertices):
        super().__init__()
        self.vertices, self.idx = vertices, None

    def addPointIndex(self, a, b):
        self.idx = (a, b)

    def setClosed(self, c):
        self.closed = c

    def setColor(self, c):
        self.color = c

    def showColors(self, on):
        pass

    def isClosed(self):  # 1i
        return getattr(self, "closed", False)

    def size(self):
        return self.vertices.size()

    def getPoint(self, i):
        x, y, z = self.vertices.P[i]
        return types.SimpleNamespace(x=x, y=y, z=z)

    def getName(self):
        return self.name


def _io():
    """FileIOFilter stand-in: a .bin is an .npy of the points (np.save keeps the exact name with open())."""
    def save(obj, path, params):
        with open(path, "wb") as f:
            np.save(f, obj.points())

    def load(path, params):
        with open(path, "rb") as f:
            P = np.load(f)
        group = _Obj()
        group.addChild(_Cloud(*P.T))
        return group
    return types.SimpleNamespace(SaveToFile=save, LoadFromFile=load, SaveParameters=lambda: None,
                                 LoadParameters=lambda: None)


pycc = types.SimpleNamespace(ccPointCloud=_Cloud, ccMesh=_Mesh, ccPolyline=_Line, ccHObject=_Obj,
                             Rgb=lambda r, g, b: (r, g, b), FileIOFilter=_io())


def _slope_cloud():
    """35 deg slope (x 0..12 m) then flat runout (x 12..24 m), 0.25 m grid, y 0..6 m."""
    x, y = np.meshgrid(np.arange(0, 24, 0.25), np.arange(0, 6, 0.25))
    x, y = x.ravel(), y.ravel()
    z = np.where(x < 12, (12 - x) * np.tan(np.radians(35)), 0.0)
    return np.column_stack([x, y, z])


def test_csf_ground_runs_command_and_reads_ground_file(monkeypatch):
    P = _slope_cloud()
    veg = P[::50] + [0, 0, 2.0]
    cloud, seen = _Cloud(*np.vstack([P, veg]).T), {}

    def fake_run(cmd, timeout, capture_output):  # stands for CloudCompare.exe -CSF ... -EXPORT_GROUND
        seen["cmd"], seen["timeout"] = cmd, timeout
        src = cmd[cmd.index("-O") + 1]
        allP = _io().LoadFromFile(src, None).getChild(0).points()
        stem = os.path.splitext(src)[0]
        _io().SaveToFile(_Cloud(*allP[: len(P)].T), stem + "_ground_points.bin", None)
    monkeypatch.setattr(subprocess, "run", fake_run)
    g = rcc.csf_ground(pycc, cloud, cc_exe="cc.exe", timeout=30, resolution=1.0)
    assert np.array_equal(g, P) and seen["timeout"] == 30
    assert seen["cmd"] == rf.csf_command("cc.exe", seen["cmd"][7], resolution=1.0)
    assert not os.path.exists(os.path.dirname(seen["cmd"][7]))  # temp folder removed


def test_csf_ground_falls_back_to_none(monkeypatch):
    logs = []
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: None)  # CloudCompare wrote nothing
    assert rcc.csf_ground(pycc, _Cloud([0.0], [0.0], [0.0]), log=logs.append) is None
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: (_ for _ in ()).throw(FileNotFoundError("no exe")))
    assert rcc.csf_ground(pycc, _Cloud([0.0], [0.0], [0.0]), log=logs.append) is None
    assert len(logs) == 2 and "skipped" in logs[0] and "no exe" in logs[1]


def test_csf_ground_raises_when_ground_file_unreadable(monkeypatch):
    """s64: the ground file exists but LoadFromFile returns None -> clear RuntimeError, temp folder still removed."""
    seen = {}

    def fake_run(cmd, timeout, capture_output):
        seen["src"] = cmd[cmd.index("-O") + 1]
        open(os.path.splitext(seen["src"])[0] + "_ground_points.bin", "wb").close()
    monkeypatch.setattr(subprocess, "run", fake_run)
    bad = types.SimpleNamespace(**vars(pycc))
    bad.FileIOFilter = types.SimpleNamespace(**vars(_io()))
    bad.FileIOFilter.LoadFromFile = lambda path, params: None
    with pytest.raises(RuntimeError, match="could not load its ground file"):
        rcc.csf_ground(bad, _Cloud([0.0], [0.0], [0.0]))
    assert not os.path.exists(os.path.dirname(seen["src"]))


def test_adapter_outputs_mesh_polylines_stop_cloud_fields():
    P = _slope_cloud()
    V, T = rf.ground_mesh(P, smooth=0.5)
    mesh = rf.make_mesh(V, T)
    src = dict(id=7, kind="user", p0=np.array([1.0, 3.0, 9.0]), vol=1.0, M=2752.3, r=0.62, I=0.4 * 2752.3 * 0.62**2)
    runs = rf.simulate([src], mesh, params=dict(runs=4), seed=1)
    stats = rf.cell_stats(runs, mesh)

    m = rcc.mesh_to_cc(pycc, V, T)
    assert m.T == [tuple(t) for t in T.tolist()] and m.children == [m.vertices] and np.array_equal(m.vertices.P, V)

    g = rcc.trajectories_to_cc(pycc, runs)
    assert g.getChildrenNumber() == 1 and g.getChild(0).name == "Source 7"
    lines = g.getChild(0).children
    assert len(lines) == 4 and all(ln.idx == (0, len(rn["path"])) and np.array_equal(ln.vertices.P, rn["path"][:, 1:4])
                                   for ln, rn in zip(lines, runs))
    assert lines[0].color == rcc.PALETTE[0] and lines[0].closed is False

    s = rcc.stop_cloud(pycc, runs)
    assert s.size() == 4 and s.field("Source id").tolist() == [7] * 4 and s.field("Run").tolist() == [0, 1, 2, 3]
    assert s.field("Status").tolist() == [rcc.STATUSES.index(rn["status"]) for rn in runs]

    vals = rcc.write_stat_fields(m.vertices, stats)
    cloud = _Cloud(*P.T)
    rcc.write_stat_fields(cloud, stats)
    assert list(cloud.sf) == list(rcc.STAT_FIELDS) and cloud.field(rcc.STAT_FIELDS[0]).max() >= 1
    assert np.array_equal(cloud.field(rcc.STAT_FIELDS[0]), rf.stats_at(P, stats)[0])
    assert np.allclose(m.vertices.field(rcc.STAT_FIELDS[1]), vals[1], rtol=1e-6) and vals[1].max() > 0


def test_zone_adapters_1i():
    """closed_polylines walks the DB tree (closed lines with >= 3 vertices only), field_values reads a field,
    write_class_field writes one class per vertex."""
    root = _Obj("root")
    grp = _Obj("zones")
    root.addChild(grp)
    for name, closed, n in (("4 talus", True, 4), ("open", False, 4), ("tiny", True, 2)):
        P = np.arange(3.0 * n).reshape(n, 3)
        line = _Line(_Cloud(*P.T))
        line.setName(name)
        line.setClosed(closed)
        grp.addChild(line)
    found = rcc.closed_polylines(pycc, root)
    assert [f[0] for f in found] == ["4 talus"] and found[0][1].shape == (4, 3) and found[0][1][1, 0] == 3.0
    cloud = _Cloud(np.zeros(4), np.zeros(4), np.zeros(4))
    assert rcc.field_values(cloud, "zone") is None
    vals = rcc.write_class_field(cloud, [[0, 1, 2]], [6])
    assert list(vals) == [6, 6, 6, -1] and list(rcc.field_values(cloud, rcc.CLASS_FIELD)) == [6, 6, 6, -1]
