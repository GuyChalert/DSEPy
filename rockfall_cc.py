# -*- coding: utf-8 -*-
"""CloudCompare (pycc) adapter of the Rockfall tool (dev/DESIGN_E6.md §1, §5; pattern of kinematics_cc.py).
The only module where rockfall meets pycc and subprocess: rockfall.py stays pure numpy/scipy.

CSF ground filter through a second CloudCompare.exe (temp BIN + subprocess); ground mesh as ccMesh; one ccPolyline
per run grouped per source; stop-point cloud; per-cell statistics as scalar fields on any cloud.
"""

import os
import shutil
import subprocess
import tempfile

import numpy as np

import rockfall
import stereonet

CC_EXE = os.environ.get("DSEPY_CC_EXE", r"C:\Program Files\CloudCompare\CloudCompare.exe")
STATUSES = ("stopped", "left_mesh", "max_steps")  # "Status" field code = index, -1 = other
# 10 distinct colours per source (Sasha Trubetskoy's list, as kinematics_cc COLOURS), cycled.
PALETTE = ((230, 25, 75), (60, 180, 75), (0, 130, 200), (245, 130, 48), (145, 30, 180),
           (70, 240, 240), (240, 50, 230), (210, 245, 60), (0, 128, 128), (170, 110, 40))
STAT_FIELDS = ("Rockfall passage count", "Rockfall max energy (kJ)", "Rockfall max bounce height (m)",
               "Rockfall max bounce height normal to ground (m)")  # R3


def _first_cloud(pycc, obj):
    return obj if isinstance(obj, pycc.ccPointCloud) else obj.getChild(0)


def csf_ground(pycc, cloud, cc_exe=CC_EXE, timeout=600, log=print, **csf):
    """Ground points (k,3) of `cloud` by CSF in CloudCompare.exe, or None (missing exe, timeout, no output):
    the caller then keeps the unfiltered cloud (U59 fallback). BIN round trip keeps the cloud's global shift,
    so the points come back in the same local frame as cloud.points().
    Raises RuntimeError when the ground file exists but LoadFromFile returns None (unreadable output)."""
    tmp = tempfile.mkdtemp(prefix="dsepy_csf_")
    try:
        src = os.path.join(tmp, "rockfall_csf_in.bin")
        pycc.FileIOFilter.SaveToFile(cloud, src, pycc.FileIOFilter.SaveParameters())
        out = os.path.join(tmp, "rockfall_csf_in_ground_points.bin")
        subprocess.run(rockfall.csf_command(cc_exe, src, **csf), timeout=timeout, capture_output=True)
        if not os.path.isfile(out):
            log(f"CSF: no ground file from {cc_exe}; ground filter skipped")
            return None
        loaded = pycc.FileIOFilter.LoadFromFile(out, pycc.FileIOFilter.LoadParameters())
        if loaded is None:  # s64 (s57 review): the file is there but CloudCompare cannot read it
            raise RuntimeError(f"CSF: CloudCompare could not load its ground file {out}")
        ground = _first_cloud(pycc, loaded)
        return np.array(ground.points(), dtype=np.float64)
    except (OSError, subprocess.SubprocessError) as e:
        log(f"CSF failed ({e}); ground filter skipped")
        return None
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def _vertex_cloud(pycc, P, name="vertices"):
    P = np.asarray(P, float)
    c = pycc.ccPointCloud(P[:, 0], P[:, 1], P[:, 2])
    c.setName(name)
    return c


def mesh_to_cc(pycc, V, T, name="Rockfall ground mesh"):
    """ccMesh of (V, T); its vertex cloud is a child (keeps it alive, holds the statistics fields)."""
    vertices = _vertex_cloud(pycc, V)
    vertices.setEnabled(False)
    mesh = pycc.ccMesh(vertices)
    for t in np.asarray(T, int):
        mesh.addTriangle(int(t[0]), int(t[1]), int(t[2]))
    mesh.addChild(vertices)
    mesh.setName(name)
    return mesh


def trajectories_to_cc(pycc, runs, name="Rockfall trajectories"):
    """ccHObject group > one group per source ("Source <id>") > one open ccPolyline per run ("Run <k> <status>"),
    vertices = the recorded path rows (impacts, edge crossings, flight samples), coloured by source."""
    group, per_source = pycc.ccHObject(name), {}
    for rn in runs:
        sid = rn["source_id"]
        if sid not in per_source:
            per_source[sid] = pycc.ccHObject(f"Source {sid}")
            group.addChild(per_source[sid])
        vertices = _vertex_cloud(pycc, rn["path"][:, 1:4])
        line = pycc.ccPolyline(vertices)
        line.addPointIndex(0, vertices.size())
        line.setClosed(False)
        line.addChild(vertices)
        line.setName(f"Run {rn['run']} {rn['status']}")
        if hasattr(pycc, "Rgb"):
            line.setColor(pycc.Rgb(*PALETTE[list(per_source).index(sid) % len(PALETTE)]))
            line.showColors(True)
        per_source[sid].addChild(line)
    return group


def stop_cloud(pycc, runs, name="Rockfall stop points"):
    """Cloud of the run end points with fields "Source id", "Run", "Status" (index in STATUSES, -1 other)."""
    cloud = _vertex_cloud(pycc, np.array([rn["stop"] for rn in runs]), name)
    # shortcut: source ids must be numbers (E3/E5 block ids); map names to codes when E6d adds named user sources.
    stereonet.write_scalar_field_cpp(cloud, "Source id", [float(rn["source_id"]) for rn in runs])
    stereonet.write_scalar_field_cpp(cloud, "Run", [rn["run"] for rn in runs])
    stereonet.write_scalar_field_cpp(cloud, "Status", [STATUSES.index(rn["status"]) if rn["status"] in STATUSES
                                                       else -1 for rn in runs])
    return cloud


def write_stat_fields(cloud, stats):
    """STAT_FIELDS on any cloud (input cloud or a mesh's vertex cloud) by each point's xy cell (cell_stats)."""
    values = rockfall.stats_at(np.asarray(cloud.points(), dtype=np.float64), stats)
    for name, v in zip(STAT_FIELDS, values):
        stereonet.write_scalar_field_cpp(cloud, name, v)
    return values


CLASS_FIELD = "Rockfall ground class"  # 1i


def write_class_field(cloud, T, tri_class):
    """CLASS_FIELD on a mesh's vertex cloud: each vertex takes the class of one triangle using it (display only)."""
    T = np.asarray(T, int)
    values = np.full(cloud.size(), -1.0)
    values[T.ravel()] = np.repeat(np.asarray(tri_class, float), 3)
    stereonet.write_scalar_field_cpp(cloud, CLASS_FIELD, values)
    return values


def field_values(cloud, name):
    """Values (n,) of the scalar field `name` of a cloud, None when it has no such field."""
    idx = cloud.getScalarFieldIndexByName(name)
    if idx < 0:
        return None
    return np.asarray(cloud.getScalarField(idx).asArray(), dtype=np.float64)


def closed_polylines(pycc, root=None):
    """(name, (k,3) vertices) of every closed ccPolyline under the DB root (1i zones; same local coordinates as the
    clouds' points()). Polylines with fewer than 3 vertices are skipped."""
    out, stack = [], [pycc.GetInstance().dbRootObject() if root is None else root]
    while stack:
        obj = stack.pop()
        if isinstance(obj, pycc.ccPolyline) and obj.isClosed() and obj.size() >= 3:
            P = [obj.getPoint(i) for i in range(obj.size())]
            out.append((obj.getName(), np.array([[q.x, q.y, q.z] for q in P], float)))
        stack += [obj.getChild(i) for i in range(obj.getChildrenNumber())]
    return out
