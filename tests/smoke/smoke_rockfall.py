"""Smoke script run INSIDE CloudCompare (-PYTHON_SCRIPT) for E6c (rockfall ground + pycc adapter).

    .venv/Scripts/python tests/smoke/run_smoke.py tests/smoke/smoke_rockfall.py --timeout 600

Synthetic 35 deg slope + flat runout with a few "vegetation" points 2 m above it -> CSF in a second
CloudCompare.exe (rockfall_cc.csf_ground) -> ground_mesh -> 10 runs -> ground mesh, polylines, stop cloud and
statistics fields, all saved as rockfall.bin. Output dir: env DSEPY_SMOKE_OUT.
"""
import json
import os
import sys
import time
import traceback

import numpy as np
import pycc

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _userpath  # noqa: E402,F401  (scipy from the user site)
out_dir = os.environ["DSEPY_SMOKE_OUT"]
res = {"ok": False}

try:
    import rockfall as rf
    import rockfall_cc as rcc

    loaded = pycc.GetCmdLineInstance().clouds()[0].pc  # run_smoke.py checks these two numbers
    xyz = np.asarray(loaded.points(), dtype=np.float64)
    res["n_points"], res["mean_z"] = int(len(xyz)), float(xyz[:, 2].mean())

    x, y = (a.ravel() for a in np.meshgrid(np.arange(0, 24, 0.25), np.arange(0, 6, 0.25)))
    z = np.where(x < 12, (12 - x) * np.tan(np.radians(35)), 0.0)
    P = np.column_stack([x, y, z])
    veg = P[::40] + [0.0, 0.0, 2.0]
    A = np.vstack([P, veg])
    cloud = pycc.ccPointCloud(A[:, 0], A[:, 1], A[:, 2])
    cloud.setName("rockfall smoke cloud")

    t0 = time.time()
    G = rcc.csf_ground(pycc, cloud, timeout=300, log=lambda m: res.setdefault("log", []).append(m))
    res.update(csf_s=round(time.time() - t0, 1), n_in=len(A), n_ground=None if G is None else len(G))
    if G is None:
        G = A  # U59 fallback; the smoke still fails below (CSF must work here)
    V, T = rf.ground_mesh(G, smooth=0.5)
    mesh = rf.make_mesh(V, T)
    src = dict(id=1, kind="user", p0=np.array([1.0, 3.0, 9.0]), vol=1.0, M=2752.3, r=0.62, I=0.4 * 2752.3 * 0.62**2)
    runs = rf.simulate([src], mesh, params=dict(runs=10), seed=0)
    stats = rf.cell_stats(runs, mesh)

    root = pycc.ccHObject("Rockfall smoke")
    m = rcc.mesh_to_cc(pycc, V, T)
    rcc.write_stat_fields(m.getChild(0), stats)
    lines = rcc.trajectories_to_cc(pycc, runs)
    stops = rcc.stop_cloud(pycc, runs)
    rcc.write_stat_fields(cloud, stats)
    for o in (cloud, m, lines, stops):
        root.addChild(o)
    saved = pycc.FileIOFilter.SaveToFile(root, os.path.join(out_dir, "rockfall.bin"),
                                         pycc.FileIOFilter.SaveParameters())

    def fields(c):
        return [c.getScalarFieldName(i) for i in range(c.getNumberOfScalarFields())]
    res.update(n_vertices=len(V), n_triangles=m.size(), n_source_groups=lines.getChildrenNumber(),
               n_polylines=lines.getChild(0).getChildrenNumber(),
               polyline_sizes=[lines.getChild(0).getChild(i).size() for i in range(lines.getChild(0).getChildrenNumber())],
               statuses=[rn["status"] for rn in runs], runouts=[round(rn["runout_m"], 2) for rn in runs],
               stop_points=stops.size(), stop_fields=fields(stops), cloud_fields=fields(cloud),
               vertex_fields=fields(m.getChild(0)), max_count=float(stats["count"].max()), save_result=str(saved))
    veg_kept = int((G[:, 2] - np.where(G[:, 0] < 12, (12 - G[:, 0]) * np.tan(np.radians(35)), 0.0) > 1.0).sum())
    res["vegetation_points_kept"] = veg_kept
    assert res["n_ground"] is not None and res["n_ground"] < len(A) and veg_kept == 0
    assert m.size() == len(T) and res["n_polylines"] == 10 and stops.size() == 10
    assert res["stop_fields"] == ["Source id", "Run", "Status"]
    assert all(f in res["cloud_fields"] and f in res["vertex_fields"] for f in rcc.STAT_FIELDS)
    assert os.path.getsize(os.path.join(out_dir, "rockfall.bin")) > 0
    res["ok"] = True
except Exception:
    res["error"] = traceback.format_exc()[-2000:]
finally:
    with open(os.path.join(out_dir, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
