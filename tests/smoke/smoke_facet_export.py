"""Smoke script run INSIDE CloudCompare (-PYTHON_SCRIPT) for SPEC E1 (facet export, numerics only).

Input: the cloud loaded with -O by run_smoke.py (plane z = 0.5 x: one facet, dip 26.565, dip dir 270).
Output dir: env DSEPY_SMOKE_OUT. Writes facets_points.dxf / facets_planar.dxf (layers J_1_CL_1 / J_1_CL_2), facets_*.csv, result.json;
checks ezdxf / trimesh / manifold3d import (U2) and records the cloud's ancestor names (U27).
"""
import csv
import json
import os
import sys
import traceback

import numpy as np
import pycc

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import _userpath  # noqa: E402,F401  (scipy from the user site)
out_dir = os.environ["DSEPY_SMOKE_OUT"]
res = {"ok": False}

try:
    # U2 / U14: the three libraries import from CloudCompare's Python (user site)
    import ezdxf
    import manifold3d
    import trimesh
    res["versions"] = {m.__name__: getattr(m, "__version__", "?") for m in (ezdxf, trimesh, manifold3d)}
    import facet_export as fe
    import stereonet
    from gui_facet_export import cloud_folder

    cmd = pycc.GetCmdLineInstance()
    cloud = cmd.clouds()[0].pc
    names, obj = [], cloud
    while obj is not None and len(names) < 10:  # U27: how CloudCompare names the cloud's ancestors
        names.append(str(obj.getName()))
        obj = obj.getParent() if hasattr(obj, "getParent") else None
    res["ancestor_names"], res["cloud_folder"] = names, cloud_folder(cloud)
    xyz = np.asarray(cloud.points(), dtype=np.float64)
    res["n_points"] = int(len(xyz))
    res["mean_z"] = float(xyz[:, 2].mean())
    n = np.array([-0.5, 0.0, 1.0]) / np.sqrt(1.25)
    info = {"normal": tuple(n), "dip": float(np.degrees(np.arctan(0.5))), "dipdir": 270.0}
    shape = stereonet.compute_cluster_convex_facet(xyz, n, "convex")[0]
    rows = []
    for mode, cl in (("points", "CL_1"), ("planar", "CL_2")):
        csv_path, r = fe.export_facets([("J_1", cl, xyz, info, shape)], out_dir, csv_name=f"facets_{mode}.csv", mode=mode)
        rows += r
        with open(csv_path, newline="") as f:
            got = list(csv.DictReader(f))[0]
        assert (got["file"], got["layer"], got["status"]) == (f"facets_{mode}.dxf", f"J_1_{cl}", "ok"), got
    res["rows"] = rows
    # 200 random points over x, y in [0, 10]: hull ~ 95 % of the 10 x 10 square (slope factor sqrt(1.25)),
    # the trimmed points mesh keeps >= ~90 % of the hull (facet_export.EDGE_K note).
    full = 100.0 * np.sqrt(1.25)
    for r in rows:
        assert 0.7 * full < r["area_m2"] <= full + 1e-6, r
        assert abs(r["roughness_std_m"] - 0.01) < 0.003, r  # 1 cm noise in z, ~0.89 cm normal to the plane
        faces = ezdxf.readfile(os.path.join(out_dir, r["file"])).modelspace().query("3DFACE")
        assert len(faces) > 0 and faces[0].dxf.layer == r["layer"] and faces[0].has_xdata("DSEPY")
    res["ok"] = True
except Exception:
    res["error"] = traceback.format_exc()[-2000:]
finally:
    with open(os.path.join(out_dir, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
