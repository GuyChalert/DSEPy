"""Smoke script run INSIDE CloudCompare (-PYTHON_SCRIPT) for SPEC E1 (facet export, numerics only).

Input: the cloud loaded with -O by run_smoke.py (plane z = 0.5 x: one facet, dip 26.565, dip dir 270).
Output dir: env DSEPY_SMOKE_OUT. Writes J_1_CL_1.dxf, J_1_CL_2.dxf (points / planar mesh), facets_*.csv, result.json.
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
    import facet_export as fe

    cmd = pycc.GetCmdLineInstance()
    cloud = cmd.clouds()[0].pc
    xyz = np.asarray(cloud.points(), dtype=np.float64)
    res["n_points"] = int(len(xyz))
    res["mean_z"] = float(xyz[:, 2].mean())
    n = np.array([-0.5, 0.0, 1.0]) / np.sqrt(1.25)
    info = {"normal": tuple(n), "dip": float(np.degrees(np.arctan(0.5))), "dipdir": 270.0}
    rows = []
    for mode, cl in (("points", "CL_1"), ("planar", "CL_2")):
        csv_path, r = fe.export_facets([("J_1", cl, xyz, info)], out_dir, csv_name=f"facets_{mode}.csv", mode=mode)
        rows += r
        with open(csv_path, newline="") as f:
            assert list(csv.DictReader(f))[0]["file"] == f"J_1_{cl}.dxf"
    res["rows"] = rows
    # 200 random points over x, y in [0, 10]: hull ~ 95 % of the 10 x 10 square (slope factor sqrt(1.25)),
    # the trimmed points mesh keeps >= ~90 % of the hull (facet_export.EDGE_K note).
    full = 100.0 * np.sqrt(1.25)
    for r in rows:
        assert 0.7 * full < r["area_m2"] <= full + 1e-6, r
        assert abs(r["roughness_std_m"] - 0.01) < 0.003, r  # 1 cm noise in z, ~0.89 cm normal to the plane
        txt = open(os.path.join(out_dir, r["file"]), encoding="ascii").read()
        assert txt.count("\n3DFACE\n") > 0 and "\nDSEPY\n" in txt and txt.endswith("EOF\n")
    res["ok"] = True
except Exception:
    res["error"] = traceback.format_exc()[-2000:]
finally:
    with open(os.path.join(out_dir, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
