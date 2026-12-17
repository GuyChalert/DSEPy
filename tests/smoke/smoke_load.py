"""Smoke script run INSIDE CloudCompare (-PYTHON_SCRIPT). Template for one smoke script per package.

Input: the cloud CloudCompare loaded with -O (fallback: env DSEPY_SMOKE_IN via FileIOFilter).
Output dir: env DSEPY_SMOKE_OUT. Writes result.json (+ api.json with the live pycc API, for FINDINGS).
"""
import json
import os
import sys
import traceback

import numpy as np
import pycc
import cccorelib

out_dir = os.environ["DSEPY_SMOKE_OUT"]
res = {"ok": False, "argv": sys.argv, "python": sys.version, "steps": {}}


def step(name, fn):
    try:
        res["steps"][name] = repr(fn())[:300]
    except Exception:
        res["steps"][name] = "FAILED: " + traceback.format_exc(limit=1)[-300:]


def public(o):
    return sorted(n for n in dir(o) if not n.startswith("_"))


try:
    api = {"pycc": public(pycc), "cccorelib": public(cccorelib)}
    for cls in ("ccPointCloud", "ccMesh", "ccScalarField", "FileIOFilter", "ccHObject", "ccCommandLineInterface"):
        if hasattr(pycc, cls):
            api[cls] = public(getattr(pycc, cls))
    for mod in ("pym3c2", "pycsf", "pymeshboolean", "pyfacets"):
        try:
            __import__(mod)
            api[mod] = "importable"
        except Exception as e:
            api[mod] = f"{type(e).__name__}: {e}"[:200]
    with open(os.path.join(out_dir, "api.json"), "w") as f:
        json.dump(api, f, indent=1)

    cloud = None
    cmd = pycc.GetCmdLineInstance() if hasattr(pycc, "GetCmdLineInstance") else None
    res["cmdline_instance"] = repr(cmd)
    if cmd is not None:
        clouds = cmd.clouds()
        res["cmdline_clouds"] = len(clouds)
        if clouds:
            cloud = clouds[0].pc
    if cloud is None:
        cloud = pycc.FileIOFilter.LoadFromFile(os.environ["DSEPY_SMOKE_IN"], pycc.FileIOFilter.LoadParameters())
        if not isinstance(cloud, pycc.ccPointCloud):
            cloud = cloud.getChild(0)

    xyz = np.asarray(cloud.points())
    res["n_points"] = int(xyz.shape[0])
    res["mean_z"] = float(xyz[:, 2].mean())
    res["has_normals"] = bool(cloud.hasNormals())
    step("normals_np", lambda: np.asarray(cloud.normals())[:1].tolist())
    # Trivial compute with pycc: a scalar field holding z.
    idx = cloud.addScalarField("smoke_z")
    sf = cloud.getScalarField(idx)
    sf.asArray()[:] = xyz[:, 2]
    sf.computeMinAndMax()
    res["sf_max"] = float(sf.getMax())
    step("save_bin", lambda: pycc.FileIOFilter.SaveToFile(
        cloud, os.path.join(out_dir, "smoke_out.bin"), pycc.FileIOFilter.SaveParameters()))
    res["ok"] = True
except Exception:
    res["error"] = traceback.format_exc()[-2000:]
finally:
    with open(os.path.join(out_dir, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
