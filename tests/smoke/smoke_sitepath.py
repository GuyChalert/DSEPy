"""Smoke script run INSIDE CloudCompare (-PYTHON_SCRIPT): records how the embedded Python builds sys.path
(user site, flags, env) and whether scipy imports, before and after tests/smoke/_userpath.py. Output: result.json.
"""
import json
import os
import site
import sys
import traceback

import numpy as np
import pycc

out_dir = os.environ["DSEPY_SMOKE_OUT"]
res = {"ok": False}


def try_import(name):
    try:
        return getattr(__import__(name), "__version__", "ok")
    except Exception as e:
        return f"{type(e).__name__}: {e}"[:200]


try:
    res["sys_path"] = list(sys.path)
    res["flags"] = {k: getattr(sys.flags, k) for k in ("isolated", "no_user_site", "ignore_environment", "no_site")}
    res["ENABLE_USER_SITE"] = site.ENABLE_USER_SITE
    res["usersite"] = site.getusersitepackages()
    res["usersite_isdir"] = os.path.isdir(res["usersite"])
    res["prefix"], res["executable"] = sys.prefix, sys.executable
    res["env"] = {k: os.environ.get(k) for k in ("PYTHONPATH", "PYTHONUSERBASE", "PYTHONHOME", "PYTHONNOUSERSITE")}
    res["scipy_before"] = try_import("scipy")
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import _userpath  # noqa: F401
    res["scipy_after"] = try_import("scipy")
    xyz = np.asarray(pycc.GetCmdLineInstance().clouds()[0].pc.points())
    res["n_points"], res["mean_z"] = int(len(xyz)), float(xyz[:, 2].mean())
    res["ok"] = not res["scipy_after"].startswith(("ModuleNotFound", "ImportError"))
except Exception:
    res["error"] = traceback.format_exc()[-2000:]
finally:
    with open(os.path.join(out_dir, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
