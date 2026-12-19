"""1p probe (dev/research_s82/P_compass.md): what pycc can read of CloudCompare Compass objects.

Two ways to run it:
- Headless (Compass NOT started; project saved by Compass): set env DSEPY_PROBE_IN=<project.bin> and
  DSEPY_SMOKE_OUT=<folder>, then CloudCompare -SILENT -AUTO_SAVE OFF -PYTHON_SCRIPT tests/smoke/probe_compass.py
- In CloudCompare's Python REPL with the project open and Compass started (Blocker A case):
  exec(open(r"<repo>/tests/smoke/probe_compass.py").read()) -> writes probe_compass.json in %TEMP%.
Output: one record per object carrying 'ccCompassType': python type, name, each Compass metadata key (value or the
error), plane normal / centre / widths, polyline size / first points.
"""
import json
import os
import traceback

import pycc

KEYS = ("ccCompassType", "Cx", "Cy", "Cz", "Nx", "Ny", "Nz", "Strike", "Dip", "DipDir", "RMS", "Radius",
        "search_r", "cost_function", "waypoints", "class_name", "plugin_name", "GID", "Sx", "Ex", "Trend", "Plunge")


def _try(fn):
    try:
        v = fn()
        return v if isinstance(v, (int, float, str, bool, type(None))) else repr(v)[:200]
    except Exception as e:
        return f"ERROR {type(e).__name__}: {e}"[:200]


def _xyz(v):
    return [float(v.x), float(v.y), float(v.z)]


def probe(root):
    out, stack = [], [(root, "")]
    while stack:
        obj, path = stack.pop()
        name = str(_try(obj.getName))
        has = _try(lambda: obj.hasMetaData("ccCompassType"))
        if has is True:
            rec = dict(path=path + "/" + name, type=type(obj).__name__, name=name,
                       meta={k: _try(lambda k=k: obj.getMetaData(k)) for k in KEYS if _try(lambda k=k: obj.hasMetaData(k)) is True})
            if hasattr(obj, "getNormal"):
                rec["normal"] = _try(lambda: _xyz(obj.getNormal()))
            if hasattr(obj, "getCenter"):
                rec["center"] = _try(lambda: _xyz(obj.getCenter()))
            if hasattr(obj, "getXWidth"):
                rec["widths"] = [_try(obj.getXWidth), _try(obj.getYWidth)]
            if hasattr(obj, "getPoint"):
                rec["size"] = _try(obj.size)
                rec["closed"] = _try(obj.isClosed)
                rec["first_points"] = _try(lambda: [_xyz(obj.getPoint(i)) for i in range(min(3, obj.size()))])
            out.append(rec)
        n = _try(obj.getChildrenNumber)
        for i in range(n if isinstance(n, int) else 0):
            stack.append((obj.getChild(i), path + "/" + name))
    return out


res = {"ok": False}
try:
    src = os.environ.get("DSEPY_PROBE_IN")
    if src:
        root = pycc.FileIOFilter.LoadFromFile(src, pycc.FileIOFilter.LoadParameters())
        res["mode"] = "headless " + src
    else:
        root = pycc.GetInstance().dbRootObject()
        res["mode"] = "gui"
    res["objects"] = probe(root)
    res["ok"] = True
except Exception:
    res["error"] = traceback.format_exc()[-2000:]
finally:
    out_dir = os.environ.get("DSEPY_SMOKE_OUT") or os.environ.get("TEMP") or "."
    with open(os.path.join(out_dir, "probe_compass.json"), "w") as f:
        json.dump(res, f, indent=1)
