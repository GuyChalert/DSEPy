"""Smoke script run INSIDE CloudCompare (-PYTHON_SCRIPT) for E3e (rock blocks pipeline through pycc).

    .venv/Scripts/python tests/smoke/run_smoke.py tests/smoke/smoke_blocks.py

Builds a pycc cloud of a planar rock cut through synthetic.key_block (DS / cl / A-D fields as DSE writes
them), then kinematics_cc.groups_from_cloud -> planes_from_groups -> find_blocks -> analyse_blocks ->
"Block id" / "Mechanism" fields + block meshes saved as blocks.bin. Output dir: env DSEPY_SMOKE_OUT.
"""
import json
import os
import sys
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
    import kinematics
    import kinematics_cc as kcc
    import rock_blocks
    import stereonet
    from tests.synthetic import key_block, slope_cut_cloud

    loaded = pycc.GetCmdLineInstance().clouds()[0].pc  # run_smoke.py checks these two numbers
    xyz = np.asarray(loaded.points(), dtype=np.float64)
    res["n_points"], res["mean_z"] = int(len(xyz)), float(xyz[:, 2].mean())

    pts, _, ans = key_block(seed=1)
    P, F = slope_cut_cloud(pts, ans, 0, [1, 2, 3], step=0.25)
    cloud = pycc.ccPointCloud(P[:, 0], P[:, 1], P[:, 2])
    for name, values in F.items():
        stereonet.write_scalar_field_cpp(cloud, name, values)
    disc = rock_blocks.planes_from_groups(kcc.groups_from_cloud(cloud))
    blocks, log = rock_blocks.find_blocks(np.asarray(cloud.points(), dtype=np.float64), disc, W=21.0, H_max=12.0)
    rows = kinematics.analyse_blocks(blocks, disc)
    ids, codes = kcc.write_block_fields(cloud, blocks, rows)
    group = kcc.block_meshes(pycc, blocks, rows)
    saved = pycc.FileIOFilter.SaveToFile(group, os.path.join(out_dir, "blocks.bin"), pycc.FileIOFilter.SaveParameters())
    b = min(blocks, key=lambda b: np.linalg.norm(b["centroid"] - ans["centroid"]))
    row = next(r for r in rows if r["id"] == b["id"])
    sf = np.asarray(cloud.getScalarField(cloud.getScalarFieldIndexByName("Block id")).asArray())
    res.update(n_planes=len(disc["normals"]), n_blocks=len(blocks), key_volume=b["volume"], expected=ans["volume"],
               mechanism=row["mechanism"], slope_face=b["slope_face"], points_on_key=int((ids == b["id"]).sum()),
               n_meshes=group.getChildrenNumber(), save_result=str(saved))
    assert len(disc["normals"]) == 3 and abs(b["volume"] - ans["volume"]) < 1e-6 * ans["volume"]
    assert row["mechanism"] == "planar" and group.getChildrenNumber() == len(blocks)
    assert np.array_equal(sf.astype(int), ids) and res["points_on_key"] > 10
    assert os.path.getsize(os.path.join(out_dir, "blocks.bin")) > 0
    res["ok"] = True
except Exception:
    res["error"] = traceback.format_exc()[-2000:]
finally:
    with open(os.path.join(out_dir, "result.json"), "w") as f:
        json.dump(res, f, indent=1)
