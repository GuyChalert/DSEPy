"""Ouray rock cut through the E3e pipeline (dev/DESIGN_E3.md section 6 test 11; data dev/FINDINGS.md §4).

Slow, not in CI: `pytest -m slow -s tests/test_ouray_blocks.py`. Data (untrusted, read only): the DSE output
02-xyz-dset-c-abcd.txt (x y z set cluster A B C D per point), path from env DSEPY_OURAY_ABCD or the chain's
data folder. Every DSEPY_OURAY_STEP-th point (default 20) is the ground cloud (lighter run on a shared PC);
all points feed the plane groups. Infinite persistence, plane ground, default W / H_max (no spacing given:
W = 10 m, H_max = 5 m). Checks: volume conservation per window (1e-9 relative), no "ambiguous" mode.
Mechanism counts and volume quantiles are printed and written to summary.json, not asserted (no ground
truth; frame north unchecked, U18).
"""

import json
import os
import time
from pathlib import Path

import numpy as np
import pytest

import kinematics as k
from kinematics_cc import groups_from_cloud
from rock_blocks import find_blocks, planes_from_groups
from tests.synthetic import FakeCloud

DATA = Path(os.environ.get("DSEPY_OURAY_ABCD", Path(os.environ.get("LOCALAPPDATA", "")) / "claude-dsepy-chain" / "data"
            / "ouray" / "ext" / "Case study in Ouray (Colorado, USA)" / "02-xyz-dset-c-abcd-part01"
            / "02-xyz-dset-c-abcd.txt"))
NAMES = ("Discontinuity Set (DS)", "Cluster id (cl)", "A", "B", "C", "D")


@pytest.mark.slow
@pytest.mark.skipif(not DATA.exists(), reason="Ouray data not downloaded")
def test_ouray_blocks():
    t0 = time.perf_counter()
    a = np.loadtxt(DATA, dtype=np.float64)
    t_load = time.perf_counter() - t0
    disc = planes_from_groups(groups_from_cloud(FakeCloud(a[:, :3], dict(zip(NAMES, a[:, 3:9].T)))))
    step = int(os.environ.get("DSEPY_OURAY_STEP", "20"))
    pts = a[::step, :3]
    t1 = time.perf_counter()
    blocks, log = find_blocks(pts, disc)
    t_find = time.perf_counter() - t1
    rows = k.analyse_blocks(blocks, disc)
    t_total = time.perf_counter() - t0
    run = [e for e in log if "skipped" not in e]
    for e in run:
        assert abs(e["pieces_volume"] - e["domain_volume"]) < 1e-9 * e["domain_volume"], e
    vol = np.array([r["volume"] for r in rows])
    mech = {m: sum(r["mechanism"] == m for r in rows) for m in sorted({r["mechanism"] for r in rows})}
    skipped = {}
    for e in log:
        if "skipped" in e:
            key = e["skipped"].split(" ", 1)[1] if e["skipped"][0].isdigit() else e["skipped"]
            skipped[key] = skipped.get(key, 0) + 1
    summary = dict(points=len(a), ground_points=len(pts), step=step, planes=len(disc["normals"]),
                   sets=sorted(set(disc["set_ids"].tolist())), windows=len(log), windows_run=len(run),
                   windows_skipped=skipped, max_planes_in_window=max((e["n_planes"] for e in run), default=0),
                   blocks=len(blocks), mechanisms=mech,
                   volume_quantiles_m3=dict(zip(("min", "q25", "median", "q75", "max"),
                                                np.percentile(vol, [0, 25, 50, 75, 100]).round(4).tolist()))
                   if len(vol) else None,
                   total_volume_m3=float(vol.sum()), t_load_s=round(t_load, 1), t_find_s=round(t_find, 1),
                   t_total_s=round(t_total, 1))
    try:
        import psutil
        summary["peak_rss_gb"] = round(psutil.Process().memory_info().peak_wset / 2 ** 30, 2)
    except (ImportError, AttributeError):
        pass
    out = Path(os.environ.get("LOCALAPPDATA", ".")) / "claude-dsepy-chain" / "ouray_blocks"
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    print("\n" + json.dumps(summary, indent=1))
    assert mech.get("ambiguous", 0) == 0
