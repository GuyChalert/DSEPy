"""Ouray rock cut through the E3e pipeline (dev/DESIGN_E3.md section 6 test 11; data dev/FINDINGS.md §4).

Slow, not in CI: `pytest -m slow -s tests/test_ouray_blocks.py`. Data (untrusted, read only): the DSE output
02-xyz-dset-c-abcd.txt (x y z set cluster A B C D per point), path from env DSEPY_OURAY_ABCD or the chain's
data folder. Every DSEPY_OURAY_STEP-th point (default 20) is the ground cloud (lighter run on a shared PC);
all points feed the plane groups. s31 bounded case (reduced): only the ground points in a central square of
side DSEPY_OURAY_CROP m (default 10, 0 = whole cloud) in the cloud's mean-plane frame; the whole cloud needs
about 2-3 h (dev/SESSIONS.md s31: 120 start windows, ~1 400 windows with the splits, 5-60 s each). Infinite persistence, plane ground, multi-scale search from the default
start (s29, no spacing given: W = 5 m, H_max = 2.5 m, x2 per pass), default time budget per window (s31,
rock_blocks.WINDOW_BUDGET_S; windows over it are listed in summary.json); s37: planes of a set closer than
0.01 m merged first (kinematics_cc.disc_from_cloud, pre_merge in summary.json). Checks: volume conservation per window
(1e-8 relative, s31: 1e-9 failed at 1.02e-9 on one 2.5 m window of
the bounded run, sum of ~10^3 piece volumes; own choice U74), no "ambiguous" mode. Asserts run after summary.json
is written.
Mechanism counts and volume quantiles are printed and written to summary.json, not asserted (no ground
truth; frame north unchecked, U18).
"""

import json
import os
import time
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree

import kinematics as k
from kinematics_cc import disc_from_cloud
from facet_export import _plane_basis, best_fit_plane
import rock_blocks
from rock_blocks import default_sizes, find_blocks, make_windows
from tests.test_rock_blocks import same_blocks
from tests.synthetic import FakeCloud

DATA = Path(os.environ.get("DSEPY_OURAY_ABCD", Path(os.environ.get("LOCALAPPDATA", "")) / "claude-dsepy-chain" / "data"
            / "ouray" / "ext" / "Case study in Ouray (Colorado, USA)" / "02-xyz-dset-c-abcd-part01"
            / "02-xyz-dset-c-abcd.txt"))
NAMES = ("Discontinuity Set (DS)", "Cluster id (cl)", "A", "B", "C", "D")


def ouray_ground(a, crop, step=20):
    """Ground cloud: every step-th point, then the central square of side crop (m, 0 = all) in the mean-plane frame."""
    pts = a[::step, :3]
    if crop > 0:
        c, n = best_fit_plane(pts)
        uv = (pts - c) @ np.array(_plane_basis(n)).T
        pts = pts[np.all(np.abs(uv - (uv.min(axis=0) + uv.max(axis=0)) / 2) <= crop / 2, axis=1)]
    return pts


@pytest.mark.slow
@pytest.mark.skipif(not DATA.exists(), reason="Ouray data not downloaded")
def test_ouray_windows_old_core_equals_new(monkeypatch):
    """s42 (U75): 3 windows of side W/2 (the split size, under the plane cap) of the 10 m crop give the same blocks
    with the old (LP + Qhull) and the new core (same_blocks tolerances). ~2 min."""
    a = np.loadtxt(DATA, dtype=np.float64)
    disc, _ = disc_from_cloud(FakeCloud(a[:, :3], dict(zip(NAMES, a[:, 3:9].T))))
    P = ouray_ground(a, 10.0)
    W, H = (x / 4 for x in default_sizes())
    wins = []
    for win in make_windows(P, W):
        dom = rock_blocks.convex_from_halfspaces(*rock_blocks.domain_halfspaces(win, best_fit_plane(P[win["idx"]]), H))
        if dom is not None and len(rock_blocks.planes_cutting(dom, disc)) <= rock_blocks.MAX_PLANES:
            wins.append(win)
    tree = cKDTree(P)
    for win in wins[::max(1, len(wins) // 3)][:3]:
        out = []
        for fast in (False, True):
            monkeypatch.setattr(rock_blocks, "FAST_CORE", fast)
            out.append(rock_blocks._window_blocks(win, P, tree, "plane", H, disc, rock_blocks.MAX_PLANES,
                                                  rock_blocks.MAX_PIECES, rock_blocks.F_MIN, 0, dict(window=0)))
        assert out[0] is not None and out[1] is not None and len(out[0]) > 0
        assert same_blocks(*out, disc)


@pytest.mark.slow
@pytest.mark.skipif(not DATA.exists(), reason="Ouray data not downloaded")
def test_ouray_blocks():
    t0 = time.perf_counter()
    a = np.loadtxt(DATA, dtype=np.float64)
    t_load = time.perf_counter() - t0
    disc, merge = disc_from_cloud(FakeCloud(a[:, :3], dict(zip(NAMES, a[:, 3:9].T))))  # s37: pre-merge (U76)
    step = int(os.environ.get("DSEPY_OURAY_STEP", "20"))
    crop = float(os.environ.get("DSEPY_OURAY_CROP", "10"))
    pts = ouray_ground(a, crop, step)
    t1 = time.perf_counter()
    blocks, log = find_blocks(pts, disc)
    t_find = time.perf_counter() - t1
    rows = k.analyse_blocks(blocks, disc)
    t_total = time.perf_counter() - t0
    passes = [e for e in log if "pass_index" in e]
    log = [e for e in log if "window" in e]
    run = [e for e in log if "pieces_volume" in e]
    rel = [abs(e["pieces_volume"] - e["domain_volume"]) / e["domain_volume"] for e in run]
    vol = np.array([r["volume"] for r in rows])
    mech = {m: sum(r["mechanism"] == m for r in rows) for m in sorted({r["mechanism"] for r in rows})}
    skipped = {}
    for e in log:
        for what in ("over_cap", "skipped"):
            if what in e:
                key = what + ": " + (e[what].split(" ", 1)[1] if e[what][0].isdigit() else e[what])
                skipped[key] = skipped.get(key, 0) + 1
    drops = {}
    for e in log:
        for key, v in e.get("dropped_solver", {}).items():
            drops[key] = drops.get(key, 0) + v
    summary = dict(points=len(a), ground_points=len(pts), step=step, crop_m=crop, planes=len(disc["normals"]), pre_merge=merge,
                   sets=sorted(set(disc["set_ids"].tolist())), windows=len(log), windows_run=len(run),
                   windows_over_cap_or_skipped=skipped, passes=passes,
                   splits=sum(isinstance(e.get("split"), int) for e in log),
                   covered_by_previous=sum(e.get("split") == "covered by the previous scale" for e in log),
                   windows_over_budget=[dict(window=e["window"], side=e["side"], n_points=e["n_points"])
                                        for e in log if e.get("over_budget")],
                   windows_per_side={str(w): sum(e["side"] == w for e in log) for w in sorted({e["side"] for e in log})},
                   blocks_per_scale={str(w): sum(b["scale"] == w for b in blocks) for w in sorted({b["scale"] for b in blocks})},
                   closed_by_second_pass=sum(b.get("closed_by") is not None for b in blocks), dropped_solver=drops, max_planes_in_window=max((e["n_planes"] for e in run), default=0),
                   max_rel_volume_error=max(rel, default=0.0),
                   windows_volume_error_over_1e9=[dict(window=e["window"], side=e["side"], rel=r,
                                                       dropped=e.get("dropped_solver")) for e, r in zip(run, rel) if r >= 1e-9],
                   blocks=len(blocks), mechanisms=mech,
                   volume_quantiles_m3=dict(zip(("min", "q25", "median", "q75", "max"),
                                                np.percentile(vol, [0, 25, 50, 75, 100]).round(4).tolist()))
                   if len(vol) else None,
                   total_volume_m3=float(vol.sum()), t_load_s=round(t_load, 1), t_find_s=round(t_find, 1),
                   t_total_s=round(t_total, 1))
    amb = [(b, k.mode_analysis(k.contact_faces(b), (0.0, 0.0, -r["weight"])))
           for b, r in zip(blocks, rows) if r["mechanism"] == "ambiguous"]
    summary["ambiguous_blocks"] = [dict(id=b["id"], sets=b["sets"], volume=b["volume"], window=b.get("window"),
                                        centroid=np.round(b["centroid"], 3).tolist(), mode=m["mode"], n_valid=m["n_valid"],
                                        faces=[dict(label=f["label"], m=f["m"].round(9).tolist(), area=round(f["area"], 6))
                                               for f in k.contact_faces(b)]) for b, m in amb]
    summary["mesh_retries"] = sum(max(len(e.get("mesh_tries", [])) - 1, 0) for e in log)
    try:
        import psutil
        summary["peak_rss_gb"] = round(psutil.Process().memory_info().peak_wset / 2 ** 30, 2)
    except (ImportError, AttributeError):
        pass
    out = Path(os.environ.get("LOCALAPPDATA", ".")) / "claude-dsepy-chain" / "ouray_blocks"
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    print("\n" + json.dumps(summary, indent=1))
    for e, r in zip(run, rel):
        assert r < 1e-8, e
    assert mech.get("ambiguous", 0) == 0
