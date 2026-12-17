"""Benchmark old vs new block core (s42, U75) on a fixed set of Ouray windows; prints a table and checks equality.

Usage (repo root): python dev/bench_block_core.py [n_windows=6] [crop_m=10] [profile=0]
Windows: pass-0 windows (default side W, plane ground) and windows of side W/2 (the split size) of the central crop
of the Ouray ground cloud (every 20th point, as tests/test_ouray_blocks.py) that are under the plane cap, every k-th
one so that n_windows spread over the crop. Each window runs
rock_blocks._window_blocks with FAST_CORE False (LP + Qhull per piece) then True (cut_convex); time budget off.
"""

import cProfile
import pstats
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.spatial import cKDTree

import rock_blocks as rb
from tests.test_ouray_blocks import DATA, NAMES, ouray_ground
from tests.test_rock_blocks import same_blocks
from kinematics_cc import disc_from_cloud
from tests.synthetic import FakeCloud


def run(win, P, tree, disc, H):
    entry = dict(window=0)
    t = time.perf_counter()
    blocks = rb._window_blocks(win, P, tree, "plane", H, disc, rb.MAX_PLANES, rb.MAX_PIECES, rb.F_MIN, rb.MAX_MESH_POINTS,
                               entry, None)
    return blocks, entry, time.perf_counter() - t


def main(n=6, crop=10.0, profile=0):
    a = np.loadtxt(DATA)
    disc, _ = disc_from_cloud(FakeCloud(a[:, :3], dict(zip(NAMES, a[:, 3:9].T))))
    P = ouray_ground(a, crop)
    del a
    W, H = (x / 2 for x in rb.default_sizes())
    all_wins = []
    for side in (W, W / 2):  # pass-0 windows, then their split size; keep the ones under the plane cap
        for win in rb.make_windows(P, side):
            dom = rb.convex_from_halfspaces(*rb.domain_halfspaces(win, rb.best_fit_plane(P[win["idx"]]), H * side / W))
            if dom is not None and len(rb.planes_cutting(dom, disc)) <= rb.MAX_PLANES:
                all_wins.append((win, H * side / W))
    wins = all_wins[::max(1, len(all_wins) // n)][:n]
    tree = cKDTree(P)
    print(f"{len(P)} ground points, {len(wins)} of {len(all_wins)} windows under the plane cap (sides {W}, {W / 2} m)")
    print("| window | points | planes | pieces | blocks | old s | new s | speed-up | equal |")
    print("|---|---|---|---|---|---|---|---|---|")
    tot = [0.0, 0.0]
    for i, (win, Hw) in enumerate(wins):
        out = []
        for fast in (False, True):
            rb.FAST_CORE = fast
            if profile and fast:
                pr = cProfile.Profile()
                pr.enable()
            out.append(run(win, P, tree, disc, Hw))
            if profile and fast:
                pr.disable()
                pstats.Stats(pr).sort_stats("cumulative").print_stats(12)
        (b0, e0, t0), (b1, e1, t1) = out
        tot[0] += t0
        tot[1] += t1
        eq = same_blocks(b0, b1, disc) if b0 is not None and b1 is not None else (b0 is None and b1 is None)
        print(f"| {i} ({2 * win['half']:g} m) | {len(win['idx'])} | {e1.get('n_planes', e1.get('over_cap'))} | {e1.get('n_pieces')} | "
              f"{len(b1 or ())} | {t0:.2f} | {t1:.2f} | {t0 / t1:.1f} | {eq} |")
    print(f"| total | | | | | {tot[0]:.1f} | {tot[1]:.1f} | {tot[0] / tot[1]:.1f} | |")


if __name__ == "__main__":
    main(*(f(x) for f, x in zip((int, float, int), sys.argv[1:])))
