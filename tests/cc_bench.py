"""Shared test-bench helpers for CloudCompare runs (dev .venv only, never shipped).

Used by tests/smoke/run_smoke.py and tests/walks/*.py.
"""
import ctypes
import os
import subprocess
import time
from pathlib import Path

import numpy as np

CC_EXE = Path(os.environ.get("DSEPY_CC_EXE", r"C:\Program Files\CloudCompare\CloudCompare.exe"))
BENCH_DIR = Path(os.environ["LOCALAPPDATA"]) / "claude-dsepy-chain"
REPO = Path(__file__).resolve().parents[1]

# CLAUDE.md "Build habits": start CloudCompare only with >= 2 GB available RAM and >= 8 GB commit headroom.
MIN_AVAIL_GB, MIN_COMMIT_GB = 2.0, 8.0
WALK_COMMIT_GB = 6.0  # tiny smoke / walk clouds: >= 2 GB available AND >= 6 GB headroom (user U26, 2026-12-17)


class _MemStatus(ctypes.Structure):
    _fields_ = [(n, ctypes.c_ulong if n in ("dwLength", "dwMemoryLoad") else ctypes.c_ulonglong)
                for n in ("dwLength", "dwMemoryLoad", "ullTotalPhys", "ullAvailPhys", "ullTotalPageFile",
                          "ullAvailPageFile", "ullTotalVirtual", "ullAvailVirtual", "ullAvailExtendedVirtual")]


def free_memory_gb():
    """(available RAM, commit headroom) in GB, same numbers as the CLAUDE.md PowerShell check."""
    s = _MemStatus()
    s.dwLength = ctypes.sizeof(s)
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s))
    return s.ullAvailPhys / 2**30, s.ullAvailPageFile / 2**30


def wait_ram_floor(max_wait_s=45 * 60, step_s=300, commit_gb=MIN_COMMIT_GB):
    """Block until the RAM floor holds; raise RuntimeError after max_wait_s ("not run: low RAM")."""
    deadline = time.monotonic() + max_wait_s
    while True:
        avail, commit = free_memory_gb()
        if avail >= MIN_AVAIL_GB and commit >= commit_gb:
            return avail, commit
        if time.monotonic() >= deadline:
            raise RuntimeError(f"not run: low RAM ({avail:.1f} GB avail, {commit:.1f} GB headroom)")
        print(f"RAM floor not met ({avail:.1f} / {commit:.1f} GB), re-check in {step_s} s")
        time.sleep(step_s)


def write_plane_ply(path, n=200, seed=0):
    """Tiny ASCII PLY: a noisy plane z = 0.5 x (dip 26.57 deg) with unit normals. Returns the xyz array.
    n, slope 0.5, 10 m extent and 1 cm z noise: own choice (smoke fixture)."""
    rng = np.random.default_rng(seed)
    xy = rng.uniform(0.0, 10.0, (n, 2))
    xyz = np.column_stack([xy, 0.5 * xy[:, 0] + rng.normal(0.0, 0.01, n)])
    nrm = np.tile(np.array([-0.5, 0.0, 1.0]) / np.sqrt(1.25), (n, 1))
    header = ("ply\nformat ascii 1.0\nelement vertex %d\nproperty float x\nproperty float y\nproperty float z\n"
              "property float nx\nproperty float ny\nproperty float nz\nend_header" % n)
    np.savetxt(path, np.hstack([xyz, nrm]), fmt="%.6f", header=header, comments="")
    return xyz


def start_cc(args, env=None, commit_gb=MIN_COMMIT_GB):
    """Start CloudCompare.exe with args after the RAM floor; returns the Popen (kill only this PID)."""
    wait_ram_floor(commit_gb=commit_gb)
    return subprocess.Popen([str(CC_EXE), *map(str, args)], env={**os.environ, **(env or {})})


def stop_cc(proc):
    """Kill the CloudCompare process we started (by its PID), never others."""
    if proc.poll() is None:
        subprocess.run(["taskkill", "/PID", str(proc.pid), "/T", "/F"], capture_output=True)
        proc.wait(timeout=30)
