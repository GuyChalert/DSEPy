"""Headless smoke driver (dev .venv): runs a smoke script inside CloudCompare on a tiny generated cloud.

    .venv/Scripts/python tests/smoke/run_smoke.py [tests/smoke/smoke_load.py] [--timeout 180]

Output goes outside the repo, in %LOCALAPPDATA%/claude-dsepy-chain/smoke/<script name>/.
Exit code 0 only if result.json says ok.
"""
import argparse
import json
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cc_bench import BENCH_DIR, WALK_COMMIT_GB, start_cc, stop_cc, write_plane_ply  # noqa: E402


def run(script, timeout=180):
    script = Path(script).resolve()
    out = BENCH_DIR / "smoke" / script.stem
    shutil.rmtree(out, ignore_errors=True)
    out.mkdir(parents=True)
    cloud = out / "input.ply"
    xyz = write_plane_ply(cloud)
    proc = start_cc(["-SILENT", "-AUTO_SAVE", "OFF", "-O", cloud, "-PYTHON_SCRIPT", script],
                    env={"DSEPY_SMOKE_OUT": str(out), "DSEPY_SMOKE_IN": str(cloud)}, commit_gb=WALK_COMMIT_GB)
    try:
        proc.wait(timeout=timeout)
    except Exception:
        print(f"timeout after {timeout} s")
    finally:
        stop_cc(proc)
    res_path = out / "result.json"
    res = json.loads(res_path.read_text()) if res_path.exists() else {"ok": False, "error": "no result.json"}
    if res.get("ok"):
        assert res["n_points"] == len(xyz), res
        assert abs(res["mean_z"] - xyz[:, 2].mean()) < 1e-4, res  # PLY floats, 6 decimals
    print(json.dumps(res, indent=1))
    print("output:", out)
    return res.get("ok", False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("script", nargs="?", default=Path(__file__).with_name("smoke_load.py"))
    ap.add_argument("--timeout", type=int, default=180)
    a = ap.parse_args()
    sys.exit(0 if run(a.script, a.timeout) else 1)
