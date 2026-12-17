"""E0 baseline walk: DSEPy's main window opens inside CloudCompare.

    .venv/Scripts/python tests/walks/walk_e0_baseline.py [shots-name]

Screenshots: %LOCALAPPDATA%/claude-dsepy-chain/shots/<shots-name, default s02>/.
"""
import sys
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cc_bench import BENCH_DIR, write_plane_ply  # noqa: E402
from cc_walk import CCWalk  # noqa: E402


def main(name="s02"):
    cloud = BENCH_DIR / "shots" / name / "walk_input.ply"
    cloud.parent.mkdir(parents=True, exist_ok=True)
    write_plane_ply(cloud)
    walk = CCWalk(name, cloud)  # raises before starting CloudCompare if the desktop is busy
    try:
        print("CC main:", walk.shot(walk.main, "cloudcompare"))
        dse = walk.open_dsepy()
        print("PASS DSEPy window:", walk.shot(dse, "dsepy_main"))
        return 0
    except Exception:
        traceback.print_exc()
        print("FAIL, last state:", walk.shot(walk.main, "fail_state"))
        return 1
    finally:
        walk.close()


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
