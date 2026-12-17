"""E6d walk: Tools > Rockfall (trajectories)... in the real DSEPy window (gui_rockfall).

    .venv/Scripts/python tests/walks/walk_e6d_rockfall.py [shots-name]

Steps 1-3 on the synthetic slope as walk_e1 (start_clustered); then the real Tools menu entry, a user source
typed by keyboard (Shift+Tab from the focused Run button: Add source, Volume, Point x y z) at the highest point
of the walk cloud, Space on Add source, Tab + Space on Run (default parameters, 100 runs, progress dialog),
waits for the "Rockfall:" line in DSE_execution_log.txt. Screenshots: %LOCALAPPDATA%/claude-dsepy-chain/shots/<name, default s58>/.
"""
import sys
import time
import traceback
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pywinauto import Desktop, keyboard  # noqa: E402
import cc_walk  # noqa: E402
from walk_e1_facet_export import start_clustered  # noqa: E402

LOG = cc_walk.REPO / "DSE_execution_log.txt"  # main_gui: plugins_dir = folder of main_gui.py (__file__)


def main(name="s58"):
    start = LOG.stat().st_size if LOG.exists() else 0
    walk, dse, _out = start_clustered(name)
    try:
        xyz = np.loadtxt(walk.shots / "walk_slope.xyz", skiprows=1)[:, :3]
        top = xyz[np.argmax(xyz[:, 2])]
        dse.set_focus()
        Desktop(backend="win32").window(title_re=cc_walk.DSE_TITLE).menu_select("Tools->Rockfall (trajectories)...")
        rf = cc_walk.wait_window(r"^Rockfall$", timeout=30)
        print("parameters:", walk.shot(rf, "rockfall_window"))
        keyboard.send_keys("+{TAB}+{TAB}+{TAB}")  # Run -> Add source -> Volume -> Point
        keyboard.send_keys("{:.3f} {:.3f} {:.3f}".format(*top), with_spaces=True)
        keyboard.send_keys("{TAB}{TAB} ")  # Volume (1 m3 default) -> Add source, Space presses it
        time.sleep(1)
        print("source added:", walk.shot(rf, "rockfall_source"))
        keyboard.send_keys("{TAB} ")  # Run
        line, deadline = "", time.monotonic() + 900
        while not line and time.monotonic() < deadline:
            time.sleep(3)
            new = LOG.read_bytes()[start:].decode("utf-8", "replace") if LOG.exists() else ""
            line = next((s for s in new.splitlines() if "Rockfall:" in s or "Rockfall failed" in s), "")
        print("log:", line)
        time.sleep(2)
        rf = Desktop(backend="uia").window(title="Rockfall", control_type="Window", found_index=0)
        print("results:", walk.shot(rf, "rockfall_results"))
        print("CloudCompare:", walk.shot(walk.main, "rockfall_db_tree"))
        assert "run(s) of 1 source(s)" in line, line
        print(f"PASS: {line}")
        return 0
    except Exception:
        traceback.print_exc()
        print("FAIL, last state:", walk.shot(walk.main, "fail_state"))
        return 1
    finally:
        walk.close()


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
