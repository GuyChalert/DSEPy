"""E6d walk: Tools > Rockfall (trajectories)... in the real DSEPy window (gui_rockfall).

    .venv/Scripts/python tests/walks/walk_e6d_rockfall.py [shots-name]

Steps 1-3 on the synthetic slope as walk_e1 (start_clustered); then the real Tools menu entry, a user source
typed through Tk (cc_walk.tk_entry / tk_button: Tk widgets have no UIA names) at the highest point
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
        cc_walk.tools_menu(walk, "Rockfall (trajectories)...")
        rf = cc_walk.wait_window(r"^Rockfall$", timeout=30)
        print("parameters:", walk.shot(rf, "rockfall_window"))
        cc_walk.tk_entry(walk, "Rockfall", "Point x y z", "{:.3f} {:.3f} {:.3f}".format(*top))
        cc_walk.tk_button(walk, "Rockfall", "Add source")  # Volume: 1 m3 default
        time.sleep(1)
        print("source added:", walk.shot(rf, "rockfall_source"))
        cc_walk.tk_button(walk, "Rockfall", "Run")
        line, deadline = "", time.monotonic() + 900
        while not line and time.monotonic() < deadline:
            time.sleep(3)
            new = LOG.read_bytes()[start:].decode("utf-8", "replace") if LOG.exists() else ""
            line = next((s for s in new.splitlines() if "Rockfall:" in s or "Rockfall failed" in s), "")
        print("log:", line)
        time.sleep(2)
        rf = cc_walk.wait_window(r"^Rockfall$")
        print("results:", walk.shot(rf, "rockfall_results"))
        print("CloudCompare:", walk.shot(walk.main, "rockfall_db_tree"))
        assert "run(s) of 1 source(s)" in line, line
        # s91 (1i): Rockyfor3D table + law, Classes dialog screenshot, second run logs the ground class areas
        for text in ("Rockyfor3D soil types", "ground roughness (Rockyfor3D)", "Rockyfor3D"):
            cc_walk.tk_button(walk, "Rockfall", text)
        cc_walk.tk_button(walk, "Rockfall", "Classes...")
        time.sleep(2)
        print("classes:", walk.shot(cc_walk.wait_window(r"^Classes\.\.\.$"), "rockfall_classes_1i"))
        cc_walk.tk_button(walk, "Classes...", "Close")
        start = LOG.stat().st_size if LOG.exists() else 0
        cc_walk.tk_button(walk, "Rockfall", "Run")
        line, deadline = "", time.monotonic() + 900
        while not line and time.monotonic() < deadline:
            time.sleep(3)
            new = LOG.read_bytes()[start:].decode("utf-8", "replace") if LOG.exists() else ""
            line = next((s for s in new.splitlines() if "Rockfall:" in s or "Rockfall failed" in s), "")
        print("log 1i:", line, "| classes:", [s for s in new.splitlines() if "Ground class" in s][:3])
        print("results 1i:", walk.shot(cc_walk.wait_window(r"^Rockfall$"), "rockfall_results_1i"))
        assert "run(s) of 1 source(s)" in line and "Ground class 5" in new, line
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
