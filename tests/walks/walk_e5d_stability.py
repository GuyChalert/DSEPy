"""E5d walk: Tools > Stability (limit equilibrium)... in the real DSEPy window (gui_stability).

    .venv/Scripts/python tests/walks/walk_e5d_stability.py [shots-name]

Steps 1-3 on the synthetic slope as walk_e1 (start_clustered); Tools > Kinematics, Enter on Run (default
parameters), waits for the "Kinematics: ... block(s)" log line; then Tools > Stability, Space on the focused
Compute FS button (default loads: gamma 27, dry, no seismic, target 1.5), waits for the "Stability:" log line.
Screenshots (window, results, CloudCompare with the "E5 FS" field): %LOCALAPPDATA%/claude-dsepy-chain/shots/<name, default s67>/.
CSV / DXF export opens a folder dialog: human step in W-release.
"""
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pywinauto import Desktop, keyboard  # noqa: E402
import cc_walk  # noqa: E402
from walk_e1_facet_export import start_clustered  # noqa: E402

LOG = cc_walk.REPO / "DSE_execution_log.txt"  # main_gui: plugins_dir = folder of main_gui.py (__file__)


def wait_log(start, words, timeout=900):
    line, deadline = "", time.monotonic() + timeout
    while not line and time.monotonic() < deadline:
        time.sleep(3)
        new = LOG.read_bytes()[start:].decode("utf-8", "replace") if LOG.exists() else ""
        line = next((s for s in new.splitlines() if any(w in s for w in words)), "")
    return line


def main(name="s67"):
    start = LOG.stat().st_size if LOG.exists() else 0
    walk, dse, _out = start_clustered(name)
    try:
        dse.set_focus()
        menu = Desktop(backend="win32").window(title_re=cc_walk.DSE_TITLE)
        menu.menu_select("Tools->Kinematics (rock blocks)...")
        kin = cc_walk.wait_window(r"^Kinematics$", timeout=30)
        keyboard.send_keys("{ENTER}")  # Run has the focus
        line = wait_log(start, ("Kinematics:", "Kinematics failed"))
        print("kinematics log:", line)
        assert "block(s)" in line, line
        time.sleep(2)
        print("kinematics:", walk.shot(Desktop(backend="uia").window(title="Kinematics", control_type="Window",
                                                                     found_index=0), "kinematics_results"))
        start = LOG.stat().st_size
        dse.set_focus()
        menu.menu_select("Tools->Stability (limit equilibrium)...")
        st = cc_walk.wait_window(r"^Stability$", timeout=30)
        print("window:", walk.shot(st, "stability_window"))
        keyboard.send_keys(" ")  # Compute FS has the focus
        line = wait_log(start, ("Stability:", "Stability failed"), timeout=300)
        print("stability log:", line)
        time.sleep(2)
        st = Desktop(backend="uia").window(title="Stability", control_type="Window", found_index=0)
        print("results:", walk.shot(st, "stability_results"))
        print("CloudCompare:", walk.shot(walk.main, "stability_fs_field"))
        assert "block(s):" in line, line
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
