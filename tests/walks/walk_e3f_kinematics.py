"""E3f walk: Tools > Kinematics (rock blocks)... in the real DSEPy window (gui_kinematics).

    .venv/Scripts/python tests/walks/walk_e3f_kinematics.py [shots-name]

Steps 1-3 on the synthetic slope as walk_e1 (start_clustered); then the real Tools menu entry, Enter on the
focused Run button with the default parameters (progress dialog), waits for the "Kinematics: ... block(s)" line
in DSE_execution_log.txt, then Space (ignore toggle on the selected first row) and Shift+F10 (the row's
context menu: ignore, phi / c, tension crack), Escape; then (1d-b) the Block window of the first row with its front view. Screenshots: %LOCALAPPDATA%/claude-dsepy-chain/shots/<name, default s45>/.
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


def main(name="s45"):
    start = LOG.stat().st_size if LOG.exists() else 0
    walk, dse, _out = start_clustered(name)
    try:
        dse.set_focus()
        cc_walk.tools_menu(walk, "Kinematics (rock blocks)...")
        kin = cc_walk.wait_window(r"^Kinematics$", timeout=30)
        print("parameters:", walk.shot(kin, "kinematics_window"))
        keyboard.send_keys("{ENTER}")  # Run has the focus
        line, deadline = "", time.monotonic() + 900
        while not line and time.monotonic() < deadline:
            time.sleep(3)
            new = LOG.read_bytes()[start:].decode("utf-8", "replace") if LOG.exists() else ""
            line = next((s for s in new.splitlines() if "Kinematics:" in s or "Kinematics failed" in s), "")
        print("log:", line)
        time.sleep(2)
        kin = cc_walk.wait_window(r"^Kinematics$")
        print("results:", walk.shot(kin, "kinematics_results"))
        assert "block(s)" in line, line
        if " 0 block(s)" not in line:
            keyboard.send_keys("{SPACE}")
            time.sleep(1)
            print("ignored first row:", walk.shot(kin, "kinematics_ignore"))
            keyboard.send_keys("+{F10}")
            time.sleep(1)
            kin.capture_as_image().save(walk.shots / "zz_kinematics_context_menu.png")  # no set_focus: keeps the menu
            print("context menu:", walk.shots / "zz_kinematics_context_menu.png")
            keyboard.send_keys("{ESC}")
            cc_walk.tk_command(walk, "BLOCK")
            print("block window:", walk.shot(cc_walk.wait_window(r"^Block "), "block_window"))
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
