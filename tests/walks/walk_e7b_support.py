"""E7b walk: Tools > Support (rock bolts)... in the real DSEPy window (gui_support).

    .venv/Scripts/python tests/walks/walk_e7b_support.py [shots-name]

Steps 1-3 on the synthetic slope as walk_e1 (start_clustered); Tools > Kinematics, Enter on Run, then the
Stability section's Compute FS (as walk_e5d); then Tools > Support, Enter on Design (default settings, shipped +
user catalogue), waits for the "Support:" log line. PASS needs at least one block with bolts.
Screenshots (Support window with catalogue and results, CloudCompare with the "Support - <cloud>" group):
%LOCALAPPDATA%/claude-dsepy-chain/shots/<name, default s72>/.
Price entry, quote request window and CSV / DXF export (file dialogs): human steps in W-release.
"""
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pywinauto import Desktop, keyboard  # noqa: E402
import cc_walk  # noqa: E402
from walk_e1_facet_export import start_clustered  # noqa: E402
from walk_e5d_stability import LOG, wait_log  # noqa: E402


def main(name="s72"):
    start = LOG.stat().st_size if LOG.exists() else 0
    walk, dse, _out = start_clustered(name)
    try:
        dse.set_focus()
        menu = Desktop(backend="win32").window(title_re=cc_walk.DSE_TITLE)
        menu.menu_select("Tools->Kinematics (rock blocks)...")
        cc_walk.wait_window(r"^Kinematics$", timeout=30)
        keyboard.send_keys("{ENTER}")  # Run has the focus
        line = wait_log(start, ("Kinematics:", "Kinematics failed"))
        assert "block(s)" in line, line
        time.sleep(2)
        start = LOG.stat().st_size
        kin = Desktop(backend="uia").window(title="Kinematics", control_type="Window", found_index=0)
        kin.child_window(title="Compute FS", control_type="Button").invoke()
        line = wait_log(start, ("Stability:", "Stability failed"), timeout=300)
        print("stability log:", line)
        assert "block(s):" in line, line
        start = LOG.stat().st_size
        dse.set_focus()
        menu.menu_select("Tools->Support (rock bolts)...")
        sup = cc_walk.wait_window(r"^Support$", timeout=30)
        print("support window:", walk.shot(sup, "support_window"))
        keyboard.send_keys("{ENTER}")  # Design has the focus
        line = wait_log(start, ("Support:", "Support failed"), timeout=600)
        print("support log:", line)
        time.sleep(2)
        sup = Desktop(backend="uia").window(title="Support", control_type="Window", found_index=0)
        print("results:", walk.shot(sup, "support_results"))
        print("CloudCompare:", walk.shot(walk.main, "support_bolts_db_tree"))
        assert "with bolts" in line and " 0 with bolts" not in line, line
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
