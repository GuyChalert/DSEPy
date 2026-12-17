"""E3g walk: Kinematics window > "Stereogram..." in the real DSEPy window (gui_stereogram, SPEC E3/E4, U112).

    .venv/Scripts/python tests/walks/walk_e3g_stereogram.py [shots-name]

Steps 1-3 on the synthetic slope as walk_e1 (start_clustered); Tools > Kinematics (rock blocks)..., Enter on Run
(default parameters), waits for the "Kinematics: ... block(s)" log line, shoots the block table (translated
mechanism / status words, U110), presses "Stereogram..." and shoots the net (set poles + great circles, slope face,
friction cone, planar / toppling zones at lam 20 / 10, block-face poles by key-block class), types lam 30 + Enter
and shoots again (wider planar zone), Escape; presses "Volume plot..." and shoots the volume histogram
(all mechanisms / sets ticked), Escape.
s63 painting: the first run (Paint in 3D ticked by default) must log "3D: ... group" and the CloudCompare window is
shot (Mechanism field on the cloud + "Kinematics blocks - <cloud>" group); then "Key-block class" colours + Run
again: a second "3D:" line, the DB tree shot must show ONE such group (replaced, not duplicated).
Screenshots: %LOCALAPPDATA%/claude-dsepy-chain/shots/<name, default s63>/.
"""
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pywinauto import Desktop, keyboard  # noqa: E402
import cc_walk  # noqa: E402
from walk_e1_facet_export import start_clustered  # noqa: E402

LOG = cc_walk.REPO / "DSE_execution_log.txt"


def _wait_log(start, count, deadline_s=900):
    """Lines of the execution log after byte start, once count 'Kinematics:' run lines are there (or timeout)."""
    lines, deadline = [], time.monotonic() + deadline_s
    while time.monotonic() < deadline:
        time.sleep(3)
        lines = (LOG.read_bytes()[start:].decode("utf-8", "replace") if LOG.exists() else "").splitlines()
        if sum("Kinematics:" in s or "Kinematics failed" in s for s in lines) >= count:
            break
    return lines


def main(name="s63"):
    start = LOG.stat().st_size if LOG.exists() else 0
    walk, dse, _out = start_clustered(name)
    try:
        dse.set_focus()
        Desktop(backend="win32").window(title_re=cc_walk.DSE_TITLE).menu_select("Tools->Kinematics (rock blocks)...")
        cc_walk.wait_window(r"^Kinematics$", timeout=30)
        keyboard.send_keys("{ENTER}")  # Run has the focus
        lines = _wait_log(start, 1)
        line = next((s for s in lines if "Kinematics:" in s or "Kinematics failed" in s), "")
        print("log:", line)
        assert "block(s)" in line, line
        painted = [s for s in lines if "3D:" in s]
        print("paint log:", painted, [s for s in lines if "dropped" in s])
        assert painted, "no 3D painting line"
        print("3D painting:", walk.shot(walk.main, "e3g_paint_mechanism"))
        time.sleep(2)
        kin = Desktop(backend="uia").window(title="Kinematics", control_type="Window", found_index=0)
        print("block table:", walk.shot(kin, "e3g_block_table"))
        kin.child_window(title="Stereogram...", control_type="Button").click_input()  # Tk: real click
        st = cc_walk.wait_window(r"^Kinematics stereogram$", timeout=30)
        time.sleep(2)
        print("stereogram:", walk.shot(st, "e3g_stereogram"))
        lam = Desktop(backend="uia").window(title="Kinematics stereogram", control_type="Window",
                                            found_index=0).descendants(control_type="Edit")[0]
        lam.click_input()
        keyboard.send_keys("^a30{ENTER}")
        time.sleep(2)
        print("stereogram lam 30:", walk.shot(st, "e3g_stereogram_lam30"))
        keyboard.send_keys("{ESC}")
        time.sleep(1)
        kin.child_window(title="Volume plot...", control_type="Button").click_input()
        vp = cc_walk.wait_window(r"^Block volumes$", timeout=30)
        time.sleep(2)
        print("volume plot:", walk.shot(vp, "e3g_volume_plot"))
        keyboard.send_keys("{ESC}")
        kin.child_window(title="Key-block class", control_type="RadioButton").click_input()
        kin.child_window(title="Run", control_type="Button").click_input()
        lines = _wait_log(start, 2)
        painted = [s for s in lines if "3D:" in s]
        print("second paint log:", painted)
        assert len(painted) == 2, painted
        time.sleep(2)
        print("3D painting by class, DB tree (one group expected):", walk.shot(walk.main, "e3g_paint_class"))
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
