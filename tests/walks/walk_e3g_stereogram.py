"""E3g walk: Kinematics window > "Stereogram..." in the real DSEPy window (gui_stereogram, SPEC E3/E4, U112).

    .venv/Scripts/python tests/walks/walk_e3g_stereogram.py [shots-name]

Steps 1-3 on the synthetic slope as walk_e1 (start_clustered); Tools > Kinematics (rock blocks)..., Enter on Run
(default parameters), waits for the "Kinematics: ... block(s)" log line, shoots the block table (translated
mechanism / status words, U110), presses "Stereogram..." and shoots the net (set poles + great circles, slope face,
friction cone, planar / toppling zones at lam 20 / 10, block-face poles by key-block class), types lam 30 + Enter
and shoots again (wider planar zone), Escape; presses "Volume plot..." and shoots the volume histogram
(all mechanisms / sets ticked), Escape.
Screenshots: %LOCALAPPDATA%/claude-dsepy-chain/shots/<name, default s61>/.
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


def main(name="s61"):
    start = LOG.stat().st_size if LOG.exists() else 0
    walk, dse, _out = start_clustered(name)
    try:
        dse.set_focus()
        Desktop(backend="win32").window(title_re=cc_walk.DSE_TITLE).menu_select("Tools->Kinematics (rock blocks)...")
        cc_walk.wait_window(r"^Kinematics$", timeout=30)
        keyboard.send_keys("{ENTER}")  # Run has the focus
        line, deadline = "", time.monotonic() + 900
        while not line and time.monotonic() < deadline:
            time.sleep(3)
            new = LOG.read_bytes()[start:].decode("utf-8", "replace") if LOG.exists() else ""
            line = next((s for s in new.splitlines() if "Kinematics:" in s or "Kinematics failed" in s), "")
        print("log:", line)
        assert "block(s)" in line, line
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
