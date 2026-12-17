"""E4c walk: Kinematics window > "Key blocks..." in the real DSEPy window (gui_kinematics, SPEC E4).

    .venv/Scripts/python tests/walks/walk_e4c_key_blocks.py [shots-name]

Steps 1-3 on the synthetic slope as walk_e1 (start_clustered); Tools > Kinematics (rock blocks)..., Enter on Run
(default parameters), waits for the "Kinematics: ... block(s)" log line, shoots the block table (JP code and
key-block class columns), presses "Key blocks..." and shoots the set-level JP table + per-code summary, Escape.
Screenshots: %LOCALAPPDATA%/claude-dsepy-chain/shots/<name, default s54>/.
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


def main(name="s54"):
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
        print("block table:", walk.shot(kin, "e4c_block_table"))
        kin.child_window(title="Key blocks...", control_type="Button").click_input()  # Tk buttons: real click, no UIA Invoke
        kb = cc_walk.wait_window(r"^Key blocks \(block theory\)$", timeout=30)
        time.sleep(1)
        print("key blocks:", walk.shot(kb, "e4c_key_blocks"))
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
