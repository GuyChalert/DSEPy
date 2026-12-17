"""E2 walk: Tools > Persistence with "Export facets (DXF + CSV)" ticked, in the real DSEPy window.

    .venv/Scripts/python tests/walks/walk_e2_persistence_export.py [shots-name]

Steps 1-3 on the synthetic slope as walk_e1 (start_clustered); then Tools > Persistence... (real menu),
Tab x4 + Space ticks the new checkbox (Tk focus order: family, D tolerance, export results, export facets),
Tab x3 (two facet-mode radios, U35) + Space presses Calculate, Enter in the folder picker accepts the folder (initial dir = OUT, set by the driver);
checks persistence_facets.csv and its DXFs. Screenshots: %LOCALAPPDATA%/claude-dsepy-chain/shots/<name, default s13>/.
"""
import csv
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pywinauto import Desktop, keyboard  # noqa: E402
import cc_walk  # noqa: E402
from walk_e1_facet_export import start_clustered  # noqa: E402


def main(name="s13"):
    walk, dse, out = start_clustered(name)
    try:
        dse.set_focus()
        Desktop(backend="win32").window(title_re=cc_walk.DSE_TITLE).menu_select("Tools->Persistence...")
        dlg = cc_walk.wait_window(r"Persistence.*", timeout=30)
        dlg.set_focus()
        keyboard.send_keys("{TAB 4}{SPACE}")
        print("dialog, facets ticked:", walk.shot(dlg, "persistence_dialog"))
        keyboard.send_keys("{TAB 3}{SPACE}")  # past the two mode radios (U35) to Calculate
        pick = Desktop(backend="win32").window(class_name="#32770")  # Windows folder picker, any UI language
        pick.wait("visible", timeout=120)
        print("folder dialog:", walk.shot(pick, "select_folder"))
        keyboard.send_keys("{ENTER}")  # accepts the initial folder OUT (empty, so Enter selects it)
        csv_path, deadline = out / "persistence_facets.csv", time.monotonic() + 300
        while not csv_path.exists() and time.monotonic() < deadline:
            time.sleep(2)
        time.sleep(2)
        print("DSEPy after export:", walk.shot(dse, "dsepy_after_export"))
        with open(csv_path, newline="") as f:
            rows = list(csv.DictReader(f))
        missing = [r["file"] for r in rows if not (out / r["file"]).exists()]
        assert rows and not missing and all(r["facet"].startswith("P_") for r in rows), (len(rows), missing)
        print(f"PASS: {len(rows)} persistence facet rows, every DXF present, CSV {csv_path}")
        return 0
    except Exception:
        traceback.print_exc()
        print("FAIL, last state:", walk.shot(walk.main, "fail_state"))
        return 1
    finally:
        walk.close()


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
