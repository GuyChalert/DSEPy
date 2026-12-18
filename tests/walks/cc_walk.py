"""Agent-walk helper (dev .venv only: pywinauto, see requirements-dev.txt; never shipped).

Starts CloudCompare (GUI) on a cloud, opens the Python plugin REPL, runs DSEPy's main_gui.py in it
(the README launch way: exec in the Python console), takes cropped 1x screenshots, kills our PID.
"""
import ctypes
import os
import subprocess
import sys
import time
from pathlib import Path

import win32clipboard  # pywin32, installed with pywinauto
from pywinauto import Desktop, keyboard

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cc_bench import BENCH_DIR, REPO, WALK_COMMIT_GB, start_cc, stop_cc  # noqa: E402

DSE_TITLE = r"DSE - Discontinuity Set Extractor.*"  # main_gui.py root.title


def wait_window(title_re, timeout=60):
    """Top-level window (any process) whose title matches, once visible."""
    w = Desktop(backend="uia").window(title_re=title_re)
    w.wait("visible", timeout=timeout)
    return w


class CCWalk:
    def __init__(self, name, cloud):
        self.shots = BENCH_DIR / "shots" / name
        self.shots.mkdir(parents=True, exist_ok=True)
        # Never send clicks / Ctrl+V / Enter while a screensaver or lock screen has the input.
        sid = ctypes.c_ulong()
        ctypes.windll.kernel32.ProcessIdToSessionId(os.getpid(), ctypes.byref(sid))  # our session only
        tasks = subprocess.run(["tasklist", "/FO", "CSV", "/NH", "/FI", f"SESSION eq {sid.value}"],
                               capture_output=True, text=True).stdout.lower()
        if ".scr\"" in tasks or "logonui.exe" in tasks:
            raise RuntimeError("not run: desktop busy (screensaver or lock screen active)")
        self.proc = start_cc([cloud], commit_gb=WALK_COMMIT_GB)  # a bare file argument opens the GUI with the cloud loaded
        try:
            self.main = wait_window(r"CloudCompare v.*", timeout=90)
        except Exception:  # callers only close() a built walk: kill our PID here or it is left running
            stop_cc(self.proc)
            raise
        self._accept_import_dialog()
        self.n = 0

    def _accept_import_dialog(self, timeout=15):
        """CloudCompare asks how to map PLY / ASCII columns on open ("Ply File Open" / "Open Ascii File"):
        press its "Apply" (default mapping, x y z + normals); no dialog within timeout is fine."""
        dlg = self.main.child_window(title_re=r"(Ply File Open|Open Ascii File).*", control_type="Window")
        try:
            dlg.wait("visible", timeout=timeout)
        except Exception:
            return
        dlg.child_window(title="Apply", control_type="Button").click_input()
        time.sleep(1)

    def shot(self, win, label):
        """Cropped 1x screenshot of one window; returns its path."""
        self.n += 1
        path = self.shots / f"{self.n:02d}_{label}.png"
        win.set_focus()
        time.sleep(0.5)
        win.capture_as_image().save(path)
        return path

    def repl_exec(self, code):
        """Open Python plugin > Show REPL and run one line of code in it (pasted, then Enter)."""
        for attempt in range(3):  # a click right after the import dialog closes can be lost (s78)
            self.main.child_window(title="Show REPL", found_index=0).click_input()
            try:
                repl = wait_window(r".*Python REPL.*", timeout=20)
                break
            except Exception:
                if attempt == 2:
                    raise
        repl.set_focus()
        r = repl.rectangle()  # click into the input box (bottom ~quarter): focus alone leaves Ctrl+V nowhere (s78)
        repl.click_input(coords=(r.width() // 2, int(r.height() * 0.85)))
        win32clipboard.OpenClipboard()
        win32clipboard.EmptyClipboard()
        win32clipboard.SetClipboardText(code, win32clipboard.CF_UNICODETEXT)
        win32clipboard.CloseClipboard()
        keyboard.send_keys("^v{ENTER}")
        return repl

    def open_dsepy(self, main_gui=REPO / "main_gui.py", timeout=120):
        # __file__ lets main_gui._resolve_plugins_dir find this checkout first.
        self.repl_exec(f'__file__ = r"{main_gui}"; exec(open(__file__, encoding="utf-8").read())')
        return wait_window(DSE_TITLE, timeout=timeout)

    def close(self):
        stop_cc(self.proc)
