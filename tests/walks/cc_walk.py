"""Agent-walk helper (dev .venv only: pywinauto, see requirements-dev.txt; never shipped).

Starts CloudCompare (GUI) on a cloud, opens the Python plugin REPL, runs DSEPy's main_gui.py in it
(the README launch way: exec in the Python console), takes cropped 1x screenshots, kills our PID.
"""
import ctypes
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import win32api  # pywin32, installed with pywinauto
import win32clipboard
import win32con
from pywinauto import Desktop, keyboard

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cc_bench import BENCH_DIR, REPO, WALK_COMMIT_GB, start_cc, stop_cc  # noqa: E402

DSE_TITLE = r"DSE - Discontinuity Set Extractor.*"  # main_gui.py root.title


def wait_window(title_re, timeout=60):
    """Top-level window (any process) whose title matches, once visible. Several matches (Tk keeps a hidden or
    small twin of DSEPy's root, s78): the largest visible one, pinned by its handle."""
    deadline = time.monotonic() + timeout
    while True:
        found = Desktop(backend="uia").windows(title_re=title_re, visible_only=True)
        if not found:  # owned (transient) windows sit under their owner in UIA, e.g. DSE > Kinematics > stereogram (s78)
            pat = re.compile(title_re)
            found = [c for top in Desktop(backend="uia").windows(visible_only=True)
                     for c in top.descendants(control_type="Window") if c.is_visible() and pat.match(c.window_text())]
        if found:
            best = max(found, key=lambda w: w.rectangle().width() * w.rectangle().height())
            return Desktop(backend="uia").window(handle=best.handle)
        if time.monotonic() >= deadline:
            raise TimeoutError(f"no visible window matching {title_re!r} after {timeout} s")
        time.sleep(0.5)


def tk_command(walk, *fields, timeout=30):
    """One command line for the walk driver (walk_e1_facet_export.DRIVER polls walk_cmd.txt in Tk's loop); waits
    until the driver has taken it. Tk widgets show no names to UI Automation and Tk menu items with icons are
    owner-drawn (s78), so walks press them through Tk; the mouse path is in the user's W-release walk."""
    cmd = walk.shots / "walk_cmd.txt"
    deadline = time.monotonic() + timeout
    while cmd.exists():  # the previous command not yet taken
        if time.monotonic() >= deadline:
            raise TimeoutError(f"walk driver did not take {cmd.read_text(encoding='utf-8')!r}")
        time.sleep(0.2)
    cmd.write_text("\t".join(fields), encoding="utf-8")
    while cmd.exists() and time.monotonic() < deadline:
        time.sleep(0.2)


def tools_menu(walk, label):
    """DSEPy's Tools menu entry `label` (English UI)."""
    tk_command(walk, "MENU", label)


def tk_button(walk, window_title, text):
    """Invoke the Tk button / radio / check button with this text inside the Tk window titled window_title."""
    tk_command(walk, "BTN", window_title, text)


def tk_entry(walk, window_title, index, value):
    """Set an entry field of that Tk window to value, then press Return in it. index: the text of the grid label
    left of the entry, or its number among the window's entries (creation order)."""
    tk_command(walk, "ENTRY", window_title, str(index), value)


class CCWalk:
    def __init__(self, name, cloud, need_input=True):
        """need_input=False: the caller never sends real clicks / keys (UIA patterns, posted keys, Tk commands
        only), so the walk may run on a locked desktop (s79)."""
        self.shots = BENCH_DIR / "shots" / name
        self.shots.mkdir(parents=True, exist_ok=True)
        self.need_input = need_input
        # Never send clicks / Ctrl+V / Enter while a screensaver or lock screen has the input.
        sid = ctypes.c_ulong()
        ctypes.windll.kernel32.ProcessIdToSessionId(os.getpid(), ctypes.byref(sid))  # our session only
        tasks = subprocess.run(["tasklist", "/FO", "CSV", "/NH", "/FI", f"SESSION eq {sid.value}"],
                               capture_output=True, text=True).stdout.lower()
        if need_input and (".scr\"" in tasks or "logonui.exe" in tasks):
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
        dlg.child_window(title="Apply", control_type="Button").invoke()  # UIA pattern: works on a locked desktop
        time.sleep(1)

    def shot(self, win, label):
        """Cropped 1x screenshot of one window; returns its path."""
        self.n += 1
        path = self.shots / f"{self.n:02d}_{label}.png"
        if not self.need_input:  # locked desktop: no real pixels to capture
            return "no screenshot (need_input=False)"
        win.set_focus()
        time.sleep(0.5)
        win.capture_as_image().save(path)
        return path

    def repl_exec(self, code):
        """Open Python plugin > Show REPL and run one line of code in it (pasted, then Enter). need_input=False:
        UIA invoke + text value + a posted Enter message, no real input (s79)."""
        if not self.need_input:
            self.main.child_window(title="Show REPL", found_index=0).invoke()
            repl = wait_window(r".*Python REPL.*", timeout=20)
            edit = repl.child_window(control_type="Edit", class_name="QPlainTextEdit")
            edit.iface_value.SetValue(">>> " + code)  # the REPL drops the box's first 4 characters (its prompt)
            for _ in range(5):  # an Enter posted before the focus settles is lost: retry until the box is emptied
                edit.set_focus()
                time.sleep(1)
                win32api.PostMessage(repl.handle, win32con.WM_KEYDOWN, win32con.VK_RETURN, 0x1C0001)
                win32api.PostMessage(repl.handle, win32con.WM_KEYUP, win32con.VK_RETURN, 0xC01C0001)
                time.sleep(2)
                if code[:20] not in edit.window_text():
                    return repl
            raise RuntimeError("REPL did not take the line")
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
