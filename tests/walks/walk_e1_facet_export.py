"""E1 walk: Tools > Export Facets on a synthetic slope, in the real DSEPy window inside CloudCompare.

    .venv/Scripts/python tests/walks/walk_e1_facet_export.py [shots-name]

1. writes a small planar_slope cloud (tests/synthetic.py, save_xyz) and opens CloudCompare on it;
2. in the Python REPL runs a driver that starts DSEPy and, once its window is up, presses the Step 1-3
   buttons (Tk `invoke`, same as a click): poles, density, classify DS, cluster analysis;
3. opens Tools > Export Facets (DXF + CSV)... with the real menu, presses Enter (Export), then the done
   message's OK; checks the CSV. Screenshots: %LOCALAPPDATA%/claude-dsepy-chain/shots/<name, default s09>/.
"""
import csv
import json
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cc_bench  # noqa: E402
from cc_bench import BENCH_DIR, REPO  # noqa: E402
from pywinauto import Desktop, keyboard  # noqa: E402
import cc_walk  # noqa: E402
from synthetic import planar_slope, save_xyz  # noqa: E402

DRIVER = r'''
import json, logging, os, traceback, pycc
logging.getLogger().addHandler(logging.FileHandler(STATUS + ".pylog"))  # DSEPy warnings (s78), handlers kept
__file__ = MAIN
_src = open(MAIN, encoding="utf-8").read().rstrip()
assert _src.endswith("root.mainloop()")
exec(compile(_src[:-len("root.mainloop()")], MAIN, "exec"), globals())

def _walk_find_cloud(obj):
    if isinstance(obj, pycc.ccPointCloud):
        return obj
    for i in range(obj.getChildrenNumber()):
        found = _walk_find_cloud(obj.getChild(i))
        if found is not None:
            return found
    return None

def _walk_steps():
    status = {}
    try:
        if app._active_cloud is None:
            app._active_cloud = _walk_find_cloud(pycc.GetInstance().dbRootObject())
        status["cloud"] = app._active_cloud.getName() if app._active_cloud is not None else None
        app.check_cloud_and_update_workflow()
        for name in ("btn_poles", "btn_density", "btn_classify_js", "btn_clusterize"):
            getattr(app, name).invoke()
            root.update()
            status[name] = "done"
        app.check_cloud_and_update_workflow()
        app.facet_export_dir = OUT
        status["clusters"] = {str(k): len(v) for k, v in (app.cluster_planes_results or {}).items()}
        status["menu_state"] = str(app.tools_menu.entrycget(5, "state"))  # U28: next to Persistence
    except Exception:
        status["error"] = traceback.format_exc()
    with open(STATUS, "w") as f:
        json.dump(status, f)

def _walk_widgets(title):
    tops, todo = [], [root]
    while todo:
        w = todo.pop(0)
        todo.extend(w.winfo_children())
        if isinstance(w, (tk.Tk, tk.Toplevel)) and w.title() == title:
            tops.append(w)
    out, todo = [], list(tops)
    while todo:
        w = todo.pop(0)
        out.append(w)
        todo.extend(w.winfo_children())
    return out

def _walk_do(f):
    if f[0] == "MENU":
        i = app.tools_menu.index(f[1])
        app.tools_menu.invoke(i)
    elif f[0] == "BTN":
        w = next(w for w in _walk_widgets(f[1]) if "text" in w.keys() and str(w.cget("text")) == f[2]
                 and hasattr(w, "invoke"))
        w.invoke()
    elif f[0] == "ENTRY":  # the entry right of the label f[2] in the same grid row (index: f[2] is a number)
        ws = _walk_widgets(f[1])
        if f[2].lstrip("-").isdigit():
            e = [w for w in ws if w.winfo_class() in ("Entry", "TEntry")][int(f[2])]
        else:
            lab = next(w for w in ws if w.winfo_class() in ("Label", "TLabel") and str(w.cget("text")) == f[2])
            g = lab.grid_info()
            e = lab.master.grid_slaves(row=int(g["row"]), column=int(g["column"]) + 1)[0]
        e.delete(0, "end")
        e.insert(0, f[3])
        e.focus_set()
        e.event_generate("<Return>")
    elif f[0] == "BLOCK":  # 1d-b: Block window of the first Kinematics row (as a double-click on it)
        import gui_block
        gui_block.open_window(app, int(app.kinematics_result["rows"][0]["id"]))
    elif f[0] == "DUMP":  # pickle the stored results (E3-E7) to f[1] for checks outside CloudCompare (s79)
        import pickle
        keep = {}
        for k in ("kinematics_result", "stability_result", "support_result", "rockfall_result"):
            try:
                keep[k] = pickle.loads(pickle.dumps(getattr(app, k, None)))
            except Exception as exc:
                keep[k] = "not picklable: %r" % exc
        with open(f[1], "wb") as fh:
            pickle.dump(keep, fh)

def _walk_poll():  # cc_walk.tk_command: MENU / BTN / ENTRY lines from the walk
    root.after(500, _walk_poll)
    cmd = os.path.join(os.path.dirname(STATUS), "walk_cmd.txt")
    if os.path.exists(cmd):
        f = open(cmd, encoding="utf-8").read().strip().split("\t")
        os.remove(cmd)
        try:
            with open(STATUS + ".log", "a") as log:
                log.write(f"{f}\n")
            _walk_do(f)
        except Exception:
            with open(STATUS + ".err", "a") as log:
                log.write(f"{f}\n" + traceback.format_exc())

root.after(3000, _walk_steps)
root.after(3500, _walk_poll)
root.mainloop()
'''


def lighter_run_floor():
    """CLAUDE.md RAM floor; after the 45-min wait, a lighter run (this small cloud) if >= 2 GB are free."""
    try:
        cc_bench.wait_ram_floor(commit_gb=cc_bench.WALK_COMMIT_GB)
    except RuntimeError as exc:
        avail, commit = cc_bench.free_memory_gb()
        if avail < cc_bench.MIN_AVAIL_GB:
            raise
        print(f"lighter run (small cloud, one CloudCompare): {exc}")
    cc_bench.wait_ram_floor = lambda *a, **k: None  # checked above; start_cc must not wait again


def start_clustered(name, cloud=None, steps_timeout=600, need_input=True):
    """Shared by the walks: synthetic slope (or the given .xyz cloud), RAM floor, CloudCompare, DSEPy Steps 1-3
    (driver above). Returns (walk, dse window, output folder); the caller must walk.close() (kills our PID)."""
    shots = BENCH_DIR / "shots" / name
    shots.mkdir(parents=True, exist_ok=True)
    out, status_path = shots / "facets_out", shots / "walk_status.json"
    out.mkdir(exist_ok=True)
    status_path.unlink(missing_ok=True)
    if cloud is None:
        cloud = shots / "walk_slope.xyz"
        xyz, nrm, _ = planar_slope(n_planes=2, pts_per_patch=150, normal_noise_deg=2.0)
        save_xyz(cloud, xyz, nrm)
    driver = shots / "walk_driver.py"
    driver.write_text(f"MAIN = r'{REPO / 'main_gui.py'}'\nOUT = r'{out}'\nSTATUS = r'{status_path}'\n" + DRIVER,
                      encoding="utf-8")
    lighter_run_floor()
    walk = cc_walk.CCWalk(name, cloud, need_input=need_input)  # raises before starting CloudCompare if the desktop is busy
    try:
        time.sleep(3)
        ascii_dlg = Desktop(backend="uia").window(title_re=r".*(ASCII|Ascii).*")
        if ascii_dlg.exists(timeout=10):  # CloudCompare's ASCII import dialog for the .xyz columns
            print("ASCII dialog:", walk.shot(ascii_dlg, "ascii_import"))
            ascii_dlg.child_window(title="Apply", control_type="Button").invoke()
        print("CC main:", walk.shot(walk.main, "cloudcompare"))
        walk.repl_exec(f'exec(open(r"{driver}", encoding="utf-8").read())')
        dse = cc_walk.wait_window(cc_walk.DSE_TITLE, timeout=120)
        deadline = time.monotonic() + steps_timeout
        while not status_path.exists() and time.monotonic() < deadline:
            time.sleep(2)
        status = json.loads(status_path.read_text())
        print("driver:", status)
        print("DSEPy after steps:", walk.shot(dse, "dsepy_clustered"))
        assert "error" not in status and status.get("clusters"), status
    except Exception:
        print("FAIL, last state:", walk.shot(walk.main, "fail_state"))
        walk.close()
        raise
    return walk, dse, out


def main(name="s09"):
    walk, dse, out = start_clustered(name)
    try:
        dse.set_focus()
        cc_walk.tools_menu(walk, "Export Facets (DXF + CSV)...")  # the real Tk (native Win32) menu
        dlg = cc_walk.wait_window(r"Export Facets", timeout=30)
        print("dialog:", walk.shot(dlg, "export_dialog"))
        keyboard.send_keys("{ENTER}")  # Export button has the focus; Enter runs it
        time.sleep(3)  # the dialog closes, then the done message (same title) opens
        done = cc_walk.wait_window(r"^Export Facets$", timeout=120)
        print("done message:", walk.shot(done, "export_done"))
        keyboard.send_keys("{ENTER}")
        with open(out / "facets.csv", newline="") as f:
            rows = list(csv.DictReader(f))
        missing = [r["file"] for r in rows if not (out / r["file"]).exists()]
        assert rows and not missing, (len(rows), missing)
        print(f"PASS: {len(rows)} facet rows, every DXF present, CSV {out / 'facets.csv'}")
        return 0
    except Exception:
        traceback.print_exc()
        print("FAIL, last state:", walk.shot(walk.main, "fail_state"))
        return 1
    finally:
        walk.close()


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
