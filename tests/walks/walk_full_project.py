"""Full-project walk on a REAL cloud: every DSEPy step in one CloudCompare session, in the real DSEPy window.

    .venv/Scripts/python tests/walks/walk_full_project.py CLOUD.xyz [shots-name] [actual|seen] [cov=NN] [bond_force]

actual: Kinematics with actual persistence (facet extent); seen: only the scanned patches (U200); cov=NN: joint
coverage to cut in % (default 95; the entry's Return starts the run); bond_force: Support's bond length for the
required force.

CLOUD: '//X Y Z Nx Ny Nz' ASCII in local coordinates (CloudCompare's big-coordinate shift dialog is not handled),
e.g. the 20 m Perozzo (2024, CC BY 4.0) crop of FINDINGS §43. Steps 1-3 with default parameters, Export Facets,
Kinematics (Run), Key blocks, Compute FS, Support (Design), Rockfall (1 source at the highest point), Technical
report (HTML). Each step's log line is printed. No real clicks or keys (UIA patterns, posted keys, Tk commands),
so it also runs on a locked desktop (s79): no screenshots then. Output: %LOCALAPPDATA%/claude-dsepy-chain/shots/<name>/.
"""
import sys
import time
import traceback
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cc_walk  # noqa: E402
from walk_e1_facet_export import start_clustered  # noqa: E402
from walk_e5d_stability import LOG, wait_log  # noqa: E402


def press(title_re, button_re, timeout=600):
    """Press a button of a native message box (tk messagebox) through UIA (no real input)."""
    deadline = time.monotonic() + timeout
    while True:  # the Tk window of the same title may still be up while the work runs
        try:
            dlg = cc_walk.wait_window(title_re, timeout=5)
            dlg.child_window(title_re=button_re, control_type="Button").invoke()
            return
        except Exception:
            if time.monotonic() >= deadline:
                raise
            time.sleep(2)


def step(walk, title, start, words, timeout=900):
    line = wait_log(start, words, timeout=timeout)
    print(f"{title}: {line or 'NO LOG LINE'}", flush=True)
    return line


def main(cloud, name="full_project", *opts):
    t0 = time.monotonic()
    start = LOG.stat().st_size if LOG.exists() else 0
    walk, dse, out = start_clustered(name, cloud=Path(cloud), steps_timeout=3600, need_input=False)
    print(f"Steps 1-3 done in {time.monotonic() - t0:.0f} s", flush=True)
    ok = {}
    try:
        dse.set_focus()
        cc_walk.tools_menu(walk, "Export Facets (DXF + CSV)...")
        cc_walk.wait_window(r"Export Facets", timeout=30)
        cc_walk.tk_button(walk, "Export Facets", "Export")
        time.sleep(3)
        press(r"^Export Facets.*", r"^OK$")
        ok["facets"] = (out / "facets.csv").exists()

        start = LOG.stat().st_size
        dse.set_focus()
        cc_walk.tools_menu(walk, "Kinematics (rock blocks)...")
        cc_walk.wait_window(r"^Kinematics$", timeout=30)
        if "actual" in opts:
            cc_walk.tk_button(walk, "Kinematics", "Actual (facet extent)")
        if "seen" in opts:
            cc_walk.tk_button(walk, "Kinematics", "As seen (scanned patches only)")
        cov = next((o[4:] for o in opts if o.startswith("cov=")), None)
        if cov:  # Return in a parameter entry runs (gui_kinematics binding)
            cc_walk.tk_entry(walk, "Kinematics", "Joint coverage to cut (%)", cov)
        else:
            cc_walk.tk_button(walk, "Kinematics", "Run")
        line = step(walk, "kinematics", start, ("Kinematics:", "Kinematics failed"), timeout=3600)
        step(walk, "removable", start, ("removable",), timeout=30)
        ok["kinematics"] = "block(s)" in line
        time.sleep(2)
        kin = cc_walk.wait_window(r"^Kinematics$")
        print("block table:", walk.shot(kin, "kinematics_results"))
        if ok["kinematics"] and " 0 block(s)" not in line:
            cc_walk.tk_button(walk, "Kinematics", "Key blocks...")
            kb = cc_walk.wait_window(r"^Key blocks \(block theory\)$", timeout=120)
            time.sleep(1)
            print("key blocks:", walk.shot(kb, "key_blocks"))
            ok["key_blocks"] = True

            start = LOG.stat().st_size
            cc_walk.tk_button(walk, "Kinematics", "Compute FS")
            line = step(walk, "stability", start, ("Stability:", "Stability failed"), timeout=1800)
            ok["stability"] = "block(s):" in line
            time.sleep(2)
            print("stability:", walk.shot(cc_walk.wait_window(r"^Kinematics$"), "stability_results"))

            start = LOG.stat().st_size
            dse.set_focus()
            cc_walk.tools_menu(walk, "Support (rock bolts)...")
            cc_walk.wait_window(r"^Support$", timeout=30)
            if "bond_force" in opts:
                cc_walk.tk_button(walk, "Support", "Bond length for the required force (x bond safety factor), "
                                  "not for the bar's full capacity")
            cc_walk.tk_button(walk, "Support", "Design")
            line = step(walk, "support", start, ("Support:", "Support failed"), timeout=1800)
            ok["support"] = "with bolts" in line
            time.sleep(2)
            print("support:", walk.shot(cc_walk.wait_window(r"^Support$"), "support_results"))

        xyz = np.loadtxt(cloud, skiprows=1, usecols=(0, 1, 2))
        top = xyz[np.argmax(xyz[:, 2])]
        start = LOG.stat().st_size
        dse.set_focus()
        cc_walk.tools_menu(walk, "Rockfall (trajectories)...")
        cc_walk.wait_window(r"^Rockfall$", timeout=30)
        cc_walk.tk_entry(walk, "Rockfall", "Point x y z", "{:.3f} {:.3f} {:.3f}".format(*top))
        cc_walk.tk_button(walk, "Rockfall", "Add source")
        cc_walk.tk_button(walk, "Rockfall", "Run")
        line = step(walk, "rockfall", start, ("Rockfall:", "Rockfall failed"), timeout=1800)
        ok["rockfall"] = "run(s) of" in line and " 0 source(s)" not in line
        time.sleep(2)
        print("rockfall:", walk.shot(cc_walk.wait_window(r"^Rockfall$"), "rockfall_results"))
        print("CloudCompare:", walk.shot(walk.main, "cloudcompare_db_tree"))

        cc_walk.tk_command(walk, "DUMP", str(out / "results.pkl"))  # for the plausibility checks (s79)
        start = LOG.stat().st_size
        dse.set_focus()
        cc_walk.tools_menu(walk, "Technical Report...")
        rep = cc_walk.wait_window(r"^Technical report$", timeout=30)
        cc_walk.tk_entry(walk, "Technical report", "Output folder", str(out))
        print("report dialog:", walk.shot(rep, "report_dialog"))
        cc_walk.tk_button(walk, "Technical report", "Generate report")
        line = step(walk, "report", start, ("Technical report saved",), timeout=300)
        ok["report"] = bool(line)
        time.sleep(1)
        press(r"^Technical report$", r"^(No|Non)$", timeout=60)  # "Open it now?"
    except Exception:
        traceback.print_exc()
        print("FAIL, last state:", walk.shot(walk.main, "fail_state"))
    finally:
        walk.close()
    print(f"total {time.monotonic() - t0:.0f} s; steps:", ok)
    want = ("facets", "kinematics", "key_blocks", "stability", "support", "rockfall", "report")
    print("PASS" if all(ok.get(k) for k in want) else "FAIL")
    return 0 if all(ok.get(k) for k in want) else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
