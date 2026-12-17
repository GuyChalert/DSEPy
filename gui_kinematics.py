# -*- coding: utf-8 -*-
"""Tools > Kinematics (SPEC E3, dev/DESIGN_E3.md 5 and slice E3f): rock blocks of the selected cloud, their
mechanism (kinematics.analyse_blocks) and factor of safety (limit_equilibrium), in one window with parameters,
a results table, an ignore toggle and a right-click per-set phi / c and tension-crack override.

Pure parts (parse_params, block_fs, compute_rows, table_values) have no Tk / pycc and are unit tested.
Defaults: phi 30 deg, c 0 (U38), unit weight 27 kN/m3 (U44/U63), target FS 1.5 + 'marginal' (U10/U45),
time budget 120 s per window or none (U73), minimum block thickness 0.01 m, infinite persistence only (U76),
ground plane or mesh (U62/U81), tension crack auto or user face (U65), water dry by default (fill 0, U44).
E3g (stereogram, 3D painting, volume plot) is not here.
"""

import logging

import numpy as np
import tkinter as tk
from tkinter import font as tkfont, messagebox, simpledialog, ttk

import kinematics
import limit_equilibrium as le
import rock_blocks

LOG = logging.getLogger(__name__)

DEFAULTS = dict(persistence="infinite", ground="plane", phi="30", c="0", gamma="27", target="1.5", W="",
                H_max="", budget="120", no_budget=False, min_thickness="0.01", fill="0")
ENTRIES = (("phi", "kinematics.phi"), ("c", "kinematics.c"), ("gamma", "kinematics.gamma"),
           ("target", "kinematics.target"), ("W", "kinematics.window"), ("H_max", "kinematics.depth"),
           ("budget", "kinematics.budget"), ("min_thickness", "kinematics.min_thickness"), ("fill", "kinematics.fill"))
COLUMNS = ("ignore", "id", "volume", "mechanism", "fs", "status", "sets", "crack")


def _number(raw, key, lo=None, hi=None, blank=False, strict_lo=False):
    text = str(raw.get(key, "")).strip().replace(",", ".")
    if blank and not text:
        return None
    try:
        v = float(text)
    except ValueError:
        raise ValueError(key) from None
    if not np.isfinite(v) or (lo is not None and (v <= lo if strict_lo else v < lo)) or (hi is not None and v > hi):
        raise ValueError(key)
    return v


def parse_params(raw):
    """Tk variable values (strings / bools, keys of DEFAULTS) -> run parameters; ValueError(key) on a bad field.
    W / H_max empty = find_blocks' automatic sizes (U70); no_budget -> window_budget_s None (U73);
    min_block_thickness 0 = no pre-merge, ignored with actual persistence (U76)."""
    actual = raw.get("persistence") == "actual"
    return dict(actual=actual, mode="mesh" if raw.get("ground") == "mesh" else "plane",
                phi=_number(raw, "phi", 0, 90), c=_number(raw, "c", 0),
                gamma=_number(raw, "gamma", 0, strict_lo=True), target=_number(raw, "target", 1.0),
                W=_number(raw, "W", 0, blank=True, strict_lo=True), H_max=_number(raw, "H_max", 0, blank=True, strict_lo=True),
                window_budget_s=None if raw.get("no_budget") else _number(raw, "budget", 0, strict_lo=True),
                min_block_thickness=0.0 if actual else _number(raw, "min_thickness", 0),
                fill=_number(raw, "fill", 0, 1))


def block_fs(block, row, disc, p, set_props=None, crack="auto"):
    """FS and status of one analysed block (row of analyse_blocks) -> dict(FS, status, crack, error).

    Not removable blocks are not computed (status "stable"); "ambiguous" / "error" -> "unknown". Removable blocks
    the c = 0 mechanism test calls "stable" still get their FS, so 1 <= FS < target shows as "marginal" (U10/U45).
    Sliding: limit_equilibrium.factor_of_safety under loads (weight gamma V + water at fill > 0: Hoek-Bray with
    crack face "auto" / None / label (U64/U65) on 1-2 joint faces, else "hydrostatic", DESIGN_E5 2), strength per face by kinematics.friction (facet > set > global).
    Toppling on a single base: toppling_fs; sliding+toppling: the lower governs (U46). A toppling block
    without a single base (tipping wedge, U53) gets FS NaN = "unknown" (never "stable", as classify U97).
    """
    faces = le.contact_faces(block)
    found = le.find_crack_face(faces) if isinstance(crack, str) and crack == "auto" else crack
    out = dict(FS=np.nan, status="stable", crack=found, error=None)
    if row["mechanism"] in ("ambiguous", "error"):  # first: an "error" row has removable None (analyse_blocks)
        out["status"] = "unknown"
        return out
    if not row.get("removable"):  # tapered / not removable: stable whatever the strength (DESIGN_E3 2.6)
        return out
    try:
        props = {f["label"]: kinematics.friction(f, None, disc, set_props, (p["phi"], p["c"])) for f in faces}
        # DESIGN_E5 2 / 8: Hoek-Bray on planar / two-joint wedges, generic hydrostatic on > 2 joint faces
        method = "hoek_bray" if len([f for f in faces if f["label"] != found]) <= 2 else "hydrostatic"
        water = le.water_forces(block, method, p["fill"], crack=crack) if p["fill"] > 0 else None
        ld = le.loads(block, p["gamma"], water)
        fs = le.factor_of_safety(block, ld["A"], props)
        FS = fs["FS"]
        if row["mechanism"] in ("toppling", "sliding+toppling"):
            if fs["mode"] == "single":
                base = next(f for f in faces if f["label"] == fs["faces"][0])
                ft = le.toppling_fs(block, [ld["W"], ld["U"]], base)["FS"]
                FS = ft if row["mechanism"] == "toppling" else le.governing(FS, ft)[0]
            else:  # shortcut: tipping FS of wedges / held blocks not wired; E5 GUI (DESIGN_E5) adds it
                FS = np.nan
        out.update(FS=float(FS), status=le.classify(FS, p["target"]))
    except Exception as e:  # one bad block must not stop the table (as analyse_blocks)
        LOG.warning("block %s: FS failed: %s", block.get("id"), e)
        out.update(status="unknown", error=str(e))
    return out


def compute_rows(blocks, disc, p, set_props=None, cracks=None):
    """analyse_blocks rows + block_fs per block. set_props {set id: (phi, c)}; cracks {block id: crack}."""
    rows = kinematics.analyse_blocks(blocks, disc, p["gamma"], set_props, (p["phi"], p["c"]))
    by_id = {b["id"]: b for b in blocks}
    for r in rows:
        r.update(block_fs(by_id[r["id"]], r, disc, p, set_props, (cracks or {}).get(r["id"], "auto")))
    return rows


def crack_text(label, disc):
    return "-" if label is None else f"{int(label)} (J{int(disc['set_ids'][label])})"


def table_values(row, ignored, disc):
    """Treeview values in COLUMNS order. FS: 2 decimals, inf as '∞', not computed as '-'."""
    FS = row.get("FS", np.nan)
    fs = "-" if np.isnan(FS) else "∞" if np.isinf(FS) else f"{FS:.2f}"
    return ("☑" if ignored else "☐", row["id"], f"{row['volume']:.4g}", row["mechanism"], fs, row["status"],
            ", ".join(f"J{int(s)}" for s in row["sets"]), crack_text(row.get("crack"), disc))


def previous_run(res, cloud_id):
    """(result to show or None, parameters to prefill) when the window opens on cloud cloud_id: a result of
    another cloud is dropped (logged), its parameters are kept."""
    res = res or {}
    if res and res.get("cloud_id") != cloud_id:
        LOG.info("kinematics: result of another cloud dropped, run again for this cloud")
        return None, res.get("raw", DEFAULTS)
    return res or None, res.get("raw", DEFAULTS)


class _KinematicsMixin:
    def _refresh_menu_language(self):
        super()._refresh_menu_language()  # gui_translations; then our entry (main_gui hook: index 8)
        try:
            self.tools_menu.entryconfig(8, label=self.tr("kinematics.menu"))
        except Exception:
            pass

    def open_kinematics_tool(self):
        cloud = self._analysis_cloud()
        if cloud is None:
            return
        win = tk.Toplevel(self.root)
        win.title(self.tr("kinematics.title"))
        win.transient(self.root)
        self.kinematics_window = win
        self.kinematics_result, prev = previous_run(getattr(self, "kinematics_result", None), cloud.getUniqueID())
        v = {k: (tk.BooleanVar if isinstance(d, bool) else tk.StringVar)(value=prev.get(k, d))
             for k, d in DEFAULTS.items()}

        par = ttk.LabelFrame(win, text=" " + self.tr("kinematics.parameters") + " ")
        par.pack(fill=tk.X, padx=8, pady=6)
        radios = (("persistence", "kinematics.persistence", (("infinite", "kinematics.infinite"), ("actual", "kinematics.actual"))),
                  ("ground", "kinematics.ground", (("plane", "kinematics.ground_plane"), ("mesh", "kinematics.ground_mesh"))))
        for r, (key, label, choices) in enumerate(radios):
            tk.Label(par, text=self.tr(label)).grid(row=r, column=0, sticky="w", padx=6, pady=2)
            for c, (value, text) in enumerate(choices, 1):
                tk.Radiobutton(par, text=self.tr(text), variable=v[key], value=value).grid(row=r, column=c, sticky="w")
        entries = ENTRIES
        for i, (key, label) in enumerate(entries):
            r, c = 2 + i // 2, (i % 2) * 2
            tk.Label(par, text=self.tr(label)).grid(row=r, column=c, sticky="w", padx=6, pady=2)
            tk.Entry(par, textvariable=v[key], width=8).grid(row=r, column=c + 1, sticky="w", padx=4)
        tk.Checkbutton(par, text=self.tr("kinematics.no_budget"), variable=v["no_budget"]
                       ).grid(row=2 + len(entries) // 2, column=2, columnspan=2, sticky="w", padx=6)
        run = lambda *_: self._run_kinematics(cloud, {k: x.get() for k, x in v.items()})
        button = tk.Button(par, text=self.tr("kinematics.run"), bg="#d1e7dd", width=16, command=run)
        for w in par.winfo_children():  # Enter in the parameters runs (as facet export), not in the table
            w.bind("<Return>", run)
        button.focus_set()
        button.grid(row=3 + len(entries) // 2, column=0, columnspan=4, pady=8)

        frame = tk.Frame(win)
        frame.pack(fill=tk.BOTH, expand=True, padx=8, pady=(0, 8))
        tree = ttk.Treeview(frame, columns=COLUMNS, show="headings", height=12)
        em = tkfont.nametofont("TkDefaultFont").measure("0")  # widths in characters (CLAUDE.md: font-relative UI)
        for col, chars in zip(COLUMNS, (7, 6, 10, 16, 7, 9, 12, 12)):
            tree.heading(col, text=self.tr(f"kinematics.col_{col}"))
            tree.column(col, width=chars * em, anchor="center")
        scroll = ttk.Scrollbar(frame, orient="vertical", command=tree.yview)
        tree.configure(yscrollcommand=scroll.set)
        tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        scroll.pack(side=tk.RIGHT, fill=tk.Y)
        self.kinematics_tree = tree
        tree.bind("<Double-1>", lambda e: tree.identify_column(e.x) == "#1" and self._toggle_ignore())
        tree.bind("<space>", lambda _e: self._toggle_ignore())
        tree.bind("<Button-3>", self._kinematics_menu)
        tree.bind("<Shift-F10>", self._kinematics_menu)  # keyboard context menu
        tree.bind("<App>", self._kinematics_menu)
        self._fill_kinematics_table()

    def _run_kinematics(self, cloud, raw):
        import kinematics_cc
        import stereonet
        from gui_progress import DSEProgressDialog
        title = self.tr("kinematics.title")
        try:
            p = parse_params(raw)
        except ValueError as e:
            messagebox.showerror(title, self.tr("kinematics.bad_value", field=self.tr(dict(ENTRIES)[e.args[0]])), parent=self.kinematics_window)
            return
        dlg = None
        try:
            disc, merge_log = kinematics_cc.disc_from_cloud(cloud, p["actual"], p["min_block_thickness"])
            LOG.info("kinematics: pre-merge (U76) %s", merge_log)
            dlg = DSEProgressDialog(self.root, title)
            dlg.lbl_title.config(text=self.tr("kinematics.progress"))
            blocks, wlog = rock_blocks.find_blocks(
                np.asarray(cloud.points(), dtype=np.float64), disc, mode=p["mode"], W=p["W"], H_max=p["H_max"],
                window_budget_s=p["window_budget_s"], progress=dlg.update_progress)
            rows = compute_rows(blocks, disc, p)
        except stereonet.CalculationCancelledException:
            self.log(self.tr("kinematics.cancelled"))
            return
        except Exception as exc:
            self.log(self.tr("kinematics.error", error=exc))
            messagebox.showerror(title, self.tr("kinematics.error", error=exc), parent=self.kinematics_window)
            return
        finally:
            if dlg is not None:
                dlg.close()
        # stored for E4-E7 (DESIGN_E3 5)
        self.kinematics_result = dict(blocks=blocks, rows=rows, ignored=set(), disc=disc, params=p, raw=raw,
                                      set_props={}, cracks={}, log=wlog, cloud_id=cloud.getUniqueID())
        self._fill_kinematics_table()
        status = [r["status"] for r in rows]
        self.log(self.tr("kinematics.done", count=len(rows), unstable=status.count("unstable"),
                         marginal=status.count("marginal")))

    def _fill_kinematics_table(self):
        res, tree = getattr(self, "kinematics_result", None), getattr(self, "kinematics_tree", None)
        if not res or tree is None or not tree.winfo_exists():
            return
        sel = set(tree.selection())
        tree.delete(*tree.get_children())
        for r in res["rows"]:
            iid = str(r["id"])
            tree.insert("", tk.END, iid=iid, values=table_values(r, r["id"] in res["ignored"], res["disc"]))
        keep = [i for i in sel if tree.exists(i)] or tree.get_children()[:1]  # first row selected after a run
        tree.selection_set(keep)
        if keep:
            tree.focus(keep[0])
            tree.focus_set()

    def _selected_rows(self):
        res = self.kinematics_result
        ids = {int(i) for i in self.kinematics_tree.selection()}
        return [r for r in res["rows"] if r["id"] in ids]

    def _toggle_ignore(self):
        res = getattr(self, "kinematics_result", None)
        if not res:
            return
        for r in self._selected_rows():
            res["ignored"] ^= {r["id"]}
        self._fill_kinematics_table()

    def _kinematics_menu(self, event):
        res, tree = getattr(self, "kinematics_result", None), self.kinematics_tree
        mouse = str(event.type) == "ButtonPress"
        row = tree.identify_row(event.y) if mouse else tree.focus()
        if not res or not row:
            return
        if row not in tree.selection():
            tree.selection_set(row)
        menu = tk.Menu(tree, tearoff=0)
        menu.add_command(label=self.tr("kinematics.toggle_ignore"), command=self._toggle_ignore)
        menu.add_command(label=self.tr("kinematics.set_strength"), command=self._set_strength)
        menu.add_separator()
        menu.add_command(label=self.tr("kinematics.crack_auto"), command=lambda: self._set_crack("auto"))
        menu.add_command(label=self.tr("kinematics.crack_none"), command=lambda: self._set_crack(None))
        rows = self._selected_rows()
        if len(rows) == 1:  # a face label only means something for one block
            block = next(b for b in res["blocks"] if b["id"] == rows[0]["id"])
            for f in le.contact_faces(block):
                menu.add_command(label=self.tr("kinematics.crack_face", face=crack_text(f["label"], res["disc"])),
                                 command=lambda lab=f["label"]: self._set_crack(lab))
        if mouse:
            menu.tk_popup(event.x_root, event.y_root)
        else:
            x, y, _w, h = tree.bbox(row) or (0, 0, 0, 0)
            menu.tk_popup(tree.winfo_rootx() + x + 2 * h, tree.winfo_rooty() + y + h)

    def _set_strength(self):
        """Per-set phi / c (kinematics.friction set override) for every set of the selected blocks; recompute."""
        res = self.kinematics_result
        sets = sorted({int(s) for r in self._selected_rows() for s in r["sets"]})
        if not sets:
            return
        title = self.tr("kinematics.set_strength") + "  " + ", ".join(f"J{s}" for s in sets)
        phi0, c0 = res["set_props"].get(sets[0], (res["params"]["phi"], res["params"]["c"]))
        phi = simpledialog.askfloat(title, self.tr("kinematics.phi"), initialvalue=phi0, minvalue=0.0, maxvalue=90.0,
                                    parent=self.kinematics_window)
        if phi is None:
            return
        c = simpledialog.askfloat(title, self.tr("kinematics.c"), initialvalue=c0, minvalue=0.0,
                                  parent=self.kinematics_window)
        if c is None:
            return
        res["set_props"].update({s: (phi, c) for s in sets})
        self._recompute_kinematics()

    def _set_crack(self, crack):
        res = self.kinematics_result
        for r in self._selected_rows():
            res["cracks"][r["id"]] = crack
        self._recompute_kinematics()

    def _recompute_kinematics(self):
        res = self.kinematics_result
        res["rows"] = compute_rows(res["blocks"], res["disc"], res["params"], res["set_props"], res["cracks"])
        self._fill_kinematics_table()
