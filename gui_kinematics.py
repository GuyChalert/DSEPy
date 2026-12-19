# -*- coding: utf-8 -*-
"""Tools > Kinematics (SPEC E3, dev/DESIGN_E3.md 5 and slice E3f): rock blocks of the selected cloud, their
mechanism (kinematics.analyse_blocks) and factor of safety (limit_equilibrium), in one window with parameters,
a results table, an ignore toggle and a right-click per-set phi / c and tension-crack override.

Pure parts (parse_params, block_fs, compute_rows, table_values) have no Tk / pycc and are unit tested.
Defaults: phi 30 deg, c 0 (U38), unit weight 27 kN/m3 (U44/U63), target FS 1.5 + 'marginal' (U10/U45),
time budget 120 s per window or none (U73), minimum block thickness 0.01 m, infinite persistence only (U76),
ground plane or mesh (U62/U81), tension crack auto or user face (U65), water dry by default (fill 0, U44).
E4c (SPEC E4, U9 both levels): a "Key blocks..." window (key_blocks, jp_values, summary_values) with the set-level
joint pyramids of the cloud's sets under its free face and the per-JP-code summary of the E3 blocks; the block
table gets JP code and key-block class columns (keyblock.check_blocks on the stored run, no block recompute).
E3g: a "Stereogram..." window (gui_stereogram, lateral limits lam 20 / 10 deg U112); a "Volume plot..." window
(gui_volume_plot, filters on set / mechanism / ignored / range); 3D painting after a run (kinematics_cc.paint,
"Paint in 3D" ticked by default, own choice U157): Block id / Mechanism / Key-block class fields + block meshes
coloured by mechanism or key-block class, replaced by the next run.
E5d (U47): a "Stability" section under the block table (gui_stability._build_stability), refreshed after Run /
recompute.
s63: pre-merge angle tolerance (default 5 deg, U92) and minimum block volume (default 1e-4 m3, U82) fields.
Mechanism / status / key-block class words in the block table go through the translator (word_key, U110).
"""

import logging

import numpy as np
import tkinter as tk
from tkinter import font as tkfont, messagebox, simpledialog, ttk

import gui_block
import gui_stereogram
import gui_volume_plot
import gui_zones
import keyblock
import kinematics
import limit_equilibrium as le
import rock_blocks
from facet_export import best_fit_plane

LOG = logging.getLogger(__name__)

DEFAULTS = dict(persistence="infinite", ground="plane", phi="30", c="0", gamma="27", target="1.5", W="",
                H_max="", budget="120", no_budget=False, min_thickness="0.01", fill="0",
                merge_angle="5", min_volume="1e-4", paint=True, colour_by="mechanism", coverage="95")
ENTRIES = (("phi", "kinematics.phi"), ("c", "kinematics.c"), ("gamma", "kinematics.gamma"),
           ("target", "kinematics.target"), ("W", "kinematics.window"), ("H_max", "kinematics.depth"),
           ("budget", "kinematics.budget"), ("min_thickness", "kinematics.min_thickness"), ("fill", "kinematics.fill"),
           ("merge_angle", "kinematics.merge_angle"), ("min_volume", "kinematics.min_volume"),
           ("coverage", "kinematics.coverage"))
MODE_OF = dict(infinite="unlimited", actual="outline", seen="seen")  # global radio -> kinematics_cc mode (U200)
COLUMNS = ("ignore", "id", "volume", "mechanism", "fs", "status", "sets", "crack", "jp", "kb")
JP_COLUMNS = ("jp", "type", "mode", "fs", "class")  # set-level table (keyblock.analyse_sets)
SUMMARY_COLUMNS = ("jp", "n", "volume", "classes", "agree")  # per JP code (keyblock.summary)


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
    min_block_thickness 0 = no pre-merge, ignored with actual persistence (U76); merge_angle_deg 0-90 (U92);
    min_volume m3, 0 = keep all blocks (U82); paint / colour_by ("mechanism" | "class") for the 3D painting.
    U200 (DESIGN_K1): persistence infinite / actual (one outline per plane) / seen (one outline per scanned patch)
    -> default_mode; coverage % (0-100, default 95 = rock_blocks.F_MIN) -> f_min; raw["per_set"] {set id:
    (mode or "" = default, coverage text or "" = global)} -> set_modes, set_coverage (fractions); ValueError("coverage")."""
    actual = raw.get("persistence") in ("actual", "seen")
    set_modes, set_cov = {}, {}
    for s, (m, cov) in (raw.get("per_set") or {}).items():
        if m:
            set_modes[int(s)] = m
        if str(cov).strip():
            set_cov[int(s)] = _number(dict(coverage=cov), "coverage", 0, 100, strict_lo=True) / 100
    return dict(actual=actual, mode="mesh" if raw.get("ground") == "mesh" else "plane",
                default_mode=MODE_OF.get(raw.get("persistence"), "unlimited"), set_modes=set_modes,
                set_coverage=set_cov, f_min=_number(raw, "coverage", 0, 100, strict_lo=True) / 100,
                phi=_number(raw, "phi", 0, 90), c=_number(raw, "c", 0),
                gamma=_number(raw, "gamma", 0, strict_lo=True), target=_number(raw, "target", 1.0),
                W=_number(raw, "W", 0, blank=True, strict_lo=True), H_max=_number(raw, "H_max", 0, blank=True, strict_lo=True),
                window_budget_s=None if raw.get("no_budget") else _number(raw, "budget", 0, strict_lo=True),
                min_block_thickness=_number(raw, "min_thickness", 0),  # only unlimited sets are pre-merged (U200)
                fill=_number(raw, "fill", 0, 1), merge_angle_deg=_number(raw, "merge_angle", 0, 90),
                min_volume=_number(raw, "min_volume", 0), paint=bool(raw.get("paint")),
                colour_by=raw.get("colour_by") if raw.get("colour_by") in ("class", "stability") else "mechanism")


def block_fs(block, row, disc, p, set_props=None, crack="auto"):
    """FS and status of one analysed block (row of analyse_blocks) -> dict(FS, status, crack, error).

    Not removable blocks are not computed (status "not removable", K2); "ambiguous" / "error" -> "unknown". Removable blocks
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
        out["status"] = "not removable"
        return out
    try:
        props = {f["label"]: kinematics.friction(f, None, disc, set_props, (p["phi"], p["c"]), block.get("zone"))
                 for f in faces}
        # DESIGN_E5 2 / 8: Hoek-Bray on planar / two-joint wedges, generic hydrostatic on > 2 joint faces
        method = "hoek_bray" if len([f for f in faces if f["label"] != found]) <= 2 else "hydrostatic"
        water = le.water_forces(block, method, p["fill"], crack=crack) if p["fill"] > 0 else None
        ld = le.loads(block, block.get("gamma", p["gamma"]), water)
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


def fs_text(FS):
    """FS: 2 decimals, inf as '∞', not computed (NaN / None) as '-'."""
    return "-" if FS is None or np.isnan(FS) else "∞" if np.isinf(FS) else f"{FS:.2f}"


def word_key(w):
    """Locale key of a mechanism / status / key-block class word: 'sliding+toppling' -> kinematics.word_sliding_toppling."""
    return "kinematics.word_" + w.replace("+", "_").replace(" ", "_")


def table_values(row, ignored, disc, kb=None, word=str):
    """Treeview values in COLUMNS order; kb: the block's keyblock.check_blocks dict (JP code, class) or None;
    word(w) translates the mechanism / status / class words (default: as is)."""
    return ("☑" if ignored else "☐", row["id"], f"{row['volume']:.4g}", word(row["mechanism"]),
            fs_text(row.get("FS", np.nan)), word(row["status"]), ", ".join(f"J{int(s)}" for s in row["sets"]),
            crack_text(row.get("crack"), disc), *((kb["code"], word(kb["cls"])) if kb else ("", "")))


def free_face(points):
    """Set-level free face (dip, dipdir) = best-fit plane of the whole cloud, rock below (the frame plane of
    rock_blocks.make_windows): own choice (to confirm, U133)."""
    return rock_blocks.dip_dipdir(best_fit_plane(np.asarray(points, dtype=np.float64))[1])


def key_blocks(blocks, rows, disc, p, set_props=None, face=None):
    """E4 on a stored run (U9 both levels): {sets {id: (dip, dipdir, phi)}, face, jps (analyse_sets, one per
    code, digit order = sorted set ids), checked {block id: check_blocks dict}}. E5 FS of the rows is passed to
    check_blocks (NaN = not computed, left out); set phi = the per-set override or the global phi."""
    fs = {r["id"]: r["FS"] for r in rows if not np.isnan(r.get("FS", np.nan))}
    checked = keyblock.check_blocks(blocks, rows, disc, fs, set_props, p["phi"])
    sets = keyblock.set_orientations(disc, set_props, p["phi"])
    # shortcut: 2^n JPs, fine to n ~ 10 sets (2 small LPs each); upgrade = only the codes the blocks carry
    jps = keyblock.analyse_sets(list(sets.values()), [face]) if sets and face is not None else []
    return dict(sets=sets, face=face, jps=jps, checked={c["id"]: c for c in checked})


def jp_values(jp):
    """Set-level table row in JP_COLUMNS order (mode label as Goodman 1995 Fig. 26: '0' lifting, '13' sets 1+3,
    '-' no mode; empty when the JP is not removable)."""
    return (jp["code"], jp["type"], jp["label"], fs_text(jp["fs"]) if jp["type"] == "removable" else "-", jp["cls"])


def summary_values(entry):
    """keyblock.summary entry -> row in SUMMARY_COLUMNS order (classes as 'key block 2, stable 1')."""
    return (entry["code"], entry["n"], f"{entry['volume']:.4g}",
            ", ".join(f"{k} {n}" for k, n in sorted(entry["counts"].items())), f"{entry['n_agree']}/{entry['n']}")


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
        radios = (("persistence", "kinematics.persistence", (("infinite", "kinematics.infinite"), ("actual", "kinematics.actual"),
                                                             ("seen", "kinematics.seen"))),
                  ("ground", "kinematics.ground", (("plane", "kinematics.ground_plane"), ("mesh", "kinematics.ground_mesh"))),
                  ("colour_by", "kinematics.colour_by", (("mechanism", "kinematics.colour_mechanism"), ("class", "kinematics.colour_class"),
                                                       ("stability", "kinematics.colour_stability"))))
        for r, (key, label, choices) in enumerate(radios):
            tk.Label(par, text=self.tr(label)).grid(row=r, column=0, sticky="w", padx=6, pady=2)
            for c, (value, text) in enumerate(choices, 1):
                tk.Radiobutton(par, text=self.tr(text), variable=v[key], value=value).grid(row=r, column=c, sticky="w")
        tk.Checkbutton(par, text=self.tr("kinematics.paint"), variable=v["paint"]).grid(row=2, column=3, sticky="w")
        self.kinematics_per_set = dict(prev.get("per_set") or {})
        tk.Button(par, text=self.tr("kinematics.per_set"), command=lambda: self._open_per_set(cloud)
                  ).grid(row=0, column=4, sticky="w", padx=6)  # U200
        tk.Button(par, text=self.tr("zones.button"), command=lambda: gui_zones.open_window(self, cloud)
                  ).grid(row=1, column=4, sticky="w", padx=6)  # 1h
        entries, top = ENTRIES, len(radios)
        for i, (key, label) in enumerate(entries):
            r, c = top + i // 2, (i % 2) * 2
            tk.Label(par, text=self.tr(label)).grid(row=r, column=c, sticky="w", padx=6, pady=2)
            tk.Entry(par, textvariable=v[key], width=8).grid(row=r, column=c + 1, sticky="w", padx=4)
        tk.Checkbutton(par, text=self.tr("kinematics.no_budget"), variable=v["no_budget"]
                       ).grid(row=top + len(entries) // 2, column=2, columnspan=2, sticky="w", padx=6)
        run = lambda *_: self._run_kinematics(cloud, {**{k: x.get() for k, x in v.items()},
                                                      "per_set": dict(self.kinematics_per_set)})
        button = tk.Button(par, text=self.tr("kinematics.run"), bg="#d1e7dd", width=16, command=run)
        for w in par.winfo_children():  # Enter in the parameters runs (as facet export), not in the table
            w.bind("<Return>", run)
        button.focus_set()
        button.grid(row=top + 1 + len(entries) // 2, column=0, columnspan=2, pady=8)
        tk.Button(par, text=self.tr("kinematics.key_blocks"), width=16, command=self._open_key_blocks
                  ).grid(row=top + 1 + len(entries) // 2, column=2, columnspan=2, pady=8)
        tk.Button(par, text=self.tr("kinematics.stereogram"), width=16, command=lambda: gui_stereogram.open_window(self)
                  ).grid(row=top + 1 + len(entries) // 2, column=4, columnspan=2, pady=8)
        tk.Button(par, text=self.tr("kinematics.volume_plot"), width=16, command=lambda: gui_volume_plot.open_window(self)
                  ).grid(row=top + 1 + len(entries) // 2, column=6, columnspan=2, pady=8)
        tk.Button(par, text=self.tr("block.show_selected"), width=16, command=self._show_selected_block
                  ).grid(row=top + 1 + len(entries) // 2, column=8, columnspan=2, pady=8)  # 1d

        frame = tk.Frame(win)
        frame.pack(fill=tk.BOTH, expand=True, padx=8, pady=(0, 8))
        tree = ttk.Treeview(frame, columns=COLUMNS, show="headings", height=12)
        em = tkfont.nametofont("TkDefaultFont").measure("0")  # widths in characters (CLAUDE.md: font-relative UI)
        for col, chars in zip(COLUMNS, (7, 6, 10, 16, 7, 9, 12, 12, 8, 18)):
            tree.heading(col, text=self.tr(f"kinematics.col_{col}"))
            tree.column(col, width=chars * em, anchor="center")
        scroll = ttk.Scrollbar(frame, orient="vertical", command=tree.yview)
        tree.configure(yscrollcommand=scroll.set)
        tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        scroll.pack(side=tk.RIGHT, fill=tk.Y)
        self.kinematics_tree = tree
        # column 1 toggles 'ignored'; any other column opens the Block window (1d)
        tree.bind("<Double-1>", lambda e: self._toggle_ignore() if tree.identify_column(e.x) == "#1"
                  else self._open_block_of_row(tree.identify_row(e.y)))
        tree.bind("<space>", lambda _e: self._toggle_ignore())
        tree.bind("<Button-3>", self._kinematics_menu)
        tree.bind("<Shift-F10>", self._kinematics_menu)  # keyboard context menu
        tree.bind("<App>", self._kinematics_menu)
        self._fill_kinematics_table()
        self._build_stability(win, cloud)  # E5 "Stability" section (gui_stability, U47)

    def _open_per_set(self, cloud):
        """U200: persistence option and coverage % per joint set (empty = the main window's values)."""
        import kinematics_cc
        ids = kinematics_cc.set_ids(cloud)
        win = tk.Toplevel(self.kinematics_window)
        win.title(self.tr("kinematics.per_set_title"))
        win.transient(self.kinematics_window)
        names = {"": self.tr("kinematics.mode_default"), "unlimited": self.tr("kinematics.infinite"),
                 "outline": self.tr("kinematics.actual"), "seen": self.tr("kinematics.seen")}
        em = tkfont.nametofont("TkDefaultFont").measure("0")
        tk.Label(win, text=self.tr("kinematics.per_set_note"), fg="#555555", wraplength=60 * em, justify=tk.LEFT
                 ).grid(row=0, column=0, columnspan=3, sticky="w", padx=8, pady=6)
        tk.Label(win, text=self.tr("kinematics.persistence")).grid(row=1, column=1, sticky="w", padx=4)
        tk.Label(win, text=self.tr("kinematics.coverage")).grid(row=1, column=2, sticky="w", padx=4)
        rows = {}
        for r, s in enumerate(ids, 2):
            m, cov = self.kinematics_per_set.get(s, ("", ""))
            mv, cv = tk.StringVar(value=names[m]), tk.StringVar(value=cov)
            tk.Label(win, text=f"J{s}").grid(row=r, column=0, sticky="w", padx=8)
            ttk.Combobox(win, textvariable=mv, values=list(names.values()), state="readonly", width=28
                         ).grid(row=r, column=1, sticky="w", padx=4, pady=1)
            tk.Entry(win, textvariable=cv, width=8).grid(row=r, column=2, sticky="w", padx=4)
            rows[s] = (mv, cv)

        def ok():
            back = {t: k for k, t in names.items()}
            self.kinematics_per_set = {s: (back[mv.get()], cv.get().strip()) for s, (mv, cv) in rows.items()
                                       if back[mv.get()] or cv.get().strip()}
            win.destroy()
        tk.Button(win, text="OK", width=10, command=ok).grid(row=len(ids) + 2, column=0, columnspan=3, pady=8)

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
            modes = {s: p["set_modes"].get(s, p["default_mode"]) for s in kinematics_cc.set_ids(cloud)}
            disc, merge_log = kinematics_cc.disc_from_cloud(cloud, p["actual"], p["min_block_thickness"],
                                                             p["merge_angle_deg"], modes, p["set_coverage"])
            LOG.info("kinematics: pre-merge (U76) %s", merge_log)
            dlg = DSEProgressDialog(self.root, title)
            dlg.lbl_title.config(text=self.tr("kinematics.progress"))
            blocks, wlog = rock_blocks.find_blocks(
                np.asarray(cloud.points(), dtype=np.float64), disc, mode=p["mode"], W=p["W"], H_max=p["H_max"],
                window_budget_s=p["window_budget_s"], progress=dlg.update_progress, min_volume=p["min_volume"],
                f_min=p["f_min"])
            gui_zones.tag_run(self, cloud, blocks)  # 1h: zone of each block before any strength / weight
            rows = compute_rows(blocks, disc, p)
            face = free_face(cloud.points())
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
                                      set_props={}, cracks={}, log=wlog, cloud_id=cloud.getUniqueID(), face=face)
        self._update_key_blocks()
        self._fill_kinematics_table()
        small = wlog[-1]  # find_blocks' last log entry: blocks below min_volume dropped (U82)
        self.log(self.tr("kinematics.small_dropped", count=small["small_dropped"], volume=f"{small['small_volume']:.4g}",
                         min=f"{p['min_volume']:g}"))
        if p["paint"]:
            self._paint_kinematics(cloud)
        status = [r["status"] for r in rows]
        self.log(self.tr("kinematics.done", count=len(rows), unstable=status.count("unstable"),
                         marginal=status.count("marginal")))
        self.log(self.tr("kinematics.removable", removable=sum(bool(r.get("removable")) for r in rows),
                         off_scan=small.get("off_scan_dropped", 0)))
        self._refresh_stability()

    def _paint_kinematics(self, cloud):
        """E3g: fields + block meshes of the stored run in CloudCompare; a failure only logs (the table stays)."""
        import kinematics_cc
        res = self.kinematics_result
        try:
            import pycc  # type: ignore
            group = kinematics_cc.paint(pycc, cloud, res["blocks"], res["rows"], (res.get("kb") or {}).get("checked"),
                                        res["params"]["colour_by"], res.get("stability"))
            self.log(self.tr("kinematics.painted", group=group.getName(), count=len(res["blocks"])))
        except Exception as exc:
            LOG.exception("kinematics 3D painting")
            self.log(self.tr("kinematics.error", error=exc))

    def _fill_kinematics_table(self):
        res, tree = getattr(self, "kinematics_result", None), getattr(self, "kinematics_tree", None)
        if not res or tree is None or not tree.winfo_exists():
            return
        sel = set(tree.selection())
        tree.delete(*tree.get_children())
        for r in res["rows"]:
            iid = str(r["id"])
            kb = (res.get("kb") or {}).get("checked", {}).get(r["id"])
            tree.insert("", tk.END, iid=iid, values=table_values(r, r["id"] in res["ignored"], res["disc"], kb,
                                                                 self._kinematics_word))
        keep = [i for i in sel if tree.exists(i)] or tree.get_children()[:1]  # first row selected after a run
        tree.selection_set(keep)
        if keep:
            tree.focus(keep[0])
            tree.focus_set()

    def _kinematics_word(self, w):
        return self.tr(word_key(w))

    def _selected_rows(self):
        res = self.kinematics_result
        ids = {int(i) for i in self.kinematics_tree.selection()}
        return [r for r in res["rows"] if r["id"] in ids]

    def _open_block_of_row(self, iid):
        if iid and getattr(self, "kinematics_result", None):
            gui_block.open_window(self, int(iid))

    def _show_selected_block(self):
        gui_block.show_selected(self)

    def _toggle_ignore(self):
        res = getattr(self, "kinematics_result", None)
        if not res:
            return
        for r in self._selected_rows():
            res["ignored"] ^= {r["id"]}
        self._fill_kinematics_table()
        self._fill_key_blocks()
        gui_stereogram.refresh(self)
        gui_volume_plot.refresh(self)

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
        self._update_key_blocks()
        self._fill_kinematics_table()
        self._refresh_stability()

    def _update_key_blocks(self):
        """E4 on the stored run (no block recompute); a failure leaves the E3 table as it is."""
        res = self.kinematics_result
        try:
            res["kb"] = key_blocks(res["blocks"], res["rows"], res["disc"], res["params"], res["set_props"], res.get("face"))
        except Exception as exc:
            res["kb"] = None
            self.log(self.tr("kinematics.error", error=exc))
        self._fill_key_blocks()
        gui_stereogram.refresh(self)
        gui_volume_plot.refresh(self)

    def _open_key_blocks(self):
        old = getattr(self, "key_blocks_window", None)
        if old is not None and old.winfo_exists():
            old.lift()
            return
        win = tk.Toplevel(self.kinematics_window)
        win.title(self.tr("keyblocks.title"))
        win.transient(self.kinematics_window)
        self.key_blocks_window = win
        self.key_blocks_label = tk.Label(win, justify=tk.LEFT, anchor="w")
        self.key_blocks_label.pack(fill=tk.X, padx=8, pady=(6, 0))
        em = tkfont.nametofont("TkDefaultFont").measure("0")
        trees = []
        for title, cols, widths, height in (
                ("keyblocks.set_level", JP_COLUMNS, (8, 10, 6, 7, 18), 8),
                ("keyblocks.summary", SUMMARY_COLUMNS, (8, 7, 10, 34, 8), 6)):
            box = ttk.LabelFrame(win, text=" " + self.tr(title) + " ")
            box.pack(fill=tk.BOTH, expand=True, padx=8, pady=6)
            tree = ttk.Treeview(box, columns=cols, show="headings", height=height)
            for col, chars in zip(cols, widths):
                key = {"jp": "kinematics.col_jp", "fs": "kinematics.col_fs", "volume": "kinematics.col_volume"}
                tree.heading(col, text=self.tr(key.get(col, f"keyblocks.col_{col}")))
                tree.column(col, width=chars * em, anchor="center")
            scroll = ttk.Scrollbar(box, orient="vertical", command=tree.yview)
            tree.configure(yscrollcommand=scroll.set)
            tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
            scroll.pack(side=tk.RIGHT, fill=tk.Y)
            trees.append(tree)
        self.key_blocks_trees = trees
        win.bind("<Escape>", lambda _e: win.destroy())
        trees[0].focus_set()
        self._fill_key_blocks()

    def _fill_key_blocks(self):
        win, res = getattr(self, "key_blocks_window", None), getattr(self, "kinematics_result", None)
        if win is None or not win.winfo_exists():
            return
        jp_tree, sum_tree = self.key_blocks_trees
        for t in self.key_blocks_trees:
            t.delete(*t.get_children())
        kb = (res or {}).get("kb")
        if not kb:
            self.key_blocks_label.config(text=self.tr("keyblocks.empty"))
            return
        face = "-" if kb["face"] is None else "{:.0f}/{:03.0f}".format(*kb["face"])
        sets = "  ".join(f"J{s} {d:.0f}/{a:03.0f} φ{phi:g}" for s, (d, a, phi) in kb["sets"].items())
        self.key_blocks_label.config(text=self.tr("keyblocks.sets", sets=sets, face=face))
        for jp in kb["jps"]:
            jp_tree.insert("", tk.END, values=jp_values(jp))
        kept = [c for i, c in kb["checked"].items() if i not in res["ignored"]]  # ignored blocks left out
        for e in keyblock.summary(kept):
            sum_tree.insert("", tk.END, values=summary_values(e))
