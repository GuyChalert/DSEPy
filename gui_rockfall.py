# -*- coding: utf-8 -*-
"""Tools > Rockfall (SPEC E6, dev/DESIGN_E6.md §6, slice E6d): lumped-mass rockfall on a ground mesh of the
selected cloud (rockfall.py engine, rockfall_cc.py pycc adapter), in one window: ground (CSF option, smoothing),
ground classes (task 1i, dev/DESIGN_1i.md: Rockyfor3D or RocFall table, editable, zones from closed polylines or a
scalar field, rapid rule outside), run settings, a source list (E3/E5 blocks of the Kinematics run with
tick boxes + user points), Run, a per-source result table and a CSV export.

Pure parts (parse_params, parse_classes, class_choices, block_sources, user_source, parse_point, result_values) have no Tk /
pycc and are unit tested. All defaults come from rockfall.py (U58-U61, U44: gamma 27 kN/m3), editable and saved
with the CSV (rockfall_params.json, U60).
Shortcuts (own choices, to confirm U145-U147): user
sources typed as "x y z" (no CloudCompare point picking); user source ids are numbers after the largest block id.
"""

import logging
import re

import numpy as np
import tkinter as tk
from tkinter import filedialog, font as tkfont, messagebox, ttk

import geo_zones
import ground_zones
import gui_zones
import rockfall

LOG = logging.getLogger(__name__)
_P, _C = rockfall.PARAMS_DEFAULT, rockfall.CSF_DEFAULT
# 1i: table rocfall keeps today's one-material run (class 2 'bedrock outcrop' = rockfall.DEFAULT_MATERIAL) by default
DEFAULTS = dict(csf=False, flip_normals=False, rn_scaling=_P["rn_scaling"], r3d_energy_cap=_P["r3d_energy_cap"],
                csf_resolution=repr(_C["resolution"]), csf_threshold=repr(_C["threshold"]),
                csf_iterations=str(_C["iterations"]), smooth="", table="rocfall", rt_from="table", zones="none",
                field="", outside="default", default_class="", law=_P["law"], runs=str(_P["runs"]), seed="0",
                v_slide=repr(_P["v_slide"]), v_stop=repr(_P["v_stop"]), c_stat="1.0", gamma="27")
GROUND = (("csf_resolution", "rockfall.csf_resolution"), ("csf_threshold", "rockfall.csf_threshold"),
          ("csf_iterations", "rockfall.csf_iterations"), ("smooth", "rockfall.smooth"))
# class table columns (key, label, lo, hi); rg* only for Rockyfor3D rows ([R3D] p. 13: 0-100 m)
MATERIAL = (("Rn", "rockfall.rn", 0, 1), ("Rn_sd", "rockfall.rn_sd", 0, None), ("Rt", "rockfall.rt", 0, 1),
            ("Rt_sd", "rockfall.rt_sd", 0, None), ("phi", "rockfall.phi", 0, 89.9),
            ("theta_r", "rockfall.theta_r", 0, 89.9))
ROUGH = (("rg70", "rockfall.rg70", 0, 100), ("rg20", "rockfall.rg20", 0, 100), ("rg10", "rockfall.rg10", 0, 100))
LAWS = ("pb1989", "constant", "rockyfor3d")
ZONES = ("none", "polylines", "field")
OUTSIDE = ("default", "rapid_low", "rapid_medium")
SETTINGS = (("runs", "rockfall.runs"), ("seed", "rockfall.seed"), ("v_slide", "rockfall.v_slide"),
            ("v_stop", "rockfall.v_stop"), ("c_stat", "rockfall.c_stat"), ("gamma", "rockfall.gamma"))
LABELS = dict(GROUND + SETTINGS, **{k: lab for k, lab, *_ in MATERIAL + ROUGH}, volume="rockfall.volume",
              point="rockfall.point", field="rockfall.field", default_class="rockfall.default_class")
SOURCE_COLUMNS = ("use", "id", "kind", "volume")
RESULT_COLUMNS = ("id", "kind", "runs", "status", "runout", "E", "h")


def _number(raw, key, lo, hi=None, strict_lo=False, integer=False, blank=False):
    text = str(raw.get(key, "")).strip().replace(",", ".")
    if blank and not text:
        return None
    try:
        v = int(text) if integer else float(text)
    except ValueError:
        raise ValueError(key) from None
    if not np.isfinite(v) or (v <= lo if strict_lo else v < lo) or (hi is not None and v > hi):
        raise ValueError(key)
    return v


def parse_classes(rows):
    """Ground class rows (dicts; values may be strings from the Classes dialog) -> validated class dicts.
    ValueError((key, name)) on a bad value. Bounds: Rn, Rt in [0, 1] ([RF3-LM] eq. 2.1), sd >= 0, angles < 90 deg,
    rg in [0, 100] m ([R3D] p. 13); rg kept as a tuple."""
    out = []
    for r in rows:
        c = dict(r)
        for key, _lab, lo, hi in MATERIAL:
            try:
                c[key] = _number(r, key, lo, hi)
            except ValueError:
                raise ValueError((key, r.get("name", ""))) from None
        if "rg" in r:
            rg = r["rg"]
            raw = dict(zip(("rg70", "rg20", "rg10"), rg)) if isinstance(rg, (tuple, list)) else r
            try:
                c["rg"] = tuple(_number(raw, k, lo, hi) for k, _lab, lo, hi in ROUGH)
            except ValueError as e:
                raise ValueError((e.args[0], r.get("name", ""))) from None
        out.append(c)
    return out


def class_choices(classes):
    """Combobox texts 'index  name' of the classes."""
    return [f"{c['index']}  {c['name']}" for c in classes]


def parse_params(raw):
    """Tk variable values (keys of DEFAULTS) + raw['classes'] (rows of the active table) -> dict(csf (dict or None),
    smooth (None = default_smoothing), table, classes, zones, field, rapid (None / 'low' / 'medium'), default
    (class index), params (rockfall.simulate), seed, c_stat, gamma); ValueError(key) on a bad field, ValueError(
    (key, class name)) on a bad class value. Rt from roughness and the rapid rule need Rockyfor3D rows (rg)."""
    csf = dict(scene=_C["scene"], proc_slope=_C["proc_slope"],
               resolution=_number(raw, "csf_resolution", 0, strict_lo=True),
               threshold=_number(raw, "csf_threshold", 0, strict_lo=True),
               iterations=_number(raw, "csf_iterations", 1, integer=True)) if raw.get("csf") else None
    table = "rockyfor3d" if raw.get("table") == "rockyfor3d" else "rocfall"
    classes = parse_classes(raw.get("classes") or ground_zones.classes(table))
    r3d = table == "rockyfor3d"
    zones = raw.get("zones") if raw.get("zones") in ZONES else "none"
    field = str(raw.get("field", "")).strip()
    if zones == "field" and not field:
        raise ValueError("field")
    text = str(raw.get("default_class", "")).strip()
    default = int(text.split()[0]) if text[:1].isdigit() else None
    if default is not None and all(c["index"] != default for c in classes):
        raise ValueError("default_class")
    params = dict(law=raw.get("law") if raw.get("law") in LAWS else "pb1989",
                  rt_from="roughness" if r3d and raw.get("rt_from") == "roughness" else "table",
                  runs=_number(raw, "runs", 1, integer=True), v_slide=_number(raw, "v_slide", 0, strict_lo=True),
                  v_stop=_number(raw, "v_stop", 0), rn_scaling=bool(raw.get("rn_scaling")),
                  r3d_energy_cap=bool(raw.get("r3d_energy_cap", True)))
    outside = raw.get("outside") if r3d and raw.get("outside") in OUTSIDE else "default"
    return dict(csf=csf, smooth=_number(raw, "smooth", 0, strict_lo=True, blank=True), table=table,
                classes=classes, zones=zones, field=field,
                rapid=outside.split("_")[1] if outside != "default" else None,
                default=default if default is not None else (
                    ground_zones.R3D_DEFAULT if r3d else ground_zones.rocfall_classes()[1]["index"]),
                flip_normals=bool(raw.get("flip_normals")),
                params=params, seed=_number(raw, "seed", 0, integer=True),
                c_stat=_number(raw, "c_stat", 0, strict_lo=True), gamma=_number(raw, "gamma", 0, strict_lo=True))


def block_sources(res, cloud_id, gamma):
    """Sources of a Kinematics run on this cloud (self.kinematics_result): every block as a source dict
    (rockfall.sources_from_blocks) with use = True for the default ones (mechanism not stable / E5 unstable or
    marginal, not ignored: DESIGN_E6 §4). kind "E5" for the blocks the Stability section (res["stability"]) found
    unstable / marginal, else "E3" (s69). Another cloud's run or none -> []."""
    if not res or res.get("cloud_id") != cloud_id:
        return []
    ignored = res.get("ignored", ())
    rows = [dict(r, ignore=r["id"] in ignored) for r in res["rows"]]
    default = {s["id"] for s in rockfall.sources_from_blocks(res["blocks"], rows, gamma)}
    e5 = [dict(id=r["id"], status=r["status"]) for r in res.get("stability") or ()
          if r["status"] in ("unstable", "marginal") and r["id"] not in ignored]
    kinds = {s["id"]: s["kind"] for s in rockfall.sources_from_blocks(res["blocks"], e5, gamma)}
    return [dict(s, use=s["id"] in default or s["id"] in kinds, kind=kinds.get(s["id"], s["kind"]))
            for s in rockfall.sources_from_blocks(res["blocks"], None, gamma)]


def merge_user_sources(block_srcs, users):
    """Block sources + the kept user sources; a user id now taken by a block (a new Kinematics run has more
    blocks) gets the next free id, so the source table never gets two rows with one iid (s66)."""
    out = list(block_srcs)
    for s in users:
        if any(x["id"] == s["id"] for x in out):
            s = dict(s, id=max(int(x["id"]) for x in out) + 1)
        out.append(s)
    return out


def parse_point(text):
    """'x y z', 'x; y; z' or 'x, y, z' -> (3,) float; ValueError('point') otherwise. With spaces or ';' a comma
    is a decimal comma ('1,5 2 3')."""
    text = text.strip()
    parts = re.split(r"[;\s]+", text.replace(", ", " "))
    if len(parts) == 1:
        parts = text.split(",")
    try:
        p = np.array([float(s.replace(",", ".")) for s in parts if s], float)
    except ValueError:
        raise ValueError("point") from None
    if p.shape != (3,) or not np.all(np.isfinite(p)):
        raise ValueError("point")
    return p


def user_source(point_text, volume_text, sources, gamma):
    """User source (kind "user", ticked): id = largest source id + 1 (numbers only, U139 own choice U145)."""
    vol = _number({"volume": volume_text}, "volume", 0, strict_lo=True)
    sid = max([int(s["id"]) for s in sources] + [0]) + 1
    src = rockfall.sources_from_blocks([dict(id=sid, volume=vol, centroid=parse_point(point_text), kind="user")],
                                       None, gamma)[0]
    return dict(src, use=True)


def source_values(s):
    return ("☑" if s["use"] else "☐", s["id"], s["kind"], f"{s['vol']:.4g}")


def result_values(runs):
    """Result table rows (RESULT_COLUMNS) per source in run order: runs, 'stopped / left_mesh / max_steps'
    counts, max runout (m), max energy (kJ), max bounce height (m) over the source's runs."""
    out = []
    for sid in dict.fromkeys(rn["source_id"] for rn in runs):
        sel = [rn for rn in runs if rn["source_id"] == sid]
        st = [rn["status"] for rn in sel]
        out.append((sid, sel[0]["kind"], len(sel), " / ".join(str(st.count(k)) for k in ("stopped", "left_mesh", "max_steps")),
                    f"{max(rn['runout_m'] for rn in sel):.1f}", f"{max(rn['max_E_kJ'] for rn in sel):.3g}",
                    f"{max(rn['max_h_m'] for rn in sel):.2f}"))
    return out


def class_row_values(c, cols):
    """Treeview row of a class: index, name, numbers (rg70 / rg20 / rg10 from the rg tuple)."""
    rg = dict(zip(("rg70", "rg20", "rg10"), c.get("rg", ())))
    return [c[k] if k in c else rg.get(k, "") for k in cols]


def set_class_value(c, key, text):
    """Copy of class c with `key` set from the dialog text, or None when the value is out of bounds."""
    new = dict(c)
    if key == "name":
        new["name"] = str(text).strip() or c["name"]
        return new
    if key in ("rg70", "rg20", "rg10"):
        rg = dict(zip(("rg70", "rg20", "rg10"), c["rg"]), **{key: text})
        new["rg"] = tuple(rg[k] for k in ("rg70", "rg20", "rg10"))
    else:
        new[key] = text
    try:
        return parse_classes([new])[0]
    except ValueError:
        return None


def library_class(row, rows):
    """Ground class from a usable library row (ground_zones.library), index = largest index + 1, phi 30 deg."""
    return dict(index=max([c["index"] for c in rows] + [0]) + 1, name=row["name"], Rn=row["Rn"],
                Rn_sd=row["Rn_sd"], Rt=row["Rt"], Rt_sd=row["Rt_sd"], phi=ground_zones.PHI, phi_sd=0.0, theta_r=0.0)


def class_areas(V, T, mats, mat):
    """Log lines (name, index, triangles, area m2) of the classes in use, largest area first."""
    V, T = np.asarray(V, float), np.asarray(T, int)
    P = V[T]
    a = 0.5 * np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1)
    out = [dict(name=mats[k]["name"], index=mats[k]["index"], triangles=int((mat == k).sum()),
                area=f"{a[mat == k].sum():.1f}") for k in np.unique(mat)]
    return sorted(out, key=lambda d: -float(d["area"]))


def field_names(cloud):
    """Scalar field names of a pycc cloud ([] if it has none or is not a cloud)."""
    try:
        return [cloud.getScalarFieldName(i) for i in range(cloud.getNumberOfScalarFields())]
    except Exception:
        return []


class _RockfallMixin:
    def _refresh_menu_language(self):
        super()._refresh_menu_language()  # main_gui hook: Rockfall is Tools index 9
        try:
            self.tools_menu.entryconfig(9, label=self.tr("rockfall.menu"))
        except Exception:
            pass

    def open_rockfall_tool(self):
        cloud = self.get_selected_cloud()
        if cloud is None:
            return
        win = tk.Toplevel(self.root)
        win.title(self.tr("rockfall.title"))
        win.transient(self.root)
        self.rockfall_window, self.rockfall_cloud = win, cloud
        prev = getattr(self, "rockfall_raw", None) or DEFAULTS
        v = {k: (tk.BooleanVar if isinstance(d, bool) else tk.StringVar)(value=prev.get(k, d))
             for k, d in DEFAULTS.items()}
        em = tkfont.nametofont("TkDefaultFont").measure("0")  # widths in characters (CLAUDE.md: font-relative UI)
        tk.Label(win, text=self.tr("rockfall.note"), fg="#555555", wraplength=70 * em, justify=tk.LEFT
                 ).pack(fill=tk.X, padx=8, pady=(6, 0))
        # R4 (DESIGN_S82 §1, Crosta & Agliardi 2004): coefficients fitted on 2-5 m DEMs, a finer mesh spreads more
        tk.Label(win, text=self.tr("rockfall.mesh_caution"), fg="#555555", wraplength=70 * em, justify=tk.LEFT
                 ).pack(fill=tk.X, padx=8)

        def entries(frame, items, row0):
            for i, (key, label, *_) in enumerate(items):
                r, c = row0 + i // 2, (i % 2) * 2
                tk.Label(frame, text=self.tr(label)).grid(row=r, column=c, sticky="w", padx=6, pady=2)
                tk.Entry(frame, textvariable=v[key], width=8).grid(row=r, column=c + 1, sticky="w", padx=4)

        top = tk.Frame(win)
        top.pack(fill=tk.X, padx=8, pady=4)
        ground = ttk.LabelFrame(top, text=" " + self.tr("rockfall.ground") + " ")
        ground.grid(row=0, column=0, sticky="nsew", padx=(0, 4))
        tk.Checkbutton(ground, text=self.tr("rockfall.csf"), variable=v["csf"]
                       ).grid(row=0, column=0, columnspan=4, sticky="w", padx=6)
        entries(ground, GROUND, 1)
        tk.Checkbutton(ground, text=self.tr("rockfall.flip_normals"), variable=v["flip_normals"]
                       ).grid(row=20, column=0, columnspan=4, sticky="w", padx=6)  # U198
        mat = ttk.LabelFrame(top, text=" " + self.tr("rockfall.classes") + " ")  # 1i ground classes
        mat.grid(row=0, column=1, sticky="nsew", padx=(4, 0))
        if not hasattr(self, "rockfall_classes"):
            self.rockfall_classes = {t: ground_zones.classes(t) for t in ("rockyfor3d", "rocfall")}

        def radios(row, label, var, values):
            tk.Label(mat, text=self.tr(label)).grid(row=row, column=0, sticky="w", padx=6)
            f = tk.Frame(mat)
            f.grid(row=row, column=1, columnspan=3, sticky="w")
            for value in values:
                tk.Radiobutton(f, text=self.tr(f"rockfall.{var}_{value}"), variable=v[var], value=value,
                               command=lambda: refresh()).pack(side=tk.LEFT, padx=(0, 8))
        radios(0, "rockfall.table", "table", ("rockyfor3d", "rocfall"))
        radios(1, "rockfall.rt_from", "rt_from", ("table", "roughness"))
        radios(2, "rockfall.zones", "zones", ("none", "polylines", "field"))
        tk.Label(mat, text=self.tr("rockfall.field")).grid(row=3, column=0, sticky="w", padx=6)
        ttk.Combobox(mat, textvariable=v["field"], values=field_names(cloud), width=24
                     ).grid(row=3, column=1, columnspan=3, sticky="w", padx=4, pady=2)
        tk.Label(mat, text=self.tr("rockfall.outside")).grid(row=4, column=0, sticky="w", padx=6)
        outside = ttk.Combobox(mat, state="readonly", width=24,
                               values=[self.tr(f"rockfall.outside_{o}") for o in OUTSIDE])
        outside.grid(row=4, column=1, columnspan=3, sticky="w", padx=4, pady=2)
        outside.current(OUTSIDE.index(v["outside"].get()) if v["outside"].get() in OUTSIDE else 0)
        outside.bind("<<ComboboxSelected>>", lambda _e: v["outside"].set(OUTSIDE[outside.current()]))
        tk.Label(mat, text=self.tr("rockfall.default_class")).grid(row=5, column=0, sticky="w", padx=6)
        dflt = ttk.Combobox(mat, textvariable=v["default_class"], state="readonly", width=34)
        dflt.grid(row=5, column=1, columnspan=3, sticky="w", padx=4, pady=2)
        tk.Button(mat, text=self.tr("rockfall.edit_classes"), command=lambda: self._rockfall_classes_dialog(
            v["table"].get(), refresh)).grid(row=6, column=0, columnspan=2, sticky="w", padx=6, pady=2)
        tk.Checkbutton(mat, text=self.tr("rockfall.rn_scaling"), variable=v["rn_scaling"]
                       ).grid(row=20, column=0, columnspan=4, sticky="w", padx=6)  # R1, U191
        tk.Checkbutton(mat, text=self.tr("rockfall.r3d_energy_cap"), variable=v["r3d_energy_cap"]
                       ).grid(row=21, column=0, columnspan=4, sticky="w", padx=6)  # U214 (user s91b): optional

        def refresh():
            """Default-class list of the active table; Rockyfor3D-only choices fall back for RocFall."""
            t = v["table"].get()
            names = class_choices(self.rockfall_classes[t])
            dflt.configure(values=names)
            if v["default_class"].get() not in names:
                d = ground_zones.R3D_DEFAULT if t == "rockyfor3d" else 2
                v["default_class"].set(next(n for n in names if n.split()[0] == str(d)))
            if t != "rockyfor3d":
                v["rt_from"].set("table")
                v["outside"].set("default")
                outside.current(0)
        refresh()
        settings = ttk.LabelFrame(win, text=" " + self.tr("rockfall.settings") + " ")
        settings.pack(fill=tk.X, padx=8, pady=4)
        tk.Label(settings, text=self.tr("rockfall.law")).grid(row=0, column=0, sticky="w", padx=6)
        laws = tk.Frame(settings)  # one row of radios across the entry columns (s78: the 2nd overlapped the 1st)
        laws.grid(row=0, column=1, columnspan=3, sticky="w")
        for value in LAWS:
            tk.Radiobutton(laws, text=self.tr(f"rockfall.law_{value}"), variable=v["law"], value=value
                           ).pack(side=tk.LEFT, padx=(0, 12))
        entries(settings, SETTINGS, 1)

        src = ttk.LabelFrame(win, text=" " + self.tr("rockfall.sources") + " ")
        src.pack(fill=tk.BOTH, expand=True, padx=8, pady=4)
        tree = ttk.Treeview(src, columns=SOURCE_COLUMNS, show="headings", height=5)
        for col, chars in zip(SOURCE_COLUMNS, (6, 8, 8, 12)):
            tree.heading(col, text=self.tr(f"rockfall.col_{col}"))
            tree.column(col, width=chars * em, anchor="center")
        tree.grid(row=0, column=0, columnspan=6, sticky="nsew", padx=4, pady=2)
        src.columnconfigure(5, weight=1)
        src.rowconfigure(0, weight=1)
        point, volume = tk.StringVar(), tk.StringVar(value="1")
        for c, (label, var, width) in enumerate((("rockfall.point", point, 24), ("rockfall.volume", volume, 6))):
            tk.Label(src, text=self.tr(label)).grid(row=1, column=2 * c, sticky="w", padx=6)
            tk.Entry(src, textvariable=var, width=width).grid(row=1, column=2 * c + 1, sticky="w", padx=4)
        tk.Button(src, text=self.tr("rockfall.add_source"), command=lambda: self._add_rockfall_source(
            point.get(), volume.get(), v["gamma"].get())).grid(row=1, column=4, padx=6, pady=4)
        self.rockfall_source_tree = tree
        tree.bind("<Double-1>", lambda _e: self._toggle_rockfall_source())
        tree.bind("<space>", lambda _e: self._toggle_rockfall_source())
        try:
            gamma = float(v["gamma"].get())
        except ValueError:
            gamma = 27.0
        kept = {s["id"]: s for s in getattr(self, "rockfall_sources", []) if s["kind"] == "user"}
        same = getattr(self, "rockfall_sources_cloud", None) == cloud.getUniqueID()
        self.rockfall_sources = merge_user_sources(
            block_sources(getattr(self, "kinematics_result", None), cloud.getUniqueID(), gamma),
            list(kept.values()) if same else [])
        self.rockfall_sources_cloud = cloud.getUniqueID()
        self._fill_rockfall_sources()

        buttons = tk.Frame(win)
        buttons.pack(fill=tk.X, padx=8)
        run = tk.Button(buttons, text=self.tr("rockfall.run"), bg="#d1e7dd", width=16,
                        command=lambda: self._run_rockfall(dict({k: x.get() for k, x in v.items()},
                                                                classes=self.rockfall_classes[v["table"].get()])))
        run.pack(side=tk.LEFT, pady=6)
        tk.Button(buttons, text=self.tr("rockfall.export"), width=16, command=self._export_rockfall
                  ).pack(side=tk.LEFT, padx=8, pady=6)
        run.focus_set()
        frame = tk.Frame(win)
        frame.pack(fill=tk.BOTH, expand=True, padx=8, pady=(0, 8))
        res = ttk.Treeview(frame, columns=RESULT_COLUMNS, show="headings", height=6)
        for col, chars in zip(RESULT_COLUMNS, (8, 8, 6, 18, 14, 14, 14)):
            res.heading(col, text=self.tr(f"rockfall.col_{col}"))
            res.column(col, width=chars * em, anchor="center")
        res.pack(fill=tk.BOTH, expand=True)
        self.rockfall_tree = res
        self._fill_rockfall_results()

    def _rockfall_classes_dialog(self, table, on_close):
        """Editable class table of `table` (double-click a cell; Enter keeps a valid value), RocFall 'Library...'
        picker (every usable row of data/rocfall_restitution.csv with its reference), 'Reset' to the defaults."""
        win = tk.Toplevel(self.rockfall_window)
        win.title(self.tr("rockfall.edit_classes"))
        win.transient(self.rockfall_window)
        em = tkfont.nametofont("TkDefaultFont").measure("0")
        cols = ("index", "name") + tuple(k for k, *_ in MATERIAL) + (
            tuple(k for k, *_ in ROUGH) if table == "rockyfor3d" else ())
        tree = ttk.Treeview(win, columns=cols, show="headings", height=12)
        for col in cols:
            tree.heading(col, text=self.tr(LABELS[col]) if col in LABELS else self.tr(f"rockfall.col_{col}"))
            tree.column(col, width=(34 if col == "name" else 7) * em, anchor="w" if col == "name" else "center")
        tree.pack(fill=tk.BOTH, expand=True, padx=8, pady=6)
        rows = self.rockfall_classes[table]

        def fill():
            tree.delete(*tree.get_children())
            for i, c in enumerate(rows):
                tree.insert("", tk.END, iid=str(i), values=class_row_values(c, cols))

        def edit(event):
            item, col = tree.identify_row(event.y), tree.identify_column(event.x)
            if not item or not col:
                return
            key = cols[int(col[1:]) - 1]
            if key == "index":
                return
            x, y, w, h = tree.bbox(item, col)
            var = tk.StringVar(value=tree.set(item, key))
            entry = tk.Entry(tree, textvariable=var)
            entry.place(x=x, y=y, width=w, height=h)
            entry.focus_set()

            def done(_e=None):
                new = set_class_value(rows[int(item)], key, var.get())
                if new is None:
                    messagebox.showerror(self.tr("rockfall.title"), self.tr("rockfall.bad_value", field=self.tr(
                        LABELS.get(key, f"rockfall.col_{key}"))), parent=win)
                else:
                    rows[int(item)] = new
                entry.destroy()
                fill()
            entry.bind("<Return>", done)
            entry.bind("<Escape>", lambda _e: entry.destroy())
            entry.bind("<FocusOut>", done)
        tree.bind("<Double-1>", edit)

        def library():
            lib = [r for r in ground_zones.library() if r["usable"]]
            pick = tk.Toplevel(win)
            pick.title(self.tr("rockfall.library"))
            box = tk.Listbox(pick, width=100, height=20)
            for r in lib:
                box.insert(tk.END, f"{r['name']}  Rn {r['Rn']:.3f}  Rt {r['Rt']:.3f}  |  {r['location']}  |  "
                                   f"{r['reference'][:80]}")
            box.pack(fill=tk.BOTH, expand=True, padx=8, pady=6)

            def add():
                for i in box.curselection():
                    rows.append(library_class(lib[i], rows))
                fill()
                pick.destroy()
            tk.Button(pick, text=self.tr("rockfall.add_class"), command=add).pack(pady=4)

        bar = tk.Frame(win)
        bar.pack(fill=tk.X, padx=8, pady=(0, 6))
        if table == "rocfall":
            tk.Button(bar, text=self.tr("rockfall.library"), command=library).pack(side=tk.LEFT)

        def reset():
            rows[:] = ground_zones.classes(table)
            fill()
        tk.Button(bar, text=self.tr("rockfall.reset_classes"), command=reset).pack(side=tk.LEFT, padx=8)

        def close():
            win.destroy()
            on_close()
        tk.Button(bar, text=self.tr("rockfall.close"), command=close).pack(side=tk.RIGHT)
        win.protocol("WM_DELETE_WINDOW", close)
        fill()

    def _fill_rockfall_sources(self):
        tree = self.rockfall_source_tree
        sel = set(tree.selection())
        tree.delete(*tree.get_children())
        for s in self.rockfall_sources:
            tree.insert("", tk.END, iid=str(s["id"]), values=source_values(s))
        keep = [i for i in sel if tree.exists(i)] or tree.get_children()[:1]
        tree.selection_set(keep)
        if keep:
            tree.focus(keep[0])

    def _toggle_rockfall_source(self):
        ids = set(self.rockfall_source_tree.selection())
        for s in self.rockfall_sources:
            if str(s["id"]) in ids:
                s["use"] = not s["use"]
        self._fill_rockfall_sources()

    def _add_rockfall_source(self, point, volume, gamma):
        try:
            g = _number({"gamma": gamma}, "gamma", 0, strict_lo=True)
            self.rockfall_sources.append(user_source(point, volume, self.rockfall_sources, g))
        except ValueError as e:
            messagebox.showerror(self.tr("rockfall.title"), self.tr("rockfall.bad_value", field=self.tr(
                LABELS[e.args[0]])), parent=self.rockfall_window)
            return
        self._fill_rockfall_sources()

    def _fill_rockfall_results(self):
        tree, res = self.rockfall_tree, getattr(self, "rockfall_result", None)
        tree.delete(*tree.get_children())
        if res and res["cloud_id"] == self.rockfall_cloud.getUniqueID():
            for row in result_values(res["runs"]):
                tree.insert("", tk.END, values=row)

    def _run_rockfall(self, raw):
        import pycc  # type: ignore
        import rockfall_cc
        from gui_progress import DSEProgressDialog
        title, cloud, win = self.tr("rockfall.title"), self.rockfall_cloud, self.rockfall_window
        try:
            p = parse_params(raw)
        except ValueError as e:
            messagebox.showerror(title, self.tr("rockfall.bad_value", field=self.tr(LABELS[e.args[0]])), parent=win)
            return
        self.rockfall_raw = {k: x for k, x in raw.items() if k != "classes"}
        sources = []
        for s in self.rockfall_sources:  # mass / radius follow the gamma of this run (U44)
            if s["use"]:
                sources += rockfall.sources_from_blocks([dict(id=s["id"], volume=s["vol"], centroid=s["p0"],
                                                              kind=s["kind"])], None, p["gamma"])
        if not sources:
            messagebox.showerror(title, self.tr("rockfall.no_sources"), parent=win)
            return
        dlg = None
        try:
            points = np.asarray(cloud.points(), dtype=np.float64)
            if p["csf"]:
                points = rockfall_cc.csf_ground(pycc, cloud, log=self.log, **p["csf"])
                points = np.asarray(cloud.points(), dtype=np.float64) if points is None else points  # U59 fallback
            smooth = rockfall.default_smoothing(sources) if p["smooth"] is None else p["smooth"]
            V, T = rockfall.ground_mesh(points, smooth)
            zone = None
            if p["zones"] == "polylines":
                found = [(n, P) for n, P in rockfall_cc.closed_polylines(pycc)
                         if not str(n).strip().lower().startswith(gui_zones.PREFIX)]  # 1h zones are not ground classes
                named = [(ground_zones.match_name(n, p["classes"]), n, P) for n, P in found]
                for idx, n, _P in named:
                    if idx is None:
                        self.log(self.tr("rockfall.zone_unmatched", name=n))
                zone = ground_zones.assign_polygons(V, T, [(i, P) for i, _n, P in named if i is not None])
            elif p["zones"] == "field":
                values = rockfall_cc.field_values(cloud, p["field"])
                if values is None:
                    raise ValueError(self.tr("rockfall.no_field", name=p["field"]))
                zone = ground_zones.assign_field(V, T, np.asarray(cloud.points(), dtype=np.float64), values)
            geo = gui_zones.load(cloud)
            if any(z["ground"] is not None for z in geo):  # 1h: a geological zone's ground class fills unzoned ground
                polys, _ = gui_zones.zone_polygons(rockfall_cc.closed_polylines(pycc), geo)
                zone = geo_zones.ground_fill(np.full(len(T), -1) if zone is None else zone,
                                             ground_zones.assign_polygons(V, T, polys), geo)
            mats, mat, info = ground_zones.zone_materials(p["classes"], zone, p["default"], p["rapid"],
                                                          ground_zones.triangle_dips(V, T), smooth)
            if info["unknown"]:
                self.log(self.tr("rockfall.zone_unknown", count=info["unknown"]))
            for line in class_areas(V, T, mats, mat):
                self.log(self.tr("rockfall.class_area", **line))
            mesh = rockfall.make_mesh(V, T, mat=mat, flip=p["flip_normals"])
            dlg = DSEProgressDialog(self.root, title)
            dlg.lbl_title.config(text=self.tr("rockfall.progress"))
            runs = rockfall.simulate(sources, mesh, mats, p["params"], p["seed"], dlg.update_progress)
            cancelled = dlg.cancelled
            stats = rockfall.cell_stats(runs, mesh, p["c_stat"]) if runs else None
        except Exception as exc:
            LOG.exception("rockfall")
            self.log(self.tr("rockfall.error", error=exc))
            messagebox.showerror(title, self.tr("rockfall.error", error=exc), parent=win)
            return
        finally:
            if dlg is not None:
                dlg.close()
        if not runs:
            self.log(self.tr("rockfall.cancelled", runs=0))
            return
        # saved with the CSV (U60): every editable value of this run; stored before the CloudCompare output so a
        # failure there (e.g. the cloud deleted meanwhile) keeps the runs, the table and the CSV export (s66)
        saved = dict(p["params"], seed=p["seed"], c_stat=p["c_stat"], gamma=p["gamma"], smooth=smooth,
                     csf=p["csf"], flip_normals=p["flip_normals"], triangles=len(mesh["T"]), table=p["table"],
                     zones=p["zones"], field=p["field"], rapid=p["rapid"], default_class=p["default"])
        self.rockfall_result = dict(runs=runs, params=saved, materials=mats, cloud_id=cloud.getUniqueID())
        self._fill_rockfall_results()
        try:
            group = pycc.ccHObject(f"Rockfall (lumped mass) - {cloud.getName()}")
            cc_mesh = rockfall_cc.mesh_to_cc(pycc, V, mesh["T"])  # wound out of the slope (U198)
            rockfall_cc.write_stat_fields(cc_mesh.getChild(0), stats)
            rockfall_cc.write_class_field(cc_mesh.getChild(0), mesh["T"], [mats[m]["index"] for m in mat])
            rockfall_cc.write_stat_fields(cloud, stats)
            for child in (cc_mesh, rockfall_cc.trajectories_to_cc(pycc, runs), rockfall_cc.stop_cloud(pycc, runs)):
                group.addChild(child)
            cc = pycc.GetInstance()
            cc.addToDB(group)
            cc.updateUI()
            cc.redrawAll()
        except Exception as exc:
            LOG.exception("rockfall CloudCompare output")
            self.log(self.tr("rockfall.error", error=exc))
        if cancelled:
            self.log(self.tr("rockfall.cancelled", runs=len(runs)))
        self.log(self.tr("rockfall.done", runs=len(runs), sources=len(sources), triangles=len(T),
                         stopped=sum(rn["status"] == "stopped" for rn in runs)))

    def _export_rockfall(self):
        res = getattr(self, "rockfall_result", None)
        if not res:
            return
        folder = filedialog.askdirectory(parent=self.rockfall_window)
        if not folder:
            return
        try:
            paths = rockfall.write_rockfall_csv(folder, res["runs"], res["params"], res["materials"])
        except OSError as exc:
            messagebox.showerror(self.tr("rockfall.title"), self.tr("rockfall.error", error=exc),
                                 parent=self.rockfall_window)
            return
        self.log(self.tr("rockfall.csv_done", count=len(paths), path=folder))
