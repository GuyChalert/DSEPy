# -*- coding: utf-8 -*-
"""Stability section of the Kinematics window (SPEC E5, dev/DESIGN_E5.md 7, slice E5d; U47): factor of safety,
status and required force of the blocks of the Kinematics run of that window (limit_equilibrium.analyse_stability), with loads
(unit weight, water fill ratio, pseudo-static kh / kv, seismic direction worst or user trend) and target FS,
a result table, CSV + DXF export with a status filter (stability_export) and the "E5 FS" / "E5 required force
(kN)" scalar fields on the cloud.

Built by _build_stability inside the Kinematics window (U47, s69; was a Tools window in s67), refreshed after
Run / recompute (_refresh_stability). Strength (phi, c, set and crack overrides) and gamma / fill / target come
from the Kinematics run; the section has its own kh, kv and seismic trend. Pure parts (parse_params, table_values) have no Tk / pycc.
"""

import logging

import numpy as np
import tkinter as tk
from tkinter import filedialog, font as tkfont, messagebox, ttk

import limit_equilibrium as le
import stability_export

LOG = logging.getLogger(__name__)
DEFAULTS = dict(gamma="27", fill="0", kh="0", kv="0", trend="", target="1.5",
                **{f"export_{s}": True for s in stability_export.STATUSES})
KIN_KEYS = ("gamma", "fill", "target")  # read from the Kinematics fields of the same window
ENTRIES = (("kh", "stability.kh"), ("kv", "stability.kv"), ("trend", "stability.trend"))
COLUMNS = ("id", "mechanism", "fs", "status", "force", "trend", "plunge")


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
    """Tk values (keys of DEFAULTS) -> (analyse_stability params, export statuses); ValueError(key) on a bad field.
    gamma > 0 (27 kN/m3, U44), fill 0-1 (U44), kh >= 0, kv -1..1 (+ up, seismic_vector), trend empty = worst
    direction (U44) else 0-360 deg, target >= 1 (1.5, U10/U45)."""
    trend = _number(raw, "trend", 0, 360, blank=True)
    params = dict(gamma=_number(raw, "gamma", 0, strict_lo=True), fill=_number(raw, "fill", 0, 1),
                  kh=_number(raw, "kh", 0, 1), kv=_number(raw, "kv", -1, 1), seismic_trend=trend,
                  target=_number(raw, "target", 1.0))
    return params, tuple(s for s in stability_export.STATUSES if raw.get(f"export_{s}"))


def column_key(col):
    """Locale key of a table heading: the Kinematics table's words for id / mechanism / FS / status."""
    return f"{'stability' if col in ('force', 'trend', 'plunge') else 'kinematics'}.col_{col}"


def _num(v, fmt):
    return "-" if v is None or np.isnan(v) else "∞" if np.isinf(v) else fmt.format(v)


def table_values(row, word=str):
    """Treeview values in COLUMNS order (mechanism / status words through word, U110)."""
    return (row["id"], word(row["mechanism"]), _num(row["FS"], "{:.2f}"), word(row["status"]),
            _num(row["required_force_kN"], "{:.4g}") if row["required_force_kN"] else "-",
            _num(row["force_trend"], "{:.0f}"), _num(row["force_plunge"], "{:.0f}"))


class _StabilityMixin:
    def _build_stability(self, win, cloud):
        """The "Stability" section of the Kinematics window (U47): own kh / kv / seismic trend, Compute FS,
        CSV + DXF export with the status filter and a result table; gamma / fill / target come from the run."""
        self.stability_window, self.stability_cloud = win, cloud
        prev = getattr(self, "stability_raw", None) or DEFAULTS
        v = {k: (tk.BooleanVar if isinstance(d, bool) else tk.StringVar)(value=prev.get(k, d))
             for k, d in DEFAULTS.items() if k not in KIN_KEYS}
        self.stability_vars = v
        em = tkfont.nametofont("TkDefaultFont").measure("0")  # font-relative widths (CLAUDE.md)
        box = ttk.LabelFrame(win, text=" " + self.tr("stability.title") + " ")
        box.pack(fill=tk.BOTH, padx=8, pady=(0, 8))
        tk.Label(box, text=self.tr("stability.note"), fg="#555555", wraplength=90 * em, justify=tk.LEFT
                 ).pack(fill=tk.X, padx=6)
        loads = tk.Frame(box)
        loads.pack(fill=tk.X, padx=2)
        for i, (key, label) in enumerate(ENTRIES):
            tk.Label(loads, text=self.tr(label)).grid(row=0, column=2 * i, sticky="w", padx=6, pady=2)
            e = tk.Entry(loads, textvariable=v[key], width=8)
            e.grid(row=0, column=2 * i + 1, sticky="w", padx=4)
            e.bind("<Return>", lambda _e: self._run_stability(self._stability_raw()))
        buttons = tk.Frame(box)
        buttons.pack(fill=tk.X, padx=6)
        tk.Button(buttons, text=self.tr("stability.compute"), bg="#d1e7dd", width=16,
                  command=lambda: self._run_stability(self._stability_raw())).pack(side=tk.LEFT, pady=4)
        tk.Button(buttons, text=self.tr("stability.export"), width=16,
                  command=lambda: self._export_stability(self._stability_raw())).pack(side=tk.LEFT, padx=8, pady=4)
        for s in stability_export.STATUSES:  # export filter (SPEC E5: all, only stable and/or only unstable)
            tk.Checkbutton(buttons, text=self.tr("kinematics.word_" + s.replace(" ", "_")), variable=v[f"export_{s}"]
                           ).pack(side=tk.LEFT)
        frame = tk.Frame(box)
        frame.pack(fill=tk.BOTH, expand=True, padx=6, pady=(0, 6))
        tree = ttk.Treeview(frame, columns=COLUMNS, show="headings", height=6)
        for col, chars in zip(COLUMNS, (7, 16, 7, 10, 14, 7, 7)):
            tree.heading(col, text=self.tr(column_key(col)))
            tree.column(col, width=chars * em, anchor="center")
        scroll = ttk.Scrollbar(frame, orient="vertical", command=tree.yview)
        tree.configure(yscrollcommand=scroll.set)
        tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        scroll.pack(side=tk.RIGHT, fill=tk.Y)
        self.stability_tree = tree
        self._fill_stability_table()

    def _stability_raw(self):
        """Section values + gamma / fill / target of the Kinematics run (its own fields, U47: no duplicates)."""
        kin_raw = (getattr(self, "kinematics_result", None) or {}).get("raw", {})
        return dict({k: kin_raw.get(k, DEFAULTS[k]) for k in KIN_KEYS},
                    **{k: x.get() for k, x in self.stability_vars.items()})

    def _refresh_stability(self):
        """After a Kinematics Run / recompute: FS again on the new rows if Compute FS ran on this cloud, else clear."""
        tree = getattr(self, "stability_tree", None)
        if tree is None or not tree.winfo_exists():
            return
        res = getattr(self, "stability_result", None)
        if res and res["cloud_id"] == self.stability_cloud.getUniqueID():
            # a failed re-run (bad kh entry, error) must not leave the old rows (old block ids) for export / Support
            self.stability_result = None
            (getattr(self, "kinematics_result", None) or {}).pop("stability", None)
            self._run_stability(self._stability_raw())
            if self.stability_result is not None:
                return
        self._fill_stability_table()

    def _kinematics_run(self):
        """The Kinematics run of the window's cloud, or None (logged)."""
        res = getattr(self, "kinematics_result", None)
        if not res or res.get("cloud_id") != self.stability_cloud.getUniqueID():
            self.log(self.tr("stability.no_run"))
            return None
        return res

    def _fill_stability_table(self):
        tree, res = self.stability_tree, getattr(self, "stability_result", None)
        tree.delete(*tree.get_children())
        if not res or res["cloud_id"] != self.stability_cloud.getUniqueID():
            return
        word = lambda w: self.tr(f"kinematics.word_{w.replace('+', '_').replace(' ', '_')}")  # noqa: E731
        for r in res["rows"]:
            tree.insert("", tk.END, iid=str(r["id"]), values=table_values(r, word))

    def _run_stability(self, raw):
        title = self.tr("stability.title")
        try:
            params, _ = parse_params(raw)
        except ValueError as exc:
            messagebox.showerror(title, self.tr("kinematics.bad_value", field=str(exc)), parent=self.stability_window)
            return
        self.stability_raw = raw
        kin = self._kinematics_run()
        if kin is None:
            return
        try:
            rows = le.analyse_stability(kin["blocks"], kin["rows"], kin["disc"], params, kin.get("set_props"),
                                        kin.get("cracks"), kin.get("ignored", ()), phi=kin["params"]["phi"],
                                        c=kin["params"]["c"])
        except Exception as exc:
            messagebox.showerror(title, self.tr("stability.error", error=exc), parent=self.stability_window)
            return
        self.stability_result = dict(rows=rows, params=params, cloud_id=kin["cloud_id"])
        kin["stability"] = rows  # kept with the run for E4 / E7 (DESIGN_E5 7)
        if kin["params"].get("paint") and kin["params"].get("colour_by") == "stability":  # 1d: repaint in the new colours
            self._paint_kinematics(self.stability_cloud)
        self._fill_stability_table()
        n = {s: sum(r["status"] == s for r in rows) for s in stability_export.STATUSES}
        self.log(self.tr("stability.done", count=len(rows), **n))
        try:  # scalar fields on the cloud (DESIGN_E5 7); a pycc failure leaves the table and export usable
            import rock_blocks
            import stereonet
            cloud = self.stability_cloud
            ids = rock_blocks.point_block_ids(np.asarray(cloud.points(), dtype=np.float64), kin["blocks"])
            for name, values in stability_export.field_values(ids, rows).items():
                stereonet.write_scalar_field_cpp(cloud, name, values)
            cloud.setCurrentDisplayedScalarField(cloud.getScalarFieldIndexByName(stability_export.FIELDS[0]))
            cloud.showSF(True)
            import pycc
            pycc.GetInstance().redrawAll()
        except Exception as exc:
            self.log(self.tr("stability.error", error=exc))

    def _export_stability(self, raw):
        res = getattr(self, "stability_result", None)
        kin = getattr(self, "kinematics_result", None)
        if not res or not kin or res["cloud_id"] != kin.get("cloud_id"):
            self.log(self.tr("stability.no_run"))
            return
        try:
            _, statuses = parse_params(raw)
        except ValueError:
            statuses = stability_export.STATUSES
        folder = filedialog.askdirectory(parent=self.stability_window)
        if not folder:
            return
        try:
            paths = stability_export.export_stability(folder, kin["blocks"], res["rows"], statuses)
        except Exception as exc:  # OSError or ezdxf missing
            messagebox.showerror(self.tr("stability.title"), self.tr("stability.error", error=exc),
                                 parent=self.stability_window)
            return
        self.log(self.tr("stability.export_done", path=", ".join(paths)))
