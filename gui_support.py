# -*- coding: utf-8 -*-
"""Tools > Support (SPEC E7, dev/DESIGN_E7.md slice E7b): bolt design of the blocks the Stability section of the
Kinematics window found unstable / marginal (kinematics_result["stability"], not ignored), in one window:
the bolt catalogue (shipped + user file) with user price entry saved to the user file and the price status
(U30/U31), a quote request draft per maker, the design settings (bolt_design.BOLT_DEFAULTS, editable), Design ->
per-block table, the bolt lines in CloudCompare (group "Support - <cloud>", a second run replaces it) and
CSV + DXF export (support_export).

Pure parts (parse_params, support_rows, block_props, catalogue_values, set_user_price, quote_items, volume_values)
have no Tk / pycc and are unit tested. Own choice (to confirm U175): a Tools window like Rockfall, not a tab.
"""

import csv
import datetime
import logging
import math
import os

import numpy as np
import tkinter as tk
from tkinter import filedialog, font as tkfont, messagebox, ttk

import bolt_catalogue as bc
import bolt_design as bd
import kinematics
import limit_equilibrium as le
import support_export

LOG = logging.getLogger(__name__)
_B = bd.BOLT_DEFAULTS
DEFAULTS = dict(load_factor=repr(_B["load_factor"]), plunge_min=repr(_B["plunge_min"]),
                plunge_max=repr(_B["plunge_max"]), s_min=repr(_B["s_min"]), s_max=repr(_B["s_max"]),
                fs_bond=repr(_B["fs_bond"]), l_bond_min=f"{_B['l_bond_min']:.3f}", hole_factor=repr(_B["hole_factor"]),
                rock=_B["rock"], tau=f"{bd.BOND_ULT_KPA[_B['rock']]:.0f}", goal="cost", diameter="", type_text="",
                bond_for=_B["bond_for"], free_min=repr(_B["free_min"]), free_margin=repr(_B["free_margin"]))
ENTRIES = (("load_factor", "support.load_factor"), ("plunge_min", "support.plunge_min"),
           ("plunge_max", "support.plunge_max"), ("s_min", "support.s_min"), ("s_max", "support.s_max"),
           ("fs_bond", "support.fs_bond"), ("l_bond_min", "support.l_bond_min"),
           ("hole_factor", "support.hole_factor"), ("tau", "support.tau"), ("diameter", "support.diameter"),
           ("type_text", "support.type_text"), ("free_min", "support.free_min"),
           ("free_margin", "support.free_margin"))
LABELS = dict(ENTRIES, price="support.price")
CAT_COLUMNS = ("type", "maker", "diameter", "yield", "price", "price_status")
RESULT_COLUMNS = ("id", "status", "fs", "n", "bar", "angle", "length", "cost", "warning")


def _number(raw, key, lo, hi=None, strict_lo=False, blank=False):
    text = str(raw.get(key, "")).strip().replace(",", ".")
    if blank and not text:
        return None
    try:
        v = float(text)
    except ValueError:
        raise ValueError(key) from None
    if not np.isfinite(v) or (v <= lo if strict_lo else v < lo) or (hi is not None and v > hi):
        raise ValueError(key)
    return v


def parse_params(raw):
    """Tk values (keys of DEFAULTS) -> dict(bolt (bolt_design BOLT_DEFAULTS keys), goal, diameter_mm, type_text);
    ValueError(key) on a bad field. load factor in (0, 1] (U31/U171), plunges -90..90 with min <= max,
    0 < s_min <= s_max, FS_b >= 1, free length min and margin >= 0 m (tasks 1e / 1f), bond tau > 0 kPa (one value for the chosen rock, U172)."""
    bolt = dict(load_factor=_number(raw, "load_factor", 0, 1, strict_lo=True),
                plunge_min=_number(raw, "plunge_min", -90, 90), plunge_max=_number(raw, "plunge_max", -90, 90),
                s_min=_number(raw, "s_min", 0, strict_lo=True), s_max=_number(raw, "s_max", 0, strict_lo=True),
                fs_bond=_number(raw, "fs_bond", 1), l_bond_min=_number(raw, "l_bond_min", 0),
                hole_factor=_number(raw, "hole_factor", 1), rock=raw.get("rock") or _B["rock"],
                bond_for="force" if raw.get("bond_for") == "force" else "bar",
                free_min=_number(raw, "free_min", 0), free_margin=_number(raw, "free_margin", 0))
    if bolt["plunge_max"] < bolt["plunge_min"]:
        raise ValueError("plunge_max")
    if bolt["s_max"] < bolt["s_min"]:
        raise ValueError("s_max")
    bolt["bond_table"] = dict(bd.BOND_ULT_KPA, **{bolt["rock"]: _number(raw, "tau", 0, strict_lo=True)})
    return dict(bolt=bolt, goal="length" if raw.get("goal") == "length" else "cost",
                diameter_mm=_number(raw, "diameter", 0, strict_lo=True, blank=True),
                type_text=str(raw.get("type_text", "")).strip() or None)


def support_rows(res, cloud_id):
    """E5 rows to bolt: the Stability rows of the Kinematics run on this cloud with status unstable / marginal and
    not ignored. Another cloud's run, no run or no Compute FS -> []."""
    if not res or res.get("cloud_id") != cloud_id:
        return []
    ignored = set(res.get("ignored", ()))
    return [r for r in res.get("stability") or () if r["status"] in ("unstable", "marginal") and r["id"] not in ignored]


def block_props(block, res):
    """Face strengths {label: (phi, c)} as limit_equilibrium.analyse_stability builds them for the GUI run
    (kinematics.friction: facet > set_props > global phi, c, U38; no Barton-Bandis, as gui_stability)."""
    p = res["params"]
    return {f["label"]: kinematics.friction(f, None, res["disc"], res.get("set_props"), (p["phi"], p["c"]))
            for f in le.contact_faces(block)}


def _price_text(row):
    if row["price_status"] == "user":
        return f"user {row['date']}".strip()
    if row["price_status"] == "indicative":
        return f"indicative {row['date']} {row['source_url']}"
    return "none"


def catalogue_values(row):
    """Catalogue table row (CAT_COLUMNS): price shown with its currency, status with date and source (U30)."""
    price = row["unit_price_per_m"]
    return (row["type"], row["maker"], f"{row['diameter_mm']:g}",
            "-" if math.isnan(row["yield_kN"]) else f"{row['yield_kN']:g}",
            "-" if math.isnan(price) else f"{price:g} {row['currency']}", _price_text(row))


def set_user_price(user_rows, cat_row, price_text, today=None):
    """User rows (bolt_catalogue user file, text cells) with the price of cat_row's bar set (EUR / m, dated today)
    or, for an empty text, removed (a user row left with no other value is dropped). ValueError("price")."""
    price = _number({"price": price_text}, "price", 0, blank=True)
    key = bc._key(cat_row)
    rows = [dict(r) for r in user_rows]
    mine = next((r for r in rows if bc._key(r) == key), None)
    if mine is None:
        mine = dict.fromkeys(bc.COLUMNS, "")
        mine.update(type=cat_row["type"], maker=cat_row["maker"], diameter_mm=f"{cat_row['diameter_mm']:g}")
        rows.append(mine)
    if price is None:
        mine.update(unit_price_per_m="", date="")
        if not any(mine[c] for c in bc.COLUMNS if c not in ("type", "maker", "diameter_mm", "currency")):
            rows.remove(mine)
    else:
        mine.update(unit_price_per_m=f"{price:g}", currency="EUR",
                    date=today or datetime.date.today().isoformat())
    return rows


def quote_items(results, maker):
    """Quote request items for one maker: per block its best fitting option of that maker's bars (so each maker
    can be asked for the whole job), summed per bar (type, diameter) -> list of dict(type, diameter_mm, metres,
    count) for bolt_catalogue.quote_request."""
    items = {}
    for opts in results.values():
        o = next((o for o in opts if o["ok"] and o["maker"] == maker), None)
        if o is not None:
            it = items.setdefault((o["type"], o["diameter_mm"]),
                                  dict(type=o["type"], diameter_mm=o["diameter_mm"], metres=0.0, count=0))
            it["metres"] += o["total_length_m"]
            it["count"] += o["n"]
    return list(items.values())


def volume_values(vrow):
    """Result table row (RESULT_COLUMNS) from a support_export.volume_rows dict."""
    if not vrow["n"]:
        return (vrow["id"], vrow["status"], f"{vrow['FS_before']:.2f}", 0, "-", "-", "-", "-", vrow.get("note", ""))
    cost = vrow["cost_eur"]
    warn = "; ".join(w for w in (vrow["note"], "no price" if math.isnan(cost) else "") if w)
    return (vrow["id"], vrow["status"], f"{vrow['FS_before']:.2f} > {vrow['FS_after']:.2f}", vrow["n"],
            f"{vrow['type']} {vrow['maker']} {vrow['diameter_mm']:g}",
            f"{vrow['trend']:.0f}/{vrow['plunge']:.0f}", f"{vrow['total_length_m']:.1f}",
            "-" if math.isnan(cost) else f"{cost:.0f}", warn)


def group_name(cloud):
    return f"Support - {cloud.getName()}"


class _SupportMixin:
    def _refresh_menu_language(self):
        super()._refresh_menu_language()  # main_gui hook: Support is Tools index 10
        try:
            self.tools_menu.entryconfig(10, label=self.tr("support.menu"))
        except Exception:
            pass

    def open_support_tool(self):
        cloud = self.get_selected_cloud()
        if cloud is None:
            return
        win = tk.Toplevel(self.root)
        win.title(self.tr("support.title"))
        win.transient(self.root)
        self.support_window, self.support_cloud = win, cloud
        prev = getattr(self, "support_raw", None) or DEFAULTS
        v = {k: tk.StringVar(value=prev.get(k, d)) for k, d in DEFAULTS.items()}
        em = tkfont.nametofont("TkDefaultFont").measure("0")  # widths in characters (CLAUDE.md: font-relative UI)
        tk.Label(win, text=self.tr("support.note"), fg="#555555", wraplength=80 * em, justify=tk.LEFT
                 ).pack(fill=tk.X, padx=8, pady=(6, 0))

        cat = ttk.LabelFrame(win, text=" " + self.tr("support.catalogue") + " ")
        cat.pack(fill=tk.BOTH, expand=True, padx=8, pady=4)
        tree = ttk.Treeview(cat, columns=CAT_COLUMNS, show="headings", height=6)
        for col, chars in zip(CAT_COLUMNS, (30, 12, 6, 7, 10, 30)):
            tree.heading(col, text=self.tr(f"support.col_{col}"))
            tree.column(col, width=chars * em, anchor="w" if col in ("type", "price_status") else "center")
        tree.grid(row=0, column=0, columnspan=4, sticky="nsew", padx=4, pady=2)
        cat.columnconfigure(3, weight=1)
        cat.rowconfigure(0, weight=1)
        self.support_cat_tree = tree
        price = tk.StringVar()
        tk.Label(cat, text=self.tr("support.price")).grid(row=1, column=0, sticky="w", padx=6)
        tk.Entry(cat, textvariable=price, width=10).grid(row=1, column=1, sticky="w", padx=4)
        tk.Button(cat, text=self.tr("support.set_price"), command=lambda: self._set_support_price(price.get())
                  ).grid(row=1, column=2, padx=6, pady=4)
        tk.Button(cat, text=self.tr("support.quote"), command=self._support_quote
                  ).grid(row=1, column=3, sticky="w", padx=6, pady=4)
        self._load_support_catalogue()

        settings = ttk.LabelFrame(win, text=" " + self.tr("support.settings") + " ")
        settings.pack(fill=tk.X, padx=8, pady=4)
        for i, (key, label) in enumerate(ENTRIES):
            r, c = i // 3, (i % 3) * 2
            tk.Label(settings, text=self.tr(label)).grid(row=r, column=c, sticky="w", padx=6, pady=2)
            tk.Entry(settings, textvariable=v[key], width=8 if key != "type_text" else 16
                     ).grid(row=r, column=c + 1, sticky="w", padx=4)
        r = len(ENTRIES) // 3 + 1
        tk.Label(settings, text=self.tr("support.rock")).grid(row=r, column=0, sticky="w", padx=6)
        combo = ttk.Combobox(settings, textvariable=v["rock"], values=list(bd.BOND_ULT_KPA), state="readonly", width=18)
        combo.grid(row=r, column=1, columnspan=2, sticky="w", padx=4)
        combo.bind("<<ComboboxSelected>>", lambda _e: v["tau"].set(f"{bd.BOND_ULT_KPA[v['rock'].get()]:.0f}"))
        tk.Label(settings, text=self.tr("support.goal")).grid(row=r, column=3, sticky="e", padx=6)
        for c, value in enumerate(("cost", "length"), 4):
            tk.Radiobutton(settings, text=self.tr(f"support.goal_{value}"), variable=v["goal"], value=value
                           ).grid(row=r, column=c, sticky="w")
        tk.Checkbutton(settings, text=self.tr("support.bond_for_force"), variable=v["bond_for"], onvalue="force",
                       offvalue="bar").grid(row=r + 1, column=0, columnspan=6, sticky="w", padx=6, pady=2)

        buttons = tk.Frame(win)
        buttons.pack(fill=tk.X, padx=8)
        run = tk.Button(buttons, text=self.tr("support.design"), bg="#d1e7dd", width=16,
                        command=lambda: self._run_support({k: x.get() for k, x in v.items()}))
        run.pack(side=tk.LEFT, pady=6)
        tk.Button(buttons, text=self.tr("support.export"), width=16, command=self._export_support
                  ).pack(side=tk.LEFT, padx=8, pady=6)
        run.focus_set()
        frame = tk.Frame(win)
        frame.pack(fill=tk.BOTH, expand=True, padx=8, pady=(0, 8))
        res = ttk.Treeview(frame, columns=RESULT_COLUMNS, show="headings", height=6)
        for col, chars in zip(RESULT_COLUMNS, (5, 9, 12, 5, 34, 8, 9, 8, 30)):
            res.heading(col, text=self.tr(f"support.col_{col}"))
            res.column(col, width=chars * em, anchor="w" if col in ("bar", "warning") else "center")
        res.pack(fill=tk.BOTH, expand=True)
        self.support_tree = res
        self._fill_support_results()

    def _load_support_catalogue(self):
        try:
            self.support_catalogue = bc.load_catalogue()
        except (OSError, ValueError, csv.Error) as exc:  # unreadable user file: shipped bars only, file untouched
            self.log(self.tr("support.error", error=exc))
            self.support_catalogue = bc.load_catalogue(user="")
        tree = self.support_cat_tree
        sel = tree.selection()
        tree.delete(*tree.get_children())
        for i, row in enumerate(self.support_catalogue):
            tree.insert("", tk.END, iid=str(i), values=catalogue_values(row))
        keep = [i for i in sel if tree.exists(i)] or tree.get_children()[:1]
        tree.selection_set(keep)

    def _selected_bar(self):
        sel = self.support_cat_tree.selection()
        return self.support_catalogue[int(sel[0])] if sel else None

    def _set_support_price(self, text):
        row = self._selected_bar()
        if row is None:
            return
        path = bc.user_path()
        try:
            rows = bc._read(path) if os.path.exists(path) else []
        except (OSError, ValueError, csv.Error) as exc:  # never rewrite a user file we could not read (data loss)
            messagebox.showerror(self.tr("support.title"), self.tr("support.error", error=exc), parent=self.support_window)
            return
        try:
            bc.save_user_rows(set_user_price(rows, row, text), path)
        except ValueError:
            messagebox.showerror(self.tr("support.title"), self.tr("support.bad_value", field=self.tr("support.price")),
                                 parent=self.support_window)
            return
        except OSError as exc:
            messagebox.showerror(self.tr("support.title"), self.tr("support.error", error=exc), parent=self.support_window)
            return
        self._load_support_catalogue()
        self.log(self.tr("support.price_saved", path=path))

    def _support_quote(self):
        row, res = self._selected_bar(), getattr(self, "support_result", None)
        items = quote_items(res["results"], row["maker"]) if row is not None and res else []
        if not items:
            self.log(self.tr("support.no_quote"))
            return
        text = bc.quote_request(row["maker"], items, project=self.support_cloud.getName())
        top = tk.Toplevel(self.support_window)
        top.title(self.tr("support.quote"))
        box = tk.Text(top, width=90, height=min(30, text.count("\n") + 2), wrap=tk.WORD)
        box.insert("1.0", text)
        box.pack(fill=tk.BOTH, expand=True, padx=6, pady=6)

        def save():
            path = filedialog.asksaveasfilename(parent=top, defaultextension=".txt", filetypes=[("Text", "*.txt")],
                                                initialfile=f"quote_{row['maker']}.txt")
            if path:
                try:
                    with open(path, "w", encoding="utf-8") as f:
                        f.write(box.get("1.0", "end-1c"))
                except OSError as exc:
                    messagebox.showerror(self.tr("support.title"), self.tr("support.error", error=exc), parent=top)
                    return
                self.log(self.tr("support.quote_saved", path=path))
        tk.Button(top, text=self.tr("support.save_txt"), command=save).pack(pady=(0, 6))

    def _fill_support_results(self):
        tree, res = self.support_tree, getattr(self, "support_result", None)
        tree.delete(*tree.get_children())
        if res and res["cloud_id"] == self.support_cloud.getUniqueID():
            for vrow in support_export.volume_rows(res["results"], res["rows"]):
                tree.insert("", tk.END, values=volume_values(vrow))

    def _run_support(self, raw):
        from gui_progress import DSEProgressDialog
        title, cloud, win = self.tr("support.title"), self.support_cloud, self.support_window
        try:
            p = parse_params(raw)
        except ValueError as e:
            messagebox.showerror(title, self.tr("support.bad_value", field=self.tr(LABELS[e.args[0]])), parent=win)
            return
        self.support_raw = raw
        kin = getattr(self, "kinematics_result", None)
        rows = support_rows(kin, cloud.getUniqueID())
        if not rows:
            self.log(self.tr("support.no_rows"))
            messagebox.showinfo(title, self.tr("support.no_rows"), parent=win)
            return
        st = getattr(self, "stability_result", None)
        params = st["params"] if st and st["cloud_id"] == kin["cloud_id"] else None
        by_id = {b["id"]: b for b in kin["blocks"]}
        dlg, results = None, {}
        try:
            dlg = DSEProgressDialog(self.root, title)
            dlg.lbl_title.config(text=self.tr("support.progress"))
            for i, r in enumerate(rows):
                if dlg.update_progress(100 * i / len(rows), f"{i}/{len(rows)}") is False:
                    break
                b = by_id[r["id"]]
                results[r["id"]] = bd.design_block(b, r, block_props(b, kin), self.support_catalogue, params,
                                                   p["bolt"], p["goal"], p["diameter_mm"], p["type_text"])
        except Exception as exc:
            LOG.exception("support")
            self.log(self.tr("support.error", error=exc))
            messagebox.showerror(title, self.tr("support.error", error=exc), parent=win)
            return
        finally:
            if dlg is not None:
                dlg.close()
        rows = [r for r in rows if r["id"] in results]
        self.support_result = dict(results=results, rows=rows, cloud_id=cloud.getUniqueID())
        self._fill_support_results()
        best = support_export.best(results)
        ok = [o for o in best.values() if o is not None and o["ok"]]
        self.log(self.tr("support.done", blocks=len(rows), ok=len(ok), bolts=sum(o["n"] for o in ok),
                         length=f"{sum(o['total_length_m'] for o in ok):.1f}"))
        try:
            self._paint_support(cloud, best)
        except Exception as exc:  # the table and the export stay usable
            LOG.exception("support CloudCompare output")
            self.log(self.tr("support.error", error=exc))

    def _paint_support(self, cloud, best):
        """Bolt lines as open polylines (head -> end of bond) in the root group "Support - <cloud>", one sub-group
        per block; an earlier group of that name is removed first (as kinematics_cc.paint)."""
        import pycc  # type: ignore
        cc = pycc.GetInstance()
        root, name = cc.dbRootObject(), group_name(cloud)
        for i in reversed(range(root.getChildrenNumber())):
            if root.getChild(i).getName() == name:
                cc.removeFromDB(root.getChild(i))
        best = {bid: o for bid, o in best.items() if o is not None and o["ok"]}
        if not best:  # s76: no option fits -> no empty group (the old one is still removed)
            cc.updateUI()
            cc.redrawAll()
            return
        group = pycc.ccHObject(name)
        for bid, o in best.items():
            sub = pycc.ccHObject(f"Block {bid}")
            group.addChild(sub)
            for k, (h, e) in enumerate(zip(o["heads"], o["ends"]), 1):
                P = np.array([h, e], float)
                vertices = pycc.ccPointCloud(P[:, 0], P[:, 1], P[:, 2])
                line = pycc.ccPolyline(vertices)
                line.addPointIndex(0, 2)
                line.setClosed(False)
                line.addChild(vertices)
                line.setName(f"Bolt {k} {o['lengths'][k - 1]:.1f} m")
                if hasattr(pycc, "Rgb"):
                    line.setColor(pycc.Rgb(200, 30, 30))
                    line.showColors(True)
                sub.addChild(line)
        cc.addToDB(group)
        cc.updateUI()
        cc.redrawAll()

    def _export_support(self):
        res = getattr(self, "support_result", None)
        if not res:
            self.log(self.tr("support.no_rows"))
            return
        folder = filedialog.askdirectory(parent=self.support_window)
        if not folder:
            return
        try:
            paths = support_export.export_support(folder, res["results"], res["rows"])
        except Exception as exc:  # OSError or ezdxf missing
            messagebox.showerror(self.tr("support.title"), self.tr("support.error", error=exc),
                                 parent=self.support_window)
            return
        self.log(self.tr("support.export_done", count=len(paths), path=folder))
