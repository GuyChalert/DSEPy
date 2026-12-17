# -*- coding: utf-8 -*-
"""E3g volume plot of a stored Kinematics run (dev/DESIGN_E3.md 5: "frequency + cumulative frequency of volume,
filters on set / mechanism / ignored / range"), opened from the Kinematics window ("Volume plot..." button).

Bars = number of blocks per volume bin, line = cumulative % of the filtered blocks (count). Bins are
log-spaced (block volumes span several orders of magnitude): own choice (to confirm, U154), 10 bins per run
range. Pure parts (filter_volumes, histogram) have no Tk and are unit tested (tests/test_stereogram.py).
"""

import numpy as np


def filter_volumes(res, sets=None, mechanisms=None, include_ignored=False, vmin=None, vmax=None):
    """Volumes (m3) of the rows of a stored run that pass the filters. sets / mechanisms: collections or None
    (= all); a block passes the set filter when it has a face on any chosen set; vmin / vmax inclusive or None."""
    out = []
    for r in res["rows"]:
        v = r["volume"]
        if ((include_ignored or r["id"] not in res.get("ignored", ())) and
                (sets is None or {int(s) for s in r["sets"]} & set(sets)) and
                (mechanisms is None or r["mechanism"] in mechanisms) and
                (vmin is None or v >= vmin) and (vmax is None or v <= vmax)):
            out.append(v)
    return np.asarray(out, float)


def histogram(volumes, bins=10):
    """(edges, counts, cumulative % at the right edges) on log-spaced edges; one volume -> one bin around it.
    Empty input -> None."""
    v = np.asarray(volumes, float)
    v = v[v > 0]
    if not v.size:
        return None
    lo, hi = v.min(), v.max()
    if hi <= lo * (1 + 1e-12):
        lo, hi = lo / 1.5, hi * 1.5
    edges = np.geomspace(lo, hi, bins + 1)
    counts, _ = np.histogram(v, edges)
    return edges, counts, 100.0 * np.cumsum(counts) / v.size


def _number(text):
    text = str(text).strip().replace(",", ".")
    if not text:
        return None
    v = float(text)  # ValueError to the caller
    if not np.isfinite(v) or v < 0:
        raise ValueError(text)
    return v


def open_window(app):
    """Toplevel of the Kinematics window: mechanism / set check boxes, include ignored, min / max volume, the
    plot below. One at a time; refresh(app) redraws after a run."""
    import tkinter as tk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.figure import Figure
    from tkinter import messagebox

    old = getattr(app, "volume_plot_window", None)
    if old is not None and old.winfo_exists():
        old.lift()
        return
    win = tk.Toplevel(app.kinematics_window)
    win.title(app.tr("volplot.title"))
    win.transient(app.kinematics_window)
    app.volume_plot_window = win
    bar = tk.Frame(win)
    bar.pack(fill=tk.X, padx=8, pady=6)
    note = tk.Label(win, anchor="w")
    note.pack(fill=tk.X, padx=8)
    h = 0.45 * win.winfo_screenheight() / 90.0  # inches at dpi 90 (CLAUDE.md: screen-relative UI)
    fig = Figure(figsize=(1.6 * h, h), dpi=90)
    ax = fig.add_subplot(111)
    ax2 = ax.twinx()
    canvas = FigureCanvasTkAgg(fig, master=win)
    canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
    state = {}

    def build():
        """(Re)build the check boxes from the current run (mechanisms and sets present)."""
        for w in bar.winfo_children():
            w.destroy()
        res = getattr(app, "kinematics_result", None) or dict(rows=[])
        mechs = sorted({r["mechanism"] for r in res["rows"]})
        sets = sorted({int(s) for r in res["rows"] for s in r["sets"]})
        old = {k: {i: x.get() for i, x in state.get(k, {}).items()} for k in ("mech", "sets")}  # keep ticks on refresh
        state.update(mech={m: tk.BooleanVar(value=old["mech"].get(m, True)) for m in mechs},
                     sets={s: tk.BooleanVar(value=old["sets"].get(s, True)) for s in sets},
                     ignored=state.get("ignored") or tk.BooleanVar(value=False),
                     vmin=state.get("vmin") or tk.StringVar(), vmax=state.get("vmax") or tk.StringVar())
        for row, (label, items, name) in enumerate((("volplot.mechanisms", mechs, app._kinematics_word),
                                                    ("volplot.sets", sets, lambda s: f"J{s}"))):
            tk.Label(bar, text=app.tr(label)).grid(row=row, column=0, sticky="w", padx=(0, 6))
            key = "mech" if row == 0 else "sets"
            for c, it in enumerate(items, 1):
                tk.Checkbutton(bar, text=name(it), variable=state[key][it], command=redraw).grid(row=row, column=c, sticky="w")
        tk.Checkbutton(bar, text=app.tr("volplot.include_ignored"), variable=state["ignored"], command=redraw
                       ).grid(row=2, column=0, columnspan=2, sticky="w")
        for c, (k, label) in enumerate((("vmin", "volplot.min"), ("vmax", "volplot.max"))):
            tk.Label(bar, text=app.tr(label)).grid(row=2, column=2 + 2 * c, sticky="e", padx=(8, 2))
            e = tk.Entry(bar, textvariable=state[k], width=8)
            e.grid(row=2, column=3 + 2 * c, sticky="w")
            e.bind("<Return>", lambda _e: redraw())
        tk.Button(bar, text=app.tr("stereogram.redraw"), command=redraw).grid(row=2, column=6, padx=8)

    def redraw():
        res = getattr(app, "kinematics_result", None)
        try:
            vmin, vmax = _number(state["vmin"].get()), _number(state["vmax"].get())
        except ValueError:
            messagebox.showerror(app.tr("volplot.title"), app.tr("kinematics.bad_value", field=app.tr("volplot.min")
                                 + " / " + app.tr("volplot.max")), parent=win)
            return
        ax.clear()
        ax2.clear()
        v = np.empty(0) if not res else filter_volumes(
            res, [s for s, x in state["sets"].items() if x.get()], [m for m, x in state["mech"].items() if x.get()],
            state["ignored"].get(), vmin, vmax)
        hist = histogram(v)
        if hist is None:
            note.config(text=app.tr("stereogram.empty") if not res else app.tr("volplot.empty"))
        else:
            edges, counts, cum = hist
            note.config(text=app.tr("volplot.summary", count=len(v), volume=f"{v.sum():.4g}"))
            ax.bar(edges[:-1], counts, width=np.diff(edges), align="edge", color="#9ecae1", edgecolor="#3182bd")
            ax.set_xscale("log")
            ax2.plot(edges[1:], cum, "o-", color="#d62728", ms=4)
            ax2.set_ylim(0, 105)
            ax.set_xlabel(app.tr("kinematics.col_volume"))
            ax.set_ylabel(app.tr("keyblocks.col_n"))
            ax2.set_ylabel(app.tr("volplot.cumulative"))
        fig.tight_layout()
        canvas.draw_idle()

    def refresh():
        build()
        redraw()

    win.refresh = refresh
    win.bind("<Escape>", lambda _e: win.destroy())
    refresh()


def refresh(app):
    """Rebuild an open volume plot after a run / recompute / ignore toggle."""
    win = getattr(app, "volume_plot_window", None)
    if win is not None and win.winfo_exists():
        win.refresh()
