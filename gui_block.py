# -*- coding: utf-8 -*-
"""1d Block window (dev/DESIGN_1d.md slice 1d-a): the characteristics of one block of the Kinematics run, opened by
the Kinematics window's 'Show selected' button (block mesh selected in CloudCompare) or a double-click on a table
row. Data: block_view.block_summary. Slice 1d-b: front view on the right (camera along the main free-face normal,
into the slope; joint faces in their set colour, ground points transparent), block_view.view_basis / face_polygons_2d.
"""

import logging
import tkinter as tk

import numpy as np
from tkinter import font as tkfont, ttk

import block_view

LOG = logging.getLogger(__name__)


def selected_block_id(entities, block_ids):
    """First selected entity named "Block <id> ..." inside a "Kinematics blocks - <cloud>" group whose id is in
    block_ids -> id, else None (pure: entities only need getName / getParent)."""
    for e in entities:
        bid = block_view.block_id(e.getName())
        parent = e.getParent() if hasattr(e, "getParent") else None
        if bid in block_ids and parent is not None and str(parent.getName()).startswith("Kinematics blocks - "):
            return bid
    return None


def show_selected(app):
    res = getattr(app, "kinematics_result", None)
    if not res:
        app.log(app.tr("block.none_selected"))
        return
    try:
        import pycc  # type: ignore
        entities = list(pycc.GetInstance().getSelectedEntities())
    except Exception as exc:  # outside CloudCompare or an older runtime
        LOG.exception("block pick")
        app.log(app.tr("block.none_selected") + f" ({exc})")
        return
    bid = selected_block_id(entities, {b["id"] for b in res["blocks"]})
    if bid is None:
        app.log(app.tr("block.none_selected"))
        return
    open_window(app, bid)


def open_window(app, bid):
    res = getattr(app, "kinematics_result", None)
    if not res or all(b["id"] != bid for b in res["blocks"]):
        return
    rows = block_view.block_summary(bid, res, getattr(app, "support_result", None), getattr(app, "rockfall_result", None))
    win = tk.Toplevel(app.root)
    win.title(app.tr("block.title", id=bid))
    win.transient(app.root)
    tree = ttk.Treeview(win, columns=("value",), show="tree headings", height=min(30, len(rows) + 5))
    tree.heading("#0", text=app.tr("block.item"))
    tree.heading("value", text=app.tr("block.value"))
    em = tkfont.nametofont("TkDefaultFont").measure("0")  # widths in characters (CLAUDE.md: font-relative UI)
    tree.column("#0", width=28 * em)
    tree.column("value", width=48 * em)
    tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=8, pady=8)
    parents = {}
    for group, key, value in rows:
        if group not in parents:
            parents[group] = tree.insert("", tk.END, text=app.tr(f"block.{group}"), open=True)
        tree.insert(parents[group], tk.END, text=app.tr(f"block.{key}"), values=(value,))
    try:
        front_view(app, win, res, bid)
    except Exception:  # the summary stays usable when the drawing fails
        LOG.exception("block front view")
    app.block_window = win
    return win


def _cloud_points(app, cloud_id):
    """Points of the Kinematics run's cloud (DSEPy's adopted cloud with the same unique id), else None."""
    cloud = app.get_selected_cloud(verbose=False) if hasattr(app, "get_selected_cloud") else None
    if cloud is None or cloud.getUniqueID() != cloud_id:
        return None
    return cloud.points()


def front_view(app, win, res, bid):
    """Matplotlib front view of block bid in win (right of the summary)."""
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch, Polygon

    block = next(b for b in res["blocks"] if b["id"] == bid)
    basis = block_view.view_basis(block)
    set_ids = (res.get("disc") or {}).get("set_ids")
    faces = block_view.face_polygons_2d(block, basis, set_ids)
    h = 0.5 * win.winfo_screenheight() / 90.0  # inches at dpi 90: ~50 % of the screen height (CLAUDE.md UI)
    fig = Figure(figsize=(h, h), dpi=90)
    ax = fig.add_subplot(111)
    xy = np.vstack([f["xy"] for f in faces])
    size = float(np.ptp(xy, axis=0).max())
    pts = _cloud_points(app, res.get("cloud_id"))
    if pts is not None:
        g = block_view.ground_points(pts, basis, 1.5 * size)
        ax.scatter(g[:, 0], g[:, 1], s=1, c="0.4", alpha=0.15, linewidths=0, zorder=0)
    sets = {}
    for z, f in enumerate(faces, start=1):
        joint = f["label"] >= 0
        colour = block_view.set_colour(f["set"]) if joint else "none"
        ax.add_patch(Polygon(f["xy"], closed=True, facecolor=colour, alpha=0.5 if joint else 1.0, zorder=z))
        ax.add_patch(Polygon(f["xy"], closed=True, fill=False, edgecolor="k", lw=1.0, zorder=z))
        if joint and f["set"] is not None:
            sets[f["set"]] = colour
    pad = 0.6 * size
    lo, hi = xy.min(axis=0) - pad, xy.max(axis=0) + pad
    ax.set_xlim(lo[0], hi[0])
    ax.set_ylim(lo[1], hi[1])
    ax.set_aspect("equal")
    ax.set_xlabel("m")
    ax.set_title(app.tr("block.front_view"))
    if sets:
        ax.legend(handles=[Patch(facecolor=c, alpha=0.5, edgecolor="k", label=f"J{s}") for s, c in sorted(sets.items())],
                  loc="upper right", fontsize="small")
    fig.tight_layout()
    canvas = FigureCanvasTkAgg(fig, master=win)
    canvas.get_tk_widget().pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=(0, 8), pady=8)
    canvas.draw()
    win.block_figure = fig
    return fig
