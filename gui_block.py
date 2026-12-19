# -*- coding: utf-8 -*-
"""1d Block window (dev/DESIGN_1d.md slice 1d-a): the characteristics of one block of the Kinematics run, opened by
the Kinematics window's 'Show selected' button (block mesh selected in CloudCompare) or a double-click on a table
row. Data: block_view.block_summary. The front view comes with slice 1d-b.
"""

import logging
import tkinter as tk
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
    tree.pack(fill=tk.BOTH, expand=True, padx=8, pady=8)
    parents = {}
    for group, key, value in rows:
        if group not in parents:
            parents[group] = tree.insert("", tk.END, text=app.tr(f"block.{group}"), open=True)
        tree.insert(parents[group], tk.END, text=app.tr(f"block.{key}"), values=(value,))
    app.block_window = win
    return win
