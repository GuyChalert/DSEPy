# -*- coding: utf-8 -*-
"""E3g stereogram of a stored Kinematics run (SPEC E3/E4, dev/DESIGN_E3.md 5 and item 7), opened from the
Kinematics window ("Stereogram..." button, no main_gui hook).

Lower-hemisphere pole plot on the upstream net (stereonet.draw_stereonet, f_clar2cart, the main window's projection):
f_clar2cart(dipdir, dip) puts the pole of a plane north-up (upstream labels "0=S": the pole of a plane dipping
north lies south). Drawn: mean pole + great circle per set (keyblock.set_orientations), slope face (Kinematics
free face) great circle + pole, friction cone, planar sliding and flexural toppling zones, and the poles of the
joint faces of the blocks (ignored ones left out) coloured by their E4 key-block class.

Zones in pole space, same tests as kinematics.py (sources there: Dips v8 help [DipsP] / [DipsT], Eberhardt
EOSC 433 [L4] slide 17 after Wyllie & Mah 2004; Markland 1972, Goodman 1989 [V]):
- friction cone: poles of planes dipping phi = small circle at angle phi from the centre (planes with poles
  outside it dip more than phi);
- planar sliding (kinematics.markland_planar): |dipdir - dipdir_f| <= lam and phi < dip < apparent dip of the
  face along dipdir (daylight envelope);
- flexural toppling (kinematics.flexural_toppling): |dipdir - (dipdir_f + 180)| <= lam_t and
  dip >= 90 - (dip_f - phi).
Lateral limits lam 20 deg (planar) / lam_t 10 deg (toppling): user answers U38 and U112 (2026-12-17), kinematics
LAMBDA_DEFAULT / LAMBDA_TOPPLING, user-editable here. No wedge zone: on a pole plot wedges need intersection
lines (Dips intersection mode); not drawn (U153). Pure parts (parse_lams, line_xy, great_circle, zones,
stereogram_data) have no Tk and are unit tested (tests/test_stereogram.py).
"""

import numpy as np

import keyblock
import block_view
import kinematics
import stereonet

CLASS_COLOURS = {"key block": "#d62728", "potential key block": "#ff7f0e", "rotation": "#9467bd"}  # others grey (E4 classes)
GREY = "#9e9e9e"


def parse_lams(raw):
    """{'lam', 'lam_t'} strings -> (lam, lam_t) in [0, 90] deg; ValueError(key) on a bad field."""
    out = []
    for key in ("lam", "lam_t"):
        try:
            v = float(str(raw.get(key, "")).strip().replace(",", "."))
        except ValueError:
            raise ValueError(key) from None
        if not 0.0 <= v <= 90.0:  # also rejects NaN
            raise ValueError(key)
        out.append(v)
    return tuple(out)


def pole_xy(dip, dipdir, projection="Equal-angle"):
    """Net position of the pole of plane(s) (dip, dipdir) (upstream f_clar2cart)."""
    return stereonet.f_clar2cart(dipdir, dip, projection)


def line_xy(trend, plunge, projection="Equal-angle"):
    """Net position of line(s) (trend, plunge down): the pole of the plane dipping 90 - plunge toward trend + 180."""
    return stereonet.f_clar2cart(np.asarray(trend, float) + 180.0, 90.0 - np.asarray(plunge, float), projection)


def great_circle(dip, dipdir, projection="Equal-angle", n=91):
    """Great circle of plane (dip, dipdir): its lines, trend dipdir +- 90, plunge = apparent dip
    (tan p = tan dip cos(trend - dipdir), kinematics.apparent_dip)."""
    t = np.linspace(dipdir - 90.0, dipdir + 90.0, n)
    p = np.degrees(np.arctan(np.tan(np.radians(dip)) * np.cos(np.radians(t - dipdir))))
    return line_xy(t, np.clip(p, 0.0, 90.0), projection)


def friction_cone(phi, projection="Equal-angle", n=121):
    return pole_xy(np.full(n, phi), np.linspace(0.0, 360.0, n), projection)


def planar_zone(face, phi, lam, projection="Equal-angle", n=41):
    """Closed (x, y) outline of the planar sliding pole zone, None when empty (face dip <= phi)."""
    a = np.linspace(face[1] - lam, face[1] + lam, n)
    top = np.degrees(np.arctan(np.tan(np.radians(face[0])) * np.cos(np.radians(a - face[1]))))
    if top.max() <= phi:
        return None
    top = np.maximum(top, phi)
    return pole_xy(np.r_[np.full(n, phi), top[::-1]], np.r_[a, a[::-1]], projection)


def toppling_zone(face, phi, lam_t, projection="Equal-angle", n=41):
    """Closed (x, y) outline of the flexural toppling pole zone, None when empty (face dip <= phi)."""
    lo = 90.0 - (face[0] - phi)
    if lo >= 90.0:
        return None
    a = np.linspace(face[1] + 180.0 - lam_t, face[1] + 180.0 + lam_t, n)
    return pole_xy(np.r_[np.full(n, lo), np.full(n, 90.0)], np.r_[a, a[::-1]], projection)


def stereogram_data(res, lam=kinematics.LAMBDA_DEFAULT, lam_t=kinematics.LAMBDA_TOPPLING, projection="Equal-angle"):
    """Everything to draw from a stored Kinematics result (gui_kinematics: blocks, rows, ignored, disc, params,
    set_props, face, kb). Sets: {id: dict(dip, dipdir, phi, xy, circle, planar, toppling)} with the Markland flags
    of the set plane under the face; blocks: {class: (x, y)} poles of the joint faces of not-ignored blocks."""
    phi = res["params"]["phi"]
    face = res.get("face")
    sets = {}
    for s, (dip, dipdir, sphi) in keyblock.set_orientations(res["disc"], res.get("set_props"), phi).items():
        flags = (kinematics.markland_planar(face, (dip, dipdir), sphi, lam),
                 kinematics.flexural_toppling(face, (dip, dipdir), sphi, lam_t)) if face is not None else (False, False)
        sets[s] = dict(dip=dip, dipdir=dipdir, phi=sphi, xy=pole_xy(dip, dipdir, projection),
                       circle=great_circle(dip, dipdir, projection), planar=flags[0], toppling=flags[1])
    checked = (res.get("kb") or {}).get("checked", {})
    normals = {}
    for b in res["blocks"]:
        if b["id"] in res.get("ignored", ()):
            continue
        cls = checked.get(b["id"], {}).get("cls", "unknown")
        m = [f["m"] for f in kinematics.contact_faces(b)]
        if m:  # no joint face -> nothing to plot (an empty class would break f_vnorm2clar_v02)
            normals.setdefault(cls, []).extend(m)
    blocks = {}
    for cls, m in normals.items():
        dipdir, dip = stereonet.f_vnorm2clar_v02(np.asarray(m, float))
        blocks[cls] = pole_xy(dip, dipdir, projection)
    out = dict(sets=sets, blocks=blocks, face=face, phi=phi, lam=lam, lam_t=lam_t,
               friction=friction_cone(phi, projection), planar=None, toppling=None)
    if face is not None:
        out.update(face_xy=pole_xy(*face, projection), face_circle=great_circle(*face, projection),
                   planar=planar_zone(face, phi, lam, projection), toppling=toppling_zone(face, phi, lam_t, projection))
    return out


def draw(ax, data, tr, word, projection="Equal-angle"):
    """Draw stereogram_data on a matplotlib axis; tr(key, **kw) / word(w) translate (gui_kinematics)."""
    ax.clear()
    stereonet.draw_stereonet(ax, projection=projection, labeled=1)
    for key, colour, lam in (("planar", "#d62728", data["lam"]), ("toppling", "#1f77b4", data["lam_t"])):
        if data[key] is not None:
            ax.fill(*data[key], color=colour, alpha=0.18, lw=1, zorder=3,
                    label=tr(f"stereogram.{key}_zone", lam=f"{lam:g}"))
    ax.plot(*data["friction"], "--", color="#2ca02c", lw=1.2, zorder=4,
            label=tr("stereogram.friction", phi=f"{data['phi']:g}"))
    for cls, (x, y) in sorted(data["blocks"].items()):
        ax.scatter(x, y, s=10, color=CLASS_COLOURS.get(cls, GREY), alpha=0.7, edgecolors="none", zorder=5,
                   label=tr("stereogram.block_poles", cls=word(cls), count=len(x)))
    if data["face"] is not None:
        face = "{:.0f}/{:03.0f}".format(*data["face"])
        ax.plot(*data["face_circle"], "k-", lw=2.2, zorder=8, label=tr("stereogram.face", face=face))
        ax.plot(*data["face_xy"], "k^", ms=8, zorder=9)
    colours = [block_view.set_colour(s) for s in data["sets"]]  # main window's set colours (DESIGN_1d §3)
    for (s, d), c in zip(data["sets"].items(), colours):
        flags = [word(w) for w in ("planar", "toppling") if d[w]]
        ax.plot(*d["circle"], "-", color=c, lw=1.2, zorder=7)
        ax.plot(*d["xy"], "s", color=c, mec="k", ms=8, zorder=10,
                label=f"J{s} {d['dip']:.0f}/{d['dipdir']:03.0f}" + (f" ({', '.join(flags)})" if flags else ""))
        ax.annotate(f"J{s}", d["xy"], xytext=(5, 4), textcoords="offset points", fontsize=9, fontweight="bold", zorder=11)
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), fontsize=8, frameon=False)
    ax.set_title(tr("stereogram.plot_title", projection=projection), fontsize=10)


def open_window(app):
    """Toplevel of the Kinematics window: lam / lam_t entries (Enter or Redraw), the net below. One at a time."""
    import tkinter as tk
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
    from matplotlib.figure import Figure
    from tkinter import messagebox

    old = getattr(app, "stereogram_window", None)
    if old is not None and old.winfo_exists():
        old.lift()
        return
    win = tk.Toplevel(app.kinematics_window)
    win.title(app.tr("stereogram.title"))
    win.transient(app.kinematics_window)
    app.stereogram_window = win
    lams = getattr(app, "stereogram_lams", None) or {"lam": f"{kinematics.LAMBDA_DEFAULT:g}",
                                                     "lam_t": f"{kinematics.LAMBDA_TOPPLING:g}"}
    v = {k: tk.StringVar(value=x) for k, x in lams.items()}
    bar = tk.Frame(win)
    bar.pack(fill=tk.X, padx=8, pady=6)
    for c, (key, label) in enumerate((("lam", "stereogram.lambda"), ("lam_t", "stereogram.lambda_t"))):
        tk.Label(bar, text=app.tr(label)).grid(row=0, column=2 * c, sticky="w", padx=(6, 2))
        e = tk.Entry(bar, textvariable=v[key], width=6)
        e.grid(row=0, column=2 * c + 1, sticky="w", padx=(0, 10))
        e.bind("<Return>", lambda _e: redraw())
    tk.Button(bar, text=app.tr("stereogram.redraw"), command=lambda: redraw()).grid(row=0, column=4, padx=6)
    note = tk.Label(win, anchor="w")
    note.pack(fill=tk.X, padx=8)
    h = 0.55 * win.winfo_screenheight() / 90.0  # inches at dpi 90: net ~55 % of the screen height (CLAUDE.md UI)
    fig = Figure(figsize=(1.45 * h, h), dpi=90)
    ax = fig.add_axes([0.02, 0.04, 0.58, 0.88])
    canvas = FigureCanvasTkAgg(fig, master=win)
    canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

    def redraw():
        raw = {k: x.get() for k, x in v.items()}
        try:
            lam, lam_t = parse_lams(raw)
        except ValueError as e:
            field = app.tr({"lam": "stereogram.lambda", "lam_t": "stereogram.lambda_t"}[e.args[0]])
            messagebox.showerror(app.tr("stereogram.title"), app.tr("kinematics.bad_value", field=field), parent=win)
            return
        app.stereogram_lams = raw
        res = getattr(app, "kinematics_result", None)
        ax.clear()
        ax.axis("off")
        if not res:
            note.config(text=app.tr("stereogram.empty"))
        else:
            note.config(text="")
            proj = app._canonical_projection() if hasattr(app, "_canonical_projection") else "Equal-angle"
            draw(ax, stereogram_data(res, lam, lam_t, proj), app.tr, app._kinematics_word, proj)
        canvas.draw_idle()

    win.redraw = redraw
    win.bind("<Escape>", lambda _e: win.destroy())
    redraw()


def refresh(app):
    """Redraw an open stereogram after a run / recompute / ignore toggle."""
    win = getattr(app, "stereogram_window", None)
    if win is not None and win.winfo_exists():
        win.redraw()
