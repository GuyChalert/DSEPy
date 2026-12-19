"""Zones dialog of the Kinematics window (task 1h-b, dev/DESIGN_1h.md §1-§2).

Pure parts (parse_rows, sets_text, to_json / from_json, zone_polygons, polyline_name) are unit tested; the dialog
reads / writes the zone table in the cloud's metadata (META_KEY, saved with the CloudCompare project) and renames
the selected closed polyline to 'zone: <name>' (pycc cannot start the Trace polyline tool, s92).
"""
import json
import logging

import geo_zones
import kinematics

LOG = logging.getLogger(__name__)
META_KEY = "DSE_zones"
PREFIX = "zone:"
# (zone key, i18n label) of the numeric cells; blank = not set
CELLS = tuple((k, f"zones.{k}") for k in geo_zones.KEYS)
LIMITS = dict(gamma=(0, None), phi=(0, 90), c=(0, None), phi_r=(0, 90), jrc=(0, 20), jcs=(0, None), tau_rock=(0, None),
              ground=(0, None))  # JRC 0-20: Barton's scale (Barton & Choubey 1977, as facet_export's cap)
SET_KEYS = kinematics.ZONE_STRENGTH


def _num(text, key):
    text = str(text).strip().replace(",", ".")
    if not text:
        return None
    v = float(text)
    lo, hi = LIMITS.get(key, (None, None))
    if v != v or (lo is not None and v < lo) or (hi is not None and v > hi) or (key == "gamma" and v == 0):
        raise ValueError
    return int(v) if key == "ground" else v


def parse_sets(text):
    """'1:38/5; 2:35/; 3:///8/50000' -> {set: (phi, c, phi_r, jrc, jcs)} (SET_KEYS order, blank = not set, trailing
    blanks may be left out). ValueError on bad text."""
    out = {}
    for part in str(text).split(";"):
        if not part.strip():
            continue
        s, _, vals = part.partition(":")
        vals = vals.split("/")
        if len(vals) > len(SET_KEYS):
            raise ValueError
        vals += [""] * (len(SET_KEYS) - len(vals))
        out[int(s.strip().lstrip("Jj"))] = tuple(_num(v, k) for v, k in zip(vals, SET_KEYS))
    return out


def sets_text(sets):
    f = lambda v: "" if v is None else f"{v:g}"  # noqa: E731
    def one(vals):
        t = [f(v) for v in vals]
        while len(t) > 2 and not t[-1]:
            t.pop()
        return "/".join(t)
    return "; ".join(f"{s}:{one(v)}" for s, v in sorted(sets.items()))


def parse_rows(rows):
    """[{name, gamma, phi, c, tau_rock, ground, sets} text] -> zone dicts (blank names skipped).
    ValueError((row number from 1, i18n label key)) on a bad cell or a repeated name."""
    zones, seen = [], set()
    for i, r in enumerate(rows, 1):
        name = str(r.get("name", "")).strip()
        if not name:
            continue
        if name.lower() in seen:
            raise ValueError(i, "zones.name")
        seen.add(name.lower())
        kw = {}
        for key, label in CELLS:
            try:
                kw[key] = _num(r.get(key, ""), key)
            except ValueError:
                raise ValueError(i, label) from None
        try:
            sets = parse_sets(r.get("sets", ""))
        except ValueError:
            raise ValueError(i, "zones.sets") from None
        zones.append(geo_zones.zone(name, sets, **kw))
    return zones


def to_json(zones):
    return json.dumps([dict(z, sets={str(s): list(v) for s, v in z["sets"].items()}) for z in zones])


def from_json(text):
    """Zone dicts from META_KEY text; unreadable -> [] (logged)."""
    try:
        return [geo_zones.zone(z["name"], {int(s): tuple(v) for s, v in z.get("sets", {}).items()},
                               **{k: z.get(k) for k in geo_zones.KEYS}) for z in json.loads(text)]
    except Exception:
        LOG.exception("zones: unreadable %s metadata", META_KEY)
        return []


def row_text(z):
    """Zone dict -> dialog cell texts (inverse of parse_rows)."""
    return dict({k: "" if z[k] is None else f"{z[k]:g}" for k, _l in CELLS}, name=z["name"], sets=sets_text(z["sets"]))


def polyline_name(zone_name):
    return f"{PREFIX} {zone_name}"


def zone_polygons(found, zones):
    """found [(polyline name, vertices)] -> ([(zone position, vertices)], unmatched 'zone:' names). Only polylines
    named 'zone: <name>' count (case-insensitive), so 1i ground-class polylines never mix in."""
    pos = {z["name"].lower(): i for i, z in enumerate(zones)}
    polys, unmatched = [], []
    for n, P in found:
        n = str(n).strip()
        if not n.lower().startswith(PREFIX):
            continue
        i = pos.get(n[len(PREFIX):].strip().lower())
        (unmatched.append(n) if i is None else polys.append((i, P)))
    return polys, unmatched


def load(cloud):
    try:
        return from_json(str(cloud.getMetaData(META_KEY))) if cloud.hasMetaData(META_KEY) else []
    except Exception:
        LOG.exception("zones: metadata read")
        return []


def tag_run(app, cloud, blocks):
    """Kinematics run: tag blocks with their zone (geo_zones.tag_blocks), one log line per zone. No zones -> no-op."""
    import numpy as np
    zones = load(cloud)
    if not zones:
        return
    import pycc  # type: ignore
    import rockfall_cc
    polys, unmatched = zone_polygons(rockfall_cc.closed_polylines(pycc), zones)
    for n in unmatched:
        app.log(app.tr("zones.unmatched", name=n))
    P = np.asarray(cloud.points(), dtype=np.float64)
    P = P[:: max(1, len(P) // 200000)]  # plane fit only: a 200 k subsample is plenty
    for name, n in geo_zones.tag_blocks(blocks, zones, polys, P).items():
        app.log(app.tr("zones.count", zone=name if name is not None else app.tr("zones.outside"), count=n))


def open_window(app, cloud):
    """Zones dialog: one row per zone (name, unit weight, phi, c, bond, ground class, per-set 'set:phi/c; ...'),
    'Use selected polyline' per row, Add row, OK saves in the cloud metadata."""
    import tkinter as tk
    from tkinter import font as tkfont, messagebox
    parent = getattr(app, "kinematics_window", None) or app.root
    win = tk.Toplevel(parent)
    win.title(app.tr("zones.title"))
    win.transient(parent)
    em = tkfont.nametofont("TkDefaultFont").measure("0")
    tk.Label(win, text=app.tr("zones.note"), fg="#555555", wraplength=80 * em, justify=tk.LEFT
             ).grid(row=0, column=0, columnspan=9, sticky="w", padx=8, pady=6)
    heads = [("name", "zones.name", 16)] + [(k, lab, 8) for k, lab in CELLS] + [("sets", "zones.sets", 22)]
    for c, (_k, lab, _w) in enumerate(heads):
        tk.Label(win, text=app.tr(lab)).grid(row=1, column=c, sticky="w", padx=2)
    rows = []

    def use_selected(row):
        name = row["name"].get().strip()
        if not name:
            messagebox.showerror(app.tr("zones.title"), app.tr("zones.name_first"), parent=win)
            return
        try:
            import pycc  # type: ignore
            sel = [e for e in pycc.GetInstance().getSelectedEntities()
                   if isinstance(e, pycc.ccPolyline) and e.isClosed() and e.size() >= 3]
        except Exception as exc:
            app.log(app.tr("zones.error", error=exc))
            sel = []
        if not sel:
            messagebox.showerror(app.tr("zones.title"), app.tr("zones.no_polyline"), parent=win)
            return
        for e in sel:
            e.setName(polyline_name(name))
        app.log(app.tr("zones.assigned", count=len(sel), zone=name))

    def add(z=None):
        r = len(rows) + 2
        text = row_text(z) if z else {}
        row = {k: tk.StringVar(value=text.get(k, "")) for k, _l, _w in heads}
        for c, (k, _l, w) in enumerate(heads):
            tk.Entry(win, textvariable=row[k], width=w).grid(row=r, column=c, sticky="w", padx=2, pady=1)
        tk.Button(win, text=app.tr("zones.use_selected"), command=lambda: use_selected(row)
                  ).grid(row=r, column=len(heads), sticky="w", padx=4)
        rows.append(row)
        buttons.grid(row=r + 1, column=0, columnspan=len(heads) + 1, pady=8)

    def ok():
        try:
            zones = parse_rows([{k: v.get() for k, v in r.items()} for r in rows])
        except ValueError as e:
            messagebox.showerror(app.tr("zones.title"), app.tr("zones.bad_value", row=e.args[0],
                                                               field=app.tr(e.args[1])), parent=win)
            return
        try:
            cloud.setMetaData(META_KEY, to_json(zones))
        except Exception as exc:
            app.log(app.tr("zones.error", error=exc))
        app.log(app.tr("zones.saved", count=len(zones)))
        win.destroy()

    buttons = tk.Frame(win)
    tk.Button(buttons, text=app.tr("zones.add"), width=12, command=add).pack(side=tk.LEFT, padx=4)
    tk.Button(buttons, text="OK", width=10, command=ok).pack(side=tk.LEFT, padx=4)
    for z in load(cloud) or [None]:
        add(z)
    return win
