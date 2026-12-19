# -*- coding: utf-8 -*-
"""1d Block window, pure parts (dev/DESIGN_1d.md): the characteristics of one block gathered from the stored
results of the Kinematics, Key blocks, Stability, Support and Rockfall steps. No Tk, no pycc (tested with pytest).
"""

import numpy as np

import bolt_design
from rock_blocks import GROUND, polygon_area

GROUPS = ("geometry", "kinematics", "stability", "support", "rockfall")


def _f(v, fmt="{:.3g}"):
    try:
        return "-" if v is None or not np.isfinite(v) else fmt.format(float(v))
    except TypeError:
        return str(v)


def block_id(name):
    """Block id from a block mesh name "Block <id> <mechanism>" (kinematics_cc.block_meshes) -> int, or None."""
    parts = str(name).split()
    if len(parts) >= 2 and parts[0] == "Block" and parts[1].lstrip("-").isdigit():
        return int(parts[1])
    return None


def geometry(block):
    """dict(free_area_m2 (GROUND faces), height_m (z range of the vertices), centre (mean of the distinct vertices), joints
    (joint face labels, sorted))."""
    faces = bolt_design._faces(block)  # both block forms (E3 Block with vertices, convex Piece with polygons)
    V = block["vertices"] if "vertices" in block else np.unique(np.vstack([f["polygon"] for f in faces]), axis=0)
    return dict(free_area_m2=float(sum(polygon_area(f["polygon"]) for f in faces if f["label"] == GROUND)),
                height_m=float(np.ptp(V[:, 2])), centre=V.mean(axis=0),
                joints=sorted({int(f["label"]) for f in faces if f["label"] >= 0}))


def block_summary(bid, kin, support=None, rockfall=None):
    """Rows (group, key, value text) for the Block window. kin: kinematics_result (blocks, rows, kb, stability);
    support: support_result; rockfall: rockfall_result. A step not run for this block gives one row
    (group, "not_run", "") so the window can say so. Keys are i18n suffixes ("block.<key>")."""
    block = next(b for b in kin["blocks"] if b["id"] == bid)
    row = next((r for r in kin["rows"] if r["id"] == bid), {})
    g = geometry(block)
    st = next((r for r in kin.get("stability") or () if r["id"] == bid), None)
    out = [("geometry", "id", str(bid)), ("geometry", "volume", _f(block["volume"])),
           ("geometry", "weight", _f(st["weight"] if st else row.get("weight"))),
           ("geometry", "sets", " ".join(f"J{int(s)}" for s in row.get("sets", block.get("sets", ()))) or "-"),
           ("geometry", "joints", " ".join(map(str, g["joints"])) or "-"),
           ("geometry", "free_area", _f(g["free_area_m2"])), ("geometry", "height", _f(g["height_m"])),
           ("geometry", "centre", " ".join(f"{x:.2f}" for x in g["centre"])),
           ("kinematics", "mechanism", str(row.get("mechanism", "-"))),
           ("kinematics", "removable", "-" if row.get("removable") is None else str(bool(row["removable"])))]
    kb = ((kin.get("kb") or {}).get("checked") or {}).get(bid)
    out.append(("kinematics", "key_block", kb["cls"] if kb else "-"))
    if st is None:
        out.append(("stability", "not_run", ""))
    else:
        out += [("stability", "status", st["status"]), ("stability", "fs", _f(st["FS"])),
                ("stability", "fs_topple", _f(st.get("FS_topple"))), ("stability", "governs", st.get("governs") or "-"),
                ("stability", "loads", f"fill {_f(st.get('fill'))}, kh {_f(st.get('kh'))}, kv {_f(st.get('kv'))}"),
                ("stability", "force", _f(st.get("required_force_kN"))),
                ("stability", "force_dir", f"{_f(st.get('force_trend'), '{:.0f}')}/{_f(st.get('force_plunge'), '{:.0f}')}")]
    opts = (support or {}).get("results", {}).get(bid) if support and support.get("cloud_id") == kin.get("cloud_id") else None
    if not opts:
        out.append(("support", "not_run", ""))
    else:
        o = opts[0]
        out += [("support", "bolts", str(o["n"])),
                ("support", "bar", f"{o['type']} {o['maker']} {o['diameter_mm']:g} ({o['mode']})"),
                ("support", "length", _f(o["total_length_m"], "{:.1f}")), ("support", "cost", _f(o["cost_eur"], "{:.0f}")),
                ("support", "note", o.get("note") or "-")]
    runs = [rn for rn in (rockfall or {}).get("runs", ()) if rn["source_id"] == bid and rn.get("kind") != "user"]
    if not runs or (rockfall or {}).get("cloud_id") != kin.get("cloud_id"):
        out.append(("rockfall", "not_run", ""))
    else:
        out += [("rockfall", "runs", str(len(runs))), ("rockfall", "runout", _f(max(r["runout_m"] for r in runs), "{:.1f}")),
                ("rockfall", "energy", _f(max(r["max_E_kJ"] for r in runs))),
                ("rockfall", "bounce", _f(max(r["max_h_m"] for r in runs), "{:.2f}"))]
    return out


KEYS = ("id", "volume", "weight", "sets", "joints", "free_area", "height", "centre", "mechanism",
                           "removable", "key_block", "not_run", "status", "fs", "fs_topple", "governs", "loads", "force",
                           "force_dir", "bolts", "bar", "length", "cost", "note", "runs", "runout", "energy", "bounce")  # i18n "block.<key>"
