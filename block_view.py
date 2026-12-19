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


def set_colour(set_id):
    """Matplotlib colour of joint set J<set_id> as in the main window's pole plot (main_gui: tab10 at
    (set_id - 1) % 10, i.e. "C<(set_id - 1) % 10>"); shared by the Kinematics stereogram and the Block front view
    (DESIGN_1d §3). Unknown set (None / < 1): grey."""
    return f"C{(int(set_id) - 1) % 10}" if set_id is not None and int(set_id) >= 1 else "0.5"


def view_basis(block):
    """Front-view frame (DESIGN_1d §3, user s90: camera along the main free-face normal, looking into the slope):
    m = outward normal of the largest free-face patch (bolt_design.free_face_groups, area-weighted), e1 = z x m
    normalised (horizontal, the viewer's right; m vertical -> x), e2 = m x e1 (up the face), c = geometry centre.
    No free face: m = the block's outward direction with the largest face area (any label). -> dict(c, e1, e2, m)."""
    faces = bolt_design._faces(block)
    free = [f for f in faces if f["label"] == GROUND] or faces
    best = max(bolt_design.free_face_groups(free), key=lambda g: sum(polygon_area(f["polygon"]) for f in g))
    m = -sum(polygon_area(f["polygon"]) * np.asarray(f["m"], float) for f in best)  # f["m"] points into the block
    m = m / np.linalg.norm(m)
    e1 = np.cross([0.0, 0.0, 1.0], m)
    e1 = e1 / np.linalg.norm(e1) if np.linalg.norm(e1) > 1e-9 else np.array([1.0, 0.0, 0.0])
    return dict(c=geometry(block)["centre"], e1=e1, e2=np.cross(m, e1), m=m)


def project(P, basis):
    """(N, 3) points -> (N, 2) view coordinates ((p - c) . e1, (p - c) . e2) and (N,) depth (p - c) . m (larger =
    nearer the viewer)."""
    Q = np.asarray(P, float).reshape(-1, 3) - basis["c"]
    return np.c_[Q @ basis["e1"], Q @ basis["e2"]], Q @ basis["m"]


def face_polygons_2d(block, basis, set_ids=None):
    """Faces of the block for the front view, far to near (painter order, depth of the face centre):
    list of dict(label, set (set id of a joint face from set_ids[label], else None), xy (k, 2), depth)."""
    out = []
    for f in bolt_design._faces(block):
        xy, d = project(f["polygon"], basis)
        lab = int(f["label"])
        sid = int(set_ids[lab]) if set_ids is not None and 0 <= lab < len(set_ids) else None
        out.append(dict(label=lab, set=sid, xy=xy, depth=float(d.mean())))
    return sorted(out, key=lambda f: f["depth"])


def ground_points(points, basis, radius, max_points=20000, seed=0):
    """Cloud points within radius of the view centre, randomly subsampled to max_points (fixed seed), as view
    coordinates (DESIGN_1d §3: transparent topography around the block)."""
    P = np.asarray(points, float).reshape(-1, 3)
    P = P[np.einsum("ij,ij->i", P - basis["c"], P - basis["c"]) <= radius * radius]
    if len(P) > max_points:
        P = P[np.random.default_rng(seed).choice(len(P), max_points, replace=False)]
    return project(P, basis)[0]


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
           ("geometry", "zone", (block.get("zone") or {}).get("name") or "-"),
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


KEYS = ("id", "volume", "weight", "zone", "sets", "joints", "free_area", "height", "centre", "mechanism",
                           "removable", "key_block", "not_run", "status", "fs", "fs_topple", "governs", "loads", "force",
                           "force_dir", "bolts", "bar", "length", "cost", "note", "runs", "runout", "energy", "bounce")  # i18n "block.<key>"
