# -*- coding: utf-8 -*-
"""CloudCompare (pycc) adapter of the Kinematics tool (dev/DESIGN_E3.md 5). The only module where rock
blocks meet pycc: rock_blocks.py and kinematics.py stay pure numpy/scipy.

read: plane groups of the DS / cl / A-D fields (stereonet._cluster_plane_groups, the spacing-tool groups);
write: "Block id", "Mechanism" and "Key-block class" scalar fields, one closed ccMesh per block coloured by
mechanism or key-block class; paint() does both after a Kinematics run (E3g, dev/DESIGN_E3.md 7 item 7).
"""

import numpy as np

import rock_blocks
import stereonet
from cc_compat import set_point_cloud_colors

# Scalar field code = index; -1 = point on no block.
MECHANISMS = ("stable", "falling", "planar", "wedge", "toppling", "sliding+toppling", "ambiguous", "error")
COLOURS = {"stable": (150, 150, 150), "falling": (230, 25, 75), "planar": (245, 130, 48),
           "wedge": (145, 30, 180), "toppling": (0, 130, 200), "sliding+toppling": (60, 180, 75),
           "ambiguous": (0, 0, 0), "error": (0, 0, 0)}
# E4 classes (keyblock.check_blocks); colours as gui_stereogram.CLASS_COLOURS, others grey, error black.
KB_CLASSES = ("not removable", "stable", "potential key block", "key block", "error", "rotation", "unresolved")
KB_COLOURS = {"not removable": (150, 150, 150), "stable": (150, 150, 150), "potential key block": (255, 127, 14),
              "key block": (214, 39, 40), "error": (0, 0, 0), "rotation": (148, 103, 189), "unresolved": (0, 0, 0)}
# 1d (user 2026-12-18, dev/DESIGN_1d.md 1): colour by stability. No E5 row or status "unknown" (no value) -> yellow.
STAB_COLOURS = {"none": (255, 215, 0), "not removable": (44, 160, 44), "stable": (31, 119, 180),
                "marginal": (255, 127, 14), "unstable": (214, 39, 40)}
FIELDS = ("Block id", "Mechanism", "Key-block class")


def groups_from_cloud(cloud, d_tolerance=1.0e-5):
    """Plane groups of every DS family > 0 of a cloud (any object with the pycc scalar-field API)."""
    ds_index = cloud.getScalarFieldIndexByName("Discontinuity Set (DS)")
    if ds_index < 0:
        raise ValueError(stereonet._tr("error.ds_field_missing"))
    ds = np.asarray(cloud.getScalarField(ds_index).asArray(), dtype=int)
    return [g for f in sorted(v for v in np.unique(ds) if v > 0)
            for g in stereonet._cluster_plane_groups(cloud, int(f), d_tolerance)]


PERSISTENCE_MODES = ("unlimited", "outline", "seen")  # U200 / DESIGN_K1 ("statistical" comes with task 1m)


def set_ids(cloud):
    """Joint set ids (> 0) of the cloud's 'Discontinuity Set (DS)' field, sorted; [] without the field."""
    i = cloud.getScalarFieldIndexByName("Discontinuity Set (DS)")
    return [] if i < 0 else sorted(int(v) for v in np.unique(np.asarray(cloud.getScalarField(i).asArray(), int)) if v > 0)


def disc_from_cloud(cloud, actual_persistence=False, min_block_thickness=rock_blocks.MIN_BLOCK_THICKNESS,
                    merge_angle_deg=rock_blocks.MERGE_ANGLE_DEG, set_modes=None, coverage=None):
    """Discontinuities of a cloud for find_blocks -> (disc, merge log or None).

    Infinite persistence (s37, U76): planes of one set closer than min_block_thickness (m, default = the spacing
    tool's "Minimum spacing" 0.01) and within merge_angle_deg (default 5, U92) are merged first
    (rock_blocks.merge_near_planes; min_block_thickness None or 0 = no merge).
    Actual persistence: no merge, facet polygons per plane. The time budget per window is find_blocks'
    window_budget_s (default rock_blocks.WINDOW_BUDGET_S, any value, None = no budget; U73).
    U200 (DESIGN_K1): set_modes {set id: PERSISTENCE_MODES entry} overrides the default per set ("unlimited" =
    infinite; "outline" = one hull per plane, the old actual persistence; "seen" = one hull per scanned patch);
    the default is "outline" if actual_persistence else "unlimited". Only unlimited sets are pre-merged.
    coverage {set id: fraction 0-1} -> disc["f_min"] per plane (NaN = find_blocks' f_min)."""
    groups = groups_from_cloud(cloud)
    default = "outline" if actual_persistence else "unlimited"
    mode = lambda g: (set_modes or {}).get(int(g["family_id"]), default)  # noqa: E731
    unl = [g for g in groups if mode(g) == "unlimited"]
    fin = [g for g in groups if mode(g) != "unlimited"]
    log = None
    if unl and min_block_thickness:
        unl, log = rock_blocks.merge_near_planes(unl, min_block_thickness, merge_angle_deg)
    polys = [None] * len(unl) + [rock_blocks.facet_polygons([g], per_patch=mode(g) == "seen")[0] for g in fin]
    disc = rock_blocks.planes_from_groups(unl + fin, polys)
    if coverage:
        disc["f_min"] = np.array([coverage.get(int(s), np.nan) for s in disc["set_ids"]], float)
    return disc, log


def _codes(ids, labels, names):
    """Per-point index in names of the label of the point's block; -1 = no block or no label."""
    lut = {i: names.index(w) for i, w in labels.items() if w in names}
    n = max(int(np.max(ids, initial=-1)), max(lut, default=-1)) + 1
    return np.array([lut.get(i, -1) for i in range(n)] + [-1])[ids]  # ids -1 -> the last entry, -1


def point_fields(ids, rows, kb_checked=None):
    """{FIELDS name: per-point values}: block id, MECHANISMS index, KB_CLASSES index (kb_checked = the
    {block id: keyblock.check_blocks dict} of the run, None = no E4 -> all -1); -1 = point on no block."""
    return dict(zip(FIELDS, (ids, _codes(ids, {r["id"]: r["mechanism"] for r in rows}, MECHANISMS),
                             _codes(ids, {i: c["cls"] for i, c in (kb_checked or {}).items()}, KB_CLASSES))))


def write_block_fields(cloud, blocks, rows, kb_checked=None):
    """The FIELDS scalar fields (created or overwritten by name, so a new run never duplicates them)
    -> (block ids, mechanism codes)."""
    ids = rock_blocks.point_block_ids(np.asarray(cloud.points(), dtype=np.float64), blocks)
    fields = point_fields(ids, rows, kb_checked)
    for name, values in fields.items():
        stereonet.write_scalar_field_cpp(cloud, name, values)
    return ids, fields["Mechanism"]


def block_colours(rows, kb_checked=None, by="mechanism", stability=None):
    """{block id: RGB} by mechanism (COLOURS), by="class" key-block class (KB_COLOURS, no class = error) or
    by="stability" E5 status of the stability rows (STAB_COLOURS, no row / unknown = yellow)."""
    if by == "stability":
        st = {r["id"]: r["status"] for r in stability or ()}
        return {r["id"]: STAB_COLOURS.get(st.get(r["id"]), STAB_COLOURS["none"]) for r in rows}
    if by == "class":
        return {r["id"]: KB_COLOURS[(kb_checked or {}).get(r["id"], {}).get("cls", "error")] for r in rows}
    return {r["id"]: COLOURS[r["mechanism"]] for r in rows}


def block_meshes(pycc, blocks, rows, name="Blocks", colours=None):
    """ccHObject group with one closed ccMesh per block ("Block <id> <mechanism>"), coloured by colours
    {block id: RGB} (default: by mechanism). The caller adds it to the DB (pycc.GetInstance().addToDB) or saves it."""
    mech = {r["id"]: r["mechanism"] for r in rows}
    colours = colours or block_colours(rows)
    group = pycc.ccHObject(name)
    for b in blocks:
        V, T = rock_blocks.block_mesh(b)
        vertices = pycc.ccPointCloud(V[:, 0], V[:, 1], V[:, 2])
        set_point_cloud_colors(vertices, np.tile(colours.get(b["id"], COLOURS["error"]), (len(V), 1)),
                               getattr(pycc, "Rgb", None))
        vertices.setEnabled(False)
        mesh = pycc.ccMesh(vertices)
        for t in T:
            mesh.addTriangle(int(t[0]), int(t[1]), int(t[2]))
        mesh.addChild(vertices)  # keep the vertex cloud alive (as main_gui facet meshes)
        mesh.setName(f"Block {b['id']} {mech.get(b['id'], '')}")
        mesh.showColors(True)
        group.addChild(mesh)
    return group


def group_name(cloud):
    return f"Kinematics blocks - {cloud.getName()}"


def paint(pycc, cloud, blocks, rows, kb_checked=None, by="mechanism", stability=None):
    """E3g 3D painting of a run -> the new group: FIELDS on the cloud (shown: Mechanism, or Key-block class
    with by="class"), block meshes in the group group_name(cloud) at the DB root. Every root group of that
    name (an earlier run) is removed first, so a second run replaces its fields and group."""
    write_block_fields(cloud, blocks, rows, kb_checked)
    cc = pycc.GetInstance()
    root, name = cc.dbRootObject(), group_name(cloud)
    for i in reversed(range(root.getChildrenNumber())):
        if root.getChild(i).getName() == name:
            cc.removeFromDB(root.getChild(i))
    group = block_meshes(pycc, blocks, rows, name, block_colours(rows, kb_checked, by, stability))
    cloud.setCurrentDisplayedScalarField(cloud.getScalarFieldIndexByName(FIELDS[2 if by == "class" else 1]))
    cloud.showSF(True)
    cc.addToDB(group)
    cc.updateUI()
    cc.redrawAll()
    return group
