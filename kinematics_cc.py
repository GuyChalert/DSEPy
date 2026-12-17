# -*- coding: utf-8 -*-
"""CloudCompare (pycc) adapter of the Kinematics tool (dev/DESIGN_E3.md 5). The only module where rock
blocks meet pycc: rock_blocks.py and kinematics.py stay pure numpy/scipy.

read: plane groups of the DS / cl / A-D fields (stereonet._cluster_plane_groups, the spacing-tool groups);
write: "Block id" and "Mechanism" scalar fields, one closed ccMesh per block coloured by mechanism.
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


def groups_from_cloud(cloud, d_tolerance=1.0e-5):
    """Plane groups of every DS family > 0 of a cloud (any object with the pycc scalar-field API)."""
    ds_index = cloud.getScalarFieldIndexByName("Discontinuity Set (DS)")
    if ds_index < 0:
        raise ValueError(stereonet._tr("error.ds_field_missing"))
    ds = np.asarray(cloud.getScalarField(ds_index).asArray(), dtype=int)
    return [g for f in sorted(v for v in np.unique(ds) if v > 0)
            for g in stereonet._cluster_plane_groups(cloud, int(f), d_tolerance)]


def write_block_fields(cloud, blocks, rows):
    """'Block id' and 'Mechanism' (index in MECHANISMS) scalar fields; -1 = point on no block."""
    ids = rock_blocks.point_block_ids(np.asarray(cloud.points(), dtype=np.float64), blocks)
    mech = {r["id"]: MECHANISMS.index(r["mechanism"]) for r in rows}
    codes = np.array([mech.get(i, -1) for i in range(max(mech, default=-1) + 1)] + [-1])[ids]
    stereonet.write_scalar_field_cpp(cloud, "Block id", ids)
    stereonet.write_scalar_field_cpp(cloud, "Mechanism", codes)
    return ids, codes


def block_meshes(pycc, blocks, rows, name="Blocks"):
    """ccHObject group with one closed ccMesh per block ("Block <id> <mechanism>"), coloured by mechanism.
    The caller adds it to the DB (pycc.GetInstance().addToDB) or saves it."""
    mech = {r["id"]: r["mechanism"] for r in rows}
    group = pycc.ccHObject(name)
    for b in blocks:
        V, T = rock_blocks.block_mesh(b)
        vertices = pycc.ccPointCloud(V[:, 0], V[:, 1], V[:, 2])
        set_point_cloud_colors(vertices, np.tile(COLOURS[mech.get(b["id"], "error")], (len(V), 1)),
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
