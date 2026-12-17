"""Facet export (SPEC E1 / E2): mesh each DSEPy facet, measure it, write ONE DXF (one layer per facet) and one CSV.

numpy / scipy / ezdxf (no pycc, no tkinter), so pytest runs it outside CloudCompare.

A facet comes from DSEPy as
- its points (N x 3), the points of one (Discontinuity Set, Cluster id) pair;
- its plane `info`, one value of `stereonet.compute_cluster_planes` results
  (`self.cluster_planes_results[family][cluster]`): keys "normal", "dip", "dipdir" (degrees);
- optionally DSEPy's planar facet, the dict of `stereonet.compute_cluster_convex_facet`
  (keys "vertices", "triangles").
The GUI hook only loops over DSEPy's facets and calls `export_facet` (or `export_facets`).

Conventions as DSEPy (`stereonet.f_vnorm2clar_v02`): x = East, y = North, z = Up; dip 0-90, dip direction 0-360.
"""

import csv
import os

import numpy as np
from scipy.spatial import ConvexHull, Delaunay, QhullError
from scipy.spatial.distance import pdist

# Edge trimming: a triangle is dropped when its longest edge > EDGE_K x point spacing, with spacing =
# median edge length of the Delaunay triangulation. Own choice (to confirm, U20): no published default
# found (alpha shapes, Edelsbrunner & Muecke 1994, leave the threshold to the user). Measured (s5):
# a regular grid keeps every triangle (longest edge sqrt(2) x spacing); uniform random points keep
# >= 90 % of their hull area (200 pts) / >= 96 % (5000 pts); a 1 m notch in a 0.1 m grid is cut back
# to 0.02 m2 left. The mean nearest-neighbour distance was tried first: with random points k = 3 kept
# only 23-28 % of the area, so it is not used.
EDGE_K = 3.0

CSV_COLUMNS = ["set", "facet", "n_points", "dip", "dip_dir", "area_m2", "roughness_std_m", "roughness_p2v_m",
               "L_max_m", "L_strike_m", "L_dip_m", "cx", "cy", "cz", "file", "layer", "status"]


def _plane_basis(normal):
    """Two unit vectors (u, v) spanning the plane of `normal`."""
    n = np.asarray(normal, float) / np.linalg.norm(normal)
    ref = np.array([1.0, 0.0, 0.0]) if abs(n[2]) > 0.9 else np.array([0.0, 0.0, 1.0])
    u = np.cross(ref, n)
    u /= np.linalg.norm(u)
    return u, np.cross(n, u)


def best_fit_plane(points):
    """(centroid, upward unit normal) of the least-squares plane (SVD, as stereonet.compute_cluster_planes)."""
    c = points.mean(axis=0)
    n = np.linalg.svd(points - c, full_matrices=False)[2][-1]
    return c, (n if n[2] >= 0 else -n)


def triangle_areas(vertices, triangles):
    """Area of each triangle (half the norm of the edge cross product)."""
    p = np.asarray(vertices, float)[np.asarray(triangles, int)]
    return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)


def mesh_points(points, k=EDGE_K):
    """Mesh of the facet's own points: 2.5D Delaunay in best-fit plane coordinates, long edges trimmed.

    Returns (vertices = points, triangles (M x 3) int). Triangles whose longest 3D edge > k x spacing
    are dropped; spacing = median 3D edge length of the triangulation (see EDGE_K).
    """
    points = np.asarray(points, float)
    c, n = best_fit_plane(points)
    u, v = _plane_basis(n)
    xy = np.column_stack([(points - c) @ u, (points - c) @ v])
    tri = Delaunay(xy).simplices
    p = points[tri]
    edges = np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2)
    return points, tri[edges.max(axis=1) <= k * np.median(edges)]


def max_feret(points):
    """Largest distance between two points (max Feret length), searched on the convex hull vertices.
    A flat facet makes the 3D hull degenerate: then the hull of the in-plane projection is used."""
    points = np.asarray(points, float)
    try:
        idx = ConvexHull(points).vertices
    except QhullError:
        c, n = best_fit_plane(points)
        u, v = _plane_basis(n)
        idx = ConvexHull(np.column_stack([(points - c) @ u, (points - c) @ v])).vertices
    return float(pdist(points[idx]).max())


def strike_dip_vectors(dip, dip_dir):
    """Unit strike (right-hand rule, azimuth dip_dir - 90) and down-dip vectors of a plane (degrees)."""
    d, a = np.radians(dip), np.radians(dip_dir)
    strike = np.array([-np.cos(a), np.sin(a), 0.0])
    down = np.array([np.cos(d) * np.sin(a), np.cos(d) * np.cos(a), -np.sin(d)])
    return strike, down


def facet_metrics(points, dip, dip_dir, vertices, triangles):
    """E1 metrics of one facet (dict with the CSV column names, without set / facet / file).

    dip, dip_dir: DSEPy's values, copied (not recomputed). area_m2: sum of the mesh triangle areas.
    Roughness (own choice, to confirm, U6): std (ddof 0) and peak-to-valley of the point distances to
    the facet's least-squares plane. L_strike / L_dip: extents of the points along the strike and
    down-dip directions of the DSEPy plane. L_max: max Feret length.
    """
    points = np.asarray(points, float)
    c, n = best_fit_plane(points)
    dist = (points - c) @ n
    s, d = strike_dip_vectors(dip, dip_dir)
    return {"n_points": len(points), "dip": float(dip), "dip_dir": float(dip_dir),
            "area_m2": float(triangle_areas(vertices, triangles).sum()),
            "roughness_std_m": float(dist.std()), "roughness_p2v_m": float(np.ptp(dist)),
            "L_max_m": max_feret(points), "L_strike_m": float(np.ptp(points @ s)),
            "L_dip_m": float(np.ptp(points @ d)),
            "cx": float(c[0]), "cy": float(c[1]), "cz": float(c[2])}


class FacetSkipped(ValueError):
    """A facet that cannot be exported (NaN values, no DSEPy facet shape, no triangle): skipped and
    listed as skipped in the CSV, never replaced by another shape (user answers U32 / U34)."""


def write_facet_dxf(path, items):
    """Write one ASCII DXF R12 (AC1009) with ezdxf (U2): per item (layer, vertices, triangles, xdata) one
    layer holding one 3DFACE per triangle (U5); the facet's XDATA (app `DSEPY`, registered in the APPID
    table) once, on its first face (U21). `xdata`: dict; str values -> group 1000 "key=value",
    numbers -> 1000 key then 1040 value."""
    import ezdxf  # lazy: DSEPy still starts when ezdxf is missing, the export then reports the error
    doc = ezdxf.new("R12")
    doc.appids.new("DSEPY")
    msp = doc.modelspace()
    for layer, vertices, triangles, xdata in items:
        doc.layers.add(layer)
        xd = []
        for key, val in xdata.items():
            xd += [(1000, f"{key}={val}")] if isinstance(val, str) else [(1000, key), (1040, float(val))]
        vertices = np.asarray(vertices, float)
        for i, t in enumerate(np.asarray(triangles, int)):
            # 3DFACE has 4 corners; a triangle repeats the third
            face = msp.add_3dface(vertices[[t[0], t[1], t[2], t[2]]].tolist(), dxfattribs={"layer": layer})
            if i == 0:
                face.set_xdata("DSEPY", xd)
    doc.saveas(path)
    return path


def export_facet(points, info, set_name, facet_name, mode="points", k=EDGE_K, facet=None):
    """Mesh and measure one DSEPy facet; returns (CSV row dict, DXF item (layer, vertices, triangles, xdata)).

    info: DSEPy plane dict ("normal", "dip", "dipdir"); mode: "points" (mesh of the points, default,
    U4) or "planar" (`facet` = DSEPy's planar facet dict, shape from the Settings facet type, U29; a
    str = DSEPy's failure message). Raises FacetSkipped on NaN values or a missing shape (U32 / U34)."""
    points = np.asarray(points, float)
    if mode not in ("points", "planar"):
        raise ValueError(f"unknown mesh mode {mode!r}")
    if not (np.isfinite(points).all()
            and np.isfinite([info["dip"], info["dipdir"], *np.ravel(info["normal"])]).all()):
        raise FacetSkipped("NaN values")
    if mode == "points":
        verts, tris = mesh_points(points, k)
    elif isinstance(facet, dict):
        verts, tris = np.asarray(facet["vertices"], float), np.asarray(facet["triangles"], int)
    else:
        raise FacetSkipped(facet or "no DSEPy facet shape")
    if len(tris) == 0:
        raise FacetSkipped("no triangle")
    row = {"set": str(set_name), "facet": str(facet_name),
           **facet_metrics(points, info["dip"], info["dipdir"], verts, tris)}
    return row, (f"{set_name}_{facet_name}", verts, tris, dict(row))


def write_csv(path, rows):
    """One CSV per export run, one row per facet, columns CSV_COLUMNS (skipped facets: set, facet, status)."""
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLUMNS)
        w.writeheader()
        w.writerows(rows)
    return path


def export_facets(facets, out_dir, csv_name="facets.csv", **kw):
    """Export an iterable of (set_name, facet_name, points, info) or (..., info, facet) tuples into ONE DXF
    (same name as the CSV, one layer "<set>_<facet>" per facet, U5) and one CSV; returns (csv path, rows).
    kw goes to export_facet (mode, k). Every facet has a row; a facet that cannot be exported (degenerate,
    NaN, no shape) gets status "skipped: <reason>" and no layer (U32 / U34)."""
    os.makedirs(out_dir, exist_ok=True)
    dxf_name = os.path.splitext(csv_name)[0] + ".dxf"
    rows, items = [], []
    for f in facets:
        try:
            row, item = export_facet(f[2], f[3], f[0], f[1], facet=f[4] if len(f) > 4 else None, **kw)
        except (FacetSkipped, QhullError) as exc:  # Qhull: collinear / coincident points, no surface
            rows.append({"set": str(f[0]), "facet": str(f[1]),
                         "status": "skipped: " + (str(exc).strip().splitlines() or [type(exc).__name__])[0]})
            continue
        rows.append({**row, "file": dxf_name, "layer": item[0], "status": "ok"})
        items.append(item)
    write_facet_dxf(os.path.join(out_dir, dxf_name), items)
    return write_csv(os.path.join(out_dir, csv_name), rows), rows
