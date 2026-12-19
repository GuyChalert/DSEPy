"""Rockfall ground classes and zones (task 1i, dev/DESIGN_1i.md). Pure numpy: no pycc, no tkinter.

A ground class is a rockfall material dict (rockfall.MATERIALS_DEFAULT keys Rn, Rn_sd, Rt, Rt_sd, phi, phi_sd,
theta_r) plus `index` (the user-facing class number), `name`, and for Rockyfor3D rows `rn_pm` (Rn varied
uniformly +- that fraction at each rebound), `rg` (rg70, rg20, rg10 obstacle heights, m) and `stop`.
`zone_materials` turns per-triangle class numbers into the material list + mesh["mat"] the rockfall core uses.

Sources: [R3D] Dorren, Rockyfor3D Revealed, Nature Analytics, Nov 2026 ed.; [RCT] Rocscience RocFall help
"Coefficient of Restitution Table" (read 2026-12-19, data/rocfall_restitution.csv); [RF3-V] RocFall3
verification manual p. 15 (friction angle 30 deg).
"""
import csv
import os

import numpy as np

PHI = 30.0  # deg, [RF3-V] p. 15; every class (user s91), editable per class
RN_PM = 0.10  # Rn uniform +-10 % at each rebound, [R3D] p. 28 (below eq. 5.9)
RT_SD = 0.04  # sd of the [RCT] 'feedback from user of RocFall version 3' rows on the Hoek values

# [R3D] Table 3.3 p. 14: soil type, description, mean Rn, range; Annex III pp. 43-45 per-column median of the photo
# examples (rg70, rg20, rg10 m; type 2 has no example -> 0, own); Rt for law option 3 = own mapping U217 to the
# nearest [RCT] row (named in DESIGN_1i §1.1).
R3D_SOILTYPES = [
    (0, "river, swamp (rock stops)", 0.00, (0.00, 0.00), (100.0, 100.0, 100.0), 0.0),
    (1, "fine soil, depth > 100 cm", 0.23, (0.21, 0.25), (0.0, 0.0, 0.0), 0.80),
    (2, "fine soil < 100 cm, sand / gravel", 0.28, (0.25, 0.31), (0.0, 0.0, 0.0), 0.815),
    (3, "scree < 10 cm, compact soil, forest road", 0.33, (0.30, 0.36), (0.0, 0.05, 0.05), 0.85),
    (4, "talus > 10 cm, soil with large fragments", 0.38, (0.34, 0.42), (0.10, 0.15, 0.20), 0.82),
    (5, "bedrock with thin weathered cover", 0.43, (0.39, 0.47), (0.0, 0.05, 0.10), 0.85),
    (6, "bedrock", 0.53, (0.48, 0.58), (0.0, 0.0, 0.05), 0.99),
    (7, "asphalt road", 0.35, (0.32, 0.39), (0.0, 0.0, 0.0), 0.90),
]
R3D_DEFAULT = 5  # unzoned ground without the rapid rule (own U216: nearest meaning of 'bedrock outcrop')

# [R3D] p. 6 rapid rule: (lowest slope deg, soil type, low rg, medium rg); the source area row comes first.
R3D_RAPID = [(38.0, 5, (0.05, 0.05, 0.1), (0.05, 0.1, 0.1)),
             (32.0, 4, (0.05, 0.1, 0.2), (0.1, 0.2, 0.3)),
             (20.0, 3, (0.05, 0.1, 0.15), (0.1, 0.15, 0.25)),
             (10.0, 2, (0.0, 0.0, 0.1), (0.0, 0.1, 0.1)),
             (0.0, 1, (0.0, 0.0, 0.0), (0.0, 0.0, 0.0))]
R3D_SOURCE = (6, (0.0, 0.0, 0.0))

LIBRARY_CSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "rocfall_restitution.csv")
# short RocFall list (DESIGN_1i §1.2): today's 8 rockfall.MATERIALS_DEFAULT rows, then these [RCT] rows by name
# and location (first match).
SHORT_EXTRA = [("weathered rock", "Weathered Rock", "Takamatsu"), ("blockfield", "Blockfield", "Fjord"),
               ("gravel road", "Gravel road", "Fjord"), ("concrete", "Concrete", "Takamatsu")]


def source_slope(cell):
    """Slope (deg) above which Rockyfor3D's rapid rule calls the ground a source area: 55 c^-0.075 ([R3D] eq. 2.2
    p. 6, c = cell size m; own reading U215: c = the ground mesh smoothing size)."""
    return 55.0 * float(cell) ** -0.075


def _cls(index, name, Rn, Rn_sd, Rt, Rt_sd, **kw):
    return dict(index=int(index), name=name, Rn=float(Rn), Rn_sd=float(Rn_sd), Rt=float(Rt), Rt_sd=float(Rt_sd),
                phi=PHI, phi_sd=0.0, theta_r=0.0, **kw)


def r3d_classes():
    """Rockyfor3D soil types 0-7 as ground classes (index = soil type): Rn mean, rn_pm 0.1, Annex III rg, Rt of
    law option 3 (Rt_sd 0.04), stop for type 0 (Rn 0, rg 100 forces a stop, [R3D] p. 13)."""
    return [_cls(i, name, rn, 0.0, rt, RT_SD if rt else 0.0, rn_pm=RN_PM, rg=tuple(rg), stop=(i == 0))
            for i, name, rn, _rng, rg, rt in R3D_SOILTYPES]


def _f(x):
    return float(x) if str(x).strip() else None


def library(path=LIBRARY_CSV):
    """[RCT] rows as dicts (CSV columns + Rn, Rn_sd, Rt, Rt_sd, usable). Rows given as min-max: mean = mid-range,
    sd = range / 4 (own U218: +-2 sd spans the range); a printed mean without sd -> sd 0. usable = Rn and Rt known."""
    out = []
    with open(path, newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            r = dict(row)
            for k in ("Rn", "Rt"):
                lo, hi, mean, sd = (_f(row[f"{k}_{s}"]) for s in ("min", "max", "mean", "sd"))
                if mean is None and lo is not None and hi is not None:
                    mean, sd = 0.5 * (lo + hi), 0.25 * (hi - lo)
                r[k], r[f"{k}_sd"] = mean, (sd or 0.0) if mean is not None else None
            r["usable"] = r["Rn"] is not None and r["Rt"] is not None
            out.append(r)
    return out


def rocfall_classes(lib=None):
    """Short RocFall list, index 1..n: rockfall.MATERIALS_DEFAULT (8 rows, Hoek / Robotham) + SHORT_EXTRA."""
    import rockfall
    rows = [_cls(0, name, **{k: m[k] for k in ("Rn", "Rn_sd", "Rt", "Rt_sd")})
            for name, m in rockfall.MATERIALS_DEFAULT.items()]
    lib = library() if lib is None else lib
    for name, row_name, where in SHORT_EXTRA:
        r = next(r for r in lib if r["name"] == row_name and where in r["location"])
        rows.append(_cls(0, name, r["Rn"], r["Rn_sd"], r["Rt"], r["Rt_sd"]))
    for i, r in enumerate(rows):
        r["index"] = i + 1
    return rows


def classes(table):
    """Default classes of a table: 'rockyfor3d' or 'rocfall'."""
    return r3d_classes() if table == "rockyfor3d" else rocfall_classes()


def match_name(name, cls):
    """Class index named by a polyline name: a class name (case-insensitive) or a leading index ('4', '4 talus');
    None if nothing matches."""
    s = " ".join(str(name).lower().split())
    for c in cls:
        if s == c["name"].lower():
            return c["index"]
    head = s.split(" ", 1)[0] if s else ""
    if head.isdigit() and any(c["index"] == int(head) for c in cls):
        return int(head)
    return None


def _plane(V):
    import facet_export
    c, n = facet_export.best_fit_plane(np.asarray(V, float))
    u, w = facet_export._plane_basis(n)
    return c, u, w


def assign_polygons(V, T, polygons):
    """Class index per triangle (-1 = none) from closed polygons [(index, (k,3) vertices), ...].

    Centroids and polygons are projected into the ground mesh's best-fit plane (the plane it was triangulated in,
    rockfall.ground_mesh, so each centroid maps once; on a gentle slope = plan view). Overlaps: the smallest
    polygon (projected area) wins, so a road inside a talus zone keeps its class (own U216)."""
    V, T = np.asarray(V, float), np.asarray(T, int)
    return points_in_polygons(V[T].mean(axis=1), polygons, V)


def points_in_polygons(P, polygons, plane_points):
    """Polygon index per point (-1 = none), tested in the best-fit plane of `plane_points`; the smallest polygon
    (projected area) wins (U216). Shared by assign_polygons and geo_zones (1h)."""
    from matplotlib.path import Path
    c, u, w = _plane(np.asarray(plane_points, float))
    C = np.asarray(P, float).reshape(-1, 3) - c
    C2 = np.column_stack([C @ u, C @ w])
    out, best = np.full(len(C), -1), np.full(len(C), np.inf)
    for idx, Q in polygons:
        Q = np.asarray(Q, float) - c
        P2 = np.column_stack([Q @ u, Q @ w])
        if len(P2) < 3:
            continue
        area = 0.5 * abs(np.dot(P2[:, 0], np.roll(P2[:, 1], -1)) - np.dot(P2[:, 1], np.roll(P2[:, 0], -1)))
        inside = Path(P2).contains_points(C2) & (area < best)
        out[inside], best[inside] = int(idx), area
    return out


def assign_field(V, T, points, values):
    """Class index per triangle = rounded value of the cloud point nearest its centroid (mesh vertices are voxel
    means, not cloud points; DESIGN_1i §3). NaN values -> -1."""
    from scipy.spatial import cKDTree
    V, T = np.asarray(V, float), np.asarray(T, int)
    _, j = cKDTree(np.asarray(points, float)).query(V[T].mean(axis=1))
    val = np.asarray(values, float)[j]
    return np.where(np.isfinite(val), np.rint(np.nan_to_num(val, nan=-1)), -1).astype(int)


def triangle_dips(V, T):
    """Dip (deg) of each triangle."""
    V, T = np.asarray(V, float), np.asarray(T, int)
    P = V[T]
    N = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    return np.degrees(np.arccos(np.clip(np.abs(N[:, 2]) / np.linalg.norm(N, axis=1), 0, 1)))


def rapid_rows(cls, roughness="low"):
    """Rapid-rule classes ([R3D] p. 6): copies of the soil-type rows with the band's roughness, source row first.
    Names 'rapid ...'; index = soil type."""
    by = {c["index"]: c for c in cls}
    k = 2 if roughness == "low" else 3
    bands = [("source area", R3D_SOURCE[0], R3D_SOURCE[1])] + [
        (f"slope > {b[0]:g} deg", b[1], b[k]) for b in R3D_RAPID]
    return [dict(by[t], name=f"rapid {name}: {by[t]['name']}", rg=tuple(rg)) for name, t, rg in bands]


def zone_materials(cls, zone, default=None, rapid=None, dips=None, cell=None):
    """(materials, mat, info) for rockfall.make_mesh / simulate.

    cls: ground classes; zone: class index per triangle (-1 = no zone; None = no zones at all); default: class index
    of the unzoned ground (None -> first class, R3D_DEFAULT for Rockyfor3D tables); rapid 'low' / 'medium' (Rockyfor3D
    only): the unzoned ground takes the rapid rule by triangle dip (`dips`), source area above source_slope(cell).
    info: unknown (triangles whose zone value is not a class; they get the default), per-material triangle counts."""
    mats = [dict(c) for c in cls]
    pos = {c["index"]: i for i, c in enumerate(mats)}
    if default is None:
        default = R3D_DEFAULT if R3D_DEFAULT in pos and "rg" in mats[0] else mats[0]["index"]
    n = len(dips) if zone is None else len(zone)
    zone = np.full(n, -1) if zone is None else np.asarray(zone, int)
    mat = np.full(n, pos[default])
    known = np.array([z in pos for z in zone], bool) if n else np.zeros(0, bool)
    unknown = int(((zone >= 0) & ~known).sum())
    free = ~known
    if rapid:
        rows = rapid_rows(cls, rapid)
        base = len(mats)
        mats += rows
        dips = np.asarray(dips, float)
        lows = [source_slope(cell)] + [b[0] for b in R3D_RAPID]
        band = np.array([next(i for i, lo in enumerate(lows) if d > lo or i == len(lows) - 1) for d in dips], int)
        mat[free] = base + band[free]
    mat[known] = [pos[z] for z in zone[known]]
    return mats, mat, dict(unknown=unknown, counts=np.bincount(mat, minlength=len(mats)).tolist())
