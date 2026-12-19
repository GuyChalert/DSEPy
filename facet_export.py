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
from scipy.spatial import ConvexHull, Delaunay, QhullError, cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import pdist

# Edge trimming: a triangle is dropped when its longest edge > EDGE_K x point spacing, with spacing =
# median edge length of the Delaunay triangulation. Own choice (to confirm, U20): no published default
# found (alpha shapes, Edelsbrunner & Muecke 1994, leave the threshold to the user). Measured (s5):
# a regular grid keeps every triangle (longest edge sqrt(2) x spacing); uniform random points keep
# >= 90 % of their hull area (200 pts) / >= 96 % (5000 pts); a 1 m notch in a 0.1 m grid is cut back
# to 0.02 m2 left. The mean nearest-neighbour distance was tried first: with random points k = 3 kept
# only 23-28 % of the area, so it is not used.
EDGE_K = 3.0

# Roughness columns (user answers U6/U23, dev/DESIGN_U8.md 3).
MEDIAN_K = 9  # own choice (to confirm, U87): noise filter = median of the plane distances over each point's
#               MEDIAN_K nearest points, the 3D analogue of the 3-5 sample median filter that removed range noise
#               without smoothing the shape (Poropat 2008, SHIRMS, sect. 4.2, Tables 1-2, PDF pp. 9-11)
PROFILE_STEP_K = 2.0  # own choice (to confirm, U88): Z2 profile step = PROFILE_STEP_K x median point spacing
BARTON_K01, BARTON_K1 = 400.0, 450.0  # JRC ~ k a / L at L = 0.1 m and 1 m (Barton & Bandis 2017, ISRM book
#   "Rock Mechanics and Engineering" vol. 1, Feng ed.; same chart: Barton 1982 in Hoek PRE "Shear strength of
#   rock discontinuities" Fig. 6 p. 8, PDF p. 82, read on the page: JRC 0.5 at 10 m <-> a 10 mm, k ~ 500)

# U183 (user 2026-12-18): a DSE cluster is every coplanar point of a set, scattered over the slope, so the
# roughness columns are measured on each touching patch of the cluster and averaged (weight = points).
PATCH_K = EDGE_K  # own choice (to confirm, s81): points closer than PATCH_K x median nearest-neighbour
#                   spacing are one patch, the same gap the points mesh bridges (EDGE_K)
MIN_PATCH_POINTS = MEDIAN_K + 1  # own choice: a patch needs a full median-filter neighbourhood
JRC_MAX = 20.0  # Barton's JRC scale 0-20 (Barton & Choubey 1977, the 10 profiles; Hoek PRE Fig. 6 p. 8):
#                 a JRC above it is capped at 20, never blank (U201, 1l-J3; was blanked s81-s89)
WAVINESS_W = 1.0  # m, detrend window when no set spacing is known (user s90b; Piteau 0.9 m / Hack 1 m straight
#                   edges, dev/research_s82/J3_waviness.md §1, secondary). The GUI passes the in-situ block size
#                   (smallest mean spacing of the other sets, U212) per set: export_facets(windows=...)
NOISE_K = 3.0  # own choice (to confirm, s86 J2 / C I3): smallest visible amplitude = 3 x the noise std left in the
#                median-filtered heights: sigma_f = sigma sqrt(pi / (2 MEDIAN_K)), sigma = std(points - filtered),
#                asymptotic variance of the median of n normal samples pi sigma^2 / (2 n) (standard result, e.g.
#                Stuart & Ord, Kendall's Advanced Theory of Statistics vol. 1; page unverified);
#                jrc_min_detectable = k(L) 3 sigma_f / L
Z2_STEP_MAX = 0.002  # own choice (to confirm, s86 J2 / C I4): Tse & Cruden fitted Z2 at a 1.27 mm step; Z2 falls
#                      with the step (Yu & Vayssade 1991), so jrc_z2_dip is blank above a 2 mm profile step

CSV_COLUMNS = ["set", "facet", "n_points", "dip", "dip_dir", "area_m2", "roughness_std_m", "roughness_p2v_m",
               "roughness_p2v_nc_m", "jrc_barton_al", "jrc_min_detectable", "z2_dip", "jrc_z2_dip",
               "waviness_i_deg", "waviness_base_m", "n_patches", "L_max_m", "L_strike_m", "L_dip_m", "cx", "cy", "cz", "file", "layer", "status"]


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


def jrc_barton_amplitude(a, L):
    """JRC by Barton's straight-edge amplitude / length route (Barton 1982 chart, Hoek PRE "Shear strength of
    rock discontinuities" Fig. 6 p. 8): JRC = k(L) a / L, a = max amplitude, L = profile length (same unit).
    k(L) = 450 (L / 1 m)^log10(450/400) through the printed k = 400 at 0.1 m and 450 at 1 m (BARTON_K01/K1);
    chart lines are straight and parallel in log-log, so this power law is the chart itself.
    shortcut: L clipped to the chart range 0.1-10 m for k, JRC not capped; a field profile beyond 10 m
    needs a scale study."""
    if not L > 0:
        return float("nan")
    k = BARTON_K1 * np.clip(L, 0.1, 10.0) ** np.log10(BARTON_K1 / BARTON_K01)
    return float(k * a / L)


def z2_profile(heights, dx):
    """Z2 = sqrt( sum (y_i+1 - y_i)^2 / (M dx^2) ), RMS of the profile slopes at a fixed step dx
    (Tse & Cruden 1979 via Poropat 2008 eq. 6-7 p. 2 and He et al. 2024 eq. 14). NaN-separated runs allowed."""
    d = np.diff(np.asarray(heights, float), axis=-1).ravel() / dx
    d = d[np.isfinite(d)]
    return float(np.sqrt(np.mean(d ** 2))) if len(d) else float("nan")


def jrc_tse_cruden(z2):
    """JRC = 32.2 + 32.47 log10(Z2) (Tse & Cruden 1979, fitted on the 10 Barton profiles at 1.27 mm step on
    2.5x enlarged profiles: Nikiema et al. 2024, EUROENGEO, Table 1 p. 3; Poropat 2008 eq. 6 p. 2).
    Clipped at 0 (Z2 < 0.1 gives a negative value; a flat facet gives 0). Point-cloud steps are mm-cm, far
    above the fit step; Z2 falls with the step (Yu & Vayssade 1991), so this JRC is a lower estimate."""
    if not np.isfinite(z2):
        return float("nan")
    return float(max(0.0, 32.2 + 32.47 * np.log10(z2))) if z2 > 0 else 0.0


def straight_edge_amplitude(x, h):
    """Largest gap under a straight edge laid on a profile (x positions, heights h): the edge rests on the
    highest asperities, i.e. the upper convex hull (Barton 1982 straight-edge route, Hoek PRE Fig. 6 p. 8).
    Both walls of the joint are surfaces, so the edge is laid on each face and the larger gap kept (own
    choice, to confirm, s86 J1)."""
    o = np.argsort(x, kind="stable")
    x, h = np.asarray(x, float)[o], np.asarray(h, float)[o]

    def gap(y):
        hull = []  # monotone chain, upper hull
        for p in zip(x, y):
            while len(hull) >= 2 and ((hull[-1][0] - hull[-2][0]) * (p[1] - hull[-2][1])
                                      - (hull[-1][1] - hull[-2][1]) * (p[0] - hull[-2][0])) >= 0:
                hull.pop()
            hull.append(p)
        hx, hy = np.array(hull).T
        return float(np.max(np.interp(x, hx, hy) - y))
    return max(gap(h), gap(-h))


def long_wave(x, h, W):
    """Long-wave shape of a profile (x sorted): at each point the local least-squares QUADRATIC over the points
    within W / 2, evaluated there (1l-J3, DESIGN_J3 §2.2). Own choice (to confirm, U213): the design said a local
    line; a line leaves a curvature bias h'' W^2 / 24 (20 mm on a 4 m-long, 0.2 m wave at W = 1 m, ten times a
    1 mm unevenness), the quadratic is exact on it. Moments by cumulative sums, so O(n log n)."""
    x, h = np.asarray(x, float), np.asarray(h, float)
    t = x - x.mean()
    lo, hi = np.searchsorted(x, x - W / 2, "left"), np.searchsorted(x, x + W / 2, "right")
    cum = lambda y: np.concatenate([[0.0], np.cumsum(y)])
    m = [cum(t ** k) for k in range(5)]
    r = [cum(h * t ** k) for k in range(3)]
    S = lambda c: c[hi] - c[lo]
    M = np.stack([np.stack([S(m[i + j]) for j in range(3)], -1) for i in range(3)], -2)
    rhs = np.stack([S(c) for c in r], -1)[..., None]
    coef = (np.linalg.pinv(M) @ rhs)[..., 0]  # pinv: a window with < 3 distinct x falls back to the LS line / mean
    return coef[:, 0] + coef[:, 1] * t + coef[:, 2] * t ** 2


def profile_jrc_waviness(v, h, W):
    """JRC and waviness i (deg) of one down-dip profile (v down-dip position, h height toward the block) for the
    detrend window W (1l-J3, DESIGN_J3 §2): residual = h - long_wave; pieces W long (W capped at the profile
    length, pieces shorter than half of it dropped); per piece JRC = jrc_barton_amplitude(straight-edge amplitude
    of the residual, piece length); i of a piece = arctan(climb / length), climb = sum of the long wave's rises
    down-dip (the face the block climbs): net rise on a monotone piece, Barton's arctan(2a / L) on one whole wave
    (own reading of DESIGN_J3 §2.4, U213); pieces with no climb ignored. Returns (list of piece JRCs, list of piece lengths, profile i = median over rising pieces or 0)."""
    o = np.argsort(v, kind="stable")
    v, h = np.asarray(v, float)[o], np.asarray(h, float)[o]
    W = min(W, float(np.ptp(v)))
    lw = long_wave(v, h, W)
    res = h - lw
    jrcs, lengths, rises = [], [], []
    piece = np.minimum(np.floor((v - v[0]) / W).astype(int), max(int(np.ptp(v) / W) - 1, 0))
    for p in np.split(np.arange(len(v)), np.flatnonzero(np.diff(piece)) + 1):
        L = float(np.ptp(v[p])) if len(p) >= 3 else 0.0
        if L <= 0 or L < 0.5 * W:
            continue
        jrcs.append(jrc_barton_amplitude(straight_edge_amplitude(v[p], res[p]), L))
        lengths.append(L)
        climb = float(np.clip(np.diff(lw[p]), 0, None).sum())
        if climb > 1e-6 * L:  # 1 um per m: float noise on a falling piece is not a climb
            rises.append(np.degrees(np.arctan(climb / L)))
    return jrcs, lengths, float(np.median(rises)) if rises else 0.0


def _roughness(points, dist, strike, down, W=WAVINESS_W):
    """Noise-corrected peak-to-valley, Barton JRC and waviness i per down-dip profile, noise floor and Z2 (dict of
    CSV columns). Profiles: strips PROFILE_STEP_K x spacing wide along strike, heights median-filtered (MEDIAN_K),
    `dist` positive toward the block. J1 (s86): JRC per profile, not on the whole patch (research_s82 C I1).
    J3 (s90c): the long wave over W is split off (profile_jrc_waviness); jrc_barton_al = median over every piece of
    every profile, capped at JRC_MAX; waviness_i_deg = median over profiles (U201)."""
    k = min(MEDIAN_K, len(points))
    nn, idx = cKDTree(points).query(points, k)
    smooth = np.median(dist[idx], axis=1)
    step = PROFILE_STEP_K * float(np.median(nn[:, 1])) if k > 1 else 0.0
    z2, jrc, floor, wav = (float("nan"),) * 4
    if step > 0:
        u, v = points @ strike, points @ down
        i = np.floor((u - u.min()) / step).astype(int)
        j = np.floor((v - v.min()) / step).astype(int)
        jrcs, lengths, waves = [], [], []
        for col in np.split(np.argsort(i, kind="stable"), np.flatnonzero(np.diff(np.sort(i))) + 1):
            if len(col) >= 3 and np.ptp(v[col]) > 0:
                pj, pl, pi = profile_jrc_waviness(v[col], smooth[col], W)
                jrcs += pj
                lengths += pl
                if pj:
                    waves.append(pi)
        if jrcs:
            jrc = min(float(np.median(jrcs)), JRC_MAX)
            wav = float(np.median(waves))
            sigma_f = float(np.std(dist - smooth)) * np.sqrt(np.pi / (2 * k))
            floor = jrc_barton_amplitude(NOISE_K * sigma_f, float(np.median(lengths)))
        # grid cells step x step in (strike, dip); one profile per strike column, cell value = mean height
        cell = i * (j.max() + 1) + j
        n = np.bincount(cell, minlength=(i.max() + 1) * (j.max() + 1))
        with np.errstate(invalid="ignore", divide="ignore"):
            grid = np.bincount(cell, smooth, minlength=len(n)) / n
        z2 = z2_profile(grid.reshape(i.max() + 1, j.max() + 1), step)
    return {"roughness_p2v_nc_m": float(np.ptp(smooth)), "jrc_barton_al": jrc, "jrc_min_detectable": floor,
            "z2_dip": z2,
            "jrc_z2_dip": min(jrc_tse_cruden(z2), JRC_MAX) if 0 < step <= Z2_STEP_MAX else float("nan"),
            "waviness_i_deg": wav}


def touching_patches(points, k=PATCH_K):
    """Labels (0..m-1) of the touching patches of `points`: two points are linked when closer than
    k x the median nearest-neighbour spacing (U183)."""
    if len(points) < 2:
        return np.zeros(len(points), int)
    tree = cKDTree(points)
    spacing = float(np.median(tree.query(points, 2)[0][:, 1]))
    pairs = tree.query_pairs(k * spacing, output_type="ndarray") if spacing > 0 else np.empty((0, 2), int)
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(points),) * 2)
    return connected_components(g, directed=False)[1]


def _patch_roughness(points, strike, down, W=WAVINESS_W):
    """Roughness columns of one patch, measured to the patch's own least-squares plane, heights positive on the
    block side (the side the DSEPy normal with an upward component points to, so 'rising' = against sliding)."""
    c, n = best_fit_plane(points)
    if n @ np.cross(down, strike) < 0:  # cross(down, strike) = upward normal of the DSEPy plane
        n = -n
    dist = (points - c) @ n
    return {"roughness_std_m": float(dist.std()), "roughness_p2v_m": float(np.ptp(dist)),
            **_roughness(points, dist, strike, down, W)}


def facet_metrics(points, dip, dip_dir, vertices, triangles, W=WAVINESS_W):
    """E1 metrics of one facet (dict with the CSV column names, without set / facet / file).

    dip, dip_dir: DSEPy's values, copied (not recomputed). area_m2: sum of the mesh triangle areas.
    Roughness (own choice, to confirm, U6): std (ddof 0) and peak-to-valley of the point distances to
    the least-squares plane. U6/U23 adds: roughness_p2v_nc_m = peak-to-valley after the MEDIAN_K
    median filter; jrc_barton_al = jrc_barton_amplitude(p2v_nc, L_dip) (own choice, to confirm U87: amplitude
    over the dip length, the sliding direction); z2_dip / jrc_z2_dip = Z2 of the profiles along dip (grid step
    PROFILE_STEP_K x spacing) and jrc_tse_cruden. U183: these roughness columns are measured on each touching
    patch (touching_patches, >= MIN_PATCH_POINTS points; the whole facet when none is that big) to its own
    plane and down-dip length, then averaged weighted by points over the finite values; n_patches = patches
    used. J3: JRC after removing the long wave over W (m, the set's in-situ block size, else WAVINESS_W), capped at
    JRC_MAX, never blank; waviness_i_deg = rising long-wave angle; waviness_base_m = W. L_strike / L_dip: extents of all the points along the strike and
    down-dip directions of the DSEPy plane. L_max: max Feret length. Centre: centroid of all the points.
    """
    points = np.asarray(points, float)
    s, d = strike_dip_vectors(dip, dip_dir)
    labels = touching_patches(points)
    counts = np.bincount(labels)
    big = np.flatnonzero(counts >= MIN_PATCH_POINTS)
    parts = [points[labels == i] for i in big] if len(big) else [points]
    rows = [_patch_roughness(p, s, d, W) for p in parts]
    w = np.array([len(p) for p in parts], float)
    rough = {}
    for key in rows[0]:
        v = np.array([r[key] for r in rows])
        ok = np.isfinite(v)
        rough[key] = float(np.average(v[ok], weights=w[ok])) if ok.any() else float("nan")
    rough["waviness_base_m"] = float(W)
    c = points.mean(axis=0)
    return {"n_points": len(points), "dip": float(dip), "dip_dir": float(dip_dir),
            "area_m2": float(triangle_areas(vertices, triangles).sum()), **rough, "n_patches": len(parts),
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
            if not isinstance(val, str) and not np.isfinite(val):
                continue  # NaN (e.g. Z2 of a facet too small for one profile step) is left out of XDATA
            xd += [(1000, f"{key}={val}")] if isinstance(val, str) else [(1000, key), (1040, float(val))]
        vertices = np.asarray(vertices, float)
        for i, t in enumerate(np.asarray(triangles, int)):
            # 3DFACE has 4 corners; a triangle repeats the third
            face = msp.add_3dface(vertices[[t[0], t[1], t[2], t[2]]].tolist(), dxfattribs={"layer": layer})
            if i == 0:
                face.set_xdata("DSEPY", xd)
    doc.saveas(path)
    return path


def export_facet(points, info, set_name, facet_name, mode="points", k=EDGE_K, facet=None, W=WAVINESS_W):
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
           **facet_metrics(points, info["dip"], info["dipdir"], verts, tris, W)}
    return row, (f"{set_name}_{facet_name}", verts, tris, dict(row))


def write_csv(path, rows):
    """One CSV per export run, one row per facet, columns CSV_COLUMNS (skipped facets: set, facet, status)."""
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLUMNS)
        w.writeheader()
        w.writerows(rows)
    return path


def export_facets(facets, out_dir, csv_name="facets.csv", windows=None, **kw):
    """Export an iterable of (set_name, facet_name, points, info) or (..., info, facet) tuples into ONE DXF
    (same name as the CSV, one layer "<set>_<facet>" per facet, U5) and one CSV; returns (csv path, rows).
    kw goes to export_facet (mode, k). Every facet has a row; a facet that cannot be exported (degenerate,
    NaN, no shape) gets status "skipped: <reason>" and no layer (U32 / U34). windows: {set name: detrend window W
    in m} (J3, U212), sets missing from it use WAVINESS_W."""
    os.makedirs(out_dir, exist_ok=True)
    dxf_name = os.path.splitext(csv_name)[0] + ".dxf"
    rows, items = [], []
    for f in facets:
        try:
            row, item = export_facet(f[2], f[3], f[0], f[1], facet=f[4] if len(f) > 4 else None,
                                     W=(windows or {}).get(str(f[0]), WAVINESS_W), **kw)
        except (FacetSkipped, QhullError) as exc:  # Qhull: collinear / coincident points, no surface
            rows.append({"set": str(f[0]), "facet": str(f[1]),
                         "status": "skipped: " + (str(exc).strip().splitlines() or [type(exc).__name__])[0]})
            continue
        rows.append({**row, "file": dxf_name, "layer": item[0], "status": "ok"})
        items.append(item)
    write_facet_dxf(os.path.join(out_dir, dxf_name), items)
    return write_csv(os.path.join(out_dir, csv_name), rows), rows
