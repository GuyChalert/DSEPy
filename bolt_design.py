"""Bolt support design for unstable / marginal blocks (E7a; dev/DESIGN_E7.md 2). Pure numpy/scipy, no pycc.

Conventions as limit_equilibrium (DESIGN_E5): x East, y North, z Up, m, kN, kPa, deg, plunge positive down.
A bolt is drilled from its head on the block's free face along u into stable rock; its tension acts on the block
along u, through the centroid, as the E5 active force (U45). Statics reuse limit_equilibrium (no new equations
there): required_force gives the optimum direction, factor_of_safety / toppling_fs check the bolted block,
goodman_bray the toe of a column (U96).
"""

import logging
import math

import numpy as np
from scipy.optimize import brentq

import bolt_catalogue as bc
import limit_equilibrium as le
from rock_blocks import GROUND, MERGE_ANGLE_DEG, polygon_area

log = logging.getLogger(__name__)

PSI_TO_KPA = 6.894757
# Ultimate rock-grout bond stress (kPa), user table by rock type. Hubbell / Chance "Grouted rock anchors" tech sheet
# (2023, CENT-CV-GROUTED-ROCK-ANCHOR-TECHP-EN-2023-01566) p. 2 table + note 1 (PTI and FHWA values), in psi.
# Own choice, to confirm U172 (Littlejohn & Bruce 1975 / BS 8081 / FHWA-IF-99-015 Table 6 not reachable in s70).
BOND_ULT_KPA = {"granite": 200 * PSI_TO_KPA, "basalt": 200 * PSI_TO_KPA, "dolomitic limestone": 200 * PSI_TO_KPA,
                "soft limestone": 100 * PSI_TO_KPA, "slate": 100 * PSI_TO_KPA, "hard shale": 100 * PSI_TO_KPA,
                "sandstone": 100 * PSI_TO_KPA, "soft shale": 30 * PSI_TO_KPA}
BOLT_DEFAULTS = dict(
    plunge_min=0.0, plunge_max=60.0,  # deg, drilling limits (no upward holes: grout by gravity). Own choice, U173
    s_min=1.0, s_max=3.0,  # m, spacing on the free face. Own choice, U173
    rock="sandstone", bond_table=None,  # None -> BOND_ULT_KPA
    fs_bond=3.0,  # Hubbell sheet p. 2 note 5 (ultimate / 3). U172
    l_bond_min=5 * 0.3048,  # m, Hubbell sheet p. 2 note 9 (5 ft). U172
    hole_factor=2.0,  # d_hole = 2 x bar diameter. Own choice, U172
    load_factor=bc.LOAD_FACTOR,  # P_d = 0.7 x yield, U31 / U171
    bond_for="bar",  # "bar": bond for the bar's design load P_d; "force": for the lock-off t_req / n (user s80)
    # free (not grouted) length from the collar = max(free_min, distance to the rear joint face + free_margin):
    # the grout never starts inside the block. 0.5 m: user values 2026-12-18 (tasks 1e / 1f), no published source.
    free_min=0.5,  # m, user minimum free length (0 allowed)
    free_margin=0.5,  # m, bond starts at least this far past the rear joint face (0 allowed: today's s84 behaviour)
)


def bond_length(p_design, d_hole, tau_ult, fs_bond=3.0, l_min=0.0):
    """L_b = max(l_min, fs_bond P / (pi d tau)) (m): ultimate capacity P = pi d L tau (Schroeder & Swanston 1992,
    USDA PNW-GTR-297, eq. 1, PDF pp. 12-13). p_design kN, d_hole m, tau_ult kPa."""
    return max(l_min, fs_bond * p_design / (math.pi * d_hole * tau_ult))


def _faces(block):
    """Faces as dict(label, polygon, m (into the block)) for an E3 Block or a convex Piece."""
    if "vertices" not in block:
        return block["faces"]
    out = []
    for f in block["faces"]:
        a = block["halfspaces"][f["row"], :3]
        out.append(dict(label=f["label"], polygon=block["vertices"][f["vertices"]], m=-a / np.linalg.norm(a)))
    return out


def _inside(P, m, x, tol=1e-9):
    """x in the convex polygon P (normal m), on its plane."""
    s = np.cross(P - x, np.roll(P, -1, axis=0) - x) @ m
    scale = tol * (1.0 + np.abs(P).max())
    return bool(np.all(s >= -scale) or np.all(s <= scale))


def ray_exit(faces, head, u):
    """First face the line head + t u leaves the block through (t > 0) -> (t, face) or (None, None)."""
    best = (None, None)
    for f in faces:
        den = u @ f["m"]
        if den >= -1e-12:  # not leaving through this face
            continue
        t = (f["polygon"][0] - head) @ f["m"] / den
        if t > 1e-9 and (best[0] is None or t < best[0]) and _inside(f["polygon"], f["m"], head + t * u):
            best = (t, f)
    return best


def free_face_groups(faces, angle_deg=MERGE_ANGLE_DEG):
    """Free faces grouped into roughly flat patches (U179): seeds in falling area, a face joins a seed's group if its
    normal is within angle_deg of the seed's (no drift along a curved ground) and it shares a vertex with a member.
    angle_deg = rock_blocks.MERGE_ANGLE_DEG (U92, 5 deg), the same "same plane" angle as the plane merge.
    -> list of groups (largest face first in each), in seed order."""
    left = sorted(faces, key=lambda f: -polygon_area(f["polygon"]))  # stable: ties keep the input order
    cos_tol = np.cos(np.radians(angle_deg)) - 1e-12
    key = lambda f: {tuple(v) for v in np.round(f["polygon"], 6)}  # shared mesh vertices are exact copies; 1 um
    groups = []
    while left:
        group, left = [left[0]], left[1:]
        verts, grown = key(group[0]), True
        while grown:
            grown, rest = False, []
            for f in left:
                if f["m"] @ group[0]["m"] >= cos_tol and not verts.isdisjoint(key(f)):
                    group.append(f)
                    verts |= key(f)
                    grown = True
                else:
                    rest.append(f)
            left = rest
        groups.append(group)
    return groups


def face_grid(faces, s):
    """Square grid of spacing s over a face or a group of faces (free_face_groups), centred on the vertex mean of a
    single face or the area-weighted centre of a group (a triangulated face gives the same grid), axes strike / dip of the
    largest (first) face -> (k, 3) points, each on one face of the group (projected onto its plane for a group); the vertex mean of the first face alone if no node falls inside (small face)."""
    faces = [faces] if isinstance(faces, dict) else faces
    P, m = np.vstack([f["polygon"] for f in faces]), faces[0]["m"]
    if len(faces) == 1:
        c = P.mean(axis=0)
    else:
        w = np.array([polygon_area(f["polygon"]) for f in faces])
        c = w @ np.array([f["polygon"].mean(axis=0) for f in faces]) / w.sum()  # exact centre for triangles
    e1 = np.cross([0.0, 0.0, 1.0], m)
    e1 = e1 / np.linalg.norm(e1) if np.linalg.norm(e1) > 1e-9 else np.array([1.0, 0.0, 0.0])
    e2 = np.cross(m, e1)
    k = int(np.ceil(np.abs(P - c).max() * 2 / s)) + 1
    g = np.arange(-k, k + 1) * s
    X = np.array([c + a * e1 + b * e2 for a in g for b in g])
    if len(faces) == 1:  # exactly the pre-s76 single-face test
        pts = [x for x in X if _inside(P, m, x)]
    else:  # each node projected onto the first face of the group that holds it (vectorised _inside)
        hit, pts = np.zeros(len(X), bool), np.zeros_like(X)
        for f in faces:
            Q, n, todo = f["polygon"], f["m"], np.flatnonzero(~hit)
            xp = X[todo] - ((X[todo] - Q[0]) @ n)[:, None] * n
            sg = np.cross(Q[None] - xp[:, None], np.roll(Q, -1, axis=0)[None] - xp[:, None]) @ n
            tol = 1e-9 * (1.0 + np.abs(Q).max())
            ok = np.all(sg >= -tol, axis=1) | np.all(sg <= tol, axis=1)
            hit[todo[ok]], pts[todo[ok]] = True, xp[ok]
        pts = list(pts[hit])
    return np.array(pts) if pts else faces[0]["polygon"].mean(axis=0)[None, :]


def drill_direction(trend, plunge, limits=(0.0, 60.0)):
    """Optimum drill direction under plunge limits (DESIGN_E7 2.1): trend of T* kept, plunge clamped. For a fixed
    sliding mode t = b / (a.u) (DESIGN_E5 5) and a.u is largest at the trend of a and unimodal in plunge (own
    derivation). -> (trend, plunge, unit vector)."""
    p = float(np.clip(plunge, *limits))
    return trend, p, le.line_vector(trend, p)


def _force_along(fs_of, target, hint):
    """Smallest t >= 0 with fs_of(t) >= target: doubling then Brent (scipy brentq, xtol 1e-9 relative)."""
    if fs_of(0.0) >= target:
        return 0.0
    hi = max(hint, 1.0)
    for _ in range(60):
        if fs_of(hi) >= target:
            return brentq(lambda t: fs_of(t) - target, 0.0, hi, xtol=1e-9 * hi)
        hi *= 2.0
    return math.nan


def _fs_function(block, row, props, params):
    """FS(t u) of the block with a force vector added, rebuilt from the E5 row (same loads as solve_block)."""
    p = dict(le.STABILITY_DEFAULTS, **(params or {}))
    water = (le.water_forces(block, row["water_method"], p["fill"], crack=row["crack"])
             if p["fill"] > 0 else None)
    ld = le.loads(block, p["gamma"], water)
    E = (le.seismic_vector(ld["weight"], p["kh"], row["kv"], row["seismic_trend"]) if p["kh"] or p["kv"]
         else np.zeros(3))
    A = ld["A"] + E
    fs0 = le.factor_of_safety(block, A, props)
    base = None
    if row["mechanism"] in ("toppling", "sliding+toppling") and fs0["mode"] == "single":
        base = next(f for f in le.contact_faces(block) if f["label"] == fs0["faces"][0])

    def fs_of(T):
        slide = le.factor_of_safety(block, A + T, props)["FS"]
        if base is None:
            return slide
        top = le.toppling_fs(block, [ld["W"], ld["U"], E, T], base)["FS"]
        return top if row["mechanism"] == "toppling" else min(slide, top)  # U46: the lower governs
    if not np.isclose(fs_of(np.zeros(3)), row["FS"], rtol=1e-6):
        log.warning("block %s: rebuilt FS %.6g differs from the E5 row FS %.6g", row["id"], fs_of(np.zeros(3)), row["FS"])
    return fs_of


def design_option(block, row, fs_of, cat_row, bolt):
    """One catalogue bar on one block (DESIGN_E7 2.1-2.5) -> option dict."""
    trend, plunge, u = drill_direction(row["force_trend"], row["force_plunge"], (bolt["plunge_min"], bolt["plunge_max"]))
    Pd = bc.design_load(cat_row, bolt["load_factor"])
    t_req = _force_along(lambda t: fs_of(t * u), row["target_FS"], row["required_force_kN"])
    n_force = max(1, math.ceil(t_req / Pd)) if np.isfinite(t_req) else 0
    tau = (bolt["bond_table"] or BOND_ULT_KPA)[bolt["rock"]]
    L_b = bond_length(Pd, bolt["hole_factor"] * cat_row["diameter_mm"] / 1000.0, tau, bolt["fs_bond"],
                      bolt["l_bond_min"])
    faces = _faces(block)
    free = [f for f in faces if f["label"] == GROUND and u @ f["m"] > 1e-9]
    opt = dict(type=cat_row["type"], maker=cat_row["maker"], diameter_mm=cat_row["diameter_mm"], design_load_kN=Pd,
               trend=trend, plunge=plunge, t_required_kN=t_req, n=0, lock_off_kN=math.nan, FS_before=row["FS"], FS_after=math.nan,
               spacing_m=math.nan, heads=np.zeros((0, 3)), ends=np.zeros((0, 3)), lengths=np.zeros(0),
               bond_length_m=L_b, free_min_m=bolt["free_min"], free_margin_m=bolt["free_margin"],
               free_lengths=np.zeros(0), total_length_m=math.nan, cost_eur=math.nan,
               price_status=cat_row.get("price_status", "none"), price_source=cat_row.get("source_url", ""),
               price_date=cat_row.get("date", ""), ok=False, note="")
    if not n_force:
        opt["note"] = "no force along the bolt reaches the target"
        return opt
    if not free:
        opt["note"] = "no free face the bolt line enters"
        return opt
    # largest flat patch of entered free faces (U179: a ground mesh splits one free face into triangles)
    # shortcut: one patch only; upgrade if blocks with several distinct free faces need bolts on more than one
    face = max(free_face_groups(free), key=lambda grp: sum(polygon_area(f["polygon"]) for f in grp))
    for s in np.linspace(bolt["s_max"], bolt["s_min"], 21):
        heads, through = [], []
        for h in face_grid(face, s):
            t, f = ray_exit(faces, h, u)
            if t is not None and f["label"] >= 0:  # leaves through a joint face, into stable rock
                heads.append(h)
                through.append(t)
        if len(heads) >= n_force:
            break
    else:
        opt["note"] = f"does not fit: {len(heads)} valid heads at s_min, {n_force} bolts needed"
        return opt
    heads, through = np.array(heads), np.array(through)
    n = len(heads)
    if bolt.get("bond_for") == "force":  # user s80: bond sized for the force each bolt carries, still x FS_b
        L_b = bond_length(t_req / n, bolt["hole_factor"] * cat_row["diameter_mm"] / 1000.0, tau, bolt["fs_bond"],
                          bolt["l_bond_min"])
    free_lengths = np.maximum(bolt["free_min"], through + bolt["free_margin"])
    lengths = free_lengths + L_b
    total = float(lengths.sum())
    # lock-off t_req / n per bolt (<= P_d), not P_d: a larger active force can push the block up-dip and lower FS
    opt.update(n=n, lock_off_kN=t_req / n, bond_length_m=L_b, FS_after=float(fs_of(t_req * u)), spacing_m=float(s), heads=heads,
               ends=heads + lengths[:, None] * u, lengths=lengths, free_lengths=free_lengths, total_length_m=total,
               cost_eur=total * cat_row["unit_price_per_m"], ok=True)
    return opt


def _sort_key(goal):
    if goal == "length":
        return lambda o: (not o["ok"], o["total_length_m"])
    return lambda o: (not o["ok"], math.isnan(o["cost_eur"]), 0.0 if math.isnan(o["cost_eur"]) else o["cost_eur"],
                      o["total_length_m"])


def design_block(block, row, props, catalogue, params=None, bolt=None, goal="cost", diameter_mm=None, type_text=None):
    """Bolt options for one E5 row (solve_block) of status unstable / marginal, best first (DESIGN_E7 2.6).
    catalogue: bolt_catalogue.load_catalogue rows; only rows with a yield, filtered by diameter_mm and/or a text
    in the type (case-insensitive). goal "cost" (priced options first, then least length) or "length".
    -> list of option dicts ([] if the block needs no bolts or no bar qualifies)."""
    if row["status"] not in ("unstable", "marginal") or not np.isfinite(row["force_trend"]):
        return []
    b = dict(BOLT_DEFAULTS, **(bolt or {}))
    fs_of = _fs_function(block, row, props, params)
    cands = [r for r in catalogue if r["yield_kN"] > 0  # NaN / 0 yield: no design load (n = t / P_d)
             and (diameter_mm is None or abs(r["diameter_mm"] - diameter_mm) < 1e-6)
             and (type_text is None or type_text.lower() in r["type"].lower())]
    return sorted((design_option(block, row, fs_of, r, b) for r in cands), key=_sort_key(goal))


def design_support(blocks, e5_rows, props_by_id, catalogue, params=None, bolt=None, goal="cost", **choice):
    """design_block on every unstable / marginal E5 row -> {block id: options best first}."""
    by_id = {b["id"]: b for b in blocks}
    return {r["id"]: design_block(by_id[r["id"]], r, props_by_id[r["id"]], catalogue, params, bolt, goal, **choice)
            for r in e5_rows if r["status"] in ("unstable", "marginal")}


# ---------------------------------------------------------------- Goodman-Bray toe bolts (U96)

def height_above_base(head, base_point, base_normal):
    """L1 = normal distance (m) of the bolt head above the base plane of block 1 (U96: from the real bolt position)."""
    n = np.asarray(base_normal, float)
    return float(abs((np.asarray(head, float) - np.asarray(base_point, float)) @ n) / np.linalg.norm(n))


def toe_bolts(gb, L1, delta, p_design, target=le.TARGET_FS, width=1.0):
    """Bolts at the toe block of a Goodman-Bray column (U96). gb: goodman_bray keywords (y, dx, psi_p, a1, a2,
    crest, phi[, gamma, phi_s]); L1 bolt height above the base of block 1 (no default); delta bolt angle below
    the horizontal (deg). T_toe for FS = target: goodman_bray with tan phi / F (and tan phi_s / F), the FS of
    Goodman & Bray 1976 eq. 15 p. 222 (as goodman_bray_fs). Forces per metre of column width.
    -> dict(T_toe (kN/m), T_t, T_s, n, FS_after (goodman_bray_fs with n p_design / width))."""
    if L1 is None or not L1 > 0:
        raise ValueError("toe_bolts needs the bolt height L1 above the base of block 1 (U96, no default)")
    g = dict(gb)
    phi = g.pop("phi")
    phi_s = g.pop("phi_s", None)
    red = lambda a: float(np.degrees(np.arctan(np.tan(np.radians(a)) / target)))
    r = le.goodman_bray(phi=red(phi), phi_s=None if phi_s is None else red(phi_s), delta=delta, L1=L1, **g)
    n = max(1, math.ceil(r["T_toe"] * width / p_design)) if r["T_toe"] > 0 else 0
    fs = le.goodman_bray_fs(phi=phi, phi_s=phi_s, T=n * p_design / width, delta=delta, L1=L1, **g)
    return dict(T_toe=r["T_toe"], T_t=r["T_t"], T_s=r["T_s"], n=n, FS_after=fs)
