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
from scipy.optimize import brentq, minimize_scalar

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
    # ---- 1l-B (dev/DESIGN_E7.md 3; user answers 2026-12-19)
    mode="passive",  # "passive" dowel (default every block) or "tensioned" anchor (3.1)
    statics=None,  # None: passive FS for passive dowels, active for tensioned anchors (U206); "active" / "passive" forces
    grout_free=True,  # U203: grout the free length too; the bond inside the block is the stripping check (SWedge F3)
    share="equal",  # load share between the bolts of a block (3.2a): "equal" or "sum" (SWedge)
    temporary=False,  # U189: friction bolts / expansion shells only for temporary support
    method="FS",  # "FS" (target FS on the block, factors above) or "limit_state" (preset fields below, 3.3)
    tensioned_factor=0.60,  # steel limit x ultimate for tensioned anchors, FS method: PTI via UFGS 31 68 13 1.1.3.1 p. 9
    # tensioned free / bond lengths: NZGS 2023 4.2.3 p. 11 and p. 18 (A_bolting_blocks 1.2-1.3); lower = warning
    t_free_min_bar=3.0, t_free_min_strand=4.5, t_free_margin=1.5, t_bond_min=3.0, t_bond_max=10.0,
    fs_gb=2.0,  # grout-bar bond: NZGS 5.4.1.7 p. 18 reduction factor 0.5
    grout_table=None,  # None -> GROUT
    shell_length=0.3,  # m, bonded length of an expansion shell anchor (shell + tail). Own choice
    # limit-state fields (filled by preset(); every one editable)
    gamma_tanphi=1.25, gamma_c=1.25, fs_d=1.0, gamma_a=1.1, xi=1.0, gamma_s=1.15,
    preset="EN 1997-1 DA1-C2",  # name only, for the CSV / report (the factors above are what the design uses)
)
LS_KEYS = ("gamma_tanphi", "gamma_c", "gamma_a", "xi", "gamma_s")
# Grout-bar ultimate bond tau_gb (kPa). Cement: NZGS 2023 5.4.1.7 p. 18 (2.0 MPa deformed bar / strand; 5.0 coarse
# threadbar; UCS 40 MPa). Resin: maker value (U205), Minova Lokset J Series TDS (APAC) p. 2: pull-out >= 150 kN for a
# 21.7 mm bar encapsulated 250 mm in a 35 mm hole -> 150 / (pi 0.0217 0.25) = 8.80 MPa (South African roof bolting
# guideline SIM 020205 2.2 p. 5: 140 kN, 20 mm bar, 250 mm -> 8.9 MPa). A lab / test-site value, not a design value.
GROUT = {"cement": dict(tau_gb_kpa=2000.0, tau_gb_threadbar_kpa=5000.0, source="NZGS 2023 5.4.1.7 p. 18"),
         "resin": dict(tau_gb_kpa=8800.0, tau_gb_threadbar_kpa=8800.0, source="maker value: Minova Lokset J TDS p. 2")}
# Limit-state presets (dev/DESIGN_E7.md 3.3). EN 1997-1:2004 Annex A: Table A.4 M2 1.25 / 1.25; Table A.12 anchors
# gamma_a 1.1 (R1, R2, R4), 1.0 (R3); Table A.14 slopes gamma_R;e R2 1.1 (JRC 2013 worked examples Table 3.2.2 p. 20);
# DA2* (user 2026-12-19): effects x 1.35 (Table A.3) and resistance / 1.1, so FS_d = 1.485 on the unfactored block.
# EN gives no xi for a calculated anchor resistance (xi 1.0). Italy NTC 2018: M2 tan phi 1.25, c' 1.4 (Tab. 6.2.II),
# FS_d gamma_R 1.1 (Tab. 6.8.I), anchors gamma_R 1.2 permanent / 1.1 temporary (Tab. 6.6.I) x xi_a3 (Tab. 6.6.III).
# Steel f_yk / 1.15 (NTC 4.1.2.1.1.3; EN 1992). Water and seismic loads: factor 1.0 (user 2026-12-19).
PRESETS = {
    "EN 1997-1 DA1-C2": dict(gamma_tanphi=1.25, gamma_c=1.25, fs_d=1.0, gamma_a=1.1, xi=1.0, gamma_s=1.15),
    "EN 1997-1 DA2*": dict(gamma_tanphi=1.0, gamma_c=1.0, fs_d=1.35 * 1.1, gamma_a=1.1, xi=1.0, gamma_s=1.15),
    "EN 1997-1 DA3": dict(gamma_tanphi=1.25, gamma_c=1.25, fs_d=1.0, gamma_a=1.0, xi=1.0, gamma_s=1.15),
    "Italy NTC 2018": dict(gamma_tanphi=1.25, gamma_c=1.4, fs_d=1.1, gamma_a=1.2, xi=1.80, gamma_s=1.15),
    "France NF P94-282 / NF P94-270": {},  # U202: the user will provide the standards
}
NTC_XI_A3 = {1: 1.80, 2: 1.75, 3: 1.70, 4: 1.65, 5: 1.60}  # Tab. 6.6.III, >= 5 profiles -> 1.60
FLAT_HOLE_DEG = 10.0  # B3 note: holes flatter than ~5-10 deg need a grout tube or resin (A_bolting_blocks 5, unverified)


def preset(name, temporary=False, profiles=1):
    """Limit-state fields of a preset (PRESETS), with the NTC anchor factors for temporary / permanent support and
    the number of investigation profiles. The France preset is empty (U202) -> ValueError."""
    if not PRESETS[name]:
        raise ValueError(f"preset {name!r} has no values yet (U202: the user will provide the standards)")
    out = dict(PRESETS[name])
    if name.startswith("Italy"):
        out.update(gamma_a=1.1 if temporary else 1.2, xi=NTC_XI_A3[min(max(int(profiles), 1), 5)])
    return out


def factored_props(props, gamma_tanphi, gamma_c):
    """Face strengths with the M partial factors: tan phi / gamma_tanphi, c / gamma_c (Mohr-Coulomb tuples rebuilt,
    Barton-Bandis dicts get the gamma keys read by limit_equilibrium._strength)."""
    out = {}
    for k, p in props.items():
        if isinstance(p, dict):
            out[k] = dict(p, gamma_tanphi=gamma_tanphi, gamma_c=gamma_c)
        else:
            out[k] = (math.degrees(math.atan(math.tan(math.radians(p[0])) / gamma_tanphi)), p[1] / gamma_c)
    return out


def _passive(bolt):
    return bolt["statics"] == "passive" if bolt["statics"] else bolt["mode"] == "passive"


def tensioned(cat_row, bolt):
    """Expansion shells are always tensioned (Hoek PRE pp. 2-4); friction bolts never."""
    k = cat_row["kind"]
    return k == "expansion_shell" or (bolt["mode"] == "tensioned" and k not in bc.FRICTION_KINDS)


def steel_limit(cat_row, bolt):
    """Steel capacity of one bolt (kN): limit state f_yk / gamma_s; FS method tensioned 0.60 x ultimate, passive
    load_factor x yield (U171); rows without yield (friction bolts) use the break load. NaN if no value."""
    y, u = cat_row["yield_kN"], cat_row["ultimate_kN"]
    f = u if cat_row["kind"] in bc.FRICTION_KINDS and not y > 0 else y  # NaN > 0 is False; bars need a yield
    if bolt["method"] == "limit_state":
        return f / bolt["gamma_s"]
    if tensioned(cat_row, bolt):
        return bolt["tensioned_factor"] * u
    return bolt["load_factor"] * f


def bond_per_m(cat_row, bolt):
    """Bond resistance per metre (kN/m) = min(grout-bar pi d_bar tau_gb / fs_gb, grout-rock pi d_hole tau_gr / f_rock)
    (3.2; NZGS 5.4.1.7, Schroeder & Swanston 1992 eq. 1); f_rock = fs_bond (FS method) or gamma_a xi (limit state).
    Friction bolts: the row's bond_kN_per_m as given (pull tests; SWedge 'Split Set / Swellex'). NaN if unknown."""
    if cat_row["kind"] in bc.FRICTION_KINDS:
        return cat_row["bond_kN_per_m"]
    d = cat_row["diameter_mm"] / 1000.0  # hollow bar: outer diameter (catalogue nominal OD)
    g = (bolt["grout_table"] or GROUT)["resin" if cat_row["kind"] == "resin_bar" else "cement"]
    tau_gb = g["tau_gb_threadbar_kpa"] if "threadbar" in cat_row["type"].lower() else g["tau_gb_kpa"]
    tau_gr = (bolt["bond_table"] or BOND_ULT_KPA)[bolt["rock"]]
    f_rock = bolt["gamma_a"] * bolt["xi"] if bolt["method"] == "limit_state" else bolt["fs_bond"]
    return min(math.pi * d * tau_gb / bolt["fs_gb"], math.pi * bolt["hole_factor"] * d * tau_gr / f_rock)


def per_bolt(cat_row, bolt, through, load):
    """Lengths and capacities of the bolts of one option (3.1, 3.2). through: (k,) distance head -> rear joint face;
    load: the force the bond beyond the joint must carry (steel limit, or t_req / n with bond_for "force").
    -> dict(free (k,), bond (m), steel, beyond (kN), inside (k,) stripping (inf = not checked), R (k,), notes)."""
    k, ten, notes = cat_row["kind"], tensioned(cat_row, bolt), []
    steel, q = steel_limit(cat_row, bolt), bond_per_m(cat_row, bolt)
    plate = cat_row.get("plate_kN", math.nan)
    plate0 = plate if plate > 0 else 0.0
    if k == "expansion_shell":
        L_b = bolt["shell_length"]
        f_rock = bolt["gamma_a"] * bolt["xi"] if bolt["method"] == "limit_state" else bolt["fs_bond"]
        beyond = cat_row["anchor_kN"] / f_rock
    else:
        l_min = bolt["t_bond_min"] if ten else bolt["l_bond_min"]
        L_b = max(l_min, load / q)
        beyond = q * L_b
    if ten:
        f_min = bolt["t_free_min_strand"] if k == "strand" else bolt["t_free_min_bar"]
        free = np.maximum(f_min, through + bolt["t_free_margin"])
        if (f_min < (4.5 if k == "strand" else 3.0) or bolt["t_free_margin"] < 1.5
                or (k != "expansion_shell" and bolt["t_bond_min"] < 3.0)):
            notes.append("below code minimum (NZGS 2023: free >= 3 m bar / 4.5 m strand, joint + 1.5 m, bond >= 3 m)")
        if k != "expansion_shell" and L_b > bolt["t_bond_max"]:
            notes.append(f"bond {L_b:.2f} m above the {bolt['t_bond_max']:g} m maximum (NZGS 2023 p. 18)")
    elif k in bc.FRICTION_KINDS:
        free = np.asarray(through, float)  # bonded over its whole length (SWedge friction bolt model)
    else:
        free = np.maximum(bolt["free_min"], through + bolt["free_margin"])
    if k in bc.FRICTION_KINDS or (not ten and bolt["grout_free"]):
        inside = q * np.asarray(through, float) + plate0  # SWedge grouted dowel F3 = P + B Lw
    elif plate > 0:
        inside = np.full(len(free), plate)
    else:
        inside = np.full(len(free), np.inf)
        notes.append("head plate not checked (no plate_kN)")
    R = np.minimum(np.minimum(steel, beyond), inside)
    return dict(free=free, bond=L_b, steel=steel, beyond=beyond, inside=inside, R=R, notes=notes)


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


def passive_direction(fs_of, target, trend, limits, hint):
    """Plunge in limits (trend of T* kept) with the least force along the bolt for FS = target (passive statics):
    bounded scalar search (scipy minimize_scalar, xatol 0.01 deg) plus both limits. Planar check: passive FS
    W sin psi = W cos psi tan phi + T (sin theta tan phi + cos theta) needs least T at tan theta = tan phi (theta =
    bolt angle to the plane, any target), i.e. plunge phi - psi (test_passive_direction_planar)."""
    f = lambda p: _force_along(lambda t: fs_of(t * le.line_vector(trend, p)), target, hint)
    lo, hi = limits
    ends = [(f(lo), lo), (f(hi), hi)]
    r = minimize_scalar(lambda p: f(p) if np.isfinite(f(p)) else 1e30, bounds=(lo, hi), method="bounded",
                        options=dict(xatol=0.01))
    t, p = min(ends + [(r.fun, float(r.x))], key=lambda x: x[0] if np.isfinite(x[0]) else 1e30)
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


def _fs_function(block, row, props, params, check=True, passive=False):
    """FS(t u) of the block with a force vector added, rebuilt from the E5 row (same loads as solve_block).
    passive (U206, user 2026-12-19): the bolt force adds to the resistance instead of lowering the driving force
    (SWedge 'passive' support; Hoek PRE "Planar failure" eq. with T cos theta in the numerator):
    FS = (R(A + T) + D(A) - D(A + T)) / D(A), the active FS being R(A + T) / D(A + T). Exact while the sliding mode
    and direction stay those of A (planar block); shortcut: a mode change under T uses the same formula.
    Toppling needs no change: toppling_fs already counts every resisting moment on the resisting side."""
    p = dict(le.STABILITY_DEFAULTS, **(params or {}))
    p["gamma"] = block.get("gamma", p["gamma"])  # geological zone unit weight (1h)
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
        r = le.factor_of_safety(block, A + T, props)
        slide = r["FS"]
        if passive and fs0["D"] > 0 and fs0["mode"] != "lifting" and r["mode"] != "lifting":
            slide = (r["R"] + fs0["D"] - r["D"]) / fs0["D"]
        if base is None:
            return slide
        top = le.toppling_fs(block, [ld["W"], ld["U"], E, T], base)["FS"]
        return top if row["mechanism"] == "toppling" else min(slide, top)  # U46: the lower governs
    if check and not np.isclose(fs_of(np.zeros(3)), row["FS"], rtol=1e-6):
        log.warning("block %s: rebuilt FS %.6g differs from the E5 row FS %.6g", row["id"], fs_of(np.zeros(3)), row["FS"])
    fs_of.A = A  # gravity + water + seismic, for required_force on E5-stable blocks (limit state, s90)
    return fs_of


def design_option(block, row, fs_of, cat_row, bolt):
    """One catalogue bar on one block (DESIGN_E7 2.1-2.5, 3) -> option dict. fs_of: FS(force vector) of the block
    (factored in limit-state mode); target = row target_FS (FS method) or bolt fs_d (limit state)."""
    trend, plunge, u = drill_direction(row["force_trend"], row["force_plunge"], (bolt["plunge_min"], bolt["plunge_max"]))
    ls = bolt["method"] == "limit_state"
    target = bolt["fs_d"] if ls else row["target_FS"]
    if _passive(bolt):  # the active optimum (2.1) is not the passive one (bolt at phi to the plane): search the plunge
        trend, plunge, u = passive_direction(fs_of, target, trend, (bolt["plunge_min"], bolt["plunge_max"]),
                                             row["required_force_kN"])
    steel = steel_limit(cat_row, bolt)
    fs0 = float(fs_of(np.zeros(3)))
    t_req = _force_along(lambda t: fs_of(t * u), target, row["required_force_kN"])
    n_force = max(1, math.ceil(t_req / steel)) if np.isfinite(t_req) and t_req > 0 else 0
    ten = tensioned(cat_row, bolt)
    share = "equal" if ten else bolt["share"]  # tensioned anchors: one lock-off load for all (EN 1537 / NZGS)
    load = lambda n: steel if bolt.get("bond_for") != "force" else t_req / n
    faces = _faces(block)
    free = [f for f in faces if f["label"] == GROUND and u @ f["m"] > 1e-9]
    pb0 = per_bolt(cat_row, bolt, np.zeros(1), steel)
    opt = dict(type=cat_row["type"], maker=cat_row["maker"], diameter_mm=cat_row["diameter_mm"], design_load_kN=steel,
               kind=cat_row["kind"], mode="tensioned" if ten else "passive", method=bolt["method"], share=share,
               target_FS=target, grout_free=bool(bolt["grout_free"]), preset=bolt["preset"] if ls else "",
               **{k: bolt[k] if ls else math.nan for k in LS_KEYS}, capacity_kN=math.nan, strip_min_kN=math.nan,
               trend=trend, plunge=plunge, t_required_kN=t_req, n=0, lock_off_kN=math.nan, FS_before=fs0, FS_after=math.nan,
               spacing_m=math.nan, heads=np.zeros((0, 3)), ends=np.zeros((0, 3)), lengths=np.zeros(0),
               bond_length_m=pb0["bond"], free_min_m=bolt["free_min"], free_margin_m=bolt["free_margin"],
               free_lengths=np.zeros(0), total_length_m=math.nan, cost_eur=math.nan,
               price_status=cat_row.get("price_status", "none"), price_source=cat_row.get("source_url", ""),
               price_date=cat_row.get("date", ""), ok=False, note="")
    if t_req == 0.0:  # limit state can pass a block E5 calls marginal
        opt.update(ok=True, FS_after=fs0, total_length_m=0.0, cost_eur=0.0, note="meets the design FS without bolts")
        return opt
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
        if len(heads) < n_force:
            continue
        pb = per_bolt(cat_row, bolt, np.array(through), load(len(heads)))
        # 3.2a: "equal" = each bolt carries t_req / n <= its own R_i (every anchor verified alone, EN 1537 / NZGS);
        # "sum" = each bolt gives its own min(F1, F2, F3), summed (SWedge grouted dowel / friction bolt model)
        if (len(heads) * pb["R"].min() if share == "equal" else pb["R"].sum()) >= t_req * (1 - 1e-12):
            break
    else:
        opt["note"] = (f"does not fit: {len(heads)} valid heads at s_min, {n_force} bolts needed"
                       if len(heads) < n_force else
                       f"does not fit: bolt capacity too low at s_min ({len(heads)} bolts, {t_req:.1f} kN needed)")
        return opt
    heads, through = np.array(heads), np.array(through)
    n = len(heads)
    lengths = pb["free"] + pb["bond"]
    total = float(lengths.sum())
    notes = list(pb["notes"])
    if plunge < FLAT_HOLE_DEG:
        notes.append(f"hole flatter than ~5-10 deg: use a grout tube (fill from the bottom of the hole) or resin")
    # load per bolt t_req / n (lock-off when tensioned), not P_d: a larger active force can push the block up-dip
    opt.update(n=n, lock_off_kN=t_req / n, bond_length_m=pb["bond"], FS_after=float(fs_of(t_req * u)),
               spacing_m=float(s), heads=heads, ends=heads + lengths[:, None] * u, lengths=lengths,
               free_lengths=pb["free"], total_length_m=total, capacity_kN=float(pb["R"].min()),
               strip_min_kN=float(pb["inside"].min()), cost_eur=total * cat_row["unit_price_per_m"], ok=True,
               note="; ".join(notes))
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
    Limit state (user 2026-12-19, s90): E5 'stable' rows (removable, FS >= target) are re-checked with the factored
    strengths too; their bolt direction is the active required force T* of the factored block for FS_d
    (le.required_force; shortcut: sliding only, toppling moments carry no strength factor). A block that meets FS_d
    gets one ok option with n 0.
    -> list of option dicts ([] if the block needs no bolts or no bar qualifies)."""
    b = dict(BOLT_DEFAULTS, **(bolt or {}))
    ls = b["method"] == "limit_state"
    if row["status"] not in (("unstable", "marginal", "stable") if ls else ("unstable", "marginal")):
        return []
    if row["status"] != "stable" and not np.isfinite(row["force_trend"]):
        return []
    if ls:
        fprops = factored_props(props, b["gamma_tanphi"], b["gamma_c"])
        fs_of = _fs_function(block, row, fprops, params, check=False, passive=_passive(b))
        if row["status"] == "stable":
            T = le.required_force(block, fs_of.A, fprops, b["fs_d"])["T"]
            trend, plunge = le._trend_plunge(T)
            row = dict(row, force_trend=trend if np.isfinite(trend) else 0.0,
                       force_plunge=plunge if np.isfinite(plunge) else 0.0, required_force_kN=float(np.linalg.norm(T)))
    else:
        fs_of = _fs_function(block, row, props, params, passive=_passive(b))
    cands = []
    for r in catalogue:
        r = dict(r, kind=bc.kind(r))
        if not (diameter_mm is None or abs(r["diameter_mm"] - diameter_mm) < 1e-6) or not (
                type_text is None or type_text.lower() in r["type"].lower()):
            continue
        if not steel_limit(r, b) > 0:  # NaN / 0: no steel value, no design load (n = t / P_d)
            continue
        if (not bc.permanent(r) and not b["temporary"]) or (b["mode"] == "tensioned" and r["kind"] in bc.FRICTION_KINDS):
            continue  # U189: friction / expansion only as temporary support; friction bolts cannot be tensioned
        if not (bond_per_m(r, b) > 0 if r["kind"] != "expansion_shell" else r["anchor_kN"] > 0):
            log.info("bolt %s %s: no bond / anchor value, skipped", r["type"], r["maker"])
            continue
        cands.append(r)
    return sorted((design_option(block, row, fs_of, r, b) for r in cands), key=_sort_key(goal))


def design_support(blocks, e5_rows, props_by_id, catalogue, params=None, bolt=None, goal="cost", per_block=None,
                   **choice):
    """design_block on every unstable / marginal E5 row -> {block id: options best first}. per_block {block id:
    bolt overrides} (e.g. dict(mode="tensioned"), B1 per-block tick) on top of bolt."""
    import geo_zones
    by_id = {b["id"]: b for b in blocks}
    per_block = per_block or {}
    table = dict(bolt or {}).get("bond_table") or BOND_ULT_KPA
    return {r["id"]: design_block(by_id[r["id"]], r, props_by_id[r["id"]], catalogue, params,
                                  dict(bolt or {}, **geo_zones.bolt_overrides(by_id[r["id"]], table),
                                       **per_block.get(r["id"], {})), goal, **choice)
            for r in e5_rows if r["status"] in ("unstable", "marginal")
            or (r["status"] == "stable" and dict(bolt or {}).get("method") == "limit_state")}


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
