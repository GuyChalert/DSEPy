"""Kinematic tests of rock slopes and rock blocks (E3d; dev/DESIGN_E3.md 2.6, 3, 4). Pure numpy/scipy, no pycc.

Conventions (DESIGN_E3, tests/synthetic.py): x East, y North, z Up, degrees. A plane is (dip, dipdir), its
upward normal n = (sin dip sin dipdir, sin dip cos dipdir, cos dip); a line is (trend, plunge), plunge > 0 down.
Blocks are the Block dicts of rock_blocks.fuse_pieces: faces dict(label, polygon, m = unit normal INTO the
block, area, free); label >= 0 = joint (contact) face, label < 0 (GROUND, BOX) = free face.

Sources actually seen (s22; [V] = not seen in the original):
[DipsP] Rocscience Dips v8 help, tutorial "Kinematic Analysis (Planar Sliding)": daylight envelope + friction
  cone, lateral limits "typically plus/minus 20 or 30 degrees", default 20.
[DipsW] Dips v8 help "Wedge Sliding": intersection inside the friction cone and outside the slope plane;
  "For Wedge Sliding analysis we do not consider lateral limits".
[DipsT] Dips v8 help "Flexural Toppling": slip limit plane dip = slope dip - friction angle (after Goodman
  1980), lateral limits mandatory.
[L4] Eberhardt, EOSC 433 lecture "Kinematic analysis" (UBC 2017), slides 17-18 and 23, after Wyllie & Mah
  2004: planar plane strikes within ~20 deg of the face, daylights, dips > phi; wedge line of intersection
  daylights, plunges < slope dip and > phi; Hocking rule "if the dip direction of one plane lies within the
  included angle between i (trend of the line of intersection) and f (dip direction of face), the wedge will
  slide on only that plane" (slide 23).
[SWt] SWedge Theory Manual "Tetrahedral Wedges" section 3 pp. 12-15: sliding directions and validity tests
  of lifting / one face / two faces, "chapter 9 of Goodman and Shi (1985)".
Markland 1972, Hocking 1976 (IJRMMS 13:225-226), Hoek & Bray 1981, Goodman & Bray 1976, Goodman & Shi 1985
originals: [V], content taken through the pages above.
Numerical tolerances (tol 1e-9, parallel-plane 1e-12): own choice, float64 round-off guards (to confirm).
"""

import logging

import numpy as np
from scipy.optimize import linprog

LOG = logging.getLogger(__name__)

PHI_DEFAULT = 30.0  # global friction angle (deg), c = 0; user answer U38 (2026-12-17)
LAMBDA_DEFAULT = 20.0  # planar lateral limit (deg), [DipsP] default, [L4] slide 17; user answer U38
LAMBDA_TOPPLING = 10.0  # flexural toppling lateral limit (deg), Goodman 1989 [V page]; user answer U38
UNIT_WEIGHT = 27.0  # rock unit weight (kN/m3), user answer U44/U63 (2026-12-17), user-editable


def plane_normal(dip, dipdir):
    """Upward unit normal of a plane (dip, dipdir) in degrees."""
    d, a = np.radians(dip), np.radians(dipdir)
    return np.array([np.sin(d) * np.sin(a), np.sin(d) * np.cos(a), np.cos(d)])


def line_orientation(v):
    """(trend, plunge) of the line along v, taken plunging down (plunge >= 0)."""
    v = np.asarray(v, float)
    v = -v if v[2] > 0 else v
    v = v / np.linalg.norm(v)
    return float(np.degrees(np.arctan2(v[0], v[1])) % 360.0), float(np.degrees(np.arcsin(-v[2])))


def _adiff(a, b):
    """Smallest absolute difference of two azimuths (deg)."""
    return abs((a - b + 180.0) % 360.0 - 180.0)


def apparent_dip(dip, dipdir, trend):
    """Apparent dip of a plane along azimuth `trend`: tan psi_a = tan psi cos(trend - dipdir) (deg; negative
    = rising). Standard stereographic identity (Hoek & Bray 1981 [V page])."""
    return float(np.degrees(np.arctan(np.tan(np.radians(dip)) * np.cos(np.radians(trend - dipdir)))))


def markland_planar(face, plane, phi=PHI_DEFAULT, lam=LAMBDA_DEFAULT):
    """Planar sliding on `plane` (dip, dipdir) through slope `face` (dip, dipdir) ([DipsP]; [L4] slide 17).

    |dipdir_p - dipdir_f| <= lam, phi < dip_p, and the plane daylights: dip_p < apparent dip of the face along
    dipdir_p (the [DipsP] daylight envelope; equals dip_p < dip_f when the dip directions coincide).
    """
    return bool(_adiff(plane[1], face[1]) <= lam and phi < plane[0] < apparent_dip(*face, plane[1]))


def wedge_line(pa, pb):
    """(trend, plunge) of the intersection of planes pa, pb (dip, dipdir); None if parallel."""
    v = np.cross(plane_normal(*pa), plane_normal(*pb))
    return None if np.linalg.norm(v) < 1e-12 else line_orientation(v)


def markland_wedge(face, pa, pb, phi=PHI_DEFAULT):
    """Wedge sliding along the pa-pb intersection I ([DipsW]; [L4] slide 18): phi < plunge_I < apparent dip of
    the face along trend_I. No lateral limit ([DipsW])."""
    line = wedge_line(pa, pb)
    return bool(line is not None and phi < line[1] < apparent_dip(*face, line[0]))


def hocking_single_plane(face, pa, pb):
    """Hocking rule ([L4] slide 23 after Wyllie & Mah 2004; Hocking 1976 [V]): 0 or 1 if the dip direction of
    plane a or b lies within the included angle between the intersection trend and the face dip direction
    (the wedge slides on that plane alone), None if neither (sliding on both, along I)."""
    line = wedge_line(pa, pb)
    if line is None:
        return None
    e = (face[1] - line[0] + 180.0) % 360.0 - 180.0
    for k, p in enumerate((pa, pb)):
        d = (p[1] - line[0] + 180.0) % 360.0 - 180.0
        if d * e > 0 and abs(d) <= abs(e):
            return k
    return None


def flexural_toppling(face, plane, phi=PHI_DEFAULT, lam=LAMBDA_TOPPLING):
    """Flexural toppling on `plane` dipping into the slope ([DipsT] after Goodman 1980; Goodman & Bray 1976 [V]).

    |dipdir_p - (dipdir_f + 180)| <= lam (lateral limits mandatory, [DipsT]; default 10 deg as Goodman [V],
    user answer U38) and interlayer slip: the pole plunges below the slip limit plane of dip dip_f - phi, i.e.
    (90 - dip_p) <= dip_f - phi.
    """
    return bool(_adiff(plane[1], face[1] + 180.0) <= lam and 90.0 - plane[0] <= face[0] - phi)


# ---------------------------------------------------------------- friction (DESIGN_E3 4)

def friction(face, sigma_n=None, disc=None, set_props=None, default=(PHI_DEFAULT, 0.0), zone=None):
    """Mohr-Coulomb (phi_deg, c_kpa) of a face: facet override > set-in-zone > zone > set override > global
    (DESIGN_E3 4; U211 with zone = the block's geological zone, geo_zones / DESIGN_1h; phi and c fall through
    separately, None = not set).

    face: dict with "label" (plane index). disc: Discontinuities dict with optional phi_deg / c_kpa (NaN =
    not set) and set_ids; set_props: {set id: (phi, c)}. sigma_n: hook for Barton-Bandis (U8, DESIGN_U8 7);
    ignored while E3 is Mohr-Coulomb only (U41).
    """
    phi, c = default
    lab = face["label"]
    if lab < 0:
        return phi, c
    if set_props and disc is not None and disc.get("set_ids") is not None:
        phi, c = set_props.get(int(disc["set_ids"][lab]), (phi, c))
    if zone:
        zphi, zc = zone_strength(zone, face, disc)
        phi = phi if zphi is None else zphi
        c = c if zc is None else zc
    if disc is not None:
        if disc.get("phi_deg") is not None and np.isfinite(disc["phi_deg"][lab]):
            phi = float(disc["phi_deg"][lab])
        if disc.get("c_kpa") is not None and np.isfinite(disc["c_kpa"][lab]):
            c = float(disc["c_kpa"][lab])
    return phi, c


ZONE_STRENGTH = ("phi", "c", "phi_r", "jrc", "jcs")  # order of a zone's per-set tuple (geo_zones, DESIGN_1h)


def zone_values(zone, face, disc):
    """{key: value} of the strength inputs (ZONE_STRENGTH) a geological zone sets for a face, key by key
    set-in-zone > zone (U211); keys the zone leaves blank are absent."""
    out = {k: zone[k] for k in ZONE_STRENGTH if zone.get(k) is not None}
    if disc is not None and disc.get("set_ids") is not None and face["label"] >= 0:
        row = zone.get("sets", {}).get(int(disc["set_ids"][face["label"]]), ())
        out.update({k: v for k, v in zip(ZONE_STRENGTH, row) if v is not None})
    return out


def zone_strength(zone, face, disc):
    """(phi, c) a geological zone gives a face, None where it sets nothing: set-in-zone > zone (U211)."""
    z = zone_values(zone, face, disc)
    return z.get("phi"), z.get("c")


# ---------------------------------------------------------------- removability and modes (DESIGN_E3 2.6, 3.2)

def contact_faces(block):
    """Joint faces of a Block merged per label (a non-convex block has several fragments on one plane):
    list of dict(label, m, area, polygons)."""
    out = {}
    for f in block["faces"]:
        if f["label"] < 0:
            continue
        g = out.setdefault(f["label"], dict(label=f["label"], m=np.asarray(f["m"], float), area=0.0, polygons=[]))
        g["area"] += f["area"]
        g["polygons"].append(np.asarray(f["polygon"], float))
    return list(out.values())


def removable(block, tol=1e-9):
    """Removability (Goodman & Shi 1985, Shi's theorem [V page]; DESIGN_E3 2.6): a direction s with s.m_i > 0
    for every joint face exists (non-empty joint pyramid). LP: max t s.t. s.m_i >= t, |s|_inf <= 1, t <= 1.
    Free faces give no constraint. A non-convex block uses all its joint faces (conservative)."""
    M = np.array([f["m"] for f in contact_faces(block)]).reshape(-1, 3)
    if not len(M):
        return True
    res = linprog([0, 0, 0, -1], A_ub=np.hstack([-M, np.ones((len(M), 1))]), b_ub=np.zeros(len(M)),
                  bounds=[(-1, 1)] * 3 + [(None, 1)], method="highs")
    if res.status != 0:  # s = 0, t = 0 is feasible and t <= 1: a failure is numerical, never "not removable"
        raise RuntimeError(f"removability LP failed: {res.message}")
    return bool(-res.fun > tol)


def _unit(v):
    n = np.linalg.norm(v)
    return v / n if n > 0 else np.zeros(3)


def mode_analysis(faces, A, tol=1e-9):
    """Mode of a block under resultant A on its contact faces (Goodman & Shi 1985 ch. 9 via [SWt] 3 pp. 12-15;
    Hoek & Bray vector method [SWt] 4.4 pp. 16-17). faces: list of dict with "m" (unit, into the block).

    -> dict(mode "lifting"|"single"|"double"|"none", faces (indices), s, N (k,), D, n_valid).
    lifting: A.m_i >= 0 on every face. single on i: N_i = -A.m_i > 0, s = unit(A + N_i m_i), D = |A + N_i m_i|,
    s.m_j >= 0 on the other faces. double on i, j: A + N_i m_i + N_j m_j = D s with s = +-unit(m_i x m_j),
    s.A > 0, N_i, N_j > 0, s.m_k >= 0 on the others. "none": no free mode (held), D = 0.
    The first valid mode in that order is returned; n_valid counts all valid modes (exactly 1 for a
    removable block away from the limits, Goodman & Shi uniqueness [V]; > 1 means a numerical edge).
    Tolerances: forces (A.m_i, N) within tol x |A|, unit-vector products (s.m_j) within tol, so the mode does not
    depend on the size of A (s34: the old floor tol x max(|A|, 1) let a 1.3e-10 m3 Ouray block, weight 3.6e-9 kN,
    pass both "single" and a second mode -> "ambiguous").
    """
    A = np.asarray(A, float)
    k, eps = len(faces), tol * np.linalg.norm(A)
    M = np.array([f["m"] for f in faces]).reshape(k, 3)
    an = M @ A
    found = []
    if np.all(an >= -eps):
        found.append(dict(mode="lifting", faces=(), s=_unit(A), N=np.zeros(k), D=float(np.linalg.norm(A))))
    for i in range(k):
        if an[i] >= -eps:
            continue
        r = A - an[i] * M[i]
        r = r if np.linalg.norm(r) > eps else np.zeros(3)  # A normal to the face: no driving force
        s = _unit(r)
        if all(s @ M[j] >= -tol for j in range(k) if j != i):
            N = np.zeros(k)
            N[i] = -an[i]
            found.append(dict(mode="single", faces=(i,), s=s, N=N, D=float(np.linalg.norm(r))))
    for i in range(k):
        for j in range(i + 1, k):
            s = _unit(np.cross(M[i], M[j]))
            if not s.any():
                continue
            s = s if s @ A > 0 else -s
            Ni, Nj, D = np.linalg.solve(np.column_stack([M[i], M[j], -s]), -A)
            if Ni > -eps and Nj > -eps and all(s @ M[q] >= -tol for q in range(k) if q not in (i, j)):
                N = np.zeros(k)
                N[i], N[j] = Ni, Nj
                found.append(dict(mode="double", faces=(i, j), s=s, N=N, D=float(D)))
    out = found[0] if found else dict(mode="none", faces=(), s=np.zeros(3), N=np.zeros(k), D=0.0)
    out["n_valid"] = len(found)
    return out


# ---------------------------------------------------------------- toppling (DESIGN_E3 3.3, U41)

def block_on_incline(b, h, psi, phi):
    """Hoek & Bray block-on-incline chart (Hoek & Bray 1981 ch. 10 [V figure, page]; Wyllie & Mah 2004 ch. 9
    [V]): rectangular block, base b down-dip, height h, on an incline psi, friction phi.
    Sliding iff psi > phi; toppling iff b/h < tan psi (the weight line through the centroid passes the
    down-dip base edge: (h/2) tan psi > b/2, elementary statics)."""
    slide, topple = psi > phi, b / h < np.tan(np.radians(psi))
    return {(False, False): "stable", (True, False): "sliding", (False, True): "toppling",
            (True, True): "sliding+toppling"}[(slide, topple)]


def _inside_convex(p, poly, m, tol):
    e = np.roll(poly, -1, axis=0) - poly
    c = np.cross(e, p - poly) @ m
    return bool(np.all(c >= -tol) or np.all(c <= tol))


def toppling_check(block, base, g=(0.0, 0.0, -1.0)):
    """Own choice (to confirm, U41): the block topples on its base face if the line of the weight through the
    centroid meets the base plane outside the base contact polygon (union of the convex fragments of that
    label). For a rectangular block this is exactly b/h < tan psi (block_on_incline). base: a contact_faces
    entry. A base the weight line does not meet (vertical base) gives False."""
    g, m = np.asarray(g, float), base["m"]
    mg = m @ g
    if abs(mg) < 1e-12:
        return False
    G = np.asarray(block["centroid"], float)
    P = G + (m @ (base["polygons"][0][0] - G)) / mg * g
    tol = 1e-9 * max(base["area"], 1.0)
    return not any(_inside_convex(P, poly, m, tol) for poly in base["polygons"])


def tipping_check(block, faces=None, g=(0.0, 0.0, -1.0)):
    """Tipping of a block about a pivot line through two of its contact points (DESIGN_E3 3.4, user answer U53;
    own statics, no textbook source). For every pair (p, q) of contact-polygon vertices, rotation about the
    line p-q: admissible if no contact vertex x of face i moves into the rock, (a x (x - p)).m_i >= -tol (lifts
    off or slides along its face), driven if the weight does positive work, (a x (G - p)).g > tol (sign of the
    rotation chosen for that), and the base (contact face most facing up, largest -g.m_i) lifts off: some base
    vertex has v.m > tol (a spin of the block on its base is sliding, not tipping). True if one pivot line
    passes. tol = 1e-9 x block size.
    Friction on sliding faces is not counted (kinematic, conservative, U72). On one base face it equals
    toppling_check (test 6 grid)."""
    faces = contact_faces(block) if faces is None else faces
    X = np.vstack([p for f in faces for p in f["polygons"]])
    M = np.vstack([np.tile(f["m"], (len(p), 1)) for f in faces for p in f["polygons"]])
    G, g = np.asarray(block["centroid"], float), np.asarray(g, float)
    base = np.repeat(np.arange(len(faces)) == np.argmin([f["m"] @ g for f in faces]),
                     [sum(len(p) for p in f["polygons"]) for f in faces])
    tol = 1e-9 * max(np.ptp(X, axis=0).max(), 1.0)
    for i in range(len(X)):
        for j in range(i + 1, len(X)):
            a = X[j] - X[i]
            if np.linalg.norm(a) <= tol:
                continue
            a = a / np.linalg.norm(a)
            w = np.cross(a, G - X[i]) @ g
            if abs(w) <= tol:
                continue
            a = a * np.sign(w)
            v = np.einsum("ij,ij->i", np.cross(a, X - X[i]), M)
            if np.all(v >= -tol) and v[base].max() > tol:
                return True
    return False


def block_mechanism(block, r=None, disc=None, set_props=None, default=(PHI_DEFAULT, 0.0)):
    """Mechanism of a Block under resultant r (default its weight direction, (0, 0, -volume)): DESIGN_E3 3.2-3.3.

    Mode by mode_analysis on the merged joint faces; friction check with c = 0 (U41): single face slides if
    D > N tan phi, double face if D > N_i tan phi_i + N_j tan phi_j (FS = 1 test, E5 computes the FS).
    Toppling: single-face blocks by toppling_check on the base; double-face (wedges) and held ("none") blocks
    by tipping_check (user answer U53, DESIGN_E3 3.4). "ambiguous" (more than one valid mode) is logged (U54).
    -> dict(mechanism "falling"|"planar"|"wedge"|"toppling"|"sliding+toppling"|"stable"|"ambiguous",
    mode (mode_analysis dict), labels (contact labels), slides, topples).
    """
    faces = contact_faces(block)
    r = np.array([0.0, 0.0, -block["volume"]]) if r is None else np.asarray(r, float)
    mode = mode_analysis(faces, r)
    phis = [friction(f, None, disc, set_props, default, block.get("zone"))[0] for f in faces]
    slides = mode["mode"] == "lifting" or (mode["mode"] in ("single", "double") and mode["D"] > sum(
        mode["N"][i] * np.tan(np.radians(phis[i])) for i in mode["faces"]))
    if mode["mode"] == "single":
        topples = toppling_check(block, faces[mode["faces"][0]], _unit(r))
    else:
        topples = mode["mode"] in ("double", "none") and tipping_check(block, faces, _unit(r))
    if mode["n_valid"] > 1:
        mech = "ambiguous"
        LOG.warning("block %s: %d valid modes (numerical edge), mechanism 'ambiguous'", block.get("id"),
                    mode["n_valid"])
    elif mode["mode"] == "lifting":
        mech = "falling"
    elif topples:
        mech = "sliding+toppling" if slides else "toppling"
    elif slides:
        mech = "planar" if mode["mode"] == "single" else "wedge"
    else:
        mech = "stable"
    return dict(mechanism=mech, mode=mode, labels=[f["label"] for f in faces], slides=bool(slides),
                topples=bool(topples))


# ---------------------------------------------------------------- table rows (DESIGN_E3 5)

def analyse_blocks(blocks, disc=None, unit_weight=UNIT_WEIGHT, set_props=None, default=(PHI_DEFAULT, 0.0)):
    """One row per Block (find_blocks) for the Kinematics table: dict(id, sets, volume (m3), weight (kN),
    slope_face, removable, mechanism, mode, error, closed_by ("second pass" for open blocks closed by
    find_blocks' second pass, DESIGN_E3 2.2, U49; else None)).

    unit_weight (kN/m3): 27.0 (user answer U44/U63), user-editable; it only scales r = (0, 0, -weight), the mechanism does not depend on it. Not removable (tapered) ->
    mechanism "stable" (DESIGN_E3 2.6). A numerical failure of one block (removable's LP raises
    RuntimeError, a singular solve) is logged and gives mechanism "error" with the message; the others go on.
    """
    rows = []
    for b in blocks:
        row = dict(id=b["id"], sets=b["sets"], volume=float(b["volume"]), weight=b.get("gamma", unit_weight) * float(b["volume"]),
                   slope_face=b.get("slope_face"), removable=None, mechanism="error", mode=None, error=None,
                   closed_by=b.get("closed_by"))
        try:
            row["removable"] = removable(b)
            if row["removable"]:
                r = block_mechanism(b, (0.0, 0.0, -row["weight"]), disc, set_props, default)
                row.update(mechanism=r["mechanism"], mode=r["mode"]["mode"])
            else:
                row["mechanism"] = "stable"
        except (RuntimeError, np.linalg.LinAlgError) as e:
            row["error"] = str(e)
            LOG.warning("block %s: %s", b["id"], e)
        rows.append(row)
    return rows
