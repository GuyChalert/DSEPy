"""Limit equilibrium of rock blocks (E5a solver core; dev/DESIGN_E5.md 2-3). Pure numpy, no pycc.

Conventions (DESIGN_E3/E5): x East, y North, z Up, metres, degrees, kN, kPa, kN/m3. A block is the
Block dict of rock_blocks.fuse_pieces (DESIGN_E5 1) or a convex Piece dict of rock_blocks.py; faces
with label >= 0 are joint (contact) faces, labels < 0 (GROUND, BOX) are free faces. m_i = unit normal of
face i pointing INTO the block. All forces act through the centroid (force equilibrium only, no moments:
Hoek, Practical Rock Engineering 2007 [PRE] p. 7; SWedge Theory
Manual "Tetrahedral Wedges" [SWt] section 6 p. 20).

Sources (cached public Rocscience manuals): [PRE] chapter "A slope stability problem in Hong Kong",
eqs. 1-11 pp. 5-6, as printed in the RocPlane Verification Manual 2022 [RPv] Problem 1 eqs. 1.1.1-1.2.6
pp. 6-9; [SWt] sections 2.1-6 pp. 6-21.
E5b: water_forces ("hoek_bray" planar / two-joint wedge, "hydrostatic", "constant").
E5c: status classes, Barton-Bandis per set (+ Mohr-Coulomb fallback), single-block toppling FS by moments,
Goodman-Bray multi-block toppling, minimum required force (closed form, fixed mode), bolt term in planar_fs_2d.
E5d: required force re-linearised for Barton-Bandis / mode changes (+ SLSQP fallback), toppling required force,
Goodman-Bray side friction (U80) and toe-block toppling (eq. 11).
"""

import logging

import numpy as np

import kinematics
from kinematics import mode_analysis as solve_mode  # Goodman & Shi mode test (DESIGN_E3 3.2), shared with E3/E4

GAMMA_ROCK = 27.0  # kN/m3, user answer U44 (SPEC 5); every function takes gamma as a parameter
TARGET_FS = 1.5  # user answer U10/U45: target FS, user-editable ([PRE] p. 12: 1.5 for long-term design)
BB_RATIO_CAP = 100.0  # user answer U25: JCS / sigma_n <= 100
BB_PHI_CAP = 70.0  # deg, user answer U25 (Hoek, Shear strength of rock discontinuities [PRE] p. 12: > 70 deg
#                    "ceases to have any practical meaning")
log = logging.getLogger(__name__)
GAMMA_WATER = 9.81  # kN/m3, fresh water: 1000 kg/m3 x g 9.81 m/s2 (DESIGN_E5 2)


# ---------------------------------------------------------------- 2D planar helper (DESIGN_E5 3.1)

def critical_crack_depth(H, psi_f, psi_p):
    """Tension crack depth z = H (1 - sqrt(cot psi_f tan psi_p)) ([PRE] eq. 6 p. 6; [RPv] p. 8).

    Depth of the crack giving the minimum FS of a dry slope (Hoek & Bray 1974 via [PRE] p. 7).
    """
    f, p = np.radians(psi_f), np.radians(psi_p)
    return H * (1.0 - np.sqrt(np.tan(p) / np.tan(f)))


def planar_fs_2d(H, psi_f, psi_p, c, phi, gamma, gamma_w, z=None, zw=0.0, Hw=0.0, alpha=0.0, T=0.0, theta=0.0):
    """FS of a 2D planar slide per metre run, upper slope horizontal ([PRE] eqs. 1-11 pp. 5-6).

    No crack (z None): W = gamma H^2 (cot psi_p - cot psi_f) / 2, A = H / sin psi_p,
    U = gamma_w Hw^2 / (4 sin psi_p), V = 0 (eqs. 2-4).
    Crack of depth z, water depth zw in it: W = gamma H^2 [(1 - (z/H)^2) cot psi_p - cot psi_f] / 2,
    A = (H - z) / sin psi_p, U = gamma_w zw A / 2, V = gamma_w zw^2 / 2 (eqs. 7-11).
    FS = [c A + (W (cos psi_p - alpha sin psi_p) - U - V sin psi_p) tan phi]
         / [W (sin psi_p + alpha cos psi_p) + V cos psi_p]                      (eqs. 1 and 5)
    alpha = horizontal seismic coefficient, force alpha W out of the slope. Any consistent units.
    Bolt / external force T (per metre) at RocPlane's plunge theta (deg below the horizontal, pointing into the
    slope; [RPt] 2.4 p. 14, page image s26; user answer U51). [PRE] eq. 5 p. 6 adds T cos t tan phi above and
    -T sin t below, t = angle to the plane normal; here t = 90 - psi_p - theta (own geometry: the force
    presses on the plane with T sin(psi_p + theta) and pulls up-dip with T cos(psi_p + theta)).
    T, theta may be sequences (several forces; a vertical load is theta = 90).
    """
    f, p, ph = np.radians(psi_f), np.radians(psi_p), np.radians(phi)
    if z is None:
        W = 0.5 * gamma * H ** 2 * (1 / np.tan(p) - 1 / np.tan(f))
        A = H / np.sin(p)
        U, V = gamma_w * Hw ** 2 / (4 * np.sin(p)), 0.0
    else:
        W = 0.5 * gamma * H ** 2 * ((1 - (z / H) ** 2) / np.tan(p) - 1 / np.tan(f))
        A = (H - z) / np.sin(p)
        U, V = 0.5 * gamma_w * zw * A, 0.5 * gamma_w * zw ** 2
    t = p + np.radians(np.atleast_1d(theta))
    Tn, Tt = np.sum(np.atleast_1d(T) * np.sin(t)), np.sum(np.atleast_1d(T) * np.cos(t))
    num = c * A + (W * (np.cos(p) - alpha * np.sin(p)) - U - V * np.sin(p) + Tn) * np.tan(ph)
    return num / (W * (np.sin(p) + alpha * np.cos(p)) + V * np.cos(p) - Tt)


# ---------------------------------------------------------------- block faces and loads (DESIGN_E5 2)

def line_vector(trend, plunge):
    """Unit vector of a line (trend, plunge) in degrees, plunge positive down."""
    t, p = np.radians(trend), np.radians(plunge)
    return np.array([np.sin(t) * np.cos(p), np.cos(t) * np.cos(p), -np.sin(p)])


def contact_faces(block):
    """Joint faces of a Block (kinematics.contact_faces: merged per label) or of a Piece:
    list of dict(label, m (into block), area, polygons)."""
    if "vertices" not in block:  # E3 Block (fuse_pieces): faces already carry m and area
        return kinematics.contact_faces(block)
    out = []
    for f in block["faces"]:
        if f["label"] < 0:
            continue
        P = block["vertices"][f["vertices"]]
        a = block["halfspaces"][f["row"], :3]
        m = -a / np.linalg.norm(a)  # half-space a.x + d <= 0 inside: a points out
        area = 0.5 * abs(np.cross(P - P[0], np.roll(P, -1, axis=0) - P[0]).sum(axis=0) @ m)
        out.append(dict(label=int(f["label"]), m=m, area=float(area), polygon=P, polygons=[P]))
    return out


def seismic_vector(weight, kh, kv=0.0, trend=0.0):
    """Pseudo-static force E = kh W h + kv W (0,0,1), h horizontal unit vector of azimuth `trend`.

    [SWt] 2.1.5 p. 10 (E = k gamma V e, one direction); [PRE] eq. 1 p. 5 (alpha W horizontal). Split in a
    horizontal and a vertical coefficient as codes give them (DESIGN_E5 2, own choice to confirm U44);
    kv > 0 points up (lightens the block), kv < 0 down.
    """
    return kh * weight * line_vector(trend, 0.0) + np.array([0.0, 0.0, kv * weight])


def loads(block, gamma=GAMMA_ROCK, water=None, seismic=None, external=()):
    """Load vectors (kN) through the centroid and their sum A, the active resultant.

    W = gamma V (0,0,-1) ([SWt] 2.1.1 p. 6; [PRE] eq. 3 p. 5).
    water: {face label: mean pressure u (kPa)}, "constant" method: U_i = u_i A_i m_i, pushing the block
      off face i ([SWt] 2.1.4 p. 7, inward normal; SWedge VM P6-P7). E5b adds the other methods.
    seismic: (kh, kv, trend) -> seismic_vector. Worst trend: worst_seismic().
    external: iterable of force vectors (kN), e.g. kN * line_vector(trend, plunge) ([SWt] 2.1.2, 2.1.6).
    """
    weight = gamma * block["volume"]
    W = np.array([0.0, 0.0, -weight])
    water = water or {}
    U = sum((water.get(f["label"], 0.0) * f["area"] * f["m"] for f in contact_faces(block)), np.zeros(3))
    E = seismic_vector(weight, *seismic) if seismic else np.zeros(3)
    T = sum((np.asarray(t, float) for t in external), np.zeros(3))
    return dict(weight=weight, W=W, U=U, E=E, T=T, A=W + U + E + T)


# ---------------------------------------------------------------- water (DESIGN_E5 2, slice E5b)

def _clip_z(P, z0, below):
    """Part of a convex polygon (k, 3) with z <= z0 (below) or z >= z0: one Sutherland-Hodgman step."""
    s = z0 - P[:, 2] if below else P[:, 2] - z0
    out = []
    for i in range(len(P)):
        j = (i + 1) % len(P)
        if s[i] >= 0:
            out.append(P[i])
        if s[i] * s[j] < 0:
            out.append(P[i] + s[i] / (s[i] - s[j]) * (P[j] - P[i]))
    return np.array(out).reshape(-1, 3)


def _integral(polys, u, z_lo=-np.inf, z_hi=np.inf):
    """Exact integral over convex polygons, clipped to z_lo <= z <= z_hi, of a pressure u(z) linear there:
    sum of area x u(centroid z) (a linear field integrates to its centroid value times the area)."""
    total = 0.0
    for P in polys:
        if np.isfinite(z_hi):
            P = _clip_z(P, z_hi, True)
        if np.isfinite(z_lo) and len(P):
            P = _clip_z(P, z_lo, False)
        if len(P) < 3:
            continue
        c = np.cross(P[1:-1] - P[0], P[2:] - P[0])
        n = c.sum(axis=0)
        if not n.any():
            continue
        a = 0.5 * c @ (n / np.linalg.norm(n))
        G = (a[:, None] * (P[0] + P[1:-1] + P[2:])).sum(axis=0) / (3.0 * a.sum())
        total += a.sum() * u(G[2])
    return total


CRACK_MIN_DIP = 70.0  # deg, own choice (to confirm U85): RocPlane VM P2 (Sharma) varies the crack dip 90 -> 70
#                       ([RPv] 1.2.1 p. 19); [PRE] Fig. 7 p. 6 and "Factor of safety and probability of failure"
#                       p. 10 use a vertical crack behind the crest
CRACK_MAX_SKEW = 45.0  # deg, own choice (to confirm U86): crack dip direction within this of the block's downhill


def find_crack_face(faces):
    """Tension-crack face of a block (user answer U64/U65): the steepest joint face dipping >= CRACK_MIN_DIP
    on the uphill side, i.e. its inward normal points downhill (horizontal part within CRACK_MAX_SKEW of the
    area-weighted horizontal inward normal of the flatter joint faces = their down-dip direction).
    faces = contact_faces(block). -> label or None (no flatter base face or no candidate), logged."""
    dip = {f["label"]: np.degrees(np.arccos(min(1.0, abs(f["m"][2])))) for f in faces}
    base = [f for f in faces if dip[f["label"]] < CRACK_MIN_DIP]
    down = sum(f["area"] * f["m"][:2] for f in base) if base else np.zeros(2)
    best = None
    for f in faces:
        h = f["m"][:2]
        n = np.linalg.norm(h) * np.linalg.norm(down)
        if dip[f["label"]] >= CRACK_MIN_DIP and n > 0 and h @ down >= n * np.cos(np.radians(CRACK_MAX_SKEW)):
            if best is None or dip[f["label"]] > dip[best]:
                best = f["label"]
    if best is None:
        log.info("tension crack: no joint face dipping >= %.0f deg on the uphill side, no crack", CRACK_MIN_DIP)
    else:
        log.info("tension crack: face %s chosen automatically (dip %.1f deg)", best, dip[best])
    return best


def _zs(polys):
    return np.concatenate([np.asarray(P)[:, 2] for P in polys])


def water_forces(block, method="hoek_bray", fill=0.0, pressures=None, gamma_w=GAMMA_WATER, crack="auto",
                 set_ids=None):
    """Water on the joint faces -> {face label: mean pressure u_i = P_i / A_i (kPa)}, the form loads(water=)
    takes (force U_i = u_i A_i m_i, pushing the block off face i, [SWt] 2.1.4 p. 7).

    fill = r in [0, 1]; crack = label of the tension-crack joint face (user override), None = no crack,
    "auto" = find_crack_face (U64/U65; used by "hoek_bray" only).
    "constant": u_i = pressures[label] (or pressures[set_ids[label]] if set_ids is given) ([SWt] p. 7).
    "hoek_bray", planar block (one joint face + optional crack; [PRE] eqs. 4, 10, 11 pp. 5-6, [RPt] 2.1.2-2.1.3):
      no crack: Hw = r H (H = height of the base face), tent in z on the base: u = gw (z - z_toe) up to mid
      height, gw (z_toe + Hw - z) above, 0 above z_toe + Hw  -> gw Hw^2 / (4 sin psi_p) per metre (eq. 4).
      crack: zw = r z (z = vertical extent of the crack face); crack face hydrostatic below its water line
      (-> gw zw^2 / 2, eq. 11), base linear from gw zw at the crack base to 0 at the toe (-> gw zw A / 2, eq. 10).
    "hoek_bray", two-joint wedge ([SWt] p. 8, after Hoek & Bray 1981 ch. 8 [V]; p^3 read on the page, s20):
      no crack: U = (1/6) p^3 gw Hw sum_{i=1,2} a_i m_i, Hw = vertical height of the line of intersection;
      crack:    U = (1/3) p^3 gw Hw sum_{i=1..3} a_i m_i, Hw = depth of the crack base below the upper face.
    "hydrostatic" (own choice, to confirm U44): horizontal table z_w = z_min + r (z_max - z_min) over the block
      vertices, u = gw max(0, z_w - z) on every joint face (free faces dry); twice the Hoek-Bray U on a planar
      block without crack (DESIGN_E5 2).
    """
    faces = contact_faces(block)
    if method == "constant":
        pressures = pressures or {}
        return {f["label"]: float(pressures.get(set_ids[f["label"]] if set_ids is not None else f["label"], 0.0))
                for f in faces}
    polys = {f["label"]: f["polygons"] for f in faces}
    P = dict.fromkeys(polys, 0.0)
    gw = gamma_w
    if method == "hydrostatic":
        if "vertices" in block:
            z = block["vertices"][:, 2]
        else:
            z = _zs([f["polygon"] for f in block["faces"]])
        zw = z.min() + fill * (z.max() - z.min())
        for lab, pl in polys.items():
            P[lab] = _integral(pl, lambda zz: gw * (zw - zz), z_hi=zw)
    elif method == "hoek_bray":
        if isinstance(crack, str) and crack == "auto":
            crack = find_crack_face(faces)
        else:
            log.info("tension crack: face %s set by the user", crack)
        joints = [lab for lab in polys if lab != crack]
        # shortcut: crack depth = vertical extent of the crack face, exact for a vertical crack under a
        # horizontal upper face; upgrade to the upper-face plane above the crack base if sloping crests matter.
        zc = _zs(polys[crack]) if crack is not None else None
        if len(joints) == 1:
            base = joints[0]
            z0 = _zs(polys[base]).min()
            if crack is None:
                Hw = fill * (_zs(polys[base]).max() - z0)
                zm = z0 + Hw / 2
                P[base] = (_integral(polys[base], lambda zz: gw * (zz - z0), z_hi=zm)
                           + _integral(polys[base], lambda zz: gw * (z0 + Hw - zz), z_lo=zm, z_hi=z0 + Hw))
            else:
                zcb, zw = zc.min(), fill * (zc.max() - zc.min())
                P[base] = _integral(polys[base], lambda zz: gw * zw * (zz - z0) / (zcb - z0))
                P[crack] = _integral(polys[crack], lambda zz: gw * (zcb + zw - zz), z_hi=zcb + zw)
        elif len(joints) == 2:
            if crack is None:
                a, b = (np.vstack(polys[lab]) for lab in joints)
                shared = a[np.linalg.norm(a[:, None] - b[None], axis=2).min(axis=1) < 1e-6 * (1 + np.abs(a).max())]
                u_mean = fill ** 3 * gw * np.ptp(shared[:, 2]) / 6.0
            else:
                u_mean = fill ** 3 * gw * np.ptp(zc) / 3.0
            return {lab: float(u_mean) for lab in polys}
        else:
            raise ValueError(f"hoek_bray water needs a planar or two-joint wedge block, got {len(joints)} joints")
    else:
        raise ValueError(f"unknown water method {method!r}")
    return {f["label"]: P[f["label"]] / f["area"] for f in faces}


# ---------------------------------------------------------------- mode and FS (DESIGN_E5 3)

def classify(FS, target=TARGET_FS):
    """Status of a block (user answer U10/U45): FS < 1 unstable, 1 <= FS < target marginal, else stable.
    FS NaN (e.g. a set with no phi / c given) -> "unknown", logged (own choice, to confirm U97: never "stable")."""
    if np.isnan(FS):
        log.warning("FS is NaN (missing strength input?), status unknown")
        return "unknown"
    return "unstable" if FS < 1.0 else "marginal" if FS < target else "stable"


def barton_bandis_phi(sigma_n, phi_r, jrc, jcs, i=0.0, ratio_cap=BB_RATIO_CAP, phi_cap=BB_PHI_CAP):
    """Mobilised friction angle (deg) of Barton-Bandis: tau = sigma_n tan(phi_r + JRC log10(JCS / sigma_n))
    (Barton & Choubey 1977 via Hoek [PRE] "Shear strength of rock discontinuities" eq. 6 p. 5 (PDF p. 79)
    and the Figure 9 spreadsheet p. 13 (PDF p. 87); [SWt] 5.2.2 p. 19),
    and a waviness angle i NOT added to the JRC-JCS peak but to the residual angle only: phi = max(peak, phi_r + i)
    (ISRM 1978 Suggested methods ... discontinuities, IJRMMS 15 p. 345-346; user s90b, 1l-J3 DESIGN_J3 §2.5;
    before s90c i was added to the peak). Caps U25: JCS / sigma_n <= ratio_cap, total angle <= phi_cap.
    sigma_n, JCS same units.
    """
    ratio = min(jcs / sigma_n, ratio_cap) if sigma_n > 0 else ratio_cap
    return min(max(phi_r + jrc * np.log10(ratio), phi_r + i), phi_cap)


BB_KEYS = ("phi_r", "jrc", "jcs")


def _strength(label, p, sigma_n):
    """(tan phi, c, fell_back) of a face: p = (phi, c) Mohr-Coulomb, or a dict with phi, c and the Barton-Bandis
    inputs phi_r, jrc, jcs (+ optional i). A dict missing one of them falls back to Mohr-Coulomb (U24).
    Optional dict keys gamma_tanphi / gamma_c (limit-state M2 partial factors, bolt_design 1l-B) divide the result."""
    if not isinstance(p, dict):
        return np.tan(np.radians(p[0])), p[1], False
    g_t, g_c = p.get("gamma_tanphi", 1.0), p.get("gamma_c", 1.0)
    if all(p.get(k) is not None and np.isfinite(p[k]) for k in BB_KEYS):
        phi = barton_bandis_phi(sigma_n, p["phi_r"], p["jrc"], p["jcs"], p.get("i") or 0.0)
        return np.tan(np.radians(phi)) / g_t, 0.0, False
    log.warning("face %s: Barton-Bandis input missing (%s), Mohr-Coulomb fallback (U24)", label,
                [k for k in BB_KEYS if p.get(k) is None or not np.isfinite(p[k])])
    return np.tan(np.radians(p["phi"])) / g_t, p.get("c", 0.0) / g_c, True


def factor_of_safety(block, A, props):
    """FS of a block under resultant A (kN) (DESIGN_E5 3, 4).

    props: {face label: (phi_deg, c_kpa)} Mohr-Coulomb, or {label: dict(phi, c, phi_r, jrc, jcs[, i])} for
    Barton-Bandis (JCS in kPa like sigma_n; c = 0), Mohr-Coulomb (phi, c) if one input is missing (U24).
    FS = sum over sliding faces (c_i A_i + N_i tan phi_i) / D ([SWt] 5.2.1 p. 18, 6.3 pp. 20-21;
    [PRE] eq. 1 p. 5 in 2D). N_i are effective (water is inside A); sigma_n = N_i / A_i ([SWt] 5.1 p. 18), no
    iteration (N from equilibrium alone, DESIGN_E5 4). Lifting: FS = 0 ([SWt] 6.2 p. 20). No free mode or
    D = 0: FS = inf.
    -> dict(FS, mode, faces (labels), s, N (k,), D, R, sigma_n (k,), labels (k,), phi_eff (k,, NaN off the
    sliding faces), fallback (labels that fell back to Mohr-Coulomb), status (classify, target 1.5)).
    """
    faces = contact_faces(block)
    area = np.array([f["area"] for f in faces])
    r = solve_mode(faces, A)
    sigma = r["N"] / area
    R, phi_eff, fallback = 0.0, np.full(len(faces), np.nan), []
    for i in r["faces"]:
        lab = faces[i]["label"]
        tphi, c, fb = _strength(lab, props[lab], sigma[i])
        R += c * area[i] + r["N"][i] * tphi
        phi_eff[i] = np.degrees(np.arctan(tphi))
        if fb:
            fallback.append(lab)
    if r["mode"] == "lifting":
        FS = 0.0
    else:
        FS = R / r["D"] if r["D"] > 0 else np.inf
    return dict(FS=float(FS), mode=r["mode"], faces=tuple(faces[i]["label"] for i in r["faces"]),
                s=r["s"], N=r["N"], D=r["D"], R=float(R), sigma_n=sigma, phi_eff=phi_eff,
                labels=[f["label"] for f in faces], fallback=tuple(fallback), status=classify(FS))


def _tangent(label, p, sigma_n):
    """Tangent strength line of a face at sigma_n: (tan phi_t, c_t) with tau ~ c_t + sigma tan phi_t (Mohr-Coulomb:
    the line itself; Barton-Bandis: central difference of tau(sigma) = sigma tan phi_BB(sigma), DESIGN_E5 5)."""
    if not isinstance(p, dict) or not all(p.get(k) is not None and np.isfinite(p[k]) for k in BB_KEYS):
        tphi, c, _ = _strength(label, p, sigma_n)
        return tphi, c
    def tau(s):
        return s * _strength(label, p, s)[0]
    h = 1e-6 * max(abs(sigma_n), 1e-6)
    t = (tau(sigma_n + h) - tau(sigma_n - h)) / (2 * h)
    return t, tau(sigma_n) - t * sigma_n


def _single_face_force(face, p, A, target):
    """Minimum-norm T of the single-face candidate on `face` (DESIGN_E5 5) for a lifting block: N0 = -A.m < 0,
    D0 = |A - (A.m) m|, strength line at sigma = 0. Two linear conditions: the closed form a.T >= b of
    required_force and contact N(T) = N0 - m.T >= 1e-6 |A| (margin own choice: at N = 0 mode_analysis still
    says lifting, FS 0). Min |T| over the single-active and both-active cases."""
    m = face["m"]
    N0 = -A @ m
    r = A + N0 * m
    D0 = np.linalg.norm(r)
    s = r / D0 if D0 > 0 else np.zeros(3)
    tphi, c = _tangent(face["label"], p, 0.0)
    G = np.array([-tphi * m - target * s, -m])
    h = np.array([target * D0 - c * face["area"] - tphi * N0, 1e-6 * np.linalg.norm(A) - N0])
    cands = [h[i] * G[i] / (G[i] @ G[i]) for i in (0, 1)]
    if abs(np.linalg.det(G @ G.T)) > 1e-12 * (G[0] @ G[0]) * (G[1] @ G[1]):
        cands.append(G.T @ np.linalg.solve(G @ G.T, h))
    ok = [x for x in cands if np.all(G @ x >= h - 1e-9 * (1 + np.abs(h)))]
    return min(ok, key=np.linalg.norm)


def required_force(block, A, props, target=TARGET_FS, max_iter=50):
    """Smallest active force T* (kN) through the centroid that brings FS to `target` (DESIGN_E5 5, own
    derivation to confirm U45). Fixed mode: N_i(T) = N_i0 + n_i.T, D(T) = D0 + s.T, so FS(T) = F* is
    a.T = b with a = sum tan phi_i n_i - F* s, b = D0 (F* - FS0); T* = b a / |a|^2 (minimum norm).
    Single face: |a|^2 = F*^2 + tan^2 phi, T* at beta below the up-dip direction with tan beta = tan phi / F*
    (F* = 1: beta = phi, the Hoek & Bray optimum anchor angle, Hoek & Bray 1981 ch. 7 / Wyllie & Mah 2004
    6.5 via DESIGN_E5 5). FS0 >= F* or mode "none" at T = 0 -> T* = 0. Lifting (s39): the smallest single-face
    candidate (_single_face_force, contact kept) is taken if it reaches F*, else SLSQP from it.
    Barton-Bandis (phi depends on sigma_n(T)) and mode changes: the closed form is re-linearised at the
    current T (tangent strength c_t + sigma tan phi_t, mode and s re-solved at A + T) until |dT| <= 1e-9 (1 +
    |T|) (Newton on the KKT point of min |T| s.t. FS = F*; Mohr-Coulomb in a fixed mode: one step). No
    convergence in max_iter rounds, or the converged T leaves a sliding mode: scipy SLSQP (min |T|^2 s.t.
    FS(A + T) >= F*, FS from the full solver), logged (own choice, DESIGN_E5 5).
    -> dict(T (3,), magnitude, trend, plunge (deg, positive down), mode (at A + T*), FS0, method
    ("none" | "closed form" | "slsqp"), iterations).
    """
    fs = factor_of_safety(block, A, props)
    out = dict(T=np.zeros(3), magnitude=0.0, trend=np.nan, plunge=np.nan, mode=fs["mode"], FS0=fs["FS"],
               method="none", iterations=0)
    if fs["mode"] not in ("single", "double", "lifting") or fs["FS"] >= target:
        return out
    faces = contact_faces(block)
    T, ok = np.zeros(3), False
    if fs["mode"] == "lifting":  # DESIGN_E5 5: the single-face candidates press the block back on a face
        T = min((_single_face_force(f, props[f["label"]], A, target) for f in faces), key=np.linalg.norm)
        fs = factor_of_safety(block, A + T, props)
        ok, it = fs["mode"] in ("single", "double") and fs["FS"] >= target * (1 - 1e-6), 0
        max_iter = 0  # the Newton step below ignores contact (N >= 0): not exact on a lifting block, SLSQP instead
    for it in range(1, max_iter + 1):
        if fs["mode"] not in ("single", "double"):
            break
        idx = [fs["labels"].index(lab) for lab in fs["faces"]]  # fs["faces"] holds labels, not positions (s78)
        M = np.array([faces[i]["m"] for i in idx])
        if fs["mode"] == "single":
            n = -M  # N = -A.m
        else:
            n = -np.linalg.inv(np.column_stack([M[0], M[1], -fs["s"]]))[:2]  # [Ni, Nj, D] = solve([mi mj -s], -A)
        tc = [_tangent(faces[i]["label"], props[faces[i]["label"]], fs["sigma_n"][i]) for i in idx]
        tphi = np.array([t for t, _ in tc])
        a = tphi @ n - target * fs["s"]
        # tangent line through the current point: R_lin(T) = R(T), so g(T) = D (FS - F*)
        T_new = (a @ T + fs["D"] * (target - fs["FS"])) * a / (a @ a)
        dT, T = np.linalg.norm(T_new - T), T_new
        fs = factor_of_safety(block, A + T, props)
        if dT <= 1e-9 * (1.0 + np.linalg.norm(T)):
            ok = fs["mode"] in ("single", "double") and abs(fs["FS"] - target) <= 1e-6 * target
            break
    method = "closed form"
    if not ok:
        from scipy.optimize import minimize
        log.warning("required_force: fixed point did not settle (mode %s, FS %.6g after %d rounds), SLSQP "
                    "fallback", fs["mode"], fs["FS"], it)
        res = minimize(lambda x: x @ x, T, jac=lambda x: 2 * x, method="SLSQP",
                       constraints=[dict(type="ineq", fun=lambda x: factor_of_safety(block, A + x, props)["FS"]
                                         - target)], options=dict(ftol=1e-12, maxiter=200))
        T, method = res.x, "slsqp"
        fs = factor_of_safety(block, A + T, props)
        if fs["FS"] < target * (1 - 1e-6):  # res.success can be False at the optimum (flat line search)
            log.warning("required_force: SLSQP ended below the target (FS %.6g, %s)", fs["FS"], res.message)
    u = T / np.linalg.norm(T) if np.linalg.norm(T) > 0 else np.full(3, np.nan)
    out.update(T=T, magnitude=float(np.linalg.norm(T)), trend=float(np.degrees(np.arctan2(u[0], u[1])) % 360),
               plunge=float(np.degrees(np.arcsin(-u[2]))), mode=fs["mode"], method=method, iterations=it)
    return out


# ---------------------------------------------------------------- toppling (DESIGN_E5 3.2, U46)

def toppling_fs(block, forces, base):
    """Toppling FS of one block = resisting / overturning moments about the worst edge of its base (DESIGN_E5
    3.2, own choice confirmed by U46; Wyllie & Mah 2004 ch. 9, Hoek & Bray 1981 ch. 10 [V]).
    forces: load vectors (kN) through the centroid (e.g. loads()["W"], ["U"], ["E"], ["T"]); each is split in
    its part normal to the base and its part in the base plane, each part's moment counted resisting or
    overturning by its sign. base: a contact_faces entry (m into the block). Rectangle b x h on psi, weight
    only: (b/h) / tan psi (test). -> dict(FS, edge (p, q), axis (unit, + tips towards the edge), M_res,
    M_over); FS inf if nothing overturns.
    """
    m, G = base["m"], np.asarray(block["centroid"], float)
    parts = [x for F in forces for x in ((np.asarray(F, float) @ m) * m, F - (np.asarray(F, float) @ m) * m)]
    best = dict(FS=np.inf, edge=None, M_res=0.0, M_over=0.0)
    for P in base["polygons"]:
        c0 = P.mean(axis=0)
        for p, q in zip(P, np.roll(P, -1, axis=0)):
            o = np.cross(q - p, m)
            o = o if o @ (p - c0) > 0 else -o  # in-plane, away from the base
            ax = np.cross(m, o) / np.linalg.norm(o)  # positive rotation tips the top towards o
            Ms = np.array([np.cross(G - p, F) @ ax for F in parts])
            over, res = Ms[Ms > 0].sum(), -Ms[Ms < 0].sum()
            FS = res / over if over > 0 else np.inf
            if FS < best["FS"]:
                best = dict(FS=float(FS), edge=(p, q), axis=ax, M_res=float(res), M_over=float(over))
    return best


def governing(fs_slide, fs_topple):
    """sliding+toppling: the lower FS governs (user answer U46). -> (FS, "sliding" | "toppling")."""
    return (fs_topple, "toppling") if fs_topple < fs_slide else (fs_slide, "sliding")


def required_topple_force(block, forces, base, target=TARGET_FS):
    """Smallest force T (kN) through the centroid G that lifts the toppling FS to `target` (DESIGN_E5 5,
    own derivation to confirm U45): about the worst edge (point p, axis ax of toppling_fs) T must add the
    resisting moment dM = F* M_over - M_res; the moment of T is T.(ax x r), r = G - p, so the minimum-norm T is
    -dM (ax x r) / |ax x r|^2, |T| = dM / |r_perp| (r_perp = r normal to the edge). Both parts of T (normal to
    and in the base) then resist, so toppling_fs(forces + [T]) = F* on that edge.
    If another edge then governs (e.g. T's up-dip part tips the block about the up-dip edge), scipy SLSQP
    (min |T|^2 s.t. toppling_fs over all edges >= F*) from that T, logged (own choice, to confirm U95).
    -> dict(T (3,), magnitude, FS0, FS (after, all edges), method ("none" | "closed form" | "slsqp")).
    """
    r0 = toppling_fs(block, forces, base)
    out = dict(T=np.zeros(3), magnitude=0.0, FS0=r0["FS"], FS=r0["FS"], method="none")
    if r0["FS"] >= target:
        return out
    v = np.cross(r0["axis"], np.asarray(block["centroid"], float) - r0["edge"][0])
    T = -(target * r0["M_over"] - r0["M_res"]) * v / (v @ v)
    def fs_of(x):
        return toppling_fs(block, list(forces) + [x], base)["FS"]
    fs, method = fs_of(T), "closed form"
    if fs < target * (1 - 1e-9):
        from scipy.optimize import minimize
        log.warning("required_topple_force: another base edge governs after T (FS %.6g < %.6g), SLSQP", fs, target)
        res = minimize(lambda x: x @ x, T, jac=lambda x: 2 * x, method="SLSQP", options=dict(ftol=1e-12),
                       constraints=[dict(type="ineq", fun=lambda x: fs_of(x) - target)])
        T, method = res.x, "slsqp"
        fs = fs_of(T)
        if fs < target * (1 - 1e-6):
            log.warning("required_topple_force: SLSQP ended below the target (FS %.6g, %s)", fs, res.message)
    out.update(T=T, magnitude=float(np.linalg.norm(T)), FS=fs, method=method)
    return out


def goodman_bray(y, dx, psi_p, a1, a2, crest, phi, gamma=GAMMA_ROCK, delta=0.0, phi_s=None, L1=None):
    """Goodman & Bray (1976) multi-block (column) toppling on a stepped base (Toppling of rock slopes, ASCE
    Rock Eng. for Foundations and Slopes pp. 201-234: eqs. 4-7 p. 213, 10-12 p. 215; Example 1 Table 1 p. 217;
    copy cached src-cache/s32/gb1976.pdf, public on rocscience.com).
    y: block heights from the toe (block 1) up; crest: number of the crest block; dx block width; psi_p base
    dip (deg); a1, a2 per-block constants (eq. 4). phi: base friction mu_b = tan phi; phi_s: side friction
    mu_s between columns (U80; default = phi, as the paper, which says p. 213 "may be easily modified to allow
    for independent values of mu"). Side shear Q = mu_s P (sides slip, p. 213), base S = mu_b R (eq. 9).
    Weights W_n = gamma y_n dx. From the top, P_n = 0:
      M_n = y_n - a2 (n >= crest) else y_n;  L_n = y_n (n > crest) else y_n - a1                  (eq. 4)
      toppling P_{n-1,t} = [P_n (M_n - mu_s dx) + W_n/2 (y_n sin psi - dx cos psi)] / L_n        (eq. 5)
      sliding  P_{n-1,s} = P_n - W_n (mu_b cos psi - sin psi) / (1 - mu_b mu_s)                (eq. 10)
      P_{n-1} = the larger (block topples if t > s), 0 if both < 0 (stable) (p. 215).
    Eq. 10 with mu_s: own derivation from eq. 6 (R_n = W cos psi - mu_s (P_{n-1} - P_n)), eq. 7 and
    S_n = mu_b R_n; equal to the paper's for mu_s = mu_b.
    Toe support of block 1, cable delta below the horizontal (p. 215), the greater of
      sliding  T_s = [P_1 (1 - mu_b mu_s) - W_1 (mu_b cos psi - sin psi)] / (mu_b sin(psi + delta) + cos(psi + delta))
                                                                                                (eq. 12)
      toppling T_t = [W_1/2 (y_1 sin psi - dx cos psi) + P_1 (y_1 - mu_s dx)] / (L1 cos(psi + delta))  (eq. 11)
    with L1 the cable height above the base of block 1; L1 None: T_t not computed (warning if block 1 topples).
    -> dict(P (n,) = P_{n-1} per block from the toe, mode per block, T_toe = max(T_t, T_s, 0), T_s, T_t).
    """
    p, mu = np.radians(psi_p), np.tan(np.radians(phi))
    mus = mu if phi_s is None else np.tan(np.radians(phi_s))
    P, Ps, modes = 0.0, [], []
    for n in range(len(y), 0, -1):
        yn = y[n - 1]
        W = gamma * yn * dx
        M = yn - a2 if n >= crest else yn
        L = yn if n > crest else yn - a1
        Pt = (P * (M - mus * dx) + W / 2 * (yn * np.sin(p) - dx * np.cos(p))) / L if L > 0 else -np.inf
        Pss = P - W * (mu * np.cos(p) - np.sin(p)) / (1 - mu * mus)
        if n == 1:
            P1, W1 = P, W
        P = max(Pt, Pss, 0.0)
        modes.append("stable" if P == 0.0 else "toppling" if Pt > Pss else "sliding")
        Ps.append(P)
    pd = p + np.radians(delta)
    Ts = (P1 * (1 - mu * mus) - W1 * (mu * np.cos(p) - np.sin(p))) / (mu * np.sin(pd) + np.cos(pd))
    if L1 is None:
        Tt = np.nan
        if modes[-1] == "toppling":
            log.warning("goodman_bray: block 1 topples but no cable height L1 given; T_toe from sliding only")
    else:
        Tt = (W1 / 2 * (y[0] * np.sin(p) - dx * np.cos(p)) + P1 * (y[0] - mus * dx)) / (L1 * np.cos(pd))
    return dict(P=np.array(Ps[::-1]), mode=modes[::-1], T_toe=float(max(Ts, np.nan_to_num(Tt, nan=0.0), 0.0)),
                T_s=float(Ts), T_t=float(Tt))


def goodman_bray_fs(y, dx, psi_p, a1, a2, crest, phi, gamma=GAMMA_ROCK, T=0.0, delta=0.0, phi_s=None, L1=None):
    """FS = mu_available / mu_required (Goodman & Bray 1976 eq. 15 p. 222): mu_required = the smallest mu whose
    toe support T_toe is <= the installed T. Bisection on mu to 1e-10 (T_toe falls as mu grows). With a side
    friction phi_s (U80) both tan phi and tan phi_s are divided by the same FS (own choice, to confirm U93)."""
    ratio = 1.0 if phi_s is None else np.tan(np.radians(phi_s)) / np.tan(np.radians(phi))
    lo, hi = 1e-6, 50.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        r = goodman_bray(y, dx, psi_p, a1, a2, crest, np.degrees(np.arctan(mid)), gamma, delta,
                         np.degrees(np.arctan(mid * ratio)), L1)
        if r["T_toe"] <= T:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-10:
            break
    if hi * hi * ratio >= 1.0:  # eqs. 10 and 12 divide by 1 - mu_b mu_s: sign flips past 1, result not reliable
        log.warning("goodman_bray_fs: required mu_b %.3f (mu_b mu_s %.3f >= 1), outside eqs. 10/12; FS unreliable",
                    hi, hi * hi * ratio)
    return float(np.tan(np.radians(phi)) / hi)


def worst_seismic(block, A_static, weight, props, kh, kv=0.0):
    """Most unfavourable pseudo-static direction: lowest FS over horizontal azimuths and the kv sign.

    Search on 72 azimuths (5 deg) x 2 signs, then a 0.05 deg grid over +-5 deg around the best
    (own choice, to confirm U44; DESIGN_E5 2 asks for golden section, a fine grid is simpler and as good
    to 0.05 deg). -> (FS result dict of the worst case, trend_deg, kv used).
    """
    best = None
    for sign in ((1.0, -1.0) if kv else (1.0,)):
        cur = None  # refine around the best azimuth of this kv sign, not of the other one
        for grid in (np.arange(0.0, 360.0, 5.0), None):
            if grid is None:
                grid = cur[1] + np.arange(-5.0, 5.0001, 0.05)
            for t in grid:
                fs = factor_of_safety(block, A_static + seismic_vector(weight, kh, sign * kv, t), props)
                if cur is None or fs["FS"] < cur[0]["FS"]:
                    cur = (fs, float(t % 360.0), sign * kv)
        if best is None or cur[0]["FS"] < best[0]["FS"]:
            best = cur
    return best


# ---------------------------------------------------------------- E5d pipeline (DESIGN_E5 7, slice E5d item 4)
STABILITY_DEFAULTS = dict(gamma=GAMMA_ROCK, fill=0.0, kh=0.0, kv=0.0, seismic_trend=None, target=TARGET_FS)


def _trend_plunge(T):
    """(trend, plunge) in degrees of a force vector (plunge positive down), NaN for T = 0 (as required_force)."""
    n = np.linalg.norm(T)
    if n == 0:
        return np.nan, np.nan
    u = T / n
    return float(np.degrees(np.arctan2(u[0], u[1])) % 360), float(np.degrees(np.arcsin(-u[2])))


def _joined(values, fmt="{:.4g}"):
    return ";".join(fmt.format(float(v)) for v in values)


def solve_block(block, row, props, params=None, crack="auto"):
    """Everything E5 computes for one block -> one result row (DESIGN_E5 7; CSV columns of stability_export).

    row: the block's kinematics.analyse_blocks row (mechanism, removable). props: {face label: (phi, c) or
    Barton-Bandis dict} as factor_of_safety. params: STABILITY_DEFAULTS keys (gamma 27 U44, fill r, kh, kv,
    seismic_trend None = worst (worst_seismic, U44), target 1.5 U10/U45). crack: "auto" / None / label (U64/U65).
    Same rules as the Kinematics table (gui_kinematics.block_fs): "ambiguous" / "error" -> "unknown"; not
    removable -> "not removable" (K2, DESIGN_S82 §1: was "stable", so 1d could not tell it from removable and stable), FS not computed; water "hoek_bray" on <= 2 joint faces besides the crack, else
    "hydrostatic" (DESIGN_E5 2); toppling on a single base by moments, sliding+toppling the lower FS (U46);
    toppling without a single base (tipping wedge, U53): FS NaN = "unknown". Seismic E enters A (sliding) and the
    toppling loads. Required force (active, U45) only for FS < target: required_force for sliding,
    required_topple_force when toppling governs. Goodman-Bray columns (goodman_bray, U46/U96) are not part of this
    per-block row: E3 gives no ordered column row (own choice, to confirm U166).
    """
    p = dict(STABILITY_DEFAULTS, **(params or {}))
    p["gamma"] = block.get("gamma", p["gamma"])  # geological zone unit weight (1h, geo_zones.tag_blocks)
    mech = row["mechanism"]
    faces = contact_faces(block)
    found = find_crack_face(faces) if isinstance(crack, str) and crack == "auto" else crack
    out = dict(id=row["id"], sets=" ".join(f"J{int(s)}" for s in row.get("sets", block.get("sets", ()))),
               zone=(block.get("zone") or {}).get("name", ""),
               volume=float(block["volume"]), weight=p["gamma"] * float(block["volume"]), mechanism=mech,
               FS=np.nan, required_force_kN=0.0, force_trend=np.nan, force_plunge=np.nan, status="stable",
               governs="", mode_faces="", FS_topple=np.nan, N_kN="", sigma_n_kPa="", phi_eff_deg="",
               water_method="", fill=p["fill"], kh=p["kh"], kv=p["kv"], seismic_trend=np.nan, target_FS=p["target"],
               crack=found, T=np.zeros(3), error=None)
    if mech in ("ambiguous", "error"):
        out["status"] = "unknown"
        return out
    if not row.get("removable"):  # tapered / not removable: stable whatever the strength (DESIGN_E3 2.6)
        out["status"] = "not removable"
        return out
    try:
        if p["fill"] > 0:
            out["water_method"] = "hoek_bray" if len([f for f in faces if f["label"] != found]) <= 2 else "hydrostatic"
        water = water_forces(block, out["water_method"], p["fill"], crack=crack) if p["fill"] > 0 else None
        ld = loads(block, p["gamma"], water)
        A, E = ld["A"], np.zeros(3)
        if p["kh"] or p["kv"]:
            trend, kv = p["seismic_trend"], p["kv"]
            if trend is None:
                _, trend, kv = worst_seismic(block, A, ld["weight"], props, p["kh"], p["kv"])
            E = seismic_vector(ld["weight"], p["kh"], kv, trend)
            A = A + E
            out.update(seismic_trend=float(trend), kv=kv)
        fs = factor_of_safety(block, A, props)
        FS, gov, base = fs["FS"], "sliding", None
        if mech in ("toppling", "sliding+toppling"):
            if fs["mode"] == "single":
                base = next(f for f in faces if f["label"] == fs["faces"][0])
                ft = toppling_fs(block, [ld["W"], ld["U"], E], base)["FS"]
                FS, gov = (ft, "toppling") if mech == "toppling" else governing(FS, ft)
                out["FS_topple"] = float(ft)
            else:  # shortcut: tipping FS of wedges / held blocks not wired (as gui_kinematics.block_fs)
                FS, gov = np.nan, "toppling"
        k = [fs["labels"].index(lab) for lab in fs["faces"]]
        out.update(FS=float(FS), status=classify(FS, p["target"]), governs=gov, mode_faces=fs["mode"] + ":" +
                   ",".join(str(lab) for lab in fs["faces"]), N_kN=_joined(fs["N"][k]),
                   sigma_n_kPa=_joined(fs["sigma_n"][k]), phi_eff_deg=_joined(fs["phi_eff"][k], "{:.2f}"))
        if out["status"] in ("unstable", "marginal"):
            T = (required_topple_force(block, [ld["W"], ld["U"], E], base, p["target"]) if gov == "toppling"
                 else required_force(block, A, props, p["target"]))["T"]
            out.update(T=T, required_force_kN=float(np.linalg.norm(T)))
            out["force_trend"], out["force_plunge"] = _trend_plunge(T)
    except Exception as e:  # one bad block must not stop the run (as analyse_blocks)
        log.warning("block %s: stability failed: %s", block.get("id"), e)
        out.update(status="unknown", error=str(e))
    return out


def analyse_stability(blocks, rows, disc, params=None, set_props=None, cracks=None, ignored=(), bb_by_set=None,
                      phi=kinematics.PHI_DEFAULT, c=0.0, progress=None):
    """solve_block on every block of a Kinematics run (rows of analyse_blocks, same order as needed) that is
    not ignored -> list of result rows. Strength per face: kinematics.friction (facet > set_props > global
    (phi, c), U38); bb_by_set {set id: dict(phi_r, jrc, jcs[, i])} turns a set's faces to Barton-Bandis (U8; a
    missing input falls back to Mohr-Coulomb, U24). cracks {block id: crack}. progress(i, n) -> False cancels
    (rows done so far are returned, logged)."""
    by_id = {b["id"]: b for b in blocks}
    todo = [r for r in rows if r["id"] not in set(ignored)]
    out = []
    for i, r in enumerate(todo):
        if progress is not None and progress(i, len(todo)) is False:
            log.info("analyse_stability cancelled after %d of %d blocks", i, len(todo))
            break
        b = by_id[r["id"]]
        props = {}
        for f in contact_faces(b):
            fphi, fc = kinematics.friction(f, None, disc, set_props, (phi, c), b.get("zone"))
            sid = int(disc["set_ids"][f["label"]]) if disc is not None and disc.get("set_ids") is not None else None
            zv = kinematics.zone_values(b["zone"], f, disc) if b.get("zone") else {}
            zbb = {k: zv[k] for k in BB_KEYS if k in zv}
            if zbb:  # zone Barton-Bandis inputs (user s92); a missing one falls back to Mohr-Coulomb (U24)
                props[f["label"]] = dict(phi=fphi, c=fc, **{k: zbb.get(k, np.nan) for k in BB_KEYS})
            elif bb_by_set and sid in bb_by_set and not zv:  # any zone strength outranks the set's (U211, U221)
                props[f["label"]] = dict(phi=fphi, c=fc, **bb_by_set[sid])
            else:
                props[f["label"]] = (fphi, fc)
        out.append(solve_block(b, r, props, params, (cracks or {}).get(r["id"], "auto")))
    return out
