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
Not yet: required force across a mode change (SLSQP fallback) and Barton-Bandis fixed point for it (E5d).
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
    """Status of a block (user answer U10/U45): FS < 1 unstable, 1 <= FS < target marginal, else stable."""
    return "unstable" if FS < 1.0 else "marginal" if FS < target else "stable"


def barton_bandis_phi(sigma_n, phi_r, jrc, jcs, i=0.0, ratio_cap=BB_RATIO_CAP, phi_cap=BB_PHI_CAP):
    """Mobilised friction angle (deg) of Barton-Bandis: tau = sigma_n tan(phi_r + JRC log10(JCS / sigma_n))
    (Barton & Choubey 1977 via Hoek [PRE] "Shear strength of rock discontinuities" eq. 6 p. 5 (PDF p. 79)
    and the Figure 9 spreadsheet p. 13 (PDF p. 87); [SWt] 5.2.2 p. 19),
    plus a waviness angle i (Patton phi_b + i, [PRE] same chapter eq. 4;
    DESIGN_U8 7.3). Caps U25: JCS / sigma_n <= ratio_cap, total angle <= phi_cap. sigma_n, JCS same units.
    """
    ratio = min(jcs / sigma_n, ratio_cap) if sigma_n > 0 else ratio_cap
    return min(phi_r + jrc * np.log10(ratio) + i, phi_cap)


BB_KEYS = ("phi_r", "jrc", "jcs")


def _strength(label, p, sigma_n):
    """(tan phi, c, fell_back) of a face: p = (phi, c) Mohr-Coulomb, or a dict with phi, c and the Barton-Bandis
    inputs phi_r, jrc, jcs (+ optional i). A dict missing one of them falls back to Mohr-Coulomb (U24)."""
    if not isinstance(p, dict):
        return np.tan(np.radians(p[0])), p[1], False
    if all(p.get(k) is not None and np.isfinite(p[k]) for k in BB_KEYS):
        phi = barton_bandis_phi(sigma_n, p["phi_r"], p["jrc"], p["jcs"], p.get("i") or 0.0)
        return np.tan(np.radians(phi)), 0.0, False
    log.warning("face %s: Barton-Bandis input missing (%s), Mohr-Coulomb fallback (U24)", label,
                [k for k in BB_KEYS if p.get(k) is None or not np.isfinite(p[k])])
    return np.tan(np.radians(p["phi"])), p.get("c", 0.0), True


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


def required_force(block, A, props, target=TARGET_FS):
    """Smallest active force T* (kN) through the centroid that brings FS to `target` (DESIGN_E5 5, own
    derivation to confirm U45). Fixed mode: N_i(T) = N_i0 + n_i.T, D(T) = D0 + s.T, so FS(T) = F* is
    a.T = b with a = sum tan phi_i n_i - F* s, b = D0 (F* - FS0); T* = b a / |a|^2 (minimum norm).
    Single face: |a|^2 = F*^2 + tan^2 phi, T* at beta below the up-dip direction with tan beta = tan phi / F*
    (F* = 1: beta = phi, the Hoek & Bray optimum anchor angle, Hoek & Bray 1981 ch. 7 / Wyllie & Mah 2004
    6.5 via DESIGN_E5 5). FS0 >= F* or no sliding mode -> T* = 0.
    shortcut: Barton-Bandis faces use their phi_eff at T = 0 and the mode is not re-checked after T*; upgrade
    with the fixed point + SLSQP fallback of DESIGN_E5 5 (E5d).
    -> dict(T (3,), magnitude, trend, plunge (deg, positive down), mode, FS0).
    """
    fs = factor_of_safety(block, A, props)
    out = dict(T=np.zeros(3), magnitude=0.0, trend=np.nan, plunge=np.nan, mode=fs["mode"], FS0=fs["FS"])
    if fs["mode"] not in ("single", "double") or fs["FS"] >= target:
        return out
    faces = contact_faces(block)
    M = np.array([faces[i]["m"] for i in fs["faces"]])
    if fs["mode"] == "single":
        n = -M  # N = -A.m
    else:
        n = -np.linalg.inv(np.column_stack([M[0], M[1], -fs["s"]]))[:2]  # [Ni, Nj, D] = solve([mi mj -s], -A)
    tphi = np.tan(np.radians(fs["phi_eff"][list(fs["faces"])]))
    a = tphi @ n - target * fs["s"]
    T = fs["D"] * (target - fs["FS"]) * a / (a @ a)
    u = T / np.linalg.norm(T)
    out.update(T=T, magnitude=float(np.linalg.norm(T)), trend=float(np.degrees(np.arctan2(u[0], u[1])) % 360),
               plunge=float(np.degrees(np.arcsin(-u[2]))))
    return out


# ---------------------------------------------------------------- toppling (DESIGN_E5 3.2, U46)

def toppling_fs(block, forces, base):
    """Toppling FS of one block = resisting / overturning moments about the worst edge of its base (DESIGN_E5
    3.2, own choice confirmed by U46; Wyllie & Mah 2004 ch. 9, Hoek & Bray 1981 ch. 10 [V]).
    forces: load vectors (kN) through the centroid (e.g. loads()["W"], ["U"], ["E"], ["T"]); each is split in
    its part normal to the base and its part in the base plane, each part's moment counted resisting or
    overturning by its sign. base: a contact_faces entry (m into the block). Rectangle b x h on psi, weight
    only: (b/h) / tan psi (test). -> dict(FS, edge (p, q), M_res, M_over); FS inf if nothing overturns.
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
                best = dict(FS=float(FS), edge=(p, q), M_res=float(res), M_over=float(over))
    return best


def governing(fs_slide, fs_topple):
    """sliding+toppling: the lower FS governs (user answer U46). -> (FS, "sliding" | "toppling")."""
    return (fs_topple, "toppling") if fs_topple < fs_slide else (fs_slide, "sliding")


def goodman_bray(y, dx, psi_p, a1, a2, crest, phi, gamma=GAMMA_ROCK, delta=0.0):
    """Goodman & Bray (1976) multi-block (column) toppling on a stepped base (Toppling of rock slopes, ASCE
    Rock Eng. for Foundations and Slopes pp. 201-234: eqs. 8-12 pp. 214-215; Example 1 Table 1 p. 217;
    copy cached src-cache/s32/gb1976.pdf, public on rocscience.com).
    y: block heights from the toe (block 1) up; crest: number of the crest block; dx block width; psi_p base
    dip (deg); a1, a2 per-block constants (eqs. 2-3); phi friction on bases and sides (same mu, as the paper).
    Weights W_n = gamma y_n dx. From the top, P_n = 0:
      M_n = y_n - a2 (n >= crest) else y_n;  L_n = y_n (n > crest) else y_n - a1
      toppling P_{n-1,t} = [P_n (M_n - mu dx) + W_n/2 (y_n sin psi - dx cos psi)] / L_n      (eq. 8)
      sliding  P_{n-1,s} = P_n - W_n (mu cos psi - sin psi) / (1 - mu^2)                      (eq. 10)
      P_{n-1} = the larger (block topples if t > s), 0 if both < 0 (stable) (p. 215).
    Toe support (block 1 slides) at delta below the horizontal: T = P_0 (1 - mu^2) / (mu sin(psi + delta) +
    cos(psi + delta)) (eq. 12 with P_0 from eq. 10).
    shortcut: block 1 toppling (eq. 11, needs the cable height L1) not handled; fine while y_1 <= a1.
    -> dict(P (n,) = P_{n-1} per block from the toe, mode per block, T_toe).
    """
    p, mu = np.radians(psi_p), np.tan(np.radians(phi))
    P, Ps, modes = 0.0, [], []
    for n in range(len(y), 0, -1):
        yn = y[n - 1]
        W = gamma * yn * dx
        M = yn - a2 if n >= crest else yn
        L = yn if n > crest else yn - a1
        Pt = (P * (M - mu * dx) + W / 2 * (yn * np.sin(p) - dx * np.cos(p))) / L if L > 0 else -np.inf
        Pss = P - W * (mu * np.cos(p) - np.sin(p)) / (1 - mu ** 2)
        P = max(Pt, Pss, 0.0)
        modes.append("stable" if P == 0.0 else "toppling" if Pt > Pss else "sliding")
        Ps.append(P)
    T = P * (1 - mu ** 2) / (mu * np.sin(p + np.radians(delta)) + np.cos(p + np.radians(delta)))
    return dict(P=np.array(Ps[::-1]), mode=modes[::-1], T_toe=float(T))


def goodman_bray_fs(y, dx, psi_p, a1, a2, crest, phi, gamma=GAMMA_ROCK, T=0.0, delta=0.0):
    """FS = mu_available / mu_required (Goodman & Bray 1976 eq. 15 p. 222): mu_required = the smallest mu whose
    toe support T_toe is <= the installed T. Bisection on mu to 1e-10 (T_toe falls as mu grows)."""
    lo, hi = 1e-6, 50.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if goodman_bray(y, dx, psi_p, a1, a2, crest, np.degrees(np.arctan(mid)), gamma, delta)["T_toe"] <= T:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-10:
            break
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
