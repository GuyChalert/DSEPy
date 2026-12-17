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
Not yet: required force and toppling (E5c), Barton-Bandis.
"""

import numpy as np

import kinematics
from kinematics import mode_analysis as solve_mode  # Goodman & Shi mode test (DESIGN_E3 3.2), shared with E3/E4

GAMMA_ROCK = 26.0  # kN/m3, own choice (to confirm, U44): Priest example in SWedge VM Problem 6 p. 34
GAMMA_WATER = 9.81  # kN/m3, fresh water: 1000 kg/m3 x g 9.81 m/s2 (DESIGN_E5 2)


# ---------------------------------------------------------------- 2D planar helper (DESIGN_E5 3.1)

def critical_crack_depth(H, psi_f, psi_p):
    """Tension crack depth z = H (1 - sqrt(cot psi_f tan psi_p)) ([PRE] eq. 6 p. 6; [RPv] p. 8).

    Depth of the crack giving the minimum FS of a dry slope (Hoek & Bray 1974 via [PRE] p. 7).
    """
    f, p = np.radians(psi_f), np.radians(psi_p)
    return H * (1.0 - np.sqrt(np.tan(p) / np.tan(f)))


def planar_fs_2d(H, psi_f, psi_p, c, phi, gamma, gamma_w, z=None, zw=0.0, Hw=0.0, alpha=0.0):
    """FS of a 2D planar slide per metre run, upper slope horizontal ([PRE] eqs. 1-11 pp. 5-6).

    No crack (z None): W = gamma H^2 (cot psi_p - cot psi_f) / 2, A = H / sin psi_p,
    U = gamma_w Hw^2 / (4 sin psi_p), V = 0 (eqs. 2-4).
    Crack of depth z, water depth zw in it: W = gamma H^2 [(1 - (z/H)^2) cot psi_p - cot psi_f] / 2,
    A = (H - z) / sin psi_p, U = gamma_w zw A / 2, V = gamma_w zw^2 / 2 (eqs. 7-11).
    FS = [c A + (W (cos psi_p - alpha sin psi_p) - U - V sin psi_p) tan phi]
         / [W (sin psi_p + alpha cos psi_p) + V cos psi_p]                      (eqs. 1 and 5)
    alpha = horizontal seismic coefficient, force alpha W out of the slope. Any consistent units.
    Bolt term (T, theta) left out (U51, E5c): T5 runs through the 3D solver; RocPlane bolt angle = below the
    horizontal, pointing into the slope ([RPt] 2.4 p. 14, page image s26).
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
    num = c * A + (W * (np.cos(p) - alpha * np.sin(p)) - U - V * np.sin(p)) * np.tan(ph)
    return num / (W * (np.sin(p) + alpha * np.cos(p)) + V * np.cos(p))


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


def _zs(polys):
    return np.concatenate([np.asarray(P)[:, 2] for P in polys])


def water_forces(block, method="hoek_bray", fill=0.0, pressures=None, gamma_w=GAMMA_WATER, crack=None,
                 set_ids=None):
    """Water on the joint faces -> {face label: mean pressure u_i = P_i / A_i (kPa)}, the form loads(water=)
    takes (force U_i = u_i A_i m_i, pushing the block off face i, [SWt] 2.1.4 p. 7).

    fill = r in [0, 1]; crack = label of the tension-crack joint face (None: no crack).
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

def factor_of_safety(block, A, props):
    """FS of a block under resultant A (kN), Mohr-Coulomb (DESIGN_E5 3).

    props: {face label: (phi_deg, c_kpa)} (same order as kinematics.friction).
    FS = sum over sliding faces (c_i A_i + N_i tan phi_i) / D ([SWt] 5.2.1 p. 18, 6.3 pp. 20-21;
    [PRE] eq. 1 p. 5 in 2D). N_i are effective (water is inside A). Lifting: FS = 0 ([SWt] 6.2 p. 20,
    no support in E5a). No free mode or D = 0: FS = inf.
    -> dict(FS, mode, faces (labels), s, N (k,), D, R, sigma_n (k,), labels (k,)).
    """
    faces = contact_faces(block)
    r = solve_mode(faces, A)
    R = 0.0
    for i in r["faces"]:
        phi, c = props[faces[i]["label"]]
        R += c * faces[i]["area"] + r["N"][i] * np.tan(np.radians(phi))
    if r["mode"] == "lifting":
        FS = 0.0
    else:
        FS = R / r["D"] if r["D"] > 0 else np.inf
    area = np.array([f["area"] for f in faces])
    return dict(FS=float(FS), mode=r["mode"], faces=tuple(faces[i]["label"] for i in r["faces"]),
                s=r["s"], N=r["N"], D=r["D"], R=float(R), sigma_n=r["N"] / area,
                labels=[f["label"] for f in faces])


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
