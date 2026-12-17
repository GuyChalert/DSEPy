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
Not in E5a: water models other than "constant" (E5b), required force and toppling (E5c), Barton-Bandis.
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
    Bolt term (T, theta) left out: its angle convention is not verified yet (E5c, test T5).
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
    list of dict(label, m (into block), area[, polygon])."""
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
        out.append(dict(label=int(f["label"]), m=m, area=float(area), polygon=P))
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
