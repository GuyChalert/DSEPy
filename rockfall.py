"""Rockfall trajectories on a ground mesh, lumped-mass model (dev/DESIGN_E6.md, slices E6a-E6c: numerics core, sliding and outputs, ground).

Pure numpy, no pycc / tkinter. Conventions: x East, y North, z Up, metres, seconds, kg, J.
Mesh = (V (n,3) float, T (m,3) int); in make_mesh the triangle unit normals point out of the slope (orient_outward,
s83c U198; were forced up, which pointed them into the rock on overhangs).

Sources (public Rocscience manuals, cached in src-cache/s24):
- [RF3-LM] RocFall3 Lumped Mass Basic Physics, Theory Manual (2025): free flight eqs. 1.1-1.2 p. 4,
  impact laws eqs. 2.1a / 2.1b p. 5 and 2.2 p. 6 (Pfeiffer & Bowen 1989 adapted to 3D).
- [RF3-V] RocFall3 Lumped Mass and Rigid Body Verification Manual: Verification 2 pp. 14-23 (parabola-plane
  intersection then inside check, §2.3 pp. 18-19; g = 9.81 m/s2 p. 18; results Table 2-5 p. 23).
Own choices (DESIGN_E6 §2.2-2.3, U58): exact parabola-triangle roots, uniform xy grid walked along the
straight xy path of a drag-free flight (Amanatides & Woo 1987 DDA in 2D, page not seen).
"""

import numpy as np

G = 9.81            # m/s2, [RF3-V] p. 18 hand calculation ([RF3-LM] p. 4 gravity only, no drag: U61)
F1 = 6.096          # m/s (20 ft/s), [RF3-LM] eq. 2.2 p. 6
F2 = 76.2           # m/s (250 ft/s), [RF3-LM] eq. 2.2 p. 6
EPS_T = 1e-9        # s, smallest accepted root (DESIGN_E6 §2.2, own choice)
SKIP_T = 1e-6       # s, the triangle just left is ignored before this time (DESIGN_E6 §2.2, own choice)
BARY_TOL = 1e-9     # barycentric inside tolerance (DESIGN_E6 §2.2, own choice)
GRAV = np.array([0.0, 0.0, -G])


def triangle_normals(V, T, up_hint=None):
    """Unit normals N (m,3) turned so N.up >= 0 (up = up_hint or +z), and d (m,) with N.x + d = 0 on the plane."""
    V = np.asarray(V, float)
    T = np.asarray(T, int)
    A, B, C = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    N = np.cross(B - A, C - A)
    N /= np.linalg.norm(N, axis=1, keepdims=True)
    up = np.array([0.0, 0.0, 1.0]) if up_hint is None else np.asarray(up_hint, float)
    N[N @ up < 0] *= -1
    return N, -np.einsum("ij,ij->i", N, A)


def build_grid(V, T, cell=None):
    """Uniform xy grid; every triangle is listed in each cell its xy bounding box touches (CSR: start, order).

    cell default = 2 x median 3D edge length (DESIGN_E6 §2.3, own choice). Cell id = ix * ny + iy.
    """
    V = np.asarray(V, float)
    T = np.asarray(T, int)
    P = V[T]                                                         # (m,3,3)
    if cell is None:
        cell = 2.0 * float(np.median(np.linalg.norm(P - np.roll(P, 1, axis=1), axis=2)))
    origin = V[:, :2].min(axis=0)
    nx, ny = (np.floor((V[:, :2].max(axis=0) - origin) / cell).astype(int) + 1)
    lo = np.floor((P[:, :, :2].min(axis=1) - origin) / cell).astype(int)
    hi = np.minimum(np.floor((P[:, :, :2].max(axis=1) - origin) / cell).astype(int), [nx - 1, ny - 1])
    w = hi - lo + 1                                                  # cells per triangle along x, y
    cnt = w[:, 0] * w[:, 1]
    tri = np.repeat(np.arange(len(T)), cnt)
    local = np.arange(cnt.sum()) - np.repeat(np.cumsum(cnt) - cnt, cnt)
    cx = lo[tri, 0] + local // w[tri, 1]
    cy = lo[tri, 1] + local % w[tri, 1]
    cid = cx * ny + cy
    srt = np.argsort(cid, kind="stable")
    start = np.searchsorted(cid[srt], np.arange(nx * ny + 1))
    return dict(origin=origin, cell=float(cell), shape=(int(nx), int(ny)), start=start, order=tri[srt],
                zmin=float(V[:, 2].min()), zmax=float(V[:, 2].max()))


def _walk(grid, pxy, vxy, t_end):
    """Grid cells crossed by pxy + vxy t, 0 <= t <= t_end, in time order: (cell ids, t0, t1) arrays.

    Amanatides & Woo 1987 DDA in 2D (page not seen), vectorised: all x- and y-line crossing times at once,
    merged by a stable sort (x first on ties, as the scalar walk of E6a). Cell id = ix * ny + iy.
    """
    o, c, (nx, ny) = grid["origin"], grid["cell"], grid["shape"]
    none = (np.zeros(0, int), np.zeros(0), np.zeros(0))
    hi = o + c * np.array([nx, ny])
    t0 = 0.0
    for a in range(2):                                               # slab clip of the line to the grid box
        if vxy[a] == 0.0:
            if not o[a] <= pxy[a] <= hi[a]:
                return none
        else:
            ta, tb = sorted(((o[a] - pxy[a]) / vxy[a], (hi[a] - pxy[a]) / vxy[a]))
            t0, t_end = max(t0, ta), min(t_end, tb)
    if t0 > t_end:
        return none
    q = (pxy + vxy * t0 - o) / c
    i0 = [int(min(max(np.floor(q[k]), 0), (nx, ny)[k] - 1)) for k in range(2)]
    times, axis, step = [], [], [0, 0]
    for a in range(2):
        if vxy[a] != 0.0:
            step[a] = 1 if vxy[a] > 0 else -1
            tn = (o[a] + (i0[a] + (step[a] > 0)) * c - pxy[a]) / vxy[a]
            dt = c / abs(vxy[a])
            k = max(0, int(np.ceil((t_end - tn) / dt))) if tn < t_end else 0
            tt = tn + dt * np.arange(k)
            times.append(tt[tt < t_end])
            axis.append(np.full(len(times[-1]), a))
    times = np.concatenate(times) if times else np.zeros(0)
    axis = np.concatenate(axis) if axis else np.zeros(0, int)
    srt = np.argsort(times, kind="stable")
    times, axis = times[srt], axis[srt]
    ix = i0[0] + step[0] * np.concatenate([[0], np.cumsum(axis == 0)])
    iy = i0[1] + step[1] * np.concatenate([[0], np.cumsum(axis == 1)])
    out = np.flatnonzero((ix < 0) | (ix >= nx) | (iy < 0) | (iy >= ny))
    n = out[0] if len(out) else len(ix)
    tb = np.concatenate([[t0], times, [t_end]])
    return ix[:n] * ny + iy[:n], tb[:n], tb[1:n + 1]


def _gather(grid, cells, t0, t1):
    """Candidate triangles of the cells (CSR gather, no Python loop) with each one's cell time window."""
    start, order = grid["start"], grid["order"]
    cnt = start[cells + 1] - start[cells]
    first = np.repeat(start[cells] - np.cumsum(cnt) + cnt, cnt)
    return order[first + np.arange(cnt.sum())], np.repeat(t0, cnt), np.repeat(t1, cnt)


def _inside(P, A, B, C, tol=BARY_TOL):
    """Barycentric inside test of points P (k,3) on triangles (A,B,C) (k,3) each, edges included."""
    e1, e2, w = B - A, C - A, P - A
    d00, d01, d11 = (e1 * e1).sum(-1), (e1 * e2).sum(-1), (e2 * e2).sum(-1)
    d20, d21 = (w * e1).sum(-1), (w * e2).sum(-1)
    den = d00 * d11 - d01 * d01
    b1 = (d11 * d20 - d01 * d21) / den
    b2 = (d00 * d21 - d01 * d20) / den
    return (b1 >= -tol) & (b2 >= -tol) & (b1 + b2 <= 1 + tol)


def _parabola_roots(p0, v0, n, d):
    """Both roots (k,2) of 1/2 (n.g) t2 + (n.v0) t + (n.p0 + d) = 0 per plane; NaN where none ([RF3-V] p. 18)."""
    a, b, c = 0.5 * (n @ GRAV), n @ v0, n @ p0 + d
    out = np.full((len(n), 2), np.nan)
    lin = np.abs(a) < 1e-12                                          # vertical face: linear in t
    ok = lin & (b != 0)
    out[ok, 0] = -c[ok] / b[ok]
    disc = b * b - 4 * a * c
    q = ~lin & (disc >= 0)
    s = np.sqrt(disc[q])
    qq = -0.5 * (b[q] + np.where(b[q] >= 0, s, -s))                  # stable form (no cancellation)
    out[q, 0] = qq / a[q]
    out[q, 1] = np.where(qq != 0, c[q] / np.where(qq != 0, qq, 1), np.nan)
    return out


def first_hit_parabola(p0, v0, V, T, N, d, grid, skip=-1):
    """First impact (t, tri) of the flight p0 + v0 t + 1/2 g t2 ([RF3-LM] eq. 1.1 p. 4) on the mesh, or None.

    Exact parabola-plane roots then barycentric inside test ([RF3-V] §2.3 pp. 18-19), candidates from the
    xy grid cells along the straight xy path (no drag). Search ends when z < zmin - 1 m (DESIGN_E6 §2.3).
    """
    p0, v0 = np.asarray(p0, float), np.asarray(v0, float)
    # time when z reaches zmin - 1 (larger root of the vertical motion)
    c = p0[2] - (grid["zmin"] - 1.0)
    t_end = (v0[2] + np.sqrt(max(v0[2] ** 2 + 2 * G * c, 0.0))) / G if c > 0 else 0.0
    cells, c0, c1 = _walk(grid, p0[:2], v0[:2], t_end)
    j, chunk = 0, 8
    while j < len(cells):                                            # chunks of cells, doubling (shortcut: speed)
        tris, t0, t1 = _gather(grid, cells[j:j + chunk], c0[j:j + chunk], c1[j:j + chunk])
        j, chunk = j + chunk, 2 * chunk
        if len(tris) == 0:
            continue
        r = _parabola_roots(p0, v0, N[tris], d[tris])
        lo = np.where(tris == skip, SKIP_T, EPS_T)[:, None]
        slack = (1e-9 * (1.0 + t1))[:, None]
        valid = (r > lo) & (r >= t0[:, None] - slack) & (r <= t1[:, None] + slack)    # NaN compares False
        if not valid.any():
            continue
        k = np.flatnonzero(valid.any(axis=1))
        tris, r, valid = tris[k], r[k], valid[k]
        rr = np.where(valid, r, 0.0)
        Tk = T[tris]
        for jj in range(2):
            P = p0 + rr[:, jj:jj + 1] * v0 + 0.5 * rr[:, jj:jj + 1] ** 2 * GRAV
            valid[:, jj] &= _inside(P, V[Tk[:, 0]], V[Tk[:, 1]], V[Tk[:, 2]])
        if valid.any():
            r = np.where(valid, r, np.inf)
            i, jj = np.unravel_index(np.argmin(r), r.shape)
            return float(r[i, jj]), int(tris[i])
    return None


def _ray_tris(o, u, A, B, C):
    """Möller-Trumbore (two-sided) ray o + t u vs triangles; t (k,) with inf where no hit (edges included)."""
    e1, e2 = B - A, C - A
    pv = np.cross(u, e2)
    det = (e1 * pv).sum(-1)
    ok = np.abs(det) > 1e-12 * (e1 * e1).sum(-1)                     # not parallel
    inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
    s = o - A
    bu = (s * pv).sum(-1) * inv
    qv = np.cross(s, e1)
    bv = (qv @ u) * inv
    t = (e2 * qv).sum(-1) * inv
    hit = ok & (bu >= -BARY_TOL) & (bv >= -BARY_TOL) & (bu + bv <= 1 + BARY_TOL) & (t >= 0)
    return np.where(hit, t, np.inf)


def ray_mesh_hits(origins, dirs, V, T, grid, t_max=np.inf):
    """First hit of each ray origins[i] + t dirs[i], 0 <= t <= t_max: t (k,) (inf = none), tri (k,) (-1 = none).

    Möller & Trumbore 1997 (page not seen) per grid cell along the ray's xy path. t is in units of |dirs|.
    shortcut: Python loop over rays (numpy per cell); vertical rays in bulk use _height_above.
    """
    O = np.atleast_2d(np.asarray(origins, float))
    D = np.atleast_2d(np.asarray(dirs, float))
    t_out, tri_out = np.full(len(O), np.inf), np.full(len(O), -1)
    for i, (o, u) in enumerate(zip(O, D)):
        tz = np.inf                                                  # leave the mesh z range
        if u[2] < 0:
            tz = (grid["zmin"] - o[2]) / u[2]
        elif u[2] > 0:
            tz = (grid["zmax"] - o[2]) / u[2]
        t_end = min(t_max, tz)
        if not np.isfinite(t_end) and u[0] == u[1] == 0:
            continue
        cells, c0, c1 = _walk(grid, o[:2], u[:2], t_end)
        for k, t0, t1 in zip(cells, c0, c1):
            tris = grid["order"][grid["start"][k]:grid["start"][k + 1]]
            if len(tris) == 0:
                continue
            Tk = T[tris]
            t = _ray_tris(o, u, V[Tk[:, 0]], V[Tk[:, 1]], V[Tk[:, 2]])
            slack = 1e-9 * (1.0 + abs(t1))
            t[(t < t0 - slack) | (t > t1 + slack)] = np.inf
            j = int(np.argmin(t))
            if np.isfinite(t[j]):
                t_out[i], tri_out[i] = t[j], tris[j]
                break
    return t_out, tri_out


RN_SCALE_V = 9.144  # m/s (30 ft/s), Rockyfor3D manual (Dorren, Nov 2026 ed.) eq. 5.14 p. 29, after Pfeiffer & Bowen 1989


def impact(v, w, n, Rn, Rt, r, M, I=None, law="pb1989", rn_scaling=False):
    """Outgoing (v', w') of a lumped mass hitting a plane of unit normal n (v.n < 0 on arrival).

    Frame (n, t1, t2), t2 = n x t1 ([RF3-V] p. 19 conversion matrix): "all incoming tangential rotations are
    along t2" ([RF3-LM] p. 5), so t2 = tangential part of w when w has one, else t1 = incoming tangential
    velocity ([RF3-V] p. 19, impact 1). This choice is the one that reproduces [RF3-V] Table 2-5 impacts 2-3
    (t1 along the tangential velocity gives the same energy but a 1.3 deg different outgoing direction).
    I default 2/5 M r2 ([RF3-LM] p. 6).
    rn_scaling (R1, U191): v'n = -vn Rn / (1 + (vn / RN_SCALE_V)^2) (Rockyfor3D manual eq. 5.14 p. 29: fracturing
      and cratering make hard impacts less elastic). Only the normal rebound uses the scaled Rn; the tangential SF
      keeps the material Rn (own choice, to confirm U199). Off here (RocFall3 benchmark), on in simulate.
    law "constant" ([RF3-LM] eq. 2.1a p. 5): v'n = -Rn vn, v't = Rt vt, w unchanged.
    law "pb1989" ([RF3-LM] eq. 2.1b p. 5, eq. 2.2 p. 6; Pfeiffer & Bowen 1989 in 3D):
      v'n = -Rn vn; v't1 = sqrt(r2 (I wt2^2 + M vt1^2) f(F) SF / (I + M r2)), v't2 likewise with (wt1, vt2);
      w'n = wn, w't1 = -v't2 / r, w't2 = v't1 / r (outgoing v', which reproduces [RF3-V] Table 2-5 p. 23);
      f(F) = Rt + (1 - Rt) / (((vt1 - wt2 r)/f1)^2 + ((vt2 + wt1 r)/f1)^2 + 1.2), SF = Rt / ((vn/(f2 Rn))^2 + 1).
    The square roots give magnitudes; the sign of v't1 / v't2 is that of the tangential momentum about the
    contact, M r vt1 + I wt2 / M r vt2 - I wt1 (own choice, to confirm U113: the manual is silent).
    """
    v, w, n = (np.asarray(x, float) for x in (v, w, n))
    vn = v @ n
    vt = v - vn * n
    Rn_out = Rn / (1 + (vn / RN_SCALE_V) ** 2) if rn_scaling else Rn
    if law == "constant":
        return -Rn_out * vn * n + Rt * vt, w.copy()
    if law != "pb1989":
        raise ValueError(f"unknown impact law {law!r}")
    if I is None:
        I = 0.4 * M * r * r
    wt = w - (w @ n) * n
    if np.linalg.norm(wt) > 1e-9:                                    # t2 along the tangential spin ([RF3-LM] p. 5)
        t2 = wt / np.linalg.norm(wt)
        t1 = np.cross(t2, n)
    else:
        nvt = np.linalg.norm(vt)
        if nvt > 1e-12:
            t1 = vt / nvt
        else:                                                        # no tangential speed: any tangent
            a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
            t1 = np.cross(n, a)
            t1 /= np.linalg.norm(t1)
        t2 = np.cross(n, t1)
    vt1, vt2 = vt @ t1, vt @ t2
    wn, wt1, wt2 = w @ n, w @ t1, w @ t2
    fF = Rt + (1 - Rt) / (((vt1 - wt2 * r) / F1) ** 2 + ((vt2 + wt1 * r) / F1) ** 2 + 1.2)
    SF = Rt / ((vn / (F2 * Rn)) ** 2 + 1)
    k = r * r * fF * SF / (I + M * r * r)
    u1 = np.copysign(np.sqrt(k * (I * wt2 ** 2 + M * vt1 ** 2)), M * r * vt1 + I * wt2)
    u2 = np.copysign(np.sqrt(k * (I * wt1 ** 2 + M * vt2 ** 2)), M * r * vt2 - I * wt1)
    return -Rn_out * vn * n + u1 * t1 + u2 * t2, wn * n - (u2 / r) * t1 + (u1 / r) * t2


R3D_K, R3D_B = 1.207, 1.2  # sphere shape constant, compressibility ([R3D] p. 27-28, after Pichler et al. 2005)
R3D_TILT = 4.0  # deg, largest random decrease of the slope angle at a rebound ([R3D] p. 30)
R3D_SPIN = 9278.0  # deg/s x kg^(1/3): spin cap 9278 M^(-1/3) pi/180 rad/s ([R3D] eq. 5.17, Caviezel et al. 2021)


def penetration_depth(Rn, V, M, d):
    """Penetration depth Dp (m) of a sphere of diameter d (m), mass M (kg) hitting at speed V (m/s) ground of
    normal restitution Rn ([R3D] eqs. 5.6-5.11 p. 28, after Pichler et al. 2005): Ri = 55e9 Rn^7 Pa,
    Ie = V^2 M / (Ri d^3), rho = max(1000, 1200 ln Rn + 3300), N = M / (rho d^3 B 0.5);
    Dp/d = sqrt((1 + k pi/4N) / (1 + Ie/N) 4k/pi Ie) (5.7), or when that exceeds k
    Dp/d = 2/pi N ln((1 + Ie/N) / (1 + k pi/4N)) + k (5.6). Capped at the radius d/2 (p. 28); Rn 0 -> d/2."""
    if Rn <= 0:
        return 0.5 * d
    Ri = 55e9 * Rn ** 7
    Ie = V * V * M / (Ri * d ** 3)
    N = M / (max(1000.0, 1200.0 * np.log(Rn) + 3300.0) * d ** 3 * R3D_B * 0.5)
    a = 1 + R3D_K * np.pi / (4 * N)
    x = np.sqrt(a / (1 + Ie / N) * 4 * R3D_K / np.pi * Ie)
    if x > R3D_K:
        x = 2 / np.pi * N * np.log((1 + Ie / N) / a) + R3D_K
    return float(min(x * d, 0.5 * d))


def rt_roughness(rg, Dp, R, rng):
    """Rt = 1 / (1 + (MOH + Dp) / R) ([R3D] eq. 5.12 p. 29, Dorren et al. 2006), MOH = rg70 / rg20 / rg10 with
    probability 0.7 / 0.2 / 0.1, then x U(0.9, 1.1) (p. 29), capped at 1."""
    moh = rg[int(np.searchsorted([0.7, 0.9], rng.uniform(), side="right"))]
    return float(min(1.0, rng.uniform(0.9, 1.1) / (1 + (moh + Dp) / R)))


def r3d_tilt(n, rng, max_deg=R3D_TILT):
    """Normal of the slope with its slope angle lowered by U(0, max_deg) ([R3D] p. 30): n turned toward vertical
    about the strike (no change on a flat or vertical-normal-free plane)."""
    n = np.asarray(n, float)
    h = np.hypot(n[0], n[1])
    if h < 1e-12:
        return n
    beta = np.arctan2(h, n[2]) - np.radians(rng.uniform(0, max_deg))
    beta = max(beta, 0.0) if n[2] >= 0 else beta
    return np.array([np.sin(beta) * n[0] / h, np.sin(beta) * n[1] / h, np.cos(beta)])


def impact_r3d(v, w, n, Rn, Rt, r, M, I=None, energy_cap=True):
    """Rockyfor3D rebound ([R3D] §5.3 pp. 28-30) of a sphere of radius r in the plane of n and the incoming
    tangential velocity (t1 = its direction, t2 = n x t1, spin w1 = w.t2; rolling forward = +t2):
    Vn2 = -Vn1 Rn / (1 + (Vn1/9.144)^2) (5.14); Vt2 = sqrt(R^2 (I w1^2 + M Vt1^2) Rt / (I + M R^2)) along t1 (5.13);
    w2 = min(Vt2/R, w1 + 2 (Vt1 - Vt2) / (5R)) (5.15), at most 9278 M^(-1/3) pi/180 rad/s (5.17); spin about n and
    t1 kept (own: the manual is written in the fall plane). Energy cap (5.18): TOTdev > 55 deg -> KE_out / KE_in
    <= 1.3 - 0.01 TOTdev, all components scaled alike; TOTdev = 3D angle between incoming and outgoing velocity
    (Noël et al. 2022, ESurf 10, Eq. 17), ratio after / before (their COR_v = |v2| / |v1|, Eq. 10). U214: the
    2023 fit itself not read. A near-perpendicular bounce (TOTdev >= 130 deg) keeps no energy. energy_cap=False
    skips eq. 5.18 (user s91b, U214: optional); the no-gain guard U219 always applies."""
    v, w, n = (np.asarray(x, float) for x in (v, w, n))
    if I is None:
        I = 0.4 * M * r * r
    vn = v @ n
    vt = v - vn * n
    vt1 = float(np.linalg.norm(vt))
    if vt1 > 1e-12:
        t1 = vt / vt1
    else:
        a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
        t1 = np.cross(n, a)
        t1 /= np.linalg.norm(t1)
    t2 = np.cross(n, t1)
    w1 = w @ t2
    vt2 = np.sqrt(r * r * (I * w1 * w1 + M * vt1 * vt1) * Rt / (I + M * r * r))
    w2 = min(vt2 / r, w1 + 2 * (vt1 - vt2) / (5 * r), R3D_SPIN * M ** (-1 / 3) * np.pi / 180)
    v2 = -vn * Rn / (1 + (vn / RN_SCALE_V) ** 2) * n + vt2 * t1
    w_out = w - w1 * t2 + w2 * t2
    dev = np.degrees(np.arccos(np.clip(v @ v2 / max(np.linalg.norm(v) * np.linalg.norm(v2), 1e-300), -1, 1)))
    # own guard U219: with strong back-spin (w1 < 0) eq. 5.15 can raise the energy; a rebound never gains energy
    cap = max(1.3 - 0.01 * dev, 0.0) if dev > 55 and energy_cap else 1.0
    e_in = M * (v @ v) + I * (w @ w)
    e_out = M * (v2 @ v2) + I * (w_out @ w_out)
    if e_out > cap * e_in:
        s = np.sqrt(cap * e_in / e_out)
        v2, w_out = v2 * s, w_out * s
    return v2, w_out


def energy(z, v, w, M, I):
    """Kinetic (1/2 M v2 + 1/2 I w2) and potential (M g z) energy in J ([RF3-V] Table 2-5 p. 23 columns)."""
    return 0.5 * M * (v @ v) + 0.5 * I * (w @ w), M * G * z


def simulate_flight(p0, v0, w0, V, T, N, d, grid, Rn, Rt, r, M, I=None, law="pb1989",
                    max_impacts=500, v_slide=0.5):
    """Flight + bounce loop, no sliding yet (E6b). Returns dict(path, events, status, tri).

    path rows: t, x, y, z, vx, vy, vz, wx, wy, wz, KE, PE (J); events: "start" / "impact" (incoming state) /
    "rebound" (outgoing state). status: "left_mesh", "slide" (outgoing normal speed < v_slide or a
    graze v.n >= 0: hand-off to the E6b sliding phase), "max_steps". v_slide 0.5 m/s and max_impacts 500 are
    own defaults (DESIGN_E6 §2.5, U60).
    """
    if I is None:
        I = 0.4 * M * r * r
    p, v, w = (np.array(x, float) for x in (p0, v0, w0))
    t_tot, tri, rows, events = 0.0, -1, [], []

    def rec(ev):
        rows.append([t_tot, *p, *v, *w, *energy(p[2], v, w, M, I)])
        events.append(ev)

    rec("start")
    status = "max_steps"
    for _ in range(max_impacts):
        hit = first_hit_parabola(p, v, V, T, N, d, grid, skip=tri)
        if hit is None:
            status = "left_mesh"
            break
        t, tri = hit
        p, v, t_tot = p + v * t + 0.5 * t * t * GRAV, v + GRAV * t, t_tot + t   # [RF3-LM] eqs. 1.1-1.2 p. 4
        rec("impact")
        n = N[tri]
        if v @ n >= 0:
            status = "slide"
            break
        v, w = impact(v, w, n, Rn, Rt, r, M, I, law)
        rec("rebound")
        if v @ n < v_slide:
            status = "slide"
            break
    return dict(path=np.array(rows), events=events, status=status, tri=tri)


# ====================================================================== E6b: sliding, randomness, outputs
# Defaults (DESIGN_E6 §2.5-2.7, own choices to confirm U60; [RF3-LM] gives no thresholds). Saved with results.
ZERO_EDGES = 24  # s80: zero-time hand-overs in a row (more than a vertex fan walk) = lodged in a fold -> stopped,
# event "stuck" (own choice, U185)


def _moves_over(tri, p, v, mesh, step=1e-4):
    """s80: True if p moved `step` m along v's in-plane part stays inside triangle tri (or v has none). At a mesh
    vertex the edge picked by slide() can lead to a fan triangle the rock does not move over; a takeoff tested
    there started under the real ground and the rock was lost (Perozzo strip: 206 of 227 lost flights)."""
    n = mesh["N"][tri]
    u = v - (v @ n) * n
    s = float(np.linalg.norm(u))
    if s <= 1e-12:
        return True
    q = p + step * u / s
    return bool(np.all(mesh["EM"][tri] @ q - mesh["EC"][tri] >= -1e-9 * (1.0 + np.abs(q).max())))


def _fan_triangle(tri, p, v, mesh):
    """s80: at a mesh vertex of tri (p within 1e-9 scale of it): (triangle of the vertex's fan that p moves over
    (_moves_over) or None, the vertex); not at a vertex: (None, None)."""
    T, V = mesh["T"], mesh["V"]
    dist = np.linalg.norm(V[T[tri]] - p, axis=1)
    if dist.min() > 1e-9 * (1.0 + np.abs(p).max()):
        return None, None
    vi = T[tri][int(np.argmin(dist))]
    k = next((int(k) for k in np.flatnonzero((T == vi).any(axis=1)) if _moves_over(int(k), V[vi], v, mesh)), None)
    return k, V[vi]
PARAMS_DEFAULT = dict(law="pb1989", runs=100, v_slide=0.5, v_stop=0.1, max_impacts=500, max_edges=2000,
                      t_max=600.0, dt_slide=0.25, jitter=True, rn_scaling=True,  # rn_scaling: R1, U191
                      rt_from="table",  # 1i: "table" or "roughness" ([R3D] eq. 5.12); law also "rockyfor3d"
                      r3d_energy_cap=True)  # [R3D] eq. 5.18 on / off (user s91b, U214)
# Rn, Rt (sd) from RocFall 2D help "Coefficient of Restitution Table" (web, read 2026-12-17), which quotes Hoek
# (unpublished notes), Pfeiffer & Bowen 1989 and Robotham et al. 1995; sd 0.04 of the Hoek rows applied by us.
# phi 30 deg = [RF3-V] p. 15; phi_sd 0 and theta_r 0 deg (roughness tilt off) are own defaults (U60).
MATERIALS_DEFAULT = {name: dict(Rn=rn, Rn_sd=rns, Rt=rt, Rt_sd=rts, phi=30.0, phi_sd=0.0, theta_r=0.0)
                     for name, rn, rns, rt, rts in [
                         ("clean hard bedrock", 0.53, 0.04, 0.99, 0.04),
                         ("bedrock outcrop", 0.35, 0.04, 0.85, 0.04),
                         ("talus cover", 0.32, 0.04, 0.82, 0.04),
                         ("talus with vegetation", 0.32, 0.04, 0.80, 0.04),
                         ("soft soil, some vegetation", 0.30, 0.04, 0.80, 0.04),
                         ("asphalt road", 0.40, 0.04, 0.90, 0.04),
                         ("limestone face", 0.315, 0.064, 0.712, 0.116),
                         ("vegetated limestone scree", 0.251, 0.029, 0.489, 0.141)]}
DEFAULT_MATERIAL = "bedrock outcrop"                                 # DESIGN_E6 §2.7


def edge_adjacency(T):
    """(m,3) neighbour triangle across edge e (e = vertices (e, e+1 mod 3)), -1 = border (sorted edge keys).

    shortcut: a non-manifold edge (3+ triangles) links only consecutive pairs; fine for 2.5D ground meshes.
    """
    T = np.asarray(T, int)
    m = len(T)
    a, b = T, np.roll(T, -1, axis=1)
    key = np.minimum(a, b).astype(np.int64) * (int(T.max()) + 1) + np.maximum(a, b)
    key = key.ravel()
    srt = np.argsort(key, kind="stable")
    same = np.flatnonzero(key[srt][1:] == key[srt][:-1])
    adj = np.full(3 * m, -1)
    adj[srt[same]] = srt[same + 1] // 3
    adj[srt[same + 1]] = srt[same] // 3
    return adj.reshape(m, 3)


def make_mesh(V, T, mat=None, cell=None, flip=False):
    """Mesh dict for the simulation: V, T (wound by orient_outward(V, T, flip)), N (out of the slope), d, grid,
    adj, mat (per-triangle material index, default 0),
    EM (m,3,3) in-plane unit normal of edge e pointing into the triangle and EC (m,3) = EM.(edge start), so
    EM.p - EC >= 0 inside (precomputed: per-step np.cross was half the sliding time)."""
    V = np.asarray(V, float)
    T = orient_outward(V, T, flip)
    P = V[T]
    N = np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])
    N /= np.linalg.norm(N, axis=1, keepdims=True)
    d = -np.einsum("ij,ij->i", N, P[:, 0])
    EM = np.cross(N[:, None, :], np.roll(P, -1, axis=1) - P)
    EM /= np.linalg.norm(EM, axis=2, keepdims=True)
    flip = np.einsum("kej,kej->ke", EM, np.roll(P, -2, axis=1) - P) < 0
    EM[flip] *= -1
    return dict(V=V, T=T, N=N, d=d, grid=build_grid(V, T, cell), adj=edge_adjacency(T), EM=EM,
                EC=np.einsum("kej,kej->ke", EM, P),
                mat=np.zeros(len(T), int) if mat is None else np.asarray(mat, int))


def slide(p, v, tri, mesh, mu, v_stop=0.1, dt_max=0.25):
    """One sliding step on triangle `tri` ([RF3-LM] §3 p. 6, "pseudo-sliding": spin unchanged).

    Friction ([RF3-LM] eqs. 3.1-3.3): F = -mu N v_hat, mu = tan(phi), N = M g cos(beta); with gravity in the
    plane (eqs. 3.4-3.6) a = g_t - mu |g.n| d, d = v_hat at the step start (from rest: d = downslope).
    Motion eqs. 3.7-3.8: p(t) = p + v t + 1/2 a t2, v(t) = v + a t (a constant on one triangle).
    The step ends at the first of: an edge (closed-form quadratic per edge), the speed along d reaching 0
    (friction then flips; that part of v is removed), dt_max (friction direction re-aimed; own choice 0.25 s,
    U60). Stop: |v| <= v_stop and tan(beta) <= mu (DESIGN_E6 §2.5, own rule U60).
    Returns (p, v, t, event, next_tri): event "stop" / "slide" (still on tri) / "edge" (next_tri, -1 = border).
    """
    n = mesh["N"][tri]
    p = p - (n @ p + mesh["d"][tri]) * n                             # stay on the plane
    v = v - (v @ n) * n
    gn = GRAV @ n                                                    # < 0
    gt = GRAV - gn * n
    EM, line = mesh["EM"][tri], -1
    # Valley trap (s57, U141): on a concave edge with v not entering tri and gravity pressing on both planes, the
    # projected v would leave at t = 0 (root skipped) and slide through the ground. Slide along the edge line
    # instead: g along the line, normal reaction N_A + N_B (two-plane wedge, as kinematics double-plane sliding).
    h0, tol = EM @ p - mesh["EC"][tri], 1e-9 * (1.0 + np.abs(p).max())
    if np.any((h0 < -tol) & (mesh["adj"][tri] < 0)):  # s80: already past a BORDER edge (a crossing next to a corner
        return p, v, 0.0, "edge", -1  # overshoots the vertex): left the mesh, never slide on the plane's extension.
    # Past an inner edge is left as before: the valley trap below and the neighbour take it (energy test 4).
    on, tv = np.abs(h0) <= tol, 1e-9 * (1.0 + np.linalg.norm(v))
    # s80: rounding-sized inward speed (<= 1e-6 |v|) counts as "not entering": a 2e-8 m/s leftover let a rock in a
    # valley skip the trap and slide off on the plane's extension (Perozzo crop, 1-2 % of runs).
    for e in np.flatnonzero(on & (EM @ v <= 1e3 * tv) & (mesh["adj"][tri] >= 0)):
        nb, ed = mesh["N"][mesh["adj"][tri, e]], np.cross(n, EM[e])
        if nb @ EM[e] <= 1e-9:                                       # not a concave edge (coplanar or convex)
            continue
        gl = (GRAV @ ed) * ed
        R = np.linalg.lstsq(np.column_stack([n, nb]), gl - GRAV, rcond=None)[0]
        if R.min() > 0:
            v, gt, gn, line = (v @ ed) * ed, gl, -R.sum(), e
            break
    s, sg = float(np.linalg.norm(v)), float(np.linalg.norm(gt))
    if s <= v_stop and sg <= -mu * gn:
        return p, np.zeros(3), 0.0, "stop", tri
    d = v / s if s > 0 else gt / sg
    a = gt + mu * gn * d                                             # [RF3-LM] eqs. 3.3-3.6 per unit mass
    ad = a @ d
    t_zero = -s / ad if ad < 0 else np.inf
    t_best, e_best = min(t_zero, dt_max), -1
    qa, qb, qc = 0.5 * (EM @ a), EM @ v, EM @ p - mesh["EC"][tri]   # h_e(t) = qc + qb t + qa t2 (>= 0 inside)
    qc[on] = 0.0  # s80: on the edge = exactly on it (a -1e-14 rounding left no real exit root: endless slide)
    if line >= 0:
        qa[line] = qb[line] = 0.0                                    # moving along that edge, never through it
    for e in np.flatnonzero(on & ((qb < -tv) | ((np.abs(qb) <= tv) & (qa < 0)))):
        return p, v, 0.0, "edge", int(mesh["adj"][tri, e])           # on an edge, leaving now (t = 0 root skipped)
    for e in range(3):                                               # exit time through each edge
        if abs(qa[e]) < 1e-15:
            roots = (-qc[e] / qb[e],) if qb[e] != 0 else ()
        else:
            disc = qb[e] * qb[e] - 4 * qa[e] * qc[e]
            if disc < 0:
                continue
            sq = disc ** 0.5
            roots = ((-qb[e] - sq) / (2 * qa[e]), (-qb[e] + sq) / (2 * qa[e]))
        for t in roots:
            if 1e-12 < t < t_best and qb[e] + 2 * qa[e] * t < 0:     # leaving through this edge
                t_best, e_best = t, e
    t = t_best
    p, v = p + v * t + 0.5 * a * t * t, v + a * t                    # [RF3-LM] eqs. 3.7-3.8
    if e_best >= 0:
        return p, v, t, "edge", int(mesh["adj"][tri, e_best])
    if t == t_zero:
        v = v - (v @ d) * d
    return p, v, t, "slide", tri


def tilt_normal(n, v, theta_r_deg, rng, tries=10):
    """Slope roughness: n tilted by |N(0, theta_r)| about a uniform azimuth, redrawn while v.n' >= 0 (max 10
    tries, then n). RocFall 2D / CRSP slope-roughness idea (page not seen), DESIGN_E6 §2.6, own rule U60.
    theta_r = 0 returns n and draws nothing."""
    if theta_r_deg <= 0:
        return n
    a = np.array([1.0, 0, 0]) if abs(n[0]) < 0.9 else np.array([0, 1.0, 0])
    e1 = np.cross(n, a)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    for _ in range(tries):
        th, az = np.radians(abs(rng.normal(0.0, theta_r_deg))), rng.uniform(0, 2 * np.pi)
        n2 = np.cos(th) * n + np.sin(th) * (np.cos(az) * e1 + np.sin(az) * e2)
        if v @ n2 < 0:
            return n2
    return n


def _truncnorm(rng, mean, sd, lo, hi):
    """Normal draw truncated at +-3 sd (redraw), then clipped to [lo, hi] ([VOL] §4.3.4 p. 2628; DESIGN_E6 §2.6)."""
    z = rng.standard_normal()
    while abs(z) > 3:
        z = rng.standard_normal()
    return float(np.clip(mean + sd * z, lo, hi))


def draw_materials(materials, rng):
    """Per-run Rn, Rt, mu, theta_r arrays (one entry per material), drawn once per run (DESIGN_E6 §2.6), plus the
    ground-class keys of task 1i (ground_zones): rn_pm (Rn x U(1 +- rn_pm) at each rebound), rg (m,3), stop."""
    out = np.array([[_truncnorm(rng, m["Rn"], m["Rn_sd"], 0, 1), _truncnorm(rng, m["Rt"], m["Rt_sd"], 0, 1),
                     _truncnorm(rng, m["phi"], m["phi_sd"], 0, 89), m["theta_r"]] for m in materials])
    return dict(Rn=out[:, 0], Rt=out[:, 1], phi=out[:, 2], mu=np.tan(np.radians(out[:, 2])), theta_r=out[:, 3],
                rn_pm=np.array([m.get("rn_pm", 0.0) for m in materials], float),
                rg=np.array([m.get("rg", (0.0, 0.0, 0.0)) for m in materials], float),
                stop=np.array([bool(m.get("stop")) for m in materials]))


def start_point(c, mesh, k=8):
    """Ground point nearest to c (U61): among the k triangles with the nearest centroids, the foot of the
    perpendicular from c when it falls inside the triangle (shortest), else the nearest centroid. -> (p, tri)."""
    from scipy.spatial import cKDTree
    if "ctree" not in mesh:
        mesh["ctree"] = cKDTree(mesh["V"][mesh["T"]].mean(axis=1))
    c = np.asarray(c, float)
    _, idx = mesh["ctree"].query(c, k=min(k, len(mesh["T"])))
    idx = np.atleast_1d(idx)
    N, P = mesh["N"][idx], mesh["V"][mesh["T"][idx]]
    dist = N @ c + mesh["d"][idx]
    Q = c - dist[:, None] * N
    ok = _inside(Q, P[:, 0], P[:, 1], P[:, 2])
    if ok.any():
        j = np.flatnonzero(ok)[np.argmin(np.abs(dist[ok]))]
        return Q[j], int(idx[j])
    return P[0].mean(axis=0), int(idx[0])


def simulate_run(p0, tri0, src, mesh, mats, params, rng, v0=(0, 0, 0), w0=(0, 0, 0)):
    """One lumped-mass run: slide from p0 on tri0 (start from rest, U61), flights, impacts, sliding, stop.

    Flight [RF3-LM] eqs. 1.1-1.2 p. 4 (first_hit_parabola); impact eq. 2.1a / 2.1b (`impact`) on the normal
    tilted by `tilt_normal`; outgoing v.n < v_slide -> slide with v projected on the plane (DESIGN_E6 §2.5);
    a graze (v.n >= 0) slides too. Edge crossing while sliding: v.n_next > v_slide -> takeoff (flight),
    else v projected on the next plane (normal part lost; own choice U129: the design said "takeoff" on
    every convex edge, which makes a tiny impact at every mesh edge of a smooth convex slope).
    path columns: t, x, y, z, vx, vy, vz, wx, wy, wz, KE (incl. rotation), PE (J); events per row:
    start / flight (samples every min(0.25 s, grid cell / v_xy)) / impact / rebound / slide / takeoff / stop.
    s80 (own choice, to confirm U185): sliding off an open edge (a hole of the ground mesh or its border) is a
    takeoff: the flight lands on the mesh further down, or the run has left the mesh (no hit). ZERO_EDGES
    edge hand-overs in a row in zero time (a sharp fold of the mesh, each side pushing the rock onto the other)
    end the run as "stopped" with a last event "stuck", instead of looping until max_edges (a tangent takeoff
    there passes under the ground and the rock is lost, tried on the Perozzo strip). At a mesh vertex the takeoff
    test and the hand-over use the fan triangle the rock really moves over (_moves_over), v unchanged meanwhile.
    """
    M, r, I = src["M"], src["r"], src["I"]
    V, T, N, d, grid, adj, matid = (mesh[k] for k in ("V", "T", "N", "d", "grid", "adj", "mat"))
    p, v, w = np.array(p0, float), np.array(v0, float), np.array(w0, float)
    tri, state, t_tot, rows, events = int(tri0), "slide", 0.0, [], []
    n_imp = n_edge = zero = 0

    def rec(ev):
        rows.append([t_tot, *p, *v, *w, *energy(p[2], v, w, M, I)])
        events.append(ev)

    rec("start")
    status = "max_steps"
    while t_tot < params["t_max"]:
        k = matid[tri]
        if state == "flight":
            hit = first_hit_parabola(p, v, V, T, N, d, grid, skip=tri)
            if hit is None:
                status = "left_mesh"
                break
            t, tri = hit
            vxy = np.hypot(v[0], v[1])
            dts = min(0.25, grid["cell"] / vxy) if vxy > 0 else 0.25
            p1, v1, t1 = p, v, t_tot
            for ts in np.arange(dts, t, dts)[:400]:
                p, v, t_tot = p1 + v1 * ts + 0.5 * ts * ts * GRAV, v1 + GRAV * ts, t1 + ts
                rec("flight")
            p, v, t_tot = p1 + v1 * t + 0.5 * t * t * GRAV, v1 + GRAV * t, t1 + t   # [RF3-LM] eqs. 1.1-1.2
            rec("impact")
            n, k = N[tri], matid[tri]
            if mats["stop"][k]:  # 1i: ground class that stops the rock (Rockyfor3D soil type 0, [R3D] p. 13)
                v, w = np.zeros(3), np.zeros(3)
                rec("stop")
                status = "stopped"
                break
            if v @ n < 0:
                Rn, Rt = mats["Rn"][k], mats["Rt"][k]
                if mats["rn_pm"][k] > 0:  # [R3D] p. 28: Rn uniform +-10 % at each rebound
                    Rn *= rng.uniform(1 - mats["rn_pm"][k], 1 + mats["rn_pm"][k])
                if params["law"] == "rockyfor3d" or params["rt_from"] == "roughness":  # 1i, [R3D] eq. 5.12
                    Rt = rt_roughness(mats["rg"][k], penetration_depth(Rn, np.linalg.norm(v), M, 2 * r), r, rng)
                if params["law"] == "rockyfor3d":
                    v, w = impact_r3d(v, w, r3d_tilt(n, rng), Rn, Rt, r, M, I, params["r3d_energy_cap"])
                else:
                    v, w = impact(v, w, tilt_normal(n, v, mats["theta_r"][k], rng), Rn, Rt,
                                  r, M, I, params["law"], params["rn_scaling"])
                rec("rebound")
                n_imp += 1
                if n_imp >= params["max_impacts"]:
                    break
                if v @ n >= params["v_slide"]:
                    continue
            v, state = v - (v @ n) * n, "slide"
            continue
        if GRAV @ N[tri] >= 0:  # s83c: overhang (normal out of the slope faces down): gravity pulls off, it flies
            state = "flight"
            rec("takeoff")
            continue
        p, v, t, ev, nxt = slide(p, v, tri, mesh, mats["mu"][k], params["v_stop"], params["dt_slide"])
        t_tot += t
        if ev == "stop":
            rec("stop")
            status = "stopped"
            break
        rec("slide")
        if ev == "edge":
            n_edge += 1
            if n_edge >= params["max_edges"]:
                break
            zero = zero + 1 if t == 0 else 0
            if zero >= ZERO_EDGES:  # s80: handed back and forth in zero time = lodged in a sharp fold of the mesh
                rec("stuck")
                status = "stopped"
                break
            if nxt < 0:  # s80: off an open edge (hole or border): fly; it lands further down or has left the mesh
                state = "flight"
                rec("takeoff")
                continue
            if not _moves_over(nxt, p, v, mesh):  # s80: at a vertex: the fan triangle the rock really moves over
                k, vert = _fan_triangle(tri, p, v, mesh)
                if vert is not None:  # on the vertex itself: no rounding drift between the fan planes
                    p = vert.copy()
                if k is None:  # not found: hand over as before (v kept), the guard above ends a loop
                    tri = nxt
                    continue
                nxt = k
            vn = v @ N[nxt]
            if vn > params["v_slide"]:
                state = "flight"
                rec("takeoff")
            else:
                v, tri = v - vn * N[nxt], nxt
                if mats["stop"][matid[tri]]:  # 1i: slid onto a stopping ground class
                    rec("stop")
                    status = "stopped"
                    break
    return dict(path=np.array(rows), events=events, status=status, n_impacts=n_imp, n_edges=n_edge, tri=tri)


def _height_above(P, mesh, normal=False):
    """Vertical distance (m) from points P (k,3) down to the first triangle below (NaN = none); vectorised
    Möller-Trumbore over the candidates of each point's grid cell (vertical ray = one cell).
    normal=True -> (h, hn): hn = h |n_z| of that triangle = distance to its plane, measured normal to the ground
    (R3, DESIGN_S82 §1: barrier heights are taken normal to the slope, Rockyfor3D outputs / B §4-5)."""
    grid = mesh["grid"]
    nx, ny = grid["shape"]
    q = np.floor((P[:, :2] - grid["origin"]) / grid["cell"]).astype(int)
    inside = (q[:, 0] >= 0) & (q[:, 0] < nx) & (q[:, 1] >= 0) & (q[:, 1] < ny)
    h = np.full(len(P), np.inf)
    idx = np.flatnonzero(inside)
    tris, pid, _ = _gather(grid, q[idx, 0] * ny + q[idx, 1], idx, idx)
    if len(tris):
        Tk = mesh["T"][tris]
        V = mesh["V"]
        t = _ray_tris(P[pid], np.array([0.0, 0, -1]), V[Tk[:, 0]], V[Tk[:, 1]], V[Tk[:, 2]])
        np.minimum.at(h, pid.astype(int), t)
    h[~np.isfinite(h)] = np.nan
    if not normal:
        return h
    nz = np.full(len(P), np.nan)
    if len(tris):
        best = t == h[pid]
        nz[pid[best].astype(int)] = np.abs(mesh["N"][tris[best], 2])
    return h, h * nz


def sources_from_blocks(blocks, rows=None, gamma=27.0, include=()):
    """Rockfall sources from E3 blocks (dicts with id, volume m3, centroid) and their Kinematics / E5 rows.

    Kept: blocks whose row is not ignored and has a mechanism other than stable / error, or an E5 status
    unstable / marginal, plus ids in `include` (user ticks); rows=None keeps all (DESIGN_E6 §4).
    M = gamma / g * Vol (gamma 27 kN/m3, U44/U61, U116 to confirm; g 9.81), r = (3 Vol / 4 pi)^(1/3),
    I = 2/5 M r2 ([RF3-LM] p. 6). Returns dicts id, kind ("E3" / "E5" / block's own kind), p0, vol, M, r, I.
    """
    by_id = {rw["id"]: rw for rw in rows} if rows is not None else None
    out = []
    for b in blocks:
        rw = by_id.get(b["id"], {}) if by_id is not None else None
        keep = rw is None or b["id"] in include or (not rw.get("ignore") and (
            rw.get("mechanism") not in (None, "stable", "error") or rw.get("status") in ("unstable", "marginal")))
        if not keep:
            continue
        vol = float(b["volume"])
        M = b.get("gamma", gamma) * 1000.0 / G * vol  # zone unit weight first (1h)
        r = (3 * vol / (4 * np.pi)) ** (1 / 3)
        kind = b.get("kind") or ("E5" if rw and rw.get("status") else "E3")
        out.append(dict(id=b["id"], kind=kind, p0=np.asarray(b["centroid"], float), vol=vol, M=M, r=r,
                        I=0.4 * M * r * r))
    return out


def simulate(sources, mesh, materials=None, params=None, seed=0, progress=None):
    """All runs of all sources. Each run has its own generator default_rng([seed, source index, run]), so any
    run is repeatable alone (same path to the last bit). Start: ground point nearest the source centroid
    (U61), jittered by U(0, r) in the slope plane (DESIGN_E6 §2.6), from rest. progress(pct, text) returning
    False cancels (runs done so far are returned). Returns one dict per run (see run_summary)."""
    params = {**PARAMS_DEFAULT, **(params or {})}
    materials = materials or [MATERIALS_DEFAULT[DEFAULT_MATERIAL]]
    runs, total = [], len(sources) * params["runs"]
    for i, src in enumerate(sources):
        p_c, tri_c = start_point(src["p0"], mesh)
        for k in range(params["runs"]):
            rng = np.random.default_rng([seed, i, k])
            mats = draw_materials(materials, rng)
            p, tri = p_c, tri_c
            if params["jitter"]:
                n = mesh["N"][tri]
                u = rng.normal(size=3)
                u -= (u @ n) * n
                p, tri = start_point(p_c + rng.uniform(0, src["r"]) * u / np.linalg.norm(u), mesh)
            out = simulate_run(p, tri, src, mesh, mats, params, rng)
            m0 = mesh["mat"][tri]
            out.update(source_id=src["id"], kind=src.get("kind", "user"), run=k, seed=seed, Rn=mats["Rn"][m0],
                       Rt=mats["Rt"][m0], phi_deg=mats["phi"][m0], M=src["M"],
                       stop_class=materials[mesh["mat"][out["tri"]]].get("index", int(mesh["mat"][out["tri"]])))
            runs.append(run_summary(out, mesh))
            if progress and progress(100.0 * len(runs) / total, f"run {len(runs)} / {total}") is False:
                return runs
    return runs


def run_summary(out, mesh):
    """Adds h (m above ground per path row, vertical, 0 off flight), hn (same, normal to the ground, R3), stop xyz,
    runout_m (xy start -> end), t_end_s, max_E_kJ, max_h_m, max_hn_m, max_v_ms to a run dict."""
    P, ev = out["path"], np.array(out["events"])
    fl = np.isin(ev, ("flight", "takeoff", "rebound"))
    h, hn = np.zeros(len(P)), np.zeros(len(P))
    if fl.any():
        h[fl], hn[fl] = (np.nan_to_num(x) for x in _height_above(P[fl, 1:4], mesh, normal=True))
    out.update(h=h, hn=hn, stop=P[-1, 1:4].copy(), runout_m=float(np.hypot(*(P[-1, 1:3] - P[0, 1:3]))),
               t_end_s=float(P[-1, 0]), max_E_kJ=float(P[:, 10].max() / 1000), max_h_m=float(h.max()),
               max_hn_m=float(hn.max()),
               max_v_ms=float(np.linalg.norm(P[:, 4:7], axis=1).max()))
    return out


def cell_stats(runs, mesh, c_stat=1.0):
    """Per xy cell of c_stat (1 m default, own choice U61) on the mesh footprint (STONE outputs, Guzzetti 2002,
    abstract only): count = runs whose path enters the cell (once per run), E_max kJ (KE incl. rotation),
    h_max m (height above ground, vertical), hn_max m (normal to the ground, R3). Paths are densified to c_stat / 2 steps, E and h linear in between.
    Cell (i, j) holds origin + c_stat * ([i, j], [i+1, j+1])."""
    origin = mesh["V"][:, :2].min(axis=0)
    nx, ny = (np.floor((mesh["V"][:, :2].max(axis=0) - origin) / c_stat).astype(int) + 1)
    count, E, H, Hn = np.zeros(nx * ny, int), np.zeros(nx * ny), np.zeros(nx * ny), np.zeros(nx * ny)
    for rn in runs:
        P = rn["path"]
        X = np.column_stack([P[:, 1:3], P[:, 10] / 1000, rn["h"], rn.get("hn", rn["h"])])
        seg = np.hypot(*np.diff(X[:, :2], axis=0).T)
        k = np.maximum(1, np.ceil(seg / (0.5 * c_stat)).astype(int))
        j = np.repeat(np.arange(len(seg)), k)
        f = (np.arange(k.sum()) - np.repeat(np.cumsum(k) - k, k)) / np.repeat(k, k)
        D = np.vstack([X[j] + f[:, None] * (X[j + 1] - X[j]), X[-1:]])
        q = np.floor((D[:, :2] - origin) / c_stat).astype(int)
        ok = (q[:, 0] >= 0) & (q[:, 0] < nx) & (q[:, 1] >= 0) & (q[:, 1] < ny)
        cid = q[ok, 0] * ny + q[ok, 1]
        count[np.unique(cid)] += 1
        np.maximum.at(E, cid, D[ok, 2])
        np.maximum.at(H, cid, D[ok, 3])
        np.maximum.at(Hn, cid, D[ok, 4])
    return dict(origin=origin, cell=float(c_stat), shape=(int(nx), int(ny)), count=count.reshape(nx, ny),
                E_max=E.reshape(nx, ny), h_max=H.reshape(nx, ny), hn_max=Hn.reshape(nx, ny))


RUN_COLUMNS = ["source_id", "kind", "run", "seed", "Rn", "Rt", "phi_deg", "stop_x", "stop_y", "stop_z", "status",
               "runout_m", "n_impacts", "t_end_s", "max_E_kJ", "max_h_m", "max_hn_m", "max_v_ms", "stop_class"]
PATH_COLUMNS = ["run", "t", "x", "y", "z", "vx", "vy", "vz", "E_kJ", "event"]


def write_rockfall_csv(out_dir, runs, params=None, materials=None):
    """Per source: rockfall_<id>.csv (one row per run, RUN_COLUMNS, DESIGN_E6 §5) and rockfall_<id>_paths.csv
    (PATH_COLUMNS, E = KE incl. rotation + PE); plus rockfall_params.json (params and materials used, U60).
    Floats written with repr (round-trip exact). Returns the list of paths."""
    import csv
    import json
    import os
    paths = []
    for sid in dict.fromkeys(rn["source_id"] for rn in runs):
        sel = [rn for rn in runs if rn["source_id"] == sid]
        p1 = os.path.join(out_dir, f"rockfall_{sid}.csv")
        p2 = os.path.join(out_dir, f"rockfall_{sid}_paths.csv")
        with open(p1, "w", newline="", encoding="utf-8") as f1, open(p2, "w", newline="", encoding="utf-8") as f2:
            w1, w2 = csv.writer(f1), csv.writer(f2)
            w1.writerow(RUN_COLUMNS)
            w2.writerow(PATH_COLUMNS)
            for rn in sel:
                row = {**rn, "stop_x": rn["stop"][0], "stop_y": rn["stop"][1], "stop_z": rn["stop"][2]}
                w1.writerow([repr(float(row[c])) if isinstance(row[c], (float, np.floating)) else row[c]
                             for c in RUN_COLUMNS])
                for P, ev in zip(rn["path"], rn["events"]):
                    w2.writerow([rn["run"], *(repr(float(x)) for x in (*P[:7], (P[10] + P[11]) / 1000)), ev])
        paths += [p1, p2]
    p3 = os.path.join(out_dir, "rockfall_params.json")
    with open(p3, "w", encoding="utf-8") as f:
        json.dump(dict(params={**PARAMS_DEFAULT, **(params or {})},
                       materials=materials or [MATERIALS_DEFAULT[DEFAULT_MATERIAL]]), f, indent=1)
    return paths + [p3]


# --- Ground (DESIGN_E6 §1, slice E6c) -----------------------------------------------------------------------------
# CSF values: Zhang et al. 2016 Remote Sens. 8(6) 501 [CSF] §2.5 (cloth resolution 0.5, class threshold 0.5 m) and
# §4.2 (rigidness 1 "SLOPE" for steep slopes, 500 iterations); page numbers not seen (web version). CloudCompare's
# own command-line defaults differ (resolution 2.0, RELIEF, qCSFCommands.h v2.14.0). Editable and saved (U60).
CSF_DEFAULT = dict(scene="SLOPE", resolution=0.5, threshold=0.5, iterations=500, proc_slope=True)
SMOOTH_MIN = 0.5  # m, = [CSF] §2.5 cloth resolution; raised to the largest block radius (U59, DESIGN_E6 §1.2)


def csf_command(cc_exe, in_path, **params):
    """Argument list of the CSF ground filter run by CloudCompare.exe (qCSF is not in pycc, FINDINGS §3).

    Keywords checked in CloudCompare v2.14.0 source plugins/core/Standard/qCSF/include/qCSFCommands.h
    (https://github.com/CloudCompare/CloudCompare/blob/v2.14.0/plugins/core/Standard/qCSF/include/qCSFCommands.h)
    and the wiki "Command line mode" (-CSF since 2.12). Order matters: -SILENT first; -C_EXPORT_FMT is a global
    setting read when -EXPORT_GROUND saves, so it goes before -CSF (after it, the ground file keeps the BIN default:
    the "keyword order" forum report). BIN keeps double coordinates and the global shift (PLY = float32).
    The ground cloud is written next to in_path as <in_path stem>_ground_points.bin (no timestamp)."""
    p = {**CSF_DEFAULT, **params}
    return [str(cc_exe), "-SILENT", "-AUTO_SAVE", "OFF", "-C_EXPORT_FMT", "BIN", "-O", str(in_path),
            "-CSF", "-SCENES", str(p["scene"]), *(["-PROC_SLOPE"] if p["proc_slope"] else []),
            "-CLOTH_RESOLUTION", repr(float(p["resolution"])), "-CLASS_THRESHOLD", repr(float(p["threshold"])),
            "-MAX_ITERATION", str(int(p["iterations"])), "-EXPORT_GROUND"]


def default_smoothing(sources=()):
    """Voxel size s (m) = max(SMOOTH_MIN, largest source radius r): a lumped mass cannot see bumps smaller than
    itself ([VOL] Volkwein 2011 §4.3.5 pp. 2628-2629, roughness = block size / debris size; U59 answer)."""
    return max([SMOOTH_MIN] + [float(s["r"]) for s in sources])


def voxel_downsample(points, size):
    """Centroid of the points in each cubic voxel of edge `size` (grid anchored at the points' minimum corner).
    Keeps cliff faces, unlike a 2D z-grid (DESIGN_E6 §1.2). size <= 0 returns the points unchanged."""
    P = np.asarray(points, float)
    if size <= 0 or len(P) == 0:
        return P
    key = np.floor((P - P.min(axis=0)) / size).astype(np.int64)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    out = np.zeros((len(cnt), 3))
    np.add.at(out, inv.ravel(), P)
    return out / cnt[:, None]


def ground_mesh(points, smooth=SMOOTH_MIN, k=None):
    """(V, T) ground mesh: voxel_downsample(points, smooth) then facet_export.mesh_points (2.5D Delaunay in the
    best-fit plane, triangles with an edge > k x median edge dropped, k = facet_export.EDGE_K; U20).
    Inner holes are then closed (fill_inner_holes, U186 (a)); the outer edge is kept.
    Limitation: overhangs relative to the best-fit plane fold (DESIGN_E6 §1.3)."""
    import facet_export
    V, T = facet_export.mesh_points(voxel_downsample(points, smooth), facet_export.EDGE_K if k is None else k)
    return V, fill_inner_holes(V, bridge_pieces(V, T))


def mesh_pieces(T):
    """Piece label (m,) of each triangle: pieces = triangles linked through shared edges."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    T = np.asarray(T, int)
    adj = edge_adjacency(T).ravel()
    k = np.flatnonzero(adj >= 0)
    return connected_components(coo_matrix((np.ones(len(k)), (k // 3, adj[k])), shape=(len(T), len(T))),
                                directed=False)[1]


def bridge_pieces(V, T):
    """T plus the triangles of the full Delaunay of V in its best-fit plane (as facet_export.mesh_points) that the
    long-edge trim dropped and that join two or more pieces of T: closes unscanned bands that split the ground
    in separate pieces (Perozzo strip notch, U197 (a), FINDINGS §49). Pieces never overlap in that plane, so the
    added triangles do not cross the mesh. shortcut: any piece is bridged, even a stray one of a few triangles;
    add a minimum piece size if that gives false long triangles."""
    from scipy.spatial import Delaunay
    import facet_export
    V, T = np.asarray(V, float), np.asarray(T, int)
    if not len(T):
        return T
    pc = mesh_pieces(T)
    if pc.max() == 0:
        return T
    vp = np.full(len(V), -1)
    vp[T.ravel()] = np.repeat(pc, 3)
    c, n = facet_export.best_fit_plane(V)
    u, w = facet_export._plane_basis(n)
    full = Delaunay(np.column_stack([(V - c) @ u, (V - c) @ w])).simplices
    have = {tuple(t) for t in np.sort(T, axis=1)}
    q = vp[full]
    join = (q >= 0).all(1) & ((q[:, 0] != q[:, 1]) | (q[:, 1] != q[:, 2]))
    add = [t for t in full[join] if tuple(np.sort(t)) not in have]
    return np.vstack([T] + ([np.array(add, int)] if add else []))


def orient_outward(V, T, flip=False):
    """T with every triangle wound so that its normal (B-A) x (C-A) points out of the slope (U198, s83c):
    winding made consistent through shared edges in each piece, then each piece turned so that its
    area-weighted normals face the best-fit plane normal of all vertices (upward one; own choice). flip=True
    reverses all of them (user switch, when the mesh comes out with normals into the rock)."""
    import facet_export
    V, T = np.asarray(V, float), np.array(T, int)
    if not len(T):
        return T
    adj = edge_adjacency(T)
    seen, rev = np.zeros(len(T), bool), np.zeros(len(T), bool)
    for s in range(len(T)):
        if seen[s]:
            continue
        seen[s], stack = True, [s]
        while stack:
            k = stack.pop()
            for e in range(3):
                j = adj[k, e]
                if j < 0 or seen[j]:
                    continue
                a, b = T[k, e], T[k, (e + 1) % 3]
                i = int(np.flatnonzero(T[j] == a)[0])
                rev[j] = rev[k] ^ (T[j, (i + 1) % 3] == b)                 # same direction on the shared edge
                seen[j] = True
                stack.append(j)
    T = np.where(rev[:, None], T[:, ::-1], T)
    A = V[T[:, 0]]
    Nw = np.cross(V[T[:, 1]] - A, V[T[:, 2]] - A)                           # area-weighted
    n0 = facet_export.best_fit_plane(V[np.unique(T)])[1]
    pc = mesh_pieces(T)
    turn = np.bincount(pc, weights=Nw @ n0) < 0
    T = np.where((turn[pc] != bool(flip))[:, None], T[:, ::-1], T)
    return T


def _edge_counts(T):
    from collections import Counter
    ec = Counter()
    for t in T:
        a, b, c = sorted(t)
        ec[(a, b)] += 1; ec[(b, c)] += 1; ec[(a, c)] += 1
    return ec


def fill_inner_holes(V, T, rounds=4):
    """Triangles T with every open-edge component closed except, in each edge-connected piece of the mesh, the one
    with most edges (that piece's outline; U186 (a), s81 prototype, FINDINGS §46; one outline per piece: s83, a
    single outline for all pieces covered a whole second piece with a false sheet, FINDINGS §49). Per hole: Delaunay of its border vertices in their best-fit plane, triangles
    added shortest perimeter first when they touch the hole border, give no edge a 3rd triangle and their
    centroid lies in no triangle already at their vertices (own choice). Repeated while triangles are added."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import Delaunay, QhullError
    import facet_export
    V = np.asarray(V, float)
    T = [tuple(int(x) for x in t) for t in np.asarray(T)]
    for _ in range(rounds):
        ec = _edge_counts(T)
        op = np.array([e for e, c in ec.items() if c == 1])
        if not len(op):
            break
        g = coo_matrix((np.ones(len(op)), (op[:, 0], op[:, 1])), shape=(len(V), len(V)))
        lab = connected_components(g, directed=False)[1][op[:, 0]]
        Ta = np.array(T)
        adj = edge_adjacency(Ta)
        piece = mesh_pieces(Ta)
        bk = np.flatnonzero(adj.ravel() < 0)                               # open edges as (triangle, e)
        be = np.sort(np.column_stack([Ta[bk // 3, bk % 3], Ta[bk // 3, (bk % 3 + 1) % 3]]), axis=1)
        piece_of_edge = dict(zip(map(tuple, be), piece[bk // 3]))
        comp_piece = {}
        for e, c in zip(map(tuple, op), lab):
            comp_piece.setdefault(c, piece_of_edge[e])
        comps, sizes = np.unique(lab, return_counts=True)
        outline = {}
        for c, n in zip(comps, sizes):                                     # most edges per piece = its outline
            pc = comp_piece[c]
            if n > outline.get(pc, (-1, 0))[1]:
                outline[pc] = (c, n)
        keep = {c for c, _ in outline.values()}
        inc = {}
        for i, t in enumerate(T):
            for v in t:
                inc.setdefault(v, []).append(i)
        added = 0
        for c in (c for c in comps if c not in keep):
            H = np.unique(op[lab == c].ravel())
            if len(H) < 3:
                continue
            ctr, n = facet_export.best_fit_plane(V[H])
            u, w = facet_export._plane_basis(n)
            uv = lambda X: np.column_stack([(X - ctr) @ u, (X - ctr) @ w])
            try:
                cand = H[Delaunay(uv(V[H])).simplices]
            except QhullError:
                continue
            per = np.linalg.norm(V[cand] - V[np.roll(cand, 1, axis=1)], axis=2).sum(1)
            for t in cand[np.argsort(per)]:
                es = [tuple(sorted((int(t[i]), int(t[i - 1])))) for i in range(3)]
                if any(ec[e] >= 2 for e in es) or not any(ec[e] == 1 for e in es):
                    continue
                cen = uv(V[t].mean(0, keepdims=True))[0]
                hit = False
                for j in {j for v in t for j in inc.get(v, [])}:
                    a, b, cc = uv(V[list(T[j])])
                    M = np.column_stack([b - a, cc - a])
                    if abs(np.linalg.det(M)) < 1e-12:
                        continue
                    lam = np.linalg.solve(M, cen - a)
                    if lam.min() > 1e-6 and lam.sum() < 1 - 1e-6:
                        hit = True
                        break
                if hit:
                    continue
                T.append(tuple(int(x) for x in t))
                added += 1
                for e in es:
                    ec[e] += 1
                for v in t:
                    inc.setdefault(int(v), []).append(len(T) - 1)
        if not added:
            break
    return np.array(T, int).reshape(-1, 3)


def stats_at(points, stats):
    """(count, E_max kJ, h_max m, hn_max m) of cell_stats per point, by its xy cell; points outside the grid get 0."""
    q = np.floor((np.asarray(points, float)[:, :2] - stats["origin"]) / stats["cell"]).astype(int)
    nx, ny = stats["shape"]
    ok = (q[:, 0] >= 0) & (q[:, 0] < nx) & (q[:, 1] >= 0) & (q[:, 1] < ny)
    keys = [k for k in ("count", "E_max", "h_max", "hn_max") if k in stats]
    out = [np.zeros(len(q)) for _ in keys]
    for o, key in zip(out, keys):
        o[ok] = stats[key][q[ok, 0], q[ok, 1]]
    return tuple(out)
