"""Rockfall trajectories on a ground mesh, lumped-mass model (dev/DESIGN_E6.md, slice E6a: numerics core).

Pure numpy, no pycc / tkinter. Conventions: x East, y North, z Up, metres, seconds, kg, J.
Mesh = (V (n,3) float, T (m,3) int); triangle unit normals point up (n_z > 0).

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
    """Yield (triangle ids, t0, t1) for the grid cells crossed by pxy + vxy t, 0 <= t <= t_end, in time order."""
    o, c, (nx, ny) = grid["origin"], grid["cell"], grid["shape"]
    start, order = grid["start"], grid["order"]
    hi = o + c * np.array([nx, ny])
    t0 = 0.0
    for a in range(2):                                               # slab clip of the line to the grid box
        if vxy[a] == 0.0:
            if not o[a] <= pxy[a] <= hi[a]:
                return
        else:
            ta, tb = sorted(((o[a] - pxy[a]) / vxy[a], (hi[a] - pxy[a]) / vxy[a]))
            t0, t_end = max(t0, ta), min(t_end, tb)
    if t0 > t_end:
        return
    q = (pxy + vxy * t0 - o) / c
    ix, iy = (int(min(max(np.floor(q[k]), 0), (nx, ny)[k] - 1)) for k in range(2))
    step, t_next, dt = [0, 0], [np.inf, np.inf], [np.inf, np.inf]
    for a, i in ((0, ix), (1, iy)):
        if vxy[a] != 0.0:
            step[a] = 1 if vxy[a] > 0 else -1
            t_next[a] = (o[a] + (i + (step[a] > 0)) * c - pxy[a]) / vxy[a]
            dt[a] = c / abs(vxy[a])
    while True:
        t1 = min(t_next[0], t_next[1], t_end)
        k = ix * ny + iy
        yield order[start[k]:start[k + 1]], t0, t1
        if t1 >= t_end:
            return
        a = 0 if t_next[0] <= t_next[1] else 1
        if a == 0:
            ix += step[0]
        else:
            iy += step[1]
        if not (0 <= ix < nx and 0 <= iy < ny):
            return
        t0, t_next[a] = t1, t_next[a] + dt[a]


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
    for tris, t0, t1 in _walk(grid, p0[:2], v0[:2], t_end):
        if len(tris) == 0:
            continue
        r = _parabola_roots(p0, v0, N[tris], d[tris])
        lo = np.where(tris == skip, SKIP_T, EPS_T)[:, None]
        slack = 1e-9 * (1.0 + t1)
        valid = (r > lo) & (r >= t0 - slack) & (r <= t1 + slack)    # NaN compares False
        if not valid.any():
            continue
        rr = np.where(valid, r, 0.0)
        Tk = T[tris]
        for j in range(2):
            P = p0 + rr[:, j:j + 1] * v0 + 0.5 * rr[:, j:j + 1] ** 2 * GRAV
            valid[:, j] &= _inside(P, V[Tk[:, 0]], V[Tk[:, 1]], V[Tk[:, 2]])
        if valid.any():
            r = np.where(valid, r, np.inf)
            i, j = np.unravel_index(np.argmin(r), r.shape)
            return float(r[i, j]), int(tris[i])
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
    shortcut: Python loop over rays (numpy per cell); batch the rays when E6b timing needs it.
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
        for tris, t0, t1 in _walk(grid, o[:2], u[:2], t_end):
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


def impact(v, w, n, Rn, Rt, r, M, I=None, law="pb1989"):
    """Outgoing (v', w') of a lumped mass hitting a plane of unit normal n (v.n < 0 on arrival).

    Frame (n, t1, t2), t2 = n x t1 ([RF3-V] p. 19 conversion matrix): "all incoming tangential rotations are
    along t2" ([RF3-LM] p. 5), so t2 = tangential part of w when w has one, else t1 = incoming tangential
    velocity ([RF3-V] p. 19, impact 1). This choice is the one that reproduces [RF3-V] Table 2-5 impacts 2-3
    (t1 along the tangential velocity gives the same energy but a 1.3 deg different outgoing direction).
    I default 2/5 M r2 ([RF3-LM] p. 6).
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
    if law == "constant":
        return -Rn * vn * n + Rt * vt, w.copy()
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
    return -Rn * vn * n + u1 * t1 + u2 * t2, wn * n - (u2 / r) * t1 + (u1 / r) * t2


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
