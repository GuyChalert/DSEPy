"""E6a rockfall numerics core tests (dev/DESIGN_E6.md §7 tests 1, 2, 3, 4 (flights + impacts), 6).

Pure numpy, no CloudCompare. Source: [RF3-V] RocFall3 Lumped Mass and Rigid Body Verification Manual,
Verification 2 pp. 14-23 (cached src-cache/s24/rf3v.txt). Each test states its tolerance.
"""

import numpy as np
import pytest
from scipy.spatial import Delaunay

import rockfall as rf

# ------------------------------------------------------------------ test 1: [RF3-V] Verification 2
BV = np.array([[-10, 10, 16.32993], [10, 10, 16.32993], [0, -7.32051, 16.32993], [0, 4.226497, 0]])  # p. 15
BT = np.array([[0, 1, 3], [0, 2, 3], [1, 2, 3]])                                                    # ABD ACD BCD
# Table 2-5 p. 23 (hand calculation): t, x, y, z, vx, vy, vz, wx, wy, wz, KE, PE, total E
TABLE_2_5 = np.array([
    [0, 0, 0, 20, 3, 0, 0, 0, 0, 0, 6362, 277371, 283733],
    [1.10025, 3.3007, 0, 14.0623, 3, 0, -10.7934, 0, 0, 0, 88709, 195024, 283733],
    [1.10025, 3.3007, 0, 14.0623, -2.6537, 2.5801, -4.7065, -6.1574, -9.4548, -1.7114, 34547, 195024, 229571],
    [2.20984, 0.3562, 2.8629, 2.8010, -2.6537, 2.5801, -15.5916, -6.1574, -9.4548, -1.7114, 190725, 38845, 229571],
    [2.20984, 0.3562, 2.8629, 2.8010, -3.0610, 2.4636, -9.3492, -10.4569, -17.3078, -1.1371, 101693, 38845, 140538],
    [2.33471, -0.0260, 3.1705, 1.5570, -3.0610, 2.4636, -10.5741, -10.4569, -17.3078, -1.1371, 118944, 21594, 140538],
])


def _mesh(V, T, cell=None):
    V, T = np.asarray(V, float), np.asarray(T, int)
    N, d = rf.triangle_normals(V, T)
    return V, T, N, d, rf.build_grid(V, T, cell)


def test_1_rf3_verification_2_table_2_5():
    """3 impacts, law 2.1b, Rn 0.3, Rt 0.7, r 0.5 m, rho 2700 ([RF3-V] pp. 14-15) vs Table 2-5 p. 23.

    Tolerance = the printed digits: 1e-5 s on times, 1e-4 m, m/s, rad/s on positions / velocities / spins
    (one unit of the last digit), 1 J on energies. g = 9.81 like the hand calculation (p. 18).
    """
    r = 0.5
    M = 2700 * 4 / 3 * np.pi * r ** 3
    assert M == pytest.approx(1413.7167, abs=1e-4)                  # DESIGN_E6 §7 test 1
    out = rf.simulate_flight([0, 0, 20], [3, 0, 0], [0, 0, 0], *_mesh(BV, BT), Rn=0.3, Rt=0.7, r=r, M=M,
                             max_impacts=3)
    P = out["path"]
    assert out["events"][:6] == ["start", "impact", "rebound", "impact", "rebound", "impact"]
    assert out["status"] == "max_steps"
    P6 = P[:6]
    np.testing.assert_allclose(P6[:, 0], TABLE_2_5[:, 0], atol=1e-5)
    np.testing.assert_allclose(P6[:, 1:10], TABLE_2_5[:, 1:10], atol=1e-4)
    np.testing.assert_allclose(P6[:, 10:12], TABLE_2_5[:, 10:12], atol=1.0)
    np.testing.assert_allclose(P6[:, 10] + P6[:, 11], TABLE_2_5[:, 12], atol=1.0)


def test_1b_hand_check_impact_1():
    """[RF3-V] p. 19: (vn, vt1) = (-6.04729, 9.43017) m/s in the frame of BCD; v'n = 1.81419 m/s; f(F) 0.78349,
    SF 0.65422 give v't1 = 5.706 m/s and w't2 = v't1 / r (s24 hand check). Tolerance 1e-3 m/s."""
    N, _ = rf.triangle_normals(BV, BT)
    n = N[2]
    np.testing.assert_allclose(n, [-0.8165, 0.471405, 0.333333], atol=1e-5)  # p. 19
    M = 2700 * 4 / 3 * np.pi * 0.125
    v1, w1 = rf.impact([3, 0, -10.7934], [0, 0, 0], n, 0.3, 0.7, 0.5, M)
    vn = v1 @ n
    vt = np.linalg.norm(v1 - vn * n)
    assert vn == pytest.approx(0.3 * 6.04729, abs=1e-3)
    assert vt == pytest.approx(5.706, abs=1e-3)
    assert np.linalg.norm(w1) == pytest.approx(vt / 0.5, rel=1e-12)


def test_constant_law_2_1a_option():
    """[RF3-LM] eq. 2.1a p. 5: v'n = -Rn vn, v't = Rt vt, w unchanged; 1e-12."""
    n = np.array([0.0, -np.sin(0.5), np.cos(0.5)])
    v, w = np.array([1.0, 2.0, -7.0]), np.array([0.3, -0.2, 0.1])
    v1, w1 = rf.impact(v, w, n, 0.35, 0.85, 0.4, 100.0, law="constant")
    vn = v @ n
    np.testing.assert_allclose(v1, -0.35 * vn * n + 0.85 * (v - vn * n), atol=1e-12)
    np.testing.assert_allclose(w1, w, atol=0)
    with pytest.raises(ValueError):
        rf.impact(v, w, n, 0.3, 0.7, 0.4, 100.0, law="other")


# ------------------------------------------------------------------ tests 2, 3: analytic planes
def _plane_mesh(beta_deg, n=30, size=60.0):
    """Plane z = -tan(beta) y (dips toward +y) as an n x n grid of 2 n^2 triangles centred on 0."""
    g = np.linspace(-size / 2, size / 2, n + 1)
    X, Y = np.meshgrid(g, g, indexing="ij")
    V = np.column_stack([X.ravel(), Y.ravel(), -np.tan(np.radians(beta_deg)) * Y.ravel()])
    i = np.arange(n)[:, None] * (n + 1) + np.arange(n)[None, :]
    i = i.ravel()
    T = np.vstack([np.column_stack([i, i + n + 1, i + n + 2]), np.column_stack([i, i + n + 2, i + 1])])
    return V, T


@pytest.mark.parametrize("beta", [0.0, 35.0])
def test_2_plane_first_hit_and_bounce(beta):
    """Drop from height h above the plane: t1 = sqrt(2h/g); rebound (n, t) = (Rn |vn|, Rt vt); next impact after
    2 v'n / (g cos b) at slope distance v't t + 1/2 g sin b t2 (projectile on an incline). 1e-9 relative."""
    h, Rn, Rt = 3.0, 0.4, 0.8
    mesh = _mesh(*_plane_mesh(beta))
    p0 = np.array([0.37, -1.13, 0.0])
    p0[2] = -np.tan(np.radians(beta)) * p0[1] + h
    hit = rf.first_hit_parabola(p0, [0, 0, 0], *mesh)
    assert hit[0] == pytest.approx(np.sqrt(2 * h / rf.G), rel=1e-9)
    out = rf.simulate_flight(p0, [0, 0, 0], [0, 0, 0], *mesh, Rn=Rn, Rt=Rt, r=0.3, M=50.0, law="constant",
                             max_impacts=2)
    P = out["path"]
    b = np.radians(beta)
    n = np.array([0, np.sin(b), np.cos(b)])
    tdir = np.array([0, np.cos(b), -np.sin(b)])                       # down-dip unit vector
    vin = P[1, 4:7]
    vout = P[2, 4:7]
    assert vout @ n == pytest.approx(-Rn * (vin @ n), rel=1e-9)
    assert vout @ tdir == pytest.approx(Rt * (vin @ tdir), rel=1e-9, abs=1e-12)
    if beta == 0:
        return                                                      # second hit covered by test 3
    vn, vt = vout @ n, vout @ tdir
    tf = 2 * vn / (rf.G * np.cos(b))
    s = vt * tf + 0.5 * rf.G * np.sin(b) * tf ** 2
    assert P[3, 0] - P[2, 0] == pytest.approx(tf, rel=1e-9)
    np.testing.assert_allclose(P[3, 1:4], P[2, 1:4] + s * tdir, rtol=0, atol=1e-9 * (1 + s))


def test_3_bounce_heights_horizontal():
    """Newton restitution: apex heights h_k = Rn^(2k) h0 on a horizontal plane (law 2.1a); 1e-9 relative."""
    h0, Rn = 10.0, 0.6
    out = rf.simulate_flight([0.21, 0.43, h0], [0, 0, 0], [0, 0, 0], *_mesh(*_plane_mesh(0.0)), Rn=Rn, Rt=0.8,
                             r=0.2, M=10.0, law="constant", max_impacts=6, v_slide=1e-6)
    P = out["path"]
    reb = P[np.array(out["events"]) == "rebound"]
    apex = reb[:, 6] ** 2 / (2 * rf.G)
    np.testing.assert_allclose(apex, h0 * Rn ** (2 * np.arange(1, len(reb) + 1)), rtol=1e-9)


# ------------------------------------------------------------------ test 6: hit search vs brute force
def _random_mesh(npts=10_000, seed=1):
    rng = np.random.default_rng(seed)
    xy = rng.uniform(0, 100, (npts, 2))
    z = 5 * np.sin(xy[:, 0] / 7) * np.cos(xy[:, 1] / 9) - 0.4 * xy[:, 0] + rng.normal(0, 0.3, npts)
    return np.column_stack([xy, z]), Delaunay(xy).simplices


def _brute_parabola(p0, v0, V, T):
    """Independent brute force: all triangles, plain quadratic formula, edge-function inside test."""
    A, B, C = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    n = np.cross(B - A, C - A)
    n /= np.linalg.norm(n, axis=1, keepdims=True)
    a = -0.5 * rf.G * n[:, 2]
    b = n @ v0
    c = n @ p0 - (n * A).sum(1)
    disc = b * b - 4 * a * c
    best = (np.inf, -1)
    with np.errstate(invalid="ignore", divide="ignore"):
        for sgn in (-1, 1):
            t = (-b + sgn * np.sqrt(disc)) / (2 * a)
            P = p0 + t[:, None] * v0 + 0.5 * (t ** 2)[:, None] * rf.GRAV
            ins = np.ones(len(T), bool)
            for X, Y in ((A, B), (B, C), (C, A)):
                ins &= (np.cross(Y - X, P - X) * n).sum(1) >= -1e-9
            t = np.where(ins & (t > rf.EPS_T), t, np.inf)
            j = int(np.argmin(t))
            if t[j] < best[0]:
                best = (t[j], j)
    return None if best[1] < 0 else best


def test_6_grid_walk_equals_brute_force():
    """500 random flights on a ~20 000-triangle random mesh: same first triangle, t to 1e-9 relative."""
    V, T = _random_mesh()
    assert len(T) > 19_000
    mesh = _mesh(V, T)
    rng = np.random.default_rng(7)
    n_hit = 0
    for _ in range(500):
        p0 = np.array([*rng.uniform(10, 90, 2), V[:, 2].max() + rng.uniform(0, 5)])
        v0 = np.array([*rng.uniform(-15, 15, 2), rng.uniform(-3, 8)])
        got, ref = rf.first_hit_parabola(p0, v0, *mesh), _brute_parabola(p0, v0, V, T)
        assert (got is None) == (ref is None)
        if got is not None:
            n_hit += 1
            assert got[1] == ref[1]
            assert got[0] == pytest.approx(ref[0], rel=1e-9)
    assert n_hit > 300


def test_6b_ray_mesh_hits_cases():
    """Möller-Trumbore on one triangle: interior, edge, vertex, parallel and outside rays; exact to 1e-12."""
    V = np.array([[0.0, 0, 0], [1, 0, 0], [0, 1, 0]])
    T = np.array([[0, 1, 2]])
    g = rf.build_grid(V, T, cell=0.3)
    down = [0, 0, -1]
    O = [[0.2, 0.2, 2], [0.5, 0, 2], [1, 0, 2], [0.2, 0.2, 1], [0.8, 0.8, 2], [0.2, 0.2, -1]]
    D = [down, down, down, [1, 0, 0], down, [0, 0, 1]]
    t, tri = rf.ray_mesh_hits(O, D, V, T, g)
    np.testing.assert_allclose(t[:3], 2.0, atol=1e-12)
    assert list(tri) == [0, 0, 0, -1, -1, 0] and t[5] == pytest.approx(1.0, abs=1e-12)
    t, tri = rf.ray_mesh_hits([[0.2, 0.2, 2]], [down], V, T, g, t_max=1.5)
    assert tri[0] == -1


def test_6c_ray_mesh_hits_vs_brute():
    """200 slanted downward rays on the random mesh: grid walk = all-triangle Möller-Trumbore (t 1e-9 rel)."""
    V, T = _random_mesh(3000, seed=3)
    g = rf.build_grid(V, T)
    rng = np.random.default_rng(5)
    O = np.column_stack([rng.uniform(5, 95, (200, 2)), np.full(200, V[:, 2].max() + 2)])
    D = np.column_stack([rng.uniform(-1, 1, (200, 2)), -np.ones(200)])
    t, tri = rf.ray_mesh_hits(O, D, V, T, g)
    A, B, C = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    for i in range(200):
        tb = rf._ray_tris(O[i], D[i], A, B, C)
        j = int(np.argmin(tb))
        assert (tri[i] == -1) == (not np.isfinite(tb[j]))
        if tri[i] >= 0:
            assert tri[i] == j and t[i] == pytest.approx(tb[j], rel=1e-9)


# ------------------------------------------------------------------ test 4 (flights and impacts only)
@pytest.mark.parametrize("law", ["pb1989", "constant"])
def test_4_energy_never_grows(law):
    """200 runs on a rough random mesh: total energy (KE + rotational + PE) never grows at an impact
    (+1e-9 E0) and a flight conserves it (impact row = previous rebound row, 1e-9 E0)."""
    V, T = _random_mesh(3000, seed=11)
    mesh = _mesh(V, T)
    rng = np.random.default_rng(13)
    for _ in range(200):
        p0 = np.array([*rng.uniform(60, 95, 2), 0.0])
        p0[2] = V[:, 2].max() + 1
        out = rf.simulate_flight(p0, [*rng.uniform(-6, 2, 2), 0], rng.normal(0, 3, 3), *mesh, Rn=0.35, Rt=0.85,
                                 r=0.5, M=1400.0, law=law, max_impacts=50)
        P, ev = out["path"], out["events"]
        E = P[:, 10] + P[:, 11]
        tol = 1e-9 * E[0]
        assert np.all(np.diff(E) <= tol)
        for k in range(1, len(ev)):
            if ev[k] == "impact":
                assert abs(E[k] - E[k - 1]) <= tol
