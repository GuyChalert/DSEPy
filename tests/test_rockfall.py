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


def test_rn_speed_scaling_eq_5_14_s84():
    """R1 / U191, Rockyfor3D manual eq. 5.14 p. 29: v'n = -vn Rn / (1 + (vn / 9.144)^2). At vn = -9.144 m/s the
    effective Rn is Rn / 2 (both laws); the tangential part is unchanged by the option; off by default; 1e-12."""
    n = np.array([0.0, 0.0, 1.0])
    v, w = np.array([2.0, 0.0, -9.144]), np.zeros(3)
    for law in ("constant", "pb1989"):
        off = rf.impact(v, w, n, 0.4, 0.8, 0.5, 100.0, law=law)[0]
        on = rf.impact(v, w, n, 0.4, 0.8, 0.5, 100.0, law=law, rn_scaling=True)[0]
        assert off[2] == pytest.approx(0.4 * 9.144, abs=1e-12)
        assert on[2] == pytest.approx(0.2 * 9.144, abs=1e-12)
        np.testing.assert_allclose(on[:2], off[:2], atol=1e-12)
    assert rf.PARAMS_DEFAULT["rn_scaling"] is True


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


# ====================================================================== E6b
G = rf.G


def _src(M=1000.0, r=0.5):
    return dict(id=1, kind="user", M=M, r=r, I=0.4 * M * r * r)


def _mats(mu=np.tan(np.radians(30)), Rn=0.35, Rt=0.85, theta_r=0.0):
    return dict(Rn=np.array([Rn]), Rt=np.array([Rt]), mu=np.array([mu]), phi=np.degrees(np.arctan([mu])),
                theta_r=np.array([theta_r]), rn_pm=np.zeros(1), rg=np.zeros((1, 3)), stop=np.zeros(1, bool))


def _params(**kw):
    return {**rf.PARAMS_DEFAULT, **kw}


def _total_E(P):
    return P[:, 10] + P[:, 11]


def test_edge_adjacency_shares_edges():
    V, T = _plane_mesh(10.0, n=6)
    adj = rf.edge_adjacency(T)
    for k in range(len(T)):
        for e in range(3):
            j = adj[k, e]
            if j >= 0:
                assert {T[k, e], T[k, (e + 1) % 3]} <= set(T[j]) and k in adj[j]
    assert (adj < 0).sum() == 4 * 6                                   # border edges of a 6 x 6 grid


# ------------------------------------------------------------------ test 5: sliding ([RF3-LM] eqs. 3.1-3.8 p. 6)
@pytest.mark.parametrize("beta", [40.0, 55.0])
def test_5_slide_inclined_plane_analytic(beta):
    """From rest on a plane of dip beta > phi = 30: |v| = g (sin b - cos b tan phi) t and distance 1/2 a t2,
    at every row (edges crossed on the way), 1e-9 relative."""
    mesh = rf.make_mesh(*_plane_mesh(beta))
    p0, tri = rf.start_point([0.3, -20.1, 20.1 * np.tan(np.radians(beta)) + 0.2], mesh)
    out = rf.simulate_run(p0, tri, _src(), mesh, _mats(), _params(), np.random.default_rng(0))
    P = out["path"]
    a = G * (np.sin(np.radians(beta)) - np.cos(np.radians(beta)) * np.tan(np.radians(30)))
    # s80: sliding off the mesh border is a takeoff whose flight finds no ground: last event "takeoff"
    assert out["status"] == "left_mesh" and out["n_edges"] > 10 and set(out["events"][:-1]) == {"start", "slide"}
    assert out["events"][-1] == "takeoff"
    np.testing.assert_allclose(np.linalg.norm(P[:, 4:7], axis=1), a * P[:, 0], rtol=1e-9, atol=1e-12)
    np.testing.assert_allclose(np.linalg.norm(P[:, 1:4] - P[0, 1:4], axis=1), 0.5 * a * P[:, 0] ** 2,
                               rtol=1e-9, atol=1e-9)


def test_5_slide_from_outside_a_border_edge_leaves_the_mesh():
    """s80 regression (Perozzo crop, 3-4 % of runs fell 1 300 km): a point 2 cm past a border edge of its
    triangle (a corner crossing overshoots) used to slide on the plane's endless extension until t_max
    ('max_steps'). slide() now hands it over at once: the run ends 'left_mesh' at t = 0, no step taken."""
    V, T = _plane_mesh(40.0)
    mesh = rf.make_mesh(V, T)
    tri = next(i for i in range(len(T)) if (mesh["adj"][i] < 0).any() and V[T[i], 1].max() >= 29.9)  # downslope rim
    e = int(np.flatnonzero(mesh["adj"][tri] < 0)[0])
    c = V[T[tri]].mean(axis=0)
    p = c - (mesh["EM"][tri][e] @ c - mesh["EC"][tri][e] + 0.02) * mesh["EM"][tri][e]  # 2 cm outside edge e
    assert rf.slide(p, np.zeros(3), tri, mesh, np.tan(np.radians(30.0)))[3:] == ("edge", -1)
    out = rf.simulate_run(p, tri, _src(), mesh, _mats(), _params(), np.random.default_rng(0))
    assert out["status"] == "left_mesh" and out["path"][-1, 0] == 0.0


def test_5_hole_at_a_step_is_flown_over_s80():
    """s80 (U185 own choice): a 40 deg plane, a 4 m band of triangles removed across the slide path (a hole of a
    real ground mesh) and the ground below it 3 m lower (a step). Before: 'left_mesh' at the hole's upper edge. Now:
    takeoff there, flight, impact below the hole, then on down to the lower border; energy never grows.
    Limit: over a hole in a smooth slope the flight passes under the plane and the run still ends there (U185)."""
    V, T = _plane_mesh(40.0)
    V[V[:, 1] >= 1.0, 2] -= 3.0
    yc = V[T, 1].mean(axis=1)
    mesh = rf.make_mesh(V, T[(yc < -2.0) | (yc > 2.0)])
    p0, tri = rf.start_point([0.3, -20.1, 20.1 * np.tan(np.radians(40)) + 0.2], mesh)
    out = rf.simulate_run(p0, tri, _src(), mesh, _mats(), _params(), np.random.default_rng(0))
    P, ev = out["path"], out["events"]
    assert out["status"] == "left_mesh" and "impact" in ev and ev.index("takeoff") < ev.index("impact")
    assert P[ev.index("takeoff"), 2] < -1.9 and P[ev.index("impact"), 2] > 2.0 and P[-1, 2] > 25.0
    E = _total_E(P)
    assert np.all(np.diff(E) <= 1e-9 * np.abs(E).max())


def test_5_slide_below_friction_stops_at_once():
    mesh = rf.make_mesh(*_plane_mesh(25.0))
    p0, tri = rf.start_point([0.3, 0.1, 0.2], mesh)
    out = rf.simulate_run(p0, tri, _src(), mesh, _mats(), _params(), np.random.default_rng(0))
    assert out["status"] == "stopped" and out["events"] == ["start", "stop"] and out["path"][-1, 0] == 0


@pytest.mark.parametrize("v_stop", [0.0, 0.1])
def test_5_stop_on_flat_plane_analytic_distance(v_stop):
    """v0 = 5 m/s on a flat plane, phi 30: stops after v0^2 / (2 mu g) (v_stop 0: 1e-9 relative); with
    v_stop 0.1 between (v0^2 - v_stop^2) / (2 mu g) and that."""
    mesh = rf.make_mesh(*_plane_mesh(0.0))
    mu = np.tan(np.radians(30))
    p0, tri = rf.start_point([-20.0, 0.3, 1.0], mesh)
    out = rf.simulate_run(p0, tri, _src(), mesh, _mats(), _params(v_stop=v_stop), np.random.default_rng(0),
                          v0=(5.0, 0, 0))
    dist = out["path"][-1, 1] - p0[0]
    assert out["status"] == "stopped" and out["path"][-1, 2] == pytest.approx(0.3, abs=1e-12)
    if v_stop == 0:
        assert dist == pytest.approx(25 / (2 * mu * G), rel=1e-9)
    else:
        assert (25 - 0.01) / (2 * mu * G) - 1e-9 <= dist <= 25 / (2 * mu * G) + 1e-9


def test_5_valley_concave_edge_projects_and_loses_energy():
    """Slope 40 deg down to y = 0, then a 15 deg counter-slope: the particle crosses with v projected on the
    new plane (normal part lost) and total energy never grows (1e-9 E scale)."""
    beta = 40.0
    V, T = _plane_mesh(beta, n=30)
    V[:, 2] = np.where(V[:, 1] < 0, -np.tan(np.radians(40)) * V[:, 1], np.tan(np.radians(15)) * V[:, 1])
    mesh = rf.make_mesh(V, T)
    p0, tri = rf.start_point([0.3, -20.1, 20.1 * np.tan(np.radians(beta)) + 0.2], mesh)
    out = rf.simulate_run(p0, tri, _src(), mesh, _mats(), _params(), np.random.default_rng(0))
    P = out["path"]
    E = _total_E(P)
    assert np.all(np.diff(E) <= 1e-9 * np.abs(E).max())
    assert P[:, 2].max() > 0 and out["status"] in ("stopped", "max_steps")
    k = np.flatnonzero(P[:, 2] > 1e-6)[0]                             # first row on the counter-slope
    n2 = np.array([0, -np.sin(np.radians(15)), np.cos(np.radians(15))])
    assert abs(P[k, 4:7] @ n2) < 1e-9 * np.linalg.norm(P[k, 4:7])


def _gully(side=2.0, fall=0.3):
    """V gully z = side |x| - fall y (sides 63.4 deg > 45: a projected v points back out of the new plane)."""
    xs, ys = np.linspace(-4, 4, 9), np.linspace(0, 20, 21)
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    V = np.column_stack([X.ravel(), Y.ravel(), (side * np.abs(X) - fall * Y).ravel()])
    ny = len(ys)
    T = [[i * ny + j, (i + 1) * ny + j, (i + 1) * ny + j + 1] for i in range(len(xs) - 1) for j in range(ny - 1)]
    T += [[i * ny + j, (i + 1) * ny + j + 1, i * ny + j + 1] for i in range(len(xs) - 1) for j in range(ny - 1)]
    return rf.make_mesh(V, np.array(T))


def test_5b_steep_gully_stays_on_ground_s57():
    """s57 regression: in a steep V gully the run slid through the ground to ~1e6 m (exit root at t = 0
    skipped). Now: every row on the ground (1e-9 m), energy never grows, the run stops in the gully axis."""
    mesh = _gully()
    p0, tri = rf.start_point([1.5, 2.0, 10.0], mesh)
    out = rf.simulate_run(p0, tri, _src(), mesh, _mats(np.tan(np.radians(10))), _params(), np.random.default_rng(0))
    P = out["path"]
    assert np.abs(2 * np.abs(P[:, 1]) - 0.3 * P[:, 2] - P[:, 3]).max() < 1e-9
    E = _total_E(P)
    assert np.all(np.diff(E) <= 1e-9 * np.abs(E).max())
    assert out["status"] == "stopped" and abs(P[-1, 1]) < 1e-9 and 2 < P[-1, 2] < 20


def test_5c_gully_axis_two_plane_friction_s57():
    """Sliding along the gully axis e: a = g.e - mu (N_A + N_B) with N_A = N_B = |g_perp| / (2 n.g_perp_hat)
    (symmetric wedge, hand formula; 1e-9 relative)."""
    mesh, mu = _gully(fall=1.5), 0.2                                  # axis slope 56 deg: accelerates
    p0, tri = rf.start_point([0.0, 6.5, -9.75], mesh)                 # on the axis, between two vertices
    e = np.array([0, 1, -1.5]) / np.sqrt(3.25)
    g = np.array([0, 0, -rf.G])
    gp = g - (g @ e) * e
    n = np.array([2.0, 1.5, 1.0]) / np.sqrt(7.25)                      # upward normal of the x < 0 side
    a_hand = g @ e - mu * np.linalg.norm(gp) / (n @ gp / np.linalg.norm(gp)) * -1
    v0 = 1.0 * e
    p, v, t, ev, _ = rf.slide(p0, v0, tri, mesh, mu, 0.1, 0.05)
    assert ev == "slide" and abs(p[0]) < 1e-9
    np.testing.assert_allclose((v - v0) / t, a_hand * e, rtol=1e-9, atol=1e-9)


def test_5d_gully_axis_rounding_stays_on_axis_s80():
    """s80 regression (Perozzo crop, 1-2 % of runs fell ~1 300 km): on the axis edge, 1e-14 m outside it and moving
    2e-8 m/s inward (rounding leftovers), the valley trap did not engage and the exit quadratic had no real root,
    so the rock slid off on its plane's extension. Now it slides along the axis (|x| <= 1e-9 m after 0.05 s)."""
    mesh, mu = _gully(fall=1.5), 0.2
    p0, tri = rf.start_point([0.0, 6.5, -9.75], mesh)
    e_ax = np.array([0, 1, -1.5]) / np.sqrt(3.25)
    EM = mesh["EM"][tri]
    k = int(np.argmin(np.abs(EM @ p0 - mesh["EC"][tri])))           # the axis edge of tri (EM points inward)
    p, v, t, ev, _ = rf.slide(p0 - 1e-14 * EM[k], e_ax + 2e-8 * EM[k], tri, mesh, mu, 0.1, 0.05)
    assert ev in ("slide", "edge") and abs(p[0]) <= 1e-9 and t > 0


# ------------------------------------------------------------------ test 4: full runs (sliding + scatter)
@pytest.mark.parametrize("law, rt_from", [("pb1989", "table"), ("constant", "table"), ("rockyfor3d", "table"),
                                          ("pb1989", "roughness")])
def test_4_energy_never_grows_full_runs(law, rt_from):
    """200 runs (flight, impact with roughness theta_r 5 deg, slide, takeoff, stop) on a rough random mesh:
    total energy never grows from row to row (+1e-9 of the run's energy scale). 1i: also the Rockyfor3D law and
    Rt from roughness (Rn +-10 % per rebound, rg of soil type 4)."""
    V, T = _random_mesh(3000, seed=11)
    mesh = rf.make_mesh(V, T)
    rng = np.random.default_rng(5)
    mats = [dict(Rn=0.35, Rn_sd=0.04, Rt=0.85, Rt_sd=0.04, phi=20.0, phi_sd=3.0, theta_r=5.0, rn_pm=0.1,
                 rg=(0.1, 0.15, 0.2))]
    events, statuses = set(), set()
    for _ in range(200):
        c = np.array([*rng.uniform(5, 95, 2), 100.0])
        p0, tri = rf.start_point(c, mesh)
        out = rf.simulate_run(p0, tri, _src(), mesh, rf.draw_materials(mats, rng),
                              _params(law=law, rt_from=rt_from, max_edges=300), rng, v0=[*rng.uniform(-8, 3, 2), 0])
        E = _total_E(out["path"])
        assert np.all(np.diff(E) <= 1e-9 * np.abs(E).max())
        events |= set(out["events"])
        statuses.add(out["status"])
    assert {"slide", "impact", "rebound", "takeoff", "flight"} <= events and "stopped" in statuses


def test_tilt_normal_rules():
    rng = np.random.default_rng(3)
    n, v = np.array([0, 0, 1.0]), np.array([1.0, 0, -0.2])
    assert rf.tilt_normal(n, v, 0.0, rng) is n
    th = []
    for _ in range(4000):
        n2 = rf.tilt_normal(n, v, 5.0, rng)
        assert v @ n2 < 0 and abs(np.linalg.norm(n2) - 1) < 1e-12
        th.append(np.degrees(np.arccos(n2[2])))
    assert np.mean(th) == pytest.approx(5.0 * np.sqrt(2 / np.pi), rel=0.05)   # E|N(0, s)| = s sqrt(2/pi)


# ------------------------------------------------------------------ test 7: repeatability and statistics
def _sim(runs, seed=7, tmp=None):
    V, T = _random_mesh(3000, seed=11)
    mesh = rf.make_mesh(V, T)
    src = rf.sources_from_blocks([dict(id=3, volume=0.5, centroid=[20, 50, 30]),
                                  dict(id=4, volume=2.0, centroid=[30, 30, 30])])
    mats = [dict(rf.MATERIALS_DEFAULT["talus cover"], phi_sd=2.0, theta_r=3.0)]
    return mesh, rf.simulate(src, mesh, mats, dict(runs=runs, max_edges=300), seed=seed), mats


def test_7_same_seed_same_csv_and_runs_independent(tmp_path):
    mesh, runs, mats = _sim(4)
    _, runs2, _ = _sim(4)
    _, runs3, _ = _sim(2)
    a, b = tmp_path / "a", tmp_path / "b"
    a.mkdir(), b.mkdir()
    pa = rf.write_rockfall_csv(str(a), runs, dict(runs=4), mats)
    pb = rf.write_rockfall_csv(str(b), runs2, dict(runs=4), mats)
    assert len(pa) == 5 and all(open(x, "rb").read() == open(y, "rb").read() for x, y in zip(pa, pb))
    head = open(pa[0], encoding="utf-8").readline().strip().split(",")
    assert head == rf.RUN_COLUMNS
    # a run does not depend on how many runs are done with it (own generator per run): identical paths
    for r3 in runs3:
        r4 = next(r for r in runs if r["source_id"] == r3["source_id"] and r["run"] == r3["run"])
        np.testing.assert_array_equal(r3["path"], r4["path"])
    _, runs5, _ = _sim(4, seed=8)
    assert not np.array_equal(runs5[0]["path"], runs[0]["path"])


def test_7_cell_stats_once_per_run_and_straight_path():
    mesh, runs, _ = _sim(4)
    st = rf.cell_stats(runs, mesh, 1.0)
    # s57: was "> 10 cells", met only by a run that slid ~465 km through the ground; the sources sit in pits
    assert st["count"].max() <= len(runs) and (st["count"] > 0).sum() >= 2
    assert st["E_max"].max() <= max(r["max_E_kJ"] for r in runs) + 1e-12
    one = rf.cell_stats(runs[:1], mesh, 1.0)
    assert one["count"].max() == 1                                    # re-entered cells count once
    # straight slide down a 40 deg plane along x = 0.3: cells x index of 0.3, y from start to end
    pm = rf.make_mesh(*_plane_mesh(40.0))
    p0, tri = rf.start_point([0.3, -20.1, 20.1 * np.tan(np.radians(40)) + 0.2], pm)
    out = rf.run_summary(rf.simulate_run(p0, tri, _src(), pm, _mats(), _params(), np.random.default_rng(0)), pm)
    st = rf.cell_stats([out], pm, 1.0)
    ix = int(np.floor(0.3 - st["origin"][0]))
    iy = np.arange(int(np.floor(p0[1] - st["origin"][1])), int(np.floor(out["stop"][1] - st["origin"][1])) + 1)
    want = np.zeros_like(st["count"])
    want[ix, iy] = 1
    np.testing.assert_array_equal(st["count"], want)
    assert out["max_h_m"] == pytest.approx(0, abs=1e-9) and out["runout_m"] == pytest.approx(out["stop"][1] - p0[1], rel=1e-12)


# ------------------------------------------------------------------ test 8: sources
def test_8_sources_from_blocks_mass_and_filter():
    blocks = [dict(id=i, volume=v, centroid=[0, 0, i]) for i, v in enumerate([1.0, 2.0, 0.5, 3.0, 1.5])]
    rows = [dict(id=0, mechanism="planar sliding"), dict(id=1, mechanism="stable"),
            dict(id=2, mechanism="stable", status="unstable"), dict(id=3, mechanism="wedge", ignore=True),
            dict(id=4, mechanism="error")]
    s = rf.sources_from_blocks(blocks, rows, include=(4,))
    assert [x["id"] for x in s] == [0, 2, 4] and [x["kind"] for x in s] == ["E3", "E5", "E3"]
    assert s[0]["M"] == pytest.approx(27 / 9.81 * 1000 * 1.0, rel=1e-12)        # U44 / U116
    assert s[1]["r"] == pytest.approx((3 * 0.5 / (4 * np.pi)) ** (1 / 3), rel=1e-12)
    assert s[1]["I"] == pytest.approx(0.4 * s[1]["M"] * s[1]["r"] ** 2, rel=1e-12)
    assert len(rf.sources_from_blocks(blocks)) == 5


def test_materials_default_table():
    m = rf.MATERIALS_DEFAULT
    assert len(m) == 8 and m[rf.DEFAULT_MATERIAL]["Rn"] == 0.35 and m["limestone face"]["Rt_sd"] == 0.116
    d = rf.draw_materials([dict(m["talus cover"], Rn_sd=1.0, phi_sd=200.0)], np.random.default_rng(1))
    assert 0 <= d["Rn"][0] <= 1 and 0 <= d["phi"][0] <= 89


# ------------------------------------------------------------------ timing (DESIGN_E6 §6, user target U130/U105, s60)
@pytest.mark.slow
def test_timing_250k_triangles():
    """User target (U130/U105 answer, s60): 1000 runs (10 sources x 100) on a 250 k-triangle synthetic slope
    (cliff z = 300 exp(-x/100) + bumps, 2 x 354^2 = 250 632 triangles) in < 60 s (14.7 s measured before);
    all runs end with a valid status. Replaces the 1 M-triangle case."""
    import time
    n = 354
    g = np.linspace(0, 700, n + 1)
    X, Y = np.meshgrid(g, g, indexing="ij")
    Z = 300 * np.exp(-X / 100) + 2 * np.sin(X / 15) * np.cos(Y / 11) + np.random.default_rng(0).normal(0, 0.1, X.shape)
    i = (np.arange(n)[:, None] * (n + 1) + np.arange(n)[None, :]).ravel()
    T = np.vstack([np.column_stack([i, i + n + 1, i + n + 2]), np.column_stack([i, i + n + 2, i + 1])])
    t0 = time.perf_counter()
    mesh = rf.make_mesh(np.column_stack([X.ravel(), Y.ravel(), Z.ravel()]), T)
    t1 = time.perf_counter()
    src = rf.sources_from_blocks([dict(id=k, volume=1.0, centroid=[20 + 5 * k, 100 + 50 * k,
                                                                    300 * np.exp(-0.2 - 0.05 * k)]) for k in range(10)])
    runs = rf.simulate(src, mesh, [dict(rf.MATERIALS_DEFAULT["bedrock outcrop"], theta_r=3.0)], dict(runs=100), seed=1)
    t2 = time.perf_counter()
    rf.cell_stats(runs, mesh, 1.0)
    t3 = time.perf_counter()
    print(f"\n{len(T)} triangles: mesh {t1 - t0:.1f} s, 1000 runs {t2 - t1:.1f} s "
          f"({sum(r['n_impacts'] for r in runs)} impacts, {sum(r['n_edges'] for r in runs)} edges), "
          f"cell_stats {t3 - t2:.1f} s")
    assert t2 - t1 < 60.0, f"1000 runs took {t2 - t1:.1f} s"
    assert len(runs) == 1000 and {r["status"] for r in runs} <= {"stopped", "left_mesh", "max_steps"}


# --- E6c ground (DESIGN_E6 §1, §7 test 8) ---------------------------------------------------------------------------
def test_8_csf_command_exact_keywords():
    """Keywords of qCSFCommands.h v2.14.0; -C_EXPORT_FMT before -CSF (read at -EXPORT_GROUND time)."""
    assert rf.csf_command("cc.exe", "in.bin") == [
        "cc.exe", "-SILENT", "-AUTO_SAVE", "OFF", "-C_EXPORT_FMT", "BIN", "-O", "in.bin", "-CSF", "-SCENES", "SLOPE",
        "-PROC_SLOPE", "-CLOTH_RESOLUTION", "0.5", "-CLASS_THRESHOLD", "0.5", "-MAX_ITERATION", "500",
        "-EXPORT_GROUND"]
    cmd = rf.csf_command("cc.exe", "in.bin", scene="RELIEF", proc_slope=False, resolution=2, iterations=300.0)
    assert "-PROC_SLOPE" not in cmd and cmd[cmd.index("-SCENES") + 1] == "RELIEF"
    assert cmd[cmd.index("-CLOTH_RESOLUTION") + 1] == "2.0" and cmd[cmd.index("-MAX_ITERATION") + 1] == "300"


def test_voxel_downsample_hand_case():
    """Voxel 1 m from the min corner (0,0,0): 3 points in voxel (0,0,0), 1 in (1,0,0), 2 in (0,0,2). Exact (1e-12)."""
    P = np.array([[0.1, 0.1, 0.1], [0.9, 0.5, 0.2], [0.2, 0.3, 0.9], [1.5, 0.5, 0.5], [0.0, 0.0, 2.2],
                  [0.4, 0.4, 2.6]])
    out = rf.voxel_downsample(P, 1.0)
    want = np.array([[0.4, 0.3, 0.4], [0.2, 0.2, 2.4], [1.5, 0.5, 0.5]])
    assert out.shape == (3, 3)
    assert np.allclose(out[np.lexsort(out.T[::-1])], want[np.lexsort(want.T[::-1])], atol=1e-12)
    assert np.array_equal(rf.voxel_downsample(P, 0), P)


def test_default_smoothing_u59():
    assert rf.default_smoothing() == 0.5
    assert rf.default_smoothing([dict(r=0.3), dict(r=0.62)]) == 0.62


@pytest.mark.parametrize("slope_deg", [0.0, 35.0, 70.0])
def test_ground_mesh_plane_normals_no_folds(slope_deg):
    """Random points on the plane z = x tan(slope), smoothing 0.5 m. Voxel centroids of a plane lie on it, so every
    triangle normal = the plane normal (1 - cos < 1e-9); no fold: all triangles have one winding in the plane and
    their summed in-plane area <= the hull area of the vertices (1e-9 relative)."""
    rng = np.random.default_rng(3)
    uv = rng.uniform(0, 10, (4000, 2))
    t = np.tan(np.radians(slope_deg))
    P = np.column_stack([uv[:, 0], uv[:, 1], uv[:, 0] * t])
    V, T = rf.ground_mesh(P, smooth=0.5)
    assert len(V) < len(P) and len(T) > 100
    n = np.array([-t, 0.0, 1.0]) / np.hypot(t, 1.0)
    N, _ = rf.triangle_normals(V, T)
    assert np.abs(N @ n - 1).max() < 1e-9
    from scipy.spatial import ConvexHull
    e1 = np.array([1.0, 0, t]) / np.hypot(1, t)
    uv2 = np.column_stack([V @ e1, V[:, 1]])
    A = uv2[T]
    a, b = A[:, 1] - A[:, 0], A[:, 2] - A[:, 0]
    signed = 0.5 * (a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0])
    assert abs(np.abs(signed).sum() - abs(signed.sum())) < 1e-9 * np.abs(signed).sum()  # one winding: no fold
    assert np.abs(signed).sum() <= ConvexHull(uv2).volume * (1 + 1e-9)               # no overlap


def test_height_normal_to_ground_r3_s84():
    """R3: 2 m vertically above a 60 deg plane is 2 cos 60 = 1 m normal to it (1e-9); cell_stats keeps both."""
    mesh = rf.make_mesh(*_plane_mesh(60.0))
    h, hn = rf._height_above(np.array([[0.3, -10.1, 10.1 * np.tan(np.radians(60)) + 2.0]]), mesh, normal=True)
    assert h[0] == pytest.approx(2.0, abs=1e-9) and hn[0] == pytest.approx(1.0, abs=1e-9)
    assert "max_hn_m" in rf.RUN_COLUMNS


def test_stats_at_cell_lookup():
    st = dict(origin=np.array([0.0, 0.0]), cell=1.0, shape=(2, 1), count=np.array([[3], [5]]),
              E_max=np.array([[1.5], [2.5]]), h_max=np.array([[0.1], [0.2]]))
    c, E, h = rf.stats_at(np.array([[0.5, 0.5, 9.0], [1.2, 0.9, 0.0], [-0.1, 0.5, 0.0], [0.5, 1.5, 0.0]]), st)
    assert c.tolist() == [3, 5, 0, 0] and E.tolist() == [1.5, 2.5, 0, 0] and h.tolist() == [0.1, 0.2, 0, 0]


def test_5_zero_time_edge_loop_is_stuck_s80(monkeypatch):
    """s80 (U185 own choice): a folded mesh handed the rock back and forth across one edge in zero time until
    max_edges (2000 hand-overs in 4 s of a real run, Perozzo strip). Simulated here by a slide() that does exactly
    that for its first 50 calls (> ZERO_EDGES): after ZERO_EDGES zero-time hand-overs the run ends 'stopped', last event 'stuck',
    where the rock is (a tangent takeoff there passed under the ground and lost the rock)."""
    mesh = rf.make_mesh(*_plane_mesh(40.0))
    p0, tri = rf.start_point([0.3, -20.1, 20.1 * np.tan(np.radians(40)) + 0.2], mesh)
    real, calls = rf.slide, []

    def looping(p, v, tri, mesh_, mu, v_stop=0.1, dt_max=0.25):
        calls.append(tri)
        if len(calls) <= 50:
            return p, v, 0.0, "edge", int(next(a for a in mesh_["adj"][tri] if a >= 0))
        return real(p, v, tri, mesh_, mu, v_stop, dt_max)

    monkeypatch.setattr(rf, "slide", looping)
    out = rf.simulate_run(p0, tri, _src(), mesh, _mats(), _params(), np.random.default_rng(0))
    n = rf.ZERO_EDGES
    assert out["events"] == ["start"] + ["slide"] * n + ["stuck"]
    assert out["status"] == "stopped" and out["n_edges"] == n and np.allclose(out["path"][-1, 1:4], p0)


def test_fill_inner_holes_closes_hole_keeps_outline_s83():
    """U186 (a): a hole inside a flat grid is closed, the outer edge is not."""
    xs, ys = np.meshgrid(np.arange(8.0), np.arange(8.0))
    V = np.column_stack([xs.ravel(), ys.ravel(), np.zeros(64)])
    T = []
    for i in range(7):
        for j in range(7):
            a = i * 8 + j
            if 2 <= i <= 4 and 2 <= j <= 4:
                continue  # 3x3-cell hole
            T += [(a, a + 1, a + 9), (a, a + 9, a + 8)]
    T = np.array(T)
    T2 = rf.fill_inner_holes(V, T)
    assert len(T2) == 90  # 80 grid triangles + 10 closing the 12-vertex hole border
    assert np.isclose(np.abs(np.cross(V[T2[:, 1]] - V[T2[:, 0]], V[T2[:, 2]] - V[T2[:, 0]])[:, 2]).sum() / 2, 49.0)
    open_edges = [e for e, c in rf._edge_counts(T2).items() if c == 1]
    assert len(open_edges) == 28  # outline only


def test_fill_inner_holes_keeps_each_piece_outline_s83():
    """Two separate grids (as an unscanned band splits the Perozzo strip): neither outline is filled."""
    xs, ys = np.meshgrid(np.arange(4.0), np.arange(4.0))
    G = np.column_stack([xs.ravel(), ys.ravel(), np.zeros(16)])
    V = np.vstack([G, G + [0, 10, 0]])
    T = []
    for off in (0, 16):
        for i in range(3):
            for j in range(3):
                a = off + i * 4 + j
                T += [(a, a + 1, a + 5), (a, a + 5, a + 4)]
    assert len(rf.fill_inner_holes(V, np.array(T))) == 36


def test_bridge_pieces_closes_band_between_pieces_s83c():
    """U197 (a): two scanned patches 6 m apart (spacing 1 m) are trimmed into two pieces; the bridge joins them
    into one piece covering the whole 10 x 15 m rectangle once (no overlap: plane area = rectangle)."""
    import facet_export
    g = np.arange(11.0)
    lo = np.array([(x, y, 0.0) for x in g for y in np.arange(5.0)])
    hi = np.array([(x, y, 0.0) for x in g for y in np.arange(11.0, 16.0)])
    V = np.vstack([lo, hi]) + [0, 0, 1e-3] * np.random.default_rng(0).random((110, 3))
    V, T = facet_export.mesh_points(V, facet_export.EDGE_K)
    assert rf.mesh_pieces(T).max() == 1
    T2 = rf.bridge_pieces(V, T)
    assert rf.mesh_pieces(T2).max() == 0
    area = np.abs(np.cross(V[T2[:, 1]] - V[T2[:, 0]], V[T2[:, 2]] - V[T2[:, 0]])[:, 2]).sum() / 2
    assert area == pytest.approx(150.0, rel=1e-3)
    assert len(rf.bridge_pieces(V, T2)) == len(T2)  # one piece: nothing more


def _overhang_mesh():
    """Profile (x, z) extruded 10 m along y: plateau, a 45-deg overhanging roof, a wall, a floor (air on +x)."""
    prof = [(-6, 10), (-3, 10), (0, 10), (-2, 8), (-2, 4), (-2, 0), (2, 0), (6, 0), (10, 0)]
    ys = np.arange(0.0, 11.0, 2.0)
    V = np.array([(x, y, z) for y in ys for x, z in prof])
    n = len(prof)
    T = []
    for j in range(len(ys) - 1):
        for i in range(n - 1):
            a, b = j * n + i, j * n + i + 1
            T += [(a, b, b + n), (a, b + n, a + n)] if (i + j) % 2 else [(a, b + n, b), (a, a + n, b + n)]
    return V, np.array(T)


def test_orient_outward_overhang_roof_faces_down_and_flip_s83c():
    """U198: normals point out of the slope (roof faces down-out, wall +x, floor up), whatever the winding;
    flip=True reverses all of them."""
    V, T = _overhang_mesh()
    m = rf.make_mesh(V, T)
    C = V[m["T"]].mean(1)
    roof = (C[:, 0] < 0) & (C[:, 0] > -2) & (C[:, 2] > 8) & (C[:, 2] < 9.9)
    wall = np.isclose(C[:, 0], -2) & (C[:, 2] > 0) & (C[:, 2] < 8)
    floor = np.isclose(C[:, 2], 0)
    assert np.allclose(m["N"][roof], [np.sqrt(0.5), 0, -np.sqrt(0.5)])
    assert np.allclose(m["N"][wall], [1, 0, 0]) and np.allclose(m["N"][floor], [0, 0, 1])
    assert np.allclose(rf.make_mesh(V, T, flip=True)["N"], -m["N"])


def test_rock_on_overhang_roof_falls_to_the_floor_s83c():
    """U198: a rock set on the roof underside flies (gravity pulls it off) and ends on the floor."""
    V, T = _overhang_mesh()
    m = rf.make_mesh(V, T)
    C = V[m["T"]].mean(1)
    k = int(np.flatnonzero((C[:, 0] < 0) & (C[:, 0] > -2) & (C[:, 2] > 8) & (C[:, 2] < 9.9) & (np.abs(C[:, 1] - 5) < 2))[0])
    rng = np.random.default_rng(0)
    mats = rf.draw_materials([rf.MATERIALS_DEFAULT[rf.DEFAULT_MATERIAL]], rng)
    src = dict(M=100.0, r=0.2, I=0.4 * 100 * 0.04)
    out = rf.simulate_run(C[k], k, src, m, mats, dict(rf.PARAMS_DEFAULT, jitter=False), rng)
    assert out["events"][1] == "takeoff"
    assert out["status"] in ("stopped", "left_mesh")
    assert out["path"][-1, 3] < 0.5  # on the floor (or flown off its edge)
