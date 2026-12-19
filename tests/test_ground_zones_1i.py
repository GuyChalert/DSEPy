"""Task 1i: rockfall ground classes and zones (ground_zones.py) and the Rockyfor3D rebound (rockfall.py).
Hand values from [R3D] Dorren, Rockyfor3D Revealed, Nov 2026 ed. (dev/DESIGN_1i.md)."""
import numpy as np
import pytest

import ground_zones as gz
import rockfall as rf


def _grid(n=10, tilt_deg=0.0):
    """n x n squares of 1 m, two triangles each, rotated by tilt_deg about the x axis."""
    x, y = np.meshgrid(np.arange(n + 1.0), np.arange(n + 1.0))
    V = np.column_stack([x.ravel(), y.ravel(), np.zeros(x.size)])
    a = np.radians(tilt_deg)
    V = V @ np.array([[1, 0, 0], [0, np.cos(a), np.sin(a)], [0, -np.sin(a), np.cos(a)]])
    T = []
    for j in range(n):
        for i in range(n):
            k = j * (n + 1) + i
            T += [[k, k + 1, k + n + 2], [k, k + n + 2, k + n + 1]]
    return V, np.array(T)


class _Rng:
    """Stub generator: uniform(a, b) returns the next value of `u` scaled into [a, b]."""
    def __init__(self, u):
        self.u = list(u)

    def uniform(self, a=0.0, b=1.0):
        return a + (b - a) * self.u.pop(0)


def test_tables_annex_medians_library_and_names_1i():
    cls = {c["index"]: c for c in gz.r3d_classes()}
    # Annex III pp. 43-45, soil type 4 examples (rg70, rg20, rg10): per-column median
    ex4 = np.array([[0.25, 0.5, 0.9], [0.05, 0.05, 0.1], [0.05, 0.1, 0.2], [0.15, 0.15, 0.25], [0.1, 0.35, 0.15]])
    assert cls[4]["rg"] == tuple(np.median(ex4, axis=0))
    ex3 = np.array([[0.05, 0.05, 0.05], [0, 0.05, 0.05], [0, 0, 0.05]])
    assert cls[3]["rg"] == tuple(np.median(ex3, axis=0))
    assert cls[6]["Rn"] == 0.53 and cls[1]["Rn"] == 0.23 and cls[0]["stop"] and not cls[6]["stop"]  # Table 3.3
    assert all(c["rn_pm"] == 0.1 and c["phi"] == 30.0 for c in cls.values())
    lib = gz.library()
    assert len(lib) == 61
    paving = lib[0]  # Pfeiffer & Bowen 1989 min-max row -> mid-range, range / 4 (U218)
    assert paving["name"] == "Hard surface paving" and "Pfeiffer" in paving["reference"]
    assert paving["Rn"] == pytest.approx(0.395, abs=1e-12) and paving["Rn_sd"] == pytest.approx(0.0125, abs=1e-12)
    assert sum(not r["usable"] for r in lib) == 9  # Pfeiffer & Higgins 1990: Rn-only and Rt-only rows
    rc = gz.rocfall_classes(lib)
    assert [c["index"] for c in rc] == list(range(1, 13)) and rc[1]["name"] == "bedrock outcrop"
    blk = next(c for c in rc if c["name"] == "blockfield")
    assert (blk["Rn"], blk["Rt"], blk["Rt_sd"]) == (0.5, 0.7, 0.06)
    r3 = gz.r3d_classes()
    assert gz.match_name("Bedrock", r3) == 6 and gz.match_name(" 4  talus ", r3) == 4
    assert gz.match_name("9", r3) is None and gz.match_name("road", r3) is None


def test_rapid_rule_bands_and_source_slope_1i():
    assert gz.source_slope(0.5) == pytest.approx(55 * 2 ** 0.075, rel=1e-12)  # 57.93 deg, eq. 2.2
    cls = gz.r3d_classes()
    dips = np.array([5.0, 15.0, 25.0, 35.0, 45.0, 70.0])
    mats, mat, info = gz.zone_materials(cls, None, rapid="medium", dips=dips, cell=0.5)
    assert [mats[m]["index"] for m in mat] == [1, 2, 3, 4, 5, 6]
    assert mats[mat[3]]["rg"] == (0.1, 0.2, 0.3) and mats[mat[5]]["rg"] == (0, 0, 0)  # p. 6 medium, source
    # drawn zones win over the rapid rule; an unknown zone value takes the rapid class and is counted
    mats, mat, info = gz.zone_materials(cls, np.array([7, -1, 9, -1, -1, 0]), rapid="low", dips=dips, cell=0.5)
    assert [mats[m]["index"] for m in mat] == [7, 2, 3, 4, 5, 0] and info["unknown"] == 1
    mats, mat, _ = gz.zone_materials(cls, np.array([-1, 6]))
    assert mats[mat[0]]["index"] == gz.R3D_DEFAULT and mats[mat[1]]["index"] == 6


@pytest.mark.parametrize("tilt", [0.0, 60.0])
def test_polygons_nested_smallest_wins_in_mesh_plane_1i(tilt):
    V, T = _grid(10, tilt)
    a = np.radians(tilt)
    R = np.array([[1, 0, 0], [0, np.cos(a), np.sin(a)], [0, -np.sin(a), np.cos(a)]])
    big = np.array([[1, 1, 0], [9, 1, 0], [9, 9, 0], [1, 9, 0.0]]) @ R
    small = np.array([[4, 4, 0], [6, 4, 0], [6, 6, 0], [4, 6, 0.0]]) @ R
    z = gz.assign_polygons(V, T, [(7, small), (4, big)])  # order does not matter: smallest wins
    C = V[T].mean(axis=1) @ R.T  # back in the flat frame
    in_small = (C[:, 0] > 4) & (C[:, 0] < 6) & (C[:, 1] > 4) & (C[:, 1] < 6)
    in_big = (C[:, 0] > 1) & (C[:, 0] < 9) & (C[:, 1] > 1) & (C[:, 1] < 9)
    assert (z[in_small] == 7).all() and (z[in_big & ~in_small] == 4).all() and (z[~in_big] == -1).all()
    assert in_small.sum() == 8 and (in_big & ~in_small).sum() == 120


def test_field_nearest_cloud_point_1i():
    V, T = _grid(2)
    pts = np.array([[0.5, 0.5, 0], [1.5, 1.5, 0], [1.5, 0.5, 0.0]])
    z = gz.assign_field(V, T, pts, [3.0, 6.0, np.nan])
    C = V[T].mean(axis=1)
    near = np.argmin(np.linalg.norm(C[:, None] - pts[None], axis=2), axis=1)
    assert (z == np.array([3, 6, -1])[near]).all()


def test_penetration_depth_and_rt_hand_values_1i():
    # eq. 5.7 branch; values from the printed formulas (pp. 28), 1e-9 relative
    M = 1413.72  # 1 m sphere, 2700 kg/m3 (pi/6 as 0.5236)
    assert rf.penetration_depth(0.53, 10.0, M, 1.0) == pytest.approx(0.026067216082194318, rel=1e-9)
    assert rf.penetration_depth(0.38, 8.0, 1000.0, 0.8) == pytest.approx(0.05627176643540378, rel=1e-9)
    assert rf.penetration_depth(0.23, 15.0, M, 1.0) == 0.5  # 0.617 m before the cap Dp <= radius
    assert rf.penetration_depth(0.0, 15.0, M, 1.0) == 0.5
    # eq. 5.12: draw 0.8 -> rg20 (70 / 20 / 10 %), Rt factor U(0.9, 1.1) at 0.5 -> 1
    assert rf.rt_roughness((0.1, 0.2, 0.3), 0.05, 0.5, _Rng([0.8, 0.5])) == pytest.approx(1 / 1.5, rel=1e-12)
    assert rf.rt_roughness((0.1, 0.2, 0.3), 0.0, 0.5, _Rng([0.1, 0.0])) == pytest.approx(0.9 / 1.2, rel=1e-12)
    assert rf.rt_roughness((0.1, 0.2, 0.3), 0.0, 0.5, _Rng([0.95, 1.0])) == pytest.approx(1.1 / 1.6, rel=1e-12)


def test_r3d_impact_hand_values_and_caps_1i():
    M, r = 100.0, 0.5
    I = 0.4 * M * r * r
    v2, w2 = rf.impact_r3d([8.0, 0, -2.0], [0, 0, 0], [0, 0, 1.0], 0.5, 0.8, r, M)
    vn2 = 2 * 0.5 / (1 + (2 / 9.144) ** 2)                       # eq. 5.14
    vt2 = np.sqrt(r * r * M * 64 * 0.8 / (I + M * r * r))         # eq. 5.13
    wr = min(vt2 / r, 2 * (8 - vt2) / (5 * r))                    # eq. 5.15 (cap 34.9 rad/s not reached)
    assert np.allclose(v2, [vt2, 0, vn2], atol=1e-12) and np.allclose(w2, [0, wr, 0], atol=1e-12)
    # 45 deg impact, Rn = Rt = 1: TOTdev ~ 85 deg, natural KE ratio 0.60 > cap -> 1.3 - 0.01 TOTdev (eq. 5.18)
    v, w = np.array([6.0, 0, -6.0]), np.zeros(3)
    v2, w2 = rf.impact_r3d(v, w, [0, 0, 1.0], 1.0, 1.0, r, M)
    dev = np.degrees(np.arccos(v @ v2 / np.linalg.norm(v) / np.linalg.norm(v2)))
    assert dev > 55
    assert (M * v2 @ v2 + I * w2 @ w2) / (M * v @ v) == pytest.approx(1.3 - 0.01 * dev, rel=1e-9)
    v3, _ = rf.impact_r3d(v, w, [0, 0, 1.0], 1.0, 1.0, r, M, energy_cap=False)  # U214 optional: natural rebound
    assert np.allclose(v3, [np.sqrt(36 / 1.4), 0, 6 / (1 + (6 / 9.144) ** 2)], atol=1e-12)
    # spin cap 9278 M^(-1/3) pi/180 (eq. 5.17) for a fast-spinning light rock; never more energy (U219)
    rng = np.random.default_rng(1)
    for _ in range(2000):
        v, w = rng.normal(0, 10, 3), rng.normal(0, 30, 3)
        v[2] = -abs(v[2]) - 0.1
        m = rng.uniform(1, 5000)
        rr = rng.uniform(0.1, 1.0)
        v2, w2 = rf.impact_r3d(v, w, [0, 0, 1.0], rng.uniform(0, 0.6), rng.uniform(0, 1), rr, m)
        ii = 0.4 * m * rr * rr
        assert m * v2 @ v2 + ii * w2 @ w2 <= (m * v @ v + ii * w @ w) * (1 + 1e-12)
    _, w2 = rf.impact_r3d([20.0, 0, -1.0], [0, 300.0, 0], [0, 0, 1.0], 0.5, 1.0, 0.05, 1.0)  # forward spin
    assert w2[1] == pytest.approx(9278 * np.pi / 180, rel=1e-12)


def test_r3d_tilt_lowers_slope_only_1i():
    rng = np.random.default_rng(0)
    n = np.array([0, -np.sin(np.radians(40)), np.cos(np.radians(40))])
    for _ in range(500):
        n2 = rf.r3d_tilt(n, rng)
        dip = np.degrees(np.arccos(n2[2]))
        assert 36 - 1e-9 <= dip <= 40 + 1e-9 and abs(n2[0]) < 1e-12 and abs(np.linalg.norm(n2) - 1) < 1e-12
    assert rf.r3d_tilt(np.array([0, 0, 1.0]), rng) @ [0, 0, 1] == 1


@pytest.mark.parametrize("law", ["rockyfor3d", "pb1989"])
def test_stop_class_stops_the_rock_and_is_reported_1i(law):
    """35 deg slope (y < 20, class 4) above a flat river (y > 20, soil type 0): every run ends on the river,
    stopped, stop_class 0."""
    V, T = _grid(40)
    V = V.copy()
    V[:, 2] = np.where(V[:, 1] < 20, (20 - V[:, 1]) * np.tan(np.radians(35)), 0.0)
    cls = gz.r3d_classes()
    C = V[T].mean(axis=1)
    mats, mat, _ = gz.zone_materials(cls, np.where(C[:, 1] > 20, 0, 4))
    mesh = rf.make_mesh(V, T, mat=mat)
    src = dict(id=1, kind="user", p0=np.array([20.0, 2.0, 30.0]), M=1000.0, r=0.4, I=0.4 * 1000 * 0.16)
    runs = rf.simulate([src], mesh, mats, dict(runs=5, law=law, rt_from="roughness"), seed=0)
    assert all(rn["status"] == "stopped" and rn["stop_class"] == 0 and rn["stop"][1] >= 20 - 1e-9 for rn in runs)
