"""E3e pipeline (dev/DESIGN_E3.md section 6 test 10): synthetic cloud -> DSE fields -> plane groups
(stereonet._cluster_plane_groups via kinematics_cc.groups_from_cloud) -> planes_from_groups -> find_blocks
-> analyse_blocks. Tolerances: volume 1e-6 relative at noise 0 (spec: <= 1 %), slope face 0.5 deg,
mechanism exact; 1 cm noise: volume error printed only (spec: report, own choice <= 5 %).
"""

import numpy as np
import pytest

import kinematics as k
from kinematics_cc import groups_from_cloud
from rock_blocks import (GROUND, block_mesh, find_blocks, planes_from_groups, point_block_ids,
                         polyhedron_volume)
from tests.synthetic import FakeCloud, key_block, planar_block, slope_cut_cloud, wedge_block

CASES = [  # generator, ground (slope face) label, joint labels (extra ground planes become joints), mechanism at phi 30
    (planar_block, 0, [1, 2, 3, 4, 5], "planar"),
    (wedge_block, 0, [1, 2, 3], "wedge"),
    (key_block, 0, [1, 2, 3], "planar"),
]


def run_case(gen, ground, joints, noise=0.0, **kw):
    xyz, _, ans = gen(noise=noise, seed=1)
    P, F = slope_cut_cloud(xyz, ans, ground, joints, noise=noise)
    disc = planes_from_groups(groups_from_cloud(FakeCloud(P, F)))
    blocks, log = find_blocks(P, disc, W=21.0, H_max=12.0, **kw)
    target = ans["vertices"].mean(axis=0) if gen is planar_block else ans["centroid"]
    b = min(blocks, key=lambda b: np.linalg.norm(b["centroid"] - target))
    return ans, disc, blocks, b, log, P


def test_planes_from_groups_upward_and_ids():
    g = [dict(family_id=2, plane_id=1, normal=np.array([0.0, -0.6, -0.8]), D=3.0),
         dict(family_id=5, plane_id=4, normal=np.array([0.0, 0.0, 2.0]), D=-2.0)]
    d = planes_from_groups(g)
    assert np.allclose(d["normals"], [[0, 0.6, 0.8], [0, 0, 1]]) and np.allclose(d["offsets"], [-3.0, -1.0])
    assert list(d["set_ids"]) == [2, 5] and list(d["plane_ids"]) == [1, 4] and d["polygons"] == [None, None]
    assert np.isnan(d["phi_deg"]).all()


@pytest.mark.parametrize("gen, ground, joints, mech", CASES)
def test_pipeline_noise_free(gen, ground, joints, mech):
    ans, disc, blocks, b, log, P = run_case(gen, ground, joints)
    log = [e for e in log if "window" in e]  # s29: pass summaries follow the window entries
    assert len(disc["normals"]) == len(joints) and len(log) == 1
    assert abs(log[0]["pieces_volume"] - log[0]["domain_volume"]) < 1e-9 * log[0]["domain_volume"]
    assert abs(b["volume"] - ans["volume"]) < 1e-6 * ans["volume"]
    face = ans["planes"][ground]
    assert np.allclose(b["slope_face"], (face["dip"], face["dipdir"]), atol=0.5)
    row = next(r for r in k.analyse_blocks(blocks, disc) if r["id"] == b["id"])
    assert row["removable"] and row["mechanism"] == mech and row["error"] is None
    assert abs(row["weight"] - 27.0 * ans["volume"]) < 1e-6 * row["weight"]
    V, T = block_mesh(b)  # closed outward surface: same volume
    assert abs(polyhedron_volume(V, T)[0] - b["volume"]) < 1e-9 * b["volume"]
    assert (point_block_ids(P, [b]) == b["id"]).sum() > 10  # the cut points over the block


@pytest.mark.parametrize("gen, ground, joints, mech", CASES)
def test_pipeline_1cm_noise_report(gen, ground, joints, mech):
    """Report only (DESIGN_E3 6 test 10): prints the volume error and mechanism at 1 cm noise."""
    ans, disc, blocks, b, log, _ = run_case(gen, ground, joints, noise=0.01)
    row = next(r for r in k.analyse_blocks(blocks, disc) if r["id"] == b["id"])
    print(f"\n{gen.__name__} 1 cm noise: volume error {100 * (b['volume'] / ans['volume'] - 1):+.2f} %, "
          f"mechanism {row['mechanism']} (noise-free {mech})")


def test_mesh_mode_matches_plane_mode_on_planar_ground():
    """A planar cut meshed (coarse grid) gives the same key block as plane mode (1e-6)."""
    xyz, _, ans = key_block(seed=1)
    P, F = slope_cut_cloud(xyz, ans, 0, [1, 2, 3], step=2.0, trace=1.0)
    disc = planes_from_groups(groups_from_cloud(FakeCloud(P, F)))
    got = []
    for mode in ("plane", "mesh"):
        blocks, _ = find_blocks(P, disc, mode=mode, W=21.0, H_max=12.0)
        got.append(min(blocks, key=lambda b: np.linalg.norm(b["centroid"] - ans["centroid"])))
    assert abs(got[0]["volume"] - ans["volume"]) < 1e-6 * ans["volume"]
    assert abs(got[1]["volume"] - got[0]["volume"]) < 1e-6 * ans["volume"]
    assert len(got[1]["pieces"]) > 1 and any(f["label"] == GROUND for f in got[1]["faces"])


def test_analyse_blocks_logs_lp_failure_and_goes_on(monkeypatch, caplog):
    _, disc, blocks, b, _, _ = run_case(key_block, 0, [1, 2, 3])
    real = k.removable

    def flaky(block, tol=1e-9):
        if block["id"] == b["id"]:
            raise RuntimeError("removability LP failed: test")
        return real(block, tol)

    monkeypatch.setattr(k, "removable", flaky)
    rows = k.analyse_blocks(blocks, disc)
    bad = [r for r in rows if r["id"] == b["id"]][0]
    assert bad["mechanism"] == "error" and "LP failed" in bad["error"] and "LP failed" in caplog.text
    assert all(r["mechanism"] != "error" for r in rows if r["id"] != b["id"])


def test_find_blocks_rejects_bad_mode():
    with pytest.raises(ValueError):
        find_blocks(np.zeros((3, 3)), planes_from_groups([]), mode="nope")


def test_disc_from_cloud_merges_near_planes_only_in_infinite_persistence():
    """s37 (U76): default min block thickness 0.01 m leaves the synthetic planes (> 0.01 m apart) as they are;
    a thickness above every spacing of a set merges it to one plane per set; actual persistence never merges."""
    from kinematics_cc import disc_from_cloud
    xyz, _, ans = planar_block(noise=0.0, seed=1)
    cloud = FakeCloud(*slope_cut_cloud(xyz, ans, 0, [1, 2, 3, 4, 5]))
    ref = planes_from_groups(groups_from_cloud(cloud))
    disc, log = disc_from_cloud(cloud)
    assert log["before"] == log["after"] == len(ref["offsets"]) and np.allclose(disc["offsets"], ref["offsets"])
    one, log = disc_from_cloud(cloud, min_block_thickness=1e6)
    assert log["after"] == len(set(ref["set_ids"].tolist())) == len(one["offsets"])
    act, log = disc_from_cloud(cloud, actual_persistence=True, min_block_thickness=1e6)
    assert log is None and len(act["offsets"]) == len(ref["offsets"]) and act["polygons"][0] is not None


def test_disc_from_cloud_per_set_persistence_u200_s84():
    """U200: one set unlimited (merged, no polygon), one 'seen' (list of hulls), the rest outline (one hull);
    coverage per set -> disc f_min per plane (NaN where not given)."""
    from kinematics_cc import disc_from_cloud, set_ids
    xyz, _, ans = planar_block(noise=0.0, seed=1)
    cloud = FakeCloud(*slope_cut_cloud(xyz, ans, 0, [1, 2, 3, 4, 5]))
    ids = set_ids(cloud)
    a, b = ids[0], ids[1]
    disc, log = disc_from_cloud(cloud, actual_persistence=True, min_block_thickness=1e6,
                                set_modes={a: "unlimited", b: "seen"}, coverage={b: 0.6})
    sid = disc["set_ids"]
    assert log["after"] == 1 and (sid == a).sum() == 1                      # only set a merged, to one plane
    assert all(p is None for p, s in zip(disc["polygons"], sid) if s == a)
    assert all(isinstance(p, list) for p, s in zip(disc["polygons"], sid) if s == b)
    assert all(isinstance(p, np.ndarray) for p, s in zip(disc["polygons"], sid) if s not in (a, b))
    assert np.all(disc["f_min"][sid == b] == 0.6) and np.isnan(disc["f_min"][sid != b]).all()
