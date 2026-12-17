"""E1 GUI data gathering: DSEPy state (points, DS, cl, cluster_planes_results) -> export_facets tuples."""
import csv

import numpy as np

from gui_facet_export import gather_facets
import facet_export


def _state():
    rng = np.random.default_rng(0)
    coords = rng.random((40, 3))
    js = np.repeat([1, 1, 2, 2], 10).astype(float)
    cl = np.repeat([1, 2, 1, 0], 10).astype(float)  # (2, 0) = noise
    cl[5] = np.nan  # invalid value -> dropped
    coords[6] = np.nan  # non-finite point -> dropped
    up = {"normal": [0, 0, 2.0], "dip": 0.0, "dipdir": 0.0}
    results = {2: {1: up, 0: up}, 1: {2: up, 1: up, 3: up}}  # (1, 3) has no points
    return coords, js, cl, results


def test_gather_builds_one_tuple_per_cluster_with_its_points():
    coords, js, cl, results = _state()
    facets = gather_facets(coords, js, cl, results)
    assert [(f[0], f[1]) for f in facets] == [("J_1", "CL_1"), ("J_1", "CL_2"), ("J_2", "CL_1")]
    assert all(len(f) == 4 and f[3] is results[int(f[0][2:])][int(f[1][3:])] for f in facets)
    np.testing.assert_array_equal(facets[0][2], coords[[0, 1, 2, 3, 4, 7, 8, 9]])
    np.testing.assert_array_equal(facets[1][2], coords[10:20])
    np.testing.assert_array_equal(facets[2][2], coords[20:30])


def test_gather_adds_planar_facet_with_unit_normal():
    coords, js, cl, results = _state()
    seen = []
    facets = gather_facets(coords, js, cl, results, facet_fn=lambda p, n: seen.append(n) or {"n": len(p)})
    assert [f[4] for f in facets] == [{"n": 8}, {"n": 10}, {"n": 10}]
    np.testing.assert_allclose(seen, [[0, 0, 1]] * 3, atol=1e-12)


def test_gathered_tuples_export(tmp_path):
    coords, js, cl, results = _state()
    coords[:, 2] = 0.0  # flat facets, dip 0
    csv_path, rows = facet_export.export_facets(gather_facets(coords, js, cl, results), str(tmp_path))
    with open(csv_path, newline="") as f:
        assert [r["file"] for r in csv.DictReader(f)] == ["J_1_CL_1.dxf", "J_1_CL_2.dxf", "J_2_CL_1.dxf"]
