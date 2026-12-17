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


class _SF:
    def __init__(self, a):
        self.a = a

    def asArray(self):
        return self.a


class _Cloud:
    """Stand-in for a pycc cloud: points() and the two DSE scalar fields."""
    def __init__(self, coords, js, cl):
        self.coords, self.fields = coords, {"Discontinuity Set (DS)": js, "Cluster id (cl)": cl}

    def points(self):
        return self.coords

    def getScalarFieldIndexByName(self, name):  # -1 when missing, as pycc
        return list(self.fields).index(name) if name in self.fields else -1

    def getScalarField(self, index):
        return _SF(list(self.fields.values())[index])


def test_export_logs_skipped_degenerate_facets(tmp_path):
    from gui_facet_export import _FacetExportMixin
    coords, js, cl, results = _state()
    coords[:, 2] = 0.0
    coords[10:20] = np.outer(np.arange(10.0), [1.0, 1.0, 0.0])  # (1, 2) collinear -> skipped
    app, logs = _FacetExportMixin(), []
    app.cluster_planes_results, app.log = results, logs.append
    app.tr = lambda key, **kw: (key, kw)
    _, rows = app._export_cluster_facets(_Cloud(coords, js, cl), str(tmp_path), "points")
    assert [r["facet"] for r in rows] == ["CL_1", "CL_1"] and logs == [("facet_export.skipped", {"count": 1})]


def test_language_refresh_relabels_facet_export_entry():
    from unittest.mock import MagicMock
    from gui_translations import _TranslationMixin
    app = _TranslationMixin.__new__(_TranslationMixin)
    for name in ("menu_bar", "tools_menu", "i18n"):
        setattr(app, name, MagicMock())
    app.i18n.get.side_effect = lambda key, default=None: f"<{key}>"
    for name in ("tools_menu_index", "settings_menu_index", "language_menu_index", "about_menu_index"):
        setattr(app, name, 0)
    app._language_menu_label = app._rebuild_language_menu = lambda: None
    app._refresh_menu_language()
    app.tools_menu.entryconfig.assert_any_call(7, label="<facet_export.menu>")


def _persistence_cloud():
    """Family 1: clusters 1 and 2 on one plane (same D), cluster 3 on another; family 2: a 2-point cluster.
    All planes have the normal (0, -0.5, sqrt(3)/2): dip 30, dip direction 180."""
    rng = np.random.default_rng(1)
    coords = rng.random((32, 3))
    js = np.repeat([1, 1, 1, 0, 2], [10, 10, 8, 2, 2]).astype(float)
    cl = np.repeat([1, 2, 3, 1, 1], [10, 10, 8, 2, 2]).astype(float)
    d = np.where(cl == 3, 5.0, 2.0)
    fields = {"A": np.zeros(32), "B": np.full(32, -0.5), "C": np.full(32, np.sqrt(3) / 2), "D": d}
    cloud = _Cloud(coords, js, cl)
    cloud.fields.update(fields)
    return cloud


def test_gather_persistence_facets_matches_persistence_planes():
    import stereonet
    from gui_facet_export import gather_persistence_facets
    cloud = _persistence_cloud()
    facets = gather_persistence_facets(cloud, 1e-5)
    rows, _ = stereonet.analyze_persistence(cloud, 1e-5)
    assert [(f[0], f[1], len(f[2])) for f in facets] == [("J_1", "P_1", 20), ("J_1", "P_2", 8)]
    assert [(f"J_{r['family_id']}", f"P_{r['plane_id']}", r["n_points"]) for r in rows] == \
        [(f[0], f[1], len(f[2])) for f in facets]
    np.testing.assert_array_equal(facets[0][2], cloud.coords[:20])
    for f in facets:  # dip / dip direction from the normal, tolerance 1e-9 degrees
        assert abs(f[3]["dip"] - 30.0) < 1e-9 and abs(f[3]["dipdir"] - 180.0) < 1e-9
    assert gather_persistence_facets(cloud, 1e-5, [2]) == []  # 2-point plane skipped


def test_export_persistence_facets_writes_dxf_and_csv(tmp_path):
    from gui_facet_export import _FacetExportMixin
    app, logs = _FacetExportMixin(), []
    app.log, app.tr = logs.append, (lambda key, **kw: key)
    csv_path, rows = app._export_persistence_facets(_persistence_cloud(), str(tmp_path), 1e-5, [1])
    assert csv_path.endswith("persistence_facets.csv") and logs == []
    with open(csv_path, newline="") as f:
        assert [r["file"] for r in csv.DictReader(f)] == ["J_1_P_1.dxf", "J_1_P_2.dxf"]
    assert all((tmp_path / r["file"]).exists() for r in rows)
