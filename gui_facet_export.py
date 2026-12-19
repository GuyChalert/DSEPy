# -*- coding: utf-8 -*-
"""Tools > Export Facets (SPEC E1 GUI): one DXF (one layer per cluster facet) + one CSV, through facet_export.
Also the persistence planes of Tools > Persistence (SPEC E2): gather_persistence_facets."""

import os
import re

import numpy as np
import tkinter as tk
from tkinter import filedialog, messagebox

import facet_export


def gather_facets(coords, js, cl, cluster_results, facet_fn=None):
    """Tuples for facet_export.export_facets from DSEPy state, as create_cluster_facets reads it.

    coords: N x 3 cloud points; js, cl: the "Discontinuity Set (DS)" and "Cluster id (cl)" values;
    cluster_results: self.cluster_planes_results ({family: {cluster: plane info}}).
    Clusters <= 0 (noise), with < 3 finite points or no normal are skipped.
    facet_fn(points, unit normal) -> DSEPy planar facet dict (or None) is added as 5th item when given.
    Names: set "J_<family>", facet "CL_<cluster>", as the CloudCompare facet meshes."""
    coords = np.asarray(coords, float)
    js, cl = np.asarray(js, float).ravel(), np.asarray(cl, float).ravel()
    ok = np.isfinite(js) & np.isfinite(cl) & np.all(np.isfinite(coords), axis=1)
    idx = np.flatnonzero(ok)
    # one sort for all clusters, not one full-cloud mask per cluster (as create_cluster_facets)
    keys, inverse = np.unique(np.rint(np.c_[js[idx], cl[idx]]).astype(np.int64), axis=0, return_inverse=True)
    order = np.argsort(inverse.ravel(), kind="stable")
    groups = dict(zip(map(tuple, keys.tolist()), np.split(idx[order], np.cumsum(np.bincount(inverse.ravel()))[:-1])))
    out = []
    for fam in sorted(cluster_results or {}, key=int):
        for clu, info in sorted((cluster_results[fam] or {}).items(), key=lambda kv: int(kv[0])):
            pts_idx = groups.get((int(fam), int(clu)))
            if int(clu) <= 0 or pts_idx is None or pts_idx.size < 3 or not isinstance(info, dict) or "normal" not in info:
                continue
            item = (f"J_{int(fam)}", f"CL_{int(clu)}", coords[pts_idx], info)
            if facet_fn is not None:
                normal = np.asarray(info["normal"], float).ravel()
                item += (facet_fn(item[2], normal / np.linalg.norm(normal)),)
            out.append(item)
    return out


def cloud_folder(cloud):
    """Folder of the cloud's file, or None. CloudCompare names the container of a loaded file
    "<file name> (<absolute folder>)" (qCC_io FileIOFilter::LoadFromFile:
    container->setName(QString("%1 (%2)").arg(fi.fileName(), fi.absolutePath()))); a parent of the cloud
    carries it in the GUI (command-line smoke: no parent, so None there)."""
    obj, depth = cloud, 0
    while obj is not None and depth < 20:
        name = str(obj.getName())
        # the file name or folder may hold " (" too: try every split, keep the first existing folder
        for m in re.finditer(r" \(", name) if name.endswith(")") else ():
            if os.path.isdir(name[m.end():-1]):
                return os.path.normpath(name[m.end():-1])
        obj, depth = getattr(obj, "getParent", lambda: None)(), depth + 1
    return None


def gather_persistence_facets(cloud, d_tolerance, family_ids=None, facet_fn=None):
    """Tuples for facet_export.export_facets from the persistence analysis (Tools > Persistence, SPEC E2).

    A persistence facet is one plane row of stereonet.analyze_persistence: the points of every cluster
    (cl > 0) of one family (DS > 0) whose median D agree within d_tolerance (stereonet._cluster_plane_groups,
    so the same grouping as the persistence report). Its plane: the group normal (median A, B, C of the
    group's first cluster). Its exported dip / dip direction: the least-squares plane of ALL the merged
    points (user U36; facet_export.best_fit_plane), by stereonet.f_vnorm2clar_v02. Non-finite points give
    NaN values, so facet_export skips the facet (U32). facet_fn: as gather_facets, on the best-fit normal.
    Planes with < 3 points are skipped, as analyze_persistence does. family_ids None = every family.
    Names: set "J_<family>", facet "P_<plane_id>", plane_id as in persistence-report.txt."""
    import stereonet
    if family_ids is None:
        ds = np.asarray(cloud.getScalarField(cloud.getScalarFieldIndexByName("Discontinuity Set (DS)")).asArray(),
                        dtype=int)
        family_ids = sorted(int(v) for v in np.unique(ds) if v > 0)
    out = []
    for fam in family_ids:
        for group in stereonet._cluster_plane_groups(cloud, int(fam), d_tolerance):
            if len(group["points"]) < 3:
                continue
            pts = np.asarray(group["points"], float)
            finite = np.isfinite(pts).all()
            normal = facet_export.best_fit_plane(pts)[1] if finite else np.full(3, np.nan)
            dipdir, dip = stereonet.f_vnorm2clar_v02(normal)
            info = {"normal": normal, "dip": float(np.ravel(dip)[0]), "dipdir": float(np.ravel(dipdir)[0])}
            item = (f"J_{int(fam)}", f"P_{group['plane_id']}", pts, info)
            out.append(item + (facet_fn(pts, normal) if finite else None,) if facet_fn is not None else item)
    return out


def waviness_windows(spacing_results):
    """{set name "J_<family>": detrend window W (m)} for facet_export (1l-J3, U212 own reading): the in-situ block
    size along a facet = the smallest mean normal spacing of the OTHER sets (stereonet.analyze_normal_spacing
    "mean", Tools > Normal Spacing). Sets with no finite other spacing are left out (facet_export.WAVINESS_W)."""
    means = {int(r["family_id"]): float(r["mean"]) for r in spacing_results or ()
             if np.isfinite(r.get("mean", np.nan)) and r["mean"] > 0}
    out = {}
    for fam in means:
        others = [m for f, m in means.items() if f != fam]
        if others:
            out[f"J_{fam}"] = min(others)
    return out


class _FacetExportMixin:
    def open_facet_export_tool(self):
        cloud = self._analysis_cloud()
        if cloud is None:
            return
        title = self.tr("facet_export.title")
        dialog = tk.Toplevel(self.root)
        dialog.title(title)
        dialog.transient(self.root)
        dialog.grab_set()
        folder = tk.StringVar(value=self._facet_export_folder(cloud))
        mode = tk.StringVar(value="points")

        tk.Label(dialog, text=self.tr("facet_export.folder")).grid(row=0, column=0, padx=10, pady=8, sticky="w")
        tk.Entry(dialog, textvariable=folder, width=45).grid(row=0, column=1, padx=4, pady=8, sticky="ew")
        tk.Button(dialog, text=self.tr("facet_export.browse"),
                  command=lambda: folder.set(filedialog.askdirectory(parent=dialog, initialdir=folder.get()) or folder.get())
                  ).grid(row=0, column=2, padx=10, pady=8)
        tk.Radiobutton(dialog, text=self.tr("facet_export.mode_points"), variable=mode, value="points"
                       ).grid(row=1, column=0, columnspan=3, padx=10, sticky="w")
        tk.Radiobutton(dialog, text=self.tr("facet_export.mode_planar"), variable=mode, value="planar"
                       ).grid(row=2, column=0, columnspan=3, padx=10, sticky="w")

        def run():
            try:
                dialog.config(cursor="watch")
                dialog.update_idletasks()
                csv_path, rows = self._export_cluster_facets(cloud, folder.get(), mode.get())
            except Exception as exc:
                dialog.config(cursor="")
                self.log(self.tr("facet_export.error", error=exc))
                messagebox.showerror(title, self.tr("facet_export.error", error=exc), parent=dialog)
                return
            self.facet_export_dir = folder.get()  # remembered for the next export in this session
            done = self.tr("facet_export.done", count=sum(r["status"] == "ok" for r in rows), path=csv_path)
            self.log(done)
            dialog.destroy()
            messagebox.showinfo(title, done)

        run_button = tk.Button(dialog, text=self.tr("facet_export.run"), command=run, bg="#d1e7dd")
        run_button.grid(row=3, column=0, columnspan=3, pady=12)
        run_button.focus_set()
        dialog.bind("<Return>", lambda _e: run())
        dialog.columnconfigure(1, weight=1)

    def _facet_export_folder(self, cloud):
        """Folder offered: the one already used in this session, else the cloud file's folder (U27 default),
        else the home folder. Own choice (to confirm, U68): a folder the user picked wins over the default."""
        return getattr(self, "facet_export_dir", None) or cloud_folder(cloud) or os.path.expanduser("~")

    def _facet_shape_fn(self, mode):
        """None for the points mesh; for "planar" DSEPy's facet of the Settings facet shape (U29):
        fn(points, unit normal) -> facet dict, or DSEPy's failure message (facet then skipped, U34)."""
        if mode != "planar":
            return None
        import stereonet
        facet_type = self._canonical_facet_type()

        def fn(pts, n):
            shape, message = stereonet.compute_cluster_convex_facet(pts, n, facet_type=facet_type)
            return shape if shape is not None else message
        return fn

    def _export_cluster_facets(self, cloud, out_dir, mode):
        """Read the DSE fields of `cloud`, gather its facets and export them (facet_export.export_facets)."""
        # shortcut: runs in the Tk thread with a busy cursor, no progress dialog; upgrade if big clouds stall.
        sf = lambda name: cloud.getScalarField(cloud.getScalarFieldIndexByName(name)).asArray()
        facets = gather_facets(cloud.points(), sf("Discontinuity Set (DS)"), sf("Cluster id (cl)"),
                               self.cluster_planes_results, self._facet_shape_fn(mode))
        return self._write_facets(facets, out_dir, mode=mode)

    def _export_persistence_facets(self, cloud, out_dir, d_tolerance, family_ids=None, mode="points"):
        """Persistence planes of `cloud` -> persistence_facets.dxf (one layer each) + persistence_facets.csv."""
        facets = gather_persistence_facets(cloud, d_tolerance, family_ids, self._facet_shape_fn(mode))
        return self._write_facets(facets, out_dir, csv_name="persistence_facets.csv", mode=mode)

    def _write_facets(self, facets, out_dir, **kw):
        if not facets:
            raise ValueError(self.tr("dialog.facets_missing"))
        spacing = (getattr(self, "report_records", None) or {}).get("spacing") or {}
        windows = waviness_windows(spacing.get("results"))
        for name in sorted({f[0] for f in facets}):
            self.log(self.tr("facet_export.waviness_window", name=name,
                             w=f"{windows.get(name, facet_export.WAVINESS_W):.3g}",
                             note="" if name in windows else self.tr("facet_export.waviness_default")))
        csv_path, rows = facet_export.export_facets(facets, out_dir, windows=windows, **kw)
        skipped = [r for r in rows if r["status"] != "ok"]
        for r in skipped:  # U32 / U34: each skipped facet is logged with its reason
            self.log(self.tr("facet_export.skipped_facet", name=f"{r['set']}_{r['facet']}", reason=r["status"]))
        if skipped:
            self.log(self.tr("facet_export.skipped_count", count=len(skipped)))
        return csv_path, rows
