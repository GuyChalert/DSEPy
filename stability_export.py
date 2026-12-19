# -*- coding: utf-8 -*-
"""E5 outputs (SPEC E5 "Export", dev/DESIGN_E5.md 7 "Outputs"): CSV, one DXF of the block volumes with one layer
per status, and the per-point values of the "E5 FS" / "E5 required force (kN)" scalar fields.
Pure (numpy, csv, ezdxf lazily); the pycc write is in gui_stability. Rows = limit_equilibrium.solve_block rows.
"""

import csv
import os

import numpy as np

import rock_blocks

# SPEC E5 columns first, then the DESIGN_E5 7 extras (own choice, to confirm U47)
CSV_COLUMNS = ("id", "sets", "zone", "volume", "weight", "mechanism", "FS", "required_force_kN", "force_trend",
               "force_plunge", "status", "governs", "mode_faces", "FS_topple", "N_kN", "sigma_n_kPa", "phi_eff_deg",
               "water_method", "fill", "kh", "kv", "seismic_trend", "target_FS", "error")
STATUSES = ("not removable", "stable", "marginal", "unstable", "unknown")
FIELDS = ("E5 FS", "E5 required force (kN)")
FS_FIELD_CAP = 100.0  # own choice (to confirm U165): FS inf (nothing drives) -> 100 so the colour scale stays finite


def filter_rows(rows, statuses=STATUSES):
    """Rows whose status is in statuses (SPEC E5: all by default, or only stable and/or only unstable)."""
    return [r for r in rows if r["status"] in statuses]


def _cell(v):
    if isinstance(v, (float, np.floating)):
        return "" if np.isnan(v) else "inf" if np.isinf(v) else f"{v:.6g}"
    return "" if v is None else v


def write_stability_csv(path, rows):
    """One row per block, columns CSV_COLUMNS (NaN empty)."""
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=CSV_COLUMNS, extrasaction="ignore")
        w.writeheader()
        w.writerows({k: _cell(r.get(k)) for k in CSV_COLUMNS} for r in rows)
    return path


def write_stability_dxf(path, blocks, rows):
    """One ASCII DXF R12 (ezdxf, U2), each block a closed set of 3DFACE triangles (rock_blocks.block_mesh) on
    layer E5_<STATUS> (U47), XDATA id / FS / force once per block on its first face (U21, as
    facet_export.write_facet_dxf, whose one-layer-per-item rule does not fit here)."""
    import ezdxf  # lazy: DSEPy still starts when ezdxf is missing, the export then reports the error
    doc = ezdxf.new("R12")
    doc.appids.new("DSEPY")
    msp = doc.modelspace()
    by_id = {b["id"]: b for b in blocks}
    for r in rows:
        layer = "E5_" + r["status"].upper().replace(" ", "_")
        if layer not in doc.layers:
            doc.layers.add(layer)
        V, T = rock_blocks.block_mesh(by_id[r["id"]])
        xd = [(1000, "id"), (1040, float(r["id"]))] + [
            x for k in ("FS", "required_force_kN") if np.isfinite(r[k]) for x in ((1000, k), (1040, float(r[k])))]
        for i, t in enumerate(T):
            face = msp.add_3dface(V[[t[0], t[1], t[2], t[2]]].tolist(), dxfattribs={"layer": layer})
            if i == 0:
                face.set_xdata("DSEPY", xd)
    doc.saveas(path)
    return path


def export_stability(out_dir, blocks, rows, statuses=STATUSES):
    """stability.csv + stability.dxf of the rows with a ticked status -> (csv path, dxf path)."""
    rows = filter_rows(rows, statuses)
    return (write_stability_csv(os.path.join(out_dir, "stability.csv"), rows),
            write_stability_dxf(os.path.join(out_dir, "stability.dxf"), blocks, rows))


def field_values(ids, rows):
    """{FIELDS name: per-point float values} from per-point block ids (rock_blocks.point_block_ids, -1 = none):
    NaN on points of no block or of a block without FS; FS inf -> FS_FIELD_CAP."""
    ids = np.asarray(ids, int)
    out = {}
    for name, key in zip(FIELDS, ("FS", "required_force_kN")):
        lut = {r["id"]: min(r[key], FS_FIELD_CAP) if key == "FS" else r[key] for r in rows}
        out[name] = np.array([lut.get(int(i), np.nan) for i in ids], float)
    return out
