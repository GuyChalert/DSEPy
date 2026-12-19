# -*- coding: utf-8 -*-
"""E7 outputs (SPEC E7 "Output", dev/DESIGN_E7.md slice E7b): per-volume table, per-bolt rows, CSV files and one
DXF of the bolt lines with one layer per block status (E7_UNSTABLE / E7_MARGINAL, as stability_export's E5_*).
Pure (numpy, csv, ezdxf lazily); the CloudCompare polylines are in gui_support. results = bolt_design.design_support
output {block id: options best first}; e5_rows = limit_equilibrium.solve_block rows.
"""

import csv
import os

import numpy as np

VOLUME_COLUMNS = ("id", "status", "FS_before", "FS_after", "n", "type", "maker", "kind", "mode", "method", "share",
                  "grout_free", "preset", "target_FS", "gamma_tanphi", "gamma_c", "gamma_a", "xi", "gamma_s", "diameter_mm", "design_load_kN", "capacity_kN", "strip_min_kN",
                  "trend", "plunge", "t_required_kN", "lock_off_kN", "spacing_m", "bond_length_m", "free_min_m",
                  "free_margin_m", "total_length_m",
                  "cost_eur", "price_status", "price_source", "price_date", "note")
BOLT_COLUMNS = ("id", "bolt", "head_x", "head_y", "head_z", "end_x", "end_y", "end_z", "length_m", "free_length_m",
                "bond_length_m", "trend", "plunge",
                "type", "maker", "diameter_mm", "lock_off_kN")


def best(results):
    """{block id: the first (best) option, or None when no bar qualified}."""
    return {k: (opts[0] if opts else None) for k, opts in results.items()}


def volume_rows(results, e5_rows):
    """One dict per designed block (VOLUME_COLUMNS), in e5_rows order; a block without option has n 0 and a note."""
    by_id = {r["id"]: r for r in e5_rows}
    out = []
    for bid, o in best(results).items():
        row = dict(id=bid, status=by_id[bid]["status"], FS_before=by_id[bid]["FS"], n=0,
                   note="no catalogue bar with a yield matches the filters")
        if o is not None:
            row.update({k: o[k] for k in VOLUME_COLUMNS if k in o})
        out.append(row)
    return out


def bolt_rows(results):
    """One dict per bolt of the best options (BOLT_COLUMNS); bolts are numbered from 1 per block."""
    out = []
    for bid, o in best(results).items():
        if o is None or not o["ok"]:
            continue
        for k, (h, e, L, Lf) in enumerate(zip(o["heads"], o["ends"], o["lengths"], o["free_lengths"]), 1):
            out.append(dict(id=bid, bolt=k, head_x=h[0], head_y=h[1], head_z=h[2], end_x=e[0], end_y=e[1],
                            end_z=e[2], length_m=L, free_length_m=Lf, **{c: o[c] for c in (
                                "bond_length_m", "trend", "plunge", "type", "maker", "diameter_mm", "lock_off_kN")}))
    return out


def _cell(v):
    if isinstance(v, (float, np.floating)):
        return "" if np.isnan(v) else "inf" if np.isinf(v) else f"{v:.6g}"
    return "" if v is None else v


def _write(path, columns, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        w.writerows({k: _cell(r.get(k)) for k in columns} for r in rows)
    return path


def write_support_dxf(path, results, e5_rows):
    """ASCII DXF R12 (ezdxf, U2): one 3D LINE per bolt (head -> end of the bond length) on layer E7_<STATUS>,
    XDATA block id / bolt number / length (U21, as stability_export)."""
    import ezdxf  # lazy: DSEPy still starts when ezdxf is missing, the export then reports the error
    doc = ezdxf.new("R12")
    doc.appids.new("DSEPY")
    msp = doc.modelspace()
    status = {r["id"]: r["status"] for r in e5_rows}
    for b in bolt_rows(results):
        layer = "E7_" + status[b["id"]].upper()
        if layer not in doc.layers:
            doc.layers.add(layer)
        line = msp.add_line((b["head_x"], b["head_y"], b["head_z"]), (b["end_x"], b["end_y"], b["end_z"]),
                            dxfattribs={"layer": layer})
        line.set_xdata("DSEPY", [(1000, "id"), (1040, float(b["id"])), (1000, "bolt"), (1040, float(b["bolt"])),
                                 (1000, "length_m"), (1040, float(b["length_m"]))])
    doc.saveas(path)
    return path


def export_support(out_dir, results, e5_rows):
    """support_volumes.csv + support_bolts.csv + support_bolts.dxf -> the three paths."""
    return (_write(os.path.join(out_dir, "support_volumes.csv"), VOLUME_COLUMNS, volume_rows(results, e5_rows)),
            _write(os.path.join(out_dir, "support_bolts.csv"), BOLT_COLUMNS, bolt_rows(results)),
            write_support_dxf(os.path.join(out_dir, "support_bolts.dxf"), results, e5_rows))
