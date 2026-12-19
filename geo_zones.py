"""Geological zones (task 1h, dev/DESIGN_1h.md): closed polygons drawn on the cloud, each zone with its own unit
weight, joint strength (zone and per set), grout-rock bond and rockfall ground class.

Pure numerics (no pycc, no tkinter). A block belongs to the zone of its centroid (user 2026-12-19, s91b), with
the polygon test of 1i (ground_zones.assign_polygons: best-fit plane, smallest polygon wins, U216). Every face of
a block uses the block's zone (user s92). Strength precedence facet > set-in-zone > zone > set > global (U211):
kinematics.friction(zone=block["zone"]).

A zone is a dict: name, gamma (kN/m3), phi (deg), c (kPa), Barton-Bandis phi_r (deg) / jrc / jcs (kPa, as sigma_n),
tau_rock (kPa, ultimate grout-rock bond), ground (rockfall ground class index), sets {set id: (phi, c, phi_r, jrc,
jcs)} (shorter tuples allowed, kinematics.ZONE_STRENGTH order). None = not set (falls through to the next level).
With phi_r, jrc and jcs a face uses Barton-Bandis (limit_equilibrium.analyse_stability; the friction check of the
Kinematics table stays phi, c).
"""
import numpy as np

import ground_zones

KEYS = ("gamma", "phi", "c", "phi_r", "jrc", "jcs", "tau_rock", "ground")


def zone(name, sets=None, **kw):
    """A zone dict; unknown keys raise (typo guard)."""
    bad = set(kw) - set(KEYS)
    if bad:
        raise ValueError(f"unknown zone keys {sorted(bad)}")
    return dict({k: None for k in KEYS}, name=str(name), sets=dict(sets or {}), **kw)


def assign_points(P, polygons, plane_points):
    """Zone index per point (-1 = none): polygons [(index, (k,3) vertices)] tested in the best-fit plane of
    `plane_points` (the cloud), smallest polygon wins (as ground_zones.assign_polygons, U216)."""
    return ground_zones.points_in_polygons(P, polygons, plane_points)


def tag_blocks(blocks, zones, polygons, plane_points):
    """Set block["zone"] (zone dict or None) and block["gamma"] (zone unit weight, if set) from the block centroid.
    polygons [(zone position in `zones`, vertices)]. Returns {zone name: block count} (None = outside)."""
    idx = assign_points([b["centroid"] for b in blocks], polygons, plane_points) if blocks else []
    count = {}
    for b, i in zip(blocks, idx):
        z = zones[i] if i >= 0 else None
        b["zone"] = z
        b.pop("gamma", None)
        if z is not None and z.get("gamma") is not None:
            b["gamma"] = float(z["gamma"])
        name = z["name"] if z is not None else None
        count[name] = count.get(name, 0) + 1
    return count


def bolt_overrides(block, bolt_table):
    """Bolt dict overrides for a block whose zone sets tau_rock: the zone name becomes the 'rock' of the bond table
    (bolt_design.bond_per_m). {} when the block has no zone bond."""
    z = block.get("zone")
    if not z or z.get("tau_rock") is None:
        return {}
    return dict(rock=z["name"], bond_table=dict(bolt_table, **{z["name"]: float(z["tau_rock"])}))


def ground_fill(zone_tri, geo_tri, zones):
    """Rockfall ground class per triangle: the 1i class (zone_tri >= 0) wins; else the geological zone's ground
    class (geo_tri = zone position per triangle, -1 none) when set; else -1 (1i default / rapid rule)."""
    out = np.array(zone_tri, int, copy=True)
    for k, z in enumerate(zones):
        if z.get("ground") is not None:
            out[(out < 0) & (np.asarray(geo_tri) == k)] = int(z["ground"])
    return out
