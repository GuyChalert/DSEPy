# DESIGN 1h: geological zones (s92)

Task 1h (dev/NEXT_SESSION_PROMPT.md queue). Answers: SPEC §5 's90' (zones = polygons; properties unit weight,
grout-rock bond, rockfall, joint strength per zone and / or per set), 's90e' (U211 precedence), 's91b' (block zone
= centroid), 's92' (below), U190 / U195 (2026-12-18: zones on the 3D cloud; contacts as joints and per-zone sets as
options). No new published equation: zones only choose WHICH existing input (unit weight, phi / c, bond, ground
class) a block uses; every value stays the user's.

## 1. Zone table

One row per zone: name; unit weight gamma (kN/m3); phi (deg) and c (kPa) for the whole zone; per-set (phi, c, phi_r, JRC, JCS) inside
the zone (text 'set:phi/c/phi_r/JRC/JCS; ...', trailing blanks may be left out); ultimate grout-rock bond tau_rock (kPa); rockfall ground class (index in the 1i table). Every cell may stay
blank = not set: the block falls through to the next level (global field, set override, bond table row, 1i rule).
Stored as JSON in the cloud's metadata (key `DSE_zones`, beside DSEPy's `STATE_KEY` state; saved with the
CloudCompare .bin project). Own choice **U220** (kept s92).

## 2. Drawing the zones (s92 answer: 'Assign selected')

pycc 2.14 cannot start CloudCompare's Trace polyline tool or receive picks (no Qt bindings, no picking hook in
pycc.pyi), so DSEPy cannot open the digitizer itself. The user draws a closed polyline with CloudCompare's
**Trace polyline** tool on the 3D cloud (U195), selects it in the DB tree and presses **Use selected polyline** on a
zone row of DSEPy's Zones dialog: DSEPy renames it `zone: <name>`. Only polylines named `zone: ...` are geological
zones, so they never clash with 1i ground-class polylines. (pycc 2.14 has no addChild / detach: DSEPy cannot move
them into a group.) A zone may have several polylines.

## 3. Which zone a block is in

Block centroid tested against the polygons in the best-fit plane of DSEPy's cloud (ground_zones.points_in_polygons,
the 1i test, U216: nested polygons -> the smallest wins). Outside every polygon: no zone (today's behaviour).
**Every face of a block uses the block's zone** (s92 answer): a face shared by blocks in two zones may get two
strengths.

## 4. Uses

- **Strength** (kinematics.friction, zone = block["zone"]): facet > set-in-zone > zone > set > global (U211); phi and
  c fall through separately. Zones also take Barton-Bandis inputs phi_r, JRC, JCS (user s92, U221), key by key
  set-in-zone > zone (kinematics.zone_values): with all three the face uses Barton-Bandis in E5 (one missing ->
  Mohr-Coulomb fallback, U24); a face with any zone strength drops the set's Barton-Bandis input (zone outranks set).
  The Kinematics table friction check and Support stay phi / c (as today for sets). Used by Kinematics (friction check), FS in the Kinematics table, E5 Stability, Support.
- **Unit weight**: block["gamma"] replaces the global gamma in analyse_blocks, solve_block, block_fs, bolt FS, and the
  rockfall source mass M = gamma / g V.
- **Bolts**: zone tau_rock -> bolt 'rock' = zone name in the bond table (bolt_design.design_support).
- **Rockfall ground** (s92 answer): ground triangles inside a zone polygon that no 1i ground zone covers take the
  zone's ground class (geo_zones.ground_fill); then the 1i default / rapid rule. Source block mass from the zone
  gamma.
- Key-block set orientations (keyblock.set_orientations) stay set-level (one phi per set).

## 5. Slices

- **1h-a numerics** (s92, DONE): geo_zones.py (zone, assign_points, tag_blocks, bolt_overrides, ground_fill),
  ground_zones.points_in_polygons (shared), kinematics.friction(zone=), per-block gamma in kinematics /
  limit_equilibrium / gui_kinematics / bolt_design / rockfall. Tests tests/test_geo_zones_1h.py.
- **1h-b GUI + pycc**: Kinematics window 'Zones...' button -> Zones dialog (table, add / delete row, per-set text
  'set:phi/c; ...', Use selected polyline); zones read at Compute (block tagging, log line per zone); Block window
  row 'zone'; Rockfall ground fill; CSV column zone (stability, support). Locales x 25. Walk step.
- **1h-c** (s92 answer: later, with a design addendum): lithological contact acting as a joint in block search
  (option), joint sets per zone with an option to keep global sets (U190).
