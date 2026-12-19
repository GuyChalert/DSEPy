# 1d Block window (s90 design note; built s90b (1d-a) and s90e (1d-b))

User asks (2026-12-18, SPEC §5 's87' and 's90'): blocks in the CloudCompare 3D view as closed meshes carrying
their characteristics, coloured by stability; picking one opens a 'Block' window with its characteristics and a
front view with the joints that cut it, each in its set colour.

## 1. Colour by stability (kinematics_cc)
- `STAB_COLOURS` (user's colours): yellow (255, 215, 0) = no stability row yet (no Compute FS, or status
  'unknown': own choice, the assessment did not give a value); green (44, 160, 44) = 'not removable';
  blue (31, 119, 180) = removable and 'stable'; orange (255, 127, 14) = 'marginal'; red (214, 39, 40) = 'unstable'.
- `block_colours(rows, kb_checked, by="stability", stability=rows_E5)`; Kinematics window radio 'Colour by'
  gets a third value 'stability' (gui_kinematics colour_by); Compute FS repaints when that value is on.
- Mesh name stays "Block <id> <mechanism>" (the pick reads the id from it), group "Kinematics blocks - <cloud>".

## 2. Pick (answered s87: no polling)
- Kinematics window: button 'Show selected' -> `CC.getSelectedEntities()` (already used in main_gui), first entity
  whose name matches `^Block (\d+)\b` and whose parent is the current run's group -> open the Block window for it.
  Nothing matching -> log line. Double-click on a row of the Kinematics block table -> same window.

## 3. Block window (new `gui_block.py` mixin + pure `block_view.py`)
Left: characteristics table (answered s90, all four groups), from the stored results of the same cloud:
- Geometry: id, volume (m3), weight (kN, gamma of the Stability run or 27), sets and facets that cut it
  (contact faces' labels -> set ids), free-face area (m2), height (max - min z), centroid.
- Kinematics: mechanism, removable, key-block class (E4, if run).
- Stability: FS, FS toppling, governing mode, status, water fill / kh / kv, required force kN and trend / plunge.
- Support + rockfall: best bolt option (n, bar, total length, cost, note) if Support ran; rockfall runs from this
  block as a source: runs, max runout, max energy, max bounce height (if Rockfall ran with it as a source).
  A group whose step was not run shows "not run".
Right: front view (answered s90): camera along the block's main free-face normal looking into the slope.
- Basis: m = outward normal of the largest free-face patch (bolt_design.free_face_groups, area-weighted normal);
  e1 = horizontal along strike (z x m normalised; m vertical -> x), e2 = m x e1 (up the face); view plane through
  the block centroid. Points projected: (p - c) . e1, (p - c) . e2; depth d = (p - c) . m for painter order.
- Drawn (matplotlib in Tk, as gui_volume_plot): ground = cloud points within 1.5 x block size of the centroid,
  subsampled to <= 20 000, grey, alpha 0.15 (transparent topography); block edges black; each contact (joint)
  face filled in its set colour, alpha 0.5, label 'J<set>'; faces drawn far to near (depth of the face centre).
- Set colours: the colour DSEPy uses for the set in the other windows. Own choice to check in code: the Kinematics
  stereogram uses matplotlib C{i % 10} in set order (gui_stereogram.draw); the main window's set colours must be
  read first and used if they differ (both windows then share one helper).
Pure helpers (tested without Tk / pycc): `view_basis(block)`, `project(P, basis)`, `face_polygons_2d(block, basis)`
(sorted far to near), `block_summary(bid, kin, stab, support, rockfall)` -> rows (group, label, value).
Tests: a box block with a known free face -> basis axes, projected corners exact (1e-12); summary rows for a run
without Stability ('not run'); colour table per status.

## 4. Slices
**1d-a DONE s90b** (`block_view.py`, `gui_block.py`, kinematics_cc STAB_COLOURS, gui_kinematics 'Show selected block'
+ double-click on columns 2+, gui_stability repaints when colour_by = stability). Vertices for geometry come from the
face polygons (rock_blocks.block_mesh only takes the convex-piece form). Window = summary tree only.
1d-a: stability colours + 'Show selected' + double-click (pick only opens a stub window listing the summary).
1d-b: front view + walk (walk_e3f extended: pick by the Tk command channel, screenshot of the Block window).
