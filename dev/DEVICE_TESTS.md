# Walks (agent walks report here; human-only steps collect in W-release, walked by the user before a PR)

## W-release (human steps, filled by the slices)
- **Full project on a real cloud** (s79/s80): `tests/walks/walk_full_project.py CLOUD [name] [actual] [bond_force]` runs every step in one CloudCompare session (no real clicks, so it also runs on a locked desktop). Clouds: `%LOCALAPPDATA%\claude-dsepy-chain\data\perozzo2024\perozzo_crop20m.xyz` (20 m crop) and `perozzo_strip70m_20cm.xyz` (crest-to-toe strip). Human check: open the HTML report and the Kinematics / Support / Rockfall groups in CloudCompare and judge them by eye (FINDINGS §43-§45).
- **E1 facet export** (updated s30)
  1. Load a cloud with normals and run Steps 1-3 (cluster analysis).
  2. Tools > "Export Facets (DXF + CSV)..." sits right after Persistence (tooltip shown; label still right after a language switch; greyed before Step 3, enabled after). Technical Report still shows its icon.
  3. The folder prompt starts in the loaded cloud's folder. Keep "Mesh of the facet points", Export: message "N facet(s) exported. CSV: <path>".
  4. One facets.dxf with one layer per J_x_CL_y; only the first face of each layer carries DSEPY XDATA. Open it in CloudCompare (also AutoCAD/QGIS if at hand). facets.csv has one row per facet with `layer` and `status`.
  5. Repeat with "Planar facet": flat polygons; with Facet shape = disk in Settings, disk layers.
  6. A failed cluster (e.g. collinear points) appears as a "skipped:" row in facets.csv and as a log line.
- **E2 persistence facet export** (updated s30)
  1. Run Steps 1-3, Tools > Persistence..., tick "Export facets (DXF + CSV)", try each mode (points mesh, planar), Calculate, pick a folder.
  2. The folder has persistence_facets.dxf (one layer per plane) and persistence_facets.csv, one row per plane of persistence-report.txt; dip = best fit over all merged points.
  3. Open the DXF in CloudCompare or QGIS: the mesh sits on the persistence plane's points.
  4. Repeat with Family = one set: only that set is exported.
  5. Tick both export boxes: one folder prompt; report, histograms and facets all land there.
  6. Force a failure (read-only folder): the facet error is logged; the report and histograms still appear.
- **E3f Kinematics window** (s45)
  1. Agent walk `tests/walks/walk_e3f_kinematics.py`: PASS s78 2026-12-18 (3 blocks, 0 unstable, 1 marginal).
  2. On a real cloud: Tools > Kinematics..., Run with the defaults; check the progress dialog cancels.
  3. Select a row, right-click > φ / c..., enter 40 / 0: FS and status change for every block of those sets.
  4. Right-click > Tension crack: none / a face, with water fill 0.5: FS changes.
  5. Switch the language: menu label and window texts follow.
- **E4c Key blocks window** (s54)
  1. Open a cloud with 3+ sets, Tools > Kinematics (rock blocks)..., Run with the defaults.
  2. The block table shows "JP code" (one digit per set, x = no face of that set) and a key-block class per block.
  3. Press "Key blocks...": the header lists the sets (dip/dipdir, φ) and the free face; the joint-pyramid table has 2^n rows, only removable JPs have an FS; the summary has one row per JP code.
  4. Select a block, press Space: its code count in the summary drops by 1.
  5. Right-click > φ / c, set 45 for a set: the Key blocks tables update and the set shows φ45; Escape closes the window.
  6. Switch the language to fr: the new labels are translated after reopening the window.
- **E6d Rockfall window** (s58)
  1. Run Tools > Kinematics (rock blocks)... first.
  2. Open Tools > Rockfall: the non-stable blocks are ticked.
  3. Add a point source; Run; cancel half-way: the runs done so far are kept.
  4. DB tree: the mesh, one polyline per run coloured by source, the stop cloud with its fields, the 3 Rockfall fields on the cloud.
  5. Export CSV: rockfall_<id>.csv, rockfall_<id>_paths.csv, rockfall_params.json.
  6. Tick CSF and run again (a second CloudCompare runs).
  7. Switch the language: the menu label follows.
  8. Agent walk `tests/walks/walk_e6d_rockfall.py`: PASS s78 (100 runs of 1 source, ground mesh 1405 triangles). Found and fixed: the two Impact law radio labels overlapped.
- **E3g Stereogram + Volume plot** (s61)
  1. Kinematics > Stereogram: change λ to 30, Enter -> the red zone widens; toggle ignore on a block -> its poles disappear.
  2. Kinematics > Volume plot: untick a mechanism -> its bars disappear; set min volume -> the left bars go.
  3. Agent walk `tests/walks/walk_e3g_stereogram.py`: PASS s78.
- **E3g 3D painting** (s63)
  1. Run Kinematics twice with Paint in 3D ticked (Mechanism, then Key-block class).
  2. The DB tree must have exactly one 'Kinematics blocks - <cloud>' group, and the cloud one of each of the 3 fields (Block id, Mechanism, Key-block class).
- **E5d Stability** (s67; section of the Kinematics window since s69)
  0. Kinematics > Run > Stability section: Compute FS, then Export CSV + DXF to a folder; check DXF layers E5_STABLE / E5_MARGINAL / E5_UNSTABLE. Change a set's φ (right-click) and check the Stability table updates.
  1. Run Kinematics, then Compute FS in the Stability section: the table and the 'E5 FS' field appear on the cloud.
  2. Set kh 0.1 (trend empty), Compute: FS drops and the log gives counts.
  3. Export CSV + DXF... with only 'unstable' ticked: stability.csv has only unstable rows; stability.dxf opens in a CAD viewer with layer E5_UNSTABLE only.
  4. Agent walk `tests/walks/walk_e5d_stability.py`: PASS s78 after the required-force fix (the marginal block showed "unknown" before).
- **E7b Support window** (s72)
  1. Run Kinematics, then Compute FS.
  2. Tools > Support: the catalogue shows price statuses; select a bar, type a price, Save price: status 'user <today>', still there after reopening. Empty price + Save: the shipped status comes back.
  3. Design: the table lists blocks with bolts, length and cost; group 'Support - <cloud>' holds red bolt lines; Design again replaces the group.
  4. Select a bar of a maker used in the design, Draft quote request: the text lists metres and bolts; Save as .txt.
  5. Export CSV + DXF: three files; the DXF has E7_* layers with lines.
  6. Agent walk `tests/walks/walk_e7b_support.py`: PASS s78 (1 marginal block, 1 bolt, 4.9 m).
  7. (s80) Tick "Bond length for the required force", Design again: same bolt count, shorter bars (bond 1.52 m minimum for small forces); untick: back to the bar-capacity lengths.
