# Changelog

All notable changes to DSEPy are documented in this file.

## [Unreleased] - 1.0.4beta

### Added

- Geological zones: Kinematics window 'Zones...' opens a table of zones (unit weight, friction angle, cohesion, Barton-Bandis residual angle / JRC / JCS, per-set strength, grout-rock bond, rockfall ground class; blank = not set). Draw a closed polyline around a zone with CloudCompare's Trace polyline tool, select it and press 'Use selected polyline' (it is renamed 'zone: <name>'). A block takes the zone of its centre: its weight, joint strength (facet > set in zone > zone > set > global), bolt bond and rockfall mass follow the zone; rockfall ground inside a zone takes its ground class where no ground-class zone is drawn. The zone table is saved with the cloud. Block window and stability CSV show the zone.
- Rockfall: ground classes and zones. Choose the Rockyfor3D soil-type table (with its roughness values) or the RocFall restitution table (short list + a library of every published row with its reference); edit the classes in a table; draw zones as closed polylines named after a class, or give a scalar field with the class number; outside the zones use a default class or Rockyfor3D's rule by slope. New rebound law 'Rockyfor3D' (penetration, roughness Rt, spin and energy limits). The run CSV gets the class where each rock stopped; the ground mesh gets a 'Rockfall ground class' field.
- Export Facets: joint roughness split into waviness and unevenness: new columns 'waviness_i_deg' (angle the block must climb, from the long shape of each down-dip profile) and 'waviness_base_m' (the window W, the smallest mean spacing of the other sets from Normal Spacing, else 1 m). 'jrc_barton_al' now measures only the unevenness, capped at 20 and never blank; column 'n_patches_jrc_blank' removed. Stability: a waviness angle i no longer adds to the Barton-Bandis peak; friction = max(peak, phi_r + i) (ISRM 1978).

- Kinematics: 'Colour by: Stability' paints the blocks yellow (no stability result yet), green (not removable), blue (stable), orange (marginal) or red (unstable); Compute FS repaints them. 'Show selected block' (block mesh selected in CloudCompare) or a double-click on a table row opens a Block window with the block's geometry, kinematics / key-block class, stability, support and rockfall results, and a front view (looking into the slope along the main free face) with the joints that cut the block in their set colours over the transparent scan. The Kinematics stereogram now uses the main window's set colours.

- Support window: bolt mode (passive dowel / tensioned anchor, also per block with 'Tensioned anchor for selected blocks'), load share (equal / sum), 'Grout the free length' and 'Temporary support' ticks, design method (global safety factor or limit state with EN 1997-1 DA1-C2 / DA2* / DA3 and Italy NTC 2018 presets; every factor editable), grout-bar bond table (cement, threadbar, resin) and the expansion shell anchored length. In limit state the stable blocks are re-checked with the factored strengths and bolted if they fail. New 'Mode' column; the CSV gets the preset, factors and grout tick.

- Bolt design (numerics; Support window fields follow): passive dowels (default) or tensioned anchors, each bolt checked for steel, bond beyond the joint (grout-bar and grout-rock) and stripping out of the block; safety-factor or limit-state design with EN 1997-1 (DA1-C2, DA2*, DA3) or Italian NTC 2018 presets; bolt kinds (grouted / resin bar, hollow bar, strand, Split Set, Swellex, expansion shell; friction bolts only for temporary support); load shared equally or summed (SWedge style); note on flat holes.

- Export Facets: Barton JRC measured with a straight edge along each down-dip profile (was the whole-patch spread, too high); new columns 'jrc_min_detectable' (smallest JRC above the scan noise) and 'n_patches_jrc_blank' (patches above JRC 20); 'jrc_z2_dip' left blank unless the profile step is 2 mm or less.
- Support: bolts get a free (not grouted) length: at least 'Free length min (m)' (default 0.5) and always reaching 'Free length past rear joint (m)' (default 0.5) beyond the joint the bolt leaves the block through, so the grout never starts inside the block. Both can be set to 0; CSVs list the free and bond length of each bolt.
- Kinematics: persistence can be set per joint set (infinite, one outline per plane, or only the scanned patches 'as seen') in 'Per set...'; new field 'Joint coverage to cut (%)' (default 95, also per set) lets joints reach further than what was scanned.
- Rockfall: hard impacts bounce less (normal restitution lowered with impact speed, as Rockyfor3D); tick box 'Lower the normal restitution Rn at fast impacts', on by default. Bounce height is also given normal to the ground (CSV column max_hn_m, new CloudCompare field). The window warns that published coefficients were fitted on 2-5 m terrain models.
- Stability: blocks that cannot come out are now shown and exported as 'not removable' instead of 'stable'.
- Key blocks: toppling blocks are classed 'rotation' and ambiguous ones 'unresolved' instead of 'key block'.
- Rockfall: holes inside the ground mesh are now closed (each separate piece of the mesh keeps its outer edge), and unscanned bands that split the ground into separate pieces are bridged, so fewer rocks fall through gaps in the scan.
- Rockfall: ground mesh normals now point out of the slope (before: always up, i.e. into the rock under overhangs); rocks under an overhang fall off it. New tick box 'Reverse the normals' in case the mesh comes out inside-out.
- Export Facets: roughness columns (and JRC) are now measured on each touching patch of a cluster, not on all its scattered points; JRC above 20 (off Barton's chart) is left blank; new column n_patches.
- Fixed: rockfall runs could slide off the edge of the ground mesh and keep falling forever (thousands of m/s, hundreds of km); they now end as "left the mesh". A rock sliding off a hole in the mesh now flies and can land lower down; at mesh corners it no longer starts its flight under the ground; a rock trapped between two triangles stops ("stuck") instead of looping.
- Support: new option "Bond length for the required force" sizes each bolt's grouted length for the force it carries (times the bond safety factor) instead of the bar's full capacity.
- Kinematics: blocks whose free face lies outside the scanned area are dropped, overlapping copies of one block from neighbouring windows are removed, and the log says how many blocks can actually move out.
- Fixed: the Stability section showed "unknown" for some marginal blocks (the bolt-force step failed on real blocks); they now show "marginal" with their required force, and Support can design their bolts.
- Fixed: the two Impact law choices in the Rockfall window were drawn on top of each other.
- Bolt catalogue: prices in another currency are converted to EUR with your own rate (new column `rate_to_eur`); a row without a rate shows no price.
- Bolt design: blocks cut by a ground mesh now get their bolt pattern over the whole free face, not one triangle; no empty Support group is added when no bolt fits.
- Tools > Support (rock bolts): bolt design for unstable and marginal blocks (number, angle, length, cost), bolt catalogue with your own prices and quote requests, bolt lines in CloudCompare, CSV and DXF export.
- Bolt support design core (E7a): bolt catalogue with your own prices kept in a user file, and per-block bolt number, angle, length, layout and cost for unstable blocks (no window yet).
- Kinematics: pre-merge angle and minimum block volume settings; 'Paint in 3D' writes block id, mechanism and key-block class fields and coloured block meshes into CloudCompare (a new run replaces them).
- Rockfall: a clear error when CloudCompare's CSF ground file cannot be read.
- Kinematics window: Stereogram (poles, slope face, friction cone, sliding/toppling zones, lateral limits) and Volume plot (histogram with filters).
- Kinematics table words translated; missing translations added.
- Block search: near planes of a set within an angle tolerance (default 5°) are pre-merged (U92).
- Blocks under a minimum volume (default 1e-4 m³) are dropped and logged (U82).
- Rockfall timing test: 1000 runs on 250 k triangles < 60 s (U130/U105).
- Tools > Rockfall: lumped-mass rockfall trajectories on a ground mesh of the cloud (sources from Kinematics blocks or typed points), stop points, energy / bounce height / passage count per cell, CSV export.
- Kinematics window: "Key blocks..." shows key-block theory (Goodman & Shi) for the joint sets (joint-pyramid table under the cloud's free face) and a per-JP-code summary of the rock blocks; the block table gets JP code and key-block class columns.
- Rockfall (in progress): ground mesh from the cloud (optional CSF ground filter through CloudCompare, voxel smoothing) and CloudCompare outputs (ground mesh, trajectory polylines, stop points, passage / energy / bounce-height fields).
- Key-block check of the found rock blocks: joint-pyramid code and key-block class per block, summary per code (numerics; GUI to come).
- Rockfall engine: sliding, stopping, random scatter, per-cell statistics and CSV export (no tab yet).
- Test bench: headless CloudCompare smoke driver (`tests/smoke`), GUI walk helper (`tests/walks`), known-answer synthetic clouds (`tests/synthetic.py`); `requirements-dev.txt`.
- Facet export module `facet_export.py` (points or planar mesh per facet, metrics, DXF + CSV); not in the GUI yet.
- Tools > Export Facets (DXF + CSV): one DXF mesh per cluster facet plus a CSV with dip, dip direction, area, roughness and lengths.
- Bolt catalogue `data/bolt_catalogue.csv` (data-sheet loads, few prices) for the coming Support tab.
- Tools > Persistence: new 'Export facets (DXF + CSV)' option writes one DXF mesh per persistence plane and persistence_facets.csv (dip, dip direction, area, roughness, lengths).
- Design note `dev/DESIGN_U8.md` (friction from roughness review).
- Rock block search about 10-15x faster (same blocks).
- All GUI languages now include the facet export (DXF + CSV) texts; new locale consistency test.
- Rock block geometry (`rock_blocks.py`) and limit-equilibrium solver (`limit_equilibrium.py`), not yet in the GUI.
- Rock blocks: find kinematically unstable blocks from DSE planes (pipeline and CloudCompare adapter; GUI tab to come).
- Rock-block stability: water pressure on joints (Hoek-Bray planar/wedge, hydrostatic, constant), checked against RocPlane Kliche and Priest examples.
- New dependencies: ezdxf, trimesh, manifold3d.
- Rock block search: much faster on densely jointed slopes; each search window has a time budget (120 s) and is split, logged and listed when it runs over.
- Stability (E5): rock unit weight default 27 kN/m³; status 'marginal' between FS 1 and the target (default 1.5); Barton-Bandis joint strength per set (falls back to Mohr-Coulomb when an input is missing); single-block and Goodman-Bray multi-block toppling factors of safety; smallest bolt force to reach the target FS.
- Block search: planes of a set closer than the minimum block thickness (default 0.01 m) are merged before the search (infinite persistence); the smallest windows get one retry with a plane cap of 120; the time budget per window can be any value or none.
- Limit equilibrium: required support force now handles Barton-Bandis joints and toppling blocks; Goodman-Bray toppling takes a separate side friction and a toppling toe block.
- Fixed: Rockfall: blocks no longer pass through the ground in steep gullies; they slide along the gully bottom.
- Fixed: the required support force of a block lifting off its joints was reported as 0.
- Stability (limit equilibrium): factor of safety, status and required force per rock block from the Kinematics run, with seismic and water loads; CSV and DXF export (layer per status) and FS / force scalar fields.
- Fixed: Rockfall window no longer fails to open when a kept user source has the id of a new Kinematics block.
- Fixed: Rockfall results stay in the table and CSV export if writing to CloudCompare fails.
- Fixed: stereogram no longer fails on blocks without a joint face; a block with unknown volume is no longer silently removed by the minimum-volume filter.
- Fixed: a block with missing strength input (NaN FS) was classed as stable; it is now 'unknown'.
- Goodman-Bray toppling warns when the FS falls outside the method's valid range (friction ≥ 45°).
- Rock blocks (mesh ground): a window whose ground mesh leaves blocks open is retried with more mesh points (up to 8x) before the open blocks are closed with a local plane.
- Kinematics: very small blocks no longer get the 'ambiguous' mechanism from a rounding margin.
- Facet and persistence CSV: noise-corrected peak-to-valley, Barton amplitude/length JRC and Tse & Cruden Z2 JRC along dip.
- Block water: the tension-crack face is found automatically; a crack face given by the user wins.
- Tools > Kinematics: find rock blocks cut by the joint planes and the ground, with failure mechanism, factor of safety and status; per-set friction / cohesion, ignore toggle and tension-crack choice in the results table.
- Rockfall (in progress): lumped-mass flight and bounce core (Pfeiffer & Bowen 1989 in 3D, or constant Rn/Rt), checked against RocFall3 Verification 2.
- Key block theory (set level): joint pyramids, removability (Shi's theorem), sliding mode and key block class for given joint sets and slope faces (no GUI yet).

### Fixed

- Bolt price file saved by Excel (UTF-8 BOM, ';' separator, decimal comma) is read correctly and no longer damaged by Set price.
- Rockfall source list shows E5 for blocks the Stability check found unstable.
- Kinematics table: a block whose analysis failed now shows 'unknown' instead of 'stable'.
- Kinematics window: opening it on another cloud no longer shows the previous cloud's blocks.
- Limit equilibrium on fused (non-convex) blocks; removability no longer reports 'stable' when the solver fails; worst seismic direction search with a vertical coefficient.
- Facet export: a cluster whose points lie on one line no longer stops the whole export; it is skipped and logged.
- Tools > Export Facets label now follows a language change.
- Detect CloudCompare `pycc` point-cloud colour APIs at runtime. Facets with a
  uniform colour now work with runtimes exposing only `setColor`, while
  multicolour point copies report when the installed Python Runtime lacks
  per-point colour support.
- Keep DSEPy bound to its active cloud when CloudCompare selection changes;
  changing clouds requires Refresh, clears the previous session results and
  reports the new active cloud.
- Activate Step 1 automatically when a point cloud is loaded or explicitly
  refreshed into DSEPy.

### Changed

- Stability (limit equilibrium) is a section of the Kinematics window, no longer its own Tools entry.
- Facet export (Tools menu, now next to Persistence, and the Persistence window) writes ONE DXF with one layer per facet through ezdxf (XDATA once per facet); the CSV gets `layer` and `status` columns.
- Facets with NaN values or a failed DSEPy shape are skipped, logged and listed; no convex-hull fallback.
- Default export folder = the cloud file's folder.
- Persistence facet export offers both mesh modes, uses the best-fit dip of all merged points; a failure no longer stops the report.
- Kinematics: multi-scale block search; open blocks at the mesh edge closed in a second pass; wedges checked for toppling; default unit weight 27 kN/m³, toppling lateral limit 10°.
- The default DBSCAN k-th neighbour changed from 4 to 5. The remaining
  requested defaults are k-sigma 2.0, minPts 4, minimum cluster size 100 and
  coplanarity merge factor 1.5.

## [1.0.3] - 2026-11-09

### Added

- Technical report generator (Tools → Technical Report...): produces a self-contained HTML and/or Markdown report (English or Spanish) with project metadata, colour optimisation, principal poles, assignment, clustering, spacing and persistence results, parameters, equations and figures (`report_generator.py`).
- Spectral Clustering tool (Tools menu) implementing Jimenez-Rodriguez & Sitar (2006), with original/rotated analysis space, automatic K selection (eigengap or silhouette), optional legend and centroid orientations reported in the original space.
- Tooltips for the Tools menu entries.
- Technical report: A4-oriented layout (figures scaled to the text width, equations at a readable size), a "where:" legend defining every variable after each equation, and a new menu icon (`icons/technical_report.png`).
- Technical report metadata (client, location, author, version, observations, output folder and format) is remembered in the local settings between sessions.
- Normal Colour Optimisation: live dip histogram (original vs. current rotation) updated at each generation, shown above the status text.
- Automatic persistence in the point-cloud metadata (`DSE_State`): the colour rotation and the principal poles are saved after each step and restored automatically when the cloud is selected, if the point count is unchanged. Only kept when the cloud is saved as `.bin` or in a project. Spacing, persistence and Step 3 results are not stored. A restored cloud counts as having completed Step 1: the technical report recomputes the Step 1 density and stereonets on demand from the restored poles, and if the poles were already classified (the Discontinuity Set field is in the cloud and no pole was edited afterwards) Step 2 is also considered done, its report section is rebuilt and Step 3 is enabled.
- About window shows "Discontinuity Set Extractor (DSE)" and its version.
- Technical report: the units of all distances are stated as those of the point cloud, and a final "Disclaimer and responsibility" section states the software is provided without warranty and the user is responsible for the results. The same disclaimer is shown in the About window.
- Technical report: the fitted-planes figure now reproduces the "Plot stereonet" figure of the Fisher tab: cluster normals per set (not assumed parallel), mean pole, circle of maximum deviation and 95 % confidence circle of the mean pole.
- Technical report: the identification section now describes the analysed point cloud: number of points and axis-aligned bounding box (minimum, maximum, centre and dimensions).
- Technical report: new "Mean block size (Palmström)" section after the normal spacing analysis. All combinations of three sets are evaluated (J1-J2-J3, J1-J2-J4, J1-J3-J4, J2-J3-J4… for four or more sets) and each combination is listed explicitly; each gets V_b = s1·s2·s3 / (sin γ12 · sin γ13 · sin γ23) and d_b = V_b^(1/3) for three scenarios documented in the text: pessimistic (μ + 1.645σ, upper tail), average (μ) and conservative (max(μ − σ, minimum spacing), lower tail). Skipped when fewer than three sets have spacing results.

### Fixed

- The "Show density" button is enabled for a cloud restored with saved principal poles; the pole density (original and rotated) is computed on first use from the restored poles and parameters, so the density stereonet with the families can be drawn without repeating the automatic analysis.
- Technical report: the original-poles coloured stereonet now uses the Riquelme stereonet with labels and colours computed from its own original projection (previously the rotated colours were used).
- Normal spacing failed with "module 'numpy' has no attribute 'trapezoid'" on NumPy < 2.0; a compatible `trapz` fallback is used.
- The Spectral Clustering and Plot Poles figures no longer block the interface, so the pole density figure opens while they are open.

### Changed

- Tools menu order: Normal Colour Optimisation, Spectral Clustering, Normal Spacing, Persistence.
- Compact main window: smaller minimum heights for tables, pole-editing buttons moved next to the manual entry fields, shorter execution log and a vertically scrollable workflow panel for small screens.

## [1.0.2] - 2026-10-05

### Fixed

- Detect point-cloud normal access according to the capabilities exposed by the active CloudCompare Python runtime.
- Support stable `pycc` builds by reading normals from the `Nx`, `Ny`, and `Nz` scalar fields exported by CloudCompare.
- Show a one-time compatibility notice when the selected cloud has normals that the active runtime cannot read directly.
- Reduce the Refresh control size and increase the visible execution log height.
- Update the installation guide to use the current `main_gui.py` launcher.

## [1.0.0] - 2026-09-13

### Added

- First public release of DSEPy.
- Principal pole extraction and review workflow.
- Spherical/steronet density analysis of discontinuity poles.
- 3D point-cloud colour coding based on pole orientations.
- Original and rotated pole spaces for orientation-based colour mapping.
- Normal Colour Optimisation using differential-evolution-based rotation optimisation.
- Discontinuity-set (DS) classification.
- Spatial clustering of discontinuities using DBSCAN-based analysis.
- Fisher directional-statistics analysis of cluster normals.
- Planar cluster/facet generation with multiple facet shapes.
- Normal spacing and persistence analysis tools.
- Stereonet plotting and density visualisation.
- CloudCompare scalar-field export and family/cluster cloud generation.
- Multilingual graphical user interface and translated tooltips/log messages.
- Persistent execution logging for post-run verification and troubleshooting.

### Notes

- DSEPy 1.0.0 is distributed as Python source code for use with CloudCompare's Python/`pycc` environment.
- This release does not package CloudCompare itself or redistribute third-party Python dependencies.
