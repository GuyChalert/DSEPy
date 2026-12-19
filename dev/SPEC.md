# DSEPy-plus: specification of the added features

Written 2026-12-17 from the user's request. **This file is the contract.** The user's own words are
in §1, word for word. §2 onward breaks them into work packages E0-E7 with the
open questions. An item marked **U-question** waits for the user's answer. Until they answer, the
supervisor may build the parts that do not depend on it, with a choice marked "own choice (to confirm)".

## 0. Ground rules from the user

- Work in the fork `GuyChalert/DSEPy` (created from Adrián Riquelme's DSEPy; git `upstream` points to the user's own GitHub, see §5),
  branch `dsepy-plus`. **No pull request until the user says so.**
- Test against the **latest stable CloudCompare with Python support**: CloudCompare 2.14.0
  "Zaporijia" (2026-12-13). Its Windows installer includes the optional Python plugin.
- Work like the HammerTales repo: one supervisor (`claude -p`) runs subagents in slices
  (chain folder `%LOCALAPPDATA%\claude-dsepy-chain`, see `CLAUDE.md`).
- Store these specifications in a dedicated md file (this file).

## 1. The user's request (verbatim, 2026-12-17)

> Additional functionalities:
>
> - export 1 meshed cloud for each facet as DXF. Each meshed cloud is given the dip and dip direction of its associated planar best fit calculated by DSEPy, the set name and the facet name. Each also gets area, roughness, biggest length, biggest length along strike, biggest length along dip. Also exported with a companion CSV file with the same information.
>
> - same process but for facets from the persistence analysis.
>
> - implement the identification of kinematics unstable rock volumes as an optional next step after facet generation; considered failure mechanisms are planar failure, wedge failure (including those with more than 2 facets), toppling with or without tilting; local ground surface is computed for each individual volume and is taken into account on the kinematic analysis; facets can be considered infinite in persistence in which case the procedure to merge discontinuités used in spacing step of DSEPy is used; facets' actual persistence as calculated in the other option of spacing analysis of DSEPy; friction angle along facets can be a single value for all facets of be defined as a function of their roughness; no cohesion is considered by default but user can override this by attributing a non zero cohesion value by set and/or by facet (several facets can be selected in 3d view and/or in table and their friction angle and/or cohesion can be set manually by user with a right click menu item); a dedicated stereogram window is used to represent the kinematic analysis: poles of kinematically unstable volumes are highlighted with different colors depending on their failure mechanisms, stable poles are represented in grey; volumes in CloudCompare 3d window are painted in the same way; this workflow has a dedicated tab in DSEPy window which shows any needed parameter and a table of the computed volumes; this table shows the volumes' id, from which facet sets they originate, their volume, their failure mechanism(s) if unstable; user can decide to ignore some unstable or Stevie volumes, in which case they are ignored in the next steps of the analysis; the following plots can be drawn in a dedicated plot window and filtered on any combination of their fields: frequency and cumulative frequency of their volume.
>
> - implement key block theory in the same spirit as previous additional feature.
>
> - additional step: mechanical stability of each identified kinematically unstable volume is further checked with Newtonian mechanics (refer to corresponding Rocscience softwares for details); extra loaded beside gravity can be considered as an option: hydrostatic loading through water infiltration by the discontinuities, pseudo static seismic loading; necessary force to counteract the net slipping force is calculated for each volume which is assessed as mechanically unstable under the specific loading conditions and can be exported as a SF for visualization in 2d view; export of DXF and CSV files of these volumes of also implemented (all volumes as default but user can choose to export only stable and/or unstable volumes).
>
> - implement a rock fall trajectommetry analysis tab on the same model as RocPro3d software but where topography is a mesh rather than a DEM ; meshed ground surface is first computed from point cloud: small irregularities like low vegetation or rubles shall be smoothed because if not done these irregularities could generate unrealistic rebounds; it is applied only on kinematically and/or mechanically unstable volumes by default but user can select a specific stable volumes or group of volumes to apply the analysis.
>
> - implement a bolt support tab which will design support need for each kinematically and/or mechanically unstable volumes; scrap the web to find design characteristics and prices for bolts; best drilling angle, bolt type, spacing and locations are calculated to achieve least cost and/or a specific bolt diameter and/or type.

## 2. Common rules for every package

- **Where the code goes.** Upstream is still active, so the fork must stay easy to rebase. Keep
  edits to the existing files (`main_gui.py`, `stereonet.py`, ...) **small and additive**:
  register a new tab or menu entry and call into new modules. New logic goes in new flat modules
  (upstream layout): `facet_export.py`, `rock_blocks.py`, `kinematics.py`, `keyblock.py`,
  `limit_equilibrium.py`, `rockfall.py`, `bolting.py`; GUI tabs in `gui_<feature>.py` mixins
  (same pattern as `gui_config.py` / `gui_state.py`).
- **Pure numerics stay free of `pycc` and tkinter**, so `pytest` can test them outside
  CloudCompare. Only thin adapters touch `pycc` (pattern of `cc_compat.py`).
- **GUI**: tkinter / ttk inside the CloudCompare Python Runtime, like the rest of DSEPy. Every new
  string goes through `i18n` with an `en.json` key. Other locales fall back to English
  (**U1 answered 2026-12-17**: translate every new string into all 25 other locales, machine translation, at each GUI slice).
- **Units**: metres, degrees, kN, kPa, kN/m³; dip / dip direction in degrees (0-90 / 0-360).
- **Every number is cited.** Equations and default values carry their source (book, page) in
  the docstring and in `dev/SESSIONS.md`. A port of a published method is checked against a
  worked example from that source (tolerance stated in the test).
- **Clean room for commercial software.** The Rocscience programs (RocPlane, Swedge, RocTopple,
  Unwedge, RocFall3) and RocPro3D are references **only through their public theory manuals and
  the papers they cite**. Never decompile, copy or reproduce their UI or code.
- **New dependencies** must install into CloudCompare's bundled Python (`python.exe -m pip
  install --user`) and be GPL-3 compatible; list them in `requirements.txt` (optional ones
  commented, like `colorcet`). Candidates: `ezdxf` (MIT, DXF writing), `trimesh` (MIT) and/or
  `manifold3d` (Apache-2.0) for mesh booleans and volumes. **U2 answered 2026-12-17**: ADD ezdxf, trimesh and manifold3d to CloudCompare's Python and `requirements.txt`; replace own geometry / ray / DXF code by them where more robust or faster, keeping the function names; equality tests old vs new before switching. **s64: equality + timing done (tests/test_u2_equality.py); no switch, own code faster for every drop-in; trimesh/manifold3d not imported by the plugin (U161).** **Status (s28): U2 deps installed (ezdxf 1.4.5, trimesh 5.2.5, manifold3d 4.0.0; MIT / MIT / Apache-2.0); trimesh/manifold3d not yet used.**
- **Licence**: the repo is GPL-3; new files follow the upstream header style (docstring, no
  proprietary header).

## 3. Work packages

### E0. Test bench (first)

0. **Answers 2026-12-17 ~07:40:** U14 yes, `--user --break-system-packages`; U15 agents may switch OLED Care / screensaver off for a walk and must switch it back right after, recording the exact setting in FINDINGS; U19 the user downloads Mittagong by hand into `data\mittagong\`: check it before each E3/E4 real-data slice; U26 RAM floor for tiny smoke / walk clouds: >= 2 GB available AND >= 6 GB headroom.
1. Install CloudCompare 2.14.0 with the Python plugin, and pip-install `requirements.txt` into its
   Python. Record the bundled Python version and the `pycc` API it exposes (normals, colours,
   `ccMesh`, scalar fields) in `dev/FINDINGS.md`. **DONE (s2): deps installed, facts in FINDINGS §3.**
2. Headless smoke run: start CloudCompare from the command line with a script
   (`CloudCompare.exe -SILENT -O cloud.bin -PYTHON_SCRIPT script.py`; check the exact flag in the
   2.14 plugin docs) that loads a cloud, runs the new step and saves the outputs. Build one smoke
   script per package. **DONE (s2): smoke_load template passes, `tests/smoke`.**
3. Test data: synthetic clouds with known answers (a planar slope cut by 2-3 known sets, a
   wedge, a toppling column, a key block), generated by `tests/synthetic.py`. **U3 answered (§5)**: search the web for open outcrop clouds; was:
   can the user give one or two real outcrop clouds (with normals) for end-to-end walks?
   **DONE (s3): `tests/synthetic.py` synthetic clouds. U3: Ouray downloaded, Mittagong pending (U19); FINDINGS §4.**
   **Answers 2026-12-17 (later):** U17/U18: check the original rockbench.org terms for the Ouray data before using it further, record the result in FINDINGS, drop it if forbidden. U19: Mittagong is dropped. Real-data clouds now: Perozzo et al. 2024, DOI 10.5281/zenodo.12684022, CC BY 4.0 (Finale Ligure railway tunnel portal slope, UAV photogrammetry; manual planes = reference answers after checking that the xlsx holds dip / dip direction and that the model is north-oriented per the processing report) and Han 2025, DOI 10.5281/zenodo.16934958, CC BY 4.0 (no reference orientations: pipeline runs only). Files are on Google Drive `G:\Mon Drive\Code\DSEPy\` (read-only: copy into `%LOCALAPPDATA%\claude-dsepy-chain\data\perozzo2024\` / `data\han2025\` first, never write to G:); Slope_4_1 is 739 MB: subsample before CloudCompare runs. **Real data copied s40** (FINDINGS §25); Ouray CC-BY 4.0 via Zenodo (U102).
4. Agent walks: drive the DSEPy window inside CloudCompare with screenshots (Windows UI
   automation, `pywinauto` or `pyautogui` in the dev `.venv` only, never shipped). Steps that need a
   human go into the consolidated walk `W-release` in `dev/DEVICE_TESTS.md`.
   **Helper DONE (s2, `tests/walks/cc_walk.py`); baseline walk pending (U15).**

### E1. Facet export (cluster facets) — DXF + CSV

**Status: numerics DONE (s5: facet_export.py, tests); walk left. GUI hook done (s9: gui_facet_export.py, Tools menu). Walk written, not run yet (U15, U26). Real CloudCompare smoke ok (s7). Trimming uses 3 × median Delaunay edge, not mean point spacing (U20).** User answers U5, U21, U27-U29, U32-U36, U56 implemented (s28); U6/U23 roughness columns DONE (s35).

- Input: the facets made by `create_cluster_facets` (`main_gui.py`) and their fitted planes
  (`self.cluster_planes_results`, `stereonet.compute_cluster_planes`).
- For each facet: a triangulated mesh of **its own points** (the "meshed cloud"). Method: 2.5D
  Delaunay in the best-fit plane coordinates, longest edges trimmed (alpha-like threshold
  = k × mean point spacing, default k to be sourced). **U4 answered (§5): both, user's choice.** Was: mesh the points
  (true surface) or export the planar convex/concave facet DSEPy already builds? Default: mesh the points.
- One DXF file per facet (`<set>_<facet>.dxf`, 3DFACE entities, layer = set name). The dip / dip
  direction, set name, facet name and the metrics go in DXF XDATA (app name `DSEPY`) **and** in
  the companion CSV. One CSV per export run (one row per facet). **U-question U5**: one DXF per
  facet (as written) or one DXF with one layer/block per facet?
- Metrics per facet:
  - `dip`, `dip_dir` of the best-fit plane (DSEPy values, not recomputed);
  - `area` = sum of triangle areas of the mesh (m²);
  - `roughness`: own choice (to confirm, **U-question U6**) = standard deviation of the point
    distances to the best-fit plane (m), also the max peak-to-valley; JRC from these only if
    the user picks a method (Tse & Cruden 1979 Z2 needs a profile direction);
  - `L_max` = largest distance between two points of the facet (max Feret length, from the
    convex hull);
  - `L_strike`, `L_dip` = extents of the facet points projected on the strike and dip
    directions of its plane.
- CSV columns: `set, facet, n_points, dip, dip_dir, area_m2, roughness_std_m, roughness_p2v_m,
  L_max_m, L_strike_m, L_dip_m, cx, cy, cz, file`.
- Tests: synthetic rectangle facet with known size and tilt gives the exact area / lengths
  (tolerance 1e-6 relative); the DXF reopens with `ezdxf` and holds the XDATA.

**Updated by the user answers 2026-12-17 ~07:40 (see Answers) for E1:** U5 one DXF with one layer per facet (replaces "one DXF per facet"); U21 XDATA once per facet; U27 default folder = the cloud file's folder; U28 menu entry next to Persistence; U29 planar mode uses the Settings facet shape; U32/U34 skip the facet and log it (also listed as skipped in CSV/log), no fallback; U6/U23 roughness columns: std, noise-corrected peak-to-valley, Barton A/L JRC, and a second JRC column from 2D profiles along dip (Tse & Cruden Z2).

### E2. Facet export for the persistence analysis

- **DONE (s13):** checkbox in the persistence window; walk written, not run. User answers U35, U36, U56 implemented (s28); U6/U23 roughness columns DONE (s35, same columns via export_facets).
- **Answers 2026-12-17 ~07:40:** U35 both modes like E1 (points mesh + planar); U36 facet dip = best fit over all merged points; U56 export failure in Persistence: log and carry on; one DXF with one layer per plane (U5).
- Same output as E1, applied to the facets of the persistence analysis (`open_persistence_tool`).
  Before coding, the agent writes in `dev/FINDINGS.md` what a "persistence facet" is in the
  current code (which points, which plane) and checks it with the user if unclear.

### E3. Kinematically unstable rock volumes (new tab "Kinematics")

- Design done: `dev/DESIGN_E3.md` (s14), slices E3a-E3g; U38-U41. E3d (s22), E3e (s25) done. E3f GUI DONE s45 (Tools > Kinematics window; walk pending low RAM). User answers U38, U40/U43/U66, U44/U63, U49, U53, U54/U57 implemented (s29); Ouray multi-scale run: s31 speed fix (bounding-box prefilter, shared sub-windows once, 120 s window budget); slow test on a 10 m crop runs (30 min) but failed on 1 'ambiguous' block. U62 mesh retry DONE s34; ambiguous-block tolerance fix s34. U76 pre-merge + floor cap retry DONE s37 (merges 0 on Ouray, U92); U73 budget any value / None DONE s37.
- E3a, E3b, E3c done (s16, s17, s19): rock_blocks.py geometry, subdivision, finite facets, mesh ground.
Optional step after facet generation.

1. **Discontinuity model**, user's choice:
   - *infinite persistence*: planes merged with the same procedure as the spacing step
     (`merge_coplanar_clusters` / the spacing tool's merge);
   - *actual persistence*: the facets' real extents as computed by the other option of the
     spacing analysis.
2. **Block (volume) identification**: closed rock volumes bounded by discontinuities and the
   **local ground surface**. The ground surface is computed per volume (local mesh of the cloud
   around it, and its mean plane = local slope face for the daylight tests). Method to be
   designed and sourced in a first design slice (convex blocks: half-space intersection; finite
   facets: polygon clipping; volume by the divergence theorem). A design note goes to
   `dev/DESIGN_E3.md` before coding.
3. **Failure mechanisms** (Markland-type tests with the local slope face, then the block
   geometry): planar sliding; wedge sliding including wedges with more than 2 faces (sliding on
   one or two planes of a polyhedral block, as in block theory's mode analysis); toppling
   "with or without tilting". **U7 answered in §5** (tipping about the base edge, sliding + tipping). Was: what "tilting" means here (direct vs flexural
   toppling? the block base tilted out of the slope = oblique toppling? sliding-toppling?).
   Sources: Hoek & Bray (1981), Wyllie & Mah (2004), Goodman & Bray (1976), Goodman (1989).
4. **Strength**: friction angle φ = one value for all facets, or a function of roughness
   (Review done: dev/DESIGN_U8.md (s6); decisions open as U23-U25.) (**U8 answered in §5: literature + software review first, else own fit**; was: which law, e.g. Barton-Bandis φ = φr + JRC·log10(JCS/σn) with JRC from E1
   roughness, which needs JCS and σn). Cohesion 0 by default; user overrides by set and/or
   by facet. Several facets can be picked in the 3D view and/or the table, then a right-click
   menu item sets φ and/or c for all of them.
5. **Stereogram window** (reuse `stereonet.py`): poles of the facets of unstable volumes colour-coded
   by mechanism; stable poles grey; the slope face and friction cone drawn. Volumes in the
   CloudCompare 3D view painted with the same colours.
6. **Tab content**: all parameters; a table of volumes: `id, sets of origin, volume (m³),
   mechanism(s) if unstable`; a per-row "ignore" toggle (unstable **or stable** volumes; the request's
   "Stevie" is read as "stable", own choice to confirm). Ignored volumes are left out of all
   later steps (E5-E7).
7. **Plot window**: frequency and cumulative frequency of volume, with a filter on any
   combination of the table fields (set, mechanism, ignored, volume range).
8. Tests: synthetic slope with one known planar block, one known 2-plane wedge, one 3-plane wedge,
   one toppling column → right mechanism and volume (≤ 1 % error).

**Updated by the user answers 2026-12-17 ~07:40 (see Answers) for E3:** U38 lateral limit 20 deg planar, 10 deg toppling (phi 30, c 0); U40/U43 multi-scale windows (small to bigger, split not skip); U49 open blocks get a second pass; U53 toppling also checked for wedges (two-face blocks) from statics, with a hand-checked example in DESIGN_E3.md / DESIGN_E5.md.

### E4. Key block theory (same spirit as E3, own tab)

- Goodman & Shi (1985): joint pyramids, finiteness and removability (Shi's theorem), stereographic
  JP analysis with the free face(s) given by the local ground surface, mode analysis (lifting, single-
  face and double-face sliding), key block vs potential key block vs stable.
- Same table, ignore toggle, stereogram colours, 3D painting and plot window as E3 (shared code).
- **U-question U9**: run E4 on the same blocks as E3 (blocks from the facets), or on the joint sets
  only (classic block theory with infinite planes, one JP per set combination), or both?
- Tests: worked examples from Goodman & Shi (1985).
- E4a set-level JP analysis DONE s49 (numbers only; dev/DESIGN_E4.md). E4b key-block check of E3's real blocks DONE s51 E4b real blocks DONE s51; E4c GUI (tables in the Kinematics window) DONE s54; stereogram / 3D painting / plots with E3g. E3g stereogram + volume plot DONE s61; E3g 3D painting DONE s63 (E3g complete; walk pending). U82, U92, U130/U105 DONE s60; U82/U92 GUI fields DONE s63; U107, U108, U110, U112 DONE s61.

**Updated by the user answers 2026-12-17 ~07:40 (see Answers) for E4:** U9 = BOTH: classic set-level joint-pyramid analysis (Goodman & Shi) and a key-block check of E3's real blocks.

### E5. Mechanical stability (limit equilibrium)

- Design done: dev/DESIGN_E5.md (s18); E5a solver core done (s20). E5b (s26) done. E5c (s32) done: γ 27, target 1.5 + marginal, Barton-Bandis + fallback + caps, toppling by moments, Goodman-Bray multi-block (U46), required force closed form, U51 bolt term, U50 helper. Water: crack face auto + override (U64/U65) DONE s35. E5d numerics DONE (s38). E5d pipeline + GUI DONE s67 (CSV, DXF, scalar fields; window moved into Kinematics per U47 in s69; U165/U166 open). U47 Stability section inside Kinematics DONE s69 (U167-U169 open; U170 unused).
- For every kinematically unstable, non-ignored volume from E3/E4: factor of safety by vector
  limit equilibrium (Newtonian statics on the rigid block), as in the theory manuals of
  RocPlane (planar), Swedge (wedge, Hoek & Bray vector method), RocTopple (Goodman-Bray toppling),
  Unwedge (polyhedral blocks).
- Loads: weight (unit weight γ, default 27 kN/m³, U44); optional water pressure in the
  discontinuities (hydrostatic, fill level as a user ratio, distribution per the source method);
  optional pseudo-static seismic coefficient (horizontal, and vertical if given; direction = most
  unfavourable or user-set). Cohesion and φ from E3.
- Output per volume: FS, stable / unstable, and for unstable ones the **force needed to bring FS to
  the target** (target FS user-set, default 1.0 = just counteract the net sliding force;
  **U-question U10**: FS target default 1.0 or 1.5?), with its best direction.
- Export: scalar fields on the cloud (FS, required force) for the 2D view; DXF of the volumes
  (closed meshes, 3DFACE, layer per status) + CSV (`id, sets, volume, weight, mechanism, FS,
  required_force_kN, force_trend, force_plunge`). Default all volumes; user can pick only stable and/or
  only unstable.
- Tests: worked examples from Hoek & Bray (1981) (planar and wedge, with water) and the
  Rocscience verification manuals' public examples.

**Updated by the user answers 2026-12-17 ~07:40 (see Answers) for E5:** U10/U45 target FS 1.5 (user-editable), 'marginal' for 1.0 <= FS < target; U44 unit weight default 27 kN/m3 (not 26), user-editable in E5, E6, E7; U46 Goodman-Bray multi-block toppling included now; U24/U25 missing Barton-Bandis input -> Mohr-Coulomb fallback + log (table marks fallback sets), caps JCS/sigma_n <= 100 and total phi <= 70 deg; U47 Stability section inside the Kinematics tab, one DXF with layers E5_STABLE / E5_MARGINAL / E5_UNSTABLE.

**Answers 2026-12-17 (later) for E5:** U50 wedge height = height of the corner above the toe, in the benchmark helpers only; U51 bolt term in the 2D planar helper (E5c) with RocPlane's bolt plunge angle.

### E6. Rockfall trajectories (new tab "Rockfall")

- **Answers 2026-12-17 (later):** U11/U58-U61 accepted: lumped mass + Pfeiffer & Bowen 3D with rotation (constant Rn/Rt option), rigid body later; no ground filter by default (CSF option), smoothing voxel max(0.5 m, block radius); defaults (v_slide 0.5, v_stop 0.1 m/s, caps, 100 runs per source, φ 30, roughness 0, scatter ±3σ) all editable in the tab and saved with the results; no drag, 1 m grid, start from rest at the nearest ground point, mass = γ 27 kN/m³ × volume.

- **1i ground zones DONE s91** (dev/DESIGN_1i.md): Rockyfor3D / RocFall class tables, zones from polylines or a field, rapid rule, Rockyfor3D rebound law (U214-U219 to confirm).
- Design done: dev/DESIGN_E6.md (s24). E6a numerics core DONE s46 (RocFall3 Verification 2 Table 2-5 to every printed digit). E6b DONE s52 (sliding, stop, scatter, simulate, cell_stats, sources, CSV; 1000 runs / 250 k triangles 14.7 s; 1 M timing not run, low RAM). E6c ground + pycc adapter DONE s55 (smoke in CloudCompare pending, low RAM). E6d GUI window DONE s58 (Tools > Rockfall; walk written, not run: low RAM). Review s57: steep-gully edge-exit fix (U141). Answers line: U139 -> U145 own choice: numeric ids, user sources = max id + 1. Speed target now 1000 runs / 250 k triangles < 60 s (met, 14.7 s; U130).
- Model "on the same model as RocPro3D" (3D trajectories, rigid-body or lumped-mass with
  restitution) but the terrain is a **mesh**. **U-question U11**: lumped-mass (faster) or rigid-body
  (block shape and rotation matter) as the first model? Default: lumped-mass first, rigid-body as a
  later slice. Sources: Guzzetti et al. (2002) STONE; Dorren (2003); Volkwein et al. (2011);
  the RocFall3 theory manual (public); RocPro3D's published papers only.
- Ground mesh from the cloud: ground filter (CSF-like, the CloudCompare qCSF plugin if callable from
  Python), then meshing and smoothing so low vegetation and rubble do not make false bounces
  (smoothing scale user-set; default to be sourced). Material zones on the mesh with restitution
  coefficients (Rn, Rt) and roughness (user table).
- Sources of blocks: by default the kinematically and/or mechanically unstable volumes (not
  ignored); user can add chosen stable volumes or groups.
- Outputs: trajectories as polylines in CloudCompare, stop points, and per-cell statistics on the
  ground mesh as scalar fields (passage count, max kinetic energy, max bounce height); CSV per block.
- Tests: a ball on a tilted plane with known restitution matches the analytical bounce; energy
  never grows.

### E7. Bolt support design (new tab "Support")

- For each unstable volume (kinematic and/or mechanical, not ignored): number, length, angle, type and
  pattern of bolts that reach the target FS, by the E5 equations with bolt forces added.
  - Best drilling angle: the optimum bolt inclination from the limit equilibrium (Hoek & Bray: the
    tension angle that minimises the needed force), checked against drilling limits.
  - Bolt length: through the block plus a bond length in stable rock (bond strength by rock type, user
    table).
  - Locations: spread on the block's free face, spacing within user min / max; shown as polylines.
  - Goal: least cost, and/or a fixed diameter and/or type.
- **Bolt catalogue**: a user-editable CSV (`type, maker, diameter_mm, yield_kN, ultimate_kN,
  unit_price_per_m, currency, source_url, date`). "Scrape the web": an optional helper that fills it
  from public data sheets, saving source URL and date for each row. **U12 answered (§5): yes, try real prices, EUR 2026.** Was: makers' prices
  are rarely public. OK to ship a catalogue with data-sheet values and leave prices for the user to fill
  (or quote from public price lists that the helper finds)? Which country and currency?
- Output: per-volume table (bolts, total length, cost), CSV + DXF of bolt lines.
- Catalogue research done (s10): data/bolt_catalogue.csv, dev/DESIGN_E7_catalogue.md; U30, U31.
- E7a numerics DONE s70 (bolt_catalogue.py, bolt_design.py, dev/DESIGN_E7.md; U171-U174 open).
- E7b GUI + exports DONE s72 (Tools > Support window, U175; gui_support.py, support_export.py; walk walk_e7b_support written, not run, low RAM). E7 complete except walks.
- **Answers 2026-12-17 (later), U30/U31:** ship the loads and indicative EUR 2026 prices where found (flagged as indicative, with source and date), a helper that drafts a quote request per maker, AND price entry / override by the user in the Support tab, saved to a user catalogue file that survives updates. Design load = safety factor × yield; the newer data sheet wins.

### E8. Simplify and speed up all workflows (last package, user ~15:40)

- After E7: try to SIMPLIFY and SPEED UP ALL the workflows of the plugin (upstream Steps 1-3 and every new package). Profile each workflow on Ouray / Perozzo / Han, list the slow steps and the clumsy UI paths (clicks, repeated dialogs, re-computation), fix them with before/after numbers and equality tests (results must not change unless the user agrees). Proposals that touch upstream logic go to the user first.

## 4. Order of work

E0 → E1 → E2 → E3 (design slice, then geometry, kinematics, GUI) → E5 → E4 → E6 → E7 → E8 (last).
E5 comes before E4 because E4 reuses E3's blocks and E5's statics for its mode check (own choice
to confirm). Each package: design note → numerics + tests → GUI tab → smoke run in
CloudCompare → agent walk → docs.

## 5. Open questions (answer in an interactive session; they also go to the chain's `questions.md`)

### Answers (user 2026-12-19, s92: 1h geological zones, dev/DESIGN_1h.md)
- **Face strength**: every face of a block uses the block's zone (one zone per block).
- **Drawing**: pycc cannot start CloudCompare's Trace polyline tool (user asked) -> 'Use selected polyline' in DSEPy's Zones dialog renames the selected closed polyline 'zone: <name>'.
- **Rockfall**: a zone sets the source block density (its unit weight) and the ground class of the ground inside it that no 1i zone covers.
- **U190 contacts as joints + per-zone joint sets**: later slice 1h-c with a design addendum.
- Own choices s92: **U220** zone table stored as JSON in the cloud's metadata (key DSE_zones, saved with the .bin project): kept (user did not object). **U221** answered: zones also take Barton-Bandis inputs (phi_r, JRC, JCS) per zone and per set-in-zone (built s92: key by key set-in-zone > zone; with all three a face uses Barton-Bandis; any zone strength still outranks the set's Barton-Bandis).
- **Next package after 1h-a/b**: 1p Compass joints. **1p source**: the open project's DB tree only (no CSV step); first a pycc probe on a real Compass project (tests/smoke/probe_compass.py; research dev/research_s82/P_compass.md: pycc may see Compass planes / traces as plain ccHObject while Compass is loaded, and cannot convert its float metadata Dip / Cx / RMS). **Plane outside every set cone**: 'unassigned', the user assigns it to a set / new set / leaves it out; out of block search until assigned.

### Answers (user 2026-12-19, s91b: 1i own choices, 1h)
- **U214**: keep the Rockyfor3D energy rule (eq. 5.18, Noël 2022 deviation angle) but make it OPTIONAL (tick box, on by default); the user puts Noël et al. 2023 (Landslides 20:1561-1582) in the Drive library to check the fit.
- **U215, U216, U217, U218, U219** confirmed as built (DESIGN_1i).
- **1h**: a rock block belongs to the zone of its centroid (one zone per block, same mesh-plane polygon test as 1i).

### Answers (user 2026-12-19, s91: 1i rockfall ground zones, dev/DESIGN_1i.md)
- **Rebound law with the Rockyfor3D table**: keep all three, user's choice per run: (1) the full Rockyfor3D rebound (manual eqs. 5.6-5.18: Rn +-10 % per rebound + speed scaling, Rt from roughness rg70 / rg20 / rg10 and penetration depth, spin and energy caps); (2) Rockyfor3D Rn + roughness Rt (eq. 5.12) inside today's Pfeiffer & Bowen law; (3) Rockyfor3D Rn + a constant Rt from the RocFall table rows.
- **Roughness defaults** (Rockyfor3D): user's choice between the Annex III photo examples per soil type and the 'rapid' rule (soil type + roughness from the slope angle, low or medium roughness) for the ground outside the drawn zones.
- **Friction angle**: 30 deg for every class (RocFall3 default), editable per class.
- **RocFall table**: a short default list + a 'library' picker with every row of the Rocscience 'Coefficient of Restitution Table' and its reference (read 2026-12-19, src-cache/s91/rocfall_cor_table.txt).

### Answers (user 2026-12-19, s90e)
- **U213** confirmed: long wave = local least-squares quadratic over W; i = arctan(climb / piece length).
- **U211** confirmed: zone vs set joint strength precedence = facet > set-in-zone > zone > set > global.
- **1i** (rockfall ground zones): offer all three, user's choice: zones as closed CloudCompare polylines named after a ground class OR a class-index scalar field painted on the ground mesh; default rebound tables selectable between Rockyfor3D / Dorren soil classes and the RocFall3 manual tables (each value cited).
- **U212** confirmed (after the explanation): W of a set = smallest mean spacing of the OTHER sets (Normal Spacing), else 1 m.

### Answers (user 2026-12-19, s90b: JRC + waviness 1l-J3, dev/DESIGN_J3.md)
- **Own choices s90d (built, to confirm U213)**: (1) the long wave is a local least-squares quadratic, not a line (a line = moving average leaves a curvature bias of h'' W^2 / 24, 20 mm on the design's 4 m test wave; with the quadratic a wave as long as W counts as waviness); (2) waviness i of a W piece = arctan(total climb of the long wave down-dip / piece length) (net rise on a monotone piece, Barton's arctan(2a / L) on a whole wave), pieces with no climb ignored.
- **Detrend window**: W = the set spacing (in-situ block size), else 1 m. Own reading to confirm **U212**: L_n = smallest mean spacing of the other sets.
- **Waviness i**: only the long-wave slopes rising against sliding, no cap.
- **Strength with i** (after ISRM 1978 p. 345-346, user's Drive copy: i is not added to the JRC-JCS peak, only to the residual angle): phi = max(phi_r + JRC log10(JCS/sigma_n), phi_r + i).
- **Sources**: check Drive first (ISRM 1978 found there); the user provides Barton & Bandis 1990, Barton & Choubey 1977 and Bandis 1993 if not found (queue task).

### Answers (user 2026-12-19, s90: bolt slice B-b, dev/DESIGN_E7.md §3.8)
- **U209** confirmed: load share 'equal' by default ('sum' stays a choice).
- **U210**: the expansion shell anchored length becomes a Support field (default 0.3 m).
- **Limit state**: also re-check the E5-stable removable blocks with the factored strengths; those failing FS_d get bolts (built s90).
- **1d front view**: camera along the block's main free-face normal, looking into the slope, ground transparent.
- **1d characteristics** (all four groups): geometry (id, volume, weight, sets / facets that cut it, free-face area, height), kinematics + key-block class (mechanism, removable), stability (FS sliding / toppling, governing mode, water / seismic case, required force and direction), support + rockfall (bolts n / bar / length / cost; runout / energy when the block was a rockfall source).
- **1h zones**: drawn as polygons (CloudCompare polylines named after the zone). Properties per zone: unit weight, bolt grout-rock bond, rockfall rebound, and joint strength 'per geological zone and/or per joint set' (user words). Open **U211**: when a face has both a zone strength and a set strength, which wins (proposal: facet > set-in-zone > zone > set > global)?
- **Order**: after 1l-J3 and 1d, next package = 1i rockfall ground zones.

### Answers (user 2026-12-19, s89: bolt slice B-a, dev/DESIGN_E7.md §3.7)
- **DA2** (EN 1997-1): DA2* on the effects: driving x 1.35, resistance / gamma_R;e 1.1 (Table A.14 R2 = 1.1, read in the JRC 2013 EC7 worked examples Table 3.2.2 p. 20), so FS_d = 1.485 on the unfactored block.
- **Water and seismic** loads in limit-state mode: factor 1.0 (water permanent, seismic accidental).
- **Load share** between the bolts of a block: user asked for the standards' and literature's options -> both built, user choice per run: 'equal' (each bolt carries t_req / n <= its own capacity, every anchor verified alone as EN 1537 / NZGS; default, own choice to confirm **U209**) and 'sum' (each bolt gives its own min(F1, F2, F3), summed: SWedge grouted dowel / friction bolt model). Tensioned anchors always 'equal'.
- **U206** passive dowels use PASSIVE statics (bolt force on the resisting side, SWedge passive / Hoek PRE); tensioned anchors stay active.
- **U207** friction bolts: bond_kN_per_m used as given (site pull tests, SWedge), no extra factor.
- **U208** expansion shell anchor_kN is an ultimate value: / fs_bond (FS method) or / gamma_a xi (limit state).
- **U205** (research s89, no user answer needed): resin grout-bar bond = maker value 8.80 MPa (Minova Lokset J TDS p. 2: 150 kN, 21.7 mm bar, 250 mm, 35 mm hole; SA guideline SIM 020205 p. 5 gives 8.9 MPa), flagged 'maker value', editable.

### Answers (user 2026-12-19, s88: bolt package 1l-B design, dev/DESIGN_E7.md §3)
- **U202** France preset (NF P94-282 / NF P94-270 / TA 2020, paid, not read): the user will provide the standards; the France preset stays empty until then.
- **U203** passive dowels: user choice per run, a 'grout the free length' tick in the Support window (default: full-length grout, bond inside the block = stripping check, SWedge F3); unticked = 1e/1f free length kept and the head plate (plate_kN) is the stripping check.
- **U204** EN 1997-1: the user picks the design approach DA1 (C2: A2+M2), DA2 (A1+M1, earth resistance factor, Table A.14 to read) or DA3 in the preset.
- **Italy NTC 2018**: block A2+M2 with design FS >= gamma_R 1.1 (Tab. 6.8.I, editable); anchors R_ak = R_a,c / xi_a3 with a 'number of investigation profiles' field (default 1 -> 1.80, Tab. 6.6.III), or xi_a1 / xi_a2 from pull tests (Tab. 6.6.II), then / gamma_R 1.1 temporary or 1.2 permanent (Tab. 6.6.I).

### Answers (user 2026-12-19)
- **U201** (s86 JRC): user asks why any JRC is blanked ("any rock joint surface can have one"). Decision: no facet JRC left blank. A profile whose Barton a/L JRC exceeds 20 holds waviness / steps, not only roughness: remove the long-wave shape from each down-dip profile, JRC from the residual (capped at 20), new column waviness angle i (Barton & Bandis: phi = phi_r + JRC log10(JCS/sigma_n) + i); the strength uses JRC + i (task J3). Below the noise floor: keep the measured JRC and the jrc_min_detectable column (as built); the report says values under the floor are upper-bound estimates. Other s86 choices (median over profiles, straight-edge gap, jrc_z2_dip blank above 2 mm) OK.
- **Next package**: bolts B1-B4 + 1g. **B3**: keep plunge_min 0 deg (no minimum); the report adds a note that holes flatter than ~5-10 deg need a grout tube or resin.
- **Bolts 1l-B** (2026-12-19): EC7 / EN 1537 partial factors as presets the user picks (France NF P94-282 / NF P94-270, EN 1997 recommended values, Italy NTC 2018), every factor editable; default bolt mode passive dowel for every block, 'tensioned anchor' ticked by the user per run or per block; resin bond default from published maker data sheets (cited, flagged 'maker value', editable); catalogue kinds in this package: grouted bar (cement / resin), friction (Swellex, split set; temporary only, U189), expansion shell, self-drilling hollow bar, strand.
- **1d pick**: a 'Show selected' button in DSEPy (block mesh selected in CloudCompare's DB tree or 3D view) + double-click in DSEPy's block list; no selection polling.
- **U199**: keep the material Rn in the tangential SF (only the normal rebound uses the speed-scaled Rn).
- **U200 / K1** (user words): "allow user to tune the 95% to extend the joint; allow a 'unlimited persistence' option to find an overestimated situation and allow a 'joints persistence as seen' option to find an underestimated situation; allow to set 1 option among these 3 for each joint set that is recognized: bedding planes can be given 'unlimited' persistence option for instance because we know such surfaces extent is beyond the outcrop scale; allow to set a persistence that is taken from the persistence analysis of the joint set (statistical analysis of identified traces and discontinuity patches for each set) as a 4th option; web search how other software deal with this to find an intermediate more realistic situation." All options stay the user's choice (today's one outline per plane is kept).

### Answers (user 2026-12-18 ~10:20)
- **U184** ok: drop blocks whose free face has no scanned point near it (2 point spacings, measured along the face) and log the removable count (done s80).
- **Bolts (new, s80)**: an option to size the bond length for the required force including the bond safety factor (Support window checkbox; default stays "bar capacity").
- **Overlapping blocks (s79b "minor")**: fix (done s80: same-size windows keep the better-ranked block).
- **Rockfall**: test on a more extended cloud (s80: Perozzo crest-to-toe strip). **Persistence**: rerun a project with actual persistence (s80).

### Answers (user 2026-12-18 ~10:00)
- **U183** ok (typed "U193: ok", confirmed U183 by the user 2026-12-18; built s81): split each DSE cluster into touching patches before the facet roughness columns, and blank or cap JRC above 20.

### Answers (user 2026-12-18 ~07:10)
- **Supervisor chain stopped for good**: no supervisor is started any more; the interactive session codes itself, subagents only when really needed (cost).
- **Walk RAM**: free RAM first: find what uses the RAM (close only the chain's own leftover processes, never the user's apps), record the top users in FINDINGS, then walk with a tiny cloud if the U26 floor (2 GB / 6 GB) holds. Floor unchanged.
- **U148/U175**: keep Rockfall and Support as Tools-menu windows (no tabs).
- **U168**: after a new Kinematics Run / recompute, FS is recomputed automatically if Compute FS ran on this cloud (already built, gui_stability._refresh_stability).
- **U169**: yes, unstable / marginal blocks are ticked as Rockfall sources by default.
- **U165/U166/U167**: OK for v1 (FS cap 100; Goodman-Bray stays a helper; Stability reuses the Kinematics fields; no Barton-Bandis GUI input yet).
- **U176/U177/U178**: OK as built.
- **U171**: bolt design load 0.7 x yield (keep).
- **U180**: CONVERT non-EUR catalogue prices with a rate the user gives in the catalogue (column rate_to_eur, EUR per unit of the currency; no internet lookup); a non-EUR row without a rate has no price + a log warning. Done s78.
- E8 gate (review of U148, U165-U169, U175-U178) met. All other U-questions stay open.

### Answers (user 2026-12-17 ~20:45)
- **U105/U130**: SMALLER TARGETS. Drop the whole-cloud Ouray run and the 1 M-triangle rockfall timing test; the speed target is 1000 runs on 250 k triangles < 60 s (measured 14.7 s, met).
- **U92**: merge near planes with an ANGLE TOLERANCE (normals within a user-editable angle, e.g. 5 deg) in the pre-merge.
- **U107/U108/U110**: add the missing keys (active_cloud_changed in the 23 locales; es.json's 4 extra keys added to en); translate the Kinematics table mechanism/status words; plan a translation-quality pass of the upstream locales inside E8.
- **U82**: DROP blocks below a user-editable minimum volume (e.g. 1e-4 m3), logged.
- **U103**: keep the old block core (FAST_CORE=False) as the equality reference for one release, then delete it.
- **U109/U112**: keep Kinematics as a Tools-menu window; add the slope-friction angle lambda (20/10 deg) as a setting with the stereogram (E3g).
- **U96** (~20:55): as recommended: in E5 keep skipping the toe tipping force T_t with a warning when L1 is missing; in E7 compute T_t from the real bolt position (L1 = bolt height above the base of block 1). No default L1.
- The other "OK?" questions (U81, U85-U91, U93-U95, U97-U102, U104, U106, U111, U113-U116, U121-U129, U131, U132) stay OPEN: the user reviews them on the phone.

### Answers (user 2026-12-17 ~14:50 / ~15:40)
- **U73**, user words: "Do 1 as default but overriding is possible with any number and the no time budget option". So: 120 s per window + split by default; the user can set any budget value or choose "no time budget" (windows never split for time), in the GUI parameters and the headless API.
- **U74**: yes, 1e-8 relative volume check.
- **U75**: BUILD A FASTER BLOCK CORE (manifold3d booleans and/or numba, chosen on a benchmark; before/after times in SESSIONS, equality tests old vs new). Goal: the whole Ouray cloud in minutes, not hours. [E3: U75 faster core DONE s42 (15x; bounded Ouray 2.7 min); whole cloud not run (RAM, U105)]
- **U76** (~15:40 entry REPLACES the ~14:50 one, which said to merge inside windows and then raise the cap): in the infinite-persistence case the joints are merged BEFORE the window search, with the DSEPy spacing logic, not inside windows. Checked in the code: DSEPy fixes each set's cluster planes to the set normal (compute_cluster_planes, fix_orientation=True), so a set's planes are exactly parallel and differ only by D; the Step 3 coplanarity merge (D ± 1.5 sigma overlap) and the spacing tool's grouping (|dD| <= 1e-5 m) are already reused by planes_from_groups / groups_from_cloud. Decision: ONE global pre-merge step before find_blocks (infinite persistence only): in each set, planes whose D differ by less than a 'minimum block thickness' merge into one plane (D = point-weighted mean, set normal unchanged, merged points kept for later metrics); merge count before/after logged. Default = spacing tool 'Minimum spacing' (0.01 m), user-editable. No merge inside windows. Raised plane cap at the smallest window stays only as a logged last-resort fallback; nothing skipped. Measure plane count and run time on Ouray before/after.
- **U77**: yes, 5.2 m is a misprint; test against Table 1 with a2 = 5.0 m, note it in the test.
- **U78/U79**: yes to both (waviness before the 70 deg cap; toppling FS by signed load parts).
- **U80**: separate side-friction input for Goodman-Bray columns, default = base friction.
- **NEW PACKAGE E8** (user, last, after E7): simplify and speed up all workflows (see §3 E8).
- All questions up to U80 are answered.

### Answers (user 2026-12-17 ~10:55)
- **U62**, user words: "Do 1 but if topo doesn't close increase mesh points number". So: keep max 1000 mesh points per window by default, but when the ground mesh fails to close a block / the window (open or leaky cut), retry that window with more mesh points (e.g. x2 per retry up to a cap, logged), before the open-block second pass.
- **U64/U65**: the program finds the tension-crack face (steep back joint), the user can override it in the table; water depth = vertical extent of the crack face for now.
- **U67**: yes (XDATA on the first 3DFACE of each facet layer).
- **U68**: yes (a folder picked earlier in the session wins).
- **U69**: yes (best-fit normal of all merged points).
- **U70**: yes (start 2 x spacing, depth 1 x spacing, double each pass, split over-cap windows down to 1/8).
- **U71**: yes, one local plane over the whole block top.
- **U72**: yes, cautious (friction ignored in the wedge tipping check; E5 gives the moment FS).
- All questions up to U72 are answered.

### Answers (user 2026-12-17 ~07:40)
- **U1**: TRANSLATE ALL: every new UI string into all 25 other locales (machine translation), at each GUI slice. [U1: translation catch-up DONE s43 (14 keys × 24 locales; tests/test_locales.py)]
- **U2**: ADD all three (ezdxf, trimesh, manifold3d) to CloudCompare's Python and requirements.txt. Replace own geometry / ray / DXF code by them where they are more robust or faster (keep the replaceable function names; equality tests old vs new before switching).
- **U5**: ONE DXF file with one layer per facet (not one file per facet). Applies to E1 and E2.
- **U6/U23**: keep std + noise-corrected peak-to-valley + Barton A/L JRC, AND add the profile route (JRC from 2D profiles along dip, Tse & Cruden Z2) as a second roughness column.
- **U9**: E4 does BOTH: classic set-level joint-pyramid analysis (Goodman & Shi) and key-block check of E3's real blocks.
- **U10/U45**: target FS 1.5 by default, user-editable; 'marginal' for 1.0 <= FS < target. Required force as designed (active force, closed form, numeric search on mode change).
- **U14**: yes, `--user --break-system-packages`.
- **U15**: OK. Agents may switch OLED Care / screensaver off for a walk and must switch it back on right after (record the exact setting changed in FINDINGS).
- **U19**: user downloads the Mittagong cloud by hand (link given in the interactive session); check `data\mittagong\` before each E3/E4 real-data slice.
- **U20**: 3 x median edge, OK.
- **U21**: XDATA once per facet.
- **U24**: missing Barton-Bandis input for a set -> Mohr-Coulomb fallback + log, table marks the sets that fell back.
- **U25**: Barton caps: JCS/sigma_n <= 100, total phi <= 70 deg.
- **U26**: OK. RAM floor for tiny smoke / walk clouds lowered to >= 2 GB available AND >= 6 GB commit headroom. Full suite with big clouds and rockfall batches keep 8 GB.
- **U27**: default export folder = the cloud file's folder.
- **U28**: Export Facets menu entry next to Persistence.
- **U29**: planar facet mode uses the Settings facet shape.
- **U32/U34**: skip the facet and log it (also listed in the CSV/log as skipped), no fallback.
- **U33**: yes, ezdxf in requirements-dev.txt (dev .venv); the DXF re-read test must run.
- **U35**: E2 gets both modes like E1 (points mesh + planar).
- **U36**: persistence facet dip = best fit over all merged points.
- **U38**: phi 30, c 0, lateral limit 20 deg for planar, 10 deg for toppling (Goodman).
- **U39/U48**: convex hull, 95 % rock-bridge threshold, OK.
- **U40/U43**, user words: "Proceed from small window to bigger windows". So: multi-scale search. Start with small windows, then go to bigger windows (e.g. x2 each pass, up to the cloud or a cap) so larger blocks are found too. A window over the caps is split into smaller ones, never skipped. Dedup across scales by faces (U42). Write the scheme in DESIGN_E3.md and ask the user if the growth factor / stop rule is unclear. (U66 via U40.)
- **U41**: yes (centroid line leaves base polygon; E3 friction only).
- **U42**: yes (match by faces, keep nearest-centre copy).
- **U44**: unit weight default 27 kN/m3 (not 26), user-editable everywhere (E5, E6 mass, E7). Rest OK (gamma_w 9.81, dry default + fill ratio, water shape per block type, seismic off, worst direction when on).
- **U46**: INCLUDE Goodman-Bray multi-block (column) toppling in E5 now (not later). Toppling FS by moments; sliding+toppling takes the lower FS.
- **U47**: Stability section inside the Kinematics tab; one DXF with layers E5_STABLE / E5_MARGINAL / E5_UNSTABLE.
- **U49**, user words: "Do 1 but then analyse open blocks separately to complete the analysis". So: drop pieces outside the mesh footprint and mark their blocks 'open' as now, THEN a second pass analyses the open blocks separately (e.g. close them with the local ground plane fitted near the footprint edge, or a bigger window) so they are not left out. Report them in the table with a flag 'closed by second pass'.
- **U52**: apparent-dip daylight test as Dips, OK.
- **U53**: ALSO check tipping/toppling for wedges (two-face blocks). No textbook source: design it from statics (moment about the line/edge of rotation), write it in DESIGN_E3.md / DESIGN_E5.md with a hand-checked example.
- **U54/U57**: yes to both ('ambiguous' label + log; log dropped pieces).
- **U55**: slab between parallel joints = not removable, OK.
- **U56**: facet export failure in Persistence: log and carry on.
- **U63** (unit weight default for the block table, s25): answered through U44: 27 kN/m³, user-editable.

### Answers (user 2026-12-17, later)
- **U50**: yes (corner height above the toe, benchmark helpers only).
- **U51**: yes, bolt term in the 2D planar helper with RocPlane's bolt plunge angle.
- **U30/U31**, user words: "Do 1 and allow user to input their prices". So: ship loads + indicative EUR 2026 prices where found (flagged as indicative, with source/date), a helper that drafts a quote request per maker, AND a way for the user to enter / override their own prices (editable in the Support tab, saved to a user catalogue file that survives updates). Design load = safety factor × yield; newer data sheet wins.
- **U17/U18**: CHECK the original rockbench.org terms for the Ouray data before using it further; record the result in FINDINGS; if the terms forbid it, drop it and say so.
- **U11/U58**: lumped mass + Pfeiffer & Bowen 3D with rotation, constant Rn/Rt option; rigid body later. OK.
- **U59**: no ground filter by default (CSF option), smoothing voxel max(0.5 m, block radius). OK.
- **U60**: defaults OK, all editable in the tab and saved with results.
- **U61**: OK (no drag, 1 m grid, start from rest at the nearest ground point, mass = γ 27 × volume).
- All questions up to U61 are answered now (U15/U26/U19 included).
- **U19 update**: Mittagong is dropped (its Mendeley page answers 404; the public file list holds only Groundtruth.csv, 245 B). Replacement real-data cloud: Perozzo et al. (2024), DOI 10.5281/zenodo.12684022, CC BY 4.0; second choice Han (2025), DOI 10.5281/zenodo.16934958, CC BY 4.0, no ground truth. See E0 and FINDINGS "Real-data clouds".
- **Test data location**: Google Drive `G:\Mon Drive\Code\DSEPy\`, read-only; copy to `%LOCALAPPDATA%\claude-dsepy-chain\data\perozzo2024\` / `data\han2025\` first; subsample Slope_4_1 (739 MB) before CloudCompare runs.

### Answers (user 2026-12-17)
- **Remotes**: `upstream` points to a repo in the user's own GitHub (`GuyChalert/DSEPy`), never to
  adririquelme's; `gh` default repo = `GuyChalert/DSEPy`. Syncing from the original author is the user's
  call (GitHub "Sync fork" on the fork's `main`).
- **U2** (open, user asked "say you can't add them: how, and with what consequences?"). Answer given:
  - DXF without `ezdxf`: own ASCII DXF writer (3DFACE / LWPOLYLINE / LINE + XDATA). About 100 lines,
    fully testable. Cost: we must check the files open in AutoCAD / QGIS / CloudCompare ourselves.
    Small risk.
  - Volumes and convex blocks without `trimesh` / `manifold3d`: `scipy.spatial.HalfspaceIntersection`
    + `ConvexHull` (scipy is already required) and the divergence theorem for volumes. Fine for
    convex blocks (infinite-persistence planes cut by a local ground **plane**).
  - Non-convex blocks (finite facets, a ground **mesh**, wedges with > 2 faces cut by a curved
    surface): need mesh booleans. Without a library: own plane-by-plane clipping of a closed mesh (each
    cut keeps one side; works because every discontinuity is a plane) and, for the ground mesh, clipping
    by its triangles. Several hundred lines of geometry code, the most bug-prone part of the
    project, slower in pure numpy, and edge cases (coplanar faces, slivers) need care. CloudCompare's own
    `qMeshBoolean` plugin (libigl) exists but is not reachable from Python (to check in E0).
  - Rockfall on a mesh without `trimesh`: own ray / segment vs triangle test (Möller-Trumbore) with a
    `cKDTree` or grid of triangles to find candidates. About 150 lines, slower for big meshes.
  - Consequence overall: everything stays possible with numpy + scipy only. Cost: more own code
    to write and test, slower volume and rockfall steps, more risk in E3 geometry. Benefit: nothing extra
    for users to install. **Own choice (to confirm)**: until U2 is answered, write against numpy/scipy
    only, behind small functions (`clip_mesh_by_plane`, `ray_mesh_hits`) that a library can replace later.
- **U3**: search the web for open outcrop point clouds (licence that allows use and test data; keep big
  files outside the repo, record source + licence in dev/FINDINGS.md). Task of E0.
- **U4**: both, user's choice (mesh of the facet's own points, or DSEPy's planar facet). Default: points mesh.
- **U7**: toppling with tilting = the block falls by rotating about its downslope base edge because it is
  too tall for its base; two combined mechanisms are checked: sliding on the base, and tipping
  (toppling) ⇒ the four classic cases: stable, sliding only, toppling only, sliding + toppling (Hoek &
  Bray 1981 block-on-incline chart, b/h vs base dip and φ). **Confirmed by the user 2026-12-17.**
- **U8**: review the literature and software first (Barton-Bandis, Barton & Choubey 1977, Grasselli,
  Tatone & Grasselli, what RocPlane / Swedge / Dips offer). If nothing fits the roughness DSEPy measures,
  build our own law: compare the JRC profile chart (Barton & Choubey 1977) with friction angles from
  published shear-box tests on rock discontinuities, fit, and document the fit with its data and scatter.
  A design note `dev/DESIGN_U8.md` goes to the user before it becomes a default.
- **U12**: yes: catalogue from data sheets, and try to find real prices; euros, 2026 (convert other
  currencies with a dated rate and record rate + source).
- **U13**: yes: push `dsepy-plus` to the fork after each merge; supervisor started.

- U1 Translations: English only for new strings (others fall back), or machine-translate all 26 locales? — **answered 2026-12-17**, see Answers
- U2 Dependencies: OK to add `ezdxf`, `trimesh` and/or `manifold3d` to CloudCompare's Python? — **answered 2026-12-17**, see Answers
- U3 Test data: can you give one or two real outcrop clouds with normals?
- U4 Facet mesh: mesh the facet's points (true rough surface) or export DSEPy's planar facet?
- U5 DXF: one file per facet as written, or one file with one layer per facet? — **answered 2026-12-17**, see Answers
- U6 Roughness: which measure (std of distances to plane, peak-to-valley, JRC by which method)? Own choice in s5: measured from the facet's own best-fit plane, not DSEPy's (DSEPy's can be the set's main pole when fix_orientation is on). — **answered 2026-12-17**, see Answers
- U7 Toppling "with or without tilting": what does tilting mean?
- U8 Friction as a function of roughness: which law and which extra inputs (JCS, σn)?
- U9 Key blocks: on E3's blocks, on joint sets only, or both? — **answered 2026-12-17**, see Answers
- U10 Required force: target FS 1.0 (just balance) or 1.5? — **answered 2026-12-17**, see Answers
- U11 Rockfall: lumped-mass first, rigid-body later? — **answered 2026-12-17**, see Answers (later)
- U12 Bolt prices: data-sheet catalogue with user-filled prices? Country and currency?
- U13 Pushing: the fork is public. OK for the supervisor to push `dsepy-plus` to the fork after each
  merge (needed for the phone status and as a backup)?
- U14 pip into CloudCompare's Python with `--user --break-system-packages` OK? (own choice meanwhile) — **answered 2026-12-17**, see Answers
- U15 Agent GUI walks need an unlocked desktop with no screensaver: switch OLED Care off during walks, or walk only while the user is there? — **answered 2026-12-17**, see Answers
- U17 Ouray data re-shared on Zenodo (CC BY 4.0) by a third party: good enough, or check rockbench.org terms? — **answered 2026-12-17**, see Answers (later)
- U18 Is the Ouray cloud in a north-oriented frame? — **answered 2026-12-17**, see Answers (later)
- U19 Can the user download Mittagong (filtered LAS + Groundtruth.csv) by hand into `data\mittagong\`? — **answered 2026-12-17**, see Answers
- U20 Facet mesh trimming default: drop triangles with an edge > 3 × median Delaunay edge (no published default found). OK? — **answered 2026-12-17**, see Answers
- U21 DXF XDATA: repeated on every 3DFACE (file grows with faces), or only on the first face / one POINT? — **answered 2026-12-17**, see Answers
- U22 scipy is not found inside CloudCompare's embedded Python (user site-packages): fix by adding the user site to sys.path at DSEPy start (being tried in s7)? — **solved s7** (no user change needed).
- U23 Roughness to JRC: accept Barton's a/L route with noise-corrected peak-to-valley (chart of Barton et al. 2023 or own fit), or also a profile route (Z2 / θ* on a re-gridded facet)? — **answered 2026-12-17**, see Answers
- U24 User inputs per set: φr (or φb + Schmidt), JCS, waviness i; keep Mohr-Coulomb when one is missing? — **answered 2026-12-17**, see Answers
- U25 σn from block weight per facet (with iteration for wedges): which caps on the roughness angle and on JCS/σn? — **answered 2026-12-17**, see Answers
- U26 Commit headroom here stays 7.2-7.9 GB, so every CloudCompare run waits 45 min for the 8 GB floor: lower the floor for tiny smoke/walk clouds (e.g. 6 GB)? — **answered 2026-12-17**, see Answers
- U27 Default facet export folder `~/DSEPy_facets`, or the cloud file's folder? — **answered 2026-12-17**, see Answers
- U28 "Export Facets" menu entry last in Tools (after Technical Report), or next to Persistence? — **answered 2026-12-17**, see Answers
- U29 Planar facet export: the facet shape from Settings (convex/disk/ellipse/rectangle), or always convex? — **answered 2026-12-17**, see Answers
- U30 Bolt prices: makers quote only; ship loads with prices empty/indicative and a helper that writes a quote request per maker? — **answered 2026-12-17**, see Answers (later)
- U31 Bolt design load: safety factor applied to the yield value; newer data sheet wins when two differ? — **answered 2026-12-17**, see Answers (later)
- U32 Facet with NaN dip/metrics: write the DXF without that value, or refuse the facet? — **answered 2026-12-17**, see Answers
- U33 Add ezdxf to requirements-dev.txt (dev only) so the DXF reader test really runs? — **answered 2026-12-17**, see Answers
- U34 Planar facet export: when DSEPy's facet shape fails, silent convex-hull fallback, or skip/log the facet? — **answered 2026-12-17**, see Answers
- U35 Persistence facet export: points mesh only, or also the planar mode? — **answered 2026-12-17**, see Answers
- U36 Persistence facet dip from the first merged cluster (as the analysis does) or a best fit over all merged points? — **answered 2026-12-17**, see Answers
- U38 Default φ = 30°, c = 0, lateral limit 20° for planar and toppling (Goodman uses 10° for toppling)? — **answered 2026-12-17**, see Answers
- U39 Finite facet extent = convex hull of its points; glue pieces unless the facet covers ≥ 95 % of their shared face? — **answered 2026-12-17**, see Answers
- U40 Block search windows 4 × max mean spacing (W/2 overlap), depth H_max 2 × spacing, caps 60 planes / 20 000 pieces per window, sliver radius 1e-4 m, slope face fitted within 0.5 × block length? — **answered 2026-12-17**, see Answers
- U41 Toppling of general blocks = weight line through the centroid leaves the base polygon; E3 decides mechanisms with friction only (cohesion from E5 on)? — **answered 2026-12-17**, see Answers
- U42 Match blocks across windows by their (plane, side) faces, keeping the copy from the nearest window centre? — **answered 2026-12-17**, see Answers
- U43 A window needs ≥ 3 points, its bottom parallel to its own ground plane; a window over the 60-plane cap is skipped, not cut to its closest 60? — **answered 2026-12-17**, see Answers
- U44 Loads: γ 26, γw 9.81 kN/m³; dry by default with a fill ratio; water method per block type; seismic off, worst direction searched when on? — **answered 2026-12-17**, see Answers
- U45 Required force = active force, smallest by closed form (SLSQP when the mode changes); status "marginal" for 1 ≤ FS < target? — **answered 2026-12-17**, see Answers
- U46 Toppling FS = ratio of moments about the base edge; sliding+toppling FS = the lower; Goodman-Bray multi-block toppling left out of E5 v1? — **answered 2026-12-17**, see Answers
- U47 Stability results as a "Stability" section in the Kinematics tab (not a new tab); one DXF with layers E5_STABLE / E5_MARGINAL / E5_UNSTABLE? — **answered 2026-12-17**, see Answers
- U48 Rock-bridge glue threshold f_min = 0.95 and facet extent = convex hull without dilation confirmed for code (as U39)? — **answered 2026-12-17**, see Answers
- U49 Mesh ground: pieces outside the mesh footprint dropped and their blocks marked open, or trim the window to the footprint? — **answered 2026-12-17**, see Answers
- U50 Wedge height input = height of the joint-1 / slope / upper-face corner above the toe (as SWedge examples imply)? — **answered 2026-12-17**, see Answers (later)
- U51 Add the bolt term to the 2D planar helper in E5c, θ = RocPlane's bolt plunge angle? — **answered 2026-12-17**, see Answers (later)
- U58 Rockfall impact law Pfeiffer & Bowen 3D with rotation (RocFall3 eq. 2.1b), constant Rn/Rt as option? — **answered 2026-12-17**, see Answers (later)
- U59 No ground filter by default (CSF optional), smoothing = voxel size max(0.5 m, block radius)? — **answered 2026-12-17**, see Answers (later)
- U60 Rockfall defaults without published source (v_slide 0.5, v_stop 0.1 m/s, caps 500 impacts / 600 s, 100 runs per source, φ 30, roughness 0, scatter ±3σ)? — **answered 2026-12-17**, see Answers (later)
- U61 No air drag; stats on a 1 m grid; start at the ground point nearest the block centroid, from rest? — **answered 2026-12-17**, see Answers (later)
- U62 Mesh ground per window max 1000 points, domain from highest point down to H_max below the lowest? — **answered 2026-12-17**, see Answers (~10:55)
- U64 Tension crack water depth = vertical extent of the crack face (exact under a flat top only)? — **answered 2026-12-17**, see Answers (~10:55)
- U65 Caller names the tension-crack face, or the program finds it? — **answered 2026-12-17**, see Answers (~10:55)
- U67 DXF XDATA on the first 3DFACE of each facet layer? (s28, own choice) — **answered 2026-12-17**, see Answers (~10:55)
- U68 Folder picked earlier in the session wins over the cloud's folder? (s28) — **answered 2026-12-17**, see Answers (~10:55)
- U69 Persistence planar facet built on the best-fit normal? (s28) — **answered 2026-12-17**, see Answers (~10:55)
- U70 Multi-scale start window 2 × spacing, depth 1 × spacing, ×2 per pass, split floor W0/8? (s29) — **answered 2026-12-17**, see Answers (~10:55)
- U71 Blocks open at the mesh edge closed by one local plane over the whole block top, or keep the mesh parts? (s29) — **answered 2026-12-17**, see Answers (~10:55)
- U72 Wedge tipping ignores friction on faces that slide while tipping (cautious)? (s29) — **answered 2026-12-17**, see Answers (~10:55)
- U73 (s31) 120 s time budget per window, over-budget window split like over-cap? — **answered 2026-12-17**, see Answers (~14:50 / ~15:40)
- U74 (s31) 1e-8 relative volume check on Ouray? — **answered 2026-12-17**, see Answers (~14:50 / ~15:40)
- U75 (s31) whole Ouray ~2.5-3 h: bounded 10 m slow test enough, or faster block core? — **answered 2026-12-17**, see Answers (~14:50 / ~15:40)
- U76 (s31) 3 windows at the 0.625 m floor still > 60 planes: lower floor or raise plane cap? — **answered 2026-12-17**, see Answers (~14:50 / ~15:40)
- U77 (s32) Goodman & Bray a2 = 5.2 m in text vs 5.0 in Table 1: misprint? — **answered 2026-12-17**, see Answers (~14:50 / ~15:40)
- U78 (s32) waviness i added before the 70° cap? — **answered 2026-12-17**, see Answers (~14:50 / ~15:40)
- U79 (s32) toppling FS load split normal/along base, sign decides resisting/overturning? — **answered 2026-12-17**, see Answers (~14:50 / ~15:40)
- U80 (s32) separate side friction for Goodman-Bray columns? — **answered 2026-12-17**, see Answers (~14:50 / ~15:40)
- U81 (s34) Mesh retry 2x up to 3 times (8 000 points), stop when no improvement?
- U82 (s34) 1.3e-10 m³ sliver block passed the sliver filter: drop below a minimum volume or flag? [ANSWERED ~20:45, see Answers]
- U85 (s35) Crack face minimum dip 70°?
- U86 (s35) Crack within 45° of down-dip?
- U87 (s35) 9-neighbour median filter; Barton a/L with L = L_dip?
- U88 (s35) Z2 step 2 × median spacing, cell means, pooled slopes?
- U89 (s37) near planes chained, gap = min thickness merged?
- U90 (s37) floor cap 120 retried once; 6 of 886 Ouray floor windows still over?
- U91 (s37) parallel tol 1-|n·n| ≤ 1e-12?
- U92 (s37) Ouray non-parallel set planes: angle-tolerance merge or re-run DSEPy with fix_orientation? [ANSWERED ~20:45, see Answers]
- U93 (s38) Goodman-Bray FS divides side and base friction by the same FS?
- U94 (s38) Newton re-linearisation instead of 20 rounds 1e-3?
- U95 (s38) toppling required force SLSQP fallback over all edges?
- U96 (s38) default L1 for toe toppling or skip T_t? [ANSWERED ~20:45, see Answers]
- U97 (s39) NaN FS → 'unknown', which DXF layer?
- U98 (s39) floor windows still over 120 planes skipped: raise caps without limit?
- U99 (s39) Goodman-Bray μb·μs ≥ 1: warning enough?
- U100 (s39) exclude two-joint wedges from auto crack?
- U101 (s40) Perozzo CRS UTM 32N, north +Y?
- U102 (s40) rely on Ouray CC-BY 4.0 Zenodo copy?
- U103 (s42) keep the old block core as reference or delete after a release? [ANSWERED ~20:45, see Answers]
- U104 (s42) equality tolerances 1e-9 rel + 1e-12 × coordinate vertex shift?
- U105 (s42) whole-cloud Ouray needs 8 GB headroom (PC 5.5-5.8): allow 6 GB or another PC? [ANSWERED ~20:45, see Answers]
- U106 (s42) keep 120 s window budget or lower (30 s)?
- U107 (s43) translate upstream active_cloud_changed into 23 locales? [ANSWERED ~20:45, see Answers]
- U108 (s43) es.json 4 extra keys: drop or add to en; plan a translation-quality pass? [ANSWERED ~20:45, see Answers]
- U109 (s45) Kinematics as Tools-menu window, not a 4th tab?
- U110 (s45) mechanism/status words stay English? [ANSWERED ~20:45, see Answers]
- U111 (s45) non-removable "stable" without FS; tipping wedges FS "-"/"unknown" until E5 GUI?
- U112 (s45) λ 20/10° in E3g with the stereogram? [ANSWERED ~20:45, see Answers]
- U113 (s46) sign of tangential speeds after impact from tangential momentum?
- U114 (s46) impact frame along the spin?
- U115 (s46) hit-search tolerances?
- U116 (s46) rockfall γ 27?
- U121 (s49) several free faces only as a convex rock corner (no concave excavation): enough?
- U122 (s49) key block FS < 1, FS ≥ 1 potential, removable without mode stable, no cohesion/water at set level?
- U123 (s49) vertical sets: digit 0 = side toward the dip direction?
- U124 (s49) Goodman JP codes/labels in the table or plain names?
- U125 (s51) both-sides digit: larger area + list, or digit "2"?
- U126 (s51) add a horizontal crest face at set level?
- U127 (s51) toppling/ambiguous = key block?
- U128 (s51) key-block threshold FS < 1 with the E5 FS?
- U129 (s52) takeoff at convex edge only above v_slide?
- U130 (s52) speed target 1000 runs / 1 M triangles < 60 s? [ANSWERED ~20:45, see Answers]
- U131 (s52) start point on the surface?
- U132 (s52) friction direction re-aimed every 0.25 s / edge, φ scatter 0, generator per run?
- U133 (s54) set-level free face = whole-cloud best-fit plane, no typed dip/dipdir?
- U134 (s54) ignored blocks left out of the summary?
- U135 (s54) all 2^n JPs listed?
- U136 (s54) header only, no CSV export?
- U137 (s55) CSF in/out BIN not PLY?
- U138 (s55) rely on BIN global shift?
- U139 (s55) numeric Source id for now?
- U140 (s55) polylines without 0.25 s resampling?
- U141 (s57) valley (concave edge) where both slopes press: slide along the edge line with two-plane friction mu(N_A+N_B), or stop there? (own choice: slide)
- U142 (s57) test_7 cell-stats check lowered from "> 10" to ">= 2" cells (old count came only from the run through the ground): OK?
- U145 (s58) numeric source ids, user source = max id + 1 (answers U139): OK?
- U146 (s58) one material for the whole mesh (no zone field yet): OK?
- U147 (s58) user sources typed as "x y z", not picked in CloudCompare: OK?
- U148 (s58) Rockfall as a Tools window like Kinematics, not a workflow tab: OK?
- U149 (s60) pre-merge matches each plane against a group's first plane only (a chain can spread past 5°). OK, or every pair within 5°?
- U150 (s60) merged plane normal = the member with most points. OK?
- U151 (s60) small blocks dropped after the last pass (they still count in the overlap discard). Drop before?
- U153 (s61) no wedge zone on the pole plot; add a set-pair intersections mode?
- U154 (s61) 10 log bins in the volume plot OK?
- U155 (s61) translate the Key blocks window JP type/class words?
- U156 (s61) also a dip-vector plot?
- U157 (s63) Paint in 3D on by default?
- U158 (s63) point colours via scalar fields (default CC scale), not RGB, OK?
- U159 (s63) 'stable' own colour (green)?
- U160 (s63) repaint after recompute?
- U161 (s64) keep trimesh/manifold3d optional in requirements or drop?
- U162 (s64) manifold3d Mesh64 for future non-convex booleans?
- (U163, U164 unused: given to s66/s67, no question needed.)
- U165 (s67) 'E5 FS' scalar field caps FS inf at 100. OK?
- U166 (s67) Goodman-Bray multi-block toppling + T_t stay a helper (no ordered columns from E3); sliding+toppling force = governing mechanism only; no Barton-Bandis GUI input yet. OK for v1?
- U167 (s69) Stability section takes gamma / fill / target from the Kinematics run; only the seismic values are set in the section. OK?
- U168 (s69) FS refreshes after Run / recompute only if Compute FS was used on this cloud. OK?
- U169 (s69) Rockfall block sources show kind E5 only for blocks the Stability section found unstable / marginal and not ignored. OK?
- (U170 unused.)
- U171 (s70) Bolt design load 0.7 x yield, rows without yield not used (see dev/DESIGN_E7.md). OK?
- U172 (s70) Bond strength / safety-factor defaults (Littlejohn & Bruce 1975 / BS 8081 / FHWA-IF-99-015 Table 6 not reachable); own choice, see DESIGN_E7.md. OK?
- U173 (s70) Drilling limits and bolt spacing defaults (s_min 1 m, s_max 3 m), see DESIGN_E7.md. OK?
- U174 (s70) No per-block Goodman-Bray column from E3 yet (U166), so bolt_design.toe_bolts is only a helper. When should column toppling be wired into the Support tab?
- U175 (s72) Support is a Tools window (Tools > Support), not a tab. OK?
- U176 (s72) Quote request per maker uses that maker's best bar per block. OK?
- U177 (s72) One bond-strength entry in the Support window, not saved between sessions. OK?
- U178 (s72) No bolts are designed without Compute FS first (Stability rows needed). OK?
- U179 (s74) Mesh-mode blocks use only the largest single GROUND triangle for bolt heads, so bolts often do not fit. Own choice (s76): bolt heads on all roughly coplanar ground faces. OK?
- U180 (s74) Non-EUR rows of the user bolt catalogue are counted as EUR. Add a currency column / conversion, or reject such rows?
- U181 (s76) Bolt free-face patches: normal within MERGE_ANGLE_DEG (5 deg) of the largest face, vertices matched at 1 um. OK?
- U182 (s76) The bolt grid covers one flat patch per block (curved ground: bolts not spread over several free faces). Enough?
- U183 (s79) On real data a DSE cluster is all coplanar points of a set, scattered over the slope (Perozzo crop: up to 69 m long in a 20 m crop), so Export Facets' roughness columns (p2v 2-4 m, JRC 64-94 on Barton's 0-20 scale) mean nothing there. Split each cluster into touching patches before the roughness columns (and blank or cap JRC above 20)? **Answered ok 2026-12-18.**
- U184 (s79b) Blocks where no rock was measured: on the Perozzo crop the 40 m / 80 m windows lay the fitted ground plane beyond the cloud's edge, so 37 of 156 removable blocks (17 of 62 unstable, 15 of 46 marginal) have no measured point within 1 m (some sit 10 m outside the crop) and still get bolts and rockfall sources. Keep only blocks whose free (GROUND) face lies within ~2 point spacings of measured points? Also: should the Kinematics log line say how many blocks are removable (156) rather than only the total (1243, of which 1087 are locked inside the rock)? **Answered ok 2026-12-18 ~10:20, done s80.**
- U185 (s80) Rockfall ground mesh on a real steep slope (Perozzo crest-to-toe strip, 1000 replayed runs): the 2.5D mesh in the best-fit plane has ~320 open edges (holes, long triangles trimmed) and folds where the slope bends past that plane; ~59 % of runs drop through a hole or pass under a fold and are lost inside the slope, only ~27 % leave over the strip's edge. Trimming fewer triangles (k 3 -> no trim) cuts holes 317 -> 31 but still loses 22 %. A map-view (xy) mesh has no holes but turns cliffs into vertical slivers (38 % of runs lodge half-way up). Which ground do you want: (a) keep and document, (b) bridge holes by sliding on across them, (c) mesh in local planes / CloudCompare's own mesher (Poisson), (d) DEM grid like RocFall3/Rockyfor3D? Own choices in s80 to confirm: off an open edge = takeoff (lands below at a step), ZERO_EDGES 24 zero-time hand-overs = "stuck" (stopped), fan triangle at vertices. **Answered 2026-12-18: (c)** mesh the ground in local planes (or CloudCompare's Poisson mesher) instead of one best-fit plane; queued as task 1c. s81: Poisson is not callable (no CLI, no pycc); local planes measured worse (FINDINGS §46) -> U186. s80 own choices confirmed by the user 2026-12-18: open edge = takeoff, ZERO_EDGES 24 = stuck, vertex fan triangle, valley margin 1e3 x tv, OFF_SCAN_SPACINGS 2 (+ off-normal <= block size), same-size overlap keeps the better rank (closed by joints, smaller window, nearer window centre), bond for force with l_min 1.524 m.
- U186 (s81) Rockfall ground after U185 (c) was measured (Perozzo strip, 1000 replayed runs, FINDINGS §46): CloudCompare Poisson cannot be run from DSEPy; a local-plane mesh loses 34-50 % of runs under the scanned ground, today's best-fit-plane mesh 40 %, today's mesh with every INNER hole closed (outer edge kept) 20 % (+8 % stopped after dipping under the scan). The rest fall into a notch the scan never saw. Choose: (a) build 'today's mesh + inner holes closed' (recommended); (b) also mark a rock that falls with no ground under it, while still over the scanned area, as a new status 'fell into an unscanned gap' instead of 'left the mesh'; (c) both; (d) keep looking for another mesher (e.g. a DEM grid, the old option d). **Answered 2026-12-18: (a)** today's mesh + inner holes closed.
- New features asked by the user 2026-12-18 ~13:40 (not coded yet; tasks 1d-1f in dev/NEXT_SESSION_PROMPT.md): (F1) blocks as closed meshes in the 3D view coloured by stability (yellow not assessed, green not removable, blue removable stable, orange removable uncertain, red removable unstable) and a 'Block' window on selection (characteristics + front view with the cutting joints in their set colours); (F2) bolt free length: user minimum, default 0.5 m, grout never starts inside the block; (F3) 'minimum free length beyond the rear joint', default 0.5 m; both may be set to 0 by the user (overrides the safety values). **F2 + F3 built s85** (passive-dowel defaults of U187; the tensioned mode with code values is B1, still open).
- More features asked by the user 2026-12-18 ~14:00 (not coded yet; tasks 1g-1k in dev/NEXT_SESSION_PROMPT.md): (F4) other bolt types (Swellex-type friction bolts, ...) and grout properties (defaults cement grout / resin, user-editable); (F5) digitized geological boundaries / lithologies with their own mechanical properties used by DSEPy; (F6) digitized rockfall ground zones with sourced restitution defaults per class and user values; (F7) rockfall block shape and source lithology options; (F8) rockfall: sources of any block class, user source zones with no block, impact maps and statistics (energy etc.), protection design (static / dynamic barriers, embankments), fragmentation at impact, movie of one run.
- s82 state-of-the-art review: dev/DESIGN_S82.md (reports in dev/research_s82/); inconsistencies R1-R4, K1-K4, J1-J2, B1-B4 queued as task 1l.
- U187 (s82) Bolts (DESIGN_S82 §2, A §1): codes for TENSIONED anchors ask free length >= 3 m (bar) / 4.5 m (strand), bond start >= 1.5 m beyond the failure surface, bond 3-10 m; your 0.5 m / 0.5 m fit PASSIVE dowels. Proposal: two bolt modes, passive (your 0.5 / 0.5 defaults, no lock-off) and tensioned (code values, lower values allowed with a warning). OK? Are DSEPy's bolts usually passive dowels or tensioned anchors? Should a bolted block's FS use the passive convention (lower FS, more bolts)? **Answered 2026-12-18: ok**; the user asks that each bolt type has its own requirements (grouted vs mechanical / friction such as Swellex): see DESIGN_S82 §2 1g table.
- U188 (s82) Design basis: global factor of safety (FS 1.5 permanent, 'uncertain' = FS 1.0-1.5, user-editable) or Eurocode 7 / EN 1537 partial factors? **Answered 2026-12-18: both** (global FS and EC7 / EN 1537 partial factors, user's choice).
- U189 (s82) Friction bolts (Swellex, split set) are temporary support (corrosion): include them only behind a 'temporary support' tick box, or not at all? **Answered 2026-12-18: yes** (friction bolts behind a 'temporary support' tick box).
- U190 (s82) Lithology zones (1h): a block's zone = majority zone of its free face (proposal), or also contact planes behind the face? Should a lithological contact also act as a joint in block search? Joint sets per zone, or one set list with per-zone properties? **Answered 2026-12-18:** zone = majority zone of the exposed (free) face; a lithological contact may act as a joint depending on the case (option); joint sets per zone with an option to keep global joint sets.
- U191 (s82) Rockfall: lower the normal restitution Rn with impact speed (Rockyfor3D / CRSP, Rn/(1+(vn/9.144 m/s)^2)) by default? Today Rn is constant, so hard impacts bounce too high. **Answered 2026-12-18: yes** (Rn speed scaling on by default; off in the RocFall3 benchmark test).
- U192 (s82) Protection design (1k d): Italian UNI 11211-4 partial factors (the only code with a full barrier design method) or plain EAD 340059 / ETAG 027 energy classes? **Answered 2026-12-18: user's choice**; look for a French and a European standard. s82 search: French NF P95-308 (Jan 2024, 'Rock falling protection equipments - Flexible net', AFNOR), European EAD 340059-00-0106 (EOTA 2018, Falling Rock Protection Kits, replaces ETAG 027; test-based energy classes, no design equations) and EAD 340089-00-0106 (kits < 100 kJ); Italian UNI 11211-4 has the full design method; French embankment (merlon) guidance from the C2ROP project still to find. Texts are paid: only their public summaries are used.
- U196 (s82) Unscanned gaps (rocks falling behind ledges): merge a coarse regional terrain model (DEM) under the scan where it has no points? (no published method found) **Answered 2026-12-18:** close only the holes inside the mesh (1c); optional regional terrain model (file or URL) used only OUTSIDE the mesh; when none is given, rocks leaving the mesh go away and the user gets a message.
- U197 (s83) The 'notch' on the Perozzo strip is NOT a hole: an unscanned band ~30 m high (below the ledge at z ~146, above the lower face top at z ~117) runs across the whole strip and cuts the ground mesh into two separate pieces (FINDINGS §49), so 'close every inner hole' (U186 a) cannot close it. Close gaps BETWEEN pieces too? Proposal (a): put back the best-fit-plane Delaunay triangles that the long-edge trim removed when they join two different pieces (a plain surface from the ledge down to the lower face top); (b) leave it and rely on the regional terrain model (1n, U196). Also U198: triangle normals are forced to point up (+z), so on overhangs (33 % of triangles on this cliff) the impact normal points INTO the rock; orient them out of the slope (per mesh piece) instead? Measured: no change in lost runs on the strip today, but bounces off overhangs are wrong. **Answered 2026-12-18:** U197 yes, (a) bridge the pieces; U198 yes, normals out of the slope, plus a user switch that reverses ALL normals in case the mesh comes out with the wrong polarity (normals into the rock).
- New feature asked by the user 2026-12-18 ~15:30 (F9, task 1m): optional fitting of a distribution law to joint persistence per set, giving a 'probable persistence' as a 3rd persistence option in block search (besides infinite and actual).
- New feature asked by the user 2026-12-18 ~15:45 (F10, task 1p): take into account the joints the user identified in CloudCompare with the Compass plugin (fitted planes and traces) to complete what DSEPy extracts.
- U194 (s82) Scope: probabilistic / sensitivity FS (now or after E8)? rock-mass (non-structural) failure in weak zones? strength of rock bridges (faces 50-95 % cut, U39)? **Answered 2026-12-18: all** (probabilistic / sensitivity FS, rock-mass failure in weak zones, rock-bridge strength).
- U195 (s82) Zones digitized in plan view (as GIS / Rockyfor3D) or directly on the 3D cloud (as CloudCompare Segment)? Both are possible; proposal: on the 3D cloud. **Answered 2026-12-18: ok** (zones digitized on the 3D cloud).
- U199 (s84, answered: keep material Rn) Rn speed scaling (R1): only the normal rebound uses the scaled Rn; the tangential Pfeiffer-Bowen scaling factor SF keeps the material Rn (own choice: Rockyfor3D has its own tangential law, so the manual says nothing about SF). OK?
- U200 (s84, answered 2026-12-19, built s84b) 'Actual persistence' (K1, FINDINGS §52): one outline per scanned joint patch gives 0 blocks on the Perozzo crop (today's one outline per joint plane: 49), because joints behind blocks still in place are never scanned. Choose: (a) keep today's one outline per joint plane and call it a middle case between the bounds (K4); (b) per-patch outlines enlarged by a user factor (e.g. x2 in size, default to pick); (c) wait for task 1m (joint size from a fitted trace-length law per set) and use it instead of outlines; (d) other.
- U201 (s86, answered 2026-12-19: no blank JRC, split JRC + waviness i (J3); floor column kept) Facet JRC fixes J1-J2 (DESIGN_S82): (a) Barton JRC = median over the down-dip profiles (strips 2 x spacing wide) of k(L) a / L, a = straight-edge gap (upper convex hull, edge laid on both faces, larger kept); (b) the facet JRC is blank when > 50 % of its points are in patches with JRC > 20, the count is the new column n_patches_jrc_blank (waviness angle i for the excess NOT built); (c) new column jrc_min_detectable = k(L) 3 sigma_f / L, sigma_f = noise left after the 9-point median filter; (d) jrc_z2_dip blank when the profile step > 2 mm (Tse & Cruden fit 1.27 mm), z2_dip kept. Perozzo crop (6 cm): JRC median 9.2, floor median 16, 26 of 37 facets below it (FINDINGS §54). OK, or other values?
