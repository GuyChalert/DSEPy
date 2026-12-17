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
  (**U-question U1**: also machine-translate the 25 other locales?).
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
  `manifold3d` (Apache-2.0) for mesh booleans and volumes. **U-question U2**: OK to add these?
- **Licence**: the repo is GPL-3; new files follow the upstream header style (docstring, no
  proprietary header).

## 3. Work packages

### E0. Test bench (first)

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
4. Agent walks: drive the DSEPy window inside CloudCompare with screenshots (Windows UI
   automation, `pywinauto` or `pyautogui` in the dev `.venv` only, never shipped). Steps that need a
   human go into the consolidated walk `W-release` in `dev/DEVICE_TESTS.md`.
   **Helper DONE (s2, `tests/walks/cc_walk.py`); baseline walk pending (U15).**

### E1. Facet export (cluster facets) — DXF + CSV

**Status: numerics DONE (s5: facet_export.py, tests); walk left. GUI hook done (s9: gui_facet_export.py, Tools menu). Walk written, not run yet (U15, U26). Real CloudCompare smoke ok (s7). Trimming uses 3 × median Delaunay edge, not mean point spacing (U20).**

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

### E2. Facet export for the persistence analysis

- **DONE (s13):** checkbox in the persistence window; walk written, not run.
- Same output as E1, applied to the facets of the persistence analysis (`open_persistence_tool`).
  Before coding, the agent writes in `dev/FINDINGS.md` what a "persistence facet" is in the
  current code (which points, which plane) and checks it with the user if unclear.

### E3. Kinematically unstable rock volumes (new tab "Kinematics")

- Design done: `dev/DESIGN_E3.md` (s14), slices E3a-E3g; U38-U41.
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

### E4. Key block theory (same spirit as E3, own tab)

- Goodman & Shi (1985): joint pyramids, finiteness and removability (Shi's theorem), stereographic
  JP analysis with the free face(s) given by the local ground surface, mode analysis (lifting, single-
  face and double-face sliding), key block vs potential key block vs stable.
- Same table, ignore toggle, stereogram colours, 3D painting and plot window as E3 (shared code).
- **U-question U9**: run E4 on the same blocks as E3 (blocks from the facets), or on the joint sets
  only (classic block theory with infinite planes, one JP per set combination), or both?
- Tests: worked examples from Goodman & Shi (1985).

### E5. Mechanical stability (limit equilibrium)

- Design done: dev/DESIGN_E5.md (s18); E5a solver core done (s20).
- For every kinematically unstable, non-ignored volume from E3/E4: factor of safety by vector
  limit equilibrium (Newtonian statics on the rigid block), as in the theory manuals of
  RocPlane (planar), Swedge (wedge, Hoek & Bray vector method), RocTopple (Goodman-Bray toppling),
  Unwedge (polyhedral blocks).
- Loads: weight (unit weight γ, default 26 kN/m³ to confirm); optional water pressure in the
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

### E6. Rockfall trajectories (new tab "Rockfall")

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

## 4. Order of work

E0 → E1 → E2 → E3 (design slice, then geometry, kinematics, GUI) → E5 → E4 → E6 → E7.
E5 comes before E4 because E4 reuses E3's blocks and E5's statics for its mode check (own choice
to confirm). Each package: design note → numerics + tests → GUI tab → smoke run in
CloudCompare → agent walk → docs.

## 5. Open questions (answer in an interactive session; they also go to the chain's `questions.md`)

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

- U1 Translations: English only for new strings (others fall back), or machine-translate all 26 locales?
- U2 Dependencies: OK to add `ezdxf`, `trimesh` and/or `manifold3d` to CloudCompare's Python?
- U3 Test data: can you give one or two real outcrop clouds with normals?
- U4 Facet mesh: mesh the facet's points (true rough surface) or export DSEPy's planar facet?
- U5 DXF: one file per facet as written, or one file with one layer per facet?
- U6 Roughness: which measure (std of distances to plane, peak-to-valley, JRC by which method)? Own choice in s5: measured from the facet's own best-fit plane, not DSEPy's (DSEPy's can be the set's main pole when fix_orientation is on).
- U7 Toppling "with or without tilting": what does tilting mean?
- U8 Friction as a function of roughness: which law and which extra inputs (JCS, σn)?
- U9 Key blocks: on E3's blocks, on joint sets only, or both?
- U10 Required force: target FS 1.0 (just balance) or 1.5?
- U11 Rockfall: lumped-mass first, rigid-body later?
- U12 Bolt prices: data-sheet catalogue with user-filled prices? Country and currency?
- U13 Pushing: the fork is public. OK for the supervisor to push `dsepy-plus` to the fork after each
  merge (needed for the phone status and as a backup)?
- U14 pip into CloudCompare's Python with `--user --break-system-packages` OK? (own choice meanwhile)
- U15 Agent GUI walks need an unlocked desktop with no screensaver: switch OLED Care off during walks, or walk only while the user is there?
- U17 Ouray data re-shared on Zenodo (CC BY 4.0) by a third party: good enough, or check rockbench.org terms?
- U18 Is the Ouray cloud in a north-oriented frame?
- U19 Can the user download Mittagong (filtered LAS + Groundtruth.csv) by hand into `data\mittagong\`?
- U20 Facet mesh trimming default: drop triangles with an edge > 3 × median Delaunay edge (no published default found). OK?
- U21 DXF XDATA: repeated on every 3DFACE (file grows with faces), or only on the first face / one POINT?
- U22 scipy is not found inside CloudCompare's embedded Python (user site-packages): fix by adding the user site to sys.path at DSEPy start (being tried in s7)? — **solved s7** (no user change needed).
- U23 Roughness to JRC: accept Barton's a/L route with noise-corrected peak-to-valley (chart of Barton et al. 2023 or own fit), or also a profile route (Z2 / θ* on a re-gridded facet)?
- U24 User inputs per set: φr (or φb + Schmidt), JCS, waviness i; keep Mohr-Coulomb when one is missing?
- U25 σn from block weight per facet (with iteration for wedges): which caps on the roughness angle and on JCS/σn?
- U26 Commit headroom here stays 7.2-7.9 GB, so every CloudCompare run waits 45 min for the 8 GB floor: lower the floor for tiny smoke/walk clouds (e.g. 6 GB)?
- U27 Default facet export folder `~/DSEPy_facets`, or the cloud file's folder?
- U28 "Export Facets" menu entry last in Tools (after Technical Report), or next to Persistence?
- U29 Planar facet export: the facet shape from Settings (convex/disk/ellipse/rectangle), or always convex?
- U30 Bolt prices: makers quote only; ship loads with prices empty/indicative and a helper that writes a quote request per maker?
- U31 Bolt design load: safety factor applied to the yield value; newer data sheet wins when two differ?
- U32 Facet with NaN dip/metrics: write the DXF without that value, or refuse the facet?
- U33 Add ezdxf to requirements-dev.txt (dev only) so the DXF reader test really runs?
- U34 Planar facet export: when DSEPy's facet shape fails, silent convex-hull fallback, or skip/log the facet?
- U35 Persistence facet export: points mesh only, or also the planar mode?
- U36 Persistence facet dip from the first merged cluster (as the analysis does) or a best fit over all merged points?
- U38 Default φ = 30°, c = 0, lateral limit 20° for planar and toppling (Goodman uses 10° for toppling)?
- U39 Finite facet extent = convex hull of its points; glue pieces unless the facet covers ≥ 95 % of their shared face?
- U40 Block search windows 4 × max mean spacing (W/2 overlap), depth H_max 2 × spacing, caps 60 planes / 20 000 pieces per window, sliver radius 1e-4 m, slope face fitted within 0.5 × block length?
- U41 Toppling of general blocks = weight line through the centroid leaves the base polygon; E3 decides mechanisms with friction only (cohesion from E5 on)?
- U42 Match blocks across windows by their (plane, side) faces, keeping the copy from the nearest window centre?
- U43 A window needs ≥ 3 points, its bottom parallel to its own ground plane; a window over the 60-plane cap is skipped, not cut to its closest 60?
- U44 Loads: γ 26, γw 9.81 kN/m³; dry by default with a fill ratio; water method per block type; seismic off, worst direction searched when on?
- U45 Required force = active force, smallest by closed form (SLSQP when the mode changes); status "marginal" for 1 ≤ FS < target?
- U46 Toppling FS = ratio of moments about the base edge; sliding+toppling FS = the lower; Goodman-Bray multi-block toppling left out of E5 v1?
- U47 Stability results as a "Stability" section in the Kinematics tab (not a new tab); one DXF with layers E5_STABLE / E5_MARGINAL / E5_UNSTABLE?
- U48 Rock-bridge glue threshold f_min = 0.95 and facet extent = convex hull without dilation confirmed for code (as U39)?
- U49 Mesh ground: pieces outside the mesh footprint dropped and their blocks marked open, or trim the window to the footprint?
- U50 Wedge height input = height of the joint-1 / slope / upper-face corner above the toe (as SWedge examples imply)?
- U51 Add the bolt term to the 2D planar helper in E5c, θ = RocPlane's bolt plunge angle?
