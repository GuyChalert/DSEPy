START HERE: read dev/SPEC.md §0, §2, §5 (both Answers blocks), then the top of dev/SESSIONS.md; next = the queue below.

Slow tests run again (fast core s42): full suite incl. slow ~6 min.

## Last run
- s83c: U197 bridge between mesh pieces (notch closed) + U198 normals out of the slope with a 'Reverse the normals' switch; strip loss now 13 %, from mesh folds (FINDINGS §50).
- s83b: notch checked: NOT closed, it is an unscanned band splitting the mesh in two pieces (FINDINGS §49); fill bug fixed (false sheet over the upper piece); open U197 (close gaps between pieces?), U198 (normals into rock on overhangs).
- s83: 1c done: ground_mesh closes inner holes; strip walk PASS, runs through the ground 40 % -> 21 % (+7 % stopped inside rock), FINDINGS §48.
- s2-s4 (2026-12-17): CC Python deps + headless smoke bench (`tests/smoke`) + walk helper (baseline walk not run, U15); `tests/synthetic.py` + Ouray data (U3).
- s4 docs: FINDINGS §3-§4, U14-U19 in SPEC §5, U7 confirmed by the user.
- s5-s8 (2026-12-17): E1 numerics `facet_export.py` + tests; `dev/DESIGN_U8.md` friction-from-roughness review (U23-U25); s8 docs.
- s7-s11 (2026-12-17): U22 solved (CC isolated Python, `tests/smoke/_userpath.py`); E1 GUI hook (Tools > Export Facets) + walk written, not run; bolt catalogue `data/bolt_catalogue.csv` (E7, U30-U31).
- s11 docs; merged in 5f9f7af, full suite 44 passed, 1 skipped.
- s12-s13 (2026-12-17): review fixes (degenerate cluster, label, CCWalk PID; U32-U34); E2 persistence facet export + walk written, not run (U35-U36).
- s14-s15: E3 design `dev/DESIGN_E3.md` (U38-U41); merged 30dad8c, full suite 51 passed, 1 skipped; s15 docs.
- s16-s21: E3a-E3c rock-block geometry (`rock_blocks.py`), E5 design + E5a `limit_equilibrium.py` (U42-U51); merged 6aeefcf, full suite 90 passed, 1 skipped; s21 docs.
- s22-s26: E3d kinematics, review fixes, E6 design, E3e rock-block pipeline + CloudCompare adapter, E5b water forces (U58-U65); merged 87e8cb7, full suite 124 passed, 1 skipped.
- s27: user answers 2026-12-17 ~07:40 recorded in SPEC §5; docs for s22-s26.
- s28-s29 (worktrees): U2 deps (ezdxf, trimesh, manifold3d), ezdxf DXF with one layer per facet, E1/E2 answers (ef14737); E3 multi-scale search, second pass, wedge toppling (b3dcacb b3adc4f); merged 4fc363f, suite without slow: 137 passed. Ouray multi-scale run did not finish (speed).
- s30: user answers (later batch) recorded; docs for s28/s29.
- s31-s32 (worktrees): block search ~3x faster (adjacency prefilter, shared sub-windows once, 120 s window budget); Ouray slow test bounded to a central 10 m crop (30 min) but fails on 1 'ambiguous' block; E5c done (γ 27, target 1.5 + marginal, Barton-Bandis, toppling + Goodman-Bray, required force, U51 bolt). Merged 0303ba5, suite without slow 163 passed.
- s33: docs; answers ~10:55 recorded.
- s34-s35 (worktrees): U62 mesh retry, ambiguous-block tolerance fix (kinematics), auto tension-crack face (U64/U65), roughness columns (U6/U23). Merged 7f8446e, suite without slow 169 passed. Slow Ouray test NOT run (RAM 1.1 GB free).
- s36: docs; answers ~14:50/~15:40 (U73-U80, E8).
- s37-s40: U76 pre-merge (0 merges on Ouray, non-parallel set planes), U73 budget, E5d numerics, review s39 (3 fixes), real data copied (Perozzo, Han). Merged 223df3a; suite without slow 189 passed.
- s41: docs.
- s42-s43: block core 15x faster (FAST_CORE, numpy cut_convex; bounded Ouray 30 → 2.7 min), translations catch-up. Merged cd10eed; FULL suite incl. slow 222 passed (361 s).
- s44: docs.
- s45-s46: E3f Kinematics window (walk not run: low RAM), E6a rockfall core (VM2 exact). Merged ad44f0a; full suite incl. slow 238 passed.
- s47: docs.
- s48-s49: review s42-s46 (2 Kinematics-window fixes), E4a set-level key blocks. Merged c57edda; full suite incl. slow 249 passed.
- s50: docs.
- s51-s52: E4b key-block check of real blocks (Ouray 5 m crop: 24 key blocks, 81 % agree with set level), E6b rockfall engine. Merged 661e678; full suite incl. slow 269 passed (1 M-triangle rockfall timing deselected: low RAM).
- s53: docs.
- s54-s55: E4c key-block tables in the Kinematics window, E6c rockfall ground (CSF command, voxel, mesh) + pycc adapter. Merged a2dfb30; full suite incl. slow 282 passed (1 M-triangle rockfall timing deselected: low RAM).
- s56: docs; hand-over to supervisor sup3.

- s57-s58: review c57edda..a2dfb30 (1 rockfall fix: steep-gully edge exit), E6d Rockfall window (walk written, not run: low RAM). Merged 7d03e22; full suite 300 passed (1 deselected).
- s59: docs; answers ~20:45 recorded.
- s60-s61: answers U92 angle pre-merge, U82 min block volume, U130 timing test (250 k triangles, 17 s); U107/U108/U110 locales; E3g stereogram + volume plot (walk written, not run). Merged 6e3f114; FULL suite incl. timing 321 passed.
- s62: docs.
- s63-s64: U92/U82 GUI fields, E3g 3D painting (E3g complete; walk written, not run); U2 equality + timing (no switch, own code faster). Merged 3b88d19; FULL suite 333 passed.
- s65: docs.
- s66-s67: review 7d03e22..3b88d19 (5 fixes); E5d pipeline + Stability window (walk written, not run). Merged 0b2416d; FULL suite 345 passed.
- s68: docs.
- s69-s70: Stability moved inside the Kinematics window (U47); E7a bolt numerics (bolt_catalogue.py, bolt_design.py, DESIGN_E7). Merged 2b9fc8d; FULL suite 359 passed.
- s71: docs.
- s72: E7b Support window + CSV/DXF exports (walk written, not run). Merged; FULL suite 367 passed.
- s73: docs.
- s74: review 0b2416d..s72 (6 fixes: Excel bolt catalogue, atomic write, zero yield, stale Stability rows). Merged; FULL suite 372 passed.
- s75: docs.
- s76: U179 bolt heads over flat patches of GROUND faces (mesh-mode blocks); merged, FULL suite 375 passed.
- s77: docs; hand-over to supervisor sup4.
- s78: all 9 walks PASS. s79: first FULL project on real data (Perozzo 20 m crop, `tests/walks/walk_full_project.py`, PASS, 198 s, FINDINGS §43); walks can run on a locked desktop (need_input=False). Open U183 (facet roughness on scattered clusters).
- s82c: new task 1p (Compass planes and traces complete DSEPy's joints).
- s82b: U187-U196 answered; new tasks 1m (probable persistence by a fitted law), 1n (regional terrain outside the mesh), 1o (protection standards FR / EU / IT).
- s82: state-of-the-art web review (3 research agents) -> dev/DESIGN_S82.md + dev/research_s82/; 14 inconsistencies found (task 1l); 1k order decided; open U187-U192, U194-U196.
- s81 (FULL suite 384 passed, 494 s): U183 facet roughness per touching patch, JRC > 20 blank (crop JRC 67 -> 11); U185 (c) measured, not built; open U186.
- s80 (FULL suite 383 passed, 488 s): user asks 2026-12-18 ~10:20 done: bond length for the required force (Support checkbox), blocks outside the scan dropped (U184) + removable count in the log, same-size window overlaps removed, actual persistence rerun (49 blocks, max 7.5 m), rockfall on a crest-to-toe strip: 5 rockfall bugs fixed (runaway on plane extensions, valley rounding, open edge, zero-time loops, vertex fans); FINDINGS §45. Open U185 (rockfall ground mesh).

## Queue
Note: RAM on this PC has stayed below the floors all day: no CloudCompare walk or smoke has run since s7; GUI slices end with 'walk written, not run'.
0. NO SUPERVISOR (user 2026-12-18): the interactive session codes itself, subagents only when really needed. Before walks: find what uses the RAM (only close the chain's own leftovers), record top users in FINDINGS.
1. DONE s78: all 9 agent walks PASS (FINDINGS §42). Walks now run with the screensaver stopped and the PC unlocked (cc_walk refuses a locked desktop); rerun them after GUI changes: `.venv/Scripts/python tests/walks/walk_<name>.py s78_<name>`.
1c. DONE s83c (U197 bridge, U198 normals + reverse switch; FINDINGS §50). Left: 13 % of strip runs end under a second mesh layer (folds of the 2.5D best-fit-plane mesh on a 70-degree cliff) and long bridge triangles at the strip sides; a true 3D ground surface would fix both (ask the user before starting). Was: U186 answered (a) 2026-12-18: build the rockfall ground as today's best-fit-plane mesh with every INNER hole closed (outer edge kept); prototype fill_inner_holes in %LOCALAPPDATA%/claude-dsepy-chain/scratch_s81/lp.py (strip: lost 40 % -> 20 %); move it into rockfall.ground_mesh with a test (a hole inside a flat grid is closed, the outline is not), then rerun walk_full_project on the strip with actual persistence. History (s81: Poisson not callable, local planes worse, inner-hole fill 40 % -> 20 %, FINDINGS §46). Was U185 (answered c): rockfall ground mesh built in local planes (patches meshed each in its own best-fit plane, stitched) or CloudCompare Poisson; target on the strip: runs lost inside the slope ~59 % -> near 0; then rerun walk_full_project on `perozzo_strip70m_20cm.xyz` with actual persistence (FINDINGS §45). s80 own choices confirmed 2026-12-18 (SPEC U185).
1d. NEW (user 2026-12-18, not coded yet; design note first, SPEC §5 'user 2026-12-18 ~13:40'): blocks in the CloudCompare 3D view as closed meshes carrying all their characteristics (today: kinematics_cc.py adds one closed ccMesh per block coloured by mechanism / key-block class). Colour by stability: yellow = no stability assessment yet, green = not removable, blue = removable and stable, orange = removable and uncertain (marginal), red = removable and unstable. Selecting a block in the 3D view or in DSEPy's block list opens a 'Block' window: block characteristics + a front view of the block (transparent topography) with the discontinuities that cut it from the rock mass, each joint in the colour DSEPy uses for its set in the other windows. Open points to ask before coding: how a pick in the 3D view reaches DSEPy (pycc selection callback or polling), what 'front view' faces (out of the slope along the block's free-face normal?), which characteristics are listed.
1e. NEW (user 2026-12-18 ~13:40, refined ~14:00; not coded yet): bolt FREE LENGTH (not grouted, from the collar) = a user MINIMUM, default 0.5 m, in the Support window; the grout (bonded length) must never start inside the block: actual free length = max(user minimum, distance collar -> rear joint face + 1f's margin). Total length = free + bonded. User may set it to 0 (overrides the safety value).
1f. NEW (user 2026-12-18, refined ~14:00; not coded yet): parameter 'minimum free length beyond the rear joint', default 0.5 m: the bonded length starts at least this far past the block's rear boundary (the joint face the bolt leaves through), so it lies entirely in the rock mass outside the block (effective, and safe while installing). Today bolt_design.design_option sets length = distance through the block to that face + bond length (no margin, no free length). User may set it to 0 (overrides). Both values in the CSV / report; cite a source for the 0.5 m defaults or mark them user values (user 2026-12-18).
1g. NEW (user 2026-12-18 ~14:00, not coded yet): bolt types other than fully grouted bars: friction / expansion bolts (Swellex-type inflatable, split set, ...) and others, each with its own capacity model (sourced). Design with the grout's mechanical characteristics, user-editable, defaults for cement grout and for resin (bond strength grout-bar and grout-rock, sourced). Design note first (DESIGN_E7 addendum).
1h. NEW (user 2026-12-18 ~14:00, not coded yet): user digitizes on the cloud or mesh the boundaries between geological formations / lithologies (polylines or polygons, CloudCompare tools), each zone with its own mechanical properties (unit weight, joint strength, rebound, ...); DSEPy uses them (blocks, stability, bolting, rockfall). Ask: which properties per zone, how zones are stored (scalar field vs polygons).
1i. NEW (user 2026-12-18 ~14:00, not coded yet): rockfall ground zones: user digitizes areas of different rebound behaviour (loose soil, hard soil, hard rock, scree / rubble, weathered rock, ...). Look up published restitution / friction / roughness values per class (web + papers: RocFall3 manual tables, Rockyfor3D, Dorren, Volkwein 2011; cite each), offer them as defaults, user can enter his own. Replaces one material for the whole mesh (U146).
1j. NEW (user 2026-12-18 ~14:00, not coded yet): rockfall options: (1) block shape in rebounds (needs rigid body or a shape factor, see E6e); (2) properties from the block's lithology / formation (1h).
1k. NEW (user 2026-12-18 ~14:00, not coded yet): rockfall module also: (a) sources for any block class (removable / not removable, stable / unstable), user ticks; (b) a user source ZONE (digitized area) with block characteristics typed in (volume / shape / density distribution), runnable with no block in it (today: one user point source + volume exists, gui_rockfall 'rockfall.point'); (c) impact maps on the ground per simulation plus statistics and physical variables (impact energy, bounce height, passage, velocity, probability of reach) as on RocPro3D / RocFall3 / Rockyfor3D public docs (today: cell_stats count, E_max, h_max on a 1 m grid); (d) protection design: static and dynamic barriers / nets, earth embankments (energy and height needed along a line, then re-run with the barrier); (e) fragmentation at impact and spread of the fragments (sourced model, e.g. energy threshold + fragment size law); (f) a movie of one chosen run (frames from CloudCompare or matplotlib, mp4 / gif). Each its own package with a design note; ask the user the order.
1m. NEW (user 2026-12-18 ~15:30, not coded): persistence 3rd option 'probable': per joint set, fit a distribution law to the measured trace lengths / facet sizes (candidates exponential, lognormal, power law; corrections for censoring (traces cut by the scan edge) and truncation (short traces missed), e.g. Priest & Hudson 1981, Zhang & Einstein 2000, Mauldon 1998 estimators; goodness of fit), then use the fitted mean / chosen percentile size per set in rock_blocks persistence (polygon per facet scaled to it). Research the estimators first (design note).
1n. NEW (U196 answer): rockfall: optional regional terrain model (file: DEM / mesh / cloud, or URL) used only outside the scan mesh; without it, rocks leaving the mesh go away with a message to the user (count + where). Inner holes closed as 1c.
1o. NEW (U192 answer): protection design per user's choice of standard: French NF P95-308 (2024, flexible nets), European EAD 340059 / 340089 (energy classes from crash tests), Italian UNI 11211-4 (partial factors); find the French embankment (merlon) guidance (C2ROP). Part of 1k(d).
1p. NEW (user 2026-12-18 ~15:45, not coded): use joints identified with CloudCompare's Compass plugin (Thiele et al. 2017) to complete DSEPy: read the Compass objects of the open project through pycc (planes fitted to a trace or picked: centre, normal, dip / dip direction, extent; traces: polylines on the cloud; check how Compass stores them: GeoObject folders, metadata keys, 'Export to CSV' columns), add them as extra discontinuities: (1) planes -> poles on the stereonet and set assignment (nearest set within the DSE set cone, else a new / unassigned set, user confirms); (2) plane extents and traces -> facets and persistence data (trace lengths feed 1m's fitted laws; a trace also gives a joint where DSE found no planar points, e.g. edges and thin joints); (3) block search uses them like DSE facets (infinite / actual = trace or plane extent / probable). Show them with a 'Compass' origin flag in tables, exports and the report; duplicates of a DSE facet (same set, overlapping) merged. Research first: Compass data model and pycc access (design note).
1l. NEW s82: fix the inconsistencies of dev/DESIGN_S82.md §1 (R1-R4 rockfall physics, K1-K4 blocks / key blocks / status, J1-J2 JRC, B1-B4 bolts); K1 first: count the patches per plane group on Perozzo, then one hull per touching patch. U187-U196 answered 2026-12-18 (SPEC §5). Design for 1d-1k is settled in DESIGN_S82 §2 (1k order: 1c, R1-R3, 1i, then c, a+b, d, f, e).
1b. DONE s81: U183 (FINDINGS §46). Was: Export Facets splits each cluster into touching patches before the roughness columns; JRC above 20 blanked or capped. Then rerun `tests/walks/walk_full_project.py <perozzo_crop20m.xyz>` (FINDINGS §43-§44).
2. E8 simplify + speed + upstream-locale quality pass (U110) — gate met 2026-12-18 (user reviewed U148, U165-U169, U175-U178); delete FAST_CORE=False one release after (U103).
3. E6e rigid body later.

## Still open
- U81, U85-U91, U93-U95, U97-U102, U104, U106, U111, U113-U116, U121-U129, U131-U147, U149-U151, U153-U162, U172-U174, U179, U181, U182 (U193 skipped: user typo for U183) (U117-U120, U152, U163, U164, U170 unused). Next free U number: U199.
