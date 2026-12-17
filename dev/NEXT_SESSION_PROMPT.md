START HERE: read dev/SPEC.md §0, §2, §5 (both Answers blocks), then the top of dev/SESSIONS.md; next = the queue below.

Slow tests run again (fast core s42): full suite incl. slow ~6 min.

## Last run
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

## Queue
Note: RAM on this PC has stayed below the floors all day: no CloudCompare walk or smoke has run since s7; GUI slices end with 'walk written, not run'.
1. (running s69) U47 conformance: Stability as a section inside the Kinematics window (not a separate Tools entry).
2. (running s70) E7a bolt design numerics + catalogue loader with user price override (U30/U31, U96 T_t from bolt L1).
3. E7b Support GUI + exports (CSV + DXF bolt lines) + walk.
4. Review-and-fix over 0b2416d..(after E7b).
5. RAM-gated agent walks E0/E1/E2/E3f/E4c/E6d/E3g/E5d + smoke_rockfall whenever the floor holds.
6. E6e rigid body later.
7. E8 simplify + speed + upstream-locale quality pass (U110); delete FAST_CORE=False one release after (U103).

## Still open
- U81, U85-U91, U93-U95, U97-U102, U104, U106, U111, U113-U116, U121-U129, U131-U151, U153-U162, U165-U166 (U117-U120, U152, U163, U164 unused). Next free U number: U175 (U167-U174 given to s69/s70).
