START HERE: read dev/SPEC.md §0, §2, §5 (both Answers blocks), then the top of dev/SESSIONS.md; next = the queue below.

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

## Queue
1. Answer tasks: U76 global pre-merge of near-copy planes per set before find_blocks (min block thickness default 0.01 m) + raised plane cap at the floor as logged fallback; U73 time budget user-settable incl. "no budget" (s37, running). U80 side friction for Goodman-Bray, U77 test note, E5d leftovers (s38, running).
2. U75 faster block core (manifold3d and/or numba, benchmark before/after, equality tests), then the slow Ouray test (whole cloud if minutes) — needs RAM.
3. Real-data setup: copy Perozzo 2024 + Han 2025 from G:\Mon Drive\Code\DSEPy\ (read-only) into data\, check Perozzo xlsx + north, rockbench.org terms for Ouray (U17/U18).
4. Agent walks E0/E1/E2 (U15 screensaver off/on, U26 RAM).
5. Translations of all new strings to 25 locales (U1; drop removed keys facet_export.skipped, tip.tools.facet_export, gui.persistence_export_facets).
6. E3f/E3g GUI (incl. budget setting U73, crack override column U65), E5d GUI.
7. trimesh/manifold3d swaps with equality tests (U2).
8. E4 (both, U9), E6 (U11/U58-U61), E7 (U30/U31 user prices).
9. E8 simplify + speed up all workflows (last).
10. Review-and-fix over 4fc363f..HEAD after s37/s38.

## Still open
- U81, U82, U85-U88. Next free U number: U89.
