START HERE: read `dev/SPEC.md` §0, §2 and §5 (Answers 2026-12-17 ~07:40), then the top entries of `dev/SESSIONS.md`; next = user-answer tasks (s28 facet-export answers + U2 deps, s29 E3 answers), then walks, translations, E5c ...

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

## Queue
1. s28: U2 deps into CloudCompare's Python + requirements, ezdxf DXF, E1/E2 facet-export answers (U5, U21, U27-U29, U32-U36, U56, U33).
2. s29: E3 answers (multi-scale windows U40/U43/U66, open-block second pass U49, γ 27 U44, toppling lateral 10° U38, wedge toppling U53) + DESIGN_E3.md update.
3. Roughness columns (U6/U23: Barton A/L JRC + Z2 profile JRC).
4. Agent walks E0/E1/E2 (screensaver may be switched off, U15; RAM floor 6 GB for tiny clouds, U26).
5. Translations of all new strings to 25 locales (U1).
6. E5c (FS target 1.5, Barton caps, Goodman-Bray multi-block toppling U46, required force), E3f/E3g GUI, E5d.
7. trimesh/manifold3d swaps with equality tests (U2).
8. E4 (both, U9), E6, E7.

## Still open
- U11, U17, U18, U30, U31, U50, U51, U58-U62, U64, U65. Next free U number: U67.
