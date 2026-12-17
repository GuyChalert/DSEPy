START HERE: read `dev/SPEC.md` §0, §2 and §5, then the top entries of `dev/SESSIONS.md`; next package = E3d kinematics (s22, running), then review-and-fix, E5b, E3e ...; E0-E2 done except agent walks (U15, U26).

## Last run
- s2-s4 (2026-12-17): CC Python deps + headless smoke bench (`tests/smoke`) + walk helper (baseline walk not run, U15); `tests/synthetic.py` + Ouray data (U3).
- s4 docs: FINDINGS §3-§4, U14-U19 in SPEC §5, U7 confirmed by the user.
- s5-s8 (2026-12-17): E1 numerics `facet_export.py` + tests; `dev/DESIGN_U8.md` friction-from-roughness review (U23-U25); s8 docs.
- s7-s11 (2026-12-17): U22 solved (CC isolated Python, `tests/smoke/_userpath.py`); E1 GUI hook (Tools > Export Facets) + walk written, not run; bolt catalogue `data/bolt_catalogue.csv` (E7, U30-U31).
- s11 docs; merged in 5f9f7af, full suite 44 passed, 1 skipped.
- s12-s13 (2026-12-17): review fixes (degenerate cluster, label, CCWalk PID; U32-U34); E2 persistence facet export + walk written, not run (U35-U36).
- s14-s15: E3 design `dev/DESIGN_E3.md` (U38-U41); merged 30dad8c, full suite 51 passed, 1 skipped; s15 docs.
- s16-s21: E3a-E3c rock-block geometry (`rock_blocks.py`), E5 design + E5a `limit_equilibrium.py` (U42-U51); merged 6aeefcf, full suite 90 passed, 1 skipped; s21 docs.

## Queue
1. E3d kinematics (s22, running).
2. Review-and-fix over 5f9f7af..HEAD.
3. E5b water, E3e pipeline, E5c, E3f/E3g GUI, E5d.
4. Walks E0-E2 when the desktop is free (U15, U26).
5. E4, E6, E7.

## Still open
- U1, U2, U5, U6, U9, U10, U11, U14, U15, U17, U18, U19, U20, U21, U23-U36, U38-U51 open (U7 confirmed, U22 solved): see `dev/SPEC.md` §5. Next free U number: U52 (U37 unused).
