# DSEPy-plus dev sessions (newest on top; user-facing changes also go to ../CHANGELOG.md "Unreleased")

## s5 (2026-12-17, worktree): E1 numerics: `facet_export.py` (points mesh = 2.5D Delaunay in the facet plane, triangles trimmed when an edge > 3 × median Delaunay edge, U20 own choice; planar mesh = DSEPy's polygon or convex hull; metrics as SPEC E1; own ASCII DXF R12 writer, 3DFACE + XDATA app DSEPY on every face, U21; one CSV per run). Tests `tests/test_facet_export.py` 9 passed, 1 skipped (10/10 with ezdxf in a throwaway folder; ezdxf audit 0 errors). Real CloudCompare smoke failed at `import scipy` (U22); same smoke ok in .venv with a pycc stand-in. Commits 840787b 1f63844.
## s6 (2026-12-17, worktree): `dev/DESIGN_U8.md`, U8 literature + software review. Proposal (own choice, to confirm): Barton-Bandis peak law, JRC from Barton's amplitude/length (a/L) with noise-corrected peak-to-valley; user inputs φr, JCS, optional waviness i per set; σn from block weight; Mohr-Coulomb stays default until U23-U25. Equations from secondary sources, marked [V] (check in the originals before coding). Commit 4892a04. Merged with s5 in 7661627; full suite 41 passed, 1 skipped.
## s8: docs for s5/s6.
## s4: docs for s2/s3; inbox: U7 confirmed by the user.
## s3 (2026-12-17, worktree): tests/synthetic.py (slope + 3 sets, wedge, toppling column, key block) with known answers, 12 tests; U3 datasets (Ouray downloaded with DSE results; Mittagong found). Commit 8e2c1d4. Merged in 15cdf50; full suite 32 passed.
## s2 (2026-12-17, worktree): E0 items 1, 2, 4: CC Python deps installed (user site, --break-system-packages, U14); headless smoke bench passes (tests/smoke); walk helper + baseline walk written, not run (screensaver on for 50 min, U15). Commits a0745a8 a65135c a31aca9.
- s1b (2026-12-17): user answers U3, U4, U7, U8, U12, U13 recorded in SPEC §5 (U2 analysis given, still open); remotes point to GuyChalert/DSEPy only; CloudCompare 2.14.0 installed (FINDINGS §2).
## s1 (2026-12-17)
- Forked `adririquelme/DSEPy` to `GuyChalert/DSEPy`, branch `dsepy-plus` off upstream `54b7abc`.
- Added `dev/SPEC.md` (user request verbatim + packages E0-E7 + U1-U13), `CLAUDE.md`, dev docs.
- `.venv` (Python 3.13, requirements.txt + pytest): baseline 20 passed.
