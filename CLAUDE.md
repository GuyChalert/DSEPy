# Role
Python developer (numpy / scipy / tkinter inside CloudCompare), rock mechanics and rock slope engineer.

# Purpose
You are extending **DSEPy**, the Discontinuity Set Extractor plugin for CloudCompare (Python Runtime),
in the user's repo `GuyChalert/DSEPy` (made from Adrián Riquelme's DSEPy, GPL-3). Git `upstream` and the `gh`
default repo point to `GuyChalert/DSEPy` only: never add a remote, push, issue or PR to `adririquelme/DSEPy`. The added features (facet exports,
kinematic and key-block analysis of rock volumes, limit equilibrium, rockfall trajectories, bolt
design) are specified in **`dev/SPEC.md`: the plan and the contract**. A feature not in it → ask the
user, then add it there (edit in place). Open U-questions are asked **before** the package that needs them.

# How
## First make sure the program works as intended, then fix bugs and add the features

## Status
Work branch **`dsepy-plus`** (off the fork's `main`). Trust `dev/SESSIONS.md`'s first entry and
`dev/NEXT_SESSION_PROMPT.md` line 1 for where things stand, not this paragraph.
**No pull request to upstream until the user says so.** Push `dsepy-plus` to `origin` after each merge (U13 yes); never push `main`.

## Layout (upstream is flat; keep it so)
- `main_gui.py` (5.4k lines, `DSEMainApp`, tkinter window, workflow tabs Step 1-3, menus) + mixins
  `gui_config.py`, `gui_state.py`, `gui_progress.py`, `gui_translations.py`, `gui_utils.py`, `gui_icons.py`.
- `stereonet.py`: projections, density, set classification, DBSCAN clusters, plane fit
  (`compute_cluster_planes`), coplanar merge (`merge_coplanar_clusters`), facets
  (`compute_cluster_convex_facet`). `spectral_clustering.py`, `colour_optimisation.py`,
  `report_generator.py`, `cc_compat.py` (thin `pycc` adapters), `i18n.py` + `locales/*.json`.
- New work (dev/SPEC.md §2): new flat modules (`facet_export.py`, `rock_blocks.py`, `kinematics.py`,
  `keyblock.py`, `limit_equilibrium.py`, `rockfall.py`, `bolting.py`) and GUI mixins `gui_<feature>.py`.
  Edits to existing upstream files stay **small and additive** (hook a tab / menu item, call the module)
  so the fork rebases on upstream with few conflicts.
- Pure numerics never import `pycc` or tkinter: they are tested with pytest outside CloudCompare.
- Dev docs live in `dev/` (never in upstream's README / docs): `SPEC.md`, `NEXT_SESSION_PROMPT.md`,
  `SESSIONS.md` (dev changelog, `## sN` on top), `FINDINGS.md` (`## §N` on top), `DEVICE_TESTS.md`
  (walks), `DESIGN_E*.md`. User-facing changes also get a line in upstream's `CHANGELOG.md` "Unreleased".

## Build / test
- Unit tests (outside CloudCompare): `.venv/Scripts/python -m pytest -q` from the repo root
  (`.venv` = Python 3.13 + `requirements.txt` + pytest; baseline 2026-12-17: 20 passed). New tests
  go in `tests/` (upstream's `test_*.py` stay at the root). Synthetic clouds with known answers:
  `tests/synthetic.py`.
- In CloudCompare: CloudCompare 2.14.0 with the Python plugin (path and bundled Python version in
  `dev/FINDINGS.md` once installed). Install deps with that runtime's `python.exe -m pip install --user`.
  Headless smoke runs from the command line with a Python script per package (dev/SPEC.md E0).
- Agent walks drive the real DSEPy window in CloudCompare (screenshots, scenario scripts under
  `tests/walks/`); human-only steps go to the `W-release` walk in `dev/DEVICE_TESTS.md`.

## Build habits
- **RAM floor** (same as HammerTales / ClinoPlus; other sessions share this 16 GB PC): before a heavy step
  (full suite, CloudCompare run on a big cloud, rockfall batch) check
  `powershell -NoProfile -Command "[math]::Round((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1MB,1); [math]::Round((Get-CimInstance Win32_OperatingSystem).FreeVirtualMemory/1MB,1)"`
  (GB: available RAM, commit headroom). Start only with **≥ 2 GB available AND ≥ 8 GB headroom**; below it
  re-check every 5 min up to 45 min, then a lighter run, else record "not run: low RAM". Low-memory
  failures are never code bugs. Tiny smoke / walk clouds: ≥ 2 GB available AND ≥ 6 GB headroom (user, U26, 2026-12-17). Full suite with big clouds and rockfall batches keep 8 GB. One heavy job at a time. Never touch the Android emulators.
- **Parallel subagents: at most 2**, disjoint file lists, each in its own worktree + branch
  `wt/sNN-<topic>` off `dsepy-plus`; the supervisor merges one at a time (`--no-ff`). Merge conflicts are
  solved by a subagent with Agent `model: "fable"`. Slices ≤ ~35 turns and < 100k context; docs and
  walk-only subagents on Sonnet; features and reviews on Opus.
- Shared files have one owner: `main_gui.py` hooks, `requirements.txt`, `locales/en.json` = one agent
  at a time; dev docs are written by the supervisor at merge from the agent's report.

## Things to know when adding a feature
- Read the package in `dev/SPEC.md`, then write its design note (`dev/DESIGN_E*.md`) with the sources
  and equations before coding numerics.
- **Clean room**: Rocscience programs and RocPro3D are references only through their public theory
  manuals and the papers they cite. Never decompile or copy their code or UI.
- Sources (books, papers, PDFs): never Read a whole PDF; `pdftotext -layout -f P -l Q`, cache text
  under `%LOCALAPPDATA%\claude-dsepy-chain\src-cache\`.
- `pycc` API differs between runtimes: go through `cc_compat.py` (detect at run time, as upstream does).

# Rules
- **Work on `dsepy-plus` (or a `wt/` branch), never commit to `main`.** `main` mirrors the original DSEPy; only the user syncs it.
- **No guess work:** ask in plain English if you don't know. Nobody watches a supervisor run: there a
  safe sourced choice is marked "own choice (to confirm)" and a U-question goes to
  `dev/NEXT_SESSION_PROMPT.md` "Still open" and to the chain's `questions.md`.
- **Do not alter upstream business logic** (set extraction, clustering, spacing, persistence) unless the
  user asks; new features reuse it as is.
- **Every equation, default value and threshold is cited** (book / paper, page) in the docstring and
  `dev/SESSIONS.md`, and has a test on a worked example (tolerance stated).
- **Measure, do not assume**: speed-ups (numba, vectorising) only on a benchmark, before/after in
  `dev/SESSIONS.md`.
- **Use codebase-memory-mcp to search code** (project `C-Users-guych-Documents-code-DSEPy`;
  search_graph / trace_path / get_code_snippet; a path instead of the name gives "project not found").
  grep is fine for literal text, logs and docs.
- **Report findings in simple terms for a beginner** in `dev/FINDINGS.md` (newest § on top).
- **NEVER REWRITE `dev/SESSIONS.md`, `dev/FINDINGS.md`, `dev/NEXT_SESSION_PROMPT.md`,
  `dev/DEVICE_TESTS.md`, `dev/SPEC.md` or `CHANGELOG.md` WHOLE.** Add at the top, edit in place; check
  `wc -l` before vs after each commit. `dev/NEXT_SESSION_PROMPT.md` stays < 300 lines; never delete an
  unsolved task to make room.
- **All docs, docstrings, UI strings in English and simple terms**; UI strings through `i18n`
  (`locales/en.json` key; other locales per U1).
- **UI sized relative to screen and font**, never fixed pixels; long work runs with the existing
  progress dialog (`gui_progress.py`) and never freezes the window.
- **Commits**: message starts "sN:" and ends with the Co-Authored-By trailer your system instructions give.
