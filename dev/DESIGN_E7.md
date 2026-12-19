# E7 Bolt support design (session s70)

SPEC §3 E7; answers U30/U31 (catalogue, prices, design load), U44 (gamma 27), U96 (toe toppling force from the
real bolt position). Catalogue research: `dev/DESIGN_E7_catalogue.md` (s10). Conventions as DESIGN_E5: x East,
y North, z Up, m, kN, kPa, deg; plunge positive down; force on the block = bolt tension along the drill
direction (head on the free face, anchor in stable rock).

## Slices

- **E7a numerics (s70)**: `bolt_catalogue.py` (load, merge, design load, quote text), `bolt_design.py`
  (direction, count, length, pattern, choice, Goodman-Bray toe bolts), tests `tests/test_bolt_*.py`. No GUI.
- **E7b GUI + exports (later)**: "Support" tab (U-answers: price entry / override saved to the user file),
  per-volume table (bolts, total length, cost), CSV + one DXF of bolt polylines (layer per block status),
  agent walk.

## 1. Catalogue (`bolt_catalogue.py`)

- Shipped file `data/bolt_catalogue.csv` (SPEC columns + `notes`). User file `%APPDATA%\DSE\bolt_catalogue_user.csv`
  (same folder as `settings.json`, gui_config._settings_path), never written by an update.
- Key of a bar = (type, maker, diameter_mm). Shipped rows with the same key: the newest `date` wins (U31; ISO
  dates compare as text). Then user rows: non-empty user cells override the shipped row with the same key; new
  keys are added (U30).
- Price status per row: `user` (user file), `indicative` (shipped price, with its `source_url` and `date`, U30),
  `none`.
- Design load P_d = f x yield, f = 0.7 by default (U31 "safety factor x yield"; 70 % of the bolt capacity as the
  installed working tension: Hoek, Practical Rock Engineering 2007 [PRE], "Rockbolts and cables" p. 3, PDF p. 290;
  own choice to confirm **U171**). Rows without yield are not used for design.
- Quote request: plain-text e-mail draft per maker (bars, metres, ask for EUR unit price, delivery, validity).

## 2. Bolt design per block (`bolt_design.py`)

Input: the E5 row of `limit_equilibrium.solve_block` (status unstable / marginal, governs, T, crack, water method,
seismic), the block (E3 Block or convex Piece), its face strengths and the E5 parameters. Loads A are rebuilt with
the E5 functions (`loads`, `water_forces`, `seismic_vector`) and checked against the row FS.

1. **Direction.** Unconstrained optimum = direction of T* from `required_force` (minimum-norm active force; one
   plane: tan beta = tan phi / F*, Hoek & Bray 1981 ch. 7 via DESIGN_E5 5). Drilling limits: plunge in
   [plunge_min, plunge_max]. For a fixed sliding mode FS(t u) = F* needs t = b / (a.u) (DESIGN_E5 5): a.u is
   largest for the trend of a and is unimodal in plunge, so the constrained optimum keeps the trend of T* and
   clamps its plunge to the limits (own derivation). Defaults plunge 0..60 deg (no upward holes, so grout fills
   by gravity; own choice, to confirm **U173**).
2. **Force along the bolt.** t_req = smallest t with FS(A + t u) >= F*, by doubling + Brent root on the full
   E5 solver (sliding: `factor_of_safety`; toppling: `toppling_fs`; sliding+toppling: the lower, U46), so mode
   changes are handled. Hand check (one plane psi, horizontal bolt up-dip, c = 0):
   t = W (F sin psi - cos psi tan phi) / (F cos psi + sin psi tan phi).
3. **Count.** n_force = ceil(t_req / P_d) (n P_d >= t_req). Lock-off per bolt t_req / n <= P_d, FS after =
   FS(A + t_req u) = F* (bolts as active tensioned forces through the centroid, as E5 / U45). Not n P_d: a larger
   active force can push the block up-dip and lower FS (seen in the s70 test, FS 1.33 for 2 x 440 kN).
4. **Pattern.** On the largest free (GROUND) face the drill line enters: square grid in the face plane, spacing s
   from s_max down to s_min (21 steps); the first s whose valid heads number >= n_force is used, all its heads kept
   (so the spacing never exceeds s_max). A head is valid if its line leaves the block through a joint face (into
   stable rock), not through a free face. Defaults s_min 1 m, s_max 3 m (own choice, to confirm **U173**).
   No fit at s_min: option flagged "does not fit".
5. **Length.** L = (distance through the block along the line, head to exit on the joint face) + L_bond,
   L_bond = max(L_min, FS_b P_d / (pi d_hole tau_ult)) (ultimate capacity P = pi d L tau: Schroeder & Swanston
   1992, USDA PNW-GTR-297, eq. 1, PDF pp. 12-13). Default ultimate rock-grout bond tau_ult (user table by rock type):
   granite / basalt / dolomitic limestone 200 psi = 1379 kPa; soft limestone / slates / hard shales / sandstone
   100 psi = 690 kPa; soft shales 30 psi = 207 kPa; FS_b = 3; L_min = 5 ft = 1.52 m (Hubbell / Chance "Grouted
   rock anchors" tech sheet 2023, p. 2 table and notes 1, 5, 9, values from PTI + FHWA). d_hole = 2 x bar
   diameter (own choice). All to confirm **U172** (Littlejohn & Bruce 1975 / BS 8081 / FHWA-IF-99-015 Table 6
   not reachable this session: FHWA and ROSAP returned 403).
   **s85 (tasks 1e / 1f, user 2026-12-18):** L = L_free + L_bond with
   L_free = max(free_min, distance head -> rear joint face + free_margin), so the grout never starts inside the
   block and the bond lies at least free_margin into the rock mass behind it. Defaults free_min 0.5 m and
   free_margin 0.5 m are the user's values (no published source); both may be set to 0 (both 0 = s84 lengths).
6. **Choice.** Every catalogue row with a yield (filtered by a fixed diameter and/or type text if asked) is
   designed; options sorted by: fits, then least cost (priced rows first), then least total length.
   Goal "length" sorts by total length only.
7. **Toe of a Goodman-Bray column (U96).** L1 = height of the bolt head above the base plane of block 1 (normal
   distance), from the real bolt position; no default. T_toe for target F* = `goodman_bray` with tan phi / F*
   (and tan phi_s / F*), FS definition of G&B eq. 15 p. 222 (as `goodman_bray_fs`); n = ceil(T_toe width / P_d).

Outputs per option: n, trend / plunge, t_req, FS after, heads / ends (bolt polylines), lengths, total length,
cost (EUR, NaN without price), price status and source.

Skipped in E7a (named): bar-grout bond check, bolt shear (dowel) resistance, moments of the real bolt positions
in the toppling check (forces act through the centroid as E5), several free faces per block (largest only).

## 3. Package 1l-B: bolt modes, capacity checks, bolt kinds, design method (s88 design note; slice B-a coded s89, §3.7)

Tasks B1-B4 (dev/DESIGN_S82.md §1) + 1g; answers SPEC §5 "user 2026-12-19". Research: dev/research_s82/
A_bolting_blocks.md (A §n below). Code sources read s88 (text in %LOCALAPPDATA%\claude-dsepy-chain\src-cache\):
- **NTC 2018** (D.M. 17-01-2018, G.U. S.O. n. 8, 20-02-2018, ANCE copy): Tab. 6.2.I actions (A1: G1 unfav. 1.3,
  fav. 1.0; A2: G1 1.0), Tab. 6.2.II (M2: tan phi 1.25, c' 1.4), §6.6.2 anchors pull-out with A1+M1+R3,
  Tab. 6.6.I gamma_R 1.1 temporary / 1.2 permanent, Tab. 6.6.II xi_a1 / xi_a2 by number of test anchors
  (1: 1.5 / 1.5; 2: 1.4 / 1.3; >2: 1.3 / 1.2), Tab. 6.6.III xi_a3 / xi_a4 by number of investigation profiles
  (1: 1.80 / 1.80; 2: 1.75 / 1.70; 3: 1.70 / 1.65; 4: 1.65 / 1.60; >=5: 1.60 / 1.55), "no M factor on the ground
  in the analytical pull-out resistance (M1)"; steel gamma_s 1.15 for every steel (§4.1.2.1.1.3). Tab. 6.8.I
  gamma_R 1.1 (A2+M2+R2) is for fills and cut faces; natural slopes (§6.3) have no fixed factor.
- **EN 1997-1:2004** Annex A, tables as reproduced by GeoStru QuickEC7 help (images read s88): Table A.3 (A1: G unfav.
  1.35, fav. 1.0; A2: 1.0 / 1.0), Table A.4 (M2: tan phi' 1.25, c' 1.25), Table A.12 pre-stressed anchorages
  gamma_a;t / gamma_a;p = 1.1 / 1.1 (R1, R2, R4), 1.0 / 1.0 (R3). EN 1997-1:2004 gives no xi for a CALCULATED anchor
  resistance (it relies on EN 1537 tests).
- **France NF P94-282 / NF P94-270** (and TA 2020): paid standards, NOT read. Values to be given by the user (U202).

### 3.1 Bolt mode (B1)
`mode` = `passive` (default, every block) or `tensioned` (ticked per run, or per block in the table).
| | passive dowel | tensioned anchor |
|---|---|---|
| free length | max(free_min 0.5 m, rear joint + free_margin 0.5 m) (s85, user values) | max(3 m bar / 4.5 m strand, rear joint + 1.5 m) (NZGS 2023 §4.2.3 p. 11; PTI 15 ft; AASHTO / GEC 4 5 ft, A §1.2) |
| bond length | >= l_bond_min 1.52 m (Hubbell, s70) | 3 m <= L_b <= 10 m (NZGS p. 18, A §1.3) |
| lock-off | none (bolt carries t_req / n when the block moves) | t_req / n |
| steel limit, FS method | 0.7 x yield (U171) | 0.60 x ultimate (PTI via UFGS 31 68 13 §1.1.3.1 p. 9, B4) |
Values under a tensioned minimum are allowed with a "below code minimum" warning in the table and CSV.

### 3.2 Capacity of one bolt (B2)
R = min(R_steel, R_grout-bar, R_grout-rock), each in kN, for the bonded length L_b behind the rear joint:
- R_steel: as 3.1 (FS method) or f_yk A / gamma_s = yield / 1.15 (limit-state method; NTC §4.1.2.1.1.3).
- R_grout-bar = pi d_bar L_b tau_gb / FS_gb; tau_gb 2.0 MPa deformed bar / strand, 1.0 plain bar, 5.0 coarse
  threadbar (NZGS §5.4.1.7 p. 18); FS_gb 2 (= NZGS reduction factor 0.5). Hollow bar: d = outer diameter.
- R_grout-rock = pi d_hole L_b tau_gr / FS_gr (as s70, FS_gr 3, rock table BOND_ULT_KPA).
- L_b = smallest length with R >= the load it must carry (bond_for "bar" or "force", s80), then the minimum of 3.1.
- Stripping (SWedge F3), U203 answered: Support tick "grout the free length" per run. Ticked (default, passive):
  grout over the whole hole, the bond inside the block (head -> rear joint, tau_gr and tau_gb as above) is the
  stripping resistance and must also carry the bolt load. Unticked: 1e / 1f free length kept, the block can only
  slide off over the HEAD: check plate capacity column `plate_kN` (empty = not checked, note in the table).
  Tensioned anchors always keep the free length (3.1).

### 3.3 Design method (U188)
`method` = `FS` (today: target FS 1.5 on the block, factors of 3.1 / 3.2) or `limit state` with a preset:
| preset | block statics | bolt pull-out resistance R_d | steel |
|---|---|---|---|
| EN 1997-1 recommended | user picks the design approach (U204): DA1-C2 and DA3 = A2 + M2 (tan phi, c' / 1.25), FS_d >= 1.0; DA2 = A1 + M1, earth resistance / gamma_R;e (Table A.14, to read before coding) | R_k / gamma_a 1.1 (Table A.12: R1, R2, R4 all 1.1; R3 1.0) | yield / 1.15 |
| Italy NTC 2018 | A2 + M2 (tan phi / 1.25, c' / 1.4), FS_d >= gamma_R 1.1 (Tab. 6.8.I, editable; natural slopes §6.3 have no fixed value) | R_ak / gamma_R 1.1 temp / 1.2 perm, R_ak = R_a,c / xi_a3 with field "investigation profiles" (default 1 -> 1.80, Tab. 6.6.III), or R_a,m / xi_a1, xi_a2 with field "pull tests" (Tab. 6.6.II) | yield / 1.15 |
| France NF P94-282 / -270 | empty until the user provides the standards (U202) | idem | idem |
Every factor is editable; the preset only fills the fields. In limit-state mode the bolt force t_req is the force that
brings the FACTORED block (M2 strengths, A2 weight / water) to FS_d; n = ceil(t_req / R_d).

### 3.4 Bolt kinds (1g)
Catalogue new columns: `kind` (grouted_bar, resin_bar, hollow_bar, strand, split_set, swellex, expansion_shell),
`bond_kN_per_m` (friction kinds), `anchor_kN` (expansion shell), `plate_kN`, `permanent` (yes / no).
- grouted / resin / hollow bar / strand: 3.2. Strand: tensioned free length 4.5 m.
- split set / Swellex: no grout; R = min(steel break x load factor, q x L_beyond) beyond the rear joint and
  q x L_inside inside the block (stripping); whole length bonded (SWedge model, A §2). Defaults, indicative: Split Set
  SS-39 break 124.5 kN (Hoek PRE Table 1 p. 9); Swellex 98-245 kN/m medium-hard rock (Charette, A §2); offered only
  with the "temporary support" tick (U189).
- expansion shell: R = min(steel, anchor_kN) (user value, no default; Hoek PRE pp. 2-4: 17.3 mm rod, 80-90 kN);
  tensioned; temporary unless grouted (Hoek PRE p. 14).
Grout table (user-editable, saved next to the user catalogue): cement (UCS 40 MPa, tau_gb 2.0 MPa, NZGS) and resin
(tau_gb from maker data sheets, flagged "maker value"; to be read in the coding session, U205).

### 3.5 Report note (B3)
plunge_min stays 0 deg. A bolt flatter than 10 deg gets the note "hole flatter than ~5-10 deg: use a grout tube
(fill from the bottom of the hole) or resin" (A §5, unverified range, user decision 2026-12-19).

### 3.6 Slices
B-a numerics (bolt_design, bolt_catalogue, catalogue rows, tests on hand-worked cases); B-b Support window fields
(mode, grout-the-free-length tick, method + preset + DA / profiles / pull-test fields, temporary tick, grout table) + CSV columns + walk_e7b_support rerun.

### 3.7 Slice B-a as built (s89; answers SPEC §5 's89')
- `bolt_design`: `steel_limit`, `bond_per_m`, `per_bolt` (free / bond lengths, steel, beyond, inside = stripping, R),
  `preset` + `PRESETS` (EN DA1-C2, DA2*, DA3, Italy NTC 2018, France empty), `factored_props` (M2; Barton-Bandis
  through the new `gamma_tanphi` / `gamma_c` keys of `limit_equilibrium._strength`), `GROUT` (cement NZGS, resin maker
  value 8.80 MPa), `passive_direction`, `design_support(per_block=)`. New BOLT_DEFAULTS keys: mode, statics,
  grout_free, share, temporary, method, tensioned_factor, t_free_min_bar / _strand, t_free_margin, t_bond_min / _max,
  fs_gb, grout_table, shell_length, gamma_tanphi, gamma_c, fs_d, gamma_a, xi, gamma_s.
- **3.2a Load share** (user: offer the options of the literature): `share="equal"`: n min(R_i) >= t_req (each anchor
  verified alone, EN 1537 / NZGS; default, U209 own choice) or `"sum"`: sum R_i >= t_req (SWedge). Tensioned: equal.
  The spacing loop goes smaller until the share rule holds ("does not fit: bolt capacity too low" otherwise).
- **Passive statics (U206)**: sliding FS = (R(A + T) + D(A) - D(A + T)) / D(A) (planar: Hoek PRE passive form,
  T cos theta on the resisting side); toppling_fs unchanged (it already sums every resisting moment). Passive optimum
  direction: plunge searched in the drilling limits (trend of T* kept); planar optimum bolt at phi to the plane, t =
  W (F sin psi - cos psi tan phi) cos phi (tested). At FS_d = 1 (DA1-C2 / DA3 factored strengths) passive = active.
- Friction kinds: steel = 0.7 x break (no yield), bond = row bond_kN_per_m as given (U207), whole length bonded (free
  = through, stripping = q through + plate). Expansion shell: always tensioned, beyond = anchor_kN / f_rock (U208),
  bond length shell_length 0.3 m (own choice, to confirm **U210**). Bars without a yield are skipped (as s74).
- Limit state: blocks are taken from the E5 rows (unstable / marginal at target 1.5); a block that meets FS_d
  without bolts gets an ok option with n 0. Shortcut: E5-stable blocks are not re-checked with factored strengths
  (Italy c / 1.4 can drop an FS 1.5 block under 1.1 with cohesion); upgrade with B-b if the user wants it.
- B3: options with plunge < 10 deg carry the grout-tube note. Catalogue: columns kind, bond_kN_per_m, anchor_kN,
  plate_kN, permanent (kind guessed from the type text when empty); 3 Split Set rows (Hoek PRE Table 1 p. 9; 16.3
  kN/m = 4 t per 2.4 m tube, Charette 2009). Swellex: no row (Epiroc sheet refused robots; values only secondary).
- CSV (support_volumes): + kind, mode, method, share, target_FS, capacity_kN, strip_min_kN.
- Left for B-b: Support window fields, per-block mode tick, grout table editor, walk_e7b_support rerun, locales.

### 3.8 Slice B-b as built (s90; answers SPEC §5 's90')
- `gui_support`: frame 'Bolt mode and design method': mode, share, method radios; grout_free / temporary ticks;
  preset combobox (bolt_design.PRESETS) + 'Investigation profiles (Italy)' + 'Fill from preset' (`preset_values`;
  France -> info box, fields unchanged); 6 factor entries (>= 1; FS_d > 0); grout-bar bond entries cement /
  cement threadbar / resin (> 0 kPa, session values like the other fields: shortcut, not saved to a file next to the
  user catalogue; upgrade if the user wants them kept between CloudCompare sessions). Field 'Expansion shell anchored
  length (m)' (U210 answer, default 0.3, > 0).
- Per-block mode (B1): result rows keyed by block id; 'Tensioned anchor for selected blocks (on / off)' toggles the
  ids for the next Design (kept per cloud); new result column 'Mode'.
- Limit state re-checks the E5-stable (removable) blocks with the factored strengths (user 2026-12-19, replaces
  the §3.7 shortcut): bolt direction = le.required_force on the factored block for FS_d (shortcut: sliding T*;
  toppling moments carry no strength factor); blocks that pass unbolted are left out of the table.
- Option / CSV: + grout_free, preset, gamma_tanphi, gamma_c, gamma_a, xi, gamma_s (empty in FS mode).
