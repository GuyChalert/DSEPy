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
