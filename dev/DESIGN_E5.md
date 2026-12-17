# DESIGN_E5 - mechanical stability by limit equilibrium (module `limit_equilibrium.py`)

Status: design note (SPEC §3 E5, and the force hook of E7), s18, before code. Items marked **own choice
(to confirm)** wait for U44-U47 (and U10, U25 already open).
Sources: **[V]** = page not seen by me; check before the number goes into a docstring. Books I could not open:
Hoek & Bray 1981, Wyllie & Mah 2004, Goodman & Shi 1985, Warburton 1981, Goodman & Bray 1976, Priest 1993,
Low 1997. What I could open (cache `src-cache\s18\`, notes in `notes.txt`; clean room = public Rocscience
manuals, only their published problem data and results):
- **[RPv]** RocPlane Verification Manual (Rocscience 2022, 68 p.).
- **[RPt]** RocPlane Theory Manual "Factor of Safety Calculations, Planar Failures" (17 p.).
- **[SWv]** SWedge Verification Manual (66 p.). **[SWt]** SWedge Theory Manual "Tetrahedral Wedges" (22 p.).
- **[PRE]** Hoek E., Practical Rock Engineering (2007 ed., public PDF on rocscience.com), chapter
  "A slope stability problem in Hong Kong", chapter pp. 4-15 (PDF pp. 115-126), eqs. (1)-(11) pp. 5-6.
- **[RTv]** RocTopple Verification Manual (62 p.), only for the multi-block test pointer.

Conventions as DESIGN_E3 (x East, y North, z Up, metres, degrees; kN, kPa, kN/m³). Face normal `m_i` = unit
normal pointing INTO the block (E3 `Block.faces[k]["m"]`). Lines (trend, plunge), plunge positive down.
All forces are vectors through the block centroid (force equilibrium only, no moment equilibrium: [PRE]
p. 7; [SWt] §6 p. 20). Pure numpy (+ scipy.optimize only in one fallback); no pycc, no tkinter.

## 1. Inputs (from E3 / E4)

Per block (E3 `Block` dict, unchanged): `faces` (label, polygon, m, area, free), `volume`, `centroid`, `sets`,
`mode`/`mechanisms` from `kinematics.mode_analysis`, `ignored`. Per plane: `phi_deg`, `c_kpa` and the U8
inputs (`phi_r`, `JRC`, `JCS`) through `kinematics.friction(face, sigma_n)` (§4). E5 runs on every block that
is kinematically unstable and not ignored (SPEC E5), and on demand on all blocks (stable ones get FS too).

## 2. Loads (all as vectors; their sum is the **active resultant** `A`)

| Load | Vector | Source |
|---|---|---|
| Weight | `W = γ V (0,0,-1)` | [SWt] §2.1.1 p. 6; [PRE] eq. 3 p. 5 |
| Seismic (pseudo-static) | `E = k_h γV ĥ + k_v γV (0,0,±1)` | [SWt] §2.1.5 p. 10; [PRE] eq. 1 (αW, horizontal) p. 5; [RPt] §2.3 p. 14 |
| Water on joint face i | `U_i = P_i m_i`, `P_i = ∫ u dA` (pushes the block off the face) | [SWt] §2.1.4 p. 7 ("inward normal") |
| External / bolt (E7 hook) | `T` (sum of user vectors, kN) | [SWt] §2.1.2, §2.1.6 pp. 6, 10; [RPt] §2.4 p. 15 |

- **Unit weight** γ: default **26 kN/m³**, own choice (to confirm, U44). Source: Priest example (γ = 26)
  in [SWv] Problem 6 p. 34; [PRE] uses 27 (granite, table p. 7). γ_w = **9.81 kN/m³** (fresh water).
- **Seismic**: `k_h`, `k_v` user values, default 0 (off). Direction: user trend, or **most unfavourable**
  (default when k_h > 0): the horizontal azimuth and the sign of `k_v` that give the lowest FS. Search: FS on 72
  azimuths (5°) × 2 signs, then golden-section refine ±5° (own choice, to confirm U44; ~150 solves of 3×3
  systems per block). [PRE] eq. 1 puts αW horizontal out of the slope; Wyllie & Mah 2004 §6.5.4 [V] note the
  worst direction of a free pseudo-static force is not horizontal: we stay horizontal + vertical (codes give
  k_h, k_v separately) and record the azimuth used (CSV `seismic_trend`).
- **Water**, fill ratio `r ∈ [0, 1]` (0 = dry, default), three methods (own choice, to confirm U44):
  1. `"constant"`: user mean pressure per set / face, `P_i = u_i A_i` ([SWt] p. 7 "Constant"; used by the
     Priest tests [SWv] P6-P7).
  2. `"hoek_bray"` (default when the block is a recognised planar or two-joint wedge block):
     - Planar, no tension crack: `H_w = r H`, triangle with peak at mid height:
       `U = γ_w H_w² / (4 sin ψ_p)` per metre ([PRE] eq. 4 p. 5; [RPt] §2.1.2 eq. 19 p. 10). In 3D: on the
       base polygon u is a tent function along dip (0 at toe and at the top of the wetted length, peak
       `½ γ_w H_w` at mid wetted length), integrated exactly.
     - Planar with tension crack (back joint face): `z_w = r z`, `U = ½ γ_w z_w A`, `V = ½ γ_w z_w²`
       ([PRE] eqs. 10-11 p. 6; [RPt] §2.1.3 p. 11). In 3D: hydrostatic on the back face below its water
       line; on the base linear from `γ_w z_w` at the back-face edge to 0 at the toe line.
     - Wedge (two joints, tetrahedral or with crack): pressure 0 on every edge on the slope or upper face,
       peak at the midpoint of the line of intersection, `u_max = ½ γ_w H_w`, pyramid on each face:
       `P_i = u_max A_i / 3` ([SWt] p. 8, after Hoek & Bray 1981 ch. 8 [V]). Fill scaling of H_w: [SWt]
       p. 8 prints an `r`-dependent factor I could not read in the text layer: **[V]**, check on the page
       image in slice E5a before coding.
  3. `"hydrostatic"` (generic polyhedra, > 2 joint faces): horizontal water table at
     `z_w = z_toe + r (z_top - z_toe)` (lowest / highest block vertex), `u = γ_w max(0, z_w - z)` on joint
     faces only, 0 on free faces; exact integral of a linear field over the clipped polygon. Conservative:
     for the planar no-crack case it gives twice the Hoek-Bray U (`γ_w H²/(2 sin ψ_p)`); logged per block as
     `water_method`.
- Ponded water on the slope face ([RPt] §2.1.1, [SWt] p. 7): not in E5 v1 (skipped, listed in §8).

## 3. Factor of safety per mode (vector limit equilibrium)

Mode from `kinematics.mode_analysis(block, r=A)` (DESIGN_E3 §3.2; Goodman & Shi 1985 [V]; Warburton 1981 [V];
same three steps in [SWt] §3 pp. 13-15). Contact face areas `A_i` = E3 face polygon areas.
- **Lifting / falling** (`A·m_i ≥ 0` for all contact faces): FS = 0 (no support), as [SWt] §6.2 p. 20
  (lifting FS uses passive support only; E5 has none).
- **Single-face sliding on i**: `N_i = -A·m_i` (> 0); `s = unit(A + N_i m_i)`; driving `D = |A + N_i m_i|`.
  `FS = (c_i A_i + N_i tan φ_i) / D`. In 2D this is exactly [PRE] eqs. 1 and 5 p. 5-6 and [RPt] eqs. 26-30
  pp. 15-17 (N, S of the failure plane); test T1 checks it.
- **Double-face sliding on i, j** (Hoek & Bray 1981 vector method, ch. 8 / app. [V]; [SWt] §3.2.4 p. 15,
  §4.4 p. 16-17): `s = ± unit(m_i × m_j)` with `s·A > 0`; `N_i`, `N_j` solve the 2×2 system
  `(A + N_i m_i + N_j m_j)·m_i = (…)·m_j = 0` restricted to the plane ⊥ s, i.e. with `G = [m_i m_j]`
  (3×2), `[N_i, N_j] = -(Pᵀ G)⁻¹ Pᵀ A` with `P` = basis of the plane ⊥ s. `D = A·s`.
  `FS = (c_i A_i + c_j A_j + N_i tan φ_i + N_j tan φ_j) / D` ([SWt] §5.3, §6.3 pp. 19-21: resisting force
  `τ_i A_i` along -s, cosine term = 1 because s lies in both faces).
- Effective stress: water forces are inside `A`, so `N_i` are effective normal forces (matches [SWv] P6 p. 37:
  `c_1 A_1 + N_1 tan φ_1 + c_2 A_2 + N_2 tan φ_2 = 1.337 MN`, reported resisting force).
- A block with `N_i < 0` on a face at the limit belongs to the other mode; the mode test decides, the FS
  formula never sees a negative N (assert).
- **Stable / unstable** label: FS < 1 → unstable; FS ≥ target `F*` → stable; between → "marginal" (own choice,
  to confirm U45).

### 3.1 Planar 2D helper (tests and the quick slope check)
`planar_fs_2d(H, psi_f, psi_p, c, phi, gamma, gamma_w, z=None, zw=0, Hw=0, alpha=0, T=0, theta=0)` = [PRE]
eqs. 1-11 pp. 5-6 verbatim (W, A, U, V, crack depth `z = H(1 - sqrt(cot ψ_f tan ψ_p))` eq. 6 = minimum-FS
crack depth for a dry slope, Hoek & Bray 1974 via [PRE] p. 7). The 3D solver on a 1 m extruded prism (side
faces vertical, parallel to s, so N = 0 on them) must equal it (test T1b).

### 3.2 Toppling of one block (U7, U41; mechanisms `toppling`, `sliding+toppling`)
Pivot = down-slope edge of the base contact polygon (E3 §3.3). Moments of every load about the edge axis
`ê` (unit, through edge point `e0`): `M(F) = ((G - e0) × F)·ê`, sign chosen so that weight on a stable
block gives a resisting (positive) moment. **Own choice (to confirm, U46)**:
`FS_topple = Σ resisting moments / Σ overturning moments` (Wyllie & Mah 2004 ch. 9 block toppling [V];
Hoek & Bray 1981 ch. 10 [V]). Rectangular block b × h on dip ψ, weight only: `FS_topple = (b/h) / tan ψ`
(own derivation: arms b/2 · cos ψ and h/2 · sin ψ), = 1 exactly on the U7 chart line b/h = tan ψ.
Reported FS for `sliding+toppling` = min(FS_slide, FS_topple), `mechanism` says which one governs.
**Goodman-Bray 1976 multi-block toppling** (columns on a stepped base, force transfer between columns,
[RTv] Problem 1 = Goodman & Bray 1976 Example 1, p. 222): needs an ordered row of E3 blocks; **not in E5 v1**
(U46), slice E5e only if the user wants it.

## 4. Friction hook (U8, U25)

`phi, c = kinematics.friction(face, sigma_n)` (DESIGN_E3 §4), with `sigma_n = N_i / A_i` (effective,
kPa; [SWt] §5.1 p. 18). Mohr-Coulomb: `τ = c + σ_n tan φ` ([SWt] §5.2.1 p. 18). Barton-Bandis:
`τ = σ_n tan(φ_r + JRC log10(JCS/σ_n))` ([SWt] §5.2.2 p. 19; Barton & Choubey 1977 [V], DESIGN_U8 §2).
- **No iteration is needed for FS.** In the vector method `N_i` comes from equilibrium normal to `s` and does
  not depend on the strength (§3; [SWt] computes N first, §4, then strength, §5). So FS = Σ τ_i(σ_i) A_i / D
  is direct for any law. This corrects DESIGN_U8 §7.4 ("iterate for wedges"): iteration is needed only for
  the **required force** (§5), where T changes N.
- Caps (U25, open): `σ_n ≤ 0` → τ = 0; `σ_n > 0` but tiny → angle capped at φ_r + 50° …70° (Barton & Choubey
  1977 [V] suggest arctan(τ/σ_n) ≤ 70°): own choice 70° total until U25 is answered; flag `jcs_ratio_out`
  when JCS/σ_n > 1000 or < 1 (own choice). Stored per face: `sigma_n`, `phi_eff = atan(τ/σ_n)`.

## 5. Required force to reach the target FS `F*` (and its direction)

Target `F*`: SPEC default **1.0** (U10 open; [PRE] p. 12 uses 1.5 for long-term design; [RPv] P7 1.5).
Convention **own choice (to confirm, U45)**: the force is **active** (part of `A`: it changes N and D),
like [SWt] §2.1.6 active bolts and [RPt] §2.4 "active" and [PRE] eq. 5 (`T cos θ tan φ` in the
numerator, `-T sin θ` in the denominator). A passive convention (force only adds resistance) is the E7
option, same code with a flag.

**Closed form (fixed mode).** For a fixed mode `s` is fixed (double face) or can be kept fixed (single face,
see below), and N, D are linear in T: `N_i(T) = N_i⁰ + n_i·T`, `D(T) = D⁰ + s·T`
(single face `n_i = -m_i`; double face `n_i` = rows of `-(PᵀG)⁻¹Pᵀ`). With Mohr-Coulomb, `FS(T) = F*` is
one linear equation `a·T = b`:
```text
a = Σ tan φ_i n_i - F* s          b = F* D⁰ - Σ c_i A_i - Σ tan φ_i N_i⁰  = D⁰ (F* - FS⁰)
T* = b a / |a|²   (minimum-norm solution)       |T*| = b / |a|      direction = a / |a|
```
(own derivation, to confirm U45; minimum norm of a linear constraint.) Single face: `|a|² = F*² + tan² φ`,
so T* lies in the plane (s, m), pushes into the plane and up-dip, at angle β below the up-dip direction with
**tan β = tan φ / F*** (for F* = 1: β = φ, the Hoek & Bray optimum anchor angle, Hoek & Bray 1981 ch. 7 [V],
Wyllie & Mah 2004 §6.5 [V]; in [PRE] eq. 5 notation θ from the normal, tan θ = F*/tan φ). Its tangential
part `< D⁰`, so `s` is unchanged and the linear form is exact. Passive convention: `tan β = tan φ`
independent of F* (own derivation). FS⁰ ≥ F* → T* = 0.
- **Mode changes.** Compute T* for every candidate mode (single on each contact face, double on each pair,
  ≤ k + k(k-1)/2 for k contact faces), keep the smallest one whose `mode_analysis(A + T*)` returns that same
  mode. If none is self-consistent (T* crosses a mode boundary), fallback: `scipy.optimize.minimize`
  (SLSQP, min |T|² s.t. FS(T) ≥ F*, FS from the full solver) started from the smallest candidate (own
  choice, to confirm U45). Lifting blocks are covered: their sliding-mode candidates give the force that
  presses them back on the faces.
- **Barton-Bandis.** Fixed point: φ_tan,i = tangent friction angle at σ_n,i(T); c_tan,i = its intercept;
  closed form; update σ_n; stop at |ΔT| < 1e-3 |T| or 20 rounds (own choice), else SLSQP.
- **Toppling.** T through G; needed moment `ΔM = F* M_over - M_res`; minimum force
  `|T| = ΔM / |r⊥|`, direction `ê × r⊥` (sign to resist), `r⊥` = component of `G - e0` normal to ê.
  `sliding+toppling`: SLSQP with both constraints, started from the larger of the two closed forms.
- Output: `required_force_kN = |T*|`, `force_trend/plunge` of `T*/|T*|` (plunge > 0 = pointing down, the
  usual bolt into the slope). E7 projects this onto bolts (direction, drilling limits, count).
- Check: Sau Mau Ping no crack (§6 T1), F* = 1.5: β = 25.02°, |T*| = 7.533 MN/m (own computation with
  [PRE] eq. 1 data; for the report table, not a published number).

## 6. Test plan (`tests/test_limit_equilibrium.py`, pure numpy; no CloudCompare)

Tolerance: closed-form ports 1e-6 relative against my own evaluation, published values to their printed
digits (stated per test). Geometry built with `rock_blocks` (E3) or a small `tests/synthetic.py` helper.
- **T1 Sau Mau Ping, Hong Kong** ([PRE] eqs. 1-11 pp. 5-6; data [RPv] P1 pp. 5-9): H = 60 m, ψ_f = 50°,
  ψ_p = 35°, upper face 0°, γ = 27 kN/m³, γ_w = 10 kN/m³, c = 100 kPa, φ = 35°, α = 0.08.
  a) No crack, H_w = H: W = 28.6278 MN/m, A = 104.6068 m², U = 15.6910 MN/m, **FS = 0.8184254** (±5e-7).
  b) With crack: z = 14.0092 m, W = 24.8439, A = 80.1826, z_w = 0.9 z = 12.608 m → **FS = 1.0654738**
     (±5e-7). Note: [RPv] p. 9 prints `z_w = 16.6082` and U = 4.4932, V = 0.6280 (these are z_w = 0.8 z
     and give FS 1.1024); only z_w = 0.9 z reproduces its FS 1.0654738 (own check, `src-cache\s18\notes.txt`).
  c) 3D: same slopes as an extruded 1 m prism through `rock_blocks` → vector solver = a) and b) (1e-6).
- **T2 Watts & West 1985** ([RPv] P8 pp. 45-48): ψ_f = 85°, H = 95 ft, ψ_p = 45°, upper 0°, dry, no crack,
  γ = 0.18192 t/ft³; (c, φ) = (0, 20°), (1.1025 t/ft², 20°), (2.2051 t/ft², 35°) → **FS = 0.364, 0.644,
  1.260** (±0.0005; my evaluation: 0.36397, 0.64361, 1.25951 = RocPlane's printed values).
- **T3 Priest 1993 wedge, double-face** ([SWv] P6 pp. 34-37): J1 47/203 (c = 10 kPa, φ = 40°), J2 52/287
  (c = 20 kPa, φ = 35°), upper 5/225, slope 60/230, no crack, wedge height 6.7978 m (V = 45.20 m³),
  γ = 26 kN/m³, constant water u = 5 / 15 kPa, external 180 kN at 168/70. Published: V = 45.201 m³,
  A_1 = 41.147, A_2 = 20.428 m², N_1 = 407, N_2 = 251 kN, D = 893 kN, **FS = 1.4966**, mode "joints 1&2".
  Tolerance: areas, V 1e-3 relative; N, D ±1 kN (printed to 1 kN); FS ±0.001.
- **T4 Priest 1993 wedge, single-face** ([SWv] P7 pp. 38-41): J1 74/065 (c = 15 kPa, φ = 32°), J2 41/186
  (c = 5 kPa, φ = 40°), bench 11/122, slope 65/134, V = 81.74 m³ (height 6.8471 m), γ = 25 kN/m³, u = 25 /
  15 kPa. Published: N_1 = 0, N_2 = 793 kN, D = 1117 kN, **FS = 0.8493**, mode "sliding on joint 2". The
  table columns are scrambled in the PDF text layer: **[V]** check the orientations on the page image first.
- **T5 Kliche 1999 planar + bolt** ([RPv] P7 pp. 40-43): published FS 1.22233 unbolted, 1.50059 with a
  111 t/m bolt; tests the external/bolt force path. Input table garbled in the text layer: **[V]** before use.
- **T6 Priest 1993 planar with crack** ([RPv] P6 pp. 35-38): FS 1.049 (RocPlane 1.04898); same **[V]**.
- **T7 Hoek & Bray 1981 wedge "comprehensive solution" with water** (ch. 8 / app. 2 [V]) and Wyllie & Mah
  2004 ch. 6-7 worked examples [V]: books not reachable here; slice E5a tries a library / public copy. Until
  then T3-T4 are the wedge checks (two independent published SWedge runs).
- **T8 Analytical**: optimum bolt angle tan β = tan φ / F* (grid over φ, F*: the closed form equals a brute
  1° search ±0.5°); FS(T*) = F* to 1e-9 for random tetrahedra; T* = 0 when FS⁰ ≥ F*; mode-change fallback on a
  wedge whose T* would lift one face.
- **T9 Toppling**: rectangular block b/h × ψ grid: FS_topple = (b/h)/tan ψ (1e-9), sign change exactly on the
  U7 chart line; required moment force gives FS_topple = F* (1e-9).
- **T10 Seismic worst direction**: planar block, single plane: the found azimuth = dip direction of the
  base ±0.5°; FS(k_h) matches [PRE] eq. 1 with α = k_h (1e-6).
- **T11 Barton-Bandis**: FS equals a hand computation on T1a geometry with JRC 10, JCS 50 MPa, φ_r 30°
  (no iteration, 1e-9); required-force fixed point converges (< 20 rounds) and FS(T*) = F* ± 1e-6.
- **T12 Water methods**: hydrostatic integral of a linear field on a clipped polygon vs a 1e5-point Monte Carlo
  (1e-3); "hoek_bray" planar = [PRE] eqs. 4, 10, 11 (1e-9); pyramid U_i = u_max A_i / 3 (1e-9).

## 7. Module `limit_equilibrium.py` (pure numpy; scipy.optimize only in the fallback)

```text
loads(block, gamma=26.0, gamma_w=9.81, water=None, seismic=None, external=()) -> dict(W, E, U (per face), T, A)
water_forces(block, method="hoek_bray"|"hydrostatic"|"constant", fill=0.0, pressures=None, gamma_w=9.81) -> (k,) P_i
seismic_vector(weight, kh, kv=0.0, trend=None) -> (3,)       # trend None = worst case (found by solve_block)
solve_mode(block, A, mode) -> dict(N (k,), s, D)            # §3 single / double / lifting
strength(block, N, friction=kinematics.friction) -> dict(tau, sigma_n, phi_eff, R)   # §4
factor_of_safety(block, A, friction=...) -> dict(FS, mode, faces, s, N, D, R, sigma_n, phi_eff)
toppling_fs(block, A) -> dict(FS_topple, pivot_edge, M_res, M_over)
required_force(block, A, target=1.0, convention="active", friction=...) -> dict(T (3,), magnitude, trend, plunge, mode)
planar_fs_2d(H, psi_f, psi_p, c, phi, gamma, gamma_w, z=None, zw=0.0, Hw=0.0, alpha=0.0, T=0.0, theta=0.0) -> float
solve_block(block, params) -> row dict                       # everything above for one block
analyse_stability(blocks, params, progress=None) -> list[row]   # skips ignored; progress + cancel as stereonet
```
`params` = dict(gamma, gamma_w, water_method, fill, pressures_by_set, kh, kv, seismic_trend, target, convention).
Reuses `kinematics.mode_analysis`, `kinematics.friction`, `rock_blocks` face data; no new dependency.

**Outputs.**
- CSV (`write_csv` of `facet_export`): SPEC columns `id, sets, volume, weight, mechanism, FS,
  required_force_kN, force_trend, force_plunge` + `status, mode_faces, FS_topple, N_kN (per face, ";"),
  sigma_n_kPa, phi_eff_deg, water_method, fill, kh, kv, seismic_trend, target_FS` (own choice, U47).
- DXF of volumes: one file, each block as closed 3DFACE triangles (fan of each face polygon) through
  `facet_export.write_facet_dxf`; layers `E5_STABLE`, `E5_MARGINAL`, `E5_UNSTABLE` (SPEC: layer per status),
  XDATA id / FS / force. Filter: all (default), only stable, only unstable (SPEC E5).
- Scalar fields on the cloud (pycc adapter of `gui_kinematics`, points carry E3's "Block id"): `E5 FS`,
  `E5 required force (kN)`; NaN outside blocks.

**GUI hook** (own choice, to confirm U47): a "Stability" section at the bottom of the E3 "Kinematics" tab
(`gui_kinematics.py`), not a new tab: inputs γ, water method + fill ratio (+ per-set pressure in the
right-click menu next to φ / c), k_h, k_v, seismic direction (worst / trend), target FS, convention;
button "Compute FS"; the block table gains FS, status, required force, trend/plunge columns; export buttons
CSV / DXF with the stable/unstable filter; result kept in `self.kinematics_result` for E4 / E7. en.json keys
only (U1). `main_gui.py` untouched (the Kinematics tab hook already exists by then).

## 8. Slices (~35 turns each, in order)
1. **E5a solver core**: verify the [V] items that tests need (SWedge p. 8 fill factor, P7 orientations on
   the page images, Kliche and Priest planar tables), `planar_fs_2d`, `loads` (weight, seismic, constant
   water, external), `solve_mode`, `factor_of_safety` (MC); tests T1a-b, T2, T3, T4, T10. Needs E3d
   (`mode_analysis`) merged, else a local copy of the mode test with a TODO to swap.
2. **E5b water + 3D checks**: `water_forces` (hoek_bray planar / wedge, hydrostatic), polygon integrals,
   T1c (extruded prism through `rock_blocks`), T5, T6, T12.
3. **E5c required force + toppling**: `required_force` (closed form, candidate modes, SLSQP fallback),
   `toppling_fs`, T8, T9; Barton-Bandis path and caps, T11.
4. **E5d pipeline + GUI**: `solve_block`, `analyse_stability`, CSV, DXF, scalar fields, Stability section in
   the Kinematics tab, en.json, Ouray slow run (report only), agent walk.
5. (optional, U46) **E5e Goodman-Bray multi-block toppling** with [RTv] P1 (Goodman & Bray 1976 Ex. 1).

## 9. Risks
- **Unverified pages**: Hoek & Bray 1981 and Wyllie & Mah 2004 examples not reached (T7); wedge checks rest
  on Priest via [SWv]. Some [RPv]/[SWv] tables are scrambled in the text layer (T4-T6): read page images.
- **Water model on general polyhedra** has no published reference; the hydrostatic default is conservative
  (2× Hoek-Bray U on a planar block). Results on E3 blocks with > 2 joint faces are labelled `hydrostatic`.
- **Mode ambiguity** near mode boundaries (A almost in a face): FS jumps; the mode test tolerance of E3
  decides; logged. Required force across a mode boundary needs the SLSQP fallback (rare, slower).
- Force-only equilibrium (no moments) for sliding, as [PRE] p. 7 and [SWt] p. 20: tall blocks are covered by
  the separate toppling FS only.
- Barton-Bandis at very low σ_n (small blocks) gives large φ_eff: caps (U25) change FS a lot.
- Cohesion on the full face area overstates strength on finite facets glued at 95 % coverage (U39).

## 10. U-questions
- **U44** Loads defaults: γ = 26 kN/m³, γ_w = 9.81; water dry by default with fill ratio r; method
  "hoek_bray" on planar / two-joint wedge blocks, generic "hydrostatic" (horizontal table, 0 on free faces)
  on other blocks, "constant" pressures by set as an option; seismic off by default, worst horizontal
  azimuth + worst k_v sign when on (5° search + refine)?
- **U45** Required force: active convention (force enters N and D; passive = E7 option), minimum-norm
  closed form per mode (tan β = tan φ / F* on one plane), SLSQP only when the mode changes; status
  "marginal" for 1 ≤ FS < F*?
- **U46** Toppling: FS_topple = resisting / overturning moments about the down-slope base edge (= (b/h)/tan ψ
  for a rectangular block), FS of sliding+toppling = the lower one; Goodman-Bray multi-block toppling left
  out of E5 v1 (optional slice E5e)?
- **U47** GUI and outputs: a "Stability" section inside the Kinematics tab (no new tab), extra CSV columns
  (status, mode faces, N, σ_n, φ_eff, load case), one DXF with layers E5_STABLE / E5_MARGINAL / E5_UNSTABLE?
