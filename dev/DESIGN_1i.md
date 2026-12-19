# DESIGN 1i: rockfall ground zones (s91)

Task 1i (dev/NEXT_SESSION_PROMPT.md queue), answers SPEC §5 's90e' and 's91'. Replaces "one material for the
whole mesh" (U146). Rockfall core: rockfall.py (DESIGN_E6); the core already takes a material list and a
per-triangle material index `mesh["mat"]` (E6b), only index 0 was ever used.

Sources (read, cached in %LOCALAPPDATA%/claude-dsepy-chain/src-cache):
- **[R3D]** Dorren L., *Rockyfor3D Revealed*, Nature Analytics, Nov 2026 ed. (s82/r3d_manual.pdf): p. 6 rapid
  rule table, p. 13 roughness rasters rg70 / rg20 / rg10, Table 3.3 p. 14 soil types, eqs. 5.6-5.18 pp. 28-30
  (read on the rendered pages: the text layer garbles them), Annex III pp. 43-45 examples.
- **[RCT]** Rocscience, RocFall help "Coefficient of Restitution Table" (web page, downloaded 2026-12-19,
  rows in s91/rocfall_cor_table.txt; each row names its own reference). The RocFall3 help ("Define Materials")
  has no value table: a RocFall3 lumped-mass material = Rn, Rt, friction angle.
- **[RF3-V]** RocFall3 verification manual p. 15: friction angle 30 deg (today's default).

## 1. Ground classes (tables)

Two tables, user's choice per run (s90e). Each class row: index, name, Rn, Rn_sd, Rt, Rt_sd, phi, phi_sd, theta_r,
and for Rockyfor3D rows also rn_pm (uniform +-fraction per rebound) and rg = (rg70, rg20, rg10) m.
Friction angle phi = 30 deg on every row ([RF3-V] p. 15; s91 answer), editable per class.

### 1.1 Rockyfor3D soil types ([R3D] Table 3.3 p. 14; index = soil type, so a Rockyfor3D soiltype map is reused as is)

| idx | ground | Rn mean (range) | Annex III roughness rg70 / rg20 / rg10 (m) | Rt for law option 3 ([RCT] row) |
|---|---|---|---|---|
| 0 | river, swamp, material a rock penetrates completely | 0 (0) | 100 / 100 / 100 (forced stop, p. 13) | 0 |
| 1 | fine soil, depth > 100 cm | 0.23 (0.21-0.25) | 0 / 0 / 0 | 0.80 Hoek "Soft soil, some vegetation" |
| 2 | fine soil < 100 cm, or sand / gravel mix in the valley | 0.28 (0.25-0.31) | 0 / 0 / 0 (no example, own) | 0.815 P&B 1989 "Soft soil slope with little vegetation" (mid 0.80-0.83) |
| 3 | scree < 10 cm, medium compact soil with small rock fragments, forest road | 0.33 (0.30-0.36) | 0 / 0.05 / 0.05 | 0.85 Norway user row "Gravel road" |
| 4 | talus > 10 cm, compact soil with large rock fragments | 0.38 (0.34-0.42) | 0.10 / 0.15 / 0.20 | 0.82 Hoek "Talus cover" |
| 5 | bedrock with thin weathered material or soil cover | 0.43 (0.39-0.47) | 0 / 0.05 / 0.10 | 0.85 Hoek "Bedrock outcrops with hard surface" |
| 6 | bedrock | 0.53 (0.48-0.58) | 0 / 0 / 0.05 | 0.99 Hoek "Clean hard bedrock" |
| 7 | asphalt road | 0.35 (0.32-0.39) | 0 / 0 / 0 | 0.90 Hoek "Asphalt roadway" |

- Rn: mean, varied **uniformly +-10 % at each rebound** ([R3D] p. 28, below eq. 5.9) -> rn_pm 0.10, Rn_sd 0.
- Roughness defaults (s91 answer, user's choice): (a) **Annex III**: per soil type the per-column median of
  the Annex III photo examples (pp. 43-45; soil type 4 has 5 examples, 3 has 3; soil type 2 none -> 0, own);
  flagged "example value, map in the field". (b) **Rapid rule** ([R3D] p. 6) for the ground outside the drawn
  zones, low or medium roughness:

  | slope | soil type | low rg70 / rg20 / rg10 | medium rg70 / rg20 / rg10 |
  |---|---|---|---|
  | source area | 6 | 0 / 0 / 0 | 0 / 0 / 0 |
  | > 38 deg | 5 | 0.05 / 0.05 / 0.1 | 0.05 / 0.1 / 0.1 |
  | 32-38 | 4 | 0.05 / 0.1 / 0.2 | 0.1 / 0.2 / 0.3 |
  | 20-32 | 3 | 0.05 / 0.1 / 0.15 | 0.1 / 0.15 / 0.25 |
  | 10-20 | 2 | 0 / 0 / 0.1 | 0 / 0.1 / 0.1 |
  | < 10 | 1 | 0 / 0 / 0 | 0 / 0 / 0 |

  "Source area" = steeper than beta = 55 c^-0.075 deg ([R3D] eq. 2.2 p. 6, c = cell size m); own reading
  **U215**: c = the ground mesh smoothing size (voxel), slope = the triangle's dip; drawn zones keep their class.
- Rt column (law option 3 only): own mapping **U217** of each soil type to the closest [RCT] Hoek / Pfeiffer &
  Bowen row, Rt_sd 0.04 (the [RCT] RocFall-3 user rows give sd 0.04 on these Hoek values).
- Unzoned triangles (no rapid rule): default class 5 (own **U216**, the nearest meaning of today's default
  "bedrock outcrop").

### 1.2 RocFall table ([RCT])

- **Short list** (default): today's 8 MATERIALS_DEFAULT rows unchanged (Hoek, Robotham) + "weathered rock"
  (Takamatsu user row 0.47 / 0.55, sd 0.30 / 0.23), "blockfield" (Norway user row 0.50 / 0.70, sd 0.06),
  "gravel road" (Norway 0.35 / 0.85, sd 0.04), "concrete" (Takamatsu 0.48 / 0.53, sd 0.19 / 0.17). Index =
  row number from 1; 0 = the default class.
- **Library**: every [RCT] row in data/rocfall_restitution.csv (name, Rn/Rt min, max, mean, sd, verification,
  location, reference; merged cells filled down). Rows given as min-max: mean = mid-range, sd = range / 4
  (own **U218**: +-2 sd spans the range). Rows with only Rn or only Rt (Pfeiffer & Higgins 1990) stay in the CSV,
  hidden in the picker.
- Rn and Rt drawn once per run (normal, +-3 sd, today's DESIGN_E6 §2.6).

## 2. Rebound law (s91 answer: three options with the Rockyfor3D table, user's choice)

1. **"rockyfor3d"**: full Rockyfor3D rebound, below. 2. **"pb1989" + Rt from roughness**: Rt of eq. 5.12
(with Dp) replaces the table Rt inside today's Pfeiffer & Bowen law (f(F), SF). 3. **"pb1989" + table Rt**
(column of §1.1). With the RocFall table: "pb1989" (default) or "constant" as today.
Rockyfor3D rows always draw Rn per rebound (rn_pm).

Rockyfor3D rebound ([R3D] §5.3 pp. 27-30), block = sphere of diameter d = 2r, mass M (kg), I = 2/5 M r^2:
- **Slope tilt**: the slope angle at the rebound is lowered uniformly at random by up to 4 deg (p. 30): the
  normal is rotated toward vertical about the strike by U(0, 4 deg) (replaces theta_r in this law).
- **Penetration** (Pichler et al. 2005; eqs. 5.6-5.11): Ri = 55e9 Rn^7 Pa; Ie = V^2 M / (Ri d^3), V = impact
  speed; rho_soil = max(1000, 1200 ln Rn + 3300); N = M / (rho_soil d^3 B 0.5); k = 1.207, B = 1.2.
  Dp/d = sqrt((1 + k pi/4N) / (1 + Ie/N) 4k/pi Ie) (5.7); if that exceeds k, Dp/d = 2/pi N ln((1 + Ie/N) /
  (1 + k pi / 4N)) + k (5.6). Dp <= r (p. 28). Rn = 0 -> no rebound (stop).
- **Rt** = 1 / (1 + (MOH + Dp) / R) (5.12), MOH = rg70 / rg20 / rg10 with probability 0.7 / 0.2 / 0.1, then
  Rt x U(0.9, 1.1) (p. 29), capped at 1.
- **Tangential** (5.13): Vt2 = sqrt(R^2 (I w1^2 + M Vt1^2) Rt / (I + M R^2)), along t1 = incoming tangential
  direction. **Normal** (5.14): Vn2 = -Vn1 Rn / (1 + (Vn1 / 9.144)^2) (today's rn_scaling).
- **Spin** (5.15): w2 = min(Vt2 / R, w1 + 2 (Vt1 - Vt2) / (5R)) about t2 = n x t1, w1 = w.t2; cap (5.17)
  9278 M^(-1/3) pi/180 rad/s (5.16's 12480 is for flat blocks; a lumped mass is a sphere). Spin about n and t1
  kept (own: Rockyfor3D is written in the fall plane).
- **Energy cap** (5.18): if TOTdev > 55 deg, KE_out / KE_in <= -0.01 TOTdev + 1.3, all components scaled by the
  same factor. TOTdev = 3D angle between incoming and outgoing velocity (Noël et al. 2022, ESurf 10:1141, Fig. 2 +
  Eq. 17, read s91), ratio after / before (their COR_v = |v2| / |v1|, Eq. 10). **U214** (to confirm): the fit of
  Noël et al. 2023a (Landslides 20) was not read (HAL / Springer blocked); a near-perpendicular bounce (TOTdev
  >= 130 deg) keeps no energy. User s91b: the rule is optional (tick box, on by default). Own guard **U219**: a rebound never gains energy (eq. 5.15 with strong back-spin can).
- Not taken: tree impacts, random lateral deviation (Table 5.1: the 3D mesh gives the lateral direction),
  "rolling = short rebounds" (DSEPy keeps its sliding phase with phi).

## 3. Zones on the ground mesh (s90e answer: both, user's choice)

- **Polylines**: every closed ccPolyline in CloudCompare's DB tree whose name is a class name of the active table
  (case-insensitive) or starts with its index ("4", "4 talus"). Polygon test of each triangle centroid in the
  ground mesh's best-fit plane (the plane the mesh was triangulated in, so each centroid maps once; on a gentle
  slope = plan view). Nested / overlapping polygons: the smallest area wins (a road inside a talus zone).
  Own choice **U216**. Names that match no class: listed in the log, ignored.
- **Scalar field**: an integer field of the ground cloud, value = class index; each triangle takes the value of
  the cloud point nearest its centroid (mesh vertices are voxel means, not cloud points; replaces DESIGN_E6 §1.4's
  vertex majority). Values not in the table -> default class, counted in the log.
- **Outside**: default class, or (Rockyfor3D table) the rapid rule by slope.
- Output: CloudCompare field "Rockfall ground class" on the ground mesh vertices (class of the nearest triangle
  centroid), log line per class (triangles, area m^2); run CSV column stop_class; rockfall_params.json holds the
  table, the law and the zone source.

## 4. Slices

- **1i-a numerics** (ground_zones.py + rockfall.py): tables, library CSV, zone assignment (polygons, field,
  rapid), Rockyfor3D penetration / Rt / rebound law, per-rebound draws, stop_class. Tests below.
- **1i-b GUI**: Rockfall window Ground frame: table, law, Rt source, zones source (none / polylines / field +
  field name), outside rule, "Classes..." dialog (editable rows, RocFall "Library..." picker); 25 locales.
- **1i-c pycc**: read closed polylines (vertices) and the field; class field on the mesh. Walk walk_e6d_rockfall step.

Tests (1i-a): Annex III medians and rapid bands by slope; eq. 2.2 at c = 0.5 m (57.9 deg); polygon nested
(smallest wins) and tilted-plane projection; field nearest point; Dp hand values (both branches, cap r);
Rt hand value of 5.12; Rockyfor3D impact: normal 5.14, tangential 5.13, spin min / cap, energy cap at TOTdev 90 deg
(KE ratio <= 0.4); soil type 0 stops the rock; a rock crossing bedrock -> soil bounces lower on the soil;
energy never grows (all laws).
