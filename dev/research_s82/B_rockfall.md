# s82 research B: rockfall module of DSEPy (tasks 1c, 1i, 1j, 1k a-f)

Date 2026-12-18. Web and literature review, no code changed. Clean room: Rocscience and RocPro3D were used only
through public help pages, theory manuals and verification manuals.

How sure each number is:
- **[seen]** means the number was read on the source page in this session or in the s24 cache.
- **UNVERIFIED** means it came from memory or a search-engine snippet only. Do not put it in a docstring before checking it.
- **own** means my own choice, with no published value behind it.

Raw notes with more detail: `research_s82\notes_A_ground.md`, `notes_B_shape_src_frag.md`,
`notes_C_outputs_protection.md`, `notes_D_physics_dem.md`. Cached sources: `src-cache\s82\` and `src-cache\s24\`.

Main sources used:
- **[R3D]** Dorren L., *Rockyfor3D Revealed (Manual)*, Nature Analytics, Nov 2026 edition, 49 p. (`s82\rf3d_manual.pdf/.txt`). This is the successor of the ecorisQ "Rockyfor3D (v5.2) revealed" (2015); the v5.2 edition itself was not obtained.
- **[RAMMS]** WSL/SLF, *RAMMS::ROCKFALL User Manual* v1.7, Sept 2022.
- **[RF3-LM]** RocFall3 Lumped Mass Basic Physics theory manual; **[RF3-V]** RocFall3 verification manual; RocFall3 online help (s24 cache and web).
- **[RF2-S]** Stevens W., 1998, *RocFall: a tool for probabilistic analysis...*, MSc thesis, University of Toronto (public Rocscience PDF).
- **[VOL]** Volkwein et al. 2011, NHESS 11:2617-2651 (`s24\volkwein2011.pdf`).
- **[GRW03]** Guzzetti, Reichenbach & Wieczorek 2003, NHESS 3:491 (STONE at Yosemite).
- **[CA03]** Crosta & Agliardi 2003, NHESS 3:407 (STONE hazard vector).
- **[CA04]** Crosta & Agliardi 2004, NHESS 4:583 (effect of DEM resolution).
- **[PR09]** Peila & Ronco 2009, NHESS 9:1291 (ETAG 027 design).
- **[J05]** Jaboyedoff et al. 2005, NHESS 5:621 (Swiss intensity-frequency diagram).
- **[CAV21]** Caviezel et al. 2021, Nat. Commun. 12:5546 (effect of rock shape).
- **[GILI22]** Gili et al. 2022, Landslides 19:1009-1029 (fragmentation tests).
- **[MAT20]** Matas et al. 2020, Slope Stability 2020 (ACG) pp. 1141-1146 (RockGIS).
- **[COR18]** Corominas, Matas & Ruiz-Carulla 2018, GeoHazards 7.
- **[DOR22]** Dorren et al. 2022, nhess-2022-32 (reach probability).

Not obtained (everything about them is UNVERIFIED): the RocPro3D documentation (the public site has no technical text), CRSP-3D (FHWA-CFL/TD-12-007 was blocked), the Pfeiffer & Bowen 1989 original, the STONE 2002 paper's table, Richards 1988, Azzoni 1995, Asteriou 2012, Ferrari 2013, Leine 2014, Lu 2019, Trajec3D (Basson 2012), Glover 2015, HY-STONE papers, the EAD 340059 and UNI 11211-4:2018 texts (paywalled), and Lambert & Bourrier 2013.

---

## 1. Ground zones and rebound parameters

### 1.1 Published values per ground class

**RocFall 2D help, "Coefficient of Restitution Table"** [seen, s24; already in `rockfall.MATERIALS_DEFAULT`]. Values are Rn / Rt:

| class | Rn / Rt | source quoted |
|---|---|---|
| clean hard bedrock | 0.53 / 0.99 | Hoek |
| bedrock outcrop | 0.35 / 0.85 | Hoek; Pfeiffer & Bowen 1989 give 0.33-0.37 / 0.83-0.87 |
| talus | 0.32 / 0.82 | |
| talus with vegetation | 0.32 / 0.80 | |
| soft soil | 0.30 / 0.80 | |
| asphalt | 0.40 / 0.90 | |
| limestone face | 0.315 / 0.712 | Robotham 1995 |
| vegetated limestone scree | 0.251 / 0.489 | Robotham 1995 |

**Rockyfor3D** [R3D] Table 3.3 p. 14 [seen]. Soil types 0-7 with mean Rn (range). Each value is re-drawn ±10 % at every rebound.

| type | ground | Rn mean (range) |
|---|---|---|
| 0 | river, swamp | 0 (block stops) |
| 1 | fine soil deeper than 100 cm | 0.23 (0.21-0.25) |
| 2 | fine soil under 100 cm, or sand / gravel | 0.28 (0.25-0.31) |
| 3 | scree under 10 cm, or forest road | 0.33 (0.30-0.36) |
| 4 | talus over 10 cm | 0.38 (0.34-0.42) |
| 5 | bedrock with a thin weathered cover | 0.43 (0.39-0.47) |
| 6 | bedrock | 0.53 (0.48-0.58) |
| 7 | asphalt | 0.35 (0.32-0.39) |

More Rockyfor3D rules from [R3D]:
- **Roughness.** It is given as three rasters rg70, rg20 and rg10 [R3D] p. 13 [seen]. Each holds the mean obstacle height MOH (m) met in 70 %, 20 % and 10 % of rebounds inside a field-mapped polygon. A value of 100 forces a stop. Roughness acts only through Rt, Eq. 5.12: `Rt = 1/(1 + (MOH + Dp)/R)`, where Dp is the penetration depth (Pichler 2005) and R is the block radius. The terrain itself is not made rough.
- **Normal rebound.** Eq. 5.14, p. 29 [seen]: `Vn2 = -Vn1·Rn / (1 + (Vn1/9.144)²)`, "following Pfeiffer and Bowen (1989)". 9.144 m/s is 30 ft/s.
- **Slope tilt.** The slope angle at a rebound is lowered at random by at most 4° (p. 30) [seen].
- **"Rapid" mode** (p. 7) [seen] picks the soil type from slope alone: 5 / 4 / 3 / 2 / 1 for slopes above 38°, 32-38°, 20-32°, 10-20° and below 10°.

**RAMMS::ROCKFALL** [RAMMS] Table 3.2 p. 34 [seen]. RAMMS is a rigid-body code with a slip-dependent friction law, so it has no Rn or Rt. Its terrain classes are shown here only for the class names and their order.

| class | mu_min | mu_max | beta | kappa | drag Cv |
|---|---|---|---|---|---|
| Extra soft | 0.2 | 2 | 50 | 1 | 0.9 |
| Soft | 0.25 | 2 | 100 | 1.25 | 0.8 |
| Medium soft | 0.3 | 2 | 125 | 1.5 | 0.7 |
| Medium | 0.35 | 2 | 150 | 2 | 0.6 |
| Medium hard | 0.4 | 2 | 175 | 2.5 | 0.5 |
| Hard | 0.55 | 2 | 185 | 3 | 0.4 |
| Extra hard | 0.8 | 2 | 200 | 4 | 0.3 |
| Snow | 0.1 | 0.35 | 150 | 2 | 0.7 |

Bare rock is "hard" or "extra hard", and bigger rocks should get softer classes (Table 3.3 p. 35) [seen].

**STONE.** These codes use a rolling-friction coefficient tan φ.
- [GRW03] Table 2 (Yosemite) [seen], values are rolling friction / Rn % / Rt %:
  - bedrock 0.30 / 65 / 80
  - talus 0.70 / 35 / 55
  - alluvium 0.85 / 15 / 20
  - debris-flow deposit 0.65 / 30 / 50
  - landslide scar 0.20 / 65 / 80
- [CA03] Tables 2-3 [seen] give 30 lithology × land-cover classes, as en / et / tan φ. Examples:
  - bare outcrop 0.50 / 0.75 / 0.45
  - bare limestone 0.65 / 0.85 / 0.40
  - bare talus 0.35 / 0.65 / 0.60
  - forested glacial deposit 0.20 / 0.40 / 0.60
- Crosta & Agliardi 2004 used en 0.35, et 0.75 and tan φr 0.4 (p. 6) [seen].
- The GRASS r.stone defaults are stop speed 3.0 m/s and start speed 1.0 m/s [seen on the GRASS manual page]. [GRW03] used a 1.5 m/s stop speed and a 4 m/s start speed.

**Range of Rn reported.** The RocFall thesis [RF2-S] p. 13 [seen] gives "typical" Rn 0.3-0.5 and Rt 0.8-0.95. Field tests sometimes report Rn above 1 (Ferrari, Giani & Apuani 2013, mean 1.78; UNVERIFIED snippet). These are kinetic coefficients measured at the centre of mass of spinning blocks; they are not the input of a Pfeiffer & Bowen law.

**What Volkwein says** ([VOL] §4.3.2-4.3.5, pp. 2626-2629) [seen]:
- Coefficients depend on the code, the block size, the DEM and the site.
- Blocks larger than the debris roll and travel further.
- Values must be drawn at random and calibrated; a table is only a starting point.

### 1.2 How the programs store zones

| program | how zones are stored | source |
|---|---|---|
| Rockyfor3D | one raster per parameter (soiltype, rg70, rg20, rg10), same grid as the DEM; field polygons are rasterised by the user | [R3D] p. 11 [seen] |
| RAMMS | polygon shapefiles, one terrain class per polygon, plus one global default class | [seen] |
| STONE | one ESRI ASCII grid each for Rn, Rt and friction | [GRW03] Table 3 [seen] |
| RocFall3 | materials assigned by drawing or importing polygons, or by selecting surfaces; lumped mass uses Rn, Rt and friction angle; rigid body uses Rn, dynamic friction and rolling friction | help snippets, UNVERIFIED in detail |
| RocPro3D | unknown | UNVERIFIED |

All of them export the zone geometry in the format it came in (raster or shapefile) plus the parameter table.

### Recommendation for DSEPy (1i)

**Mechanism.** Keep the design already in DESIGN_E6 §1.4: a zone id per triangle, taken as the majority of its vertices' integer scalar field.
- The user digitises zones in CloudCompare with a polyline or the segment tool. DSEPy writes the integer scalar field `rockfall zone` on the cloud by point-in-polygon in plan view.
- One editable table maps zone id to class name, Rn, Rt, φ, their spreads and θ_r.
- Zone 0 means "default material".
- Export: the zone scalar field on the ground mesh, the table as CSV/JSON next to the run CSV (already written), and optionally an ESRI ASCII "soiltype" grid so the zones can be reused in Rockyfor3D or GIS.

**Default table** (one consistent set; spreads ±10 % as in [R3D]):

| DSEPy class | Rn (range) [R3D] | Rt [RF-T Hoek/P&B] | tan φ (φ) STONE | θ_r (own, at most 4° as in [R3D]) |
|---|---|---|---|---|
| bedrock, hard rock | 0.53 (0.48-0.58) | 0.85 | 0.40 (22°) [CA03], range 0.30-0.45 | 2° |
| weathered rock / rock with thin cover | 0.43 (0.39-0.47) | 0.85 | 0.45 (24°) [CA03 bare outcrop] | 3° |
| talus / coarse scree (over 10 cm) | 0.38 (0.34-0.42) | 0.82 | 0.65 (33°) [GRW03 0.70, CA03 0.60] | 4° |
| fine scree (under 10 cm), gravel track | 0.33 (0.30-0.36) | 0.82 | 0.70 (35°) | 4° |
| hard / compact soil | 0.28 (0.25-0.31) | 0.80 | 0.75 (37°), own between talus and alluvium | 3° |
| loose / soft soil | 0.23 (0.21-0.25) | 0.80 | 0.85 (40°) [GRW03 alluvium] | 3° |
| forest / vegetated debris | 0.23-0.28 | 0.80 [RF-T talus with vegetation] | 0.60-0.85 [CA03 forested deposits] | 4° |
| asphalt road | 0.35 (0.32-0.39) | 0.90 | 0.40 (own, UNVERIFIED) | 0° |
| water / swamp | 0 (stop) | – | – | – |

Notes on this table:
- These Rn values are meant for use **with** the velocity scaling of Rn (Eq. 5.14, see §8 item 1).
- If DSEPy keeps a constant Rn, use the RocFall table instead: 0.35 for bedrock outcrop, 0.32 for talus, 0.30 for soil.
- The "forest" row only describes the ground. Trees (Rockyfor3D tree impacts) are out of scope.
- A per-class roughness MOH with `Rt = 1/(1+MOH/R)` (Rockyfor3D Eq. 5.12 without Dp) is the next step. It is the only published way to give Rt a block-size effect. Offer it later, optional.

**Open questions for the user:**
- (U) Should Rn scaling be on by default? I recommend yes, because Rockyfor3D and CRSP both use it.
- (U) Use the one φ column for both sliding and rolling?
- (U) Digitise zones in plan view (xy polygons) or on the 3D cloud (segment tool)?

---

## 2. Block shape in rebounds

**What the programs do:**
- **Lumped mass** (RocFall3 LM, STONE, DSEPy): a point. RocFall3: "If Analysis Method = Lump Mass, then rock Shapes cannot be defined" (help page rock-shapes) [seen].
- **Rockyfor3D** [R3D] §5.1 pp. 25-26 [seen]:
  - The user gives d1 ≤ d2 ≤ d3 and a shape: box, ellipsoid, sphere or disc (disc means the smallest dimension is at most 1/3 of the other two).
  - The block is always treated as a sphere for position and rebound. The rebound radius R is the mean of the two largest dimensions divided by 2.
  - Shape only enters through the moment of inertia I, about the shortest axis:
    - box: `I = M(d2²+d3²)/12`
    - ellipsoid: `I = M(d2²+d3²)/20`
    - sphere: `I = 2/5·M·R²`
    - disc: `I = M(d2+d3)²/32`
  - The maximum spin after a rebound is capped by shape (Eqs. 5.16-5.17, after [CAV21]): platy blocks, where one dimension is at most 50 % of both others, use the 12480 coefficient; other blocks use 9278. The mass exponent in the text extraction reads -1/3, while [CAV21] gives -0.44 and -0.37: check this.
  - "Explicit effects of the block form on the fall direction are not taken into account."
- **RocFall3 rigid body**: icospheres, the platonic solids, extruded polygons and boxes (help page) [seen]. It uses Newton-Euler dynamics with LCP contact ([RF3-RB] pp. 6-15, s24) [seen].
- **RAMMS**: real convex polyhedra from scans, non-smooth contact (Leine et al. 2014; UNVERIFIED details). RAMMS is the reference for shape effects.
- **CRSP-3D** offers sphere, cylinder and disc; **Trajec3D** uses polyhedra (both UNVERIFIED).

**Evidence that shape matters** [CAV21] [seen]:
- Real-scale tests used equant concrete blocks (EOTA111) and wheel-shaped ones (EOTA221), from 45 to 2670 kg.
- Wheel blocks spread further sideways as their mass grows (30° to 36°), while equant blocks narrow (32° to 13°).
- Wheel blocks jump higher: 9.8-11.1 m against 8.5 m.
- Energy lost per kg of block in soil impacts (-0.042 kJ/kg) does not depend on shape.
- Impact orientation (face, edge, corner) changes the rebound strongly ([VOL] p. 2628, citing Giani 1992 and Heidenreich 2004).

### Recommendation for DSEPy (1j option 1, "block shape in rebounds")
- **v1 (cheap, sourced, fits today's Pfeiffer & Bowen code):** copy Rockyfor3D.
  - Shape choice: sphere / box / ellipsoid / disc / "from the block".
  - Set `I = k·M·R²` with k from the formulas above, and use R = mean of the two largest dimensions / 2 for the rebound (Rt) and for the smoothing scale `s`.
  - For E3/E5 blocks (real polyhedra), "from the block" uses the block's own inertia tensor: take the largest principal moment, which is about the shortest axis, as Rockyfor3D does. Take d1-d3 from the extents along the principal axes.
  - Add the Caviezel spin cap ω_max(M, shape).
  - Cost: about 20 lines plus a test (a disc keeps more rotational energy than a sphere at the same Vt).
- **Label it honestly.** The tab should say that a lumped mass does not change direction with shape. Lateral spread of platy blocks is underestimated ([CAV21]: wheels set the maximum spread). Widen the roughness θ_r for discs only if the user calibrates it; no published factor was found.
- **Rigid body (E6e)** stays a later, separate package. Its benchmark data would be [RF3-V] §7 and [CAV21].
- **Open question:** none blocking. The default stays "sphere", so today's results do not change.

---

## 3. Source zones

**What the programs do:**
- **Rockyfor3D** [R3D] pp. 5-7, 12, 15 [seen]:
  - Source cells are the cells with a rock density (2000-3400 kg/m³). Each source cell has its own d1/d2/d3/blshape rasters.
  - Volume varies by 0 to ±50 %, uniform, with the same factor on all three dimensions.
  - The default is **100 simulations per source cell**. An optional "cliff area weighted" rule uses `N = ceil(0.5·N/cos(slope))` (Eq. 2.1).
  - Automatic sources are cells steeper than `β = 55·cellsize^-0.075` degrees (Eq. 2.2, after ARPA 2008): 52° at 2 m and 46° at 10 m.
  - Release is 0.5 m above the DEM, with vh = 0.5 m/s and vz = -0.5 m/s.
- **RocFall3**: point, line, plane and area seeders (uniform along a line or over an area). Velocity, mass, density and shape can be fixed values or statistical distributions (help, overview of seeders) [seen]. The number of rocks per seeder is not on that page.
- **STONE**: a raster of source cells with a number of blocks per cell [GRW03] [seen].
- **Choosing sources from slope**: Loye et al. 2009 (NHESS 9:1643) split the slope-angle distribution into Gaussians and take the "cliff" Gaussian (values UNVERIFIED).
- **Choosing sources from kinematics**: Matasci et al. 2018 (UNVERIFIED). DSEPy already has something better than any of these: real removable or unstable blocks from E3/E5.

### Recommendation for DSEPy (1k a + b)
- **(a) Sources by block class.** Tick boxes for removable / not removable and stable / marginal / unstable, built on `sources_from_blocks(include=...)`.
  - Default: unstable + marginal, plus removable blocks with no FS. This is today's behaviour.
  - Small change: a filter in the GUI and one test.
- **(b) Source zone.** The user digitises a polygon. Its seeds are placed uniformly by area on the ground-mesh triangles inside it (RocFall3 "area seeder").
  - Optional area weighting by 1/cos(slope), as in Rockyfor3D Eq. 2.1.
  - Typed-in block: volume (fixed, uniform ±%, or lognormal with median and spread), shape (§2), d1:d2:d3 ratios, density (default 2750 kg/m³ = 27 kN/m³ / g, same as E5).
  - Option "volume from E3 blocks in the zone": draw from the empirical volume list of the blocks whose centroid lies in the zone. Unique to DSEPy, cheap, and better than a guessed law.
  - Runs: a **number of seeds** (default 1 per m² of zone, own, capped at 200) × **runs per seed** (default 100, as in [R3D]). Reach probability needs at least 100 runs per source to be meaningful ([R3D] p. 22, [DOR22]).
  - Start: keep v0 = 0 and add a user start speed (Rockyfor3D uses 0.5 m/s; STONE 1-4 m/s).
- **Open question:** should seeds be uniform by area (default) or one per scanned point?

---

## 4. Outputs and maps

**What the programs give:**
- **Rockyfor3D** [R3D] pp. 17-23 [seen]. Per cell:
  - E_50 / 90 / 95 / 98 / 99: energy percentiles of the per-passage maxima, written as class codes.
  - Ph_50 ... Ph_99: passing-height percentiles of the block's centre of gravity, **measured normal to the slope**.
  - Nr_passages, Nr_deposited, Nr_sourcecells, Rvol_deposit (largest block stopped), V_max, Traj_time, EL_angles (energy-line angle from the source to the stop point).
  - `Propag_probability = Nr_passages·100/Nr_sims`; `Reach_probability = Nr_passages·100/(Nr_sourcecells·Nr_sims)`.
  - With 100 or more runs per source, cells at 1 % or below are outliers ([R3D] p. 22). The realistic runout limit lies at about 1.2-3 % reach probability ([DOR22] eq. 1).
- **RocFall3** help [seen]:
  - Surface "heat maps" of end points, impact points, total / translational / rotational energy and bounce height. Each cell can show the max, the mean or a chosen percentile, on a grid of chosen resolution.
  - Barrier / collector graphs: histograms of energy, velocity and bounce height (counts or %), plus the maximum impact height.
- **STONE** [CA03] p. 409 [seen]: count, max velocity and max flying height per cell.
- **RAMMS**: jump height, energy, number of rocks, deposits, reach probability (changelog snippet, UNVERIFIED).

**Hazard maps:**
- **Swiss** practice ([J05] pp. 622-623, Fig. 1 [seen]; BWG 1997 original UNVERIFIED):
  - Intensity: below 30 kJ low, 30-300 kJ medium, above 300 kJ high.
  - Return periods: 1-30, 30-100 and 100-300 years.
  - A matrix of intensity and frequency gives red, blue and yellow zones.
- **Italian** [CA03] Table 1 [seen]:
  - Count classes (local scale): below 0.01, 0.01-0.1, above 0.1.
  - Energy classes: up to 700, 700-2500, above 2500 kJ.
  - Height classes: up to 4, 4-10, above 10 m.
  - Combined into the hazard vector `RHV = sqrt(c² + k² + h²)`.
- French MEZAP and Austrian ONR 24810: UNVERIFIED.
- All of these need a **release frequency**, which DSEPy does not have. DSEPy can give the spatial part: the reach probability and energy classes for one scenario.

### Recommendation for DSEPy (1k c)
- **Support:** keep the regular xy grid (default 1 m, own) as the statistics support.
  - It is what every program uses, it is independent of mesh density, and it exports to GIS.
  - Copy the values to the mesh vertices and cloud points as scalar fields, as now.
  - Add an ESRI ASCII / GeoTIFF-free **.asc** export of each grid (plain text, no new library).
  - Per-triangle fields are not needed.
- **Per-cell fields:**
  - passage count
  - reach probability % (passages / (sources × runs))
  - deposits count
  - impacts count
  - E_max, E_95, E_99 (per-run maxima in the cell, then percentile over runs)
  - h_95 and h_max, giving height **normal to the slope** as Rockyfor3D and barrier design do, plus vertical height as today
  - v_max and v_95
  - largest stopped volume
  - energy-line angle at deposits
- **Percentiles:** keep the per-run maximum per cell in a sparse list (cell, run, E, h, v) and compute percentiles with `numpy.percentile` per cell. Memory: runs × cells visited, fine for 10⁴ runs.
- **Run summary:** per source, the runout distance and its 50/95/99th percentiles, the stop-point cloud (exists), and the shadow / energy-line angle from the source to the stop point. Evans & Hungr 1993 give a minimum of about 27.5° (UNVERIFIED snippet), a useful plausibility check.
- **Hazard class map:** an optional field, with the Swiss 30 / 300 kJ thresholds applied to E_95 and a reach-probability mask at 1 %. Label it "intensity class", not "hazard", since there is no frequency.
- **Collector lines:** see §5 (barrier data). This is RocFall3's main design output.

---

## 5. Protection design

**Standards** ([PR09] [seen]; EAD 340059-00-0106 and UNI 11211-4:2018 texts UNVERIFIED, paywalled):
- ETAG 027 / EAD 340059 energy classes 0-8 (Table 2):
  - MEL: 100, 250, 500, 1000, 1500, 2000, 3000, 4500, over 4500 kJ
  - SEL: none, 85, 170, 330, 500, 660, 1000, 1500, over 1500 kJ
- SEL = MEL/3. It must stop two impacts with no repair, with residual height at least 70 %.
- Residual-height categories after the MEL test: A at least 50 %, B 30-50 %, C at most 30 % (Table 3).
- Design checks (Italian / UNI 11211-4 scheme as given by [PR09]):
  - Design velocity: `v_d = v_95·γ_Tr·γ_Dp`. γ_Tr is 1.00 after back-analysis and 1.10 with literature coefficients; γ_Dp is 1.05 for a precise slope survey and 1.10 for a map section.
  - Design mass: `m_d = Vol_d·γ·γ_VolF·γ_γ`, with γ_VolF 1.05 / 1.10 and γ_γ 1.00.
  - Design energy: `E_d = ½·m_d·v_d²`. Check `E_d ≤ E_MEL/1.30` or `E_d ≤ E_SEL/1.00`.
  - Height: `h_barrier ≥ h_95 + f`, with f at least half the block size.
  - Braking distance: `d_max·γ_E ≤` the distance to the object protected.
- UNI 11211-4 also covers embankments (UNVERIFIED details). For embankments see Peila et al. 2007 (Landslides 4:255) and Lambert & Bourrier 2013 (Eng. Geol.) (both UNVERIFIED).
- Drapes and meshes laid on the slope do not change trajectories in these codes. They are designed by other methods: out of scope.

**How the software does it:**
- **Rockyfor3D nets** ([R3D] §3.4 p. 18) [seen]:
  - Rasters net_number, net_energy (kJ) and net_height (m, normal to slope).
  - A block interacts only if it passes below the net height. The net's energy is subtracted from the block's total energy. If nothing is left the block stops; otherwise it continues in the same direction.
  - Energy 0 and height 0 make a pure "counting screen". Each screen writes per-block V, E, Ph and impact angle, plus their 50-99th percentiles, n, the number of sources and the reach probability.
  - Dams are added to the DEM as rigid terrain, only meaningful on DEMs of 2 m or finer.
- **RocFall3** barriers [seen]:
  - Polylines with a capacity. Infinite capacity stops the rock. Otherwise: below the capacity the rock stops; above it, the energy is reduced by the capacity and the run continues.
  - Predefined barriers come from a design library. Each barrier is also a data collector (histograms).

### Recommendation for DSEPy (1k d), minimal workflow
1. **Line.** The user picks a polyline on the ground (CloudCompare picked points or a polyline entity). DSEPy builds a vertical curtain: each segment extruded up to H, along the local normal.
2. **Collector run** (barrier energy 0, height ∞). For every run's flight or slide segment that crosses the curtain, record the crossing point, translational + rotational energy, velocity, and passing height (normal to slope and vertical). Crossing = segment vs vertical-plane test in 2D plus the height, so it is cheap.
3. **Design table** per line and per stretch (default 5 m, own):
   - n, crossing %, E and h at 50/90/95/98/99 %, and their maxima
   - E_d and v_d with the [PR09] factors (user picks "back-analysed" or "literature" and "precise survey" or "map")
   - the required barrier class (smallest MEL ≥ 1.3·E_d) and the required height h_95 + max(0.5·block size, user f)
   - export as CSV + HTML report section
4. **Re-run with the barrier.** The user enters capacity E_cap and height H per line. The interaction rule is as in RocFall3 / Rockyfor3D: if the block passes below H, it stops when E ≤ E_cap; otherwise its kinetic energy drops by E_cap (scale v and ω by sqrt((E-E_cap)/E)) and it keeps its direction. Before/after maps are compared.
5. **Embankment** (later): a rigid wall of height H with infinite capacity, using the same curtain and a "stop" rule. Optionally raise the mesh along the line (a trapezoid ridge) for a real deflection. Use the Rockyfor3D caution (only on fine grids). Uphill-face rebounds and overtopping need the mesh version: second step.
- **Open questions:** does the user want the Italian partial factors (UNI 11211-4) as defaults, or plain ETAG/EAD only? Should the curtain height be measured normal to the slope (default, like Rockyfor3D) or vertically?

---

## 6. Fragmentation at impact

**Published models:**
- **RockGIS / RBFM / RFFM** (Ruiz-Carulla et al. 2017 Landslides 14:875; Ruiz-Carulla & Corominas 2020 RMRE; [MAT20] pp. 1141-1146 [seen]; [COR18] [seen]):
  - Lumped mass; at each ground impact the block may break.
  - Fragment volumes come from a fractal (Perfect 1997) law with a geometric factor b and a survival probability q. Both are power laws of the **normal impact energy**.
  - Generation stops at V_min or when the fragments add up to V0 (the remainder is the last fragment).
  - Fragments leave in a cone around the outgoing velocity. Disaggregation itself costs no energy.
  - Calibrated test [MAT20] p. 1145: 1290 fragments simulated vs 1230 measured; runout 36.6 m vs 35.2 m. **Fragmentation increased runout** here.
  - [COR18] Table 3: the lateral spread width of the deposit grows a lot when blocks break, e.g. 50-500 m³ blocks: 8 m intact vs 40 m fragmented.
  - The exact b(E) and q(E) parameter values per site (Vilanova de Banat, Mallorca, Pas de la Casa) are UNVERIFIED (paywalled).
- **Real-scale tests** [GILI22] [seen]:
  - 39.8 % of impacts broke the block.
  - Fragment-size cumulative power-law exponents are 0.31-0.54 (p. 1016).
  - Fragment cone total aperture is 25-145° (p. 1026).
  - A breakage index F (Eq. 6, p. 1023) combines specific energy (exponent 0.29), substrate (3.77) and impact geometry (0.25), with a threshold F = 0.428 (85.5 % correct). The authors deliberately did **not** use a single energy threshold.
- **Not checked** (UNVERIFIED): Giacomini et al. 2009 (IJRMMS, field observations of fragmentation in Northern Italy), HY-STONE fragmentation, and Wang & Tonon 2010 energy thresholds.
- Rockyfor3D, RocFall3, STONE and RAMMS have no fragmentation in their public docs: [R3D] [seen]; RocFall3 not found. [VOL] p. 2627 notes modellers usually leave breakage out "as unbreakable blocks propagate further". [MAT20] shows this is not always true.

### Recommendation for DSEPy (1k e): a simple sourced model, option off by default
1. **Trigger.** At a ground impact on a zone flagged "hard" (bedrock or weathered rock), the block breaks if its specific normal energy `e_n = ½·vn²` (J/kg) exceeds `e_th`.
   - There is no published single value. Default `e_th` is a user input (UNVERIFIED; own starting value 150 J/kg ≈ vn 17 m/s, to calibrate).
   - Alternatively, use a break probability p_b = 0.4 per hard impact above e_th ([GILI22] 39.8 %).
2. **Sizes.** Draw fragments from a cumulative power law N(>V) ∝ V^-a, a = 0.4 (range 0.31-0.54, [GILI22] p. 1016), from V0 down to V_min = max(0.001 m³, user). Stop when the sum reaches V0, and the remainder becomes the last fragment (mass conserved, [MAT20]). Cap at 50 fragments (own).
3. **Directions.** Uniform in a cone around the outgoing velocity, total aperture default 60° (own, inside 25-145° of [GILI22]). Reflect a direction off the ground if it points into it.
4. **Speed.** Each fragment gets the parent's outgoing speed (no extra energy loss, [MAT20]). Each fragment becomes a new run with its own mass, R and I, and the same seed stream. A fragment may break again only once (own cap).
5. **Outputs.** The parent and fragment ids in the CSV; fragment counts per cell.
- **Calibration:** only possible against a mapped deposit with fragment sizes, as RockGIS did. The tab must say that the defaults are not calibrated.

---

## 7. Movie of one run

**What exists:**
- RocFall3, RAMMS and Rockyfor3D (via GIS) show animations or playback of trajectories in their viewers (UNVERIFIED in detail, from memory of public help).
- **CloudCompare.** The bundled `QANIMATION_PLUGIN.dll` (with avcodec / avformat DLLs) records a camera path between saved viewports. It animates the camera, not objects over time, and is not callable from pycc.
- **pycc.** I checked `pycc.pyi` in the installed Python plugin: `ccGLWindow` exposes only `redraw` / `refresh` / `getGLCameraParameters`. There is **no render-to-image or screenshot call**, and no PySide is installed. Frame capture from CloudCompare would need a screen grab of the window (PIL ImageGrab). That breaks on a locked desktop (FINDINGS §41) and is not robust.
- **CloudCompare's Python** (user site): matplotlib 3.11.2 and Pillow 13.0 are present. The matplotlib animation writers available are `pillow` and `html`. **No ffmpeg** is on the PATH, and imageio / imageio-ffmpeg are not installed. So GIF works today; mp4 works only if ffmpeg is installed.

### Recommendation for DSEPy (1k f)
- Use matplotlib (Agg) `FuncAnimation` with `PillowWriter` to GIF. Write mp4 through `FFMpegWriter` only if `shutil.which("ffmpeg")` finds it (optional via `admin.ps1 winget install` of ffmpeg).
- Data source: the run's path array (`<source>_paths.csv`: t, x, y, z, v, E, event), resampled at a fixed dt (e.g. 1/20 s of simulated time, at most 300 frames).
- Layout: **two 2D panels**, which is faster and more robust than mplot3d with a large mesh.
  - Plan view: ground as an elevation / hillshade image from the stats grid, the trajectory drawn so far, and a moving dot sized by block radius.
  - Profile: distance along the path against z, with the ground profile under the path (from `_height_above`), plus text for t, v, E and bounce height.
- Optional third panel: the 3D view with a decimated mesh, at most 20k triangles.
- Mark impacts with dots and stop or fragment events with symbols.
- Cost: one pure function `animate_run(path, ground_grid, out_path)` with a test that the file exists and has N frames. No CloudCompare needed, so it runs in the walk and in unit tests.
- In CloudCompare, still show the chosen run as a highlighted polyline (exists).

---

## 8. Consistency check of the current DSEPy physics

| # | DSEPy today | state of the art | verdict |
|---|---|---|---|
| 1 | **Constant Rn** (no velocity scaling), P&B tangential law with SF (f2 = 76.2 m/s) | Pfeiffer & Bowen / CRSP and Rockyfor3D scale **Rn** with normal speed: `Rn_eff = Rn/(1+(vn/9.144)²)` ([R3D] Eq. 5.14 p. 29 [seen]); RocFall3 help lists Rn scaling "velocity based" (option; default UNVERIFIED); RocFall 2D "scale Rn by velocity" ([RF-T], s24) | **Inconsistency, largest effect.** At vn = 20 m/s, Rockyfor3D's Rn is 0.17× DSEPy's (0.35 → 0.06). DSEPy therefore overestimates bounce height and energy after hard, high-speed impacts. That is conservative for barrier height, but it inflates runout and spread. Add it as an option, default on for site runs and off for the RocFall3 benchmark test (RF3-V Verification 2 ran without it). Not a bug in the f2 constant: f2 belongs to SF in the tangential law, while 9.144 m/s belongs to the Rn scaling. They are two different factors. |
| 2 | One friction angle φ = 30° for sliding **and** rolling, for every class | STONE rolling friction tan φ 0.30 (bedrock) to 0.85 (alluvium) [GRW03]; RocFall3 LM friction applies to sliding only (help [seen]); Rockyfor3D has no sliding and rolls as short rebounds | **Partly inconsistent.** 30° (tan 0.58) is too high for rolling on bedrock (0.30-0.45) and too low for soil (0.85). Make φ per zone (§1 table). Keep one angle and call it "rolling / sliding friction". |
| 3 | Switch to sliding when the outgoing **normal** speed is below 0.5 m/s; stop at 0.1 m/s | RocFall 2D compares the **total** speed with VMIN after an impact, and results are "not particularly sensitive" ([RF2-S] pp. 25, 28 [seen]); RocFall3 has separate normal and stopped velocity cutoffs (help [seen], no defaults); STONE stops at 1-3 m/s | **Consistent with RocFall3's scheme** (normal-velocity cutoff). Fine. A 0.1 m/s stop is low but safe, since the friction stop rule decides. |
| 4 | Start from rest, centre moved out by r | Rockyfor3D: 0.5 m above the DEM, vh 0.5, vz -0.5 m/s; STONE 1-4 m/s | Consistent (slightly less energetic). Add an optional v0. |
| 5 | Roughness tilt θ_r, default 0°, no upper cap | Rockyfor3D tilts by at most 4° at random, plus an energy cap when deflection is over 55° (Eq. 5.18) [seen] | Consistent. Cap θ_r at 4° by default per zone. The energy cap is not needed, since the P&B law never adds energy (test 4). |
| 6 | Rt constant per material; no block-size effect | Rockyfor3D: `Rt = 1/(1+(MOH+Dp)/R)` (Eq. 5.12), so big blocks keep more speed; [VOL] p. 2628 says block / debris size ratio matters | **Missing effect** (only the smoothing s = max(0.5, r) stands in for it). Add an optional MOH per zone later (§1). |
| 7 | Rebound radius and inertia of a sphere of equal volume | Rockyfor3D: R = mean of the two largest dimensions / 2, I per shape | Option in §2. |
| 8 | Mesh at 20 cm scan, smoothed by voxel s = 0.5 m; statistics grid 1 m | DEM cells: Rockyfor3D 1-30 m, optimised for 2 m ([R3D] p. 11 [seen]); under 5 m gives "too much detail and artefacts" (Dorren & Heuvelink 2004, via Žabota 2021, UNVERIFIED); RAMMS 2-5 m or finer [seen]; [CA04]: finer cells give more lateral spread (W/L up to 20-36 %) and higher bounces, while coarse cells give higher speeds [seen] | **Caution, not an error.** Published coefficients were calibrated on 2-10 m DEMs. On a 0.5 m mesh the same Rn / Rt give more scatter. Recommend default s = max(1 m, block diameter) for whole-slope runs (own, between the scan and Rockyfor3D's 2 m) and a sensitivity check (s = 0.5 / 1 / 2 m) in the walk. Coefficients depend on DEM type (Frattini 2011, UNVERIFIED). |
| 9 | Inner holes closed (U186 a); flight off the open outer edge = left_mesh | No published method found for unscanned gaps. Grid codes interpolate a continuous DEM, or use a regional DEM (UNVERIFIED practice) | Consistent with practice (interpolated DEM). The occluded notch (FINDINGS §46) is a **data** gap. Best fix: merge a coarse regional DTM (1-5 m, e.g. the national LiDAR DTM) under the scan, used only where there are no scan points. The mesh then has no open edges inside the study area. Make this an option of 1c's follow-up. |
| 10 | Bounce height = **vertical** distance of the centre above the mesh | Rockyfor3D Ph = centre-of-gravity height **normal to the slope** [seen]; barrier heights are measured normal to the slope ([R3D] net_height) | **Inconsistent for design.** On a 60° slope vertical = 2 × normal. Add a normal-to-slope height and use it for barriers. |
| 11 | Energy = translational + rotational | Rockyfor3D nets use total energy; RocFall3 barriers compare **translational** energy (help [seen]); [CA03] uses translational | Fine. Report both columns. |
| 12 | Stats: count, E_max, h_max per 1 m cell | All codes give percentiles (E_95, Ph_95), reach probability and deposits | **Gap** (§4). |
| 13 | No air drag, no trees | Same in RocFall3 LM; Rockyfor3D has trees; RAMMS has a drag term per terrain | Fine (forest is out of scope). |

**Recommendation for DSEPy (physics fixes, small, before new features):**
- (1) Rn velocity scaling option, default on, K = 9.144 m/s.
- (2) φ per zone.
- (10) Normal-to-slope passing height.
- (8) Default s = max(1 m, d) for slope-scale runs, plus a sensitivity test.

(5) and (6) come with zones.

---

## 9. Decision on 1k (a)-(f): order and scope

**Prerequisites (do first, small):**
- 1c: inner-hole fill into `ground_mesh` with a test, then the Perozzo rerun.
- The §8 physics fixes 1, 2 and 10, plus 1i ground zones with the §1 default table. Zones and per-zone φ / Rn are one package, because every later output depends on them.

**Order and scope:**
1. **(c) Outputs and statistics.** Percentiles E_95/E_99 and h_95, reach probability, deposits, v_max, runout and energy-line angle per source, .asc grid export, optional 30/300 kJ intensity class.
   - Why first: (b), (d) and (e) are all judged by these maps.
   - Cheap: it extends `cell_stats` and the CSV writer.
   - It also gives the user the calibration checks (deposit extent, shadow angle).
2. **(a) Sources by block class.** Tick filter on existing E3/E5 results. Smallest item, done in the same package as (b).
3. **(b) Source zones**, with the typed-in volume / shape / density distribution and "volume from E3 blocks in the zone". Includes **1j option 1** (Rockyfor3D shape inertia and spin cap), because shape is a source property.
4. **(d) Protection.**
   - First step: collector lines and the design table with [PR09] / UNI factors and the ETAG class. This is the main design value and is cheap.
   - Second step: re-run with nets (energy subtraction rule).
   - Embankment as a rigid wall; mesh-edited embankment later.
5. **(f) Movie.** Independent and small: a matplotlib GIF, plus mp4 if ffmpeg is present. It can be pulled earlier as a filler task when a walk is blocked.
6. **(e) Fragmentation, last.** No mainstream code has it. Its parameters are uncalibrated outside a few Spanish sites, and its outputs are only useful once (b), (c) and (d) exist. Ship it as an "experimental" option, off by default, with the sourced defaults of §6.

**Also left for later:** the rigid body (E6e) and per-zone MOH roughness (§8 item 6).

Each item still gets its own design note (DESIGN_E6 §11+), as the task asks.

**Still to ask the user:**
- The default for Rn scaling (§8 item 1).
- Partial factors UNI 11211-4 vs plain EAD (§5).
- Whether to merge a regional DTM (§8 item 9).
- Zone digitising in plan view vs 3D (§1).
