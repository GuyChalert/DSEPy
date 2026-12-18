# DESIGN_S82: state-of-the-art review for the new features (tasks 1d-1k) and the existing modules

Web and literature review asked by the user 2026-12-18 ("extensive search ... settle the design and check
consistency of workflows and physics with state of the art"). Three research reports (full text, sources,
every number tagged as read on the page / secondary / unverified) are in `dev/research_s82/`:
- `A_bolting_blocks.md`: bolts, free and bond lengths, bolt types, grout, block display (tasks 1d-1g, E5, E7);
- `B_rockfall.md`: ground zones, block shape, sources, maps, protections, fragmentation, movie, physics (1i-1k, E6);
- `C_zones_existing.md`: lithology zones (1h), facets / JRC, block search, key blocks, workflow (E1-E4).
Cached source text: `%LOCALAPPDATA%\claude-dsepy-chain\src-cache\s82\`. Rule: a number marked unverified /
secondary there is checked in the original before it goes into a docstring.

Not reached (primary texts behind paywalls or blocked): FHWA GEC 4, PTI DC35.1, BS 8081 / EN 1537, Wyllie & Mah,
UNI 11211-4, EAD 340059, CRSP-3D, RocPro3D documentation (no public theory manual found), Battulwar 2021.
Open substitutes were used (NZGS anchor guideline 2023 draft, UFGS 31 68 13, Caltrans/AASHTO, USACE EM 1110-1-2907,
Hoek Practical Rock Engineering 2007, Rockyfor3D manual, RocFall3 help, Peila & Ronco 2009, Guzzetti 2003,
Crosta & Agliardi 2003-2004, Caviezel 2021, Ruiz-Carulla / Matas / Gili 2017-2022, Thiele 2017).

## 1. Inconsistencies found in what DSEPy does today (to fix; none coded yet)

| # | Where | What | Evidence | Proposed fix |
|---|---|---|---|---|
| R1 | rockfall.impact | Rn does not drop with impact speed; Rockyfor3D / CRSP use Rn/(1+(vn/9.144)^2). At vn 20 m/s our Rn is ~6x too high -> bounces and energies too high after hard impacts. | Rockyfor3D manual eq. 5.14 p. 29 (B §8) | option "Rn speed scaling", ON for site runs, OFF in the RocFall3 benchmark test |
| R2 | rockfall | one friction angle 30 deg for all ground | Guzzetti 2003 Table 2, Crosta & Agliardi 2003 (B §8) | per ground zone (1i) |
| R3 | rockfall.cell_stats | bounce height is vertical; barrier design uses height normal to the slope (x2 on a 60 deg slope) | Rockyfor3D outputs, barrier practice (B §4-5) | add h normal to the ground, use it for 1k(d) |
| R4 | rockfall ground | mesh much finer than the 2-5 m DEMs the coefficients were fitted on; finer -> more spread and bounce | Crosta & Agliardi 2004 (B §8) | caution in the tab + a sensitivity run (0.5 / 1 / 2 m) |
| K1 | rock_blocks.facet_polygons | "actual persistence" hull = convex hull of the WHOLE plane group (a DSE cluster up to 69 m, 262 patches), so intact rock between patches is treated as jointed | code read (C §2 I7), FINDINGS §43/§46 | one polygon per touching patch (facet_export.touching_patches); measure first on Perozzo |
| K2 | limit_equilibrium.solve_block | a NOT removable block gets status "stable" -> 1d cannot tell green (not removable) from blue (removable, stable) | code, line ~642 | own status "not removable" |
| K3 | keyblock._block_class | toppling / ambiguous blocks labelled key blocks; key-block theory is about sliding | Goodman 1995 pp. 400-401 (C §2 I12) | separate label "rotation" |
| K4 | rock_blocks persistence | "actual" persistence = only the visible part of each joint -> blocks too small (unconservative); "infinite" is the other bound | Goodman 1995 p. 392 (C I8) | report both as bounds; optional extension factor (default 1) |
| J1 | facet_export | Barton a/L uses the 3D peak-to-valley of the whole patch; Barton's chart wants a straight-edge amplitude per 2D profile -> JRC biased high | Barton 1982 chart (C I1) | amplitude per down-dip profile |
| J2 | facet_export | blank JRC > 20 drops the roughest patches silently; no noise floor (1 cm noise on 2 m -> JRC < ~7 invisible); jrc_z2_dip ~0 at 10-20 cm steps (Tse & Cruden fitted at 1.27 mm) | C I2-I4 | count blanks; add a detectable-minimum column; hide or rename jrc_z2_dip |
| B1 | bolt_design | tensioned bolts (lock-off t_req / n) with no free length; codes: free >= 3 m (bar), bond starts >= 1.5 m beyond the failure surface, bond 3-10 m | NZGS 2023 p. 11/18, AASHTO via Caltrans, GEC 4 Fig. 37 (A §1) | bolt mode passive / tensioned (section 2) |
| B2 | bolt_design | grout-bar bond not checked (in granite it nearly governs: 919 vs 1000 kPa) | NZGS p. 18 (A §3) | min(steel, grout-bar, grout-rock) as SWedge F1-F3 |
| B3 | bolt_design | plunge_min 0: a horizontal hole does not fill with grout by gravity | A §5 (unverified) | default 5-10 deg or "grout tube" note (to ask) |
| B4 | bolt_design | design load 0.7 x yield ~ 0.63 x ultimate (threadbar), PTI allows 0.60 | UFGS p. 9 (A §5) | 0.60 x ultimate cap for tensioned mode |

Checked and consistent: active / passive FS conventions and optimum bolt angles (as SWedge), TARGET_FS 1.5, Shi's
theorem and mode analysis, water / seismic terms, noise median filter, patch split (U183), off-scan rule (U184),
sliding / stop cut-offs (as RocFall3), start from rest, closing inner holes (U186 a, like the interpolated DEMs others use).

## 2. Design settled per task (own choices marked; user questions in SPEC §5 U187-U192, U194-U196)

**1d block view + window.** No program has a standard stability colour code; the user's scheme is kept
(yellow not assessed, green not removable (needs K2), blue removable stable, orange removable marginal, red
removable unstable) + a text label for colour-blind users. "Uncertain" = FS between 1.0 and the target FS (1.5
permanent slopes, Hoek; user-editable). Window fields: mechanism, Goodman-Shi type (K3), removable, volume,
weight, centroid, size, free face, each joint face (set colour, orientation, area, strength), sliding direction,
FS static / water / seismic, required force, bolts. Front view (own choice): look along the horizontal part of
the outward normal of the largest free face, z up (the face normal itself when the face is near horizontal).

**1e/1f bolts.** Two bolt modes (own choice, to confirm U187):
- passive dowel (default for small blocks): no lock-off; user's free length minimum 0.5 m and 0.5 m beyond the
  rear joint (user values, may be 0); the grout inside the block is a "stripping" resistance as SWedge F3;
- tensioned anchor: lock-off, free length >= 3 m (bar) / 4.5 m (strand), bond start >= 1.5 m beyond the rear
  joint, bond 3-10 m, design load <= 0.60 x ultimate; lower values allowed with a "below code minimum" warning.
**Bolt types, each with its own requirements (U187 answer; values to check in the originals, A §2-3):**

| type | how it holds | checks | length rule | lock-off | use |
|---|---|---|---|---|---|
| fully grouted bar, cement or resin (passive dowel) | bond along the hole | min(steel, grout-bar, grout-rock) beyond the rear joint; stripping through the block (SWedge F3) | free >= user min (0.5 m), bond starts >= margin (0.5 m) past the rear joint | none | permanent |
| grouted bar / strand anchor (tensioned) | bond zone deep, free length stretched | min(steel <= 0.60 ultimate, grout-tendon, grout-rock) | free >= 3 m bar / 4.5 m strand, bond start >= 1.5 m past the joint, bond 3-10 m (warning if lower) | yes | permanent |
| friction bolt: Swellex-type, split set | friction along its whole length, no grout | pull-out = friction per metre x length beyond the rear joint (+ margin); steel / tube strength; also the part inside the block (stripping) | no free length; length beyond the joint >= needed friction length | none | temporary only (U189 tick box) |
| mechanical expansion shell | point anchor at the hole end | anchor capacity (needs hard rock), steel | shell >= margin past the rear joint | yes (tensioned) | temporary unless grouted afterwards |
| self-drilling hollow bar | grouted through the bar | as fully grouted bar (lower grout-rock bond in broken ground) | as grouted bar | optional | permanent (with corrosion allowance) |

**1g bolt types and grout.** Catalogue columns kind (grouted bar / resin bar / Swellex / split set / expansion
shell / cable / self-drilling), bond_kN_per_m (friction bolts), permanent (yes/no). Friction bolts only when the
user ticks "temporary support" (corrosion, Hoek p. 8). Grout table: cement grout UCS 40 MPa, grout-bar bond 2.0 MPa
deformed bar (strength factor 0.5, NZGS); resin: same bond default flagged (no code value found).

**1h lithology zones** (user: zones = properties of the mesh / cloud, exportable). Scalar field `DSE_Zone`
(integer, 0 = global values) on the cloud; copied to a mesh by nearest neighbour, a triangle takes the majority
of its vertices. Zone table (name, colour, properties) as JSON in the cloud metadata key `DSE_Zones` and a sidecar
`<cloud>.dse_zones.json`. Digitizing: CloudCompare's Segment tool + constant SF value today (no code), then a
DSEPy tool "closed polyline -> zone". Exports: LAS/LAZ extra-bytes field, PLY property, OBJ one group per zone,
DXF one layer per zone, always with the JSON sidecar. Properties per zone: unit weight; per joint set phi / c
or Barton-Bandis (phi_r, JRC, JCS); rock-grout bond strength; rockfall block density. Block zone = majority zone
of its free face (own choice; contact planes behind the face: U190).

**1i rockfall ground zones.** Separate field `DSE_Ground` (ground cover differs from lithology). Default table
(B §1, all values to be re-checked in the originals before coding): bedrock, weathered rock, coarse talus, fine
scree, hard soil, loose soil, asphalt, water (= stop), with Rn (Rockyfor3D, needs R1), Rt, rolling friction
(STONE), user-editable; zones digitized like 1h; export field + table CSV/JSON (+ optional ASCII grid).

**1j shape / lithology.** Lumped mass stays a sphere in rebounds with Rockyfor3D's radius (mean of the two
largest dimensions / 2) and shape-dependent inertia (box / ellipsoid / disc; E3 blocks: their own principal
moment); the tab says a lumped mass cannot reproduce wheel-shaped spreading (Caviezel 2021); rigid body stays E6e.
Lithology option: block density from its zone (1h).

**1k decided order** (user: "examine and decide"; B §9): prerequisites 1c (inner holes), R1-R3, 1i; then
(c) maps and statistics (E95 / E99, h95 normal to the slope, reach probability, deposits, v max, energy-line
angle, ASCII grid export, optional Swiss 30 / 300 kJ classes) -> (a)+(b) sources by block class and user source
zones with volume distributions (fixed / uniform / lognormal / E3 blocks in the zone; 100 runs per source as
Rockyfor3D) -> (d) protections: collector lines with percentiles, design table after Peila & Ronco 2009
(E_d = 1/2 m_d v_d^2 with partial factors, E_d <= MEL / 1.3 ... to be checked in UNI 11211-4 / EAD), ETAG energy
classes, re-run with a net that absorbs its capacity, embankment as a rigid wall -> (f) movie: matplotlib GIF
(plan + profile from the run's path; mp4 only when ffmpeg exists; pycc cannot capture the 3D view) -> (e)
fragmentation, experimental, off by default (break when 1/2 vn^2 > threshold, fragment power law exponent ~0.4,
Gili 2022; 60 deg cone, mass kept; threshold user value, no published single value).

## 3. Workflow (C §3)
DSEPy's order matches the standard chain (sets -> blocks -> kinematics -> limit equilibrium -> support ->
rockfall). Zones go after sets / facets and before blocks. Missing, by importance: sensitivity / probabilistic
FS (Fisher K computed but unused), rock-mass failure in weak zones, occlusion / orientation-bias check, reporting
of infinite vs actual persistence as bounds (K4).
