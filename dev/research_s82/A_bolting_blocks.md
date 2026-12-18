# A. Bolting of rock-slope blocks and block display: literature and software review (s82, 2026-12-18)

Scope: SPEC tasks 1d-1g (dev/NEXT_SESSION_PROMPT.md) and a check of E5 (limit_equilibrium.py) + E7a
(bolt_design.py, bolt_catalogue.py, dev/DESIGN_E7.md). Clean room: Rocscience only through public help pages.
Nothing in the repo was edited.

How sure each number is:
- **[V]** = read this session in the source (page/table given). Text cached in
  `%LOCALAPPDATA%\claude-dsepy-chain\src-cache\s82\` (pre14.txt, nzgs.txt, ufgs.txt, caltrans.txt, usace_b.txt,
  charette.txt, freiberg.txt, issmge.txt).
- **[S]** = secondary source (a paper or manual quoting the primary one).
- **[U]** = from memory / widely quoted, NOT verified this session. Must not go into DSEPy as "sourced" before
  someone checks it.

Sources not reachable this session: FHWA GEC 4 (Sabatini et al. 1999, FHWA-IF-99-015) - FHWA and ROSAP return
403/HTML; PTI DC35.1-14 and BS 8081:2015 and EN 1537 (paid); Wyllie & Mah 2004 / Wyllie 2018 (book); Epiroc
Swellex pages (403); Springer papers (login). Their content below comes through the open documents that quote them.

Main sources read:
- [PRE14] Hoek, E. (2007). Practical Rock Engineering, ch. 14 "Rockbolts and cables" (Rocscience PDF, 21 pp.).
- [NZGS] NZ Geotechnical Society (2023, March, draft for comment). Ground Anchors: Design and Construction
  Guideline. §4.2.3 p. 11, §5.4 pp. 18-19, Tables 5-2, 5-3.
- [UFGS] US DoD UFGS 31 68 13 "Rock and soil anchors" (based on PTI DC35.1), §1.1.3.1, pp. 9, 37.
- [CT] Caltrans Geotechnical Manual, "Ground Anchor Earth Retaining Systems" (Jan 2026), "Minimum anchor unbonded
  length" (quotes AASHTO LRFD 11.9.1 / Fig. 11.9.1-1).
- [ISS] ISSMGE paper 3_2_5 (bored pile wall, passive anchors), §3.4: quotes FHWA GEC 4 Fig. 37 (1.5 m or 0.2H).
- [USACE] US Army Corps of Engineers EM 1110-1-2907 (1980) "Rock Reinforcement", Table 2-1, §3 sample problem.
- [CH] Charette, F. (2009). Considerations on the selection of rockbolts... SRDM 2009, ACG, Table 1.
- [TUBAF] TU Bergakademie Freiberg lecture "16 Rock bolting" (2023), §4.
- [SW] Rocscience SWedge / UnWedge online help: "How bolts are implemented", "Grouted Dowel", "Split Set /
  Swellex", "Bolt Orientation Efficiency", "Wedge Information".

---------------------------------------------------------------------------------------------------------------

## 1. Free length and bond length of bolts and anchors for rock-slope blocks

### 1.1 Two different things: passive dowels and tensioned anchors

- **Tensioned (active) bolt / anchor**: a tendon is stressed after the bond zone has set; it applies a force to
  the block before any movement. Parts: head, **free (unbonded) length** that stretches elastically, **bond
  (fixed) length** in stable rock. SWedge help: "Tensioned cables or rock bolts, which exert a force on the wedge
  before any movement has taken place" = active [SW "How bolts are implemented", V].
- **Passive (untensioned) fully grouted dowel**: grouted over its whole length, no free length; it works only
  after the block moves a little ("dowels depend upon movement in the rock to activate the reinforcing action",
  [PRE14] p. 6-7, V). A face plate and nut are still fitted ([PRE14] p. 7, V). SWedge: "Untensioned dowels or
  grouted cable bolts, which only develop a resisting force after some movement" = passive [SW, V].

For a passive dowel the grout **inside the block is useful**: SWedge models a grouted dowel with three
capacities, pull-out of the part beyond the joint F1 = B La, steel F2 = T, and "stripping" of the block off the
bolt F3 = P + B Lw, where Lw is the bonded length inside the wedge and P the plate capacity; applied force =
min(F1, F2, F3) ([SW] "Grouted Dowel", Eqs. 1-4, V). So "the grout must never start inside the block" is a rule for
**tensioned anchors**, not for passive dowels.

### 1.2 Free (unbonded) length of tensioned anchors

| Rule | Value | Source |
|---|---|---|
| Minimum unbonded length, bar | 3 m | [NZGS] §4.2.3 p. 11 [V]; PTI DC35.1-14 10 ft, quoted by Structure Magazine "Are you properly specifying ground anchors" [S] |
| Minimum unbonded length, strand | 5 m (NZGS), 4.5 m / 15 ft (PTI) | [NZGS] p. 11 [V]; PTI via Structure Mag. [S] |
| Default min. unbonded length in a US federal spec | 4.6 m (15 ft), editable | [UFGS] table p. 8 [V] |
| Why a minimum | "to avoid unacceptable load reduction resulting from seating losses (thread bedding or wedge draw) during load transfer and prestress losses due to creep" | [NZGS] p. 11 [V] |
| Bond zone beyond the failure surface | free length = distance to failure surface + max(1.5 m, 0.2 H) (H = wall height) | FHWA GEC 4 Fig. 37 via [ISS] §3.4 [S]; same rule "5 feet or H/5, whichever is greater" from AASHTO 11.9.1 in [CT] [V] |
| NZGS wording | free length must "extend beyond potential failure envelopes, and 0.2 x the wall height for tied back walls" | [NZGS] p. 11 [V] |

The 1.5 m / 0.2H rule is written for anchored walls in soil/rock (H = wall height). For a rock block bounded by a
known joint there is no H; the transferable part is the 1.5 m (5 ft) margin between failure surface and the start
of the bond zone.

### 1.3 Bond length

| Rule | Value | Source |
|---|---|---|
| Minimum bond length | 3 m | [NZGS] §5.4.1.7 p. 18 [V] |
| Maximum bond length (grouted tendons) | 10 m (progressive debonding) | [NZGS] p. 18 [V]; [UFGS] default max rock bond 10.7 m (35 ft) [V] |
| PTI DC35.1-14 minimum bond | 10 ft bars < 1.75 in, 15 ft strand and bars > 1.75 in | Structure Mag. [S] |
| Default min. bond in a spec | 4.6 m (15 ft), editable | [UFGS] p. 8 [V] |
| Small grouted rock anchors (Hubbell / Chance) | 5 ft = 1.52 m | already in DESIGN_E7 §5 [V in s70] |
| Bolt length for blocks (empirical, underground) | at least 3 x width of the critical block, 2 x spacing | [USACE] Table 2-1 [V] (tunnels; not for slopes) |
| Slope sample problem | "bolt length ... adding a suitable length beyond the plane of the discontinuity to satisfy anchorage requirements" (no number) | [USACE] §3, p. 3-55 [V] |

### 1.4 Is 0.5 m minimum free length + 0.5 m beyond the rear joint reasonable?

- **For tensioned anchors: no.** Every anchor code found asks for >= 3 m free length (bar) and the bond zone to
  start about 1.5 m beyond the failure surface. With 0.5 m of free length a lock-off load is lost almost entirely
  to seating (a few mm of nut / wedge draw on 0.5 m of steel is a large strain) and the bolt cannot be load-tested
  over a defined length. No source supporting 0.5 m was found.
- **For short passive fully grouted dowels: the concept does not apply.** A dowel has free length 0 by design
  (grout over the whole hole, [PRE14] p. 7). What matters is the anchorage La beyond the joint (SWedge F1 = B La)
  and enough bonded length in the block (F3). A 0.5 m extra margin beyond the joint, before counting La, is
  harmless and a little conservative (it ignores the grout in the crushed zone near the joint); no source gives
  this number, so it must stay a **user value**.
- Practical middle ground for small tensioned rock bolts (mechanically or resin end-anchored, 3-6 m) used in
  slopes: [PRE14] p. 3 advises tensioning to ~70 % of capacity and grouting afterwards for corrosion; no free-length
  minimum is given there. These are not "ground anchors" in the PTI sense but the seating-loss argument holds.

### Recommendation for DSEPy (section 1)

1. Add a **bolt mode** per design: `passive` (fully grouted dowel, default for blocks of a few m3 to a few hundred
   m3) and `tensioned` (anchor). Today E7a is tensioned-only (see §5).
2. `passive`: free length default **0 m**; the hole is fully grouted; required anchorage beyond the rear joint
   La = L_bond (rock side) and stripping checked with the length inside the block (SWedge model, §1.1). Keep the
   user's "minimum beyond the rear joint" (1f) as an extra margin, default **0.5 m, marked user value** (no source).
3. `tensioned`: free length default = max(**3 m** bar / **4.5 m** strand [NZGS, PTI], distance collar -> rear joint +
   margin); margin beyond the rear joint default **1.5 m** (AASHTO/Caltrans 5 ft, GEC 4 1.5 m); bond length >= **3 m**
   [NZGS] and <= 10 m. User may lower them, with a warning in the report "below PTI/NZGS minimum".
4. Report columns: mode, free length, margin used, bond length, total length, and which rule governed.
5. Open questions for the user: (a) Are DSEPy's bolts normally passive dowels (typical for small blocks) or
   tensioned anchors? (b) Accept 1.5 m / 3 m defaults for tensioned mode? (c) Keep 1e's 0.5 m free length only for
   tensioned bolts with an explicit "below code minimum" flag, or drop it?

---------------------------------------------------------------------------------------------------------------

## 2. Bolt types other than fully grouted bars

| Type | How it holds | Capacity model | Typical values | Slope use | Source |
|---|---|---|---|---|---|
| Fully grouted bar / dowel (cement or resin) | bond along the hole | min(steel, B x La, P + B x Lw); B per metre from grout-rock and grout-bar bond (§3) | 20 mm rebar, 32 mm hole, 0.35 w/c grout: max 18 t at 30 mm; same with polyester resin 18 t at 20 mm (pull test across a joint) | standard permanent solution (cement grout = corrosion protection) | [PRE14] pp. 15-16 test results [V]; [SW] Grouted Dowel [V] |
| Mechanical expansion shell (point anchored, tensioned) | shell wedges in the hole end | capacity of anchor in rock, then grout for permanence | 17.3 mm rod, ult 12.7 t: failure starts 8 t, max 9 t | temporary unless grouted; "grouting should be considered ... where bolts are required to perform a 'permanent' support function"; not for weak rock | [PRE14] pp. 2-4, 14 [V]; 100-500 kN [TUBAF] §4 [S] |
| Resin point-anchored / fully resin-bonded | resin cartridges spun in | as grouted dowel; fast set allows tensioning in minutes | as above | doubts on long-term corrosion protection of resin, "cement grouted bolts may provide better long term protection" | [PRE14] p. 6 [V] |
| Split Set (friction tube) | radial spring of slotted tube | friction along whole length; tube breaks at 10.9 / 12.7 / 16.3 t (SS-33/39/46), min 7.3 / 9.1 / 13.6 t; recommended initial anchorage 2.7-5.4 t (SS-33, SS-39), 4.5-8.2 t (SS-46); slide at ~5 t constant (39 mm tube) | per bolt, length 0.9-3.6 m. Approx. 1-3 t per m (derived from Charette: 4-8 t for a 2.4 m tube in medium-hard rock) | "seldom used in civil engineering"; corrosion "one of the prime problems", galvanising not reliable long-term -> **temporary only** | [PRE14] Table 1 p. 9, p. 16 [V]; [CH] Table 1 [V, layout of table damaged, see note] |
| Swellex (inflatable tube) | 30 MPa water pressure folds tube onto rock | friction along whole length; EXL: 11-11.5 t at failure, slides from ~5 t at the joint | regular strength (10-12 t) "anchorage capacity varying from 10-25 t/m"; Mn12 min. breaking load 110 kN (Scribd copy of Atlas Copco sheet) | mining support; corrosion limits permanent use unless coated; Hoek: up to 12 m | [PRE14] pp. 9-10, 16 [V]; [CH] p. 2 [V]; Mn12 [S] |
| Cable bolt (strand, grouted) | bond along strand | as grouted dowel, bonded 100 % | [CH] Table 1 gives t/m ranges, e.g. plain strand ~ 10-35 t/m by rock quality [V, layout uncertain] | long blocks, high loads; permanent with cement grout and sheathing | [PRE14]; [SW] Cable bolts [V] |
| Self-drilling hollow bar (R32/R38/R51) | sacrificial bit, grout through bar | as grouted bar; bond grout-ground often higher (grout flushed during drilling) | yields in `data/bolt_catalogue.csv` | common for slopes in broken rock; corrosion: sacrificial steel or galvanised; NZGS mentions it for collapsing holes | DESIGN_E7_catalogue [V s10]; [NZGS] p. 9 area [V, brief] |

Note on [CH] Table 1: pdftotext scrambled the columns. Readable for sure: expansion anchor 8-10 t (medium-hard),
5-7 t (soft), 5-7 t (broken); split tube 2.4 m 4-8 t / 3-6 t / 3-8 t. The t/m ranges for grouted rebar, water-
expanded tube and cable bolts cannot be assigned to rows with certainty: check the PDF page visually before use.

How a designer checks each type (SWedge model, [SW] V): Split Set and Swellex use the same model as the grouted
dowel with **bonded length always 100 %**; with plate capacity 0 only pull-out or stripping can govern; SWedge's
default bond strength is "higher for Swellex than for Split Set" (numbers not published in the help). Bond per
metre B must come from pull tests on site (the per-metre values above vary 3-5x with rock quality).

### Recommendation for DSEPy (section 2)

1. Add a column `kind` to the catalogue: `grouted_bar`, `hollow_bar`, `cable`, `expansion_shell`, `split_set`,
   `swellex`, `resin_bar`; plus `bond_kN_per_m` (friction types) and `permanent` (yes/no).
2. Capacity per bolt = min(steel design load, B_rock x La / FS, P + B x Lw) for grouted/friction types (SWedge
   form); for expansion shells a user anchor capacity (default empty; [PRE14]/[TUBAF] 100-500 kN only as hint).
3. Defaults to ship (all marked indicative): Split Set SS-39 break 12.7 t (124.5 kN), anchorage 2.7-5.4 t per bolt
   [PRE14 Table 1]; Swellex regular 10-25 t/m (98-245 kN/m) in medium-hard rock [CH]; Swellex Mn12 110 kN break [S].
   Prefer to leave friction bolt rows **out of the automatic design** and show them only when the user ticks
   "temporary support", because of corrosion ([PRE14] p. 8).
4. Open questions: Does the user need temporary support at all? Which makers to add (Epiroc pages refuse robots;
   values would need a manual copy from data sheets)?

---------------------------------------------------------------------------------------------------------------

## 3. Grout mechanics

### 3.1 Three failure modes and their factors

All codes check (1) steel tendon, (2) grout-tendon bond, (3) grout-ground bond (BS 8081 Annex B structure, BSI
preview [S]; [NZGS] §5.4; [SW] adds plate/stripping).

| Check | Rule | Source |
|---|---|---|
| Steel, strand / low-ductility bar | design <= 0.7 x UTS (strength reduction factor, ULS) | [NZGS] Table 5-2 p. 18 [V] |
| Steel, ductile 500E / 1050 bar | design <= 0.8 x yield (ULS) | [NZGS] Table 5-2 [V] |
| Steel, GRP bar | 0.47 x UTS | [NZGS] Table 5-2 [V] |
| Steel, working-stress (PTI) | design load <= 60 % ultimate; lock-off <= 70 % ultimate; test load <= 80 % ultimate | [UFGS] §1.1.3.1 p. 9 [V] |
| Hoek | install tension ~70 % of bolt capacity | [PRE14] p. 3 [V] |
| Grout-tendon bond (ultimate, grout >= 30 MPa at stressing) | 1.0 MPa plain wire/bar; 1.5 crimped wire; **2.0 clean strand or deformed bar**; 3.0 locally noded strand; 5.0 coarse thread bar | [NZGS] §5.4.1.7 p. 18 [V]; same first four values in BS 8081 / Littlejohn & Bruce [U] |
| Grout-tendon reduction factor | 0.5 | [NZGS] p. 18 [V] |
| Grout-ground reduction factor | 0.5 static/SLS/ULS; 0.75 extreme seismic; detailed method <= 0.85 | [NZGS] Table 5-3 [V] |
| Grout-ground, US practice | FS 3 on ultimate (Hubbell/Chance note 5, PTI/FHWA based); PTI DC35.1 commonly quoted as FS 2.0-2.5 on rock-grout ultimate | DESIGN_E7 [V s70]; PTI value [U] |

### 3.2 Grout-rock bond values

- Already in DSEPy: granite/basalt/dolomitic limestone 1379 kPa; soft limestone, slates, hard shales, sandstone
  690 kPa; soft shales 207 kPa (ultimate; Hubbell sheet from PTI + FHWA) [V s70].
- FHWA GEC 4 Table 6 / PTI "presumptive average ultimate bond stress" commonly quoted [U, not reached this session]:
  granite and basalt 1.7-3.1 MPa; dolomitic limestone 1.4-2.1; soft limestone 1.0-1.4; slates and hard shales
  0.8-1.4; soft shales 0.2-0.8; sandstones 0.8-1.7; weathered sandstone 0.7-0.8; chalk 0.2-1.1; weathered marl
  0.15-0.25; concrete 1.4-2.8. The DSEPy values sit at or below the low end of these ranges (granite 1.38 vs
  1.7-3.1): conservative, consistent.
- NZGS Appendix D has NZ site values by rock type, weathering and GSI (greywacke, sandstone, basalt...) and says
  presumptive values are only for preliminary design and must be proved by sacrificial tests ([NZGS] p. 19 [V]).
- Recent data: rock-mass strength correlates with bond better than UCS (Queensland TMR anchor-test study [S]).

### 3.3 Grout materials

| Property | Cement grout | Resin (polyester) |
|---|---|---|
| Mix | w/c 0.4-0.5 for grouting tensioned bolts; thick 0.3-0.35 for dowels pushed into grout [PRE14] pp. 4, 7 [V]. PTI/FHWA typical 0.40-0.45 [U] | two-component cartridges, spun in; gel/set in seconds to minutes [PRE14] p. 5 [V] |
| UCS | design 40 MPa, >= 30 MPa before stressing [NZGS] p. 18 [V]; USACE notes a ceiling ~4000 psi (28 MPa) for some mixes [USACE, V, 1980] | 40-100 MPa (51-103 MPa in one study; 40-60 MPa standard polyester; 47.4 MPa mean one product) [S, search snippets of USQ/UOW papers] |
| Grout-bar bond | 2.0 MPa deformed bar (ult.) [NZGS] | stronger than cement grout: in Hoek's tests resin dowel stiffer (max at 20 mm vs 30 mm) [PRE14] p. 15 [V]; no code bond value found |
| Durability | best long-term corrosion protection [PRE14] p. 6 [V] | doubts on long-term protection and on reaction with aggressive water [PRE14] p. 6 [V]; may seep into open fractures, poor mixing in clay-coated holes [PRE14] p. 6 [V] |

### Recommendation for DSEPy (section 3)

1. Grout table, user-editable, two default rows:
   - **cement grout**: UCS 40 MPa [NZGS]; grout-bar ultimate bond 2.0 MPa deformed bar / 1.0 plain bar [NZGS];
     grout-rock = the existing rock table (keep); w/c 0.4-0.5 (info only) [PRE14].
   - **resin (polyester)**: UCS 60 MPa (indicative, [S]); grout-bar bond: no code value found -> **default = cement
     value 2.0 MPa** (conservative, mark "no source, user to confirm"); grout-rock bond: same rock table (the rock
     side governs, not the resin). Flag "temporary / check durability".
2. Add the missing **grout-bar check** (named as skipped in DESIGN_E7): L_bar = FS_t P / (pi d_bar tau_gb),
   bond length = max(rock-side, bar-side, minimum). With d_hole = 2 d_bar the rock side governs unless
   2 tau_rock / FS_rock > tau_gb / FS_gb (granite: 2 x 1379 / 3 = 919 kPa vs 2000 / 2 = 1000 kPa: close), so the
   check matters for hard rock and for hollow bars.
3. Factors: keep FS 3 on grout-rock (US practice) but offer the NZGS/LRFD form (phi = 0.5 on ultimate) as an
   alternative label; FS 2 on grout-bar (= NZGS 0.5).
4. Open question: does the user want working-stress (FS) or limit-state (EC7 / EN 1997-1 + EN 1537 partial factors)
   design? EN 1537 / EC7 anchor factors were not reached this session.

---------------------------------------------------------------------------------------------------------------

## 4. Block display and the "Block" window

### 4.1 What existing software shows

| Software | What is shown (public docs) | Status |
|---|---|---|
| SWedge (Rocscience) | Wedge Information panel in the sidebar for every view, filterable by check boxes ("Factor of Safety, wedge weight, wedge volume, etc."); FS also printed at the top of the Perspective view; Info Viewer = full listing of inputs and results; views: 3D Wedge View, Stereonet View, Wedge View; grayscale option | [SW] "Wedge information" [V] |
| SWedge theory | computed: wedge volume, face areas, normal vectors of every plane, then FS | SWedge Theory Manual (tetrahedral wedges) [S, search snippet] |
| UnWedge | Wedge information in sidebar, Info Viewer, data tips; in Multi-Perspective and End Wedges views each pane shows its wedge's info; filter: volume, weight, excavation face area, support pressure (0 when FS > design FS) | [SW] UnWedge "Wedge information" [S, search snippet] |
| RocSlope3 (Rocscience) | all removable blocks from joint intersections, volumes and FS, key blocks and successive unravelling; reads ShapeMetriX joint files | Rocscience marketing / geoengineer.org [S] |
| RocPro3D, Coltop3D, ShapeMetriX, Sirovision, FracMan, DiAna | not checked this session (no public block-window docs found) | open |
| Research | Buyer et al.-type workflow: raw TLS points + Block Theory (Goodman & Shi 1985) -> removable blocks -> 3D stability -> visualised (RMRE 2019, doi 10.1007/s00603-019-01935-0, abstract only) [S]; Mineo et al. block size distribution and shape class [S] | partial |

No source with a standard stability colour code was found. SWedge/UnWedge colour by wedge and show the FS as
text; open-pit practice reports classes in tables, not colours.

### 4.2 FS thresholds

- Permanent civil rock slopes: FS 1.5 long-term ([PRE] p. 12 via DESIGN_E5, already TARGET_FS = 1.5 in code).
- Caltrans: "use a minimum factor of safety of 1.5" when a bridge abutment or critical structure is involved [CT] [V];
  otherwise refer to their landslide module (typically 1.3 for slopes, [U]).
- USACE slope sample problem designs bolts for FS = 1.1 [USACE] p. 3-55 [V] (1980, temporary-type example).
- Open pits (Read & Stacey 2009, ch. 9 Wesseloo & Read, Table 9.9) commonly quoted [U]: bench FS 1.1; inter-ramp
  1.15-1.3; overall 1.2-1.5 depending on consequence.
- Eurocode 7 (EN 1997-1:2004 Annex A, Table A.4, DA1-C2/DA3) partial factor 1.25 on tan phi' and c' [U, standard
  value, not re-read]: for pure-friction sliding this equals FS 1.25 on strength.

### Recommendation for DSEPy (section 4)

1. **Colour classes** (user scheme kept): yellow = not assessed (E5 not run, or status "unknown"); green = not
   removable; blue = removable, FS >= target (default 1.5); orange = removable, 1.0 <= FS < target; red = removable,
   FS < 1.0. This matches `limit_equilibrium.classify` (unstable / marginal / stable with TARGET_FS 1.5) once
   "not removable" gets its own status (see §5 item 6). Add a dashed outline or a label for colour-blind users
   (red/green), and print the FS in the block label like SWedge.
2. **Block window fields** (SWedge/UnWedge-like, plus point-cloud items): id; mechanism (planar / wedge / toppling /
   sliding+toppling / falling) and key-block class; removable yes/no; volume (m3); weight (kN, gamma); centroid
   (E, N, Z); height and largest dimension; free-face area and its dip/dip direction; for each bounding joint face:
   set id (in set colour), dip/dip direction, area, persistence-limited or not, normal force, phi/c or JRC/JCS used;
   sliding direction (trend/plunge; line of intersection for wedges); FS static, with water, with seismic, governing
   case; status class; required force T* (kN, trend/plunge); bolt design summary (mode, n, length, cost); data
   source (cloud, crop, date). Allow hiding fields (SWedge filter idea).
3. **Front view**: look from outside the slope **along the horizontal projection of the outward normal of the block's
   largest free (GROUND) face**, z up (what a person standing in front of the slope sees); fall back to the free-face
   normal itself when the free face dips < ~20 deg (near-horizontal top faces), then "up" = up-dip direction.
   Topography transparent, joint faces in set colours, sliding direction as an arrow. Optional second view: section
   through the centroid parallel to the sliding direction (the classic Hoek & Bray / RocPlane 2D section).
4. Open questions for the user: colour for "ambiguous / error" blocks (today status "unknown")? Show bolts in the
   block window? Is FS 1.5 the right target for all users (temporary works use ~1.2-1.3)?

---------------------------------------------------------------------------------------------------------------

## 5. Consistency check of E5 + E7a against the state of the art

Checked: dev/DESIGN_E5.md §2, §3, §5; dev/DESIGN_E7.md; bolt_design.py defaults; bolt_catalogue.LOAD_FACTOR;
limit_equilibrium.classify / solve_block.

Consistent:
- Active force in FS (T cos theta tan phi in the numerator, -T sin theta in the driving force) = SWedge "active"
  definition ("decrease the driving force") [SW V] and Hoek PRE eq. 5. Passive convention planned as a flag =
  SWedge passive ("increase the resisting force") [SW V].
- Optimum direction: tan beta = tan phi / F* (active) and tan beta = tan phi (passive), beta from the plane
  up-dip. For F* = 1 this is the Hoek & Bray / Wyllie & Mah optimum (bolt at phi to the sliding plane). Re-derived
  here: both correct. SWedge help confirms "passive support will always give a lower FS than active" [SW V].
- Hand check t = W (F sin psi - cos psi tan phi)/(F cos psi + sin psi tan phi): re-derived, correct.
- Design load 0.7 x yield: for B500 bar (yield/UTS ~0.87) = 0.61 UTS, for 950/1050 threadbar 0.63 UTS, for
  R32-280 hollow bar 0.55 UTS; PTI limit 0.60 UTS [UFGS V], NZGS 0.8 yield (ULS) [V]. Close to the codes; slightly
  above PTI for threadbar (0.63 > 0.60).
- Rock-grout bond values: at or below the low end of PTI/FHWA ranges (conservative).
- Marginal class 1.0 <= FS < 1.5 = usual permanent-slope practice.

Inconsistencies / gaps found (with evidence):
1. **Tensioned bolts with no free length.** E7 designs bolts as active tensioned forces with lock-off t_req/n
   (DESIGN_E7 §2.3), but the length is "through the block + L_bond" (§2.5, bolt_design.design_option) with no free
   length, and 1e proposes 0.5 m. Codes require >= 3 m (bar) free length for a tensioned anchor so the lock-off load
   survives seating and creep ([NZGS] p. 11; PTI; [UFGS] 4.6 m default). Either design as passive dowels or apply
   tensioned-anchor free lengths (see §1).
2. **Bond zone starts at the joint.** No margin beyond the rear joint today (1f). Codes: >= 1.5 m beyond the failure
   surface for anchors (GEC 4 Fig. 37 via [ISS]; AASHTO via [CT]).
3. **Minimum bond length 1.52 m** (Hubbell, l_bond_min) vs **3 m** in NZGS and PTI for prestressed anchors. 1.52 m is
   acceptable only for small passive dowels; for tensioned mode use 3 m.
4. **Grout-bar bond not checked** (named skip in DESIGN_E7). For hard rock it is near-governing (§3 item 2).
5. **Dowel shear not counted** (named skip). Literature: fully grouted bolts across a joint add shear resistance;
   bolt shear capacity tends to ~75 % of tensile capacity in hard massive rock [CH p. 3, S, citing lab work];
   Spang & Egger (1990, RMRE 23:201-229) ~70 tests on fully bonded untensioned bolts; optimum inclination to the
   joint 30-60 deg, least displacement at 40-50 deg (Egger & Zabuski 1993 quoted in a 2023 review, [S]). Pellet &
   Egger (1996, RMRE 29:73-97) analytical model (not read). This is in the same range as DSEPy's beta = phi
   optimum (30-40 deg for usual phi). Recommendation: keep shear off by default (SWedge also makes it an option,
   "Use shear strength", and applies the orientation efficiency only to tension, [SW V]).
6. **"Not removable" is reported as status "stable"** (limit_equilibrium.solve_block: default status="stable",
   returned unchanged when not row["removable"], ~line 642). The 1d colour scheme needs green (not removable)
   separate from blue (removable, stable): add status "not_removable" (or derive the colour from `removable` +
   status). Status "unknown" (mechanism ambiguous/error) needs a colour too (yellow = not assessed fits).
7. **Bond sized on the bar's design load P_d** (default `bond_for="bar"`) while lock-off is t_req/n <= P_d: the bond is
   on the safe side (sized for the full bar), fine for active bolts; but for passive dowels the bond must at least
   match the steel capacity used, so keep "bar" as default. No inconsistency, just note it in the design note.
8. **Plunge limits 0-60 deg with "no upward holes so grout fills by gravity"**: a horizontal hole (plunge 0) does not
   fill reliably by gravity either; common practice drills at least ~5-15 deg below horizontal or uses a grout tube
   from the hole end [U; PRE14 pp. 4, 7 describes tube-from-the-end grouting, V]. Suggest plunge_min default 5-10
   deg, or keep 0 and state "grout tube to hole end".
9. **Toppling with bolt moments through the centroid** (named skip): the real head position matters for toppling
   (bolt moment arm); already flagged in DESIGN_E7, still open.

### Recommendation for DSEPy (section 5)

- Fix items 1-3 by the passive/tensioned mode (section 1); item 4 by the grout-bar check (section 3); item 6 before
  coding 1d (status "not_removable"). Items 5, 8, 9: design-note decisions for the user.
- Default mode for small slope blocks: **passive fully grouted dowel**, FS with the passive convention (E5 flag),
  optimum direction tan beta = tan phi. Tensioned mode for large blocks, with code free/bond lengths and lock-off
  <= 70 % UTS [UFGS] (today 0.7 x yield, U171).
- Open question for the user: should the passive convention become the default FS for bolted blocks (it gives a
  lower FS, so more bolts, [SW])?
