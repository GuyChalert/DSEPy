# C - Lithology zones (task 1h), and consistency of DSEPy with the state of the art (s82)

Written 2026-12-18 by a research agent (no code changed, nothing committed). Simple English.
Marks: **[P]** = read on the page in the source (page given); **[S]** = secondary source or search snippet only;
**[V]** = from memory / not opened, verify before any number goes into code. Rocscience and RocPro3D only via public
help pages (clean room). Bolting (A_bolting_blocks.md) and rockfall ground classes (B_rockfall.md, task 1i) are not
repeated here.

Code read: facet_export.py (roughness, JRC), rock_blocks.py (facet_polygons, fuse_pieces), kinematics.py
(friction, removable, mode_analysis), keyblock.py (_block_class), kinematics_cc.py (disc_from_cloud),
limit_equilibrium.py (barton_bandis_phi), gui_state.py (cloud metadata), stereonet.py (_cluster_plane_groups,
Fisher K). Notes read: SPEC E1-E5, DESIGN_U8, DESIGN_E3 §1-3, DESIGN_E4, FINDINGS §43-§46.

---------------------------------------------------------------------------------------------------------------------

## 1. Geological boundaries / lithology zones (task 1h)

### 1.1 How existing software stores "zones"

| Software | What a zone is | How it is drawn / stored | Source |
|---|---|---|---|
| RocFall3 (Rocscience) | "Material region" on the 3D terrain; each material = colour, Rn, Rt, friction angle (lumped mass) or Rn + dynamic friction (rigid body), each with an optional statistical distribution; a "Common Types" library gives typical values | User draws a polygon ("Draw New Region ... drawing a polygon which selects the material region"); or "Automatic Material Assignment" = segmentation of a top-down texture image into <= 20 colour classes, "vertical projection" onto the terrain. Help pages say nothing on overlap priority or on importing regions (no DXF/SHP import listed) | rocscience.com/help/rocfall3 .../materials/define-materials, .../automatic-material-assignment, .../material-regions/add-new-material-region [P, help pages read 2026-12-18] |
| RocFall 2D | Materials assigned to slope segments (polyline pieces) | per segment | RocFall help "coefficient of restitution", "predefined materials" [S] |
| Rockyfor3D | Integer raster `soiltype` (0-7) + rasters rg70/rg20/rg10 (roughness), same grid as the DEM | ESRI ASCII / GeoTIFF; class -> Rn table (Table 3.3 p. 14 of the manual) | already in research_s82/notes_A_ground.md [P by agent B] |
| RocPro3D | Public pages on how terrain materials are assigned not found in this search | - | not verified; do not claim anything |
| GeoRock 3D (GeoStru) | "Materials assignment" page exists (materials on terrain zones) | not opened | help.geostru.eu/georock3d [S] |
| CloudCompare Compass plugin (Thiele et al. 2017) | "GeoObject" with interior, upper and lower boundary; Map Mode stores traces in the active GeoObject | Trace tool = least-cost path on the cloud; the **Gradient** cost function is "excellent for tracing contacts between lithologies"; "Fit plane to GeoObject" fits a plane to the upper/lower traces ("use with care"). Export: CSV (planes, traces), SVG, shapefile (polylines), BIN. **Compass does NOT label cloud points by GeoObject** (no classification SF) | CloudCompare wiki "Compass (plugin)" [P]; Thiele S.T., Grose L., Samsu A., Micklethwaite S., Vollgger S.A., Cruden A.R. (2017) Rapid, semi-automatic fracture and contact mapping for point clouds, images and geophysical data. Solid Earth 8:1241-1253, doi:10.5194/se-8-1241-2017 [S, abstract] |
| CloudCompare core | Any per-point scalar field (SF) | SF = float32 per point (exact integers up to 2^24); the Segment (scissors) tool splits a cloud by a screen polygon; "Add constant SF"; "Merge"; "Interpolate from another entity" (SF transfer between clouds/meshes, nearest neighbour or kNN) | CloudCompare wiki / menus [V menu names in 2.14] |
| CloudCompare LAS I/O | Standard "Classification" field + "extra bytes" for any other SF | An SF named exactly `Classification` (case-sensitive) is written to the LAS classification slot; other SFs go to the "Extra fields" tab of the save dialog (LAS 1.4, point format >= 7 needed for colour + extra fields in one report). Class **labels/names are not stored in LAS** | CloudCompare forum threads (admin answers), p=26096, p=12258 [S] |
| Leapfrog Geo / Move | 3D geological model: contacts (surfaces) from points/polylines/planes interpolated implicitly into volumes; each volume = a unit with properties | volumes, not surface labels | [V] general knowledge, no page opened |
| Research | Lithology from clouds: colour/intensity/hyperspectral + geometry classifiers (e.g. CANUPO, Brodu & Lague 2012, ISPRS J 68:121-134 [V]; 3DMASC, Letard et al. 2024 [V]); Compass contacts (Thiele 2017) | classification SF | [V] |

Main lesson: every tool keeps the zone as **an integer class on the surface** (region / raster cell / SF value) plus
**a material table** elsewhere; only the 3D modelling tools (Leapfrog, Move) extend contacts into the rock volume.

### 1.2 Format limits for a zone id

| Format | Per-point zone id? | Notes |
|---|---|---|
| CloudCompare BIN | yes (all SFs) + **object metadata** | only format that keeps the metadata (DSEPy already stores JSON in metadata: gui_state.py `setMetaData(STATE_KEY, json)`) |
| LAS / LAZ | yes: `Classification` (uint8) or an extra-bytes field | LAS 1.4: classes 0-63 reserved for ASPRS standard classes (2 = ground ...), **64-255 user definable** [V, LAS 1.4 R15 Table 17]. Names of classes are not stored. Extra bytes keep the field name. |
| PLY | yes: vertex property (CloudCompare writes `scalar_<name>`) [V naming] | works for clouds AND mesh vertices |
| ASCII (XYZ/TXT/CSV) | yes: a column | no names for classes |
| OBJ | **no** per-vertex scalar | only vertex colours (non-standard extension) or groups / materials (`usemtl zone_3`) per face |
| DXF | no per-point scalar | zone as **layer name** per 3DFACE/POLYLINE (DSEPy already writes layer-per-thing DXF with ezdxf) |
| SHP (from Compass) | polylines only | boundaries, not labels |

### 1.3 Which properties each DSEPy module needs per zone

Properties are per zone and, for joints, per (zone, set). A lithology zone is NOT a rockfall ground class
(scree on top of limestone): keep two separate fields (see 1.5).

| Module | Property (unit) | Today in DSEPy | Typical-value source |
|---|---|---|---|
| all | name, colour, unit weight gamma (kN/m3) | one gamma (27, U44) | ranges by rock type in Wyllie & Mah 2004 / Goodman 1989 Table 3.1 [V]; e.g. granite ~26-27, limestone 26-27, sandstone 22-26, shale 22-26, basalt 28-29 kN/m3 [V, textbook ranges] |
| E3/E5 joints, Mohr-Coulomb | phi (deg), c (kPa) per set | per set + per facet (kinematics.friction: facet > set > global) | Wyllie & Mah 2004 Table 4.1 friction classes (low 20-27 schist/shale/marl, medium 27-34 sandstone/siltstone/gneiss/slate, high 34-40 basalt/granite/limestone/conglomerate) [V]; granite basic friction 31-35 dry, 29-33 wet (Coulson 1972 via secondary) [S] |
| E5 Barton-Bandis | phi_r (or phi_b + Schmidt r, R), JRC, JCS (kPa), waviness i | per set dict (limit_equilibrium.barton_bandis_phi, BB_KEYS) | eq. 6 and phi_r = (phi_b - 20) + 20 r/R eq. 7: Hoek, Practical Rock Engineering (PRE), chapter "Shear strength of rock discontinuities" p. 5 [P, src-cache/s18/hoek_pre_full.txt]; JCS from Schmidt hardness: same chapter Fig. 7 [P]; scale corrections JRC_n, JCS_n (Barton & Bandis 1982): same chapter p. 6 [P] |
| future rock-mass check (large blocks, non-structural failure) | sigma_ci (MPa), m_i, GSI, D | none | Hoek PRE "Rock mass properties": Table 2 field estimates of UCS, Table 3 m_i by rock group (e.g. granite 32, sandstone 17, limestone 9-12, shale 6) [P, s18/hoek_pre_full.txt lines 7123-7230] |
| E7 bolting | rock-grout bond strength tau_bond (kPa) for the zone the **bond length** lies in | one value | see A_bolting_blocks.md (not repeated) |
| E6 rockfall source | block density (gamma / g), block size/shape per zone (from set spacing), fragmentation | one user volume | B_rockfall.md; Palmstrom block volume Vb from spacings (see 2.2) |
| E6 rockfall ground | Rn, Rt, friction/rolling, roughness | one material (U146) | task 1i, B_rockfall.md (separate ground-class field) |

### 1.4 Which zone a block / joint / bolt belongs to (3D problem)

The zone SF only labels the **exposed surface**. A block lies behind the face; a contact that dips into the slope puts
the back of a block in another unit. Options, simplest first:
1. Block zone = majority zone of the scanned points on its free face(s) (area-weighted). E3 already finds the
   free-face points (U184 test: point within 2 spacings of the free face). Cheap, no new geometry.
2. Optional contact planes: for each boundary the user may fit a plane (Compass "Fit plane to GeoObject", or DSEPy
   fits a plane to the boundary polyline); zone behind the face = side of the plane. This is what the 3D
   modelling tools do in a simple form. A bedding/formation contact is often itself a weak plane: offer "use
   the contact as an extra discontinuity" (set id = contact).
3. Bolt bond strength: zone at the bond-length midpoint (points behind the face via option 2; else the collar zone).
4. Joint properties: per (zone, set); a face takes the zone of its block (option 1) unless a facet override exists.

### 1.5 Recommendation for DSEPy (1h)

**Storage (design choice):**
- One SF on the cloud: **`DSE_Zone`** (float32 SF holding integers; 0 = not assigned -> "default zone" =
  today's global values). Separate SF **`DSE_Ground`** for the rockfall ground classes (task 1i), because
  lithology and ground cover differ.
- Zone table (JSON): `{"version":1, "zones":[{"id":1,"name":"Limestone","colour":"#...","gamma":26.5,
  "phi":..,"c":..,"barton":{"phi_r":..,"jcs_kpa":..,"jrc":..,"i":..},"sets":{"J1":{...overrides}},
  "tau_bond_kpa":..,"rockfall":{"density":..}}]}`. Saved twice: (a) in the cloud's metadata, key `DSE_Zones`
  (same mechanism as gui_state.py; kept only in CloudCompare .bin); (b) a sidecar `<cloud name>.dse_zones.json`
  in the cloud file's folder (default folder rule U27), the portable copy. On load: metadata if present, else
  sidecar; warn if a zone id in the SF has no table row.
- pycc calls DSEPy already uses (grep of the repo): `addScalarField`, `getScalarFieldIndexByName`,
  `getScalarField(i).asArray()`, `setCurrentDisplayedScalarField`, `showSF`, `computeMinAndMax`,
  `setMetaData / getMetaData / hasMetaData`, `getSelectedEntities`, `FileIOFilter.SaveToFile / LoadFromFile`.
  pycc docs confirm `setMetaData(key: QString, data: QVariant)`, `getMetaData(key)` (None if missing),
  `hasMetaData(key)`, `ccGenericMesh.getAssociatedCloud()`, `ccPolyline.computeLength / segmentCount /
  samplePoints` (tmontaigu.github.io/CloudCompare-PythonRuntime, data_structures page) [P]. No pycc call for the
  Segment tool or Compass: DSEPy must do the polygon test itself (numpy).

**Digitizing workflow (user, in CloudCompare; design choice):**
1. Easiest, no new code: Segment tool (scissors) around a zone -> "Segment In" -> Edit > Scalar fields > Add
   constant SF `DSE_Zone` = id on the part -> repeat -> Edit > Merge (same SF name merges) [V menu names in
   2.14]. Downside: splits and re-orders the cloud (DSEPy SFs travel with the points, so this is safe).
2. Better (DSEPy tool, small code): user draws **closed polylines** (CloudCompare polyline tool, or Compass
   Trace with the Gradient cost along the contact, then close it) and names each one `zone_<id>`; DSEPy
   "Zones from polylines": project points and polygon onto the polygon's own best-fit plane, point-in-polygon
   (matplotlib.path, already a dependency through the stereonet), write `DSE_Zone`. Overlaps: last polyline wins
   (log it). Open polylines (boundaries only) would need a flood fill on the kNN graph with seeds: later.
3. A LAS from elsewhere with a classification: copy `Classification` into `DSE_Zone` (ids 64-255 user range).

**Cloud -> mesh:** mesh vertices are a ccPointCloud (getAssociatedCloud), so they can carry `DSE_Zone`. Transfer by
**nearest neighbour** (never by averaging: ids are categories) with scipy cKDTree (already used in DSEPy),
or CloudCompare's "Interpolate from another entity" with the nearest-neighbour option [V]. Triangle zone =
majority of its 3 vertices (tie: zone of the nearest cloud point to the centroid).

**Export:** BIN (everything), LAS/LAZ (`DSE_Zone` as extra bytes; optional copy to `Classification` = 64 + id,
id <= 191), PLY (SF as vertex property, clouds and meshes), CSV/XYZ (column). OBJ: one group/material per zone
(`usemtl zone_<id>`). DXF: layer `ZONE_<id>_<name>`. Always write the sidecar JSON next to the export.

**Defaults:** no zone = today's behaviour (one material). Zone property defaults left empty (inherit global)
except name/colour; the table offers typical ranges with their sources (1.3), marked "typical, not site data".

**Open questions for the user:**
- Q1: block zone by free-face points only (option 1) or also contact planes behind the face (option 2)?
- Q2: polygons projected on their own best-fit plane: good for one cliff; for a slope seen from several sides, allow
  "projection along the view direction" instead?
- Q3: should a lithological contact also act as a discontinuity in block search?
- Q4: per-zone joint sets (sets differ between units) or one set list with per-zone properties?

---------------------------------------------------------------------------------------------------------------------

## 2. Consistency of DSEPy's modules with the state of the art

### 2.1 E1 - sets, facets, roughness, JRC

Background: DSE (Riquelme et al. 2014, Comput. Geosci. 68:38-52 [V pages]) gives sets from point normals (KDE of
poles) and clusters of coplanar points per set; spacing on the plane offset D (Riquelme et al. 2015, Eng. Geol.
195:185-195, doi:10.1016/j.enggeo.2015.06.009 [S]); persistence along dip and strike from cluster extents
(Riquelme et al. 2018, Rock Mech. Rock Eng. 51(10):3005-3028, doi:10.1007/s00603-018-1519-9 [S]). A DSE
"cluster" is therefore all coplanar points of a set with the same D, not one joint (FINDINGS §43). DSEPy's split
into touching patches (U183) is an improvement over DSE, not a deviation. The review of Battulwar et al. (2021,
JRMGE 13(4):920-936, doi:10.1016/j.jrmge.2021.01.008 [S]) says roughness is still not well built into automated
point-cloud workflows, and block size algorithms from 3D models are lacking: DSEPy is on open ground here.

Inconsistencies found (code + evidence):

**I1 - JRC amplitude is a 3D peak-to-valley, Barton's "a" is a 2D straight-edge amplitude (medium).**
`facet_export._patch_roughness`: `jrc_barton_amplitude(roughness_p2v_nc_m, ptp(points @ down))`, with p2v = range
of the median-filtered distances of the WHOLE patch to its LS plane. Barton's chart (Barton 1982 via Hoek PRE
"Shear strength of rock discontinuities" Fig. 6 p. 8, as cited in facet_export) uses the maximum amplitude of a
**profile** under a straight edge of length L. Over a 2D patch the 3D range takes the worst of many profiles and
any curvature, so it is biased high. Fix: for each down-dip profile (the grid already built for Z2 in
`_roughness`), a_j = max distance below the chord of that profile; JRC from the median a_j and that profile's L;
keep 3D p2v only as a column.

**I2 - "JRC > 20 blank, then average the rest" hides the roughest patches (medium).**
`_patch_roughness` sets JRC > JRC_MAX to NaN; `facet_metrics` averages only finite values -> the cluster value
is biased low with no flag (FINDINGS §46: 6 facets fully blank). A JRC above 20 at metre scale means the
amplitude is waviness (or the patch holds a step/second joint), which Barton-Bandis handles with a waviness /
Patton angle i, not JRC (Hoek PRE same chapter: JRC must be estimated "for the full scale surface", scale
section p. 6 [P]; Swedge waviness angle, DESIGN_U8 §5 [P there]). Fix: add `n_patches_jrc_blank` (or the
fraction); if > 50 % blank, blank the facet value; route the excess amplitude to a suggested i
(atan(2a/L) - atan(2a20/L), own choice to confirm) instead of dropping it.

**I3 - no resolution / noise floor on JRC (medium).**
With noise sigma and length L the smallest JRC that can be seen is about k(L)·3·sigma/L. Example: drone cloud,
sigma ~ 1 cm, L = 2 m, k(2 m) ~ 457 -> JRC_min ~ 7. Below that, JRC is "smooth within noise", not a value.
Poropat 2008 (SHIRMS, sect. 4.2) and Bitenc et al. 2019 (ISPRS Arch. XLII-2/W13:935) already warn that range noise
inflates roughness (DESIGN_U8 §1). Fix: column `jrc_min_detectable` from the residual std (dist - median filtered)
of the patch; print JRC < floor as "< floor".

**I4 - jrc_z2_dip at 2 x point spacing (medium-low).**
`PROFILE_STEP_K = 2.0` gives a 10-20 cm step; Tse & Cruden's fit is for a 1.27 mm step on enlarged profiles
(facet_export docstring, Nikiema 2024 Table 1 p. 3). Z2 falls strongly with step (Yu & Vayssade 1991), so this
column is ~0 for every real facet. The docstring calls it a "lower estimate"; in the report it reads like a JRC.
Fix: rename to `z2_index_dip` in the report, or hide `jrc_z2_dip` unless the step is <= 2 mm.

**I5 - field-scale JRC vs scale correction (consistency, low).** The amplitude route already gives JRC at field
length (DESIGN_U8 §7.2: do not scale again) - consistent, and `limit_equilibrium.barton_bandis_phi` applies no
scale law - good. But JCS is typed as a lab value; Barton & Bandis 1982 scale it down with length (JCS_n =
JCS_0 (L_n/L_0)^(-0.03 JRC_0), Hoek PRE p. 6 [P]). Fix: optional "JCS is lab scale (100 mm)" flag per zone/set ->
scale with the facet length L_dip.

**I6 - measured JRC does not reach E5 (gap, low).** E5 takes JRC typed per set; the E1 CSV column is info only. Fix:
per (zone, set) default JRC = median of the set's facet JRC values in that zone (with the n and blank count
shown), user can override.

Sound as is: noise median filter (Poropat 2008 Tables 1-2); patch split (U183); Barton-Bandis caps (U24/U25);
roughness std/p2v columns (same idea as CloudCompare "Roughness").

### 2.2 E3 - block identification and persistence

Background (methods): convex-piece subdivision + fusion across fictitious joints (Warburton 1985; Yu et al. 2009;
Boon, Houlsby & Utili 2012/2015 rock slicing [S, cached s14/boon.txt]) - what DSEPy does; face tracing (Lin,
Fairhurst & Starfield 1987, IJRMMS 24(6):331-338 [V]); polyhedral modelling with finite joints and stochastic
DFN (Elmouttie & Poropat 2010, IJRMMS 47:544-552 [V]; Elmouttie & Poropat 2012, in-situ block size
distribution, RMRE 45:401-407 [V]); GeneralBlock (Fu & Ma, e.g. 2014 TUST "Extended key block analysis" [V]);
block shape (Kalenchuk, Diederichs & McKinnon 2006, IJRMMS 43(8):1212-1225, MBSC alpha/beta [V]); block volume
from spacings (Palmstrom 2005, TUST 20:362-377, Vb = S1 S2 S3 / (sin g1 sin g2 sin g3) [V]); persistence from
clouds and censoring (Sturzenegger & Stead 2009, NHESS 9:267-287 [V]; Riquelme 2018 [S]); rock bridges
(Jennings 1970 step-path [V]; Tuckey & Stead 2016, Eng. Geol. 208:136-153 [V]). Goodman 1995 (Géotechnique
45:383-423, p. 392 [P, src-cache/s49]): with impersistent joints "the stochastic analyses of simulated joint
networks can be used ... to estimate size distributions for probable key-blocks" (Mauldon 1995), actual block
sizes can be used when joint locations are known, and "there is merit in designing for the maximum key-block
because such a design errs on the safe side".

**I7 - "actual persistence" polygon = convex hull of the whole plane group, not of each joint patch (HIGH, verify).**
`rock_blocks.facet_polygons(groups)` hulls `g["points"]` of each group from `stereonet._cluster_plane_groups`
(all points of one DSE cluster, and clusters with D equal within 1e-5 are grouped). FINDINGS §43/§46: one cluster
spans up to 69 m in a 20 m crop and splits into up to 262 touching patches. The convex hull then covers the gaps
between patches (intact rock) as if jointed, so coverage `>= f_min = 0.95` (DESIGN_E3 2.4) is reached where
there is no joint. Facet export (U183) splits patches; block search does not: the two modules disagree.
FINDINGS §45 (blocks 1.4 m median) suggests the effect is small on the crop, but it is unmeasured. Fix: build
one polygon per touching patch (reuse `facet_export.touching_patches`), store a list of polygons per plane,
coverage = area of (shared face ∩ union of patch polygons) / area(shared face). Test: two patches 10 m apart on
one plane must not cut the rock between them.

**I8 - exposed extent is a lower bound of the joint (medium).** A facet is the visible part of the joint; the joint
continues behind the face (censoring / truncation, Sturzenegger & Stead 2009; Riquelme 2018). "Actual" therefore
under-estimates persistence and block size (unconservative), "infinite" over-estimates (conservative,
Goodman 1995 p. 392). Today the user gets one of two extremes (U39: hull, no dilation). Fix: (a) always run both
and report them as bounds (median and max block per mechanism); (b) an extension factor for the polygon
(dilation by f x its radius, user value, default 1 = today), or (c) later: Monte Carlo persistence from the
set's facet-size distribution (Mauldon 1995; Elmouttie & Poropat 2012).

**I9 - rock bridges hold blocks but give no strength (low-medium).** A shared face with coverage < 0.95 is fused
(intact rock); a face with 0.5-0.95 coverage is treated exactly like 0 coverage. In practice the bridge is the
step-path that may fail (Jennings 1970: c_eff = (1 - k) c_intact on the bridge fraction). Fix: report per block
"min coverage of fused faces" so the user sees near-released blocks; optional E5 check with the fused face as a
sliding face plus bridge cohesion (c_intact from the zone's sigma_ci / tensile strength).

**I10 - no independent block-size check (low).** Add a per-zone Palmstrom Vb from the spacing tool's set spacings
and compare it with the median block of E3 (a factor > 10 apart = warning), and give the IBSD curve
(cumulative volume) per zone and per persistence model; shape factors (Kalenchuk alpha/beta) for the rockfall
block shape (task 1j).

Sound as is: half-space subdivision + union-find fusion (Warburton/Boon); divergence-theorem volume; removability
LP; drop of blocks with no scanned free face (U184); duplicate removal.

### 2.3 E4 - key block theory

**I11 - class names vs Goodman & Shi types (low).** keyblock._block_class returns "not removable", "key block",
"potential key block", "stable". Goodman & Shi's classes are: I key block, II potential key block, III safe
removable block (removable but no sliding mode under the load), IV tapered (not removable), V infinite. DSEPy's
"stable" is type III only; "not removable" merges IV and V at block level (E4a keeps "tapered"/"infinite").
Fix: label "stable" as "safe removable (III)" and show the I-V number in the table/report.

**I12 - rotation labelled as key block (low).** `_block_class` makes any non-stable mechanism a "key block",
including "toppling" and "ambiguous". Block theory's key block is translational; rotational modes (edge rotation,
corner rotation, torsional sliding, slumping) are a separate extension (Mauldon 1992a; Mauldon & Goodman 1990,
1996; Goodman 1995 pp. 400-401, Figs 32-34 [P]). DSEPy's tipping_check covers edge rotation only. Fix: class
"key block (rotation)" for toppling, "unresolved" for ambiguous, so the count of translational key blocks
matches E4a.

**I13 - friction and block size (note).** Goodman 1995 p. 392 [P]: joint friction drops with block weight (Fig. 15),
so the largest similar block is least stable. Set-level E4a uses one phi per set; E5 uses Barton-Bandis with
sigma_n from the block, which captures it. Consistent if the user uses Barton-Bandis; with Mohr-Coulomb, say so in
the report.

**I14 - no maximum key block (optional).** E4a gives JP codes only. The "maximum key block" for a free face
(Goodman 1995 p. 392) bounds the support depth (bolt free length, task 1e/1f). Optional later.

Sound as is: Shi's theorem with Stiemke LP (DESIGN_E4 §3), mode analysis (lifting / single / double face, exactly
one valid mode), worked example Goodman 1995 Table 1 / Figs 24-26.

### 2.4 Recommendation for DSEPy (§2)

Priority fixes (own choices, to confirm):
1. I7: per-patch polygons for actual persistence (reuse touching_patches; one test). Highest value: it makes E1
   and E3 agree, and "actual" is the setting FINDINGS §44 calls honest.
2. I8: report infinite and actual results side by side as bounds; add a polygon extension factor (default 1).
3. I1-I3: JRC from per-profile straight-edge amplitude; count blanks instead of hiding them, excess -> waviness i;
   detection floor column.
4. I11/I12: Goodman type I-V labels; separate rotational key blocks.
5. I4/I5/I6: rename z2 JRC; JCS scale flag; measured JRC as per-(zone, set) default.
Open questions: f_min = 0.95 (U39) vs a rock-bridge strength check; Monte Carlo persistence now or later.

---------------------------------------------------------------------------------------------------------------------

## 3. Workflow consistency

### 3.1 Reference workflows

- Wyllie (2018) Rock Slope Engineering, 5th ed., CRC: chapters run site investigation and geology -> structural
  data and stereonets / kinematics -> rock strength (joints, rock mass) -> groundwater -> planar, wedge, circular,
  toppling analyses (deterministic and probabilistic) -> seismic -> numerical -> blasting -> stabilisation ->
  monitoring; plus a rockfall chapter [V chapter numbers; book not opened].
- Rocscience chain: Dips (sets, kinematics) -> RocPlane / SWedge / RocTopple (deterministic, sensitivity and
  probabilistic FS, water, seismic, support) -> RocFall/RocFall3 (materials, barriers) [help pages; FS
  probabilistic options: RocPlane/SWedge theory manuals cached in src-cache/s18, [V] page].
- Point-cloud reviews: Battulwar et al. 2021 (sets, persistence, spacing, roughness, block size from 3D models)
  [S]; Matasci et al. 2018, Landslides 15:859-878 (3D failure-mechanism susceptibility on steep/overhanging
  slopes, per-cell kinematic tests on the cloud) [V]; Lato & Vöge 2012 and Lato, Diederichs & Hutchinson 2010
  (occlusion / view bias of lidar orientation data) [V]; Sturzenegger & Stead 2009 (persistence censoring) [V].

### 3.2 DSEPy against it

| Step | DSEPy | State of the art | Gap |
|---|---|---|---|
| Data prep (registration, vegetation, ground) | CSF ground exists (csf_ground) | same + noise/occlusion assessment | no occlusion / orientation-bias check (Lato 2010) [V] |
| Sets | DSE KDE + clusters; Fisher K per family (stereonet.compute_fisher_k_by_family) | same | none major |
| Spacing / persistence | DSE spacing; persistence from cluster extents | censoring-corrected trace/size statistics | I7, I8 |
| Roughness / strength | E1 columns; E5 Barton-Bandis typed per set | Barton-Bandis + scale, waviness | I1-I6 |
| Lithology / zones | none (task 1h) | material per zone (RocFall3), units (3D models) | §1 |
| Kinematics | Markland + block mode analysis (E3) | Dips Markland; Matasci per-cell 3D | **order**: DSEPy finds blocks first, Markland only pre-flags; fine (more complete) |
| Key blocks | E4a + E4b | Goodman & Shi | I11-I14 |
| Limit equilibrium | E5: water (fill ratio, crack), seismic kh/kv, target FS 1.5 | same in RocPlane/SWedge | **no probabilistic / sensitivity FS** (only deterministic; Fisher K exists but unused for sampling) |
| Rock mass failure (non-structural) | none | GSI/Hoek-Brown, circular failure (Wyllie ch. on circular) | missing; matters for weak zones (shale, weathered) -> needs zone sigma_ci, m_i, GSI |
| Support | E7 bolts | + shotcrete, mesh, drainage, scaling | see A_bolting_blocks.md |
| Rockfall | E6 | RocFall3/Rockyfor3D/RocPro3D | see B_rockfall.md |
| Monitoring / change detection | none | M3C2 / repeat scans (CloudCompare has M3C2) | optional: link to CloudCompare M3C2, no code |
| Report | HTML | same | add bounds (I8) and uncertainty |

### 3.3 Recommendation for DSEPy (§3)

1. Keep the order (cloud -> sets -> facets -> blocks -> kinematics/key blocks -> LE -> support -> rockfall ->
   report). It matches Wyllie/Rocscience; DSEPy's "blocks before Markland" is stricter than Dips (the stereonet
   still shows the Markland zones).
2. Insert "zones" (1h) right after sets/facets and before blocks, so every later step reads properties by zone.
3. Add uncertainty, smallest first: (a) sensitivity runs of FS on phi, water fill and kh (one table per block
   group); (b) later Monte Carlo on joint orientation (Fisher K, already computed), phi/JRC and water, as RocPlane/
   SWedge "probabilistic analysis" (probability of failure = share of FS < 1) [V pages in the cached theory
   manuals].
4. Report bounds: infinite vs actual (extended) persistence (I8).
5. Water and seismic are already in E5 (fill ratio, crack water, kh/kv): consistent; consider a "drained /
   half / full" preset row in the report.
6. Missing but large: rock-mass (non-structural) failure for weak zones (Hoek-Brown/GSI per zone, circular
   failure) - flag weak zones in the report rather than compute, until the user asks.
7. Optional: occlusion check (fraction of each set's expected poles hidden from the scan viewpoint) [V method].

Open questions: probabilistic FS now or after E8? Is rock-mass failure in scope?

---------------------------------------------------------------------------------------------------------------------

## Sources opened in this run
- CloudCompare wiki, Compass (plugin): https://cloudcompare.org/doc/wiki/index.php/Compass_(plugin)
- pycc docs: https://tmontaigu.github.io/CloudCompare-PythonRuntime/python/pycc/data_structures.html
- RocFall3 help: https://www.rocscience.com/help/rocfall3/documentation/materials/define-materials ,
  .../materials/automatic-material-assignment , .../materials/material-regions/add-new-material-region
- CloudCompare forum (LAS classification / extra bytes): https://cloudcompare.org/forum/viewtopic.php?p=26096 ,
  https://mail.cloudcompare.org/forum/viewtopic.php?p=12258
- Riquelme 2018 record: https://link.springer.com/10.1007/s00603-018-1519-9 ; Battulwar 2021 record (DOAJ, 403 on fetch)
- Cached: src-cache/s18/hoek_pre_full.txt (Hoek PRE shear strength chapter pp. 5-8, rock mass Tables 2-3);
  src-cache/s49/goodman1995.txt (pp. 392, 400-401); research_s82/notes_A_ground.md (Rockyfor3D soiltype).
