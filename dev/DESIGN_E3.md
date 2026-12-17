# DESIGN_E3 - kinematically unstable rock volumes (tab "Kinematics")

Status: design note (SPEC §3 E3.2), s14, before code. Items marked **own choice (to confirm)** wait for U38-U41.
Sources: **[V]** = page (or equation number) not checked in the original; check it before the number goes
into a docstring. Books I could not open: Hoek & Bray 1981, Wyllie & Mah 2004, Goodman 1989, Goodman & Shi
1985, Markland 1972, Goodman & Bray 1976, Hocking 1976, Warburton 1981. Their content below is the
textbook statement, cross-checked where said against open pages (Rocscience Dips public help, Boon et al.
preprint, Yagoda-Biran & Hatzor 2013). Cache: `src-cache\s14\notes.txt`. Clean room: Rocscience public help only.

Conventions (DSEPy, `tests/synthetic.py`, `stereonet.f_vnorm2clar_v02`): x = East, y = North, z = Up,
metres, degrees. A plane is `n·x + D = 0` with `n` the unit upward normal and `D = -n·centroid`
(as `stereonet.merge_coplanar_clusters`, stereonet.py:1547). Lines are (trend, plunge), plunging down.
Gravity g = (0, 0, -1). Numerics: numpy + scipy only (U2 own choice, SPEC §5).

## 1. Discontinuity model (input, both ways)

Both options start from the merged clusters (`merge_coplanar_clusters` → scalar fields DS, cl, A, B, C, D)
and the plane groups of the spacing tool (`stereonet._cluster_plane_groups`: one group per (set, D) with
`normal`, `D`, `cluster_ids`, `points`). No new clustering.

- **Infinite persistence**: one plane per group, `polygon = None`.
- **Actual persistence**: the same plane plus its extent polygon, built exactly as `analyze_persistence`
  does (stereonet.py:2279): points projected on (dip axis, strike axis) of the plane, 2D convex hull,
  lifted back to 3D. Own choice (to confirm, U39): convex hull of the facet points, no dilation.
  (DSEPy's facet shapes from Settings, U29, can replace it later through the same field.)

Data structures (plain arrays and dicts, as the rest of DSEPy; module `rock_blocks.py`):

```text
Discontinuities = dict(
    normals  (N, 3) float   unit upward normals
    offsets  (N,)   float   D, plane n·x + D = 0
    set_ids  (N,)   int     DS family id (> 0)
    plane_ids (N,)  int     group plane_id inside the set (spacing-tool numbering)
    polygons list[N] of (k, 3) float or None   None = infinite persistence
    phi_deg  (N,)   float   friction angle per plane, NaN = use set / global value (section 4)
    c_kpa    (N,)   float   cohesion, NaN = use set / global value)
Piece (one convex polyhedron) = dict(
    halfspaces (m, 4)  rows [a, b, c, d], inside = a·x + d <= 0 (scipy form; Qhull facets map back to labels)
    labels     (m,)    int  index into Discontinuities, or GROUND = -1, BOX = -2 (artificial limit)
    vertices (v, 3), volume, centroid)
Block = dict(
    id, pieces [Piece], faces [dict(label, polygon (k, 3), m = unit normal pointing INTO the block,
    area, free = label == GROUND)], volume, centroid, sets (sorted tuple of set ids),
    open (bool: touches BOX, so not closed by real surfaces), slope_face (dip, dipdir) local,
    removable, mode, mechanisms, ignored)
```

## 2. Block identification

### 2.1 Where to look: windows along the slope (limits the combinatorics)
Blocks are built by **sequential subdivision** of a rock domain, one discontinuity at a time; every cut
splits a convex piece into two convex pieces (Warburton 1985, C&G 11(6):707-712; Heliot 1988, IJRMMS
25(3):127-138; summary in Boon, Houlsby & Utili, preprint "A new rock slicing method based on linear
programming", lines 53-67, cached). Unlike face-tracing (Lin, Fairhurst & Starfield 1987; Jing 2000), it
needs only half-space intersections.

- The cloud (subsampled) is the ground surface. It is cut into square **windows** in the plane of the
  global mean slope, side `W`, overlap `W/2`. Own choice (to confirm, U40): `W = 4 × max mean spacing`
  of the sets (spacing tool result; fallback 10 m), overlap = W/2.
- Rock domain of a window = the window prism, below the local ground (2.2), above the ground pushed
  inward by `H_max` (max block depth). Own choice (U40): `H_max = 2 × max mean spacing`.
- Only planes that cut the window domain are used (test: the domain vertices are not all on one side).
  Caps (U40): at most 60 planes per window (closest to the window centre first) and 20 000 pieces per
  window; above a cap the window is never truncated: s29 splits it (2.1b; before s29 it was skipped).
- Pieces with a BOX face are `open`: not real blocks (they belong to the rock mass or to the next window).
  They are kept only for the volume check (sum of all piece volumes = domain volume, test 6.1).
- Overlapping windows find the same block twice: deduplicate by faces (U42, `block_key`), keep the copy of
  the nearest window centre. A block is accepted only from a window where it is not `open`; blocks larger
  than the overlap W/2 are found by the bigger windows of 2.1b.

Count: about A·H/(s1·s2·s3) pieces per window (3 sets, spacings s_i); W = 4s, H = 2s → ~32. Caps bite only on dense data.

### 2.1b Multi-scale search (s29; user answer U40/U43/U66 "proceed from small window to bigger windows")
- **Start size**: W_0 = 2 × max mean spacing, H_0 = 1 × max mean spacing (half of the U40 sizes; no
  spacing: W_0 = 5 m, H_0 = 2.5 m). A caller W / H_max is the start size. Own choice (to confirm, U70).
- **Growth**: pass k uses W_k = 2^k W_0 and H_k = 2^k H_0 (×2 per pass, the user's example; the depth grows
  with the side so a pass finds blocks about twice as large in every direction). Overlap W_k/2 as before.
- **Stop rule**: stop after the first pass with W_k ≥ the cloud extent (larger side of its footprint in the
  global mean plane: one window then covers the cloud), or when the next side would pass the optional cap
  `W_max`, or when no window of the pass fitted under the caps (bigger windows only hold more planes).
- **Split, never skip** (caps 60 planes / 20 000 pieces, U40): a window of pass 0 over a cap is split into
  3 × 3 sub-windows of side W/2 at steps of W/4 (overlap half their side, as the grid) and each sub-window
  is run the same way (recursive). Floor: side ≥ W_0/8 (3 splits); a window still over a cap there is
  logged `skipped: over caps at the minimum size` (safety stop; s31: 3 Ouray windows at the 0.625 m floor still exceed 60 planes, U76). Time budget (s31, U73): a window running over 120 s is split like a window over a cap, flagged `over_budget`, warned and listed. A window of
  pass k ≥ 1 over a cap is logged `split: covered by the previous scale`: its 3 × 3 sub-windows of side
  W_k/2 = W_{k-1} would repeat pass k-1, which covered every place with windows of that side and overlap
  (so it is not run again). In words: each place is analysed with the largest window under the caps there.
- **Which copy wins** (same faces, U42 key): the regular copy before a second-pass copy (2.2b), then the
  smaller window (its ground plane is more local), then the nearest window centre. A block of a bigger
  scale whose faces differ but which overlaps a block kept from a smaller scale (its centroid inside the
  kept block or the kept centroid inside it; GROUND rows ignored as in `point_block_ids`) is dropped and
  counted (`overlap_dropped`): different ground planes can cut the same rock into different cells.
- Log per window: scale, side, n_points, n_planes, n_pieces, n_blocks, `over_cap` reason, `split`,
  `skipped`, solver drops (2.3).

### 2.2 Local ground surface (per window, then per block)
- **Plane mode** (default with infinite persistence): mean plane of the cloud points in the window
  (`facet_export.best_fit_plane`, SVD). Rock = the half-space below it. All pieces stay convex.
- **Mesh mode** (default with actual persistence, user can switch): local mesh of the window points,
  2.5D Delaunay in the mean-plane frame with long edges trimmed (`facet_export.mesh_points`, same rule
  as E1, U20). The mesh is a height field `w = g(u, v)` over the mean plane. Each convex piece is cut by
  it column by column: for each ground triangle whose footprint meets the piece footprint, intersect the
  piece with the triangular prism (3 vertical side planes) and with the half-space below the triangle
  plane. Every result is convex (half-space intersection only). The pieces of one column set belong to
  the same block. Exact, no mesh boolean needed. Limit: no overhangs (height field), see risks.
- **Second pass for open blocks (s29, U49 "do 1 but then analyse open blocks separately")**: in mesh
  mode the parts of a piece outside the mesh footprint are dropped and their prism sides get the label
  FOOTPRINT (-3, was BOX): the block is `open`. A block open only by FOOTPRINT faces (no window side or
  bottom BOX face: those are the next scale's job) is closed in a second pass: its parent pieces (the convex
  pieces before the mesh cut) are cut by the local ground plane = best-fit plane of the cloud points within
  0.5 × block max Feret length of the area-weighted centre of its FOOTPRINT faces (≥ 10 points, else the
  window mean plane), i.e. plane mode for that block only; the closed results get `closed_by = "second
  pass"` and the table shows the flag. Shortcut (to confirm, U71): the local plane replaces the mesh over
  the whole block top, also over the part inside the footprint.
- **Local slope face per block** (for the daylight / Markland tests): best-fit plane of the cloud points
  within `r_face` of the block's GROUND faces, `r_face` = 0.5 × block max Feret length (own choice, U40),
  at least 10 points, else the window mean plane. Stored as `slope_face = (dip, dipdir)`.

### 2.3 Convex pieces: half-space intersection
`convex_from_halfspaces(H)`: interior point = Chebyshev centre by `scipy.optimize.linprog`
(maximise radius r s.t. a·x + d + r|a| <= 0; method from the scipy `HalfspaceIntersection` docs), then
`scipy.spatial.HalfspaceIntersection(H, x0)`, vertices → `ConvexHull` (Qhull: Barber, Dobkin & Huhdanpaa
1996, ACM TOMS 22(4):469-483). Radius below `eps_r` (own choice 1e-4 m, U40) = empty piece (sliver). s29 (U57): a piece lost to a solver
failure (linprog status other than solved / infeasible, or a Qhull error) is counted per window
(`dropped_solver` = {chebyshev, qhull}) and logged as a warning; slivers are counted too (`sliver`).
`split_piece(piece, plane)`: two calls with the half-space added once with each sign. This is the one
replaceable primitive **`clip_mesh_by_plane`** of U2 (here specialised to convex pieces); a later
`trimesh` / `manifold3d` version only has to keep its signature.

### 2.4 Finite facets: subdivide, then fuse (non-convex blocks)
With actual persistence a plane only separates rock where its facet exists. Method (clustering of
sub-blocks across fictitious joints: Warburton 1985; Yu et al. 2009, C&G 36(6):953-959; Boon et al.,
lines 61-67):
1. Subdivide with the full plane only the pieces whose cross-section meets the facet polygon.
2. Adjacency: two pieces are neighbours when they have opposite faces with the same label whose polygons
   overlap; shared face = intersection of the two convex polygons (Sutherland-Hodgman clipping in the
   plane frame, 2D, `clip_polygon`).
3. Coverage of a shared face = area(shared ∩ facet polygon) / area(shared). Below `f_min` the face is
   intact rock (a rock bridge): fuse the two pieces (union-find).
   Own choice (to confirm, U39): `f_min = 0.95`. Conservative: a partly cut face holds the block.
4. A block = one union-find component; it may be non-convex. Its faces = the piece faces that are not
   shared with a fused neighbour. Volume and centroid = sums over pieces.
Infinite persistence is the special case "every coverage = 1" (no fusion), so one code path serves both.

### 2.5 Volume and centroid (divergence theorem)
For a closed polyhedron with outward unit normals n_f, face areas A_f and a face point x_f:
`V = (1/3) Σ_f (x_f · n_f) A_f`; centroid from the same face sums over a fan of tetrahedra
`V = Σ det[a - o, b - o, c - o] / 6` (Mirtich 1996, J. Graphics Tools 1(2):31-50 [V pages]).
Cross-check in tests with `ConvexHull.volume`. Used: block volume, weight (E5), centroid (toppling).

### 2.6 Finiteness and removability (Goodman & Shi 1985) - shared with E4
- Finite: a block built here is bounded by construction; `open` blocks (BOX face) are not reported.
  This is the practical form of the finiteness theorem (a block is finite iff its block pyramid is
  empty; Goodman & Shi 1985, ch. on the theorem of finiteness [V chapter, page]).
- Removable (not tapered): there is a direction s with `s · m_i >= 0` for all its **joint** faces
  (`m_i` = unit normal into the block; GROUND faces are free and give no constraint). Test = LP
  (`linprog`: maximise t, `s · m_i >= t`, |s|_inf <= 1); removable iff t* > tol. That is the non-empty
  joint pyramid condition of Shi's theorem (Goodman & Shi 1985 [V page]); for a non-convex block all its
  joint faces enter (conservative). Non-removable blocks are reported as "tapered / stable".
- E4 reuses `removable()` and `mode_analysis()` (3.2) unchanged on its joint-pyramid blocks (U9).

## 3. Kinematic tests

Inputs: φ per face (section 4); lateral limit λ = 20° for planar sliding (Hoek & Bray 1981 ch. 7 [V page];
Wyllie & Mah 2004 ch. 2 [V page]; Dips: user value, tutorial 30°) and λ_t = 10° for flexural toppling
(Goodman 1989 [V]); user answer U38 (2026-12-17), both user-editable.

### 3.1 Markland-type tests on orientations (stereonet level; one per set / pair, per block slope face)
With slope face (ψ_f, α_f), plane (ψ_p, α_p), friction φ:
- **Planar sliding** (Markland 1972 [V]; Hoek & Bray 1981 ch. 7 [V]; Wyllie & Mah 2004 ch. 2 / 6 [V]):
  |α_p - α_f| <= λ, ψ_p < ψ_f (daylight), ψ_p > φ.
- **Wedge sliding** (Markland 1972 [V]; Hoek & Bray 1981 ch. 8 [V]): intersection line I = n_a × n_b
  (trend α_i, plunge ψ_i) with ψ_i > φ and ψ_i < apparent dip of the face along α_i,
  `tan ψ_fi = tan ψ_f · cos(α_i - α_f)` (apparent dip, Hoek & Bray 1981 [V page]). No lateral limit
  (Dips help, wedge sliding page). One-plane vs two-plane sliding: Hocking 1976 (IJRMMS 13:225-226 [V]):
  if the dip direction of one plane lies between α_i and α_f, the wedge slides on that plane alone (then
  the planar test applies to it).
- **Flexural toppling** (Goodman & Bray 1976, ASCE Specialty Conf. Boulder [V pages]; Goodman 1989
  ch. 8 [V page]): planes dipping into the slope, |α_p - (α_f + 180)| <= λ_t = 10° (Goodman [V]; U38
  answered), and interlayer slip `(90 - ψ_p) <= ψ_f - φ`, i.e. the normal plunges less than ψ_f - φ
  (Dips help "slip limit plane dip = slope dip - φ", after Goodman 1980).
- **Direct toppling** (Hudson & Harrison 1997 [V page], as Dips): intersection of two sets plunging into
  the slope inside the face cone; flagged at stereonet level only, the block test (3.3) decides.
These colour the stereogram and pre-flag blocks of flagged sets; 3.2-3.3 decide (mechanisms combine).

### 3.2 Block mode analysis (polyhedral blocks: decides the mechanism)
Resultant r = W·g (weight only in E3; E5 adds water, seismic, bolts). Contact faces i (joint faces) with
normals m_i into the block. Goodman & Shi 1985 mode analysis [V chapter, pages]; Warburton 1981, IJRMMS
18:415-427 [V]; vector form also in Hoek & Bray 1981 wedge appendix [V]:
- **Lifting / falling**: `r · m_i >= 0` for all contact faces → s = r̂ (free fall, always unstable).
- **Single-face sliding on i**: `r · m_i < 0`, s_i = unit(r - (r·m_i) m_i), and `s_i · m_j > 0` for
  every other contact face j (moves off them).
- **Double-face sliding on i, j**: s_ij = ± unit(m_i × m_j) with `s_ij · r > 0`, valid when `s_i · m_j < 0`
  and `s_j · m_i < 0`, and `s_ij · m_k > 0` for every other face k.
- Exactly one mode is valid for a removable block (theorem of the mode analysis, Goodman & Shi [V]); the
  code asserts it and reports "ambiguous" otherwise (numerical edge, logged).
- Friction check (c = 0 in E3, own choice: kinematics uses φ only, cohesion goes to E5, U41):
  single face: slides if |r - (r·m_i)m_i| > N_i tan φ_i with N_i = -r·m_i. Double face: solve the 3×3
  system `r + N_i m_i + N_j m_j - T s_ij = 0` for N_i, N_j, T (Hoek & Bray vector method [V]); slides if
  N_i, N_j > 0 and T > N_i tan φ_i + N_j tan φ_j. This is a FS = 1 test; E5 computes the FS itself.
- Names: `planar` (single face), `wedge` (double), `falling` (lifting), `stable`; any face count.

### 3.3 Toppling of a block (U7: Hoek & Bray block-on-incline chart)
For a block resting on base face i (the single-face sliding face, or the face with the largest N):
- Rectangular block of base b (down-dip) and height h on base dip ψ (Hoek & Bray 1981 ch. 10
  toppling, block-on-incline chart [V figure, page]; Wyllie & Mah 2004 ch. 9 [V]; chart reproduced in
  Yagoda-Biran & Hatzor 2013, Fig. 2):
  stable: ψ < φ and b/h > tan ψ; sliding: ψ > φ and b/h > tan ψ; toppling: ψ < φ and b/h < tan ψ;
  sliding + toppling: ψ > φ and b/h < tan ψ.
- General polyhedral block, **own choice (to confirm, U41)**: the line of the weight through the centroid
  G meets the base plane at P; it topples if P is outside the base contact polygon (the block pivots
  about the down-slope base edge). For the rectangular block this is exactly b/h < tan ψ (P is
  (h/2) tan ψ down-dip of the base centre, the edge is b/2 away), so the chart is a special case;
  the test checks this equality on `synthetic.toppling_column`.

### 3.4 Tipping of wedges and held blocks (s29, user answer U53; no textbook source: own statics)
3.3 covers blocks in single-face mode. A block in double-face mode (wedge) or held ("none") is tested by
the moment of its weight about a **pivot line through two of its contact points**:
- Candidates: every pair (p, q) of contact-polygon vertices (joint faces only) with |q - p| > 0; axis
  a = unit(q - p). Rotation ω a about the line through p: velocity of a point x is v(x) = ω a × (x - p).
- Admissible: every contact vertex x of face i does not move into the rock, v(x)·m_i ≥ -tol (it lifts off,
  or slides along its face; vertices on the line have v = 0). Linear in x, so the vertices of each convex
  contact fragment are enough.
- Base lifts: the base (contact face most facing up, largest -g·m_i: the face that carries the weight)
  has a vertex with v·m > tol. Without it a pivot normal to the base would count (the block spins on its
  base away from the side face: that is rotational sliding, resisted by friction on the base, not tipping;
  found by the hand example below at b = 1.2, pivot = the front edge of B normal to A).
- Driven: the weight does positive work, v(G)·g > tol, i.e. the moment of W about the line,
  ((G - p) × W g)·a, has the sign of ω. Then no contact force off the line can resist (they lift off or
  slide), so the moment is unbalanced: the block tips. Friction on faces that slide during the tipping is
  not counted (kinematic test, conservative; E5 computes the moment FS). tol = 1e-9 × block size.
- Check: on a single base face this is exactly the 3.3 rule (pivot = base edge; G's weight line beyond it),
  tested on the b/h × ψ grid of test 6.
- Mechanism names as 3.3: `toppling` / `sliding+toppling` (mode column shows `double`).

**Hand example (test `test_wedge_tipping_hand_example`)**. Base A dip 30/180, m_A = (0, -0.5, 0.8660).
Face B perpendicular to A: its normal is A's strike (1, 0, 0) turned 10° about m_A towards the up-dip
direction m_A × (1, 0, 0) = (0, 0.8660, 0.5): m_B = cos10 (1,0,0) + sin10 (0, 0.8660, 0.5) = (0.9848,
0.1504, 0.0868) (B dips 85.0° towards 081.3°). Frame e1 = m_B, e3 = m_A, e2 = e3 × e1 = (-0.1736, 0.8529,
0.4924). Weight per unit: g·e1 = -0.0868 (presses on B), g·e2 = -0.4924 (down-slope is -e2),
g·e3 = -0.8660 (presses on A). Block = box 0 ≤ e1 ≤ w, 0 ≤ e2 ≤ b, 0 ≤ e3 ≤ h, contact faces A (e3 = 0)
and B (e1 = 0), the four others free.
- Mode (3.2): sliding on A alone, s ∝ (g·e1) e1 + (g·e2) e2, has s·m_B = -0.0868/0.5000 < 0 (into B):
  invalid; on B alone: invalid (s·m_A < 0); double along ±e2: N_A = 0.8660, N_B = 0.0868, D = 0.4924 → wedge.
  Slides iff D > (N_A + N_B) tan φ, tan φ < 0.4924 / 0.9528 = 0.5168, φ < 27.33°.
- Pivot = down-slope base edge (e2 = 0, e3 = 0, along e1). Rotation about e1: velocities lie in the
  (e2, e3) plane, so B's points slide along B (v·m_B = 0) and A's points lift. G - p = (w/2, b/2, h/2);
  moment of W about e1: ((G - p) × g)·e1 = (b/2)(-0.8660) - (h/2)(-0.4924) = -0.4330 b + 0.2462 h, it
  tips (moment forward, down-slope) iff 0.2462 h > 0.4330 b ⇔ b/h < 0.4924/0.8660 = 0.5686.
- b = 1, h = 2 (w = 1): b/h = 0.5 < 0.5686 → tips; φ = 30° → `toppling`, φ = 25° → `sliding+toppling`.
  b = 1.2, h = 2: 0.6 > 0.5686 → no tipping; φ = 30° → `stable`, φ = 25° → `wedge`.
  Overturning moment at b = 1, h = 2: 0.4924 - 0.4330 = 0.0594 W (m).

## 4. Friction per facet / set
- Mohr-Coulomb, c = 0 by default (SPEC E3.4). Resolution order per face: facet override > set override >
  global φ. Global default φ: **own choice (to confirm, U38)**: 30°, with source to add [V] (typical
  basic friction of rock surfaces 25-35°, Barton & Choubey 1977 table [V]). The GUI right-click on
  selected rows / picked facets writes `phi_deg`, `c_kpa` of those planes.
- U8 hook: `kinematics.friction(face, sigma_n=None) -> (phi_deg, c_kpa)`; the Barton-Bandis law of
  `dev/DESIGN_U8.md` §7 plugs in here later (σn from N_i / A_i of 3.2, fixed point for wedges). E3 calls it
  with `sigma_n=None` (Mohr-Coulomb) until U23-U25 are answered.

## 5. Module split and signatures (pure numerics have no pycc / tkinter)

`rock_blocks.py` (pure numpy/scipy):
```text
planes_from_groups(groups, polygons=None) -> Discontinuities          # from _cluster_plane_groups output
facet_polygons(groups) -> list[(k,3)]                                 # persistence hull, as analyze_persistence
make_windows(points, normals_set_spacing, W, overlap) -> list[dict(centre, axes, bounds)]
ground_plane(points) -> (centroid, normal)                            # facet_export.best_fit_plane
ground_mesh(points) -> (vertices, triangles)                          # facet_export.mesh_points
domain_halfspaces(window, ground, H_max) -> (H (m,4), labels)
convex_from_halfspaces(H, labels) -> Piece | None
clip_mesh_by_plane(piece, normal, offset, label) -> (Piece|None, Piece|None)   # U2 replaceable
clip_polygon(poly_a, poly_b, normal) -> (k,3)                          # convex 2D, Sutherland-Hodgman
cut_by_ground_mesh(piece, vertices, triangles, frame) -> list[Piece]
subdivide(domain_piece, disc, idx) -> list[Piece]
fuse_pieces(pieces, disc, f_min=0.95) -> list[Block]
polyhedron_volume(vertices, faces) -> (volume, centroid)
find_blocks(points, disc, mode="plane"|"mesh", W=None, H_max=None, caps=..., W_max=None, progress=None) -> (blocks, log)   # multi-scale 2.1b, second pass 2.2 (s29)
```
`kinematics.py` (pure numpy/scipy):
```text
markland_planar(face, plane, phi, lam=20) / markland_wedge(face, pa, pb, phi) / flexural_toppling(face, plane, phi, lam)
apparent_dip(dip, dipdir, trend) ; hocking_single_plane(face, pa, pb) -> 0|1|None
removable(block) -> bool ; mode_analysis(block, r=(0,0,-W)) -> dict(mode, faces, s, N, T)
toppling_check(block, base_face) -> bool ; tipping_check(block) -> bool (3.4, s29) ; block_on_incline(b, h, psi, phi) -> "stable"|"sliding"|"toppling"|"sliding+toppling"
friction(face, sigma_n=None) -> (phi_deg, c_kpa)
analyse_blocks(blocks, disc, unit_weight=27.0) -> list[row]   # 27 kN/m³ user answer U44/U63; + closed_by   # id, sets, volume, mechanisms, mode, removable
```
`gui_kinematics.py` (mixin, as `gui_facet_export.py`): tab "Kinematics" (parameters: model infinite /
actual, ground plane / mesh, φ, λ, W, H_max, caps), table `id, sets, volume (m³), mechanism(s)`, ignore
toggle, right-click φ / c; stereogram window (`stereonet.draw_stereonet`, `f_clar2cart`; poles of
unstable-block faces coloured by mechanism, others grey, slope face great circle and friction cone);
plot window (frequency + cumulative frequency of volume, filters on set / mechanism / ignored / range).
pycc adapter (only here, pattern of `cc_compat.py`): read DS / cl / A-D fields and points, write a
"Block id" and "Mechanism" scalar field, add one closed `ccMesh` per block to the DB, colour it.
`main_gui.py`: only register the tab (small additive hook, SPEC §2). Results are stored for E4-E7
(`self.kinematics_result`: blocks + rows + ignored flags).

## 6. Test plan (pytest, pure numerics; `tests/test_rock_blocks.py`, `tests/test_kinematics.py`)
Tolerances: volume ≤ 1 % (SPEC E3.8) against the analytic value; orientation 0.5°; mechanism exact.
1. Primitives: unit cube from 6 half-spaces → V = 1 (1e-9); `synthetic.key_block` vertices → its
   analytic `volume` (~95 m³, 1e-9); divergence volume = `ConvexHull.volume`; split of a cube by any plane
   conserves volume (1e-9); `clip_polygon` on two squares; Chebyshev radius 0 → None.
2. Volume conservation: sum of all piece volumes of a window = domain volume (1e-9 relative).
3. **Planar block** (new generator `synthetic.planar_block`: slope face 60/180, base 35/180, two side
   joints 80/090 and 80/270, a back joint, flat top): mode single-face on the base, mechanism `planar`,
   volume ≤ 1 %. Variant φ = 40° → stable.
4. **2-plane wedge** (`synthetic.wedge` 60/135 + 60/225 with an added slope face 70/180 and flat crest,
   new helper): double-face on (a, b), s along trend 180 plunge 50.77° (0.5°), Markland wedge true,
   volume ≤ 1 % (analytic tetrahedron).
5. **3-plane wedge** (`synthetic.key_block`: base 35/180 + sides 70/280, 70/080 + face 70/180): removable,
   volume 95 m³ ≤ 1 %; expected mode (single face on the base or double face) worked out by hand from
   the generator's vertices in slice 4 and written in the test with its derivation.
6. **Toppling column** (`synthetic.toppling_column` b = 1, h = 4, base 30/180): b/h = 0.25 < tan 30 →
   toppling; φ = 35° → `toppling`, φ = 25° → `sliding+toppling`; b = 3 → no toppling. Generalised test
   equals `block_on_incline` on a b/h × ψ × φ grid.
7. Finite facets: two blocks separated by a facet covering 100 % / 50 % of the shared face → 2 blocks /
   1 fused non-convex block (volume = sum, 1e-9). L-shaped block (joint ending on another joint).
8. Mesh ground: plane ground given as a 2-triangle mesh → same volumes as plane mode (1e-9); a tilted
   2-step ground → analytic prism volume.
9. Mode analysis: lifting (overhanging block), each mode exactly one valid on random removable tetrahedra;
   Markland planar / wedge / flexural on hand-made orientations near each limit (±0.1°).
10. Pipeline from points: each synthetic cloud → DSEPy planes (fitted) → `find_blocks` → mechanism and
   volume ≤ 1 % (noise 0), and ≤ 5 % at 1 cm noise (own choice, report only).
11. **Ouray** (`data\ouray\`, dev/FINDINGS.md §4; `slow` marker, not in CI): DSE cluster.txt planes,
   5 sets 251/36, 178/70, 132/72, 092/56, 294/66. Checks: runs under the caps, volume conservation per
   window, no `ambiguous` mode, distribution of volumes plotted for a human look. No kinematic ground truth
   and north unknown (U18): mechanism counts are recorded, not asserted.

## 7. Work slices (~35 turns each, in order)
1. **E3a geometry core**: `rock_blocks.py` primitives (halfspaces, Chebyshev, `convex_from_halfspaces`,
   `clip_mesh_by_plane`, `clip_polygon`, `polyhedron_volume`), tests 1-2.
2. **E3b subdivision + plane ground**: windows, domain, `subdivide`, open/dedup, generators `planar_block`
   and wedge-with-face in `tests/synthetic.py`, tests 3-5 geometry part.
3. **E3c finite facets + mesh ground**: `facet_polygons`, adjacency, `fuse_pieces`, `cut_by_ground_mesh`,
   tests 7-8.
4. **E3d kinematics**: `kinematics.py` (Markland, Hocking, flexural, removability, mode analysis,
   toppling, friction hook), tests 3-6 mechanism part, 9. Verify the [V] pages first.
5. **E3e pipeline + adapter + Ouray**: `planes_from_groups`, `find_blocks`, `analyse_blocks`, pycc adapter,
   test 10, Ouray slow run, headless smoke script (`tests/smoke/`).
6. **E3f GUI tab**: `gui_kinematics.py` tab, parameters, table, ignore, right-click φ / c, hook in
   `main_gui.py`, en.json keys, agent walk.
7. **E3g views**: stereogram window, 3D painting (scalar field + block meshes), volume plot with filters,
   agent walk. Then E4 starts on `removable` / `mode_analysis`.

## 8. Risks
- Geometry robustness (the main risk, SPEC §5 U2): slivers, near-parallel planes, coplanar faces,
  tolerance pitfalls of subdivision (Boon et al. line 320, after Elmouttie et al. 2010). Mitigation:
  Chebyshev-radius test, one tolerance scale (1e-9 × domain size), volume conservation test in every run.
- Ground mesh as a height field: overhangs and re-entrant corners of the outcrop are not represented.
  Logged per window (fraction of points above the mesh by more than 3 × noise).
- Blocks larger than the overlap are lost (2.1); W, H_max need the spacing tool (fallback logged).
- Fusion threshold f_min and convex facet hull change block counts strongly on real data (U39).
- Speed: pure numpy/scipy; Qhull per piece is fast, but mesh mode multiplies pieces by ground triangles
  (cap: ground triangles per window subsampled to ~2 000, own choice). Progress callback + cancel as in
  `stereonet` (`CalculationCancelledException`).
- Sources: most pages are [V]: check before shipping a criterion. Ouray frame may not face north (U18).

## 9. U-questions
Answered 2026-12-17 (dev/SPEC.md §5): U38 (λ 20° planar, 10° toppling), U39, U40/U43 (multi-scale 2.1b),
U41, U42, U44/U63 (27 kN/m³), U49 (second pass 2.2), U53 (3.4), U54/U57. Open from s29: U70 (start size and
split floor of 2.1b), U71 (second-pass plane over the whole block top), U72 (3.4 ignores friction on faces
that slide while the block tips).
- **U38** Defaults: global φ = 30° (c = 0) and one lateral limit λ = 20° for planar and toppling tests
  (Hoek & Bray 20°; Goodman 10° for toppling; Dips leaves it to the user)?
- **U39** Actual persistence: facet extent = convex hull of the facet points (no dilation), and two pieces
  stay one block unless the facet covers ≥ 95 % of their shared face?
- **U40** Search limits: windows W = 4 × max mean spacing (overlap W/2), max depth H_max = 2 × max mean
  spacing, caps 60 planes and 20 000 pieces per window, sliver radius 1e-4 m, slope face fitted on points
  within 0.5 × block length?
- **U41** Toppling of general polyhedral blocks: "the weight line through the centroid leaves the base
  polygon" (exact Hoek & Bray b/h < tan ψ for a rectangular block), and E3 decides mechanisms with
  friction only (c = 0), cohesion used from E5 on?
