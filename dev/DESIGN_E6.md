# DESIGN_E6 - rockfall trajectories on a ground mesh (tab "Rockfall", module `rockfall.py`)

Status: design note (SPEC §3 E6), s24, before code. Items marked **own choice (to confirm)** wait for U58-U61
(and U2, U11 already answered by default: numpy/scipy only, lumped mass first).
Sources: **[V]** = page not seen by me; check before the number goes into a docstring. Cache `src-cache\s24\`.
What I could open (clean room = public Rocscience manuals and peer-reviewed papers only):
- **[RF3-LM]** Rocscience, *RocFall3 Lumped Mass Basic Physics, Theory Manual* (7 p., 9 Apr 2025), `rf3_lm.pdf`;
  eqs. 1.1-1.2 p. 4, 2.1a/2.1b/2.2 pp. 5-6, 3.1-3.8 p. 6. Its impact law is Pfeiffer & Bowen (1989) in 3D.
- **[RF3-V]** Rocscience, *RocFall3 Lumped Mass and Rigid Body (Legacy Sphere) Verification Manual* (64 p.),
  `rf3v.pdf`; Verification 2 "Impacts against hand calculations" pp. 14-23 (inputs p. 14-15, hand calculation
  pp. 18-21, results Tables 2-4 / 2-5 p. 23); sliding verification §3 pp. 24-33.
- **[RF3-RB]** Rocscience, *RocFall3 Rigid Body Dynamics Theory Manual* (24 p.), `rf3_rb.pdf` (contents only:
  Newton-Euler, symplectic integration p. 6-8, LCP contact + linearised friction cone pp. 9-15).
- **[RF-T]** Rocscience RocFall (2D) help, "Coefficient of Restitution Table" (web page, read 2026-12-17).
- **[VOL]** Volkwein A. et al. (2011) Rockfall characterisation and structural protection - a review. NHESS 11,
  2617-2651, `volkwein2011.pdf`: §4.3 p. 2626 (motion types, lumped vs rigid), §4.3.2 p. 2628 (Rn / Rt
  definition, velocity-dependent extensions), §4.3.4 p. 2628 (stochastic rebound), §4.3.5 pp. 2628-2629
  (roughness = block size / debris size ratio), Table 1 p. 2625 (models).
- **[CSF]** Zhang W. et al. (2016) An easy-to-use airborne LiDAR data filtering method based on cloth simulation.
  Remote Sens. 8(6), 501: §2.5 (GR 0.5, hcc 0.5 m, dT 0.65), §4.2 (RI 1 for steep slopes, 500 iterations),
  §3.1 (worst on cliffs). Page numbers [V] (read the web version).
- **[CC-CLI]** CloudCompare wiki "Command line mode" (read 2026-12-17): `-CSF` keywords, since 2.12.
Not opened: Pfeiffer & Bowen 1989 (Bull. AEG 26(1) 135-146) **[V]**, Guzzetti et al. 2002 STONE (Comput. Geosci.
28(9) 1079-1093) **[V]** (only its abstract: lumped mass on a DEM, outputs per-cell count, max velocity, max
flying height), Dorren 2003 (Prog. Phys. Geogr. 27(1) 69-87) **[V]**, Möller & Trumbore 1997 (J. Graphics Tools
2(1) 21-28) **[V]**, Amanatides & Woo 1987 (Eurographics '87, 3-10) **[V]**, CRSP manual **[V]**,
Dorren 2015 "Rockyfor3D (v5.2) revealed" **[V]**. RocPro3D: no paper describing its internals was found (s24
search); it is cited only as "lumped mass with material restitution", nothing taken from it.

Conventions as DESIGN_E3 / E5: x East, y North, z Up, metres, seconds, kg, kJ; g = (0, 0, -9.81) m/s²
([RF3-LM] p. 4). Mesh = (V (n,3) float, T (m,3) int), triangle unit normal `n_k` oriented upward (n_z > 0, or
toward the outward side of the slope for vertical faces: sign fixed so that n·(mean cloud normal) > 0).

## 1. Ground mesh

**1.1 Ground filter.** qCSF is not in pycc; it runs only as a CloudCompare.exe command line (FINDINGS §3).
Command ([CC-CLI]; keywords checked, values = [CSF] §2.5 / §4.2 recommendations):
```text
CloudCompare.exe -SILENT -AUTO_SAVE OFF -O in.ply -CSF -SCENES SLOPE -PROC_SLOPE -CLOTH_RESOLUTION 0.5
                 -CLASS_THRESHOLD 0.5 -MAX_ITERATION 500 -EXPORT_GROUND -C_EXPORT_FMT PLY
```
**s55:** -C_EXPORT_FMT must come BEFORE -CSF (read when -EXPORT_GROUND saves); BIN used, not PLY (precision + global shift, U137); output `<stem>_ground_points.bin` next to the input; checked in CloudCompare v2.14.0 qCSFCommands.h + ccCommandLineParser.cpp.
SCENES SLOPE = rigidness 1 ([CSF] §4.2: RI 1 for high steep slopes); PROC_SLOPE = steep-slope post-processing
([CSF] §2.4, §4.3: hard cloth + post-processing). Output `<name>_ground_points` (2.14 naming, [CC-CLI]); the
forum reports the export file position depends on keyword order **[V]**: the smoke test must check it.
The adapter writes the selected cloud to a temp PLY, runs the command with `subprocess.run(timeout=...)`, reads
the ground cloud back with `pycc.FileIOFilter.LoadFromFile`. Running a second CloudCompare.exe needs the RAM
floor (FINDINGS §7). CSF is worst on cliffs ([CSF] §3.1): a cliff face can be classed off-ground. Therefore:
- default = **no filter** (an outcrop scan of bare rock is ground already); CSF is a checkbox (U59);
- fallback when CSF is missing or fails: no filter, a log line, and the user crops vegetation by hand
  (CloudCompare segment tool). No own ground filter in v1 (**own choice, to confirm U59**; a simple
  lowest-point-per-cell filter fails on slopes > 45° and is not worth its tests).
`rockfall.csf_command(...)` builds the argument list (pure, tested); only the adapter calls `subprocess`.

**1.2 Smoothing scale `s`.** Rubble and low vegetation smaller than the block must not make bounces. Own rule
(to confirm U59): voxel-grid downsample of the ground points with voxel `s` (centroid of the points in each
voxel; keeps cliff faces, unlike a 2D z-grid), then mesh. Default `s` = 0.5 m = CSF's recommended cloth
resolution ([CSF] §2.5), raised to the block equivalent radius `r` when the largest source block has r > 0.5 m
(a lumped mass cannot "see" bumps smaller than itself; [VOL] §4.3.5 p. 2628-2629 roughness = block size /
debris size ratio). User-set in the tab. No Laplacian / Taubin smoothing in v1 (shortcut: add when the walk shows
false bounces on rubble).

**1.3 Meshing.** Reuse `facet_export.mesh_points(points, k=EDGE_K)` (2.5D Delaunay in the best-fit plane of the
points, long edges trimmed, U20) on the voxel centroids. Alternative (CloudCompare's own Delaunay 2.5D or
qPoissonRecon) not needed: one code path, already tested. **Limitation (overhangs):** a 2.5D mesh cannot hold a
surface that folds over itself relative to the best-fit plane; overhangs become folded / stretched triangles
or holes. Documented in the tab tooltip; the hit search (§2.3) is fully 3D, so a later true 3D mesh (Poisson)
plugs in unchanged. Holes: a trajectory leaving the mesh footprint stops with status `left_mesh`.

**1.4 Material zones.** Per triangle a material id = majority of its 3 vertices' value of a user-chosen
integer scalar field on the cloud (e.g. CloudCompare "Classification"); no field = one material. Material
table (user-editable; defaults below) holds Rn, Rt, φ (sliding friction), σ of each, roughness angle θ_r.

## 2. Lumped-mass model (U11 default; v1)

State: position p, velocity v, angular velocity ω (kept only for the impact law 2.1b and the energy sum),
mass M = ρ·Vol with ρ = γ/g = 27/9.81·1000 = 2752 kg/m³ (γ = 27 kN/m³, E5 U44; was 26, U116 to confirm), equivalent radius
r = (3·Vol/4π)^(1/3), I = 2/5·M·r² ([RF3-LM] p. 6).

**2.1 Free flight** ([RF3-LM] eqs. 1.1-1.2 p. 4): p(t) = p0 + v0·t + ½ g t², v(t) = v0 + g t; ω constant.
No air drag (own choice, to confirm U61): [RF3-LM] p. 4 also has gravity only, and with drag off the xy
projection of a flight is a **straight line** (horizontal velocity constant), which §2.3 uses to find candidate
triangles exactly. Drag would need time stepping; left out.

**2.2 First impact = parabola vs triangle, solved exactly** (method of [RF3-V] §2.3 pp. 18-19: intersect the
parabola with the triangle's plane, then check the point is inside). Plane n·x + d = 0:
`½(n·g) t² + (n·v0) t + (n·p0 + d) = 0`, smallest root t > ε (ε = 1e-9 s, and the triangle just left is
skipped for t < 1e-6 s); inside test by barycentric coordinates with tolerance 1e-9·edge (Möller & Trumbore
1997 **[V]** use the same coordinates for rays). Vectorised over all candidate triangles at once (numpy).
Möller-Trumbore ray / segment vs triangle (`ray_mesh_hits`) is still needed for: vertical height above ground
(§5), the sliding phase (§2.5) and later the rigid-body slice. Both behind small functions (U2: replaceable by
trimesh later).

**2.3 Candidate triangles: uniform xy grid** (own choice; no published value). Cell size c = 2 × median
triangle edge. Each triangle is listed in every cell its xy bounding box touches (CSR arrays: `order`,
`start`; built with numpy argsort, no Python loop over triangles). A flight visits the cells along its straight
xy line, walked in order with Amanatides & Woo's 3D-DDA in 2D **[V]**; the first cell group that holds a valid
root with t inside that cell's time window ends the search. Vertical flight (v_xy = 0) = one cell. A flight
that leaves the grid or falls below min(V_z) - 1 m ends with status `left_mesh`. cKDTree was considered (U2
answer) but a grid walk is ordered along the path, so it stops at the first hit; kept as the only index.

**2.4 Impact (bounce)** in the frame (n, t1, t2) of the hit triangle ([RF3-LM] p. 5; t1 along the incoming
s46 note: t2 along the incoming tangential spin when there is spin (matches RocFall3 VM 2 Table 2-5); t1 along the tangential velocity gives the right energy but 1.3° off direction (U114).
tangential velocity). Two laws, user choice, default 2.1b (own choice, to confirm U58: it is the law of the
benchmark §7):
- (2.1a) constant restitution, "no rotations" ([RF3-LM] eq. 2.1a p. 5): v'n = -Rn·vn, v't1 = Rt·vt1, v't2 = Rt·vt2,
  ω unchanged.
- (2.1b) Pfeiffer & Bowen 1989 in 3D ([RF3-LM] eqs. 2.1b, 2.2 pp. 5-6):
  `v'n = -Rn·vn`; `v't1 = sqrt( r²(I ω_t2² + M v_t1²) f(F) SF / (I + M r²) )`, `v't2` likewise with (ω_t1, v_t2);
  `ω'n = ωn, ω't1 = -v't2/r, ω't2 = v't1/r` (the manual prints v without prime on the right; only the
  outgoing v' reproduces the benchmark energy below: own reading, test 1 checks it on impacts 2-3);
  friction function `f(F) = Rt + (1 - Rt) / ( ((v_t1 - ω_t2 r)/f1)² + ((v_t2 + ω_t1 r)/f1)² + 1.2 )`;
  scaling factor `SF = Rt / ( (vn/(f2·Rn))² + 1 )`; f1 = 6.096 m/s, f2 = 76.2 m/s (20 and 250 ft/s).
  Check by hand on the benchmark's first impact (vn = -6.04729, vt1 = 9.43017 m/s, ω = 0, Rn 0.3, Rt 0.7):
  f(F) = 0.7835, SF = 0.65422 (= [RF3-V] p. 20), v't1 = 5.706 m/s, KE + rotational = 34 548 J vs 34 547 J in
  Table 2-5 p. 23. The velocity scaling of Rn alone (RocFall 2D "Scale Rn by velocity", K = velocity at which Rn
  is halved, [RF-T] scaling page; formula is an image, **[V]**) is not in v1.
Signs: vn < 0 on arrival (v·n < 0); a "hit" with v·n ≥ 0 (numerical graze) is not an impact: the particle
switches to sliding on that triangle.

**2.5 Sliding / rolling** ([RF3-LM] §3 p. 6, "pseudo-sliding"): on a triangle, a = g_t + F_fr/M with g_t the
part of g in the triangle plane and `F_fr = -μ N v̂`, μ = tan φ, N = M (g·(-n)) ([RF3-LM] eqs. 3.1-3.6);
motion by eqs. 3.7-3.8 (constant a on one triangle, so the exit time through an edge is a closed-form quadratic
per edge). Edge crossing: next triangle across that edge (mesh adjacency from sorted edge keys); if the next
triangle falls away (convex edge: the particle's straight continuation is above it) the particle **takes off**
as a projectile (§2.1); if it rises (concave edge) the velocity is projected onto the new plane (the normal part
is lost, so energy only drops). Rolling = sliding with φ = rolling friction angle (STONE uses a "dynamic rolling
friction coefficient", Guzzetti 2002 **[V]**); one φ per material, labelled "friction angle (sliding /
rolling)".
**Bounce to sliding:** after an impact, if v'n < v_slide the particle slides instead of flying. **Stop:** |v| <
v_stop while sliding and tan(slope) < μ (else it restarts from rest down the slope). Defaults v_slide = 0.5
m/s, v_stop = 0.1 m/s, max 500 impacts / 2000 edge crossings / 600 s simulated per run (own choices, no
published default found, to confirm U60; [RF3-LM] does not give its thresholds).

**2.6 Randomness** ([VOL] §4.3.4 p. 2628: rebound must carry variability). Per run, Rn, Rt, φ of each material
drawn once from a normal law truncated at ±3σ and clipped to [0, 1] (Rn, Rt) / [0°, 89°] (φ), σ from the
table. Per impact, slope roughness: the triangle normal is tilted by an angle θ ~ |N(0, θ_r)| about a uniform
random azimuth (redraw while v·n' ≥ 0, max 10 tries, then θ = 0). This is RocFall 2D's / CRSP's "slope
roughness" idea **[V]**; θ_r default 0° (deterministic) with a hint "2-5° for talus" **[V]** (to confirm U60).
Start conditions per run: v0 = 0 (+ optional user v0), start point jittered by U(0, r) in the slope plane.
`numpy.random.default_rng(seed)`; seed shown in the tab and the CSV so a run is repeatable.
**Number of runs:** default 100 per source block (own choice; to confirm U60): enough for passage counts to show
the main paths; the user raises it for probability maps.

**2.7 Default material table** (Rn, Rt from [RF-T], which quotes the originals; values velocity-based, as the
lumped-mass law needs, [RF-T] note; φ = sliding friction, own default 30° as [RF3-V] p. 15, U60):

| material | Rn (σ) | Rt (σ) | source quoted by [RF-T] |
|---|---|---|---|
| clean hard bedrock | 0.53 (0.04) | 0.99 (0.04) | Hoek, unpublished notes |
| bedrock outcrop, large boulders | 0.35 (0.04) | 0.85 (0.04) | Hoek; Pfeiffer & Bowen 1989 range 0.33-0.37 / 0.83-0.87 |
| talus cover | 0.32 (0.04) | 0.82 (0.04) | Hoek; P&B 1989 0.30-0.33 / 0.83-0.87 |
| talus with vegetation | 0.32 (0.04) | 0.80 (0.04) | Hoek; P&B 1989 0.30-0.33 / 0.80-0.83 |
| soft soil, some vegetation | 0.30 (0.04) | 0.80 (0.04) | Hoek; P&B 1989 0.28-0.32 / 0.78-0.83 |
| asphalt road | 0.40 (0.04) | 0.90 (0.04) | Hoek; P&B 1989 paving 0.37-0.42 / 0.87-0.92 |
| limestone face | 0.315 (0.064) | 0.712 (0.116) | Robotham et al. 1995 |
| vegetated limestone scree | 0.251 (0.029) | 0.489 (0.141) | Robotham et al. 1995 |
σ = 0.04 for the Hoek rows is the RocFall v3 user-feedback value in the same table (Bolzano road), applied by me.
Default material for an un-zoned mesh: "bedrock outcrop".

## 3. Rigid-body model (later slice, outline only)

Block = E3 convex polyhedron (vertices, faces) with mass, centroid, inertia tensor (from the divergence theorem,
same code as `rock_blocks.polyhedron_volume` extended to second moments, Mirtich 1996 **[V]**). Newton-Euler
with symplectic Euler ([RF3-RB] §2.2-2.3 pp. 6-7), quaternion rotation (§2.4.3 p. 8). Contact: vertices of the
block vs mesh triangles (Möller-Trumbore segment from a vertex's old to new position), impulse with Newton
restitution Rn and Coulomb friction (μ) at the contact (single contact first; the LCP of [RF3-RB] §3 pp. 9-15
only if multiple contacts are needed for resting blocks). Fixed time step dt ≤ r_min / (10 |v|) (own choice).
Benchmark: [RF3-V] §7 pp. 51-56 (legacy sphere, same slope, offset-plane solution). Own design note before code.

## 4. Block sources

From E3 / E5 (`self.kinematics_result`, DESIGN_E3 §5 / E5 §7): every block with a mechanism other than "stable"
and not ignored, plus E5 status "unstable"/"marginal" when E5 ran (SPEC E6: unstable volumes by default); the
user ticks extra stable blocks in the source list (SPEC). Per block: id, Vol, centroid c, mass, r, the mode's
sliding direction `s` (E3 `mode_analysis`). **Start point** (own choice, to confirm U61): the point of the ground
mesh nearest to c (vertical / normal ray via `ray_mesh_hits`, else the nearest vertex) moved out by r along that
triangle's normal; first motion = sliding on that triangle if its dip < 89°, else free fall. User-picked
sources: points picked in CloudCompare (`pycc` picking, or a cloud of picked points) with a user volume
(default 1 m³). The source list keeps `kind` = "E3", "E5" or "user".

## 5. Outputs

- **Trajectories:** one `ccPolyline` per run (flight sampled every 0.25 s or c, whichever is finer, plus every
  impact and edge crossing), grouped per source block in the DB tree; colour by source.
- **Stop points:** one cloud with scalar fields `source id`, `run`, `status` (stopped / left_mesh / max_steps).
- **Per-cell statistics** (STONE outputs per cell: count, max velocity, max flying height, Guzzetti 2002
  abstract): an xy grid of cell size `c_stat` (default 1 m, own choice U61), per cell `passage count` (number of
  runs whose path enters the cell, each run counted once), `max kinetic energy (kJ)` = ½Mv² + ½Iω², `max bounce
  height (m)` = z(trajectory) - z(mesh below) along the flight samples (vertical ray, `ray_mesh_hits`). Written as
  scalar fields on the ground mesh's vertex cloud and on the input cloud (point -> its xy cell).
- **CSV per block** (`facet_export.write_csv`): one row per run: `source_id, kind, run, seed, Rn, Rt, phi_deg,
  stop_x, stop_y, stop_z, status, runout_m, n_impacts, t_end_s, max_E_kJ, max_h_m, max_v_ms`; plus one
  `<source>_paths.csv` with `run, t, x, y, z, vx, vy, vz, E_kJ, event` (event = start / impact / slide / takeoff
  / stop).

## 6. Code layout

`rockfall.py` (pure numpy + scipy, no pycc / tkinter):
```text
csf_command(cc_exe, in_path, scene="SLOPE", resolution=0.5, threshold=0.5, iterations=500, proc_slope=True) -> list[str]
voxel_downsample(points, size) -> (k,3)                          # centroid per voxel
ground_mesh(points, smooth=0.5, k=facet_export.EDGE_K) -> (V, T)  # voxel_downsample + facet_export.mesh_points + bridge_pieces + fill_inner_holes (s83); make_mesh: normals out of the slope, flip switch (U198)
triangle_normals(V, T, up_hint=None) -> (N (m,3), d (m,))
edge_adjacency(T) -> (m,3) int                                   # neighbour across each edge, -1 = border
build_grid(V, T, cell=None) -> Grid(dict: origin, cell, shape, start, order)
first_hit_parabola(p0, v0, V, T, N, d, grid, skip=-1) -> (t, tri) | None      # §2.2-2.3
ray_mesh_hits(origins, dirs, V, T, grid, t_max=inf) -> (t (k,), tri (k,))       # Möller-Trumbore, vectorised
impact(v, w, n, Rn, Rt, r, M, I, law="pb1989") -> (v', w')                     # §2.4, eqs. 2.1a / 2.1b / 2.2
tilt_normal(n, v, theta_r_deg, rng) -> n'                                       # §2.6
slide(p, v, tri, mesh, mu, v_stop) -> (p, v, tri, t, event)                     # §2.5, until takeoff / stop / edge
simulate_run(source, mesh, materials, params, rng) -> dict(path (k,8), events, stop, status, maxima)
simulate(sources, mesh, materials, params, seed=0, progress=None) -> list[run dict]   # progress + cancel as stereonet
cell_stats(runs, mesh, c_stat=1.0) -> dict(origin, cell, count, E_max, h_max)
sources_from_blocks(blocks, rows=None, gamma=27.0, include=()) -> list[dict(id, kind, p0, vol, M, r, I, s)]
write_rockfall_csv(out_dir, runs, sources) -> list[path]
MATERIALS_DEFAULT : dict name -> dict(Rn, Rn_sd, Rt, Rt_sd, phi, phi_sd, theta_r)  # §2.7 with sources
```
`gui_rockfall.py` (mixin, as `gui_facet_export.py`): tab "Rockfall": ground section (cloud = current DSEPy cloud
or chosen ground cloud; CSF checkbox + its 3 parameters; smoothing s; "Build mesh"), materials (zone scalar
field, editable table from MATERIALS_DEFAULT), sources (list from E3/E5 with tick boxes + "Add picked point"),
run settings (law 2.1a/2.1b, runs per source, seed, θ_r, v_stop, c_stat), "Run", export buttons. en.json keys
only (U1). pycc adapter inside the mixin (pattern `cc_compat.py`): temp PLY + subprocess for CSF, `ccMesh` from
(V, T), polylines, stop cloud, scalar fields. `main_gui.py`: one additive tab hook only.

**Performance target** (own, to confirm in E6b): 1000 runs × ~50 impacts on a 1 M-triangle mesh in < 60 s inside
CloudCompare's Python on this PC. Cost per flight = cells walked × triangles per cell (~8 with c = 2 × median
edge), all tested in one numpy call; grid build O(m log m) once. Vectorisation plan: v1 loops over runs and
events in Python with numpy per event (≈ 50 000 events × ~50 µs ≈ 3 s); if slower than target, batch all
in-flight runs per step (arrays of particles × padded candidate lists). Memory: grid CSR ≈ 4 × 8 bytes × m × 4
cells ≈ 130 MB for 1 M triangles: cap mesh size at 2 M triangles (raise `s` otherwise, logged).

## 7. Tests (`tests/test_rockfall.py`, pure numpy; no CloudCompare)

1. **Benchmark [RF3-V] Verification 2** (pp. 14-23): 3 triangles A(-10,10,16.32993), B(10,10,16.32993),
   C(0,-7.32051,16.32993), D(0,4.226497,0); triangles ABD, ACD, BCD; Rn 0.3, Rt 0.7, φ 30°, no scatter; start
   (0,0,20), v0 (3,0,0), r 0.5 m, ρ 2700 → M 1413.7167 kg, I 141.3717 kg m²; law 2.1b. Compare the 3 impacts of
   Table 2-5 p. 23 (hand calculation): times 1.10025 / 2.20984 / 2.33471 s, positions (3.3007, 0, 14.0623),
   (0.3562, 2.8629, 2.8010), (-0.0260, 3.1705, 1.5570), outgoing velocities and total energies 283 733 / 229 571 /
   140 538 J. Tolerance: 0.05 % relative on times, energies, velocities and 1e-3 m on positions (RocFall3 itself
   differs from the hand calculation by < 0.02 %, [RF3-V] p. 23; its PE is 0.034 % lower = g 9.80665 vs 9.81:
   the test uses g = 9.81 like the hand calculation).
2. **Tilted plane, analytical bounce (law 2.1a):** ball dropped from height h onto a plane of dip β with Rn, Rt:
   impact time sqrt(2h/g) for a horizontal plane; on the dipping plane the rebound velocity in (n, t) equals
   (Rn·vn, Rt·vt) exactly, and the next impact point is the closed-form parabola-plane root; 1e-9 relative.
3. **Bounce heights on a horizontal plane:** apex heights h_k = Rn^(2k)·h0 (Newton restitution); 1e-9 relative.
4. **Energy never grows:** 200 random runs on a random rough mesh, both laws, θ_r = 5°: total energy
   (KE + rotational + PE) at every event ≤ the previous value + 1e-9·E0; flights exactly conservative.
5. **Sliding:** block from rest on a plane of dip β > φ: v(t) = g(sin β - cos β tan φ) t ([RF3-LM] eqs. 3.1-3.8);
   β < φ: stops at once. Two-plane valley (concave edge): crosses with the projected velocity and never gains energy.
   (Later: [RF3-V] §3 pp. 24-33 sliding verification profile as a 2D extrusion.)
6. **Hit search:** `first_hit_parabola` vs brute force over all triangles on 500 random flights on a 20 000-triangle
   mesh (same triangle, t to 1e-9); `ray_mesh_hits` vs a hand-made triangle (edge, vertex, parallel ray cases).
7. **Repeatability and stats:** same seed → identical CSV; `cell_stats` counts one passage per run per cell; a
   straight run over a known plane gives the expected cell list.
8. `csf_command` returns the exact keyword list of §1.1; `sources_from_blocks` mass = 27/9.81·1000·Vol (U116 to confirm).
Smoke (E6c, one CloudCompare run, RAM floor): CSF on the small test cloud, mesh, 10 runs, scalar fields present.

## 8. Slices (~35 turns each, in order)

- **E6a numerics core:** `triangle_normals`, `build_grid`, `first_hit_parabola`, `ray_mesh_hits`, `impact`
  (2.1a / 2.1b), flight + bounce loop without sliding; tests 1, 2, 3, 6 (+ 4 for flights and impacts).
- **E6b sliding, stop, randomness, outputs:** `edge_adjacency`, `slide`, stop / takeoff, `tilt_normal`, scatter,
  `simulate`, `cell_stats`, `sources_from_blocks`, CSV; tests 4, 5, 7, 8; timing on a 1 M-triangle synthetic mesh.
- **E6c ground + adapter:** `csf_command`, `voxel_downsample`, `ground_mesh`, pycc adapter (mesh, polylines, stop
  cloud, scalar fields, CSF subprocess); smoke run in CloudCompare.
- **E6d GUI tab + walk:** `gui_rockfall.py`, en.json keys, tab hook, agent walk under `tests/walks/`.
- **E6e (later) rigid body:** own design note (§3), then code; benchmark [RF3-V] §7.

## 9. Risks

- **Impact law reading:** [RF3-LM] eq. 2.1b prints v (incoming) where the hand calculation needs v' for ω'; my
  reading passes the energy check on impact 1 only; tests 1 covers impacts 2-3 (non-zero incoming ω) - if it
  fails, the ω' line is the first suspect.
- **Mesh quality on cliffs:** 2.5D mesh folds on overhangs; CSF misclasses cliffs ([CSF] §3.1). Mitigation:
  CSF off by default, footprint stop `left_mesh`, tooltip.
- **Grazing hits and edges:** particles hitting near triangle edges or re-hitting the triangle they left
  (t ≈ 0) loop forever: skip rule + max-events caps + status `max_steps`.
- **Lumped mass is optimistic/pessimistic in ways users may not expect** (no shape, no size effect except via s and
  materials; [VOL] §4.3.5): the tab labels results "lumped mass" and the CSV records all parameters.
- **Parameters are site-specific** ([VOL] §4.3.4): defaults are indicative only; calibration against observed
  stop points is the user's job (stated in the tab and docs).
- **Performance in pure Python** (U2 no trimesh): plan in §6; fall back to fewer runs or larger `s` with a log line.
- **Second CloudCompare process for CSF**: RAM and a visible window on some builds; `-SILENT` checked in the smoke.

## 10. U-questions (own choices in force until answered)

- **U58** Impact law: default Pfeiffer & Bowen 1989 in 3D with rotation (RocFall3 lumped mass eq. 2.1b, the law
  of the published benchmark), with plain constant Rn / Rt (eq. 2.1a) as an option; velocity scaling of Rn alone
  (RocFall 2D) left out. OK?
- **U59** Ground: no ground filter by default (outcrop scans are bare rock), CSF via a second CloudCompare.exe
  as an option (SLOPE, PROC_SLOPE, cloth 0.5 m, threshold 0.5 m, 500 iterations from Zhang et al. 2016), no own
  filter; smoothing = voxel downsample with s = max(0.5 m, largest source block radius), no Laplacian smoothing.
  OK?
- **U60** Thresholds and randomness: v_slide 0.5 m/s, v_stop 0.1 m/s, caps 500 impacts / 2000 edges / 600 s,
  100 runs per source, φ 30° default, roughness angle θ_r 0° by default (|N(0, θ_r)| tilt per impact), scatter
  truncated at ±3σ: no published defaults found. OK, or do you have site values?
- **U61** Outputs and starts: no air drag; statistics on a 1 m xy grid copied to mesh vertices and cloud points;
  start point = ground point nearest the block centroid moved out by r, v0 = 0; mass from γ = 27 kN/m³ (U61, U116 to confirm). OK?
