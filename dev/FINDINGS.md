# DSEPy-plus findings (newest § on top, simple words)

## §56 Rockfall ground classes: the Rockyfor3D options on the Perozzo strip (s91, 1i)
- Same 200 runs of a 1 m3 rock (2.75 t) from a high point of the 70 m strip, ground built at 0.5 m smoothing (63,444 triangles), each option with its own ground table:

| option | stopped on the mesh | runout median / p95 (m) | max energy median (kJ) | bounce height median (m) |
|---|---|---|---|---|
| RocFall 'bedrock outcrop' everywhere, Pfeiffer & Bowen (old default) | 6 % | 24.1 / 43.9 | 1210 | 21.6 |
| Rockyfor3D rapid rule (low roughness), full Rockyfor3D law | 24 % | 22.0 / 37.5 | 1151 | 19.9 |
| same ground, Pfeiffer & Bowen with roughness Rt | 10 % | 23.1 / 43.4 | 1212 | 20.3 |
| same ground, Pfeiffer & Bowen with table Rt | 6 % | 22.9 / 43.3 | 1214 | 21.5 |
| Rockyfor3D class 5 everywhere, full law | 13 % | 23.3 / 40.7 | 1180 | 21.5 |

- In simple words: the full Rockyfor3D rebound loses a bit more energy at each impact (steep bounces lose most, eq. 5.18), so more rocks stop on the strip and the far runouts are shorter (p95 38 m instead of 44 m). Most runs still leave the strip at its toe (known: the scan ends there, FINDINGS §45; task 1n adds a regional terrain).
- The first try started from the very highest point: it sits on the mesh edge, half the rocks fell off the scan at once (not a model problem).

## §55 Joint roughness split into waviness (i) and unevenness (JRC) (s90c, 1l-J3)
- Each down-dip line of points is now split in two: the long, smooth shape (waviness, over a window W = the size of the blocks along the joint, else 1 m) and what is left (unevenness). JRC comes from what is left, measured on W-long pieces and capped at 20, never blank. The waviness angle i is how steeply the long shape climbs in the direction the block slides (falling parts ignored).
- Strength: i no longer adds to the Barton peak angle; friction = the larger of (phi_r + JRC log10(JCS / sigma_n)) and (phi_r + i) (ISRM 1978, user's choice).
- On the Perozzo 20 m crop stand-in clusters (37 facets): JRC median 9.2 -> 4.2, max 19.7 -> 8.5, blanks 4 -> 0; waviness i median 1.2 deg, max 6.6 deg. 35 of 37 JRC values are under the noise floor (median 16): on a 6 cm drone cloud the JRC is an upper bound, the waviness i is the more trustworthy number.

## §54 Joint roughness (JRC) measured the way Barton's chart wants it (s86)
- The Barton JRC of a facet now comes from straight-edge gaps along each down-dip line of points (as with a ruler laid on the rock), then the middle value over the lines. Before, it used the highest-to-lowest spread of the whole patch, which also counts any bend of the joint and gave values too high.
- New CSV columns: how many patches were too rough for the chart (JRC above 20; if they hold more than half the points the facet JRC is left blank), and the smallest JRC the scan can see above its noise.
- On the Perozzo 20 m crop (drone cloud, 6 cm point spacing), checked on stand-in clusters: JRC typically 9 (was 10), fewer blanks (4 of 37, was 7), but the noise floor is about 16, so 26 of 37 facets are rougher-than-zero only within the noise. A JRC under ~16 from this cloud is not a measurement; type JRC from field profiles for those sets.
- The Tse & Cruden JRC (from Z2) is now left blank unless points are 1 mm apart or closer: it was fitted at a 1.27 mm step and reads ~0 on drone or laser clouds.
Persistence per joint set: what each choice gives on Perozzo (s84b, U200)
- Each joint set can now be: infinite (cuts everything; e.g. bedding that runs beyond the outcrop), one outline per plane (the old 'actual'), or 'as seen' (only the scanned patches). A face between two rock pieces counts as a joint when 'Joint coverage to cut' of it (default 95 %) lies inside the outlines; lower it to let joints reach further. Per-set values in 'Per set...'.
- Perozzo 20 m crop, all sets the same: outline 95 %: 49 blocks, 40 can come out; as seen 95 %: 0; as seen 50 %: 4 (4); as seen 20 %: 12 (8). Infinite (s79, before the off-scan filter): 1243 blocks, 156 could come out.
- Other programs (DESIGN_K1 §2): the usual middle case is a joint SIZE per set from the measured trace lengths (a fitted law), used as discs (DFN, Kong et al. 2021) or as a length check (RocPlane, UnWedge). That is the 4th option, built with task 1m.
 'Actual persistence' with one outline per joint patch finds no blocks (s84, K1 tried, not merged)
- Today 'actual persistence' draws ONE outline (convex hull) around all scanned points of a joint plane. On the Perozzo 20 m crop 37 of the 40 joint planes are made of several separate patches (median 9, max 262), and the outlines cover 5748 m2 while only 1372 m2 of joint were scanned: the rock between patches (rock bridges) is treated as cut.
- Trial (branch wt/s84-k1-patch-hulls): one outline per touching patch. Perozzo crop with actual persistence: 0 blocks (with the single outline: 49). Ouray 3 m crop: 0 blocks either way, block search 164 s -> 211 s.
- Why: the scan only sees a joint where it is already open on the cliff face. The joints BEHIND a block that is still in place are hidden, so no inner face of a block is 95 % covered by a scanned patch (f_min, U39), every piece glues to the rock mass and nothing can come out. 'Only what was scanned' is the lower bound of persistence (K4: blocks too small or none), the single outline sits somewhere between, 'infinite' is the upper bound.
- So K1 cannot be fixed alone: it needs a rule for how far a joint goes beyond what was scanned (extension factor, fitted size law of task 1m, or report the bounds). Question U200.

## §51 Rockfall bounce, statuses and key-block classes after the s82 review (s84)
- Hard impacts bounce less now: the normal restitution Rn is divided by 1 + (vn / 9.144 m/s)^2 (Rockyfor3D's rule). A rock hitting at 9 m/s keeps half its Rn, at 20 m/s about a sixth. On by default, tick box in the Rockfall window. Runs from before s84 are not comparable.
- Bounce height is now also given normal to the ground (what a barrier needs): on a 60 deg slope it is half the vertical height.
- A block that cannot come out is now 'not removable' in the Stability table and exports, not 'stable' (needed for the block colours of task 1d).
- Key-block class: toppling blocks are 'rotation' and ambiguous ones 'unresolved'; 'key block' now only means a block that slides or falls out, as in Goodman & Shi's theory.
## §50 Notch closed by bridging the mesh pieces; normals out of the slope (s83c, U197 / U198 answered)
- ground_mesh = trimmed best-fit-plane Delaunay -> bridge_pieces (puts back the trimmed Delaunay triangles that join two different pieces) -> fill_inner_holes. Perozzo strip: 2 pieces -> 1, 8629 triangles. The bridge is a plain surface from the ledge (z ~146) down to the top of the lower face (z ~117): rocks now roll or bounce down it onto the lower face (sections: scratch_s83/sections_bridged.png, map_bridged.png).
- make_mesh winds every triangle so its normal points out of the slope (consistent through shared edges, each piece turned toward the best-fit plane normal); 'Reverse the normals' tick box in the Rockfall window's Ground frame flips all of them (U198). A rock on a face whose outward normal faces down (overhang) flies off at once instead of sliding.
- Strip replay (1100 runs, seed 0), new loss test 'first mesh face straight above the point faces up and is > 0.3 m above' (rocks leaving the bottom of the scan are no longer counted): left the mesh 726, stopped 233, flagged under the ground 141 (13 %; was ~200 into the band + 150 miscounted). Of the 141: 77 while still on or just over the mesh, 43 at the start point, 17 after leaving the mesh, almost all away from any open edge: two layers of mesh stacked over each other (folds). On a 70-degree cliff the single best-fit-plane Delaunay zigzags where the real surface turns back in that view (DESIGN_E6 §1.3 limitation). Next lever: a real 3D surface (not 2.5D) or local meshing; not started.
- Side effect: the bridge has long thin triangles at the strip's sides (60 edges > 10 m, longest 75 m) where the convex hull of the Delaunay joins the pieces' far corners. They lie in the band, but they are coarse.
- Reverse switch: with all normals reversed the same replay loses every stopped run (963 leave the mesh): the switch is only for a mesh that came out inside-out.

## §49 Why rocks still get lost on the Perozzo strip: the notch is not a hole (s83, user asked to check, 2026-12-18)
In short: the ground mesh is TWO separate pieces with an unscanned band between them, so the hole filling (which closes holes INSIDE one piece) cannot close that 'notch'. And the s83 hole filling had a bug that hid this.
- Mesh pieces: upper cliff (3263 triangles, z 145-195) and lower slopes (5384 triangles, z 70-151). Between them nothing was scanned: below the ledge at z ~146 the next scanned face (z 80-117) lies ~20 m further out. The band runs across the whole strip width, so it is part of the outer border, not an inner hole. Picture: %LOCALAPPDATA%/claude-dsepy-chain/scratch_s83/map.png (mesh seen square-on to its best-fit plane), sections*.png.
- Bug (fixed s83b): fill_inner_holes kept only ONE outline for the whole mesh (the open border with most edges = the lower piece's). The upper piece's whole outline was then 'a hole' and got covered by a second, false sheet of triangles (edges up to 40 m, partly behind the real face). One outline per piece now (test test_fill_inner_holes_keeps_each_piece_outline_s83). The §48 numbers were made with the false sheet.
- With the fix (same sources, seed 0, 1100 runs): left the scan 512, 'through the ground' 337, stopped 251. Of the ~350 lost runs: ~200 leave the UPPER piece and fall into the unscanned band (behind the lower face: really inside rock); ~150 reach the BOTTOM edge of the scan (z 70-80) and drop off it: these are not lost through the ground, there is just no data below (the 'more than 1 m below the lowest scanned point of the 1 m column' test of §46/§48 counts them by mistake; it overstated the loss).
- Other checks: the mesh lies within 1 m of every scanned point (none further); no non-manifold edges; 3 unused vertices; 16 slivers; no tunnelling: every lost flight was checked with a ray test and meets no triangle (the hit test is right).
- Normals: triangle_normals turns every normal to +z (module convention), so on overhangs the normal points INTO the rock: 2781 of 8546 triangles (33 %) here, 461 of them facing down more than 30 degrees. Oriented out of the slope (per piece) the lost runs do not change (333 vs 337), but bounces off overhangs are physically wrong. Open U197 (notch) and U198 (normals).
- Scripts: scratch_s83/diag.py, ab.py, gaps.py, map.py, section*.py.

## §48 Rockfall ground with inner holes closed (s83, 2026-12-18)
U186 (a) built: rockfall.ground_mesh now ends with fill_inner_holes (s81 prototype moved in; every open-edge component except the one with most edges is closed). Walk walk_full_project on perozzo_strip70m_20cm.xyz, actual persistence (shots/s83_strip_actual): PASS, 192 s; 1100 runs of 11 sources, ground mesh 8647 triangles. Same criterion as §46 (path or 4 s flight continuation > 1 m below the lowest scanned point of its 1 m cell): left the scan 501, through the ground 234 (21 %), stopped 284, stopped with path inside rock 81 (7 %). Matches the s81 replay (20 % + 8 %, was 40 %). **Superseded by §49:** these numbers were made with a false sheet over the upper cliff (fill bug), and the loss test counts rocks leaving the bottom of the scan. The rest is rocks dropping behind a ledge into an unscanned notch (§46): target 'near 0' not reached by hole filling alone; regional terrain (1n) or a better ground model is the next lever. Script: %LOCALAPPDATA%/claude-dsepy-chain/scratch_s81/loss83.py RESULTS.pkl CLOUD.

## §47 What the literature and other programs say about DSEPy (s82, 2026-12-18)
- Three web reviews (bolts, rockfall, zones and the existing tools) compared DSEPy with codes, papers and the public manuals of RocFall3, SWedge, Rockyfor3D, RAMMS and others; summary in dev/DESIGN_S82.md.
- Biggest physics gap: in rockfall, the bounce coefficient does not drop when a rock hits hard and fast; other programs lower it, so our rocks bounce too high after big impacts (R1).
- Block search with 'actual persistence' draws one outline around ALL patches of a joint plane, even 60 m apart, so it can cut rock that is not jointed (K1). To measure first.
- Bolts: 0.5 m free length is fine for passive dowels but far below the codes for tensioned anchors (3 m free, bond starting 1.5 m behind the joint); a passive / tensioned choice is proposed (U187).
- A block that cannot move is labelled 'stable', the same word as a removable block that holds; the colour scheme needs them apart (K2).
- Many good points: FS conventions, bolt angles, key-block theorem, water and seismic forces, the per-patch roughness and the off-scan rule match the literature.

## §46 Facet roughness per patch, and the rockfall ground mesh (s81, 2026-12-18)
- Roughness (U183): DSEPy's "cluster" is every coplanar point of one joint set, often spread over the whole slope. Export Facets now cuts each cluster into touching patches (points closer than 3 point spacings) and measures roughness on each patch, then averages. JRC values above 20 are off Barton's chart and are left blank. On the 20 m crop: Barton JRC was 67 typical, 174 at worst (meaningless); now 11 typical, 15 at worst, 6 facets blank; a cluster has 9 patches typically (up to 262).
- Rockfall ground (U185, your choice c): CloudCompare's Poisson mesher cannot be started from a plugin script (no command-line option, no Python access), so only "local planes" could be tried. A mesh built from many small local planes is WORSE on the Perozzo strip: about 4 to 5 rocks in 10 still go under the scanned ground, against 4 in 10 for today's mesh. What helps most is simpler: close every hole inside today's mesh (not its outer edge) -> 2 in 10, plus about 1 in 10 rocks that stop after dipping under the scan.
- Why some loss stays: on this strip rocks fall off the upper cliff into a notch behind a ledge (about z 150) that the drone could not see. There is no scanned floor there, so no mesh can know where the rock lands. Asked as U186.

## §45 Fixes from the plausibility check, actual persistence, rockfall on a whole slope (s80, 2026-12-18)
- Blocks outside the scan (U184): a block whose free face has no scanned point within 2 point spacings (12 cm here, measured along the face) is dropped. On the 20 m crop: unstable blocks with no scanned point within 1 m went from 17 to 1; removable blocks 156 -> 75; the log now says how many blocks can move out.
- Duplicates: two windows of the same size overlap, so one piece of rock could come out as two blocks; now only the better one is kept (64 -> 0).
- Bolts: new tick box "Bond length for the required force". Each bar's grouted length is then sized for the force it carries (times the bond safety factor 3), not for the bar's full strength; small blocks get the 1.52 m minimum instead of ~5 m. Off by default.
- Actual persistence (joints only as big as their mapped facets) on the 20 m crop: 49 blocks instead of 1065, median 1.4 m and at most 7.5 m across (endless joints: up to 24.6 m), which fits the mapped joints (1-4 m radius); 23 unstable, 5 marginal, 23 blocks bolted with 41 m of bar.
- Whole-slope test: a 56 x 50 m strip from crest (z 195) to toe (z 69), 189,000 points at 20 cm. Full project 3 min: 30 blocks, 8 unstable, 10 bolted (21.6 m); rockfall 1100 runs, top speed 44.7 m/s (just under free fall from 111 m), top energy 24 MJ, longest run 41 m.
- Five rockfall bugs found and fixed: (1) a rock passing a triangle corner could end up just outside the mesh edge and then slide forever on the endless extension of that triangle (3-4 % of runs reached thousands of m/s and hundreds of km); (2) the same in a valley, from a rounding error of 2e-8 m/s; (3) sliding off a hole or the edge of the mesh now launches the rock into the air, so it can land lower down; (4) a rock pushed back and forth between two triangles in zero time 2000 times (a fold of the mesh) is now "stuck" and stops; (5) at a mesh corner the take-off test looked at the wrong neighbouring triangle, so the rock started its flight under the ground and was lost.
- Still wrong (U185): the ground mesh itself. On the steep strip it has holes and folds, and about 6 runs in 10 drop through a hole or pass under a fold inside the slope instead of reaching the toe. This needs a decision on how the ground is meshed.

## §44 Are the s79 full-project numbers believable? (s79b, 2026-12-18)
- Right: the factor of safety of every planar slide equals the hand formula tan(30 deg) / tan(joint dip) exactly; unstable blocks are small (median 31 litres, largest 1.8 m3) and sit at the surface (median 0.4 m deep); falling rocks never go faster than free fall from their height (max 31 m/s after 56 m of drop), biggest energy 2.1 MJ, which matches a ~1.6 m3 block.
- Misleading: "1243 blocks" counts every cell the joints cut inside the rock. Only 156 can actually come out; 1087 are locked in. Blocks reach 24 m and 388 m3 because joints are taken as endless (default "infinite persistence"), while the mapped joints are only about 1-4 m across (radius median 1.1 m, max 4.3 m). "Actual persistence" is the honest setting for this slope.
- Wrong (U184): the big search windows (40 m, 80 m) extend the fitted ground surface past the edge of the scanned area. About a quarter of the blocks flagged unstable or marginal (17 of 62, 15 of 46) have no scanned point within 1 m, some 10 m outside the crop, and still get bolts and rockfall sources.
- Odd but correct: 46 blocks are "marginal" while their mechanism reads "stable": they cannot slide freely (wedge line flatter than the friction angle) but their FS (1.12-1.33) is under the 1.5 target.
- Conservative by design: each bolt's grouted length is sized for the bar's full strength, not for the small force needed, so even a 20-litre block gets a ~5 m bar (Schroeder & Swanston 1992). 64 blocks (2 % of the volume) overlap a neighbour found in an overlapping window.
- Rockfall in a 20 m crop says little: 96 % of the runs leave the crop's ground mesh after about 1 m; a real run needs the slope down to the track.

## §43 First full project on a real cloud (s79, 2026-12-18)
- Cloud: a 20 x 20 m piece (200,552 points, 10 cm spacing, 66 m high) of the Perozzo 2024 railway-portal slope, with the 50 hand-mapped planes that fall inside it as the reference. All of DSEPy ran in one CloudCompare session, default settings, in 3.3 minutes: sets, facet export, kinematics, key blocks, stability, bolts, rockfall, report.
- Sets found (dip/dip direction): J1 40/113, J2 64/161, J3 84/340, J4 84/265, J5 75/130. 27 of the 50 mapped planes lie within 20 degrees of one of them (J3 9, J4 8, J5 6, J1 2, J2 2; median gap 9-16 degrees); 23 mapped planes match no set. So the main steep sets are found; the defaults are not tuned for this slope.
- Results: 1243 blocks, 62 unstable, 46 marginal (FS: 1134 stable, 1 unknown because a strength input is missing); 97 of 108 blocks needing support got bolts (99 bolts, 506 m); rockfall 11,000 runs from 110 sources, 395 stopped inside the crop (most leave its edge); HTML report written.
- Problem (U183): one DSE "cluster" is every coplanar point of a set anywhere on the slope, so a facet can be 69 m long in a 20 m crop. Its roughness numbers then measure the whole slope, not one joint: 2-4 m peak-to-valley and JRC 64-94, while JRC only goes from 0 to 20. Those columns are wrong on real data until clusters are split into touching patches.
- The walk now also runs while Windows is locked: it no longer types or clicks, it presses buttons through Windows automation and Tk.

## §42 First real CloudCompare walks of every new window (s78, 2026-12-18)
- All 9 agent walks pass on the small synthetic slope: E0 start, E1 facet export (5 facets, every DXF there), E2 persistence export, E3f Kinematics (3 blocks), E3g stereogram + volume plot + 3D painting, E4c key blocks, E5d Stability, E6d Rockfall (100 runs), E7b Support (1 bolt).
- Real bug found: in the Stability section a marginal block showed "unknown". The bolt-force calculation mixed up a face's name (label) with its place in the list, so on real blocks (labels like 7, 12) it crashed and the block lost its status. Fixed; the table and the Stability section now agree, and Support designs its bolt.
- Layout bug found: in the Rockfall window the two "Impact law" choices were drawn on top of each other. Fixed.
- Why the walks never ran before (besides RAM): CloudCompare asks how to read a PLY file, the walk clicked "Show REPL" too early and pasted into nowhere, and DSEPy's Tk buttons and menu items (with icons) have no names Windows automation can see. The walks now press DSEPy's buttons and menus through Tk itself (the same commands the clicks run); the real mouse clicks stay in the user's W-release walk.

## §41 Why the walks never had enough RAM (s78, 2026-12-18 07:15)
- Measured with the PC idle: 1.4 GB free, 5.5 GB headroom (walk floor: 2 GB free and 6 GB headroom).
- Biggest users: the OLED Care screensaver (1.7 GB while it runs), Windows memory compression (1.4 GB), Windows Terminal (1.2 GB), Edge WebView windows (0.7 GB). No leftover DSEPy / CloudCompare / python process from the chain was running.
- So the screensaver alone keeps the PC under the floor whenever nobody is at it. U15 lets a walk switch it off and back on; Windows Terminal's 1.2 GB drops when old tabs are closed.
- Later the same morning Windows Terminal held 6.3 GB of private memory (old tabs, long history): the biggest single user.
- Bug found: the walk helper waited for 8 GB headroom, not the 6 GB the user allows for tiny walk clouds (U26). Fixed (tests/cc_bench.py WALK_COMMIT_GB, used by cc_walk, walk_e1 and run_smoke).
- Stopping the OLED Care screensaver leaves the Windows lock screen: walks refuse to type on a locked desktop (correct), so all 9 walks stopped with 'desktop busy' at 07:45 even though RAM was fine (2.4 GB / 8.1 GB). Walks need the PC unlocked (Chrome Remote Desktop) and the screensaver kept off while they run.

## §39 Bolt price file saved by Excel (s74)
- If you edit your bolt price file in Excel, Excel may add a hidden mark at the start of the file or use ';' between columns. DSEPy now reads both. Before s74, saving a price could wipe the bar names in that file.
- Still open: blocks found in mesh mode use only the largest single ground triangle for bolt heads, so bolts often "do not fit" (U179). Prices in other currencies are counted as EUR (U180).

## §38 Too much bolt force can make a block less safe (s70)
- In the limit-equilibrium model, a bolt force much bigger than needed pushes the block up the slope, so FS falls again (test: 2 x 440 kN gave FS 1.33 instead of >= 1.5). E7 therefore locks each bolt off at the needed force divided by the bolt count, never above its design load.

## §37 Stability lives inside the Kinematics window (s69)
- Stability is now a section under the block table of the Kinematics window. Unit weight, water and target FS are the ones of the Kinematics run; only the seismic values are set in the section.

## §36 trimesh / manifold3d against our own mesh code (s64)
- The mesh libraries trimesh and manifold3d give the same block volumes, cuts, neighbours and ray hits as DSEPy's own code (to 1e-9), but DSEPy's own code is faster for how it is used (volume 3x, cut 2x, neighbours 11x, rays 3x), so it stays. Nothing was switched (tests/test_u2_equality.py).
- Watch out: manifold3d's default float32 mesh loses a 1 m block at map (UTM) coordinates (volume 0); only its Mesh64 is safe.
- trimesh's ray helper ignores rays that skim a surface (angle under about 0.0006°); our own ray code does not.

## §35 Stereogram shows poles (s61)
- The stereogram plots poles, not planes. A plane dipping east has its pole on the west side (upstream labels the net "90=W"), so the sliding zone sits opposite the slope face's great circle.

## §34 Rockfall window (s58)
- The Rockfall window follows the Kinematics window: sources are the non-stable blocks (ticked by default) plus typed points; one material for the whole ground; results go back into CloudCompare as a mesh, one polyline per run, stop points and 3 fields. A 1 m3 block at unit weight 27 kN/m3 weighs 2752 kg and has a radius of 0.62 m (the sphere used for the lumped mass).

## §33 Rockfall in a steep gully (s57)
- Rockfall: in a steep gully the simulated block used to fall "through" the ground. When it crossed into the opposite slope, its new direction pointed straight back out of the new triangle, and the code ignored an exit at time zero. Now the block leaves at once or slides along the gully bottom, with friction from both slopes.

## §32 CloudCompare CSF command line (s55)
- CloudCompare's CSF command line: put the output format before the filter. The CSF ground filter runs as a separate CloudCompare.exe. The option that sets the saved file format (-C_EXPORT_FMT) only counts if it comes before -CSF; after it (as our design note had it) the ground file is still written in CloudCompare's own BIN format. We now use BIN on purpose: it keeps full coordinate precision and the "global shift" of big map coordinates; PLY loses centimetres on UTM numbers. The ground file is `<input name>_ground_points.bin`, next to the input.

## §31 Rockfall sliding and speed (s52)
- Rockfall sliding and speed: a block now slides, slows by friction and stops like a block on a real slope (checked against the textbook formula to 1e-9). The first slowdown was numpy doing tiny 3-number cross products; precomputing them per triangle made runs 1.8x faster. 1000 falls on a 250 000-triangle slope take 15 s.

## §30 Key blocks on real blocks (s51)
- Key blocks on real blocks. Each E3 block gets a code saying on which side of each joint set it lies, and a class: key block (falls or slides without support), potential key block (held by friction), stable, or not removable. On the Ouray 5 m crop most blocks (92 %) are not removable: they touch planes of one set on both sides, or joints stop so rock bridges hold the pieces. Only 24 small blocks (0.013 m³ in all) are key blocks. Block and set level agree for 81 % of the blocks; the rest differ because of real-block detail set-level theory ignores (joints that stop, faces on both sides of a set, planes not parallel to their set mean).

## §29 Key block theory at set level (s49)
- Key block theory at set level. Block theory treats every joint set as an infinite plane. Each choice of "above or below" each joint set gives one "joint pyramid" (JP), with a 0/1 code such as "110". A block made from a JP can come out of the slope only if no direction in the JP points into the rock behind the free face (Shi's theorem). In Goodman's 1995 example only one JP out of 8 can come out (110), and our code finds the same one. That block slides on joint set 3; its friction angle (20°) equals that joint's dip (20°), so its safety factor is exactly 1: right at the limit. If the joint strikes parallel to the slope with no side joints, the block is "infinite": it cannot come out.

## §28 Rockfall bounce frame (s46)
- Rockfall bounce: which way the block leaves the ground. RocFall3's own hand calculation (Verification 2) only matches if the bounce is computed in a frame turned so that the block's spin lies along the second ground direction. Turning the frame to follow the block's sliding direction instead gives the same energy but sends the block 1.3° off. Our code uses the spin frame and reproduces all 3 bounces of the manual's table to every printed digit.

## §27 Locales (s43)
- Upstream locales: two upstream keys (active_cloud_changed) exist only in en and es; es has 4 keys en lacks; many upstream translations are half-English (e.g. de "Erstellen Cluster Facetten"). Our new strings are in all 24 languages, checked by a test.

## §26 Speed (s42)
- Block search 15x faster. Most of the time went into two places: each cut piece was rebuilt from scratch with a linear program and a convex hull, and every shared face was clipped even when it could never glue two pieces. Now a piece is cut directly (like slicing a box with a knife: keep the corners on one side, add the cut points), and faces of endless joints are skipped. Same blocks; the 10 m Ouray test went from 30 min to under 3 min.

## §25 Real data on the PC (s40)
- Real data is now on the PC outside git: Perozzo 2024 (a 3.2 M point cloud with normals, 1405 hand-measured planes with dip, dip direction, radius, centre and normal, and CloudCompare plane/trace files) and Han 2025 (six slope clouds, xyz + colour, from 0.07 M to 9.8 M points). Perozzo and Han 4_x use big map coordinates (about 447000 / 4890000 and 682000 / 4803000), so tests must shift or use float64. Han 5 and 6 are local, not georeferenced. The Perozzo report does not state the map system or north, so we assume UTM 32N with north up (+Y) until the user confirms. Ouray is CC-BY 4.0 on Zenodo; we can use it in tests but not ship it, and must cite Lato et al. 2013.

## §24 Review of the stability code (s39)
- A block being pulled off its joint ("lifting", FS 0) used to get "required force 0", as if it needed no support; it now gets the smallest push that brings it back onto a joint at the target FS. A missing friction angle used to make a block look "stable"; it now shows "unknown". The Goodman-Bray toppling method breaks down when friction is very high (tan φ_base × tan φ_side ≥ 1, i.e. both ≥ 45°); the program now warns instead of giving a silent number.

## §23 Required force (s38)
- Required force with rough joints. With Barton-Bandis joints the friction depends on how hard the block is pressed, so the bolt force needs a few rounds of recomputing (5-6 in the test); the answer matches the target FS to 1e-6. For a tall thin block, the smallest force that stops it tipping forward can tip it backward; the code then searches over all edges.

## §22 Ouray planes are not parallel within a set (s37)
- Ouray planes are not parallel within a set. In the Ouray DSE file, planes of the same set point up to 60° away from each other, so their D values cannot be compared. Merging near planes by D only works on DSEPy output with fixed orientation. On Ouray it merges 0 of 219 planes. Some 0.625 m windows are cut by up to 209 planes.

## §21 Why one Ouray block was 'ambiguous' (s34)
- The program checks how a block can move (lift off, slide on one face, slide on two faces). It allowed a tiny rounding margin of 1e-9 kN on the forces, but never less than that. One Ouray block is a sub-millimetre sliver weighing only 3.6e-9 kN, so the margin was almost as big as its own weight, and two ways of moving looked possible at once. The margin is now a fraction of the block's weight, so the answer is the same for small and big blocks: this one slides on one face.

## §20 Roughness numbers (s35)
- Tse & Cruden's JRC formula was fitted on tiny 1.27 mm steps. Our point clouds are spaced mm to cm, so the Z2 JRC comes out lower than a lab JRC. Barton's straight-edge chart is a straight power law: JRC ≈ 400 a/L at 10 cm and 450 a/L at 1 m.

## §19 Block search speed (s31)
- The block search was slow because it compared every face with every other face on the same plane. Doubling the pieces made that four times slower. A cheap "are the boxes even close?" test removes almost all of these comparisons and the blocks stay exactly the same. The Ouray cut is very densely jointed (219 planes on about 30 × 30 m, median block 0.4 litre), so the whole cloud still takes hours in Python. A 10 m patch takes 30 min.

## §18 Sources for the stability checks (E5c, s32)
- Goodman & Bray 1976 toppling paper: the public scan on rocscience.com is image-only (no text layer). In Example 1 the text says a2 = 5.2 m, but the printed table only comes out with a2 = 5.0 m. With 5.0 m we get every printed force to 0.1 kN and the 2013 kN toe force to 0.1 %. Barton-Bandis: Hoek's spreadsheet (PRE, Figure 9) gives a ready worked example (φr 29°, JRC 16.9, JCS 96 MPa); its smallest normal stress (0.36 MPa) is exactly where the angle reaches 70°.

## §17 Multi-scale block search (s29)
- Bigger windows find bigger blocks; a crowded window is cut into nine smaller ones instead of being skipped.
- Blocks cut by the edge of the ground mesh are closed with a local flat ground and marked ("second pass").
- Wedges can now also topple (weight turns the block over an edge without pushing into the rock).
- On Ouray the multi-scale search is much slower than the old single pass (lighter run still going after 74 min); it needs a cheaper cap check.

## §16 Facet export after the user answers (s28)
- One DXF per export with a layer per facet, written by ezdxf; skipped facets (NaN values, failed shape) are listed in the CSV with the reason.

## Real-data clouds (user, 2026-12-17)
- Mittagong is dropped (Mendeley page answers 404; the public file list holds only Groundtruth.csv, 245 B).
- Perozzo et al. (2024), DOI 10.5281/zenodo.12684022, CC BY 4.0: Finale Ligure railway tunnel portal slope, UAV photogrammetry; DSE was one of the methods; manual mapping in CloudCompare. Files: Pointcloud-Subsampled-10cm-forROKA.txt, Manual-Discontinuities-Geometrical-Info.xlsx, Mapped_Discontinuity_Traces-Planes.dxf, Fitted_Discontinuity_Planes.bin, DOM_Processing-Report.pdf. Plan: manual planes = reference answers, after checking that the xlsx holds dip / dip direction and that the model is north-oriented (processing report).
- Han (2025), DOI 10.5281/zenodo.16934958, CC BY 4.0: Slope_4_1..4_4, Slope_5, Slope_6 .txt, no reference orientations: use only to show the pipeline runs.
- Location: Google Drive `G:\Mon Drive\Code\DSEPy\` (sizes match Zenodo). Read-only: copy into `%LOCALAPPDATA%\claude-dsepy-chain\data\perozzo2024\` / `data\han2025\` first, never write to G:. Slope_4_1 is 739 MB: subsample before CloudCompare runs (RAM floor).

## §15 Water and bolts in the block safety factor (s26)
- Three water options (fixed pressure per set, Hoek & Bray pattern for one plane or a two-joint wedge, flat water table).
- With water, earthquake, outside load and a bolt the program matches RocPlane's two published planar examples to 5 decimals.
- RocPlane measures load and bolt angles downward from horizontal.
- A flat water table gives twice the Hoek & Bray water force on a simple block (cautious).

## §14 Rock blocks on real data (s25)
- On Ouray with 219 endless DSE planes most 10 m windows are crossed by > 60 planes and were skipped (24 of 30).
- In the 6 analysed windows: 1578 closed blocks, mostly tiny (half < 0.012 m³), 18 movable (9 wedges, 6 planar, 3 slide-and-topple); volume check holds; north unchecked (U18).
- User answer U40: multi-scale windows, split instead of skip.

## §13 Kinematics checks (s22)
- For each block the program finds how it would move under its own weight: fall, slide on one joint, slide along two joints, or tip over, by a direction test (Goodman & Shi) with friction only.
- A keystone-like block is reported not removable. On test blocks every answer matches the textbook.

## §12 Rock blocks from joints (s16, s17, s19)
- The rock under the ground is cut by each joint plane in turn, inside overlapping windows. Pieces touching a window edge are dropped. The same block found in two windows is kept once.
- Finite joints: two pieces are glued back into one (possibly non-convex) block when the joint covers less than 95 % of their shared face (rock bridge).
- The ground can be a plane or a triangle mesh.

## §11 How DSEPy computes the safety factor of a rock block (s20)
- A block on rock joints is checked by a force balance: weight, water on the joints, earthquake shaking and any outside force are added into one vector.
- The program finds how the block can move: lifts off (FS 0), slides on one joint, slides along the line where two joints meet, or is held (FS infinite).
- FS = the joints' shear strength / the force pushing the block down.
- Checked against four published examples; every number matches to its printed digits.
- The RocPlane manual Problem 1 (tension crack case) prints inconsistent intermediate values; its final FS is right only with the crack 90 % full.
- For earthquakes all horizontal directions are tried and the worst kept (straight down the dip on a simple slope).

## §10 Facet export robustness (s12)
- A cluster with 3+ points all on one line has no surface. It used to stop the whole export; now it is skipped and counted in the log.

## §9 What a persistence facet is (s13)
- In today's code a persistence facet is one plane of the persistence analysis (one row of `stereonet.analyze_persistence`, grouping by `stereonet._cluster_plane_groups`).
- Points: inside one family (DS > 0), clusters (cl > 0) whose median D is within the D tolerance (default 1e-5) of another join the same plane; it uses the merged step-3 fields cl, A, B, C, D.
- Plane: normal = median A, B, C of the first cluster of the group, D = its median D; planes numbered by D (plane_id 1..n per family).
- Shape: no mesh; points projected on dip and strike axes, 2-D convex hull gives P_dip, P_strike, P_max, area; planes with < 3 points skipped.
- Storage: only numbers in `self.report_records["persistence"]` (+ persistence-report.txt and histograms if "Export results" is ticked); the points per plane are not kept, so the export rebuilds the groups from the cloud.

## §8 Bolt catalogue (s10)
- `data/bolt_catalogue.csv`: 28 rows (SPEC columns + `notes`) from Minova, DSI/Sandvik and DSI Surrey data sheets. Only 5 rows have prices (3 rebar derived from a Swiss merchant list, 2 IndiaMART); makers quote only (U30, U31).
- FX from ECB 2026-12-16 (EUR/CHF 0.9326, EUR/INR 98.5785). Details and sources: `dev/DESIGN_E7_catalogue.md`.

## §7 RAM floor on this PC (s7, s9)
- Commit headroom stays at 7.2-7.9 GB, under the 8 GB floor, so every CloudCompare run waits the full 45 min before the 'lighter run' rule lets a tiny cloud go (U26).

## §6 Friction from roughness (U8, s6)
- DSEPy measures how far points sit from the facet plane, which is a height. The usual JRC formulas (Z2, Rp, Tatone-Grasselli) need slopes along a line; a height alone cannot give them.
- Barton's method turns the height of the bumps over a length into JRC, and that fits our data.
- Rocscience programs do not measure roughness: you type JRC, JCS and φr.
- Scanner noise makes surfaces look rougher, so remove noise first.
- Check the [V] items of `dev/DESIGN_U8.md` against the original papers before coding any number.

## §5 scipy missing inside CloudCompare (s5)
- Solved in s7. CloudCompare 2.14 starts its embedded Python 3.13 isolated (-I): no user site, PYTHONPATH ignored. Packages from `python.exe -m pip install --user` go to `%APPDATA%\Python\Python313\site-packages`; DSEPy sees them only because `main_gui.py` `_add_runtime_packages()` adds that folder. Any script that imports DSEPy modules without main_gui.py (smoke scripts) must add it itself: `tests/smoke/_userpath.py`.

## §4 Open outcrop point clouds for testing (U3, s3)
- Big files stay outside the repo in `%LOCALAPPDATA%\claude-dsepy-chain\data\`. They are untrusted data: never run anything from them.

| Dataset | Link | Licence | Source | Size / format | Points | DSE or ground truth |
|---|---|---|---|---|---|---|
| Ouray rock cut, Colorado (downloaded, `data\ouray\`) | https://doi.org/10.5281/zenodo.11386933 | CC BY 4.0 (Zenodo, re-shared by a third party, U17) | Wu, X. (2024) Zenodo "Case study in Ouray (Colorado, USA)"; original Lato, Kemeny, Harrap & Bevan (2013) Computers & Geosciences 50:106-114 | 172.6 MB RAR, ASCII txt inside | 1,515,722 (x y z intensity, no normals, ILRIS-3D, ~2 cm) | Yes: DSE output inside (cluster.txt with set, cluster, n, A B C D; per-set files). Compared in Riquelme et al. 2014 (C&G 68:38-52) and Wu et al. 2021 (Remote Sensing 13(15):2894, Tables 1-2). |
| Mittagong, NSW (not downloaded: Cloudflare check, U19) | https://doi.org/10.17632/dmtmt96g4t.1 | CC BY 4.0 | Singh, S. (2020) Mendeley Data | LAS 59 MB filtered / 484 MB raw, clustered CSV, Groundtruth.csv | ? | field compass ground truth + several algorithms |
| Riquelme lab granite blocks (not downloaded, 1.7 GB .ptx) | https://doi.org/10.5281/zenodo.6772960 | CC BY 4.0 | Riquelme, A. (2022) Zenodo | .ptx | ? | persistence test cloud |

- Licence to be checked against rockbench.org terms (U17).
- Ouray set means from cluster.txt (normals up, weighted by points; dip direction/dip): 251/36, 178/70, 132/72, 092/56, 294/66. They are in the scanner frame; north not checked (U18).
- `tests/synthetic.py` makes known-answer clouds: slope + 3 sets 70/180 s=2 m, 45/090 s=1.5 m, 80/300 s=3 m; wedge 60/135 + 60/225 -> trend 180, plunge 50.77 deg; toppling column with b/h < tan(psi) flag; key block of 4 planes, volume ~95 m3. Conventions checked against `stereonet.f_vnorm2clar_v02`.
- Citations still missing a page: Hoek & Bray 1981 toppling criterion, apparent-dip formula (add before E3 uses them).

## §3 CloudCompare Python runtime facts (s2, 2026-12-17)
- Python 3.13.14 (uv build). pip refuses `--user` alone ("externally managed"); use `python.exe -m pip install --user --break-system-packages -r requirements.txt` (writes only to %APPDATA%\Python\Python313, no admin; own choice, U14). Installed: numpy 2.4.6 (bundled), scipy 1.18.1, matplotlib 3.11.2, Pillow 13.0.0, scikit-learn 1.10.0. That user folder is shared with any other Python 3.13 on the PC (the system Python 3.13 now sees them too).
- Run a script from the command line: `CloudCompare.exe -SILENT -AUTO_SAVE OFF -O cloud.ply -PYTHON_SCRIPT script.py`. CloudCompare exits when the script ends. `sys.argv` holds only the script path, so pass inputs through env vars. Inside, `pycc.GetCmdLineInstance().clouds()[0].pc` is the cloud loaded with -O (also `meshes()`, `saveCloud`, `saveMeshes`, `importFile`, `exportEntity`). In the GUI use `pycc.GetInstance()`.
- Cloud: `points()`, `normals()` (numpy arrays), `setNormals`, `hasNormals`, `computeNormalsWithOctree/Grids`, `orientNormalsWithMST/FM`; colours `colors()`, `setColors`, `setColor`, `setPointColor`; scalar fields `addScalarField(name)` -> index, `getScalarField(i).asArray()[:] = values`, then `computeMinAndMax()`.
- Mesh: `ccMesh` has `addTriangle`, `setAssociatedCloud`; cccorelib has `Delaunay2dMesh`. Add to the tree: `pycc.GetInstance().addToDB(obj)`. Save: `pycc.FileIOFilter.SaveToFile(obj, path, pycc.FileIOFilter.SaveParameters())`; load: `LoadFromFile`.
- qMeshBoolean, qCSF, qFacets, qM3C2 are NOT in pycc/cccorelib. qCSF and qM3C2 have command-line keywords (reachable only by running CloudCompare.exe as a subprocess); qFacets probably too (unchecked). qMeshBoolean: GUI only. `plugins-python\pym3c2` is built for Python 3.12 and does not load in 3.13.
- Test bench: `tests/smoke/run_smoke.py` (headless, one smoke script per package; first run passed: 200 points, mean_z matches within 1e-4, scalar field added, .bin saved), `tests/walks/cc_walk.py` (GUI walk via pywinauto: start CloudCompare with the cloud, click the Python plugin's "Show REPL", paste the README launch line for main_gui.py; dev .venv only, `requirements-dev.txt`). The walk refuses to type while a screensaver / lock screen is active. Baseline walk not run yet: the screensaver was on for 50 min (U15).

## §2 CloudCompare 2.14.0 is installed (user, 2026-12-17)
- Folder `C:\Program Files\CloudCompare`. Its Python: `plugins\Python\python.exe` = Python 3.13.14 (same minor
  version as our `.venv`). At first only numpy 2.4.6 + pybind11 are in it: E0 installs `requirements.txt` with
  `-m pip install --user`. Type stubs `pycc.pyi` / `cccorelib.pyi` sit in its site-packages: read them for the API.
- C++ plugins that may help later (check whether Python can call them): qCSF (ground filter, E6),
  qMeshBoolean (mesh booleans, E3), qPoissonRecon (meshing), qFacets, qCompass, qM3C2.

## §1 CloudCompare 2.14.0 install (2026-12-17)
- Latest stable = 2.14.0 (2026-12-13). winget only has 2.13.2, so it does not give the latest.
- The Windows installer `CloudCompare_v2.14.0_setup_x64.exe` (MD5 43D5B2A80CCA4D308991DD3B10807E7A, checked) is
  Inno Setup; its Python plugin is an optional component. It installs into Program Files, so it needs an
  administrator prompt (UAC), which unattended sessions must never raise. `innoextract` 1.9 cannot unpack this
  Inno version. The 7z archive download answered 403. The user installs it by hand (tick "Python plugin").
- Downloaded installer kept in `%LOCALAPPDATA%\cc-dl\`.

## §40 Bolts on a ground mesh (s76)
With a ground mesh, the free face of a block is cut into many small triangles. Bolt design used only the biggest triangle, so it could place only one bolt and said 'does not fit'. Now the touching, nearly flat triangles are joined back into one face before the bolts are placed.
