# DESIGN_E4 - key block theory (set level E4a; real blocks E4b)

1. Input: joint sets (dip, dipdir[, phi]) as infinite planes through one point, free faces (dip, dipdir) with the
   rock BELOW each face. Several free faces = a convex rock corner (slope face + upper ground face): the rock is
   the intersection of the lower half-spaces, so the excavation pyramid EP is the intersection of the moved
   rock-side half-spaces (Goodman 1995 p. 396: EP = intersection of the moved free surfaces, SP = complement).
2. Joint pyramids (Goodman 1995 p. 396): one JP per code "d1 d2 ... dn", digit i = 0 upper half-space of set i
   (block side of the upward normal n_i = kinematics.plane_normal), 1 lower half-space. Face normal into the
   block m_i = n_i (digit 0) or -n_i (digit 1), the convention of kinematics (DESIGN_E3 2.6). A vertical set has
   a horizontal "upward" normal pointing to its dip direction.
3. Shi's theorem (Goodman 1995 p. 396, Fig. 24): a block is finite iff its block pyramid JP n EP = {0}; it is
   removable iff it is finite and its JP is not empty. Types: "infinite" (JP n EP != {0}), "tapered" (JP empty,
   finite, not removable), "removable". JP non-empty = interior point exists = kinematics.removable LP (shared
   with E3). JP n EP = {0} for the closed cone {s : a_k . s >= 0}: Stiemke's alternative, the a_k span R3 and
   some y > 0 has sum y_k a_k = 0 (LP feasibility with y >= 1). A cone touching EP only along a line (joint
   strike parallel to the slope face, no lateral release) is infinite.
4. Mode under the resultant A (default gravity (0,0,-1); pass W g + other forces for water, bolts, seismic):
   kinematics.mode_analysis unchanged (lifting / single face i / double face ij, Goodman & Shi ch. 9 via
   SWedge theory manual 3 pp. 12-15, Goodman 1995 p. 397 Fig. 26). Labels as Goodman Fig. 26: "0" lifting,
   "1" sliding on set 1, "13" on sets 1 and 3, "-" no mode (held).
5. Stability (Goodman 1995 p. 398: "A key-block is a block that is removable; it also has a sliding mode and it is
   unstable without support"): cohesionless limit equilibrium on the sliding faces, FS = sum N_i tan(phi_i) / D
   (D = driving force along the sliding direction s, N_i normal forces, from mode_analysis; Hoek & Bray vector
   method, SWedge theory manual 4.4). Lifting: FS = 0. Classes: "key block" (removable, mode, FS < 1),
   "potential key block" (removable, sliding mode, FS >= 1, held by friction), "stable" (removable without a
   mode or with no driving force D ~ 0 = safe even without friction, tapered, infinite). FS = 1 counts as
   stable: own choice (to confirm).
6. Not here (E4c): GUI tab, stereogram, concave excavations (rock = union of half-spaces), rotation modes, cohesion
   and water pressure terms at set level (E5 does them on real blocks).
7. E4b, key-block check of E3's real blocks (check_blocks, summary). Set orientation = mean upward normal of the
   set's planes (disc set_ids). JP code of a block: one digit per set (sorted set ids): "0" / "1" = the side of
   the set's planes the block lies on (m . n_set > 0 -> above, "0"), "x" = no face of that set. A set with faces
   on both sides (a slab between two planes of the set, or the step of a non-persistent joint in a fused
   non-convex block) takes the side of the larger face area and is listed in both_sides: own choice (to
   confirm, U125; Goodman & Shi's code describes one corner). Set level for the block = analyse_jp on its
   present sets with free face = the block's local slope face (E3 slope_face, rock below; U126). Block class
   reuses the analyse_blocks row (removable, mechanism, mode) and, if given, the E5 FS (factor_of_safety FS
   by block id): "not removable" (kinematics.removable false), "key block" (falling, sliding with FS < 1 or
   E3's friction test, toppling, ambiguous), "potential key block" (sliding mode held by friction), "stable"
   (no mode), "error" (U127, U128). agrees = same class as the set level ("not removable" = set type
   tapered or infinite); a disagreement gets a note (finite persistence, both sides, curved ground, friction).


Worked example: Goodman 1995 Table 1 (50/220, 40/170, 20/70), free face 48/35: only JP 110 is removable (Fig. 24); under gravity it slides on set 3 (label "3"); the 8 JPs carry the labels 0,1,2,3,12,13,23 and one with no mode (Fig. 26).

Source: Goodman 1995, Block theory and its application, Géotechnique 45(3) 383-423 (src-cache/s49).
