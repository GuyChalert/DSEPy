# DESIGN_K1: joint persistence per set (U200, s84)

User answer 2026-12-19 (SPEC §5): each joint set gets its own persistence option, all kept to the user's choice:
unlimited (overestimate: more, smaller blocks), as seen (underestimate), today's one outline per plane, a
statistical size from the set's persistence analysis (4th option); the 95 % coverage is tunable to "extend" joints.
Plus a web search on how other programs model partial persistence, to find a more realistic middle case.

## 1. What a block search needs to know
DSEPy cuts the rock with every joint plane, then glues back the pieces whose shared face is not a joint
(rock_blocks.fuse_pieces). A face is a joint when at least f_min (default 0.95, U39) of its area lies inside the
joint's outline on that plane. The scan only shows a joint where it is already open on the cliff, so the part of
a joint behind a block still in place is never seen (FINDINGS §52): the outline rule decides how far a joint is
assumed to go beyond what was scanned.

## 2. How others do it (web, read 2026-12-19; [P] = page read, [S] = search summary only)
- 3DEC (Itasca 9.1 manual, `block contact persistence f length L` [P]): joints are cut through the model, then a
  fraction 1 - f of each joint's contact area is tagged as rock bridges (round patches of diameter L, random
  layout, f between 0 and 1); the user gives the bridges intact-rock strength. Persistence = joint area / plane
  area (Einstein et al. 1983 [S]). https://docs.itascacg.com/itasca910/3dec/block/doc/manual/block_manual/block_commands/block.contact/cmd_block.contact.persistence.html
- RocPlane (Rocscience help, Joint Persistence Analysis [S, page partly read]): persistence = trace length of
  the sliding plane, a statistical distribution (mean, sd, min, max); a wedge exists only if its failure plane is
  not longer than the sampled persistence; unticked = infinite. Large / small joint spacing give lower / upper
  bounds of the probability of failure. https://rocscience.com/help/rocplane/documentation/probabilistic-analysis/joint-persistence-analysis
- UnWedge (Rocscience help, Joint Structure Continuity [S]): per joint set Infinite, Persistence (maximum joint
  length on the sliding plane) or Trace Length (on the excavation face), fixed or random; wedges are scaled down to
  fit. https://www.rocscience.com/help/unwedge/documentation/scaling-wedges/joint-structure-continuity
- Kong et al. 2021, Remote Sens. 13(13) 2540 (point cloud blocks) [P, up to §4.1]: deterministic network = mapped
  planes extended into the rock ("logical extension", no rule given); stochastic network = discs of finite size in
  3DEC, trace length log-normal (KS test), 100 realisations. https://www.mdpi.com/2072-4292/13/13/2540
- Kim, Cai, Kaiser & Yang 2007, RMRE 40:169-192 [S]: persistent-joint assumptions give smaller blocks than real
  rock masses; persistence matters most for massive rock. https://link.springer.com/content/pdf/10.1007/s00603-006-0093-8.pdf
- Rocscience DFN case study (RS3 + RocSlope3 + Dips) [S]: DFN only for the critical sets; trace intersections can
  form wedges even when persistence looks low. https://www.rocscience.com/learning/discrete-fracture-network-modelling-rock-slope-stability

Common ground: (a) infinite joints are the standard upper bound; (b) the realistic middle is a joint SIZE per set,
taken from measured trace lengths (fitted law) and applied as discs (DFN) or as a length check (RocPlane /
UnWedge); (c) rock bridges as an area fraction (3DEC / Einstein) for strength, not for geometry.

## 3. Options in DSEPy (per set; Kinematics window 'Per set...', empty = main window value)
| option | outline used | meaning | status |
|---|---|---|---|
| unlimited | none (infinite) | upper bound: every plane cuts the whole window; bedding beyond the outcrop | built (pre-merge U76 for these sets only) |
| outline per plane | convex hull of all the plane's points | middle, fills rock bridges between patches | built (old 'actual') |
| as seen | convex hull per touching patch | lower bound: only scanned joint | built s84 |
| statistical | each patch outline enlarged to the set's fitted size (mean or a percentile of the trace-length / patch-size law, with censoring and truncation corrections) | DFN-like middle case, as Kong 2021 / RocPlane | with task 1m (needs the size-law fit first) |

Coverage % (f_min) per set (default 95): a face counts as joint when this share is covered; lowering it extends
the joints in effect (a 3DEC-like persistence: 50 % = a face half-covered by scanned joint is taken as cut).

Later (U194 probabilistic FS): Monte Carlo over the statistical size, as RocPlane / Einstein 1983.
