# DESIGN_U8 - from facet roughness to a friction angle (literature + software review)

Status: design note for the user (SPEC §5 U8). Nothing here is a default until the user confirms.
Written by session s6. Clean room: Rocscience tools only through their public help pages.
Cache of the sources I opened: `%LOCALAPPDATA%\claude-dsepy-chain\src-cache\` (he.txt, pp.txt, bu.txt ...).

**Honesty flag.** Barton & Choubey 1977, Barton & Bandis 1982/1990, Tse & Cruden 1979, Maerz 1990,
Yang 2001, Patton 1966, Ladanyi 1970 are paywalled or old proceedings: I could not open them. Their
equations below come from open secondary sources (named in each line). Marked **[V]** = still to verify
in the original, with the page, before any number goes into code. I give page ranges of the articles
that I could confirm from reference lists; **equation page numbers are all [V]**.

## 1. What DSEPy measures (SPEC §3 E1)
- Per facet: `roughness_std_m` = std of point distances to the best-fit plane; `roughness_p2v_m` =
  peak-to-valley of those distances; `L_max`, `L_strike`, `L_dip` (m); `n_points`, `area`.
- This is an AMPLITUDE measure over a length (about the facet size). CloudCompare's own "Roughness"
  tool is the same idea: distance from a point to the best-fit plane of its neighbours (CloudCompare wiki,
  https://www.cloudcompare.org/doc/wiki/index.php/Roughness). It is not a JRC.
- It is NOT a slope measure. Z2, Rp, theta*max/(C+1) need local slopes at a fixed sampling step. Std
  alone cannot give them. Barton's amplitude (a/L) method needs only amplitude and length: it fits us.
- Point-cloud noise adds apparent roughness (Poropat 2008, sect. 4.2; Bitenc, Kieffer, Khoshelham 2019,
  ISPRS Arch. XLII-2/W13:935, doi:10.5194/isprs-archives-XLII-2-W13-935-2019). Std must be noise-corrected.

## 2. Barton-Bandis (the law to implement)
- Barton N. (1973) Review of a new shear-strength criterion for rock joints. Eng. Geol. 7(4):287-332.
  doi:10.1016/0013-7952(73)90013-6. First form with JRC-like term. Eq. page [V].
- Barton N., Choubey V. (1977) The shear strength of rock joints in theory and practice. Rock Mech.
  10:1-54. doi:10.1007/BF01261801. 130 joints, 10 standard profiles (JRC 0-20), tilt/Schmidt tests.
  - Peak: tau = sigma_n * tan( phi_r + JRC * log10(JCS / sigma_n) ).  (seen in Barton 2008, eq. 2, ACG
    Rock Dumps 2008 keynote, doi:10.36487/ACG_rep/806_1_Barton; original eq. number/page [V]).
  - Residual angle: phi_r = (phi_b - 20) + 20 * (r / R). phi_b = basic (flat, saw-cut dry) angle; R = Schmidt
    rebound on dry unweathered surface, r = rebound on the wet weathered joint wall. [V: formula and page]
  - JCS from Schmidt rebound and rock density (Miller 1965 / Deere & Miller 1966 chart) [V].
  - Range of use: JCS/sigma_n about 3 to 500 [V]. Barton later caps JRC*log10(JCS/sigma_n) near 50 deg [V].
- Scale corrections: Barton N., Bandis S. (1982) Effects of block size on the shear behavior of jointed
  rock. 23rd US Symp. Rock Mech., Berkeley (AIME), pp. 739-760 [V pages; abstract confirmed on onemine.org].
  - JRC_n = JRC_0 * (L_n / L_0)^(-0.02 * JRC_0)
  - JCS_n = JCS_0 * (L_n / L_0)^(-0.03 * JRC_0)   (L_0 = 0.1 m lab length, L_n = field block length) [V]
  - Basis: Bandis S., Lumsden A., Barton N. (1981) Experimental studies of scale effects on the shear
    behaviour of rock joints. Int. J. Rock Mech. Min. Sci. Geomech. Abstr. 18(1):1-21 [V].
- Barton N., Bandis S. (1990) Review of predictive capabilities of JRC-JCS model in engineering practice.
  Proc. Int. Symp. Rock Joints, Loen, Norway (Balkema), pp. 603-610 [V]. Introduces the straight-edge
  (maximum amplitude over length) estimate of JRC (named in He et al. 2024, below).
- Review, open access: Barton N., Wang C., Yong R. (2023) Advances in joint roughness coefficient (JRC)
  and its engineering applications. J. Rock Mech. Geotech. Eng. 15:3352-3379. doi:10.1016/j.jrmge.2023.02.002.
  Best place to read the amplitude chart and the current limits; not opened by me [V].

## 3. JRC from measurements
Sampling step matters for all slope methods (Yu & Vayssade 1991). Most published fits use 0.5 mm.

| Method | Formula (as quoted) | Input | Fit for DSEPy? |
|---|---|---|---|
| Barton chart (1977) | visual match to 10 profiles, 10 cm long | profile | no, but gives the 10 anchor points |
| Barton & Bandis amplitude (a/L) 1982/1990 | JRC from chart of max amplitude a against length L | a, L | YES: matches p2v and L |
| Tse & Cruden 1979 (Z2) | Z2 = sqrt( sum (y_i+1 - y_i)^2 / (M dx^2) ); JRC = 32.2 + 32.47 log10 Z2 | profile, step dx | needs profiles |
| Yu & Vayssade 1991 | linear in Z2, one fit per step 0.25/0.5/1.0 mm | profile | needs profiles |
| Maerz et al. 1990 (Rp) | JRC = c (Rp - 1)^k, c about 400; Rp = true length / projected length | profile | needs profiles |
| Yang et al. 2001 | Z2 fit with step-dependent constants; JRC about 32.69 + 32.98 log10 Z2 (0.5 mm) [V] | profile | needs profiles |
| Tatone & Grasselli 2010 | theta*max/(C+1), 2D apparent dip; fits for 0.5 and 1.0 mm [V] | profile | needs profiles |
| Grasselli 2001/2002 | 3D: theta*max/C, A0 over the shear direction | meshed surface | phase 2 at best |

Sources and pages:
- Tse R., Cruden D.M. (1979) Estimating joint roughness coefficients. Int. J. Rock Mech. Min. Sci. Geomech.
  Abstr. 16(5):303-307. doi:10.1016/0148-9062(79)90241-9. JRC equation as printed in Poropat 2008 eq. 6 (p. [V]).
- Yu X., Vayssade B. (1991) Joint profiles and their roughness parameters. Int. J. Rock Mech. Min. Sci.
  Geomech. Abstr. 28(4):333-336. doi:10.1016/0148-9062(91)90598-G.
- Maerz N.H., Franklin J.A., Bennett C.P. (1990) Joint roughness measurement using shadow profilometry.
  Int. J. Rock Mech. Min. Sci. Geomech. Abstr. 27(5):329-343. doi:10.1016/0148-9062(90)92708-M. Form of
  the equation: Poropat 2008 eq. 2; the exponent was lost in the text I could read [V].
- Yang Z.Y., Lo S.C., Di C.C. (2001) Reassessing the joint roughness coefficient (JRC) estimation using
  Z2. Rock Mech. Rock Eng. 34(3):243-251. doi:10.1007/s006030170012.
- Tatone B.S.A., Grasselli G. (2010) A new 2D discontinuity roughness parameter and its correlation with
  JRC. Int. J. Rock Mech. Min. Sci. 47(8):1391-1400. doi:10.1016/j.ijrmms.2010.06.006. Fits (0.5 mm:
  JRC = 3.95 * (theta*max/(C+1))^0.7 ... ; 1.0 mm: 2.40 * (...)^0.85 ...) are quoted by a secondary source
  with the offsets uncertain: do NOT code before reading the paper [V].
- Grasselli G., Wirth J., Egger P. (2002) Quantitative three-dimensional description of a rough surface and
  parameter evolution with shearing. Int. J. Rock Mech. Min. Sci. 39(6):789-800.
  doi:10.1016/S1365-1609(02)00070-9.
- Grasselli G., Egger P. (2003) Constitutive law for the shear strength of rock joints based on
  three-dimensional surface parameters. Int. J. Rock Mech. Min. Sci. 40(1):25-40.
  doi:10.1016/S1365-1609(02)00103-X (the peak-strength law; needs tensile strength, 3D mesh, shear
  direction; too heavy for DSEPy now). Grasselli's thesis: EPFL 2001, "Shear strength of rock joints
  based on quantified surface description".
- Open comparison of 2D parameters: He et al. (2024) Front. Earth Sci. 12:1367778,
  doi:10.3389/feart.2024.1367778 (CC BY). Its Table 1 lists theta_2D and h_2D (mm) of the 10 standard
  profiles with actual JRC 0.4, 2.8, 5.8, 6.7, 9.5, 10.8, 12.8, 14.5, 16.7, 18.7 (0.5 mm step). Good
  anchor data for an own fit (facts, not creative content).
- Point-cloud JRC studies: Poropat G.V. (2008) Remote characterisation of surface roughness of rock
  discontinuities. SHIRMS 2008, ACG Perth, doi:10.36487/ACG_repo/808_123 (Maerz and Tse-Cruden on 3D
  clouds; warns that range noise overestimates JRC). Scalco et al. (2022) Sci. Rep. 12:10822,
  doi:10.1038/s41598-022-15030-y (SfM plugs, 3D Ra, JRC from Z2 on profiles only; no friction angle).
  Momeni et al. (2023) IOP Conf. Ser. Earth Environ. Sci. 1124:012062 (friction angle from photogrammetry
  with Z2 JRC vs peak and residual). Nobody gives a validated JRC from facet std alone.

## 4. Patton, Ladanyi & Archambault (large scale and bilinear)
- Patton F.D. (1966) Multiple modes of shear failure in rock. Proc. 1st Congr. ISRM, Lisbon, vol. 1,
  pp. 509-513 [V]. tau = sigma_n tan(phi_b + i) at low stress; tau = c + sigma_n tan(phi_r) at high stress.
  i = angle of regular asperities (large-scale waviness).
- Ladanyi B., Archambault G. (1970) Simulation of shear behavior of a jointed rock mass. 11th US Symp. Rock
  Mech., Berkeley, AIME, pp. 105-125 [V]. Smooth curve between the two Patton lines, with a_s = sheared
  area ratio and v = dilation rate; needs asperity statistics DSEPy does not measure.
- Use of Patton in practice: the waviness angle i of Swedge (below). For us i = (mean dip of facets of a
  set) minus (their lowest dip), or a user value: own choice (to confirm).

## 5. What software offers (public pages only; read 2026-12-17)
- RocPlane (Rocscience help, "Failure shear strength"): Mohr-Coulomb; Barton-Bandis (inputs phi_b, JRC,
  JCS, phi_r; phi_r from Schmidt r and R); Hoek-Brown; generalized Hoek-Brown; power curve. Refs: Barton
  1973, 1976, Barton & Choubey 1977, Barton & Bandis 1990, Hoek & Bray 1981, Miller 1988 (waviness).
  https://rocscience.com/help/rocplane/documentation/input-data/failure-plane-properties/failure-shear-strength
- Swedge (help, "Joint shear strength"): Mohr-Coulomb, Barton-Bandis, power curve (a,b,c,d); same refs;
  optional waviness angle = (mean dip - min dip) of measured plane dips, added as tan(phi + i).
  https://www.rocscience.com/help/swedge/documentation/input-data/joint-properties/joint-shear-strength
  (and .../joint-waviness-angle). Input is user typed: no link from a measured roughness to JRC.
- Dips: kinematic (friction cone, single angle); I found no joint strength page. Swedge imports Dips
  planes only, not strengths. (Not re-fetched; check before quoting.)
- RocPro3D, ShapeMetriX3D (3GSM), Split-FX: no public page found that states a roughness-to-friction
  method. Not verified; do not claim anything.
- CloudCompare: Roughness = distance to local plane (see sect. 1); Compass plugin maps traces/planes and has
  no roughness-to-strength. Datarock "JRC proxy" (https://help.datarock.com.au/knowledge-base/joint-roughness-coefficient-proxy)
  exists for drill core images; not opened.
- Conclusion: all of them take JRC, JCS, phi_r typed by the user. None converts a point-cloud std to JRC.

## 6. Data for an own fit (U8 fallback)
| Name | Size | Access | Licence |
|---|---|---|---|
| Beyhan M., Pinarci E.: Experimental data on basic friction, surface roughness and shear strength of laboratory-created rock discontinuities, Mendeley Data, doi:10.17632/tz2nr5rn8d.1 | 30 rock types: UCS, profilometer, tilt, direct shear | free download | not seen in my fetch (page needs login redirect): check |
| Pinarci E.: supplementary data for "A simple and practical approach for determining the shear strength of fresh, unfilled discontinuities", doi:10.17632/h4cd56wpsf.1 | not seen | Mendeley | check |
| Frontiers in Materials 2025, doi:10.3389/fmats.2025.1662066: sandstone tension-joint replicas, morphology parameters vs JRC from shear tests | tables in paper | open | CC BY (journal) |
| Environ. Earth Sci. 2021, doi:10.1007/s12665-021-09606-6: crystalline rock direct shear data set | tables | paper (supp. file?) | check |
| Barton & Choubey 1977 (130 joints) and He et al. 2024 Table 1 (10 profiles) | small | in papers | take facts (numbers) only, cite |
Weak point: few sets give 3D facet std/p2v AND friction on the same joint. The fit would be
JRC vs (p2v / L) calibrated on the 10 Barton profiles (L = 0.1 m), then checked on the shear-box tables.

## 7. Recommendation (all "own choice (to confirm)")
1. Law: Barton-Bandis peak, tau = sigma_n tan(phi_r + JRC_n log10(JCS_n / sigma_n)), with an upper limit
   on the angle added by roughness [V cap]. It is the only law in all the software above and the one
   the SPEC names. Grasselli law: later, if 3D meshes and shear direction are added.
2. Roughness to JRC: Barton's amplitude (straight-edge) idea: JRC from a / L with a = p2v corrected for
   noise (or a = k * std, k to fit) and L = facet length along the sliding direction (L_dip for
   planar, the line of intersection direction for wedge). Because the chart is read at the block length,
   JRC_n is obtained directly at facet scale: do NOT apply the 1982 scale formula a second time.
   The chart numbers are not in my sources: either read them in Barton, Wang & Yong 2023 or fit
   own (section 6). Until then there is no default JRC law (see Q U23).
3. Extra user inputs (per set, with a facet override): phi_r (or phi_b + Schmidt r, R), JCS (UCS, or
   Schmidt), optional waviness i, cohesion c = 0. Defaults: none for JRC/JCS/phi_r; if absent, the
   table stays on the single Mohr-Coulomb angle (the SPEC default "one value for all facets").
4. sigma_n: from the block, per facet: sigma_n = N_facet / A_facet (N from E5 equilibrium; planar:
   W cos(psi) / A, minus water uplift). For wedges N1, N2 depend on phi: iterate (fixed point, a few
   rounds). Never use a fixed sigma_n. Effective stress if water is on.
   Note (s18, DESIGN_E5): the FS itself needs no σn iteration — normal forces come from equilibrium alone; only the required-force solve iterates.
5. Output: the friction angle varies with sigma_n, so store phi_eff = atan(tau / sigma_n) per facet and
   per load case; show JRC, JCS, sigma_n used in the volume table; flag if JCS/sigma_n is out of range.

## 8. U-questions (U23-U25)
- **U23** JRC from our roughness: accept the amplitude (a/L) route with p2v corrected for scanner noise,
  with the chart read from Barton, Wang & Yong 2023 (or an own fit on the 10 Barton profiles, section 6)?
  Or add a profile route (Z2 / theta*max on a re-gridded facet, 0.5-1 mm step) in a later phase?
- **U24** Which user inputs are acceptable: phi_r (or phi_b + Schmidt), JCS, waviness i per set; and may
  DSEPy refuse the Barton law (keep Mohr-Coulomb) when one of them is missing?
- **U25** sigma_n: from block weight per facet with iteration, and which cap on the roughness angle and
  on JCS/sigma_n (suggest the limits in [V] after reading Barton 1977/2023)?

## 9. What I did not do
No code, no tests. The `[V]` items need the original papers (or Barton et al. 2023 open text) before any
equation reaches `docstring` + test with a worked example (CLAUDE.md rule on sources and pages).
