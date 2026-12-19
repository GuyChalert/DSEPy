# 1l-J3 JRC + waviness angle i (s90 design note; built s90d, deviations in SPEC §5 U213)

User answers: U201 (2026-12-19: no facet JRC blank; split the long-wave shape off as waviness i), s90 (SPEC §5
's90b'). Research: dev/research_s82/J3_waviness.md (sources tagged read / secondary / unverified; texts cached in
%LOCALAPPDATA%\claude-dsepy-chain\src-cache\s90\).

## 1. Sources read
- **ISRM 1978** "Suggested methods for the quantitative description of discontinuities in rock masses", IJRMMS 15,
  319-368 (user's copy of the ISRM blue book 1974-2006, Drive, cached `isrm_blue_book.pdf` / `isrm_all.txt`):
  - p. 338-339 (book p. 25): roughness = waviness (large-scale undulations, too large to be sheared off, cause
    dilation) + unevenness (small-scale, damaged in shear); "waviness can be characterised by the angle (i)" (Fig. 14).
  - p. 340 (book p. 26-27): i recorded with a straight edge and clinometer when the profile is too short to sample
    the waviness; features may be recorded at scale intervals < 1 cm, 1-10 cm, 10-100 cm, > 1 m.
  - p. 345 (book p. 31): tau = sigma_n' tan(phi + i), i = waviness (if present); Fig. 17 profiles 1-10 m long.
  - p. 345-346 (book p. 31-32): "it may not be realistic to add the large scale waviness angle (i) to this estimate
    of phi_peak" (JRC log10(JCS/sigma_n) + phi_r); i is "a realistic addition" to phi_residual (large displacements).
- **Hoek PRE** "Shear strength of discontinuities" p. 6 eqs. 8-9: JRC_n, JCS_n at the in-situ block size L_n
  (Barton & Bandis 1982); p. 8 Fig. 6: straight-edge chart 0.1-10 m (as facet_export.jrc_barton_amplitude).
- Not read (paywalled): Barton & Bandis 1990 (Loen, pp. 603-610), Barton & Choubey 1977, Bandis 1993. The user will
  provide them if not in Drive (queue task 'PDFs for J3').

## 2. Method (answers s90b)
Per down-dip profile of a touching patch (facet_export._roughness, s86 strips):
1. **Detrend window W** (user: 'set spacing, else 1 m'): W = in-situ block size L_n (Hoek p. 6). Own choice to
   confirm (**U212**): L_n = the smallest mean normal spacing of the OTHER sets from DSEPy's spacing step (the cross
   joints that bound a block along the facet); no spacing result -> W = 1.0 m (field practice: Piteau 0.9 m straight
   edge, Hack 1 m; research report §1, secondary). W capped at the profile length.
2. **Long wave** = moving least-squares line over a window W along the profile (local linear fit, centred), evaluated
   at every point; residual = filtered heights - long wave.
3. **JRC** = jrc_barton_amplitude(straight_edge_amplitude(residual over each W-long piece), W), median over the
   pieces and profiles, capped at JRC_MAX 20 (U201), never blank. No extra JRC_n scale correction (the chart already
   gives JRC at the measured length; research report caution 1).
4. **Waviness i** (user: 'uphill only, no cap'): on the long-wave curve, i = arctan(2a / W) for each W-long piece
   whose long wave rises against sliding (heights growing down-dip into the slope: the face the block must climb,
   Patton), a = straight-edge amplitude of the long wave on that piece (Barton & Choubey 1977 via research report,
   secondary). Profile i = median over its rising pieces (0 when none); facet i = median over profiles
   (U201: 'facet-level i = median over profiles'). Column `waviness_i_deg` + `waviness_base_m` (= W).
5. **Strength** (user s90b, after ISRM 1978 p. 345-346): phi = max(phi_r + JRC log10(JCS/sigma_n), phi_r + i)
   wherever Barton-Bandis is used (limit_equilibrium._strength / barton_bandis_phi gets this rule for the `i` key;
   today it adds i). The report says which term governs.
6. Drop n_patches_jrc_blank / JRC_BLANK_MAX (no blank). Keep jrc_min_detectable; the report says values under it are
   upper-bound estimates (U201).

## 3. Tests (worked examples)
- Profile = sine of wavelength 4 m, amplitude 0.2 m + sine of wavelength 0.1 m, amplitude 1 mm, W = 1 m: residual
  amplitude ~ the short wave (JRC from a = 2 mm, L = 1 m within 10 %), long-wave i ~ arctan(2 a_W / W) on rising
  pieces only (hand value), falling pieces ignored.
- Flat profile: JRC 0, i 0. JRC > 20 residual capped at 20.
- barton_bandis_phi with i: max rule (both branches) to 1e-12.
- Perozzo proxy (scratch_s86/cmp.py): JRC and i distribution before / after; walk_e1_facet_export.

## 4. Slice
One slice: facet_export (_roughness, columns), limit_equilibrium (i rule), Export Facets spacing hook (read the
spacing step's per-set result if run), locales only if a GUI string changes, docs + FINDINGS.
