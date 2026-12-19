# J3 - Waviness versus roughness for profile JRC (research, s90)

Date 2026-12-19. No code changed. Cached texts: `%LOCALAPPDATA%\claude-dsepy-chain\src-cache\s90\` (index in `notes.txt`).

Tags: **[read]** = I read it in the cited source myself. **[secondary]** = I read it in a later source that quotes or paraphrases the original. **[unverified]** = from memory or a search snippet only, not checked in any text.

Not obtained (paywalled or blocked): ISRM 1978, Barton & Bandis 1982 and 1990, Barton 1982 (ONWI-308: OSTI has no full text), Barton & Choubey 1977, Bandis 1993, Fecker & Rengers 1971, Hack et al. 2003, Barton 2013 JRMGE (HTTP 403). Everything attributed to them below is [secondary] or [unverified].

## Q1. What length separates roughness from waviness?

**No published fixed cut-off length exists.** Every source treats the boundary as depending on scale.

- **ISRM 1978** (Int. J. Rock Mech. Min. Sci. 15:319-368). I only saw it quoted. Roughness = large-scale **waviness** (first order) + small-scale **unevenness** (second order). The three methods are linear profiling, compass and disc-clinometer, and photogrammetry.
  - Quoted by GCO 1988, *Geoguide 3: Guide to rock and soil descriptions*, Hong Kong, sec. 2.4.3(5), PDF p.27, Fig. 3 **[read in Geoguide; ISRM content secondary]**: waviness = undulations "over distances of typically **tens of metres**". Unevenness = asperities "over distances of typically **one centimetre to a few metres**". The disc-clinometer method measures "dip direction and dip angles on a series of circular plates of different diameter". Waviness is described by wavelength and amplitude.
  - The plate diameters (I recall 5, 10, 20 and 40 cm, from Fecker & Rengers 1971) are **[unverified]**.
- **Bandis 1993** (Comprehensive Rock Engineering vol. 1), paraphrased in a Univ. of Pretoria PhD thesis, 2003, ch. 2, pp. 2.12-2.14 **[secondary]**:
  - Roughness classes are defined relative to joint length, as base length / joint length: **< 0.5 %** = small-scale, **0.5-2 %** = intermediate, **> 2 %** = large-scale (waviness).
  - "No established method is available for recognizing the correct sampling steps for i determinations."
  - Barton & Bandis found that the scale effect on roughness "would probably be limited to the joint lengths corresponding to the average block size as specified by the spacing of the cross-joints ... the average cross-joint spacing may in some cases be an optimum".
- **Barton & Bandis 1982**, as cited by Hoek, *Practical Rock Engineering* (PRE), ch. "Shear strength of discontinuities", p.6 **[read in Hoek]**: JRC_n and L_n "refer to in situ block sizes". A search snippet of a Barton text says L_n is "the mean cross-joint spacing of each set" **[secondary, snippet only]**.
- **Hoek PRE**, p.6 **[read]**: in the field "the JRC value must be estimated for the full scale surface". Fig. 6 (Barton 1982 straight-edge chart, p.8) covers profile lengths **0.1 to 10 m** **[read]**. Hoek gives no rule for separating out waviness.
- **Palmstrom 2001**, *Measurements and characterization of rock mass jointing* (In-situ characterization of rocks, ch. 2), sec. 5.1.1, pp.28-29 **[read]**:
  - Waviness u = a_max / L is measured with a straight edge "of the same size as the joint" if possible, otherwise with Piteau's (1970) standard **0.9 m** edge.
  - Smoothness (unevenness) asperities have wavelengths "measured in tenth of millimetres".
  - Table 8 classes: u > 3 % interlocking, 0.3-3 % stepped, < 0.3 % small undulation.
- **Hack et al. 2002** (SSPC), as reproduced in the Pretoria thesis Fig. 2.11, p.2.16 **[secondary]**: large-scale roughness is judged on profiles of about **1 m**.
- **Garcia-Luna, Senent & Jimenez 2020**, Bol. Geol. Min. 131(3):445-458, p.448 **[read]**: "no fixed threshold; case by case". They used a threshold of **profile length / 50**. They attribute to Palmstrom (2001) a range of **0.05-0.50 m** for profiles up to 10 m (1/200 to 1/20 of the length). I did **not** find that range in Palmstrom 2001 ch. 2, so it is **[secondary, not confirmed]**.

**Answer:** the best-supported rule is **detrend over the natural block size L_n = cross-joint spacing** (Barton & Bandis, Bandis 1993; [secondary]). A fixed length of about 1 m is the usual field practice (Piteau 0.9 m edge, Hack 1 m), but it is a convention, not a derived rule.

## Q2. How is the waviness angle i measured?

- **Patton 1966**, via Hoek PRE eq. 4, p.4-5 **[read in Hoek]**: tau = sigma_n tan(phi_b + i), where i = the inclination of the saw-tooth face.
- **Barton & Choubey 1977**, via the Pretoria thesis p.2.13 **[secondary]**: **i = arctan(2a / L)**, with a = asperity amplitude and L = base length of the irregularity. This is the face slope of a symmetric triangular undulation (height a over half-base L/2).
  - For a sinusoid y = A sin(2 pi x / lambda), the maximum slope is arctan(2 pi A / lambda). This is my own algebra, not from a source.
- **Fecker & Rengers 1971 / ISRM 1978 disc-clinometer**, via Bandis 1993 Fig. 2.10 in the Pretoria thesis **[secondary]**: measure the plane dip with plates of growing base D. i(D) = the angle between the plate plane and the mean plane. **i falls as D grows** (the "Rengers envelope"), so i is only defined together with its base length.
- **Hack 2002**, Pretoria Fig. 2.11 **[secondary]**, approximate values: wavy i = 14-20 deg, slightly wavy 9-14 deg, curved 4-8 deg.
- **Pretoria thesis / Bandis** p.2.14 **[secondary]**: "a safe assumption may be that large-scale waviness will provide the component i".
- The phi = phi_r + JRC log10(JCS/sigma_n) + i form with an added waviness i is attributed to Barton & Bandis 1990 (Rock Joints, Loen, pp.603-610). **[unverified]**: I never saw it in a text.

**Recommendation:** measure i in the down-dip (sliding) direction, on the removed long-wave curve w(x), at base L_n:
- i = arctan(max over windows of length L_n of the rise of w against sliding / (L_n / 2)). This is the 2a/L form.
- Equivalently: the steepest up-dip slope of w averaged over L_n, relative to the mean plane.
- Use only faces that oppose sliding (Patton). Report i together with its base length.

## Q3. Barton-Bandis scale corrections

Hoek PRE, ch. "Shear strength of discontinuities", p.6, eqs. 8-9. I read these on the rendered page image **[read in Hoek; original B&B 1982 not read]**:

- JRC_n = JRC_0 (L_n / L_0)^(-0.02 JRC_0)   (8)
- JCS_n = JCS_0 (L_n / L_0)^(-0.03 JRC_0)   (9)
- L_0 = 100 mm laboratory sample; L_n = in situ block size.
- Source: Barton & Bandis 1982, "Effects of block size on the shear behaviour of jointed rock", 23rd US Symp. Rock Mech., Berkeley, pp.739-760 (reference list in Hoek **[read]**).

Does any source say JRC should be computed at L_n?
- Hoek says JRC_n "refer[s] to in situ block sizes" **[read]**.
- Bandis / Barton & Bandis say the scale effect stops at the cross-joint spacing **[secondary]**.

So JRC belongs at L_n. Barton's Fig. 6 chart gives JRC at the measured length L directly (k(L) already includes the scale). **Do not apply eq. 8 again** to a JRC that was measured at L_n by a/L: that would count the scale effect twice.

## Q4. Point-cloud papers that filter a profile into waviness and roughness

None gives a general cut-off for rock joints. Each picks one per data set:

| Source | Method | Cut-off | Tag |
|---|---|---|---|
| Marsch & Fernandez-Steeger 2021, RMRE 54:1897-1917, p.1904 | linear least-squares detrend + 1 mm resampling (Z2, 100 mm profiles); without detrending JRC > 20 appears | linear trend only | [read] |
| Stigsson & Mas Ivars 2019, RMRE 52:1041-1054, p.1046 | de-trending of each evaluated trace; it biases h(L) low on short traces | linear | [read] |
| Garcia-Luna et al. 2020, BGM 131(3), p.448 | FFT, low frequencies = waviness | lambda_c = L / 50 | [read] |
| Li, Yang & Sun 2022, Sci. Rep. 12:1013, pp.2-3 | coarse re-sampling ("sampling interval selection"), chosen visually; 1 m x 1 m granite joints | **10 mm** for all three samples | [read] |
| Huang, Liu & Weng 2023, Geomech. Geophys. Geo-energ. Geo-resour., doi 10.1007/s40948-023-00552-0 | wavelet decomposition; cut-off level m_c chosen by a convergence criterion, 1 m joints | a level, not a length | [read] |
| ISO 16610-21 Gaussian filter (50 % transmission at lambda_c) | metrology standard; I found no rock-joint paper that applies it with a stated lambda_c | - | [unverified] |
| Fardin, Tatone & Grasselli, Kulatilake | stationarity-threshold and scale studies; I did not find a stated waviness cut-off in what I could reach | - | [unverified] |

## Recommendation for DSEPy

1. **Detrend window W = L_n** (cross-joint spacing of the other sets, which DSEPy already estimates from spacing). Fallback when spacing is unknown: **W = 1 m**. Always cap W at the profile length.
   - Remove the long wave with a moving least-squares line, or a Gaussian low-pass at lambda_c = W.
   - Compute JRC on the residual with Barton's a/L at L = W (k from the chart at W), capped at 20.
   - Do not apply the eq. 8 scale correction again.
2. **i** from the removed curve, in the sliding direction, at base W: i = arctan(2a_w / W), with a_w = the largest rise opposing sliding. Report i with its W.
3. Log both W and i per facet. A profile shorter than about 2 W has no measurable waviness: set i = 0.
4. Rule out or cap large i: Bandis warns that at higher stress the steep undulations shear off. Hack's "wavy" class reaches only about 20 deg. A cap of i <= 20 deg is a judgement call, not a sourced rule.

Confidence:
- Detrend at L_n: **medium**. The principle is sourced (secondary); no paper defines it as a filter.
- 1 m fallback: **low-medium** (field convention).
- i = arctan(2a/L): **high** for the geometry; **medium** for the attribution to Barton & Choubey 1977 (secondary).
- Adding i to phi_r + JRC log10(JCS/sigma_n): **medium-low** (attributed to Barton & Bandis 1990, unverified).
