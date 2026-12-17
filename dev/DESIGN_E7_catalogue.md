# E7 bolt catalogue: sources, prices, gaps (session s10, 2026-12-17)

File: `data/bolt_catalogue.csv`, 28 rows, 5 with a price. Columns are the SPEC ones
(`type, maker, diameter_mm, yield_kN, ultimate_kN, unit_price_per_m, currency, source_url, date`)
plus one extra, `notes` (needed: load-sheet date, price derivation, FX rate, caveats per row).
`date` = date of the sheet or price list (or the day a web listing was read). `unit_price_per_m` is always EUR.
Empty cell = not found. Nothing was invented. Yield/ultimate are nominal manufacturer values, not design values
(apply the user's safety factor in E7).

## Sources used

| Source | What | Date | Rows |
|---|---|---|---|
| Minova "Self Drilling Systems" brochure, p.11 (minovaglobal.com, BRO-100326/EN-EMEA) | R32L/N/S, R38N, R51L/N: Fp0.2 and Fm | 2026-03 (read from doc code) | 6 |
| DSI Hollow Bar System brochure p.24 (hosted by Sandvik, status 2021-10) | R32-280/360/400, R38-420/500/550, R51-660 | 2021-10 | 7 |
| Sandvik/DSI TDS "Self-Drilling Hollow Bar System R51" | R51-550, R51-800 (yield 630; the 2021 brochure says 640) | 2026-06-15 | 2 |
| Sandvik/DSI TDS "Ductile Hollow Bar Bolt R32" | only a tested tensile capacity 300 kN, no yield | 2026-05-11 | 1 |
| DSI Surrey "Dywidag Threadbars technical data" (CanadaBuys attachment) | 500/550 bars O25-40 and 830/1035 O32 (Py = fy x As) | 2014-08-15 | 5 |
| Minova Cable Bolt TDS (APAC) | 15.2 mm plain strand, 21.8 mm Superstrand | 2026-01-28 | 2 |
| Arthur Weber AG (CH) rebar price list | base price CHF 1155/t from 2026-07-01, excl. VAT/LSVA | 2026-07-01 | 3 (price) |
| IndiaMART seller Sigricare (Ghaziabad) listings | R32 INR 295/m, R38 INR 285/m | read 2026-12-17 | 2 (price) |

Cross-checks: ArcelorMittal threaded bar catalogue (1903) gives the same 500/550 loads as the DSI Surrey sheet
(246/270, 308/339, 402/442, 628/691 kN); minroc.de lists the same R32/R38/R51 loads as the DSI brochure.
Cached copies: `%LOCALAPPDATA%\claude-dsepy-chain\src-cache\s10\`.

## How prices were found (and how far to trust them)

Almost no maker publishes prices. Only two kinds of public price turned up:
1. **Rebar from a steel merchant list** (Arthur Weber AG, Switzerland): CHF 1155 per tonne base price (plain
   straight bars). Price per metre = 1.155 CHF/kg x kg/m (3.85 / 6.31 / 9.87 from the DSI sheet; the merchant
   list only gives O26/30/40) = CHF 4.45 / 7.29 / 11.40 per m. Converted to EUR 4.77 / 7.81 / 12.22.
   This is a DERIVED lower bound: no cutting, bending, delivery, VAT, LSVA, and it is rebar, not a threadbar.
2. **Indian trade listings (IndiaMART)** for self-drilling anchors R32/R38, INR 280-295 per metre: ex-works
   style, grade/length/VAT unstated, and the R38 listing's title and size field disagree. Indicative only.
   No loads on these listings, so load cells are empty.
Not used: an Alibaba/Made-in-China listing "$20.00, MOQ 2000 m" (unit and currency not stated explicitly, an
Alibaba search snippet said USD 20 at 10-999 m and 5 at >=1000 m: tiers unreliable). Rows for the makers' own
bars (Minova, DSI) have no price: only quotes exist.

No inflation adjustment anywhere (all prices are 2026 anyway).

## Currency rates used

ECB euro foreign exchange reference rates, daily XML https://www.ecb.europa.eu/stats/eurofxref/eurofxref-daily.xml,
reference date **2026-12-16**: EUR/CHF 0.9326 (1 EUR = 0.9326 CHF), EUR/INR 98.5785, EUR/USD 1.0704 (not used).
Rate and date are also written in each priced row's `notes`.

## Gaps

- No price for Titan/Ischebeck, Mai, Sireg, Alwag, GEWI-branded bars, Swellex, split sets, cable bolts, Ischebeck
  data: ischebeck.de redirects its product page and the sheets were not found; the DIBt approvals
  (Z-34.14-209 Titan, Z-34.14-255 DYWI Drill, Z-1.1-59 B500B-GEWI) were not opened (could hold official values).
- Swellex and Split Set: the Epiroc page returned HTTP 403 and only second-hand/older (Scribd) values were seen
  (Pm24 240 kN consistent; Pm12/Mn12 110 vs 120 kN conflicting), so these are NOT in the file. Friction bolts are
  also ungrouted and rarely used as design bolts for rock-slope blocks.
- No B500B-GEWI sheet from Dywidag itself; the 500/550 rows come from the DSI Surrey sheet (2014).
- No tender / bill of quantities with EUR unit rates was reachable (UK tender attachments returned 403;
  German/Swiss searches found only data sheets). BKI / StLB-Bau / CRB price databases are paid.
- Cable bolts: no price at all.
- Grout and bond strength are not in the file (E7 uses the user's bond table).

## Later "scrape the web" helper: what is possible

Principle: never scrape silently; read robots.txt, send a plain User-Agent, one request per page, cache, write
`source_url` + `date` per row, keep only fields the page states, leave price empty if unsure.

| Site | Use | Scrapeable? |
|---|---|---|
| ecb.europa.eu eurofxref XML | FX rate | Yes, official, free to use with source |
| minovaglobal.com, mining.sandvik, ischebeck.de PDFs | loads | PDFs are public; Minova robots.txt only disallows wp-admin; Sandvik robots.txt disallows a few unrelated paths. Table layout varies per sheet and `pdftotext -layout` columns slip (seen in this session), so each sheet needs a parser plus a human check |
| arthurweber.ch, briner price PDFs | rebar CHF/t | Public PDFs; briner PDF would not download via curl (HTML returned). Monthly update (price date in file name) |
| IndiaMART | INR/m listings | robots.txt disallows many paths (`/pd/`, `/my/`, search); listing pages are tolerated but terms are restrictive: manual or API-less, low volume only. Not recommended |
| Alibaba, Made-in-China | USD prices | Terms of use forbid automated collection; anti-bot; unit ambiguity. Do not scrape |
| contractsfinder / find-tender | BoQ rates | Official open data API exists but attachment downloads gave 403 here |
| Epiroc, Hilti-type shops | loads/prices | Return 403 to non-browser clients: do not circumvent |

Design: helper takes a small JSON list of (url, parser name); each parser returns rows; it merges into the user's
CSV without overwriting user-edited cells; prints a diff. Prices stay a user task or a quote request: the helper
should also be able to write a quote-request e-mail text per maker. (I did not check terms of use of every site in
full; only robots.txt for ECB, Minova, Sandvik, IndiaMART.)
