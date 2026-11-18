# Reproducing data in "Comparative analysis of the efficacy of single-port versus traditional multi-port laparoscopic surgery for ovarian cysts : a retrospective cohort study" with a random number generator

**Summary**

- All 20 data columns of Supplemental Information 1 (260 patients, **5,200 cells**) are reproduced by R's default generator seeded with `set.seed(123)`: 5,200 of 5,200 in both `replay.py` (NumPy) and `replay.R`.
- Recipe: every column is a block of the same seeded stream, one block per group of 130 patients: `mean + sd * rnorm` or `runif` draws rounded to the printed precision, and `sample()` for age and the categorical columns. Three columns skip negative draws; the tumour diameter is held between 5 and 10 cm.
- The paper presents the sheet as "Raw clinical data" of a retrospective cohort and does not say the values were simulated.
- Columns that share stream positions are perfectly correlated across patients (BMI and IL6: r = 1.0000).
- The program that placed the blocks at these positions is not known.

## Paper

Qiong Xia, Qinghua Zhang. "Comparative analysis of the efficacy of single-port versus traditional multi-port laparoscopic surgery for ovarian cysts : a retrospective cohort study." *PeerJ* 2026; 14: e20915.
[doi:10.7717/peerj.20915](https://doi.org/10.7717/peerj.20915) · [Europe PMC](https://europepmc.org/article/PMC/PMC13007633).

## Table or Dataset

The values are Supplemental Information 1, `peerj-14-20915-s001.xlsx`, sheet `Sheet1` (rows 2-131 "Single-port", rows 132-261 "Multi-port"), captioned "Raw clinical data comparing single-hole and multi-hole groups". The Data Availability statement says: "The raw measurements are available in the Supplementary Files." The Methods describe a clinical cohort: "This retrospective cohort study included 260 patients with ovarian cysts who were treated at our hospital between January 2022 and September 2025." The sheet is transcribed in `PeerJ-2026-PMC13007633-10.7717--peerj.20915-single-port-laparoscopy-ovarian-cysts.csv` (`transcribe.py`).

## Finding

```r
set.seed(123)
Age      <- sample(18:55, 260, replace = TRUE)               # uses uniforms 0-427
OpTime   <- round(runif(260, 85, 115), 1)                    # uniforms 428-687, both groups together
PreAMH   <- round(runif(260, 2.5, 5), 2)                     # uniforms 688-947
Post1AMH <- round(runif(260, 2.5, 5), 2)                     # uniforms 948-1207
# each remaining column: the same stream, read from a fixed position, one block per group
CRP_single <- round(rnorm(130, 22, 5), 2)                    # normals 0-129 (multi-port: rnorm(130, 28, 6), normals 130-259)
bleeding   <- round(x[x >= 0][1:130])                        # x = 30.3 + 14.97 * z from normal 1177; negative draws skipped
Pathology_single <- sample(1:4, 130, TRUE, prob = c(.27, .24, .27, .22))   # uniforms 1574-1703
```

- **Ranges and distributions.** Operation time is uniform on 85-115 min, both AMH columns on 2.5-5, age on the integers 18-55. Other measurements are normal with a mean and SD per group (CRP 22 ± 5 and 28 ± 6). Pathology type, shoulder pain and satisfaction use fixed category probabilities.
- **Stream positions.** All blocks are slices of the one stream `set.seed(123)` produces. Many follow each other exactly: bleeding, VAS, exhaust, ambulation, hospital stay, costs and shoulder pain run back to back from uniform 2354 to 5761, and three-month AMH leads into satisfaction at uniform 9134. The first slices overlap: tumour diameter and CRP both start at normal 0, BMI and IL6 both at normal 260.
- **Rules.** Draws below 0 are skipped in bleeding, procalcitonin and three-month AMH (71 draws). Tumour diameter is held at 5 (3 draws) and 10 (14 draws).
- **Derived column.** Total satisfaction is 1 when satisfaction is 2 or 3 (260 of 260 rows).
- **No disclosure.** The paper does not say the values were simulated; its only mentions of randomness concern the design ("First, selection bias could be introduced by the non-randomized design.").

`python replay.py` ends with:
`5200 of 5200 published cells reproduced exactly (20 columns x 260 rows; numeric cells equal round(generated, printed decimals), categorical cells equal the generated category).`
`Rscript replay.R` ends `5200 of 5200 published cells reproduced exactly in R (20 columns x 260 rows).`

**Where each block starts** (`z` = index into `rnorm()`, `u` = index into `runif()`, 0-based; value = a+b·z, printed to the decimals shown; `*` = negative draws skipped; p = category probabilities in code order):

| column (decimals) | single-port | multi-port |
|---|---|---|
| Tumor diameter (1) | z0-259 (both): 7.5+1.5z, held in [5,10] | |
| CRP (2) | z0: 22+5z | z130: 28+6z |
| BMI (1) | z260: 28.76+3.71z | z390: 29.46+3.86z |
| IL6 (2) | z260: 26+5z | z390: 31+6z |
| Intraoperative bleeding (0)* | z1177: 30.3+14.97z | z1311: 27.32+17.01z |
| VAS at 24 h (0) | z1451: 2.28+0.96z | z1581: 3.66+1.05z |
| Time to first exhaust (0) | z1711: 15.094+2.984z | z1841: 20.715+3.646z |
| Time to first ambulation (0) | z1971: 13.839+2.606z | z2101: 21.22+3.51z |
| Hospital stay (1) | z2231: 4.06+0.67z | z2361: 5.33+1.44z |
| Total inpatient costs (0) | z2491: 16807.6+3667.26z | z2621: 19544.23+4616.71z |
| Procalcitonin (2)* | z3458: 0.06+0.04z | z3600: 0.17+0.22z |
| Three months AMH (2)* | z4301: 3.09+1.4z | z4433: 3.07+1.51z |
| Age (0) | u0-427 (both): `sample(18:55)` | |
| Operation time (1), preoperative AMH (2), 1-month AMH (2) | u428, u688, u948 (both): 85+30u, 2.5+2.5u, 2.5+2.5u | |
| Pathology type | u1574: p(.27,.24,.27,.22) | u1704: p(.28,.27,.24,.21) |
| Shoulder pain (0/1) | u5502: p(.22,.78) | u5632: p(.64,.36) |
| Satisfaction (1/2/3) | u9134: p(.07,.30,.63) | u9264: p(.33,.49,.18) |

The `a`, `b` and probabilities are the roundest values that reproduce every cell; the cells fix them only to a range, so they need not be the numbers in the original code.

## Published vs generated values

Seven of the 20 columns, from `compare.csv` (which has every cell and the exact generator output).

<table>
<tr><th rowspan="2">sheet row</th><th rowspan="2">Group</th><th colspan="2">Age</th><th colspan="2">BMI</th><th colspan="2">Tumor diameter (cm)</th><th colspan="2">Intraoperative bleeding(ml)</th><th colspan="2">CRP</th><th colspan="2">Procalcitonin</th><th colspan="2">Total inpatient costs (yuan)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>2</td><td>Single-port</td><td align="right">48</td><td align="right">48</td><td align="right">26.8</td><td align="right">26.8</td><td align="right">6.7</td><td align="right">6.7</td><td align="right">30</td><td align="right">30</td><td align="right">19.20</td><td align="right">19.20</td><td align="right">0.06</td><td align="right">0.06</td><td align="right">17228</td><td align="right">17228</td></tr>
<tr><td>3</td><td>Single-port</td><td align="right">32</td><td align="right">32</td><td align="right">26.9</td><td align="right">26.9</td><td align="right">7.2</td><td align="right">7.2</td><td align="right">4</td><td align="right">4</td><td align="right">20.85</td><td align="right">20.85</td><td align="right">0.08</td><td align="right">0.08</td><td align="right">14629</td><td align="right">14629</td></tr>
<tr><td>4</td><td>Single-port</td><td align="right">31</td><td align="right">31</td><td align="right">28.9</td><td align="right">28.9</td><td align="right">9.8</td><td align="right">9.8</td><td align="right">19</td><td align="right">19</td><td align="right">29.79</td><td align="right">29.79</td><td align="right">0.08</td><td align="right">0.08</td><td align="right">20761</td><td align="right">20761</td></tr>
<tr><td colspan="16" align="center">…</td></tr>
<tr><td>131</td><td>Single-port</td><td align="right">28</td><td align="right">28</td><td align="right">30.0</td><td align="right">30.0</td><td align="right">7.4</td><td align="right">7.4</td><td align="right">50</td><td align="right">50</td><td align="right">21.64</td><td align="right">21.64</td><td align="right">0.08</td><td align="right">0.08</td><td align="right">21048</td><td align="right">21048</td></tr>
<tr><td>132</td><td>Multi-port</td><td align="right">37</td><td align="right">37</td><td align="right">27.0</td><td align="right">27.0</td><td align="right">9.7</td><td align="right">9.7</td><td align="right">19</td><td align="right">19</td><td align="right">36.67</td><td align="right">36.67</td><td align="right">0.12</td><td align="right">0.12</td><td align="right">21141</td><td align="right">21141</td></tr>
<tr><td colspan="16" align="center">…</td></tr>
<tr><td>261</td><td>Multi-port</td><td align="right">51</td><td align="right">51</td><td align="right">28.7</td><td align="right">28.7</td><td align="right">5.2</td><td align="right">5.2</td><td align="right">59</td><td align="right">59</td><td align="right">18.80</td><td align="right">18.80</td><td align="right">0.24</td><td align="right">0.24</td><td align="right">14388</td><td align="right">14388</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **The paper's statistics come from these cells.** All 16 mean ± SD pairs in Tables 1, 2, 4 and 5 recomputed from the sheet equal the printed values (VAS 3.715 ± 1.295 and 2.362 ± 0.863; printed 3.72 ± 1.30 and 2.36 ± 0.86). The counts in Tables 1, 6 and 3 (shoulder pain), the Table 8 mean differences and the Table 9 odds ratios (8.03, 16.8) match too. The Table 8 cost interval differs slightly from a pooled-variance one (printed -2905.20 to -907.17; recomputed -2909.89 to -902.48).
2. **Matching changed nothing.** Table 7 gives identical values "before" and "after matching" (130 and 130 patients), equal to the means and SDs of all 260 rows (age: 36.93 (10.78) and 37.63 (10.12)).
3. **Shared stream positions mean shared draws.** BMI and IL6 are the same 260 standard normals scaled differently: r = 1.0000 in both groups. Tumour diameter and CRP: r = 0.995 and 0.988 (below 1 because of the clipping). Unrelated column pairs give r = 0.03 to 0.11.
4. **Skipped draws.** Bleeding skips 4 (single-port) and 10 (multi-port) negative draws, procalcitonin 12 and 39, three-month AMH 2 and 4. Without skipping, only 14, 8, 12, 9, 30 and 17 of 130 cells match. The tumour diameter has 21 cells at exactly 5.0 or 10.0 and none outside.
5. **Software.** The Methods name only SPSS; Table 7's label "Tumor.diameter..cm." follows R's naming.

## Not explained

- **The original program.** The blocks sit at fixed stream positions, not in column order, and the first slices overlap. One uninterrupted seeded run does not reuse draws for two columns, so reseeding or more than one session is implied. Four stretches (uniforms 1208-1573, 1834-2353, 5762-6915, 7538-8601; 3,104 of 9,394) belong to no column of the sheet: they could be columns not in the supplement, discarded draws or other code.
- **Exact parameters** are fixed only within the ranges in `checks.py` sections 4-5 (integer columns loosest).
- **Supplemental Information 2** (four complication columns) is not reproduced. Its counts match Table 3, but the few events per column cannot be tested against the stream (`checks.py` section 8).

## Open checks

- No earlier version (thesis, preprint, conference paper) by the authors was searched for or compared.
- The figures were not compared.
- The Table 8 cost interval and the Table 7 standardized mean differences were not reproduced exactly (`checks.py` sections 7, 10).

## Technical notes

- R's `rnorm` builds normal *k* from uniforms 2*k* and 2*k*+1; every normal block starts at an even uniform.
- `sample(18:55, 260, TRUE)` uses rejection sampling, consuming 428 uniforms; Operation time starts there.
- `sample(x, n, TRUE, prob)` takes one uniform per value and compares it with the running totals of the probabilities sorted in descending order (ties as R's `revsort` leaves them). Other vectors give the same cells: multi-port pathology (.29, .26, .24, .21); shoulder pain (.23, .77) and (.65, .35).

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- The repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | peerj-14-20915-s001.xlsx [Sheet1], column 'Operation time(min)' | — (R's generator) | R: `set.seed(123)`, then `runif(688, 85, 115.0)` | 428–687 | 260 of 260 |
| F1B2 | peerj-14-20915-s001.xlsx [Sheet1], column 'PreoperativeAMH' | — (R's generator) | R: `set.seed(123)`, then `runif(948, 2.5, 5.0)` | 688–947 | 260 of 260 |
| F1B3 | peerj-14-20915-s001.xlsx [Sheet1], column 'Postoperative 1 monthAMH' | — (R's generator) | R: `set.seed(123)`, then `runif(1208, 2.5, 5.0)` | 948–1207 | 260 of 260 |
| F1B4 | peerj-14-20915-s001.xlsx [Sheet1], column 'Tumor diameter (cm)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(260, 7.5, 1.5)` | 0–259 | 244 of 244 |
| F1B5 | peerj-14-20915-s001.xlsx [Sheet1], column 'BMI' | — (R's generator) | R: `set.seed(123)`, then `rnorm(390, 28.76, 3.71)` | 260–389 | 130 of 130 |
| F1B6 | peerj-14-20915-s001.xlsx [Sheet1], column 'BMI' | — (R's generator) | R: `set.seed(123)`, then `rnorm(520, 29.46, 3.86)` | 390–519 | 130 of 130 |
| F1B7 | peerj-14-20915-s001.xlsx [Sheet1], column 'VAS score at 24 h after surgery' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1581, 2.28, 0.96)` | 1451–1580 | 130 of 130 |
| F1B8 | peerj-14-20915-s001.xlsx [Sheet1], column 'VAS score at 24 h after surgery' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1711, 3.66, 1.05)` | 1581–1710 | 130 of 130 |
| F1B9 | peerj-14-20915-s001.xlsx [Sheet1], column 'Time to the first exhaust after surgery(h)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1841, 15.094, 2.984)` | 1711–1840 | 130 of 130 |
| F1B10 | peerj-14-20915-s001.xlsx [Sheet1], column 'Time to the first exhaust after surgery(h)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1971, 20.715, 3.646)` | 1841–1970 | 130 of 130 |
| F1B11 | peerj-14-20915-s001.xlsx [Sheet1], column 'Time to the first ambulation after surgery(h)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(2101, 13.839, 2.606)` | 1971–2100 | 130 of 130 |
| F1B12 | peerj-14-20915-s001.xlsx [Sheet1], column 'Time to the first ambulation after surgery(h)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(2231, 21.22, 3.51)` | 2101–2230 | 130 of 130 |
| F1B13 | peerj-14-20915-s001.xlsx [Sheet1], column 'Postoperative hospital stay(day)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(2361, 4.06, 0.67)` | 2231–2360 | 130 of 130 |
| F1B14 | peerj-14-20915-s001.xlsx [Sheet1], column 'Postoperative hospital stay(day)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(2491, 5.33, 1.44)` | 2361–2490 | 130 of 130 |
| F1B15 | peerj-14-20915-s001.xlsx [Sheet1], column 'CRP' | — (R's generator) | R: `set.seed(123)`, then `rnorm(130, 22, 5)` | 0–129 | 130 of 130 |
| F1B16 | peerj-14-20915-s001.xlsx [Sheet1], column 'CRP' | — (R's generator) | R: `set.seed(123)`, then `rnorm(260, 28, 6)` | 130–259 | 130 of 130 |
| F1B17 | peerj-14-20915-s001.xlsx [Sheet1], column 'IL6' | — (R's generator) | R: `set.seed(123)`, then `rnorm(390, 26, 5)` | 260–389 | 130 of 130 |
| F1B18 | peerj-14-20915-s001.xlsx [Sheet1], column 'IL6' | — (R's generator) | R: `set.seed(123)`, then `rnorm(520, 31, 6)` | 390–519 | 130 of 130 |
| F1B19 | peerj-14-20915-s001.xlsx [Sheet1], column 'Total inpatient costs (yuan)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(2621, 16807.6, 3667.26)` | 2491–2620 | 130 of 130 |
| F1B20 | peerj-14-20915-s001.xlsx [Sheet1], column 'Total inpatient costs (yuan)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(2751, 19544.23, 4616.71)` | 2621–2750 | 130 of 130 |
| F1B21 | peerj-14-20915-s001.xlsx [Sheet1], column 'Three months after surgeryAMH' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4395, 3.09, 1.4)` | 4332–4394 | 63 of 63 |
| F1B22 | peerj-14-20915-s001.xlsx [Sheet1], column 'Intraoperative bleeding(ml)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1283, 30.3, 15)` | 1223–1282 | 60 of 60 |
| F1B23 | peerj-14-20915-s001.xlsx [Sheet1], column 'Three months after surgeryAMH' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4567, 3.07, 1.51)` | 4510–4566 | 57 of 57 |
| F1B24 | peerj-14-20915-s001.xlsx [Sheet1], column 'Intraoperative bleeding(ml)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1385, 27.28, 17.05)` | 1336–1384 | 49 of 49 |
| F1B25 | peerj-14-20915-s001.xlsx [Sheet1], column 'Three months after surgeryAMH' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4433, 3.09, 1.4)` | 4396–4432 | 37 of 37 |
| F1B26 | peerj-14-20915-s001.xlsx [Sheet1], column 'Three months after surgeryAMH' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4331, 3.09, 1.4)` | 4301–4330 | 30 of 30 |
| F1B27 | peerj-14-20915-s001.xlsx [Sheet1], column 'Intraoperative bleeding(ml)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1311, 30.3, 15)` | 1284–1310 | 27 of 27 |
| F1B28 | peerj-14-20915-s001.xlsx [Sheet1], column 'Three months after surgeryAMH' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4484, 3.07, 1.51)` | 4458–4483 | 26 of 26 |
| F1B29 | peerj-14-20915-s001.xlsx [Sheet1], column 'Intraoperative bleeding(ml)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1216, 30.4, 15)` | 1190–1215 | 26 of 26 |
| F1B30 | peerj-14-20915-s001.xlsx [Sheet1], column 'Procalcitonin' | — (R's generator) | R: `set.seed(123)`, then `rnorm(3585, 0.06, 0.04)` | 3559–3584 | 26 of 26 |
| F1B31 | peerj-14-20915-s001.xlsx [Sheet1], column 'Intraoperative bleeding(ml)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1434, 27.3, 17.1)` | 1409–1433 | 25 of 25 |
| F1B32 | peerj-14-20915-s001.xlsx [Sheet1], column 'Three months after surgeryAMH' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4509, 3.07, 1.51)` | 4485–4508 | 24 of 24 |
| F1B33 | peerj-14-20915-s001.xlsx [Sheet1], column 'Intraoperative bleeding(ml)' | — (R's generator) | R: `set.seed(123)`, then `rnorm(1408, 27.32, 17.01)` | 1386–1407 | 22 of 22 |
| F1B34 | peerj-14-20915-s001.xlsx [Sheet1], column 'Three months after surgeryAMH' | — (R's generator) | R: `set.seed(123)`, then `rnorm(4447, 3.07, 1.51)` | 4433–4446 | 14 of 14 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | the paper, the values, the generating recipe, checks, what is not explained, status |
| `PeerJ-2026-PMC13007633-10.7717--peerj.20915-single-port-laparoscopy-ovarian-cysts.csv` | the published values (Supplemental Information 1), transcribed |
| `supplement-2-complications.csv` | Supplemental Information 2, transcribed (not reproduced) |
| `transcribe.py` | builds the two CSV files from the workbooks in `sources/` |
| `replay.py` | regenerates the values with NumPy and compares every cell; exits non-zero on any mismatch |
| `replay.R` | the same recipe in base R |
| `checks.py` | consistency checks that need no generator (needs scipy) |
| `compare.csv` | published value, generated value (the generator's exact output) and diff (published − generated), written by `replay.py` |
| `sources/` | the downloaded workbooks and the PMC record; not committed (see `.gitignore`) |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding Statement). "The study was funded by the Natural Science Foundation of Xinjiang Uygur Autonomous Region (2023D01C122) and the ‘Tianshan Talents’ Medical and Health High-Level Personnel Training Plan (TSYC202301B128). The funders had no role in study design, data collection and analysis, decision to publish, or preparation of the manuscript."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
