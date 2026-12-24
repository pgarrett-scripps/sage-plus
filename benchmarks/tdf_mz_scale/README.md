# timsTOF m/z scale benchmark: linear against calibrated

Should timsTOF m/z come from the file's own calibration (`MzCalibration`, per frame) instead of one
uncalibrated line per run? Sage Plus uses the line today. `bruker_config.mz_scale` selects `linear`
(default) or `calibrated`; one binary searches every run with both and nothing else changes.

This plan and `runs.json` were committed before any run below was searched on the calibrated scale.
Results go in a separate section, and later changes to the plan are listed with their reason.

## Already seen, and left out

Two runs prompted this test and do not count: Ultra 2 `LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP1`
(PSMs -0.1% at 20 ppm, +0.7% at 10 ppm) and Pro 2 `210903_EV1106_..._12p5ng_1_S1-B1_1_581` (+3.0%,
+18.6%).

## Runs

Chosen by instrument, sample and acquisition software, not by results. None has a recalibration
(`calibration.sqlite`).

- Identification, ddaPASEF: twelve runs, three each of timsTOF Pro and Pro 2, two each of SCP and HT,
  and one each of Ultra and Ultra 2 (`runs.json`).
- Identification, diaPASEF: one Ultra 2 and one Pro 2 run, one spectrum per isolation window
  (`wide_window`). Pseudo-spectrum mode reads m/z by itself, does not have this setting and is not tested.
- Quantification, match-between-runs on:
  - `lfq_ultra2`: PXD070049 5 min, conditions A and B, replicates 2 to 4. Human 65/65, yeast 30/15,
    E. coli 5/20, so log2(B/A) is 0, -1 and +2.
  - `lfq_pro2`: PXD036134, 50 ng HeLa with 15.625 ng (A) or 18.75 ng (B) yeast, two replicates each.
    log2(B/A) is 0 and +0.263.

`pro2_hela_yeast`, `pro2_dia_hela_yeast` and `lfq_pro2` come from the same laboratory and series
(PXD036134) as the Pro 2 run that prompted the test. For Pro 2 only `pro2_hela_coli` and
`pro2_hela_coli_10` are independent of it, and those two share one series, and the Pro 2 results are reported with that note.

Public files to download: PXD036134 588, 595 and 590 (4.5 GB) and PXD084081 (0.7 GB). The rest are
local.

## Searches

Trypsin, two missed cleavages, length 7 to 30, C +57.0215 fixed, M +15.9949 variable, precursor
±20 ppm. The FASTA is human, yeast and E. coli for the mixtures and human with contaminants for the
other runs. Fragment windows of 20, 15 and 10 ppm for both scales on the fourteen identification runs.
Quantification at 20 ppm.

## Measures

- PSMs: rank 1 targets, `spectrum_q` <= 0.01. Peptides are reported and do not decide.
- The 95% interval of the PSM difference comes from 1000 bootstrap samples of MS2 spectra (seed
  20261222), paired between scales, with the 1% threshold re-estimated in each sample. It covers
  sampling of spectra, not differences between LC-MS runs. Spectra without a PSM on either scale are
  left out of the sampling; they change no count.
- Quantification uses `lfq.parquet` target precursors with `q_value` <= 0.01 whose proteins are all
  of one species. For the ratio and CV measures only precursors quantified in every file on both
  scales count, so both are judged on the same precursors. Intensities are normalized per file to the
  median of the human precursors.
  - Ratio error: per species, the median of |log2(mean B / mean A) - expected|, then the mean over
    species.
  - CV: the median over precursors and conditions of the coefficient of variation between replicates.
- Read time: from Sage Plus's own log, MS1 plus MS2, median of three alternating repeats per scale,
  in one exclusive job with the machine's clocks recorded; one ddaPASEF and one diaPASEF run.
- Explanatory: median and median absolute deviation of the fragment mass error, by m/z range.

## Rule

`calibrated` is proposed as the default only if all of these hold:

1. No identification run has a loss at any of the three windows. A loss is a fall of more than 2%, or
   a fall of more than 0.5% whose 95% interval lies entirely below zero.
2. The geometric mean over the identification runs of PSMs(calibrated) / PSMs(linear) is above 1 at
   each of the three windows.
3. On both quantification sets, ratio error and CV are each at most 1.02 times the linear value. The
   2% allows for rounding-size changes; the values are reported either way. The number of precursors
   quantified in every file does not fall by more than 0.5%.
4. Read time grows by at most 10% on both timed runs.

A run with fewer than 5,000 PSMs on the linear scale at 20 ppm is reported but does not decide,
because 0.5% of it is within a few dozen PSMs. If that removes every run of a model, it is replaced
by the next run of that model in `runs.json` (`spare`). A search that fails on the calibrated scale
counts against the rule.

Limits known in advance: one LC-MS run per row;
the quantification and dia inputs come from two models; timsTOF fleX is not
covered. A file whose calibration model the reader does not support is refused with `calibrated`, so a
new default would also need a decision on what to do with such files.

## Changes to the plan

- 2026-12-22, before any run: a loss under 2% counts only if its 95% interval is below zero, because
  more than 36 comparisons at a fixed 0.5% would fail by chance; the note on the PXD036134 runs; one more
  independent run. The PRIDE listing gives PXD084081 as Pro 2, but the file itself says timsTOF Pro, so
  it is `pro_neurons`, and `pro2_hela_coli_10` was added for Pro 2.
- 2026-12-23, before any timing run: `read_time.py` measures the read time with quantification on, because
  Sage Plus skips MS1 otherwise, and with the first 500 proteins of the FASTA, because a file is read
  completely before it is searched. The file is read once beforehand to fill the page cache.
- 2026-12-24, after the searches: `summarize.py` stopped on `lfq_pro2`, where no linear precursor reaches 1%
  q-value. It now reports such a set as not comparable and condition 3 as not met. The rule is unchanged.
- 2026-12-24: the read time (condition 4) was not measured, because conditions 1 and 3 had already failed.

## Result (2026-12-24): `linear` stays the default

All 44 searches finished; the numbers are from `summarize.py`.

| Condition | Met | Why |
|---|---|---|
| 1. No loss of PSMs | no | `ht_k562_100ng`: -0.63% at 15 ppm (interval -836 to -443 of 99,769), -1.66% at 10 ppm |
| 2. Geometric mean above 1 | yes | 1.017 at 20 ppm, 1.044 at 15, 1.107 at 10 |
| 3. Quantification | no | see below |
| 4. Read time | not measured | cannot change the outcome |

PSMs at 1%, linear to calibrated. The two last rows are under 5,000 PSMs and do not decide.

| Run | Model | 20 ppm | 15 ppm | 10 ppm |
|---|---|---|---|---|
| pro_k562 | Pro | -0.02% | +0.05% | +0.14% |
| pro_a549 | Pro | +0.08% | +0.04% | +0.40% |
| pro_neurons | Pro | +0.01% | +0.29% | +1.57% |
| pro2_hela_yeast | Pro 2 | +5.37% | +12.83% | +34.94% |
| pro2_dia_hela_yeast | Pro 2, dia | +15.24% | +45.12% | +126.39% |
| pro2_hela_coli | Pro 2 | +0.02% | +0.14% | +1.19% |
| pro2_hela_coli_10 | Pro 2 | -0.16% | +0.22% | +1.23% |
| scp_hela_10ng | SCP | -0.05% | +0.12% | +0.37% |
| scp_tcell_40 | SCP | -0.12% | +0.68% | +2.14% |
| ht_k562_100ng | HT | -0.31% | -0.63% | -1.66% |
| ht_hela_200ng | HT | +0.68% | +1.84% | +5.01% |
| ultra2_hye_15min | Ultra 2 | +0.16% | -0.04% | -0.19% |
| ultra_hye_15min | Ultra | -0.95% | +0.44% | +1.82% |
| ultra2_dia_5min | Ultra 2, dia | 0.00% | -0.39% | +1.22% |

| Quantification set | Measure | linear | calibrated |
|---|---|---|---|
| lfq_ultra2 | precursors in every file | 8,038 | 6,749 |
| | ratio error (log2) | 0.431 | 0.441 |
| | CV | 0.326 | 0.350 |
| lfq_pro2 | precursors in every file | 0 | 19,494 |

The large gains are all in one series (PXD036134), the one that prompted the test. There the linear
scale is off by about 9 ppm in fragment m/z and calibrated corrects it to -1 to -1.5 ppm. The two independent Pro 2
runs change by less than 0.3% at 20 and 15 ppm. So the gain depends on the run, not on the model,
and `calibrated` is a setting for runs whose linear fragment error is large. On `lfq_ultra2` it
loses 16% of the complete precursors while the PSMs stay the same (57,537 and 57,498).

## Why quantification changes (2026-12-24, after the result)

LFQ looks for MS1 peaks within `lfq_settings.ppm_tolerance`, 5 ppm by default, of the theoretical m/z.
`ms1_error.py` measures how far the peaks are: the monoisotopic MS1 peak in the precursor's own frame
for 4,000 PSMs per file at 0.1% q-value.

| Set | Scale | Median MS1 error, range over files | MS1 peaks within 5 ppm |
|---|---|---|---|
| lfq_pro2 | linear | +12.5 to +15.7 ppm | 2.0 to 6.8% |
| lfq_pro2 | calibrated | -0.4 to +1.0 ppm | 87 to 91% |
| lfq_ultra2 | linear | +1.7 to +2.0 ppm | 71 to 74% |
| lfq_ultra2 | calibrated | +2.3 to +2.7 ppm | 60 to 62% |

On `lfq_ultra2` the error rises with m/z on both scales: from about -2.5 ppm at m/z 300-500 to +4.7 at
900-1300 on the linear one, and from -3.4 to +6.4 on the calibrated one. The stored calibration is not the
better one there.

A wider window on the same binary confirms the cause. Ratio error and CV are on the precursors all
searches of the set quantified in every file (6,043 and 13,713).

| Set | Scale | Window | Precursors in every file | Ratio error (log2) | CV |
|---|---|---|---|---|---|
| lfq_ultra2 | linear | 5 ppm | 8,038 | 0.425 | 0.320 |
| lfq_ultra2 | calibrated | 5 ppm | 6,749 | 0.432 | 0.344 |
| lfq_ultra2 | linear | 10 ppm | 9,790 | 0.330 | 0.226 |
| lfq_ultra2 | calibrated | 10 ppm | 9,659 | 0.328 | 0.228 |
| lfq_pro2 | linear | 5 ppm | 0 | - | - |
| lfq_pro2 | linear | 25 ppm | 14,357 | 0.164 | 0.067 |
| lfq_pro2 | calibrated | 5 ppm | 19,494 | 0.367 | 0.102 |

These runs were chosen after the result was known, so they explain it and do not set a new default.

## Warning for a run whose linear scale is off

The largest difference between the linear scale and the file's own `MzCalibration` at m/z 400, 600, 800, 1000
and 1200, from the metadata alone (`ms1_error.py RESULTS diff`), next to the change in PSMs at 20 and 10 ppm:

| Data set | Difference | PSMs, 20 ppm | PSMs, 10 ppm |
|---|---|---|---|
| pro2_dia_hela_yeast | +19.4 ppm | +15.24% | +126.39% |
| pro2_hela_yeast | +19.3 | +5.37% | +34.94% |
| lfq_pro2 (four files) | +19.3 to +21.4 | LFQ 0 to 19,494 | |
| pro_neurons | -6.3 | +0.01% | +1.57% |
| ht_hela_200ng | -6.1 | +0.68% | +5.01% |
| ultra_hye_15min | -3.8 | -0.95% | +1.82% |
| scp_hela_10ng | -3.7 | -0.05% | +0.37% |
| pro2_hela_coli_10 | -3.6 | -0.16% | +1.23% |
| scp_tcell_40 | -3.4 | -0.12% | +2.14% |
| pro2_hela_coli | -3.3 | +0.02% | +1.19% |
| ht_k562_100ng | -3.2 | -0.31% | -1.66% |
| ultra2_dia_5min | -2.3 | 0.00% | +1.22% |
| ultra2_hye_15min | -2.0 | +0.16% | -0.19% |
| lfq_ultra2 (six files) | -2.0 | LFQ 8,038 to 6,749 | |
| pro_a549 | +1.3 | +0.08% | +0.40% |
| pro_k562 | +1.2 | -0.02% | +0.14% |

Sage Plus warns above 10 ppm, in the gap between 6.3 and 19.3. All runs above the limit are of one series, so
the limit is not tested on other runs. The test fixture `recalibrated_dda.d`, a part of a real run, has 9.4 ppm at m/z 400
and 14.0 at 200, so runs in the gap exist. Below the limit the difference does not tell whether calibrated
helps: `ht_hela_200ng` gains and `lfq_ultra2` loses. It is a warning and not a rule for choosing the scale.
