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
