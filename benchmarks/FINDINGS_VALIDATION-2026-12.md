# Findings validation (December 2026)

Detection and false-alarm rates of the `findings.json` checks, and where their thresholds,
severities and confidences come from. Run on 2026-12-16. Searches: the release binary of
`6c33558` (feat/findings; search outputs byte-identical to main `f38533b`), quantification
off. Findings: `sage diagnose` from `3636efc` on every output directory, so a threshold change is
re-scored without searching again. Scripts as run (dataset paths are this workstation's) are in
[`findings_validation/`](findings_validation/): `make_configs.py` writes every configuration,
`plant.py` writes planted mzML copies, `top100.py` the cut FASTAs, `search.sh` runs a search,
`analyze.py` scores them. Outputs: `~/Data/scratch/findings_val_2026_12`, local, not retained.

## Design

A unit is a file for file-level checks and a run for run-level checks. A unit is **planted** for
a check when the search changes one thing that check should catch; every unit of a clean search is
**clean**. A finding on a planted unit is a detection, on a clean unit a false alarm. Planted files
of the IO searches are neither clean nor planted for the other checks. Thresholds were cut between
the clean maximum and the planted minimum. Severity is `warning` for a check that caught at
least 80% of its planted units in at least two datasets with no false alarm, `info` otherwise.
Confidence is (TP + 1) / (TP + FP + 2).

These rates are in-sample: the thresholds were cut on these same searches, so no false alarm
on them is true by construction, and the run-level checks rest on 2 or 3 planted runs each.
Held-out detection and false-alarm rates come from the phase 6 benchmark.

Clean data: PXD003881 (E. coli spiked into human, Orbitrap Fusion, 160-min gradients; two
searches of 10 files), the HYE timsTOF DDA-PASEF 5-minute set (three conditions of 6 files), the
Orbitrap HYE LFQ pair, a Lumos dual HCD/ETD run of E. coli (PXD018176), and an Arg-C Orbitrap
file. The PXD015669 HeLa mzML files are MS1 only and PXD033350 is flagged MS1 only on disk, so
neither is used; PXD022906's directory holds feature tables, not usable mzML.

## Searches

| Search | Planted problem | Files | PSMs at 1% |
| --- | --- | ---: | ---: |
| n-argc | none | 1 | 4,255 |
| n-etd | no contaminants searched | 1 | 14,676 |
| n-etd-cont | none | 1 | 14,668 |
| n-orbi | none | 2 | 123,609 |
| n-shenA | none | 10 | 365,732 |
| n-shenB | none | 10 | 365,361 |
| n-timsA | none | 6 | 62,823 |
| n-timsB | none | 6 | 65,114 |
| n-timsC | none | 6 | 69,268 |
| p-id1-orbi | FASTA cut to the 100 most-identified proteins | 2 | 17,210 |
| p-id1-shenA | FASTA cut to the 100 most-identified proteins | 10 | 97,732 |
| p-id1-timsA | FASTA cut to the 100 most-identified proteins | 6 | 14,308 |
| p-id2-argc-tryp | Arg-C data searched as trypsin | 1 | 2,860 |
| p-id2-shenA-arath | searched against Arabidopsis | 10 | 4,984 |
| p-id2-shenA-argc | tryptic data searched as Arg-C | 10 | 88,256 |
| p-id2-timsA-arath | searched against Arabidopsis | 6 | 720 |
| p-ioA | files 1-5: truncated at 25 and 50 min, intensities x0.001, MS2 removed and MS1 x0.01 at 40-56 and 90-106 min | 10 | 289,335 |
| p-ioB | files 1-5: truncated at 25 and 50 min, intensities x0.001, MS2 removed and MS1 x0.01 at 40-56 and 90-106 min | 10 | 289,694 |
| p-m1-orbi | precursor_tol +-3.0 ppm | 2 | 94,007 |
| p-m1-shenA | precursor_tol +-3.0 ppm | 10 | 335,511 |
| p-m1-timsA | precursor_tol +-5.0 ppm | 6 | 38,033 |
| p-m2-orbi | precursor m/z -8 ppm | 2 | 107,852 |
| p-m2-shenA | precursor m/z +10 ppm | 10 | 365,600 |
| p-mod1-orbi | C searched as +71.037 (acrylamide) | 2 | 103,841 |
| p-mod1-shenA | C searched as +71.037 (acrylamide) | 10 | 350,207 |
| p-mod1-timsA | C searched as +71.037 (acrylamide) | 6 | 53,155 |
| p-mod2-orbi | M oxidation not searched | 2 | 114,023 |
| p-mod2-shenA | M oxidation not searched | 10 | 335,316 |
| p-mod2-timsA | M oxidation not searched | 6 | 62,216 |
| x-argc-Cfree | verification: C unmodified | 1 | 4,645 |
| x-argc-Cvar | verification: C +57.021, +58.005 variable | 1 | 4,629 |
| x-shenA-Cfree | verification: C unmodified | 10 | 361,121 |
| x-shenA-Cvar | verification: C +57.021, +58.005 variable | 10 | 375,415 |

## Detection and false alarms

| check | planted units | detected | detection | clean units | false alarms | false-alarm rate | precision | real problems found in nulls |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SP-CON-001 | 0 | 0 | - | 9 | 0 | 0.000 | - | 0 |
| SP-DB-001 | 1 | 1 | 1.00 | 7 | 0 | 0.000 | 1.00 | 1 |
| SP-DIG-001 | 0 | 0 | - | 53 | 0 | 0.000 | - | 0 |
| SP-ID-000 | 0 | 0 | - | 9 | 0 | 0.000 | - | 0 |
| SP-ID-001 | 3 | 3 | 1.00 | 8 | 0 | 0.000 | 1.00 | 1 |
| SP-ID-002 | 27 | 16 | 0.59 | 53 | 0 | 0.000 | 1.00 | 0 |
| SP-ID-003 | 0 | 0 | - | 9 | 0 | 0.000 | - | 0 |
| SP-IO-001 | 6 | 6 | 1.00 | 53 | 0 | 0.000 | 1.00 | 0 |
| SP-IO-002 | 4 | 2 | 0.50 | 53 | 0 | 0.000 | 1.00 | 0 |
| SP-MASS-001 | 3 | 3 | 1.00 | 9 | 0 | 0.000 | 1.00 | 0 |
| SP-MASS-002 | 2 | 2 | 1.00 | 9 | 0 | 0.000 | 1.00 | 0 |
| SP-MOD-001 | 18 | 18 | 1.00 | 22 | 0 | 0.000 | 1.00 | 39 |
| SP-MOD-002 | 18 | 0 | 0.00 | 53 | 0 | 0.000 | - | 0 |

"Real problems found in nulls" are findings on clean searches that a second search confirmed (see
below); they are counted as neither detections nor false alarms in the columns before.

## Null distributions (clean null runs)

- `z_psms`: n=38 min -0.22 p1 -0.22 p5 -0.174 p50 -0.00259 p95 0.124 p99 0.194 max 0.194
- `z_ms1_tic`: n=20 min -1.26 p1 -1.26 p5 -0.325 p50 0.00097 p95 0.632 p99 2.25 max 2.25
- `z_ms2`: n=38 min -0.343 p1 -0.343 p5 -0.105 p50 -0.00142 p95 0.134 p99 0.216 max 0.216
- `psms_over_median`: n=43 min 0.978 p1 0.978 p5 0.983 p50 1 p95 1.01 p99 1.02 max 1.02
- `io002_min_tic_ratio`: n=25 min 0.256 p1 0.256 p5 0.343 p50 0.384 p95 1.07 p99 1.17 max 1.17
- `io002_min_ms2_ratio`: n=43 min 0.341 p1 0.341 p5 0.764 p50 0.921 p95 0.961 p99 0.975 max 0.975
- `io002_no_ms2_bins`: n=43 min 0 p1 0 p5 0 p50 0 p95 0 p99 0 max 0
- `identified_pct`: n=43 min 16.7 p1 16.7 p5 24.5 p50 53.5 p95 55.8 p99 56.2 max 56.2
- `z_identified`: n=38 min -0.183 p1 -0.183 p5 -0.12 p50 -0.00687 p95 0.1 p99 0.236 max 0.236
- `missed_cleavage_pct`: n=43 min 4.24 p1 4.24 p5 4.85 p50 22.1 p95 22.9 p99 44.5 max 44.5
- `z_missed`: n=38 min -0.546 p1 -0.546 p5 -0.303 p50 -0.00591 p95 0.265 p99 0.463 max 0.463
- `C_log2`: n=43 min -5.9 p1 -5.9 p5 -2.39 p50 -0.361 p95 -0.179 p99 -0.169 max -0.169
- `C_expected_n`: n=43 min 239 p1 239 p5 1.22e+03 p50 4.47e+03 p95 4.84e+03 p99 8.12e+03 max 8.12e+03
- `min_other_log2`: n=43 min -0.783 p1 -0.783 p5 -0.776 p50 -0.72 p95 -0.408 p99 -0.135 max -0.135
- `M_log2`: n=42 min -0.574 p1 -0.574 p5 -0.563 p50 -0.513 p95 -0.452 p99 -0.365 max -0.365
- `mass001_ratio`: n=9 min 0.138 p1 0.138 p5 0.138 p50 0.355 p95 1.14 p99 1.14 max 1.14
- `precursor_bias_ratio`: n=9 min 0.0345 p1 0.0345 p5 0.0345 p50 0.258 p95 0.914 p99 0.914 max 0.914
- `fragment_bias_ratio`: n=9 min 0.00542 p1 0.00542 p5 0.00542 p50 0.43 p95 0.667 p99 0.667 max 0.667
- `decoy_psms`: n=9 min 41 p1 41 p5 41 p50 650 p95 3.66e+03 p99 3.66e+03 max 3.66e+03
- `decoy_peptides`: n=9 min 9 p1 9 p5 9 p50 121 p95 502 p99 502 max 502

Units of the clean searches only. `z_*` are run-relative robust z-scores with the spread floored
at 10% of the median; `io002_min_ms2_ratio` is the lowest interior bin's MS2 count over the
file's median bin; `mass001_ratio` is required precursor ppm over the window's half-width;
`*_bias_ratio` is |bias| over max(2 ppm, sigma/2).

## Thresholds

| Check | Rule | Clean | Planted | Before validation |
| --- | --- | --- | --- | --- |
| run-relative z | spread floored at 10% of the median | tight timsTOF replicates scored z -11 without it | | MAD only |
| SP-IO-001 | z < -4 or PSMs < 1% of median | z >= -1.26 (MS1 TIC), PSMs >= 97.8% of median | each file <= -7.2 on its lowest z; PSMs 0.9% and 1.4% when truncated 7 min in | same |
| SP-IO-002 | interior bin < 0.25 of the median MS2 per bin | >= 0.34 (Arg-C early gradient) | 0.07 (outage over most of a bin); 0.31 (split over two bins, missed) | no MS2 or MS1 < 10%: 0/4 detected |
| SP-MASS-001 | required >= 1.25 x half-width | <= 1.14 (timsTOF at +-20 ppm) | >= 1.47 | >= 1.0: all three timsTOF nulls fired |
| SP-MASS-002 | abs bias > 1.5 x max(2 ppm, sigma/2) | <= 0.91 | >= 3.5 | > 1.0 x |
| SP-DIG-001 | > 50% or z > 3 | <= 44.5% (ETD), z <= 0.46 | none | > 30%: the ETD run fired |
| SP-MOD-001 | C log2 < -1 | >= -0.36 (alkylated data) | <= -5.9 | same; gate on the raw database count fixed |
| SP-MOD-002 | other residue log2 < -1.2 | >= -0.78 (W) | M -0.55 (not detectable) | < -0.8 |
| SP-ID-002 | < 10% identified or z < -3 | >= 16.7%, z >= -0.18 | wrong species 0.3%; wrong enzyme 11-13.5% (missed) | same |
| SP-ID-001 | < 20 decoy PSMs or < 50 decoy peptides | convention | top-100 FASTA | same |

## Real problems in the clean data

- **PXD003881 is incompletely alkylated.** SP-MOD-001 fires on all 20 files (C log2 -2.3 with C
  +57.021 fixed). Searching C +57.021 and +58.005 as variable modifications gains 9,700 PSMs
  (365,732 to 375,415); 56% of cysteine sites carry +57.021 and 6% +58.005. Searching C
  unmodified loses PSMs (361,121), so most cysteines are alkylated, not all.
- **The Arg-C file is not alkylated.** C log2 -5.9 with C +57.021 fixed; searched unmodified, PSMs
  rise from 4,255 to 4,645 and C log2 to -1.36.
- **The Arg-C FASTA has no keratins.** A human reference proteome of unreviewed entries: no
  `K1C`/`K2C` names, so SP-DB-001 fires, correctly. Its one-file run has 9 decoy peptides at 1%,
  so SP-ID-001 fires, correctly.

## Harness corrections made during the run

- The first intensity plant scaled the peak arrays but not each spectrum's recorded total ion
  current, which Sage reads for `ms1_tic`; the IO files were re-planted with both scaled.
- PXD003881 acquisition starts at 18 min, so a "truncate after 2 min" plant was an empty file; it
  truncates at 25 min instead.

## Limits

- SP-IO-001 is validated on one dataset (mzML plants; the timsTOF .d files were not edited).
- Run-level checks rest on 2 or 3 planted runs each.
- SP-DIG-001 and SP-MOD-002 have no detection; SP-ID-002 misses a wrong enzyme.
- SP-CON-001, SP-ID-000 and SP-ID-003 repeat run warnings and are covered by unit tests only.
