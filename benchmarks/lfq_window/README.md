# Which m/z window should LFQ use to find MS1 peaks?

Status: finished 2026-12-24. No arm passes, 5 ppm stays. Results are in the last section.

LFQ takes every MS1 peak within `lfq_settings.ppm_tolerance` (5 ppm) of a precursor's theoretical m/z. MS1
error is not centred on zero in every file: on two timsTOF sets (`benchmarks/tdf_mz_scale`) 26 to 98% of the
MS1 peaks lay outside, and a wider window gave 22% more precursors on one and 14,357 instead of 0 on the
other. This test asks if another window is better on every instrument, and safe where 5 ppm already works.

## Arms

| Arm | Centre | Width |
|---|---|---|
| `fixed` | 0 | 5 ppm (today) |
| `wide` | 0 | one wider value for all files |
| `centred` | the file's MS1 error | 5 ppm |
| `adaptive` | the file's MS1 error | k x 1.4826 x MAD of the file, within limits |

**The file's MS1 error** is measured on MS1 peaks, never on the recorded precursor m/z, which can be on
another scale (`lfq_pro2`: precursors 0.8 ppm off, peaks 14 ppm). For each PSM of the file at 0.1% spectrum q-value: in
the MS1 spectrum nearest in time (and within the mobility tolerance, if there is any), the most intense peak within
30 ppm of the theoretical monoisotopic m/z. Its error counts once per peptide and charge.

**The centre may depend on m/z.** On Ultra 2 the error rises by 7 ppm from m/z 400 to 1100, more than the
window's half width. Two forms are compared on the tuning sets: one median per file, and a robust straight line in m/z
(Theil-Sen). The line is used only if it lowers the MAD of the residuals by at least 10% on `lfq_ultra2`; else the median.
No curve of higher order. Outside the m/z range of the PSMs used the centre is that at the range's edge.

A file keeps the 5 ppm window centred on 0 if fewer than 200 precursors are measured, or if fewer than half of
the measured errors lie within 5 ppm of the fitted centre (no clear centre). The log and `run-summary.json` would say so.

All arms differ only in LFQ. PSMs, peptides and q-values of the search must be identical between arms; if not,
the test stops until the reason is known.

## Data

**Tuning only** (already seen; they decide nothing): `lfq_ultra2` and `lfq_pro2` of `benchmarks/tdf_mz_scale`, on the
linear scale, the default. They set, once:

1. the width of `wide`, from 7.5, 10, 15 and 20 ppm;
2. the centre's form (median or line);
3. k of `adaptive`, from 3 and 4, with the width kept within 3 and 15 ppm.

Choice for 1 and 3: the value with the lowest CV on common precursors of `lfq_ultra2` among those with at least 98% of the
highest number of complete precursors. The chosen values are committed here before the first deciding search.

### Tuned values

Set on `lfq_ultra2`, by the criteria above. CV is on the precursors complete in all arms shown together.

| Value | Complete precursors | CV | |
|---|---|---|---|
| 5 ppm (`fixed`) | 8,056 | 0.335 | |
| `wide` 7.5 ppm | 9,215 (94.4% of the best) | 0.245 | too few |
| `wide` 10 ppm | 9,778 | 0.227 | |
| `wide` 15 ppm | 9,706 (99.3%) | 0.216 | **chosen** |
| `wide` 20 ppm | 9,374 (96.0%) | 0.208 | too few |
| `adaptive` k = 3 | 9,954 | 0.221 | |
| `adaptive` k = 4 | 9,800 (98.5%) | 0.216 | **chosen** |

The rows for 7.5 and 20 ppm come from a first round, whose binary did not give repeatable results (below); their CV is on another
common set (10 ppm: 9,760 and 0.218, 15 ppm: 9,711 and 0.209 there).
**Centre:** the line lowers the MAD of the residuals from 2.90-2.96 to 2.41-2.50 ppm, by 14 to 17%, so the line is used.
With k = 4 the width on this set is 14.3 to 14.8 ppm, so `adaptive` differs from `wide` mainly by its centre here.
On `lfq_pro2` `fixed` has no complete precursor, `wide` 15 ppm 7,692, `centred` 18,965 and `adaptive` 18,733.

**Deciding sets.** Every one has known ratios, and its LFQ window has never been varied by us. Files are in `runs.json`.

| Set | Instrument | Runs | Source | On this machine | To download |
|---|---|---|---|---|---|
| `qe_hfx` | Q Exactive HF-X | 3 A, 3 B, 1 *E. coli* | PXD028735 | all (25 GB) | 0 |
| `fusion` | Orbitrap Fusion | 4 A, 4 E | PXD003881 | all (about 11 GB) | 0 |
| `astral` | Orbitrap Astral | 3 A, 3 B, 1 *E. coli* | PXD070049 | none | 9.9 GB |
| `ttof6600` | TripleTOF 6600 | 4 A, 4 B, 1 *E. coli* | PXD028735 | all but *E. coli* | 0.8 GB |
| `zeno7600` | ZenoTOF 7600 | 3 A, 3 B, 1 *E. coli* | PXD070049 | none | about 1.1 GB |
| `ultra` | timsTOF Ultra, 250 pg | 3 A, 3 B, 1 *E. coli* | PXD070049 | 1 A | about 5 GB |

Expected ratios B/A: human 1, yeast 1/2, *E. coli* 4 (PXD028735 and PXD070049); human 1, *E. coli* 3 (`fusion`, E/A).

Reported but not deciding: `ultra2_15min` (6 A, 6 B, local; PXD070049), because it has the instrument and series of a tuning set.

Also reported and not deciding: `pro_neurons`, three timsTOF Pro runs of PXD084081 (treatment Ww44: one local, two to download, 1.6 GB). They
are cultures of one treatment, not repeats of one sample, and have no known ratio: number of precursors and CV only. A default does
not change before timsTOF Pro has been looked at.

**Not covered:** known ratios on timsTOF Pro (PXD028735, 8.2 GB a run: 54 GB does not fit now), Waters Synapt XS (two local
runs, no replicates), Lumos (the local PXD033350 runs come from an MS1-only method), Agilent and Bruker BAF (no public run with known ratios
found). The local Astral runs of PXD066701 are DIA of one species. If a default changes, the docs name these gaps.

**Disk:** 19 GB of downloads, plus one archive at a time while it is unpacked (under 1 GB) and about 5 GB of
results. 69 GB are free on `/mnt/data`; downloads stop at 45 GB free and start after
picker job 8011 has ended. Astral is fetched last and deleted after its searches.

## Searches

Trypsin, two missed cleavages, length 7 to 30, C +57.0215 fixed, M +15.9949 variable, 1% peptide q-value, MBR on, all
other LFQ settings at their defaults. Precursor and fragment tolerances per instrument, taken from earlier runs, the same for all
arms: 10 and 20 ppm for Orbitrap and Astral MS2 (`fusion` MS2 is from the Orbitrap), 25 and 50 ppm for
TripleTOF, 20 and 40 ppm for ZenoTOF, 20 and 20 ppm for timsTOF. `vendor_config.peak_picking` on for SCIEX. The FASTA is that of
the species in the sample plus Arabidopsis as `entrapment_fasta`. The single-species run is searched together with the six
or eight mixtures, so that MBR can transfer into it.

## Measures

1. **Precursors in every mixture run** at 1% LFQ `q_value`, of one species, without Arabidopsis.
2. **Ratio error**: per species the median of |log2(mean B / mean A) - expected|, then the mean over species; and
   **CV**: median over precursors and conditions. Both on precursors complete in the two arms compared, normalized per file to the
   human median, as in `tdf_mz_scale`. The *E. coli* run is left out of both.
3. **Ratio error of gained precursors**: those complete in the arm and not in `fixed`. A gain must be usable, not noise.
4. **False transfers**, without the decoy q-value: of the human and yeast precursors at 1% `q_value`, the share
   that gets an intensity in the *E. coli* run although no PSM supports them there. Neither species is in that sample.
   Carry-over raises it in all arms alike, so only the difference between arms counts.
   - **Which rows decide.** Sage Plus writes one LFQ table, `lfq.parquet`, and no wide table. It holds every row, decoys too; no
     filter is applied. The documented filter, also that of the HTML report, is target, precursor `q_value` <= 1% and an intensity.
     `extraction_q_value` is documented as a diagnostic. So the rows at 1% precursor `q_value` decide, and those that
     also have `extraction_q_value` <= 1% are reported.
   - **When the *E. coli* run is a usable check.** The share in `fixed` must be at most 50%: above that, most absent
     precursors already get some peak and a wider window has little room to add any. If it is above 50%, the rows at 1%
     `extraction_q_value` decide for that set in their place, if their share in `fixed` is at most 50%. If both are above, the set shows nothing about false
     transfers and is called not usable.
   - Explanatory: the intensity of false transfers relative to the median of the same precursors in the mixtures.
   95% interval from 1,000 bootstrap samples of peptides, paired between arms, seed 20261224.
5. **Entrapment**: the share of Arabidopsis precursors at 1% `q_value`. This checks identifications that reach
   LFQ, not transfers; it is the only such check for `fusion`, which has no single-species run.
6. **Time and memory**: whole search and LFQ step, median of three alternating repeats of `fixed` and the winner on `qe_hfx` and
   `ultra`, in exclusive jobs with clocks recorded; peak memory of every search.

Explanatory: median and MAD of the MS1 error per file before and after centring, by m/z.

## Rule

An arm **passes** if all of these hold against `fixed`:

1. No deciding set has a loss of precursors in every mixture run. A loss is a fall of more than 2%, or of more than 0.5%
   whose 95% bootstrap interval lies entirely below zero.
2. The geometric mean of the ratio of these numbers over the six sets is at least 1.02.
3. On every set, ratio error and CV are each at most 1.02 times those of `fixed`.
4. On every set where at least 200 precursors are gained, their ratio error is at most 1.5 times that of the precursors `fixed`
   quantifies.
5. On each set whose *E. coli* run is a usable check (below), the share of false transfers rises by at most 0.5 percentage
   points, or by a tenth of its value in `fixed` if that is larger, and never by more than 1 point. At least three sets must be usable, one
   of them Orbitrap or Astral and one TOF; otherwise no arm passes.
6. Entrapment precursors stay at or below 1%, or do not rise if `fixed` is already above.
7. Search time and peak memory grow by at most 10%.

Among passing arms the one with the highest geometric mean wins. If a simpler arm is within 1% of it, the simpler one
wins: `wide`, then `centred`, then `adaptive`. If none passes, 5 ppm stays.

A failed search counts against its arm. A set where `fixed` has fewer than 1,000 precursors in every mixture run is
reported and does not decide; it is not replaced. A set on which `fixed` fails altogether (0 precursors) is shown on its own and
left out of 2.

If `wide` fails only on the Orbitrap sets, that is a result and is reported as such. Its width is not tuned again.

Passing means that the arm is *proposed*. A new default changes results, so Ty decides; until then it is at most an option.

## Limits known in advance

One data set per instrument, mostly from two benchmark series with the same three species. The *E. coli* run shows
transfers between very different samples, a harder case than usual. Limits of 2%, 0.5 points and 1.5 times are judgement, not
derived. The tuning sets are both timsTOF, so `wide` is set where the error is large; that is the reason for deciding on others.

## What it takes

- Code, on a branch, off by default: the per-file MS1 error, the two centred arms and the log line. The windows are built before
  the files are known, so the centre is applied to each spectrum's peaks and the width when a peak is matched.
  `wide` needs no code. Names of new settings go to the lead first.
- 24 deciding searches (6 sets, 4 arms), about 16 tuning searches and 12 timing searches, one ajs job each.

## Changes to the plan

- 2026-12-24, after review by the lead and before any search: rule 1 allows a loss of up to 2% unless its interval is below zero;
  rule 5 decides on the rows a user gets as quantified, has an upper limit of 1 point, and says when the *E. coli* run is a usable
  check; `pro_neurons` is reported; `wide` is not tuned again; order of the downloads.
- 2026-12-24, after tuning and before any deciding search. The first round showed that repeats of one search differed slightly:
  retention-time alignment took its rows in the order of a concurrent map. Fixed in 5620a3d. Two repeats of `fixed` on `lfq_ultra2` are now identical in
  every column of `lfq.parquet` and `results.sage.parquet`. All arms, `fixed` too, run on the one binary named in `runs.json`; `run.py` refuses another.
- Details the plan left open, set at the same time: a species enters the ratio error of gained precursors (rule 4) only with at least 20 of
  them; the FASTA is `three_species.fasta` of PXD028735 cut to the species of the sample, without contaminants; LFQ sums the
  charge states of a peptide (the default), so a "precursor" here is a peptide with its modifications.
- 2026-12-24, after `qe_hfx` and part of `fusion`: `astral` and the exclusive timing runs are left out. Every arm already fails a rule
  (`wide` and `adaptive` rule 1, `centred` rule 4), so neither can change the outcome. The other sets are still searched and are descriptive.
  `transfers.py` describes how transferred intensities behave with and without a filter on `extraction_q_value`; it decides nothing.
- 2026-12-24, after the searches: `ttof6600` has no result. All four arms stopped at its last file, the *E. coli* run: rawbridge dc2632a1
  refuses a `.wiff` with an empty device folder (`Device_1/DAD`, no streams). `summarize.py` lists the set as missing, not as a failure of an arm.

## Results

Four deciding sets and two descriptive ones, 24 searches, one binary (`runs.json`). PSMs are identical between arms on every set.
Precursors in every mixture run, with the change against `fixed` and the rules failed (4 needs at least 200 gained precursors; 7 was not measured):

| Set | `fixed` | `wide` 15 ppm | `centred` | `adaptive` |
|---|---|---|---|---|
| `qe_hfx` | 32,447 | 632 (-98%); 1, 3 | 32,753 (+0.9%); 4 | 23,838 (-27%); 1, 4 |
| `fusion` | 23,498 | 13,151 (-44%); 1 | 24,034 (+2.3%); 4 | 25,075 (+6.7%); 3, 4 |
| `zeno7600` | 5,914 | 3,986 (-33%); 1, 3, 4 | 6,277 (+6.1%); none | 4,041 (-32%); 1, 4 |
| `ultra` | 2,073 | 2,902 (+40%); 5 | 2,213 (+6.8%); none | 2,917 (+41%); 5 |
| Geometric mean | | 0.318 | 1.040 | 0.932 |
| `ultra2_15min`, descriptive | 31,026 | 31,787 (+2.5%); none | 33,099 (+6.7%); none | 32,210 (+3.8%); none |
| `pro_neurons`, descriptive | 26,593 | 28,678 (+7.8%); none | 27,532 (+3.5%); 3 (CV 0.174 -> 0.201) | 28,348 (+6.6%); none |

`centred` loses precursors on no set. It fails rule 4 on both Orbitrap sets: ratio error of the gained precursors 0.672 (limit 0.668) and 0.347 (0.299).
`wide` gives more precursors on timsTOF, with more false transfers on `ultra` (29.0 -> 48.1%), and loses them on Orbitrap and ZenoTOF: no single width suits all instruments.

### TripleTOF 6600, on a newer reader (2026-12-24, descriptive)

rawbridge 00c4b37a reads the *E. coli* run that dc2632a1 refused. Only `fixed` and `centred` were searched, both on one binary: commit 803ea6f,
sha256 4e67d4db870f291c58379eeabec44283b5340882dc8479360b746c3e56a9970b, with a copy of `runs.json` that names it. The PSMs of the two arms are identical.
The decision does not change: `centred` fails rule 4 on both Orbitrap sets, and rule 5 here.

| `ttof6600` | `fixed` | `centred` |
|---|---|---|
| Precursors in every mixture run | 10,487 | 18,809 (+79%, 95% interval of the gain 8,157 to 8,485) |
| Median CV, 9,575 precursors both quantify | 0.310 | 0.144 |
| Ratio error, the same precursors | 0.736 | 0.691 |
| Ratio error of the 9,234 gained precursors (limit 1.121) | | 0.734 |
| False transfers into the *E. coli* run at 1% `extraction_q_value` (rule 5: at most +0.5 points) | 0.47% | 1.10% (+0.42 to +0.83 points); fails |
| Entrapment precursors | 0.27% | 0.27% |
| Peak memory | 12.9 GB | 12.7 GB |

The fitted centres lie between -8.0 and +7.0 ppm, so a window of 5 ppm around zero cuts off part of the peaks: by file, 39 to 70% of the most
intense MS1 peaks lie within 5 ppm. The MS1 error warning (`lfq_ms1_error_outside_window`, on `feat/rawbridge`) fires on 4 of the 9 files.
The ratio error is mostly that of *E. coli* (median log2 ratio 0.22 and 0.19, 2 expected): intensities transferred to runs of condition A.

### Transfers at 5 ppm (`transfers.py`, descriptive)

| Set | Precursors, any run | with `extraction_q_value` <= 1% | In every run | with it | Absent species in the *E. coli* run | with it |
|---|---|---|---|---|---|---|
| `qe_hfx` | 32,620 | 31,533 | 32,447 | 25,990 | 94.8% | 3.4% |
| `fusion` | 23,593 | 23,592 | 23,498 | 19,520 | | |
| `zeno7600` | 5,918 | 5,296 | 5,914 | 434 | 99.5% | 1.1% |
| `ultra` | 3,290 | 3,004 | 2,073 | 377 | 29.0% | 2.0% |
| `ultra2_15min` | 31,915 | 31,872 | 31,026 | 8,815 | | |
| `pro_neurons` | 28,425 | 28,385 | 26,593 | 21,191 | | |

*E. coli* precursors complete in the mixtures, by the number of mixture runs in which they were identified (median log2 ratio, 2 expected):

| Set | none | one | two or more |
|---|---|---|---|
| `qe_hfx` | 0.27 (895) | 1.34 (242) | 2.19 (1,281) |
| `zeno7600` | 0.69 (506) | 1.18 (142) | 1.59 (357) |
| `ultra` | 0.61 (56) | 2.57 (12) | 2.00 (43) |

Precursors identified in no mixture run are 2.8% (`qe_hfx`), 8.7% (`zeno7600`) and 2.8% (`ultra`) of the complete ones, nearly all *E. coli*.
