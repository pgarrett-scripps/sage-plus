# Peak picker benchmark, round 2: protocol

Written and committed on 2026-12-22, before any new picker has seen any of these data. It carries out
the plan Ty approved on 2026-12-21 (agent-teams `projects/sageplus/audits/picker-plan-2026-12-21.md`,
with the lead's five additions). It extends `benchmarks/peak_picking` (round 1, 1aee267), whose
results stand. `protocol.json` and `datasets.json` are the machine-readable form; where this page and
the JSON disagree, the JSON is wrong and the run stops.

Changes after this commit are listed at the end, each with its date and reason, and say whether any
result had been seen.

## Question

For each instrument family, does a new peak picker give at least as many identifications as the
present result, and better identifications, m/z accuracy or quantification, at an acceptable cost?
"Present result" is local maximum for every family, and also Thermo's stored centroids for Orbitrap
files, because that is what an Orbitrap user gets today.

## Data

All public, data-dependent, tryptic, with profile spectra. Paths are relative to the data roots.

| Dataset | Family | Role | Files | Search database |
|---|---|---|---|---|
| `sciex6600_tuning` | SCIEX TOF | tuning | PXD028735 TripleTOF 6600, Condition A and B, Alpha 01 | human, yeast, E. coli |
| `sciex6600_heldout` | SCIEX TOF | held out | same project, A and B, Beta 01, Gamma 01, Beta 02 (6) | same |
| `sciex5600_heldout` | SCIEX TOF | held out | same project on TripleTOF 5600, same 6 samples | same |
| `xevo_tuning` | Waters TOF | tuning | PXD084819 Xevo G2-XS (4) | bovine |
| `synaptxs_heldout` | Waters TOF | held out | PXD028735 Synapt XS, A and B, Beta 01 (2) | human, yeast, E. coli |
| `qe_tuning` | Orbitrap | tuning | PXD001468 Q Exactive 01A, 02A, 03A | human |
| `qe_heldout` | Orbitrap | held out | PXD001468 07A, 08A, 09A, 07B, 08B, 09B | human |
| `maxis_report` | Bruker QTOF | report only | PXD013039 maXis 4G (1) | mouse |

Files seen in round 1 (TripleTOF 6600 A Alpha 01, the four Xevo files, QE 01A) are tuning data only.
`sciex5600_heldout` runs only on a rawbridge binary that reads TripleTOF 5600 files (rb/sciex-5600);
until then the SCIEX family is decided on `sciex6600_heldout` alone. `maxis_report` has no tuning set
and decides nothing. The Waters held-out set is thin: two Synapt XS runs from one laboratory. A
Waters result holds for the Synapt XS only and is not extended to other Waters instruments (the Xevo
data are tuning data). Thermo ion trap profile MS2 is not covered: none of the 13 local Thermo files
store ion trap MS2 as profile.

PXD028735 mixes human, yeast and E. coli digests at known amounts (Navarro et al. 2016 design, Van
Puyvelde et al. 2022, doi:10.1038/s41597-022-01216-6): Condition A over B is 1 for human, 2 for yeast
and 1/4 for E. coli, so expected log2 ratios are 0, 1 and -2. The PRIDE record's QC mix (65 / 22.5 /
12.5% w/w) is the mean of A and B and agrees.

A held-out dataset that gives fewer than 500 PSMs with `local_maximum` is replaced before any new
picker runs on it, and the replacement is listed below.

## Arms

- `local_maximum`: `peakPicking false 1-`, run by `localmax-fast` (rawbridge 6e7939e8 or later), which
  is bit-identical to the ProteoWizard port. Comparator for every family.
- `stored_centroids`: `peakPicking vendor msLevel=1-` through ProteoWizard 3.0.26121 (ed8dc8a).
  Comparator for Orbitrap.
- Reference arms, reported with plain 95% intervals, deciding nothing: `gaussian_1aee267` (round 1's
  selected setting), `openms_hires` (pyOpenMS PeakPickerHiRes at its defaults), and `cwt_paper`
  (CantWaiT as French et al. 2015 ran it; its grid is tuned like any other).
- New pickers (from rawbridge `rb/picker-*`): each picker's grid is committed here, status `tuning`,
  before it touches tuning data. On tuning data the setting with the most PSMs wins; a tie goes to more
  peptides, then to the picker's untuned defaults. That one setting is committed with status `fixed`
  before the held-out run. At most two new pickers per family go to held-out data.

MS1 and MS2 are both picked (`msLevel=1-`).

## Search

Sage Plus, one fixed binary per round, recorded by sha256 in each receipt. Tryptic, 2 missed
cleavages, length 7 to 50, carbamidomethyl C fixed, oxidised M variable (at most 2), b and y ions,
isotope errors -1 to 3, deisotoping on, decoys generated. Precursor and first-pass fragment tolerances
per dataset in `datasets.json`. LFQ on for the PXD028735 datasets.

Entrapment: the Arabidopsis thaliana reviewed proteome is added to every search database as targets
(with their decoys). None of the samples contains Arabidopsis.

Fragment tolerance per arm, fixed now: a first pass at the dataset's fragment tolerance; then
`max(5 ppm, ceil(4 x 1.4826 x MAD))` of the matched fragment errors of the first pass's 1% FDR PSMs,
capped at the first-pass tolerance; then the second pass. Both passes are reported; the adoption rule
uses the second, because a fixed wide tolerance hides a better m/z.

The Synapt XS precursor tolerance is set the same way from the `local_maximum` first pass (a 200 ppm
search, then `max(10, ceil(4 x 1.4826 x MAD))` of the precursor errors), and committed before any
other arm runs on it.

## Measures

1. Target PSMs (rank 1, spectrum q <= 0.01) and target peptides (peptide q <= 0.01), summed over the
   dataset's files.
2. Entrapment false discovery proportion at 1% FDR, combined estimate
   `FDP = N_e (1 + 1/r) / (N_t + N_e)`, with `r` the ratio of entrapment to sample target peptides in
   the database.
3. Fragment m/z error of matched fragments in 1% FDR PSMs: median and MAD (ppm).
4. LFQ ratio error (PXD028735): per protein, log2(A/B) of the summed intensities; per species, the
   median absolute deviation from the expected log2 ratio; the error is the mean over the three species.
5. Intensity CV of shared peptides between replicate runs of the same condition.
6. Peaks per spectrum, mzML size, Sage search time.
7. Conversion CPU per spectrum and peak memory, in an `ajs` job with `exclusive=true` and its `clocks`
   receipt, one file per family.
8. Synthetic spectra (simulator committed before it runs; seeds 1 to 100 tune, 1001 to 1100 report):
   recall, false peaks per spectrum, m/z bias and spread, intensity error. Reported, decides nothing.

## Statistics

Differences from each comparator are paired: both arms hold the same spectra (`summarize.py` stops
otherwise). Their standard error comes from 2,000 bootstrap samples of MS2 spectra, stratified by file,
with the 1% threshold re-estimated in each sample; for fragment error, over PSMs; for LFQ, over
proteins. Per-file differences are also reported.

Multiple comparisons: the adoption tests are counted now. Two new pickers per family, against one
comparator (SCIEX, Waters, Bruker) or two (Orbitrap), with two non-inferiority tests (PSMs, peptides)
and two or three superiority tests (PSMs, fragment MAD, and LFQ where ratios are known): 10 + 8 + 8 +
16 = 42 one-sided tests. Each uses Bonferroni at 0.05 / 42: the interval is the difference plus or
minus 3.04 bootstrap standard errors. The 42 stay the divisor even if fewer tests run.

Power: from round 1, one file's PSM difference has a bootstrap SE of about 30 to 60 PSMs (0.1 to 0.15%
of the count), so after correction the smallest detectable PSM gain is about 0.45 to 0.7% per file and
0.25 to 0.3% over six files. Smaller gains are not claimed.

## Adoption rule (approved by Ty, 2026-12-21)

A new picker is adopted for a family only if all four hold on that family's held-out data, against
each comparator:

1. Non-inferior: the lower bound of the corrected interval of the PSM difference and of the peptide
   difference is above -0.5% of the comparator's count, on every held-out dataset of the family;
2. Better on at least one of: PSMs (corrected interval above zero); fragment m/z MAD (at least 20%
   lower and the corrected interval below zero); LFQ ratio error (corrected interval below zero);
3. Entrapment FDP no more than 0.5 percentage points above the comparator's;
4. Conversion CPU per spectrum at most twice `local_maximum`'s (`localmax-fast`).

A picker adopted for one family is not adopted for another without that family's held-out data.
Negative results are reported in the same form as positive ones.

## Changes to the protocol

- 2026-12-22, before any arm ran: `protocol.json` lacked the `search` block that "Search" above
  describes; it is round 1's block, as this page says. No other change.
- 2026-12-22: grid of the first new picker, `segment` (rawbridge 773b7c4e): `merge` 0, 0.5, 1;
  `snr` 0, 2; `minSamples` 1, 3; intensity apex (12 settings; untuned defaults merge 1, snr 0,
  minSamples 1). Disclosed: before this grid was committed, `segment` was run on 300 spectra of two
  tuning files (TripleTOF 6600 A Alpha 01, QE 01A; index 30000 to 30299 and 33000 to 33299) to check
  peak counts and m/z against stored centroids. No search was run and no held-out file was touched.
- 2026-12-22: `segment` settings fixed per family from tuning data, before any held-out run of a new
  picker (most PSMs at 1% FDR on the family's tuning set):

  | Family | merge | snr | minSamples | Tuning PSMs | Next best |
  |---|---|---|---|---|---|
  | SCIEX TOF (`sciex6600_tuning`) | 0.5 | 0 | 1 | 76,146 | 76,110 (merge 0) |
  | Waters TOF (`xevo_tuning`) | 1 | 2 | 1 | 1,780 | 1,779 (two settings) |
  | Orbitrap (`qe_tuning`) | 0.5 | 0 | 3 | 65,684 | 65,684 (merge 0; tie, see below) |

  Orbitrap tie: merge 0 and merge 0.5 (snr 0, minSamples 3) both gave 65,684 PSMs and 31,360
  peptides; the rule's last tie-break, nearness to the untuned defaults, is read per parameter, and
  merge 0.5 is nearer the default merge 1. The selected setting of each family runs on that family's
  held-out data only (`selected_by_family`); the harness keeps every other setting off held-out data.
  `sage --batch-size 2` is used for held-out searches so that six files fit in memory.
- 2026-12-22: `synaptxs_heldout` cannot be read: rawbridge refuses both files (Waters reader, drift bins
  of function 1 scan 1 off the m/z grid; a reader gap, fix planned for rawbridge 0.1.1). The Waters
  family stays undecided until that fix; no other Waters set replaces it, and the other families go on
  without waiting. No new picker had run on it.
- 2026-12-22: the second-pass fragment tolerance rule is replaced, after tuning results had been seen
  and before any held-out result. The MAD rule penalised accurate arms: on `qe_tuning` stored centroids
  got 8 ppm and lost 568 PSMs against 20 ppm (lead's check, agent-teams
  `audits/picker-v2-tolerance-rule-2026-12-22.md`). New rule: per arm and family, the tolerance with
  the most PSMs on the family's tuning data from one grid for all arms (Orbitrap 5, 8, 10, 15, 20,
  30 ppm; TOF 10, 15, 20, 30, 40, 50 ppm), fixed in `fragment_tolerance_tuned` and used unchanged on
  held-out data. The dataset's common first-pass tolerance is searched as well and reported, and an
  adoption must hold in both. Tuned values and the tuning PSMs (tuned tolerance / common first pass):

  | Family | Arm | Tolerance | PSMs tuned | PSMs at first pass |
  |---|---|---|---|---|
  | Orbitrap | local_maximum | 20 | 65,548 | 65,548 (20) |
  | Orbitrap | stored_centroids | 15 | 66,110 | 66,054 |
  | Orbitrap | gaussian_1aee267 | 15 | 66,118 | 66,070 |
  | Orbitrap | segment 0.5/0/3 | 15 | 66,139 | 66,066 |
  | SCIEX TOF | local_maximum | 20 | 79,346 | 76,107 (50) |
  | SCIEX TOF | gaussian_1aee267 | 20 | 79,494 | 76,118 |
  | SCIEX TOF | segment 0.5/0/1 | 20 | 79,476 | 76,146 |
  | Waters TOF | local_maximum | 15 | 1,762 | 1,665 (50) |
  | Waters TOF | gaussian_1aee267 | 20 | 1,759 | 1,675 |
  | Waters TOF | segment 1/2/1 | 20 | 1,779 | 1,682 |

  `segment` and round 1's `gaussian` are level within noise on Orbitrap (the same three-point Gaussian
  at under 6 samples per FWHM) and on SCIEX TOF. On Waters TOF `segment` has a lower fragment MAD
  (3.02 against 3.54 ppm at the first pass) and fewer peaks (9,455 against 23,302 per MS2 spectrum).
  The `segment` settings were selected under the old rule's second pass; at the common first pass the
  Waters choice would have been merge 1, snr 0, minSamples 3 (1,691 against 1,682 PSMs, within one
  bootstrap SE). The selection stands as committed in c3b818a.
- 2026-12-22, before any arm ran on it: `synaptxs_heldout` reads with rawbridge rb/waters-drift-grid
  3dc753b2 (merged into rb/picker-segment a0fbbcfe). It is converted with
  `--combineIonMobilitySpectra`, one spectrum per scan as for the other datasets; without it every drift
  bin is a spectrum (about 12.4 million per run). Order: precursor tolerance from the `local_maximum`
  first pass (rule above), committed, then the arms at their tuned tolerances.
- 2026-12-22: Thermo padding points (rb/thermo-round4 54fab960) change the picked peak lists of the
  PXD001468 files, so `qe_tuning` is searched again for every arm on rawbridge 33cab54e (the picker
  branch with that fix), and the Orbitrap selection and tolerances are fixed again from those results
  before `qe_heldout` runs. No Orbitrap held-out run had started.
- 2026-12-22, replacing the entry above before any of its searches ran: the Thermo fix changes the
  picked peaks of `b1922` (one of the three `qe_tuning` files; 71,189 spectra, all MS levels) in
  25,670 binary-array lines for local maximum, 120 for `gaussian_1aee267` and 221 for `segment`.
  Stored centroids come from ProteoWizard and do not change. A change in 221 lines cannot decide
  between the 12 `segment` settings (merge 0 and 0.5 were tied already), so the committed setting
  (merge 0.5, snr 0, minSamples 3) stays, and only `local_maximum`, `gaussian_1aee267` and that
  setting are searched again over the Orbitrap tolerance grid on rawbridge 33cab54e. A tuned tolerance
  that changes is replaced by the new one before `qe_heldout` runs. No held-out result had been seen.
- 2026-12-23: `qe_heldout` and the Synapt XS searches use `sage --batch-size 1` (the SCIEX held-out
  searches used 2): two local maximum Q Exactive files did not fit in memory beside the index. On
  `xevo_tuning` local maximum, batch size 1, 2 and the default give the same PSMs at 1% FDR, spectrum
  for spectrum and score for score, in both passes (1,665 and 1,752). The QE tuned tolerances were
  unchanged by the Thermo fix: every grid point gave the same PSM count as before. No QE held-out
  result had been seen (the first attempt, ajs 7380, was killed for memory before its search).
- 2026-12-24: Synapt XS precursor tolerance set by the rule from the `local_maximum` search at 200 ppm
  (ajs 7689, LFQ off): 80,596 PSMs at 1% FDR, median error +0.43 ppm, MAD 4.22 ppm, so
  max(10, ceil(4 x 1.4826 x 4.22)) = 26 ppm. Committed before any other arm ran on the set. The
  dataset passes the 500-PSM floor.
