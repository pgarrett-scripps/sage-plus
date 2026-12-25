# Can `vendor_config.peak_picking` be on by default?

Written on 2026-12-24, before any search of this comparison was run. The default itself is not changed here.

## What the setting changes

| Vendor run holds | Off (today) | On |
|---|---|---|
| profile MS2 | refused | centroided and searched |
| centroid MS2, profile MS1 | read; MS1 stays profile and LFQ sums profile points | MS1 centroided, MS2 unchanged |
| centroid spectra only | read | expected: the same spectra |

The first row can only gain. The second and third rows decide.

## Runs

Every local vendor run is opened with the reader and its spectra are counted by MS level and representation. Up to
four runs, or sets of replicates, with centroid MS2 and profile MS1 are searched with LFQ on, setting off and on:
proteomics runs first, replicates before single runs, different formats before a second of one format. If fewer
exist, fewer are searched and the result says so. One run with centroid spectra only is added per format where there is one.

## Rule

"On" is acceptable as the default when all of these hold.

1. Centroid spectra only: result files are byte-identical, off against on, for every format tested.
2. Centroid MS2 with profile MS1: PSMs and peptides at 1% FDR are equal. MS2 spectra are the same, so any
   difference must be explained, and a loss above 0.5% of the PSMs fails.
3. Precursors with an intensity in every run (target, q-value at most 1%): not more than 2% fewer.
4. Median CV over replicates, of the precursors quantified both ways: not more than 0.01 higher.
5. No run that is read today is refused, and none fails.

LFQ intensities themselves will differ (centroid intensity against summed profile points). That is reported as the
median and the spread of the ratio and does not decide.

Reading time is reported from one run each, on a shared machine, and does not decide unless "on" takes more than
three times as long.

If no run can test points 3 and 4 (no precursor at 1%, no replicates), the answer is "not shown", not "acceptable".

# Result (2026-12-24)

**By the letter of the rule: not shown. In substance: no difference found in any search result.** Points 1, 2 and 5 hold.
Points 3 and 4 ask for precursors at 1% FDR in LFQ, and the only usable pair has none, off or on. Its LFQ tables are
equal row for row, so no count or CV can differ at any threshold.

Not tested, because no such run was found: LFQ on a proteomics run with many profile MS1 spectra beside centroid MS2.

## How often it occurs

307 distinct local vendor runs, edited and synthetic copies left out, opened with rawbridge f644932b (headers of up to 2,000
evenly spaced spectra, all of them where MS1 had profile spectra). Thermo from the reader's count of the same day.

| Format | Centroid only | Profile MS2 (refused today) | Centroid MS2, profile MS1 | No MS2 or no MS1 | Not opened |
|---|---|---|---|---|---|
| Bruker BAF | 0 | 15 | **9** | 23 | - |
| Agilent | 8 | 10 | 0 | 7 | - |
| Waters | 4 | 17 | 0 | 0 | - |
| SCIEX | 0 | 28 | 0 | 10 | - |
| Shimadzu | 0 | 3 | 0 | 6 | - |
| timsTOF TDF / TSF (setting ignored) | 142 | 1 | 0 | 5 | - |
| all formats | | | | | 19 |
| Thermo (815 opened) | 810 | - | 5 with scans that have no stored centroids | - | 104 |

- BAF: in 7 of the 9 exactly one MS1 spectrum is profile. The other two, both plant metabolomics, have 89 of 4,826 and 137 of
  10,944.
- Thermo: ion trap files. In three (PXD000187, PXD000297, PXD000594) all are zoom scans, which LFQ leaves out. The LTQ Velos test
  file also has full MS1 and MS2 scans, and a one-scan test file an MS3 scan.
- 73 of the 307 have profile MS2 and are refused today; 72 of them (all but the TSF run) would be searched with "on".

## Searches, off against on

feat/rawbridge 9bfb561, LFQ on. Reading time: one run each on a shared machine, not for reporting.

| Run | Kind | PSMs / peptides, off = on | LFQ rows | PSM and LFQ tables | Reading, off / on |
|---|---|---|---|---|---|
| Agilent HepaRG, PXD028577 | centroid only | 21,762 / 13,081 | 21,359 | equal | 10.5 / 9.6 s |
| Q Exactive, PXD061934 | centroid only | 12,433 / 8,411 | 9,374 | equal | 1.5 / 1.7 s |
| Waters QC_LCMS2 (weak: 0 PSMs) | centroid only | 0 / 0 | 0 | equal | 0.1 s |
| Serum pair MSV000092141, MCg24-1 and -2, impact | 1 profile MS1 each of 5,334 and 5,157 | 1,815 / 670 | 2,122; 2,410 at 20 ppm | equal | 16.1 / 16.6 s |
| BAF MSV000101737 (aphid metabolomics) | 89 profile MS1 | 0 / 0 | 0 | equal | 3.2 / 4.1 s |
| Thermo PXD000594 | zoom scans | 0 / 0 | 0 | equal | 0.3 / 0.2 s |
| Thermo PXD000297 | zoom scans | 0 / 0 | 0 | equal | 0.2 / 0.1 s |

- QC tables and findings are byte-identical in all but the aphid run, where one QC column (the strongest polymer series in
  MS1, 0.001 against 0.007) differs.
- "Equal" is without the embedded configuration, which records the setting.
- Serum pair: MS1 is 11 ppm off, so it was searched again with a 20 ppm LFQ window (added after the first result). At both
  windows no precursor reaches 1% FDR (lowest q-value 2.0% at 20 ppm). CV over the pair, all targets: 0.809 off and on (644
  precursors). The names suggest a pair of replicates; the data set does not say so.
- The serum pair is not from the local collection. It was downloaded for this test, because none of the 9 local BAF runs is an
  LC proteomics run, and deleted afterwards.
- No centroid-only SCIEX, Shimadzu or BAF run was found, so point 1 is untested for these three.

## What a default of "on" would change

1. Runs with profile MS2 are searched instead of refused, with msconvert's local maximum picker.
2. Thermo files with scans that have no stored centroids get peaks for them, and the warning goes away. On the LTQ Velos file
   14 more MS2 spectra are searched.
3. `results.json` omits `vendor_config` unless it is set. A changed default would have to be recorded there.
