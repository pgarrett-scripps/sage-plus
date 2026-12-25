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
