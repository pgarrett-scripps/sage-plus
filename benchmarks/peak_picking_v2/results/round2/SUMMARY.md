# Peak picking round 2: summary and advice (sageplus-picker, 2026-12-24)

**Answer: keep local maximum as the default for every family tested. If one open picker is kept beside
it, keep `gaussian` (round 1) and not `segment`.** All three held-out verdicts are "keep" under the
committed protocol (sage-plus bench/picker-v2, protocol 3bcb1a5 plus logged changes; results and
scripts in `benchmarks/peak_picking_v2/results/round2/`).

## What to use, by instrument family

PSM differences are against local maximum at 1% FDR on held-out runs, with Bonferroni intervals
(z = 3.04). CPU is `segment`'s conversion CPU relative to local maximum, from exclusive ajs jobs.

| Family | Use | Gain over local maximum (PSMs) | CPU | Fragment tolerance effect | Evidence |
|---|---|---|---|---|---|
| SCIEX TOF | local maximum | at 20 ppm: `gaussian` +506 (+0.22%, +189 to +823), `segment` +590 (+0.25%, +219 to +962); at 50 ppm: none (`segment` +18, -299 to +335) | 0.74x | local maximum 50 to 20 ppm: +9,472 (+4.2%, +8,987 to +9,957) | PXD028735 TripleTOF 6600, 6 runs |
| Orbitrap (Q Exactive) | stored centroids when the file has them; else `gaussian` | stored +1,620 (+1.24%, +1,266 to +1,974); `gaussian` +1,636 (+1.25%, +1,283 to +1,989); `segment` +1,628 (+1.24%, +1,273 to +1,983) | 0.88x | stored centroids 15 vs 20 ppm: -7 (-288 to +274), none | PXD001468, 6 runs |
| Waters TOF (Synapt XS) | local maximum | `segment` loses at every shared tolerance: -1.1% to -2.9% (50 ppm: -2,400, -2,691 to -2,109). `gaussian`, exploratory: +0.3% to +1.5% (15 ppm: +1,189, +800 to +1,578) | 0.95x | local maximum 15 vs 50 ppm: -4,355 (-5.3%); 30 vs 50 ppm: +2,067 (+2.5%) | PXD028735 Synapt XS, 2 runs |

1. `gaussian` and `segment` are level on Q Exactive and TripleTOF (within 100 PSMs, inside each other's
   intervals). On Synapt XS `segment` is worse at every tolerance and `gaussian` is not. `gaussian` is
   the simpler of the two, so it is the one to keep.
2. On Q Exactive the gain is m/z accuracy (fragment MAD 4.83 to 1.33 ppm); stored centroids already
   give it.
3. On TOF data the fragment tolerance moves PSMs 2 to 16 times more than the picker does.
4. The Waters "tuned gain" for `segment` (+3,509) was a tolerance artefact, now shown: with both arms at
   the same tolerance (15, 20, 30 or 50 ppm) `segment` is always lower. These shared-tolerance searches
   were made after the decision and are exploratory.
5. Tuning on one Waters instrument (Xevo G2-XS) did not carry to another (Synapt XS): neither the
   tolerance (15 ppm, 5.3% worse than 50) nor `segment`'s noise setting.

## What was NOT tested

- Agilent, Bruker BAF, Shimadzu, timsTOF profile data.
- Ion trap (low resolution) MS2, Orbitrap Astral, Exploris or other newer Orbitraps.
- Newer SCIEX (ZenoTOF 7600) and SCIEX data other than TripleTOF 6600.
- Waters instruments other than Synapt XS (held out) and Xevo G2-XS (tuning); Waters MSe/DIA.
- Waters LFQ ratio error: one run per condition, so no ratio could be measured.
- DIA data, metabolomics, top-down, and any data other than tryptic DDA.

## Recommendations (each is Ty's decision)

1. **rawbridge default picker:** keep local maximum (ProteoWizard-compatible). The data give no case
   to change it.
2. **Open picker:** keep `peakPicking gaussian` as the opt-in open picker; do not land `segment`
   (rb/picker-segment stays a branch).
3. **Thermo advice in the docs:** read stored centroids (`peakPicking vendor`) where the file has them;
   use `gaussian` for profile-only Orbitrap data.
4. **sage-plus defaults:** no change from this benchmark. Add one line to the TOF advice: fragment
   tolerance matters more than the picker on TOF data, so tune it per instrument (TripleTOF 6600:
   20 ppm, chosen on the tuning runs; Synapt XS: 30 ppm best of 15/20/30/50).
