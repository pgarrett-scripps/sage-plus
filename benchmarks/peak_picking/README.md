# Peak picker benchmark

Does a different peak picker for profile MS2 spectra identify more peptides than the local maximum
picker? Each arm centroids the same vendor files with one picker, and Sage Plus searches the
resulting mzML. Nothing here is part of the shipped program.

This page and `protocol.json` were written before any arm was searched. Results go in a separate
section below, and a change to the protocol after that is listed there with its reason.

## Datasets

All three are public, data-dependent, tryptic, and have profile MS2 spectra.

| Dataset | Role | Accession | Instrument | Files | Precursor / fragment tolerance |
|---|---|---|---|---|---|
| `tripletof_three_species` | tuning | PXD028735 | SCIEX TripleTOF 6600 | 1 | 25 / 50 ppm |
| `qe_hek293` | held out | PXD001468 | Thermo Q Exactive | 1 | 10 / 20 ppm |
| `xevo_serum` | held out | PXD084819 | Waters Xevo G2-XS | 4 | 200 / 50 ppm |

They were chosen from instrument, sample and acquisition metadata, not from search results. Tuning
is on a time-of-flight instrument because that is where stored centroids are missing and the picker
matters. The held-out pair is one time-of-flight instrument from another vendor and one Orbitrap.
The Waters precursor tolerance is wide because the recorded precursor m/z is about 115 ppm high.

## Arms

- `local_maximum`: `peakPicking false`, ProteoWizard's local maximum picker as rawbridge runs it.
  The baseline.
- `stored_centroids`: the centroids the instrument software stored in the file. Only the Thermo
  file has them; SCIEX `.wiff` and Waters `.raw` do not. ProteoWizard reads them here.
- `gaussian`: the new picker, `peakPicking gaussian`, with a three-point Gaussian fit for m/z. Its
  grid is every combination of `snr` 0, 1, 3 (peaks below this multiple of the local median
  intensity are dropped), `valley` 0.5, 0.9, 1 (adjacent maxima merge when the minimum between them
  is above this fraction of the lower one) and `intensity` area or apex: 18 settings.

The whole grid runs on the tuning dataset, and `run.py` refuses to run it on held-out data. The
setting with the most PSMs there is selected; a tie goes to the one with more peptides, then to the
one nearest the untuned defaults (`snr=1 valley=0.9 intensity=area`). It is written to `selected`
with `"status": "fixed"` and committed, and then the held-out datasets run once.

## Measures

- Primary: target PSMs (rank 1, `spectrum_q` <= 0.01) and distinct target peptide sequences with
  modifications (`peptide_q` <= 0.01).
- The difference from `local_maximum` has a 95% interval from 1000 bootstrap samples of MS2 spectra,
  paired between arms, with the 1% threshold re-estimated in each sample. It covers sampling of
  spectra, not differences between LC-MS runs. The peptide interval ranks each peptide by its best
  PSM and does not repeat Sage Plus's picked target-decoy competition.
- Explanatory: peaks per spectrum, matched fragments per PSM, and the median and median absolute
  deviation of the fragment mass error.

`summarize.py` stops if two arms hold different spectra or precursor m/z values, if any spectrum is
still profile, or if a search wrote no PSMs.

## Adoption rule

Adopt a new picker only if both hold on the held-out datasets, against `local_maximum`:

1. neither PSMs nor peptides are lower on either dataset;
2. on at least one dataset the 95% interval for PSMs is entirely above zero.

The tuning result is reported and does not count. A held-out dataset with fewer than 500 PSMs for
`local_maximum` cannot decide anything and is replaced before a new picker is run on it.

## Changes to the protocol

- 2026-12-21, before any new picker was run: the tuning dataset was PXD069939 (human wound fluid,
  TripleTOF 5600+). With `local_maximum` it gave 957 PSMs and 570 peptides from 37,639 MS2 spectra,
  because most of its spectra are too weak to match (median base peak 42 counts). That is too few to
  rank 18 settings. It was replaced by PXD028735, a complex lysate, with the same tolerances. The
  TripleTOF 6600 run is used because rawbridge bd25247 refuses that project's TripleTOF 5600 files
  (instrument name not mapped).
- 2026-12-21, before any new picker was run: the Waters precursor tolerance went from 50 to 200 ppm.
  At 50 ppm the baseline gave 0 PSMs. A search with 0.6 Da gave 1,590, with a median precursor error
  of +115 ppm (2nd to 98th percentile -55 to +175) and fragment errors of a few ppm. The recorded
  precursor m/z is the cause; ProteoWizard writes the same values. The fragment tolerance is unchanged.

## Running

```shell
python3 benchmarks/peak_picking/run.py qe_hek293 local_maximum \
    --data ~/Data/public/rawbridge --data ~/Data \
    --fasta human=human_and_contaminants.fasta --fasta bovine=bos_taurus_reviewed.fasta \
    --fasta three_species=three_species.fasta \
    --msconvert /path/to/msconvert --sage /path/to/sage --out /path/to/results
benchmarks/peak_picking/summarize.py /path/to/results
uv run --with numpy --with pyarrow python -m unittest benchmarks/tests/test_peak_picking.py
```

Elapsed times are not a result here. A speed claim needs its own exclusive run.

## Baseline results (2026-12-21)

1% FDR, Sage Plus 16ddd78. These ran before any new picker.

| Dataset | Arm | MS2 spectra | PSMs | Peptides | Peaks per spectrum | Fragment error MAD (ppm) |
|---|---|---|---|---|---|---|
| `tripletof_three_species` | `local_maximum` | 57,895 | 38,373 | 19,920 | 7,236 | 8.8 |
| `qe_hek293` | `local_maximum` | 41,820 | 20,837 | 11,289 | 1,229 | 4.8 |
| `qe_hek293` | `stored_centroids` | 41,820 | 20,933 | 11,332 | 186 | 1.3 |
| `xevo_serum` | `local_maximum` | 4,124 | 1,731 | 444 | 31,808 | 4.4 |

On `qe_hek293`, stored centroids minus local maximum is +96 PSMs (95% interval +44 to +178) and +43
peptides (-3 to +53).

Peaks per spectrum are medians. The Q Exactive and Waters files were converted by rawbridge bd25247
and the TripleTOF file by 70d4c9b8, because bd25247 writes wrong m/z for it. The 70d4c9b8 reader
change is confined to SCIEX files.

## Tuning of `gaussian` (2026-12-21)

All 18 settings on `tripletof_three_species`, rawbridge 5555c46e, 1% FDR. Differences are from
`local_maximum` (38,373 PSMs, 19,920 peptides, 7,236 peaks per spectrum).

| snr | valley | intensity | PSMs | Difference | 95% interval | Peptides | Peaks per spectrum |
|---|---|---|---|---|---|---|---|
| 0 | 1 | apex | 38,360 | -13 | -85 to +63 | 19,925 | 2,959 |
| 0 | 0.9 | apex | 38,346 | -27 | -123 to +67 | 19,918 | 2,936 |
| 1 | 1 | apex | 38,312 | -61 | -143 to +12 | 19,910 | 2,553 |
| 1 | 0.9 | apex | 38,282 | -91 | -187 to +2 | 19,884 | 2,529 |
| 0 | 0.5 | apex | 38,261 | -112 | -245 to +16 | 19,922 | 2,760 |
| 0 | 1 | area | 38,216 | -157 | -272 to -27 | 19,876 | 2,959 |
| 1 | 1 | area | 38,170 | -203 | -321 to -84 | 19,839 | 2,553 |
| 0 | 0.9 | area | 38,158 | -215 | -340 to -93 | 19,837 | 2,936 |
| 1 | 0.9 | area | 38,120 | -253 | -369 to -126 | 19,803 | 2,529 |
| 1 | 0.5 | apex | 38,084 | -289 | -422 to -164 | 19,850 | 2,368 |
| 0 | 0.5 | area | 37,726 | -647 | -777 to -503 | 19,601 | 2,760 |
| 1 | 0.5 | area | 37,634 | -739 | -865 to -595 | 19,568 | 2,368 |
| 3 | 1 | apex | 37,278 | -1,095 | -1,202 to -981 | 19,385 | 232 |
| 3 | 1 | area | 37,213 | -1,160 | -1,288 to -1,044 | 19,271 | 232 |
| 3 | 0.9 | apex | 37,196 | -1,177 | -1,298 to -1,054 | 19,359 | 218 |
| 3 | 0.9 | area | 37,079 | -1,294 | -1,410 to -1,164 | 19,167 | 218 |
| 3 | 0.5 | apex | 36,629 | -1,744 | -1,892 to -1,608 | 19,045 | 159 |
| 3 | 0.5 | area | 36,303 | -2,070 | -2,208 to -1,927 | 18,823 | 159 |

Selected by the rule above: `snr=0 valley=1 intensity=apex`. No setting has more PSMs than
`local_maximum`; the selected one is 13 PSMs lower and its interval includes zero. It was fixed here
before `gaussian` was run on held-out data.

`local_maximum` was converted by rawbridge 70d4c9b8. On 200 consecutive MS2 spectra of one file from
each dataset, 5555c46e writes the same local maximum peaks.

## Held-out results and decision (2026-12-21)

`gaussian snr=0 valley=1 intensity=apex`, run once per dataset at the protocol in bf5f70a, against
`local_maximum`. Intervals are 95%.

| Dataset | PSMs | Difference | Peptides | Difference | Peaks per spectrum | Fragment error MAD (ppm) |
|---|---|---|---|---|---|---|
| `qe_hek293` | 20,939 | +102 (+43 to +164) | 11,331 | +42 (+1 to +56) | 186 | 1.3 |
| `xevo_serum` | 1,720 | -11 (-26 to +27) | 437 | -7 (-11 to +6) | 16,349 | 3.5 |

**Not adopted.** Condition 2 holds on `qe_hek293`. Condition 1 fails on `xevo_serum`, where both
counts are lower. Both Waters intervals include zero, so this is not evidence that the picker is
worse there; the rule asks for no lower count, and it was written before the result.

On `qe_hek293` the picker matches the stored centroids (20,933 PSMs, 11,332 peptides, 186 peaks per
spectrum), so it offers no gain where those can be read. These two datasets have now been seen: a
retuned picker, or a rule limited to one instrument type, needs new held-out data.
