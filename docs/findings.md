# Findings

Every search writes `findings.json` next to `run-summary.json`: judgements about the finished
run, each with the number it measured, the threshold, the evidence in the output files and, where
the fix is a configuration change, a JSON Patch for it. `run-summary.json` gets a `findings` block
with the counts and codes, so the summary itself says whether to look.

The checks only read what the run wrote. They never change a search and never change another
output: with findings on (the default) the run adds `findings.json`, writes `run-summary.json`
as `schema_version` 10 (version 9 plus the `findings` block), and lists the new file in
`output_paths`; every other file is byte-identical. `"findings": false` in the configuration
turns them off and writes the version 9 summary. If the checks themselves fail (a table cannot be
read back from an object store, say), the run logs a warning and finishes as with findings off.

`sage diagnose <output_directory>` runs the same checks on any existing local output directory,
including runs made before findings existed, and writes `findings.json` there (`--output PATH`
writes elsewhere, `--output -` to stdout). On a run's own directory it reproduces the run's
`findings.json` exactly: both read the same written files (the QC tables, `results.sage.parquet`,
and the FASTA at the URL the run recorded) through the same code.

Schema: [`schemas/findings.v1.schema.json`](../schemas/findings.v1.schema.json).

## For an agent

1. Read `run-summary.json` `findings` first. Any `error`: stop; the results are not usable as
   they are.
2. Read `findings.json` (most severe first). For a `warning`, apply `suggested_change` with any
   JSON Patch tool to the run's configuration (`run-summary.json`
   `/provenance/metadata/config`), search again, and compare the counts.
3. A missing finding means nothing unless its code is in `checks_run`. `checks_skipped` says why
   a check did not run (a missing table, too few PSMs, a Da tolerance).
4. Never compare two runs' counts without comparing their `provenance.metadata.config`.
5. `info` findings belong in a report, not in a rerun.

## Fields

| Field | Meaning |
| --- | --- |
| `code` | `SP-<AREA>-<NNN>`, stable forever; a code never changes meaning, it is retired and replaced |
| `severity` | `error` (results wrong or empty), `warning` (probably biased; act before using them), `info` (worth knowing) |
| `message` | What was found, with the numbers |
| `scope` | `{"kind": "run"}` or `{"kind": "file", "file", "file_id"}`; `file_id` is the file's position in `qc.tsv` |
| `measured` | `{name, value, unit}`: the number judged; `null` for a fact (a configuration, a run warning) |
| `threshold` | `{op, value, basis}`; `basis` says where the cut came from |
| `confidence` | The check's precision on its validation searches, (TP + 1) / (TP + FP + 2); in-sample (the thresholds were cut on the same searches), not a held-out rate; `null` for facts and for checks with no detection |
| `evidence` | Paths in the output directory, with a JSON pointer or a TSV row key and columns; never a copy of the data |
| `suggested_change` | RFC 6902 JSON Patch against `/provenance/metadata/config`; empty when the fix is not a configuration change |
| `requires_rerun` | Whether applying the change means searching again |

### Severity and confidence

A threshold check ships at `warning` only once it is validated: planted-problem searches give its
detection rate, clean runs its false-alarm rate and its threshold (see [Validation](#validation)).
A check that caught at least 80% of its planted problems in at least two datasets with no false
alarm reports `warning`; one that did not (too few datasets, a low detection rate, or no detection
at all) reports `info`. `confidence` is the rule-of-succession estimate of the check's precision,
(TP + 1) / (TP + FP + 2) over the validation units, so a handful of clean separations does not
claim certainty. It is in-sample: measured on the searches the thresholds were cut from; it is `null` for a check with no detection. Findings that are facts keep their
severity and have no confidence: a file with no MS2 spectra is an `error`, the three run warnings
keep theirs, and SP-DB-001 (a configuration fact) is `info`.

Run-relative checks compare each file with the run's other files by a robust z-score: the distance
from the run's median in scaled median absolute deviations, with the spread floored at 10% of the
median so that replicates that agree closely do not turn a trivial difference into a large score.
They need at least 4 files; with fewer, only the absolute part of the check applies.

## Codes

### SP-ID-000

**The database has no decoys, so no FDR was estimated.** Error. The run warning
`database_without_decoys`, unchanged in meaning. Evidence: `run-summary.json` `/warnings/<n>`.
Fix: `generate_decoys: true` (patch given).

### SP-ID-003

**The rescoring model fell back to a simpler score.** Warning. The run warning
`discriminant_model_fallback`, unchanged in meaning: the linear discriminant could not be fitted
(typically too few PSMs), so q-values come from a fallback score. Evidence: `/warnings/<n>`. Fix:
none in the configuration; more spectra or a larger search space.

### SP-CON-001

**Polymer ions take a large share of the MS1 signal.** Warning. The run warning
`polymer_contamination` (a polymer ladder above 5% of the MS1 total ion current), unchanged in
meaning. Evidence: `/warnings/<n>`, `run-summary.json` `/qc/polymers`. Fix: sample clean-up; not a
configuration change.

### SP-IO-001

**A file is empty or failed.** A file with no MS2 spectra is an `error` (a fact, no confidence). A
file whose MS2 spectra, MS1 total ion current or PSMs are more than 4 robust standard deviations
below the run's other files, or whose PSMs are below 1% of the run's median, is `info`
(confidence 0.88): it caught all 6 planted failed files, but only in one dataset. Empty files are
left out of the reference the others are compared with; a file with MS2 spectra but no PSMs is
judged here against the others and by SP-ID-002. A file whose MS1 spectra were not read
(`ms1_read` 0: a .raw file without the polymer check, a .d file without LFQ) is not compared on
MS1 total ion current. Evidence: `qc.tsv` row of the file
(`ms2_spectra`, `ms1_tic`, `psms`). Fix: check the acquisition (a blank, a failed injection) and
leave the file out. A file Sage cannot read stops the run before any output is written, so it
never appears here.

### SP-IO-002

**A stretch of the gradient lost its MS2 spectra.** A retention-time bin inside the file's MS2
range (between its first and last bin with at least 10% of the file's median identified MS2
spectra per bin, or of its acquired MS2 spectra in a `qc.gradient.tsv` without identifications;
never the file's first or last bin) holding under 0.25 of the file's typical (median) acquired MS2
spectra per bin in that range, with a bin above that cut somewhere before it and somewhere after
it in the range. Identified spectra bound the range because the instrument keeps acquiring MS2
spectra of noise before peptides elute and during the wash; the bracket keeps a slow ramp-up or
ramp-down from counting as a dip. A spray failure that lasts to the end of the run is therefore
not reported here. `info` (confidence 0.75): it catches an outage that covers most of a bin
(2 of 4 planted, none falsely), not one split across two bins. Evidence: `qc.gradient.tsv` rows of
the file (`bin`, `ms2_acquired`). Fix: check the spray and the LC; not a configuration change.

### SP-IO-005

**Narrow MS1 scans were left out.** A file held selected ion monitoring (SIM) or zoom MS1 scans:
named by their spectrum type (`MS:1000582` SIM spectrum, `MS:1000497` zoom scan) or Thermo filter
(`SIM`, `Z`), or, when neither names them, with a scan window under 0.25 of the file's widest
full-scan MS1 window. Their peaks are not comparable with a full scan's (one narrow range, its own
injection time), so they were left out of quantification, MS1 quality control and DIA. Only a file that also has
full MS1 scans loses them: one whose MS1 is all SIM (WiSIM-DIA) or all zoom keeps them and gets no
finding. BoxCar box scans (`SIM msx`) are left out; the interleaved full scans are kept. A fact:
`info`, no confidence. Evidence: `run-summary.json` `/excluded_ms1_scans/files/<n>`. Fix: none
needed; it says why the file's MS1 counts differ from its scan count.

### SP-IO-007

**Spectra could not be read and were left out.** The reader could not decode some of a file's
spectra and left them out of the search, quantification and quality control; the run went on.
The Bruker TDF reader does this (a frame that fails to decompress, a precursor whose frames
cannot be read), and so do the readers rawbridge provides (Thermo, Waters, SCIEX, Agilent, Bruker
BAF, Shimadzu: a scan that fails to decode); the mzML, mzMLb and MGF readers stop the run on an
unreadable spectrum. The log names the first reason, and `read_report.failures` beside it counts
each kind for a file rawbridge read. A fact: `warning`, no confidence. Evidence: `run-summary.json`
`/qc/acquisition/files/<n>/unreadable_spectra` (`ms1`, `ms2`). Fix: none in the configuration;
check the file (an incomplete copy, a damaged acquisition).

### SP-MASS-001

**The precursor window clips real mass errors.** The precursor error the confident PSMs need
(`recommended_tolerances.precursor.required_ppm`) reaches 1.25 times the configured
`precursor_tol` on its narrower side, so real matches beyond the window are lost. Only for ppm
tolerances; skipped for Da and for a window that does not straddle 0 ppm. Skipped for a
wide-window (DIA) search and when every file is a DIA acquisition searched as DDA (see SP-ID-002):
there a precursor error is the distance from the isolation window's centre, not a mass error, and
widening `precursor_tol` fixes nothing. When only some files are, the run's estimate mixes in
those distances: the finding still reports, names them and gives no patch.
`warning` (confidence 0.8). Evidence:
`/recommended_tolerances/precursor`, `/provenance/metadata/config/precursor_tol`. Fix: a symmetric
window of the recommended width (patch given).

### SP-MASS-002

**Masses are systematically offset.** The precursor or fragment errors of the confident PSMs are
centred more than 1.5 times max(2 ppm, half their spread) from zero. Precursor errors are not
judged when SP-MASS-001 skips for a wide-window search or an all-DIA run. `warning` (confidence 0.75);
`info` when `mass_recalibration` is already on, which corrects the offset during the search.
Evidence: `/recommended_tolerances/precursor` or `/fragment`. Fix: `mass_recalibration: "auto"`
(patch given when it is off).

### SP-DIG-001

**Digestion looks incomplete.** More than 50% of a file's confident peptides have a missed
cleavage, or its share is more than 3 robust standard deviations above the run's other files.
A cleavage site whose residue carries a variable modification in the identified peptidoform is
not counted as missed (`digestion.tsv`, `qc.tsv` and `/qc/digestion` count the same way): the
protease does not cut after Gly-Gly, acetyl or methyl on lysine, or after citrulline, so a diGly
enrichment is not under-digestion. A static modification (TMT, carbamidomethyl) and an isotope
label do not block, since they sit on every such residue, cut or not. A sequence identified in
several peptidoforms counts its fewest missed cleavages.
Files with fewer than 100 confident peptides are not judged. `info`, confidence null: under-
digestion cannot be planted in silico, so the check has a false-alarm rate (none in 53 clean files)
but no measured detection; the clean ETD run reaches 44.5%. Evidence: `digestion.tsv` row,
`/qc/digestion/files/<n>`. Fix: the digestion protocol; a configuration with more
`missed_cleavages` recovers the peptides but not the quantification.

### SP-ID-001

**The FDR estimate rests on few decoys.** Fewer than 20 rank-1 decoy PSMs at 1% spectrum
q-value among the PSMs reported in `results.sage.parquet` (so an `output_filter.psm_q_value` below
0.01 caps the count), or fewer than 50 decoy peptides passing 1% (`digestion` total). With so few decoys the
q-values move in coarse steps and the true error rate at 1% is uncertain. The cuts are a
convention, not cut from data. Skipped when the database had no decoys at all (SP-ID-000);
decoys supplied in the FASTA with `generate_decoys: false` are judged.
`warning` (confidence 0.83). Evidence: `results.sage.parquet` (`is_decoy`, `rank`, `spectrum_q`),
`/qc/digestion/total`. Fix: more data, or report at a level the decoys support; not a
configuration change.

### SP-DB-001

**No contaminant proteins were searched.** No `database.contaminant_fasta` was set and the FASTA
has no contaminant or keratin entries (accessions with `Cont_`, `CON__` or `contam`, or UniProt
keratin entries `K1C*`/`K2C*`), so keratin, trypsin and serum proteins in the sample are matched
to the sample's own proteins or left unexplained. A configuration fact: `info`, no confidence.
The FASTA is streamed from the URL the run recorded; skipped when it cannot be read (a search of
a peptide list has none). A human UniProt reference proteome of unreviewed entries
has no `K1C`/`K2C` keratin names and fires it. Evidence: `/provenance/metadata/config/database`.
Fix: add a contaminant FASTA (patch gives `assets/contaminants/universal-contaminants.fasta` from
this repository).

### SP-MOD-001

**Cysteine-containing peptides are depleted.** Cysteine is under-represented in a file's
confident peptides by log2 ratio below -1 against the identified proteins, with at least 200
cysteines expected among the residues the file identified (its expected fraction times its
observed residues). The message names the fixed cysteine modification searched, incomplete
alkylation, and reagents that do not add +57.021 Da (acrylamide +71.037, N-ethylmaleimide
+125.048, MMTS +45.988, iodoacetic acid +58.005, or none). `warning` (confidence 0.98). Evidence:
`qc.composition.tsv` row (`residue` C; the run-level `total` rows are not judged). Fix: search C
+57.021 as a variable modification to see the share, then the alkylation that was used.

### SP-MOD-002

**A residue is depleted; a modification is probably not searched.** A residue other than C is
under-represented by log2 ratio below -1.2 with at least 500 residues expected among those
identified. The message names a likely cause: M oxidation or iodine-reagent alkylation, K
carbamylation or a label, N/Q deamidation, S/T/Y phosphorylation. A patch adds the variable
modification (M +15.994915, K +43.005814, N and Q +0.984016) when that mass is not already
searched on the residue, in the style the configuration uses (a named entry such as `Oxidation`
when its modifications are named, a mass on the residue otherwise). `info`, confidence null: clean files reach -0.78 (W), and leaving M
oxidation out of the search moved M only from -0.50 to -0.55 in these data, so no planted problem
was detected; it is meant for heavy chemical artefacts (an iodine reagent can deplete M more than
9-fold). Evidence: `qc.composition.tsv` row. Fix: search the modification.

### SP-MOD-007

**Gly-Gly sites look like over-alkylation.** When Gly-Gly on K (+114.0429) is searched, the
distinct Gly-Gly sites in the confident PSMs are counted, each once however many PSMs and
peptidoforms show it, and the share with it on the peptide's first residue reported when it reaches
50% (at least 30 sites). A site is the modified K's position in the first protein the peptide
maps to (`protein_sites`), so peptides of one site that end at different residues count it once;
a results table without `protein_sites` falls back to the protein and the K with up to six
residues after it. A site is on the first residue when every peptide that shows it has it there. Two carbamidomethyl groups on a peptide's N-terminal amine are
isobaric with Gly-Gly (both C4H6N2O2), so over-alkylation by iodoacetamide is read as Gly-Gly on an
N-terminal K, while genuine Gly-Gly blocks trypsin at its K and so mostly sits inside the peptide
(a first-residue K needs a cleavage just before it, which happens but rarely dominates). Mass cannot separate them; only the site pattern is judged, and the message says
"consistent with". A Gly-Gly given by name is recognized by its recorded mass. The cut is a
convention: `info`, no confidence. Evidence: the results table (`peptide`). Fix: none from the
configuration; check the alkylation step (iodoacetamide amount, time, temperature).

### SP-MOD-009

**A modification's PSMs show a shifted or second mass population.** For each variable modification
written in the confident PSMs' peptides (per site and label) with at least 50 PSMs, its precursor
mass errors are compared with the run's confident PSMs without variable modifications (at least
50). Static modifications are written into every peptide they apply to, so they belong to the
reference and are not judged; a TMT or iTRAQ run keeps its reference. Each file's errors are
first centred on its own reference PSMs, so files with different offsets do not look like two
populations; a file with fewer than 20 reference PSMs is left out. Reported: (a) a median shifted
by more than the reference's robust spread (1.4826 x MAD, at least 1 ppm); (b) two populations,
when a two-component Gaussian mixture fits better than one by a BIC of 10, the smaller component
holds at least 10% and the components are separated (Ashman's D above 2), and the reference does
not show the same two populations (a lock mass lost for part of the run splits every PSM, not one
modification's). Mixtures are fitted to at most 5,000 errors (a random sample from a fixed seed), stopping when the
fit stops improving. The second population's signed offset (observed minus calculated) is put in
Da from its own PSMs' masses and matched, within twice its spread (at least 0.002 Da), against a
short table of near-isobaric confusions: the unmodified peptide's 13C peak called deamidated
(+0.0193 Da); trimethylation called acetylation, or K called Q (+0.0364 Da), and the reverse
(-0.0364 Da); phosphorylation called sulfation (+0.0095 Da), and the reverse (-0.0095 Da). A whole
13C isotope is not listed: a closed search already removes isotope errors from `precursor_ppm`.
The message says "consistent with", never "is". Skipped with a reason when no variable
modification or too few reference PSMs reach 50. The cuts are conventions: `info`, no confidence.
Evidence: the results table (`peptide`, `precursor_ppm`, `expmass`). Fix: none from the
configuration; check the named explanation, for example whether the isotope error setting lets an
unmodified peptide's 13C peak be matched as deamidated.

### SP-ID-002

**Few MS2 spectra were identified.** Below 10% of a file's MS2 spectra identified at 1% FDR, or
more than 3 robust standard deviations below the run's other files. The message names the likely
causes from the run's other findings (SP-MASS-001, SP-MASS-002, SP-MASS-005, SP-MASS-007,
SP-MOD-001, SP-MOD-002, SP-IO-002, SP-IO-007), or, when none fired, the database (species), the
enzyme and the instrument settings.

Two acquisitions are judged differently, from `run-summary.json` `/qc/acquisition/files/<n>`
(`ms2_precursors`: distinct precursors, selected m/z and charge; `ms2_with_charge`: MS2 spectra
whose precursor states a charge). A file with 20 or more MS2 spectra per distinct precursor and
fewer than half of them with a charge cycles through a few isolation windows: a DIA acquisition
searched as DDA, which the message names first, with `wide_window` or the DIA mode as the fix.
Repeated targeted scans (PRM) state their charge and are not called DIA. Any other file with 1.5
or more MS2 spectra per distinct precursor repeats its precursors (a timsTOF conversion that keeps
every repeat of a PASEF precursor, several activations of one precursor, repeated targeted
scans): its distinct identified precursors (confident PSMs with distinct observed precursor
masses) are counted against its distinct precursors. A converted timsTOF file identifying 9.8% of
its spectra so identifies about a quarter of its precursors, as the same acquisition read from
the `.d` does (24.7%). Summaries written before the counts existed, and runs whose results table
cannot be read, are judged on spectra.

A file that identified nothing (`ms2_identified` 0) is a fact, not a threshold: a `warning` (the
file contributes nothing to the results), and an `error` when no file of the run identified
anything (the results are empty); this holds for wide-window searches too. A low rate above zero
is not judged for wide-window (DIA) searches. Files with no MS2 at all are SP-IO-001's. Any
other low rate is `info` (confidence 0.94): it caught every file searched against the wrong
species but not a wrong enzyme (tryptic data searched as Arg-C kept 13% identified; clean files go
as low as 16.7%). Evidence: `qc.tsv` row (`ms2_identified_pct`). Fix: the named cause.

### SP-MASS-005

**The fragment tolerance does not fit the mass analyzer.** MS2 spectra were recorded by an ion
trap and searched with a ppm fragment window under 100 ppm (ion-trap fragment m/z
errors are tenths of a Da, 300 ppm at m/z 1000), or by an Orbitrap, Astral or TOF analyzer and
searched with a Da window of 0.1 Da or more (they measure fragments to about 20 ppm). Read from
`run-summary.json` `qc.acquisition` (MS2 spectra by analyzer, counted when the file is read; MS3
reporter scans are not counted) and the configured `fragment_tol`; one finding for the run lists
the files. Spectra of an `other` analyzer or one the file does not state are not judged,
and summaries written before `qc.acquisition` existed skip the check. The cuts are conventions,
not cut from data, and the check is not validated: `info`, no confidence. Evidence:
`/qc/acquisition/files`, `/provenance/metadata/config/fragment_tol`. Fix: `fragment_tol`
`{"da": [-0.5, 0.5]}` for ion-trap MS2 or `{"ppm": [-20, 20]}` for accurate MS2; when one run
mixes both, no patch is given, since one window cannot suit both: search them separately.

### SP-MASS-007

**The fragment window clips real mass errors.** The fragment error the confident PSMs need
(`recommended_tolerances.fragment.required_ppm`) reaches twice the configured `fragment_tol` on
its narrower side, so real fragment matches beyond the window are lost, and with them PSMs. The
fragment twin of SP-MASS-001, at a higher multiple: clean timsTOF runs need up to 1.69 times a
+-20 ppm window (their fragment m/z carries an offset), while the same timsTOF file searched at
+-8 ppm needs 2.31 times it and loses 11.6% of its PSMs. Only for ppm tolerances; skipped for Da,
for a window that does not straddle 0 ppm, and below 500 confident PSMs. Not validated: `info`,
no confidence. Evidence: `/recommended_tolerances/fragment`,
`/provenance/metadata/config/fragment_tol`. Fix: a symmetric window of the recommended width
(patch given); a rerun.

### SP-MASS-006

**The precursor mass error drifts within a file.** The confident PSMs of a file (rank 1, target,
spectrum q-value <= 0.01) are split into 10 retention-time bins of equal count, and the median
precursor mass error of each bin is taken. The finding reports when those medians span at least 3
ppm and at least 6 standard errors of a bin median (1.2533 x the robust spread within bins /
sqrt(PSMs per bin)); ten bins of pure noise span about 3 standard errors, so noise alone does not
fire it. With `mass_recalibration` on, the corrected error (`calibrated_precursor_ppm`) is judged,
so a drift the search already removed is not reported. The message says whether the medians follow
a linear trend (least-squares R^2 of at least 0.5, with its slope in ppm per minute) or not (steps
or a curve). A drift is not corrected by one offset, so PSMs near the window edges at one end of
the gradient are lost or score lower. Judged only for files with at least 200 confident PSMs (20
per bin). Conventions, not cut from data: `info`, no confidence. Evidence: the results table
(`rt` and the error judged) for the file. Fix: for a linear trend with `mass_recalibration` `"off"`
or `"static"`, the patch sets `"linear"`; a rerun. A drift that is not linear gets no patch.

### SP-ID-007

**Co-isolated precursors were not searched.** With `chimera` off, a file is reported when 30% or
more of its judged MS2 spectra have an isolation purity below 75%: another ion carries at least a
quarter of the MS1 intensity in the isolation window, so the spectrum holds fragments of two
peptides and only one is searched. Purity is measured when the file is read and recorded in
`run-summary.json` `qc.acquisition.files[].isolation`: for each MS2 spectrum with a charge and an
isolation window (placed around its isolation target, which may sit an isotope or more from
the selected m/z; around the selected m/z when the file gives no target), the intensity of the
precursor's isotopes (-1 to
+4, within 20 ppm) over all MS1 intensity in the window, in the MS1 spectrum before it; the
monoisotopic peak must be present. Only MS1 from an Orbitrap, Astral or TOF analyzer without ion
mobility is used (an ion trap does not resolve the isotopes; MS1 summed over mobility is not what
was isolated), so timsTOF `.d` runs are not judged. Isolation windows wider than 4 m/z are not judged (DIA, not
DDA), and the check is skipped in a DIA search (`wide_window`, or a `dia.mode` other than `off`),
whose windows hold many precursors by design. Needs 500 judged MS2 spectra per file; skipped
when no file's purity was measured. Conventions: `info`, no confidence. Evidence:
`/qc/acquisition/files`. Fix: `chimera: true`; a rerun.

### SP-ID-008
**Rows of the results table are not identifications.** `results.sage.parquet` (or `.tsv`) holds
every reported PSM: all ranks (`report_psms`), targets and decoys, at any q-value. Counting its
rows overstates the identifications, often several-fold. Fires when the table holds more rows
than `psms_at_one_percent_fdr`; the message gives the PSM, peptide and protein counts at 1% FDR.
A fact: `info`, no confidence. Evidence: the results table (`rank`, `is_decoy`, `spectrum_q`,
`peptide_q`, `protein_q`) and `/psms_at_one_percent_fdr`. Fix: none needed; count identifications
with `rank = 1`, `is_decoy = false` and `spectrum_q <= 0.01` (`peptide_q`, `protein_q` for
peptides and proteins).

### SP-ID-009

**What the search did not look for.** A peptide, modification or protein outside the search
space cannot be found, so its absence from the results is untested, not shown. On every search
the message lists: common modifications not searched, as static or variable (Carbamidomethyl C,
Oxidation M, Phospho S/T/Y, Acetyl protein N-term, Deamidated N/Q, GlyGly K, matched within
0.01 Da at a covering site; a modification searched on some of its sites is listed with the
others, as Phospho (T, Y) when only S was searched); the digestion (cleavage rule, specificity, missed cleavages,
length, or no digestion for `cleave_at` `"$"`, non-specific for `""`, and unlimited limits); and
the target proteins of the FASTA with their UniProt organisms. A fact: `info`, no
confidence. Evidence: `/provenance/metadata/config/database`, `/provenance/metadata/fasta`. Fix:
none unless the question needs a wider search; then add the modification or loosen the digestion.

### SP-IO-006

**timsTOF spectra were searched without ion mobility.** An mzML file whose PSM spectrum ids are
Bruker TDF native ids (`frame=`, as ProteoWizard writes timsTOF data) and whose PSMs carry no ion
mobility: the conversion dropped the mobility arrays, so mobility did not separate co-eluting
precursors, enter the score or constrain quantification. Judged per file from every PSM of the
file in the results table (read in the same pass as SP-ID-001's decoy count), so a stripped file
is found next to files that kept their mobility, and a file with any PSM carrying mobility is not
reported. Only files with at least one reported PSM are seen; other converters' ids are
not recognized. A fact: `info`, no
confidence. Evidence: `results.sage.parquet` (`scannr`, `ion_mobility`) for the file,
`/models/ion_mobility_observed`. Fix: search the `.d` directly, or convert keeping the mobility
arrays; a rerun.

### SP-DB-004

**Contaminant proteins are identical to target proteins.** A protein of the searched
`contaminant_fasta` (the only proteins the search classes as contaminants) has exactly the same
sequence as a protein of the FASTA: human keratins or albumin in a human sample, say. Every
non-decoy entry of the FASTA counts as a target, its own keratins included. Every peptide of a
contaminant protein is flagged `is_contaminant`, so filtering contaminants removes the sample's
own protein. Both FASTAs are streamed from the URLs the run recorded and compared by whole
sequence. Decoy entries (the decoy tag anywhere in the accession, as the search reads it) are
left out of both. Skipped when no `contaminant_fasta` was searched (contaminant entries inside the FASTA
itself are not classed as contaminants by the search).
A fact: `info`, no confidence. Evidence: `/provenance/metadata/database_inputs`,
`/provenance/metadata/fasta`. Fix: remove those entries from the contaminant FASTA, or keep
them and do not filter on `is_contaminant` for those proteins; a rerun to clear the flag.

### SP-DB-005

**A minor species rests on weak evidence.** In a database of several species, the proteins of the
confident PSMs (rank 1, target, spectrum q-value <= 0.01, not contaminant, protein q-value
<= 0.01) are grouped by the species of their UniProt entry name (`P0A6F5_ECOLI` is ECOLI;
accessions without one are not counted; nor are contaminant entries merged into the main FASTA,
named `Cont_`, `CON__`, `contam` or a keratin mnemonic). A species is reported when it has at least 10 proteins,
holds at most 10% of the run's proteins, at least 50% of them rest on a single peptide, and that
share is at least 1.25 times the largest species'. The message gives the counts and the median
protein q-value, and names both readings: the species may be in the sample at a low level, or its
proteins may be false matches let through by shared or homologous sequences. Conventions: `info`,
no confidence. Evidence: the results table (`proteins`, `stripped_peptide`, `protein_q`). Fix: none
from the configuration; require two peptides for that species' proteins, or check the sample.

### SP-QNT-004

**One LFQ feature is credited to more than one peptide.** In `lfq.parquet`, quantified target rows
(intensity above 0) with the same file, apex retention time and intensity are one extracted
feature; when one carries two or more peptides, their precursors fell in the same extraction
window and each was quantified from the same signal, so their ratios are not independent. Reported
from 10 such features, with their count, the share of all features and examples. Skipped silently
without an LFQ table. The cut is a convention: `info`, no confidence. Evidence: `lfq.parquet`
(`peptide`, `filename`, `apex_rt`, `intensity`). Fix: none from the configuration; treat those
peptides' quantities as one measurement, or narrow `quant.lfq_settings.ppm_tolerance`.

### SP-QNT-007

**TMT ratios are at risk of compression.** For a TMT search whose reporter ions are read at MS2
(`quant.tmt_settings.level` 2), a file is reported when 20% or more of its judged MS2 spectra have
an isolation purity below 50% (see SP-ID-007 for how purity is measured): the co-isolated ions'
reporters add to the precursor's and compress its ratios toward 1:1. Not judged for reporters read
at MS3 (SPS, the default level 3) or without measured purity; needs 500 judged MS2 spectra per file.
Conventions: `info`, no confidence. Evidence: `/qc/acquisition/files`,
`/provenance/metadata/config/quant`. Fix: none from the configuration; acquire with SPS-MS3, a
narrower isolation window, or filter PSMs by purity downstream.

### SP-QNT-006
**TMT reporter intensities are not corrected for isotope impurities.** Sage Plus reports
reporter ion intensities as measured; it has no isotope impurity correction, so each channel
carries a few percent of its neighbours' signal. Fires on every TMT search. A fact: `info`, no
confidence. Evidence: `/provenance/metadata/config/quant/tmt`. Fix: correct downstream with the
reagent lot's impurity table.

## Tests

Every code is tested on the outputs of two real searches, a Thermo Lumos `.raw` run and a
Bruker timsTOF `.d` run, trimmed into `crates/sage-cli/tests/data/findings`: one test where it
fires and one where it must not (`crates/sage-cli/tests/findings_matrix.rs`; a test there fails
when a code has no pair). A firing case changes only the value its rule reads, in the written
`run-summary.json` or QC table where it can. The statistical checks also have null simulations
(`crates/sage-cli/tests/findings_null.rs`): seeded synthetic data with no effect over many draws,
asserting a stated false-positive rate (SP-MASS-006 at most 1%, measured 0.25% of 400 draws;
SP-MOD-009 at most 1%, 0.33% of 300; SP-DB-005 at most 5%, 3% of 400, most of it at the
minimum of 10 proteins; SP-QNT-007 0 of 200). Unit tests of each check's edge cases are in
`crates/sage-cli/tests/unit/findings.rs`.

| Code | Fires | Must not fire | Null simulation |
| --- | --- | --- | --- |
| SP-CON-001 | `sp_con_001_fires_on_polymer_contamination` | `sp_con_001_does_not_fire_on_the_lumos_run` | — |
| SP-DB-001 | `sp_db_001_fires_when_no_contaminants_were_searched` | `sp_db_001_does_not_fire_when_the_fasta_holds_contaminants` | — |
| SP-DB-004 | `sp_db_004_fires_on_contaminants_identical_to_targets` | `sp_db_004_does_not_fire_on_distinct_contaminants` | — |
| SP-DB-005 | `sp_db_005_fires_on_the_timstof_run` | `sp_db_005_does_not_fire_on_the_lumos_run` | `sp_db_005_null_a_minor_species_like_the_major` |
| SP-DIG-001 | `sp_dig_001_fires_on_most_peptides_missing_a_cleavage` | `sp_dig_001_does_not_fire_on_the_lumos_run` | — |
| SP-ID-000 | `sp_id_000_fires_on_a_run_without_decoys` | `sp_id_000_does_not_fire_on_the_lumos_run` | — |
| SP-ID-001 | `sp_id_001_fires_on_few_decoy_peptides` | `sp_id_001_does_not_fire_on_the_lumos_run` | — |
| SP-ID-002 | `sp_id_002_fires_on_a_replicate_with_few_identifications`<br>`sp_id_002_is_an_error_when_the_run_identified_nothing`<br>`sp_id_002_is_a_warning_when_one_replicate_identified_nothing` | `sp_id_002_does_not_fire_on_lumos_replicates`<br>`sp_id_002_does_not_fire_on_the_lumos_or_timstof_run` | — |
| SP-ID-003 | `sp_id_003_fires_on_a_model_fallback` | `sp_id_003_does_not_fire_on_the_lumos_run` | — |
| SP-ID-007 | `sp_id_007_fires_on_co_isolated_spectra_left_unsearched` | `sp_id_007_does_not_fire_on_the_lumos_run` | — |
| SP-ID-008 | `sp_id_008_fires_on_the_lumos_run` | `sp_id_008_does_not_fire_when_the_rows_are_the_identifications` | — |
| SP-ID-009 | `sp_id_009_fires_on_the_lumos_run` | `sp_id_009_does_not_fire_without_a_recorded_configuration` | — |
| SP-IO-001 | `sp_io_001_fires_on_an_empty_replicate` | `sp_io_001_does_not_fire_on_lumos_replicates` | — |
| SP-IO-002 | `sp_io_002_fires_on_a_gradient_outage` | `sp_io_002_does_not_fire_on_the_lumos_run` | — |
| SP-IO-005 | `sp_io_005_fires_on_excluded_sim_scans` | `sp_io_005_does_not_fire_on_the_lumos_run` | — |
| SP-IO-006 | `sp_io_006_fires_on_timstof_ids_without_mobility` | `sp_io_006_does_not_fire_on_the_timstof_run` | — |
| SP-IO-007 | `sp_io_007_fires_on_spectra_the_reader_left_out` | `sp_io_007_does_not_fire_on_the_timstof_run` | — |
| SP-MASS-001 | `sp_mass_001_fires_on_a_window_narrower_than_the_errors` | `sp_mass_001_does_not_fire_on_the_lumos_run` | — |
| SP-MASS-002 | `sp_mass_002_fires_on_an_offset_precursor_error` | `sp_mass_002_does_not_fire_on_the_lumos_run` | — |
| SP-MASS-005 | `sp_mass_005_fires_on_a_da_window_for_orbitrap_fragments` | `sp_mass_005_does_not_fire_on_the_lumos_run` | — |
| SP-MASS-006 | `sp_mass_006_fires_on_the_timstof_run` | `sp_mass_006_does_not_fire_on_the_lumos_run` | `sp_mass_006_null_no_drift` |
| SP-MASS-007 | `sp_mass_007_fires_on_a_fragment_window_narrower_than_the_errors` | `sp_mass_007_does_not_fire_on_the_lumos_or_timstof_run` | — |
| SP-MOD-001 | `sp_mod_001_fires_on_depleted_cysteine` | `sp_mod_001_does_not_fire_on_the_lumos_run` | — |
| SP-MOD-002 | `sp_mod_002_fires_on_depleted_methionine` | `sp_mod_002_does_not_fire_on_the_lumos_run` | — |
| SP-MOD-007 | `sp_mod_007_fires_on_gly_gly_on_first_lysines` | `sp_mod_007_does_not_fire_when_gly_gly_sits_inside_the_peptides` | — |
| SP-MOD-009 | `sp_mod_009_fires_on_a_shifted_modification` | `sp_mod_009_does_not_fire_on_the_lumos_run`<br>`sp_mod_009_does_not_judge_a_named_static_modification` | `sp_mod_009_null_no_modification_effect` |
| SP-QNT-004 | `sp_qnt_004_fires_on_features_credited_to_two_peptides` | `sp_qnt_004_does_not_fire_on_the_lumos_run` | — |
| SP-QNT-006 | `sp_qnt_006_fires_on_a_tmt_search` | `sp_qnt_006_does_not_fire_on_the_lumos_run` | — |
| SP-QNT-007 | `sp_qnt_007_fires_on_ms2_reporters_from_impure_windows` | `sp_qnt_007_does_not_fire_on_the_lumos_isolation` | `sp_qnt_007_null_clean_isolation` |

## Validation

33 searches with the run's correct configuration or one planted problem, on five datasets:
PXD003881 (E. coli in human, Orbitrap Fusion, 20 files of 160 min), the timsTOF HYE 5-minute
DDA-PASEF set (18 files, three conditions), the Orbitrap HYE LFQ pair, a Lumos dual HCD/ETD run
(PXD018176) and an Arg-C Orbitrap file. 9 searches are clean, 20 carry a planted problem, and 4
verify problems that the clean data turned out to have. Thresholds were cut between the clean
maximum and the planted minimum; `threshold.basis` gives both numbers. These rates are in-sample: the thresholds were cut on these same searches, so no false alarm on
them is true by construction, and the run-level checks rest on 2 or 3 planted runs each.
Held-out detection and false-alarm rates come from the phase 6 benchmark. Full tables, null
distributions and the scripts: [benchmarks/FINDINGS_VALIDATION-2026-12.md](../benchmarks/FINDINGS_VALIDATION-2026-12.md).

| Check | Planted problem | Detected | False alarms (clean units) | Severity | Confidence |
| --- | --- | ---: | ---: | --- | ---: |
| SP-IO-001 | file truncated at 25 or 50 min; intensities x0.001 | 6/6 | 0/53 files | info (one dataset) | 0.88 |
| SP-IO-002 | MS2 removed, MS1 x0.01 for 16 min | 2/4 | 0/53 files | info | 0.75 |
| SP-MASS-001 | precursor_tol +-3 ppm (Orbitrap), +-5 ppm (timsTOF) | 3/3 | 0/9 runs | warning | 0.8 |
| SP-MASS-002 | precursor m/z +10 ppm, -8 ppm | 2/2 | 0/9 runs | warning | 0.75 |
| SP-DIG-001 | none possible in silico | - | 0/53 files | info | null |
| SP-ID-001 | FASTA cut to the 100 most-identified proteins | 3/3 | 0/8 runs | warning | 0.83 |
| SP-DB-001 | no contaminant FASTA, non-human FASTA | 1/1 | 0/7 runs | info (fact) | null |
| SP-MOD-001 | C searched as +71.037 | 18/18 | 0/22 files | warning | 0.98 |
| SP-MOD-002 | M oxidation not searched | 0/18 | 0/53 files | info | null |
| SP-ID-002 | wrong species (Arabidopsis); wrong enzyme | 16/27 | 0/53 files | info | 0.94 |

The clean data held three real problems, each confirmed by a second search and counted as a
detection, not a false alarm: PXD003881 is incompletely alkylated (SP-MOD-001 on all 20 files;
searching C +57.021 as variable gains 9,700 PSMs, and 56% of cysteine sites carry it), the Arg-C
file is not alkylated (searching C unmodified raises PSMs from 4,255 to 4,645), and its FASTA, a
human reference proteome of unreviewed entries, has no keratins (SP-DB-001).

Not yet validated, because no data here has the problem: SP-DIG-001, SP-MOD-002 against a real
chemical artefact, and SP-CON-001, SP-ID-000 and SP-ID-003 beyond their unit tests (they repeat
run warnings).
