# Findings

Every search writes `findings.json` next to `run-summary.json`: judgements about the finished
run, each with the number it measured, the threshold, the evidence in the output files and, where
the fix is a configuration change, a JSON Patch for it. `run-summary.json` gets a `findings` block
with the counts and codes, so the summary itself says whether to look.

The checks only read what the run wrote. They never change a search and never change another
output: with findings on (the default) the run adds `findings.json`, writes `run-summary.json`
as `schema_version` 10 (version 9 plus the `findings` block), and lists the new file in
`output_paths`; every other file is byte-identical. `"findings": false` in the configuration
turns them off and writes the version 9 summary.

`sage diagnose <output_directory>` runs the same checks on any existing output directory,
including runs made before findings existed, and writes `findings.json` there (`--output PATH`
writes elsewhere, `--output -` to stdout). On a run's own directory it reproduces the run's
`findings.json` exactly.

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
| `confidence` | The check's measured precision at this threshold; `null` until validated |
| `evidence` | Paths in the output directory, with a JSON pointer or a TSV row key and columns; never a copy of the data |
| `suggested_change` | RFC 6902 JSON Patch against `/provenance/metadata/config`; empty when the fix is not a configuration change |
| `requires_rerun` | Whether applying the change means searching again |

### Validation status

A check is validated once planted-problem searches give its detection rate and clean runs give
its false-alarm rate and its threshold. Until then its threshold findings are reported as `info`
with `confidence: null`, whatever severity it will have once validated (the "Validated severity"
column below), and `threshold.basis` says the value is a starting value. Findings that are facts
keep their severity: a file with no MS2 spectra is an `error`, and the three run
warnings keep theirs. No check is validated yet.

Run-relative checks compare each file with the run's other files by a robust z-score (median and
scaled median absolute deviation). They need at least 4 files with spread; with fewer, only the
absolute part of the check applies.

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

**A file is empty or failed.** A file with no MS2 spectra is an `error` (a fact). A
file whose MS2 spectra, MS1 total ion current or PSMs are more than 4 robust standard deviations
below the run's other files, or whose PSMs are below 1% of the run's median, is reported as
validated severity `error` (`info` until validated). Empty files are left out of the reference
the others are compared with. Evidence: `qc.tsv` row of the file (`ms2_spectra`, `ms1_tic`,
`psms`). Fix: check the acquisition (a blank, a failed injection) and leave the file out. A file
Sage cannot read stops the run before any output is written, so it never appears here.

### SP-IO-002

**A stretch of the gradient has no signal.** A retention-time bin inside the file's MS2 range
(between its first and last bin with at least 10% of the file's median MS2 spectra per bin, never
the file's first or last bin) with no MS2
spectra, or with MS1 total ion current below 10% of the file's median bin. Validated severity
`warning`. Evidence: `qc.gradient.tsv` rows of the file (`bin`, `ms2_acquired`, `ms1_tic`). Fix:
check the spray and the LC; not a configuration change.

### SP-MASS-001

**The precursor window clips real mass errors.** The precursor error the confident PSMs need
(`recommended_tolerances.precursor.required_ppm`) reaches the configured `precursor_tol` on its
narrower side, so real matches beyond the window are lost. Only for ppm tolerances; skipped for
Da. Validated severity `warning`. Evidence: `/recommended_tolerances/precursor`,
`/provenance/metadata/config/precursor_tol`. Fix: a symmetric window of the recommended width
(patch given).

### SP-MASS-002

**Masses are systematically offset.** The precursor or fragment errors of the confident PSMs are
centred more than max(2 ppm, half their spread) from zero. Validated severity `warning`, `info`
when `mass_recalibration` is already on (it corrects the offset during the search). Evidence:
`/recommended_tolerances/precursor` or `/fragment`. Fix: `mass_recalibration: "auto"` (patch
given when it is off).

### SP-DIG-001

**Digestion looks incomplete.** More than 30% of a file's confident peptides have a missed
cleavage, or its share is more than 3 robust standard deviations above the run's other files.
Files with fewer than 100 confident peptides are not judged. Validated severity `warning`.
Evidence: `digestion.tsv` row, `/qc/digestion/files/<n>`. Fix: the digestion protocol; a
configuration with more `missed_cleavages` recovers the peptides but not the quantification.

### SP-ID-001

**The FDR estimate rests on few decoys.** Fewer than 20 rank-1 decoy PSMs at 1% spectrum
q-value, or fewer than 50 decoy peptides passing 1% (`digestion` total). With so few decoys the
q-values are coarse and the true error rate at 1% is uncertain. Skipped when no decoys were
generated (that is SP-ID-000). Validated severity `warning`. Evidence: `results.sage.parquet`
(`is_decoy`, `rank`, `spectrum_q`), `/qc/digestion/total`. Fix: more data, or report at a level
the decoys support; not a configuration change.

### SP-DB-001

**No contaminant proteins were searched.** No `database.contaminant_fasta` was set and the FASTA
has no contaminant or keratin entries (accessions with `Cont_`, `CON__` or `contam`, or UniProt
keratin entries `K1C*`/`K2C*`), so keratin, trypsin and serum proteins in the sample are matched
to the sample's own proteins or left unexplained. `info`. Skipped when the FASTA cannot be read.
Evidence: `/provenance/metadata/config/database`. Fix: add a contaminant FASTA (patch gives
`assets/contaminants/universal-contaminants.fasta` from this repository).

### SP-MOD-001

**Cysteine-containing peptides are depleted.** Cysteine is under-represented in a file's
confident peptides by log2 ratio below -1 against the identified proteins, with at least 200
expected cysteines. The message names the fixed cysteine modification searched and reagents that
do not add +57.021 Da (acrylamide +71.037, N-ethylmaleimide +125.048, MMTS +45.988, iodoacetic
acid +58.005, or no alkylation). Validated severity `warning`. Evidence: `qc.composition.tsv`
row (`residue` C). Fix: search the alkylation that was used.

### SP-MOD-002

**A residue is depleted; a modification is probably not searched.** A residue other than C is
under-represented by log2 ratio below -0.8 with at least 500 expected residues. The message names
a likely cause: M oxidation or iodine-reagent alkylation, K carbamylation or a label, N/Q
deamidation, S/T/Y phosphorylation. A patch adds the variable modification (M +15.994915, K
+43.005814, N and Q +0.984016) when that mass is not already searched on the residue. Validated
severity `info` (`warning` for M and K). Evidence: `qc.composition.tsv` row. Fix: search the
modification.

### SP-ID-002

**Few MS2 spectra were identified.** Below 10% of a file's MS2 spectra identified at 1% FDR, or
more than 3 robust standard deviations below the run's other files. The message names the likely
causes from the run's other findings (SP-MASS-001, SP-MASS-002, SP-MOD-001, SP-MOD-002,
SP-IO-002), or, when none fired, the database (species), the enzyme and the instrument settings.
Skipped for wide-window (DIA) searches. Files with no MS2 at all are SP-IO-001's. Validated
severity `warning`. Evidence: `qc.tsv` row (`ms2_identified_pct`). Fix: the named cause.
