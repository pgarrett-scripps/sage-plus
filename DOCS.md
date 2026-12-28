# Sage Plus Documentation

This document covers Sage Plus configuration, outputs, and downstream features. The
[upstream Sage documentation](https://sage-docs.vercel.app/docs) remains the reference for
general Sage concepts.


## Features & Information

### Assign multiple peptides to complex spectra

<img src="figures/chimera_27525.png" width="800">

- When chimeric searching is enabled, multiple peptide identifications can be reported for each MS2 scan

### Sage trains machine learning models for FDR refinement and posterior error probability calculation

- Retention times are globally aligned across runs
- Boosts PSM identifications using prediction of retention times with a [linear regression](https://doi.org/10.1021/ac070262k) model
- Hand-rolled, 100% pure Rust implementations of Linear Discriminant Analysis and KDE-mixture models for refinement of false discovery rates
- Models demonstrate 1:1 results with scikit-learn, but have increased performance
- No need for a second post-search pipeline step

<img src="figures/SageLDA.png" width="600px">

## Installation

Sage Plus is distributed as source code, prebuilt release archives, and a versioned container.
It is not currently published through Conda.

### Installing upstream Sage via Conda

The [Bioconda package](https://anaconda.org/bioconda/sage-proteomics) installs upstream Sage, not
Sage Plus. It does not include the downstream features documented here. Use it only when you
specifically want the upstream distribution:

```
$ conda install -c bioconda -c conda-forge sage-proteomics
$ sage --help
```

### Compiling the development version

1. Install the [Rust programming language compiler](https://rustup.rs/)
2. Download Sage Plus source code via git: `git clone https://github.com/pgarrett-scripps/sage-plus.git` or by [zip file](https://github.com/pgarrett-scripps/sage-plus/archive/refs/heads/main.zip)
3. Compile: `cargo build --release --workspace`
4. Run: `./target/release/sage config.json`

Once you have Rust installed, you can copy and paste the following lines into your terminal to complete the above instructions, and run Sage on the example mzML provided in the repository (a single scan from PXD016766)

```sh
git clone https://github.com/pgarrett-scripps/sage-plus.git
cd sage-plus
cargo run --release tests/config.json 
```

### Downloading a Sage Plus release

1. Visit the [Sage Plus releases](https://github.com/pgarrett-scripps/sage-plus/releases) website.
2. Download the correct pre-compiled binary for your operating system.
3. Run: `sage <path/to/config.json>`

### Interfacing with AWS S3

Sage Plus can natively read and write files through AWS S3:

- S3 paths should be specified as `s3://bucket/prefix/key.mzML.gz` or `s3://bucket/prefix` for output folder
- See [AWS docs](https://docs.aws.amazon.com/sdk-for-rust/latest/dg/credentials.html) for configuring your credentials
- Using S3 may incur data transfer charges as well as multi-part upload request charges.

S3, Google Cloud Storage, and Azure support is the `cloud` Cargo feature. It is enabled in
release binaries, the container image, and default source builds. A local-only build omits
it, together with `object_store` and the cloud SDK clients:

```shell
cargo build --release -p sage-cli --no-default-features --features mzmlb
```

In that build, an `s3://`, `gs://`, or `az://` path fails with an error naming the
`cloud` feature. Local paths work the same way in both builds.

## Usage 

```shell
Usage: sage [OPTIONS] [parameters] [mzml_paths]...

🔮 Sage 🧙 - Proteomics searching so fast it feels like magic!

Arguments:
  [parameters]     Path to configuration parameters (JSON file)
  [mzml_paths]...  Paths to mzML, mzMLb, MGF, Bruker TDF, or Thermo RAW files to process. Overrides files listed in the configuration file.

Options:
      --write-config-schema <PATH>
          Write the Sage JSON configuration schema to PATH, or '-' for stdout
  -f, --fasta <fasta>
          Path to FASTA database. Overrides the FASTA file specified in the configuration file.
  -o, --output_directory <output_directory>
          Path where search and quant results will be written. Overrides the directory specified in the configuration file.
      --overwrite
          Replace known Sage artifacts in an existing local output directory
      --batch-size <batch-size>
          Number of files to load and search at once; overrides `batch_size` from the configuration file (default = # of CPUs/2)
      --dia <dia>
          DIA search mode; overrides `dia.mode` from the configuration file. `pseudo` searches MS1-anchored pseudo-MS2 spectra built from co-eluting fragment hills. [possible values: off, pseudo]
      --annotate-matches
          Write matched fragments output file.
      --spectral-library
          Write an empirical spectral library using configured/default settings.
      --write-pin
          Write percolator-compatible `.pin` output files
      --localize
          Compute PTM site localization and write site-level reports
      --write-report
          Write `.html` report file
      --threads <N>
          Number of worker threads; overrides `threads` from the configuration file (default: all cores, or RAYON_NUM_THREADS when set)
      --stack-size <stack-size>
          Set Rayon worker thread stack size in MiB (default: 2 MiB)
      --max-memory <max-memory>
          Override `max_memory_gb` from the parameter file. Sage aborts if its measured memory reaches this many GiB; 0 disables the limit.
      --events-jsonl <PATH>
          Stream versioned JSONL job events to PATH (use '-' for stdout)
      --preview-modifications <PEPTIDE>
          Print eligible modification sites and bounded peptide variants as JSON
      --preview-protein <ACCESSION>

      --preview-start <POSITION>

      --preview-before <RESIDUES>
          Protein residues immediately before the preview peptide, for motif sites
      --preview-after <RESIDUES>
          Protein residues immediately after the preview peptide, for motif sites
      --peptide-position <peptide-position>
          Protein boundary context for the preview peptide [default: internal] [possible values: internal, nterm, cterm, full]
      --preview-limit <preview-limit>
          Maximum variants returned by the modification preview [default: 100]
      --estimate
          Print a rough database memory estimate and exit without searching. Estimates never stop a run; `max_memory_gb` is enforced on measured memory
      --validate-only
          Validate the configuration and overrides without running a search
      --write-config <NAME> [PATH]
          Write a starting configuration (`list` shows the presets); stdout without PATH
  -h, --help
          Print help
  -V, --version
          Print version
```

Sage is called from the command line using and requires a path to a JSON-encoded parameter file as an argument (see below). 

Example usage: `sage config.json`

Some options in the parameters file can be over-written using the command line interface. These are:

1. The paths to the mzML data
2. The path to the database (fasta file)
3. The output directory

For example: 

```
# Specify fasta and output dir:
sage -f proteins.fasta -o output_directory config.json

# Specify mzML files:
sage -f proteins.fasta config.json *.mzML

# Specify mzML file located in an S3 bucket
sage config.json s3://my-bucket/YYYY-MM-DD_expt_A_fraction_1.mzML.gz
```

Running Sage will produce several output files (located in either the current directory, or `output_directory` if that option is specified):
- A record of search parameters (`results.json`) and a portable basic-statistics artifact (`run-summary.json`) are created for every successful search
- MS2 search results are stored in `results.sage.parquet`. TMT reporter-ion values, when enabled, are a nested array on each PSM row; a channel that was not observed is null. With TMT on, `run-summary.json` adds `quantification.tmt_channels`: per channel, the number of quantified spectra where it was observed or missing and the median observed intensity (missing channels are skipped, not counted as 0).
- Label-free quantification is stored separately in long-form `lfq.parquet`, with one precursor/file row.
- A digestion summary (missed cleavages and ragged termini per file) is written to `digestion.tsv`, the per-file QC table to `qc.tsv`, the identification rate across each gradient to `qc.gradient.tsv`, the amino acid composition of the identifications against the database's expectation to `qc.composition.tsv`, the charge states and chromatographic width of the confident precursors to `qc.chromatography.tsv`, the occupancy of each searched variable modification to `qc.modifications.tsv` when the search has one, and diagnostic-ion hits to `diagnostic_ions.tsv` when `diagnostic_ions` is enabled; see [Quality-control outputs](#quality-control-outputs). Per-PSM immonium-ion evidence fills seven `immonium_*` columns of `results.sage.parquet` when `immonium` is enabled; see [Immonium ions](#immonium-ions).
- `results.json` records the effective configuration and `run-summary.json` records portable run statistics and output paths.

Local output directories must be fresh unless `--overwrite` or `"overwrite": true` is explicit.
Overwrite removes known Sage artifacts, including stale optional outputs, and preserves unrelated
files. It does not coordinate concurrent writers. Use one directory per job and a fresh object-store
prefix for remote searches. A failed run can leave partial analytical files without a completion summary.

Run-summary schema 9 adds `warnings`, `provenance`, per-file mass-alignment outcomes, and
`execution.rayon_threads`. The existing `execution.parallelism` field describes file batching.
The provenance mode `path_size_mtime` records local input metadata, not content hashes or a
cryptographically exact build identity. Benchmark manifests separately record SHA-256 hashes of
inputs and binaries. Older summaries remain readable through defaults for the new fields.

Two optional fields were added without a schema bump: `peak_rss_bytes`, the peak resident memory
of the Sage process in bytes at the end of the run (Linux `VmHWM` from `/proc/self/status`, falling
back to `getrusage` `ru_maxrss` on other Unix systems; `null` where neither is available), and
`execution.rayon_threads`, which now reflects `--threads` / `threads`. The peak is also logged as
`peak memory (RSS): N GiB` when the run finishes. It covers the whole process, so a library caller
running several jobs in one process sees the highest peak so far.

For library callers, `JobOptions.parallel` remains the fallback file batch size when configuration
does not specify `batch_size`. It does not set the Rayon worker count. CLI batch overrides
take precedence over the configuration.

Parquet is the canonical analytical output format. Sage does not emit parallel TSV copies of the PSM, LFQ, matched-fragment, or PTM-site result tables. Purpose-specific interchange artifacts such as Percolator `.pin` files and the reusable PTM-library TSV remain available.

The versioned physical schemas and score definitions are published in [`schemas/`](schemas/). Canonical Parquet files embed `sage.schema.name` and `sage.schema.version` metadata so downstream tools can select the matching contract.

The non-Parquet reports have published schemas in the same directory:

- [`run-summary.v9.schema.json`](schemas/run-summary.v9.schema.json): JSON Schema (draft 2020-12) for `run-summary.json` with `schema_version` 9. Objects allow additional properties, since optional fields are added without a version bump; readers should ignore unknown keys.
- [`run-summary.v10.schema.json`](schemas/run-summary.v10.schema.json): `schema_version` 10, version 9 plus the `findings` block. Written when findings are on (the default); `"findings": false` writes version 9.
- [`findings.v1.schema.json`](schemas/findings.v1.schema.json): JSON Schema for `findings.json`; see [docs/findings.md](docs/findings.md).
- [`digestion.v1.tsv.schema.json`](schemas/digestion.v1.tsv.schema.json), [`qc.v1.tsv.schema.json`](schemas/qc.v1.tsv.schema.json), [`qc_gradient.v1.tsv.schema.json`](schemas/qc_gradient.v1.tsv.schema.json), [`qc_composition.v1.tsv.schema.json`](schemas/qc_composition.v1.tsv.schema.json), [`qc_chromatography.v1.tsv.schema.json`](schemas/qc_chromatography.v1.tsv.schema.json), [`qc.modifications.v1.tsv.schema.json`](schemas/qc.modifications.v1.tsv.schema.json) and [`diagnostic_ions.v1.tsv.schema.json`](schemas/diagnostic_ions.v1.tsv.schema.json): [Table Schema](https://specs.frictionlessdata.io/table-schema/) descriptions of the column order, types and meaning of `digestion.tsv`, `qc.tsv`, `qc.gradient.tsv`, `qc.composition.tsv`, `qc.chromatography.tsv`, `qc.modifications.tsv` and `diagnostic_ions.tsv`.

The integration tests validate a real run's outputs against these files. `results.json` echoes the effective configuration (see [`config.schema.json`](schemas/config.schema.json)) and is not a versioned contract.

#### Output provenance

Every Parquet file Sage writes carries the run's provenance in its key-value footer. The same
keys are written to all of them: `results.sage.parquet`, `matched_fragments.sage.parquet`,
`lfq.parquet`, `spectral_library.sage.parquet`, and the PTM-localization tables
`results.sage.ptm-sites.parquet`, `results.sage.protein-sites.parquet` and
`results.sage.ptm-library.parquet`. They follow each file's own keys (`sage.schema.name`,
`sage.schema.version`, filters).

| Key | Value |
| --- | --- |
| `sage.provenance.version` | Version of this key set, currently `1`. |
| `sage.version` | Sage Plus version, such as `0.1.0-beta.23`. |
| `sage.git_commit` | Commit the binary was built from. Omitted when unknown. Uncommitted changes are not recorded. `SAGE_GIT_COMMIT` at build time overrides it. |
| `sage.config` | JSON. The effective configuration with every default filled in, as in `results.json` without `output_paths`. |
| `sage.inputs` | JSON list, one entry per spectrum file: `name`, `path`, `size_bytes`, `sha256`, and `sha256_skipped` giving the reason when `sha256` is null. |
| `sage.fasta` | JSON, described below, or `null` for a peptide-list-only search. |
| `sage.database_inputs` | JSON list of the peptide TSV, custom cleavage sites and PTM library, each with a `role` and always hashed. |
| `sage.protein_inference` | JSON. The protein inference strategy; see [Protein inference](#protein-inference). |

`sage.fasta` holds `path`, `size_bytes`, `sha256`, `proteins`, `target_proteins` and
`decoy_proteins`. It also holds `decoys`, with `strategy` (`generated` or `supplied`), `method`
(`reversed_peptide_keep_termini` for generated decoys), `decoy_tag`, `target_peptides` and
`decoy_peptides`. When headers carry UniProt fields it adds `uniprot`: counts of reviewed (`sp|`)
and unreviewed (`tr|`) entries, and up to 20 organisms from `OS=` and `OX=` with protein counts.
UniProt FASTA headers do not state a release, so none is recorded. The FASTA sha256 identifies
the exact file. Protein counts include decoy entries in the FASTA whether or not they are
searched.

All hashes are SHA-256 of the bytes as stored, so a gzip file hashes like `sha256sum` on the
`.gz`. Files are streamed in 1 MiB chunks and never loaded whole. Remote database files are
streamed from object storage.

The FASTA, peptide TSV and PTM library are always hashed. Spectrum files are hashed only when
`record_input_hashes` is true (default false). Hashing reads every spectrum file once more at the
end of the search. `sha256sum` on a 0.97 GB mzML already in page cache takes 2.7 s, about
0.36 GB/s per core. Files are hashed in parallel. A file not in cache also costs a disk read. Remote
spectrum files and directory inputs such as Bruker `.d` are never hashed and record the reason
in `sha256_skipped`.

`run-summary.json` holds the same object under `provenance.metadata`, with `sage.` removed from
each key. The run-summary schema stays at version 9.

Read the footer with pyarrow:

```python
import json, pyarrow.parquet as pq
meta = pq.read_schema("results.sage.parquet").metadata
fasta = json.loads(meta[b"sage.fasta"])
print(meta[b"sage.version"].decode(), fasta["sha256"])
```

or with DuckDB:

```sql
SELECT decode(key) AS key, decode(value) AS value
FROM parquet_kv_metadata('results.sage.parquet');
```

#### Memory guard

A search can balloon in memory, most often during database generation, where the number of modified peptide variants grows combinatorially with `max_variable_mods`, the FASTA size, and enzyme settings. To stop a runaway search before it exhausts RAM, set `max_memory_gb` in the configuration or pass `--max-memory <GiB>`. A background thread then samples Sage's own resident memory every 250 ms and, if it reaches the limit, stops the search with a message suggesting a smaller `batch_size`, a less complex database, or a higher limit. The command line exits with code 137; through the library API the job is cancelled instead unless `JobOptions.terminate_on_memory_limit` is true. The limit is off by default, and `0` disables it.

Only measured memory is checked. Memory estimates never refuse or stop a search; `sage config.json --estimate` prints one without searching. Since Beta 11 there is no default limit based on total RAM, no free-memory floor, and no `SAGE_MAX_MEMORY_GB` environment variable; `min_free_memory_gb` is still accepted but ignored with a warning (see [Other Settings](#other-settings) and the [changelog](CHANGELOG.md#v010-beta11---2026-09-26)).

#### Sequence-ambiguity annotation

Every PSM row carries two additional columns, `ambiguity_sequence` and `mass_shift`, that encode which residues are actually supported by fragment-ion evidence (a native port of the [SagePeptideAmbiguityAnnotator](https://github.com/pgarrett-scripps/SagePeptideAmbiguityAnnotator) tool):

- **ambiguity_sequence**: the peptide string in which any run of residues lacking *both* forward (a/b/c) and reverse (x/y/z) ion cleavage evidence is wrapped in `(?...)`. For example `(?LQ)SRPAAPPAPGPGQLTLR` means the leading `L`/`Q` could be reordered without changing the matched peaks. When the experimental precursor mass does not match the peptide's calculated mass (e.g. in an open search), the residual mass is placed using the same coverage:
  - `...T[+79.96633]...` — localized to a single residue,
  - `(...)[+mass]` — confined to a region but not a single residue,
  - a leading `{+mass}` — labile / cannot be localized (forward and reverse coverage overlap).
- **mass_shift**: the residual `expmass - calcmass` (in Da) after removing the matched isotope error, or `0.0` when the precursor matches within `mass_shift_ppm`.

These are computed for every search; mods are rendered in the same `[+mass]`/`[Name]` notation as the `peptide` column. The threshold used to decide whether a precursor delta mass is a real shift is configurable via the top-level **`mass_shift_ppm`** parameter (default: 50.0). It is deliberately independent of `precursor_tol`, so wide/open searches still surface and place real shifts.

## Machine-readable jobs

Use `--validate-only` to check configuration and CLI overrides without reading the FASTA,
spectra, or creating the output directory:

```shell
sage config.json --validate-only
```

The committed [JSON Schema](schemas/config.schema.json) provides editor completion and static
validation for configuration files. An installed binary can copy its matching schema to a file or
standard output:

```shell
sage --write-config-schema sage-config.schema.json
sage --write-config-schema -
```

`--write-config <NAME> [PATH]` writes a starting configuration. Without `PATH` it prints to
standard output; it will not replace an existing file unless `--overwrite` is given. Each preset
uses `proteome.fasta` and `sample.mzML` as placeholders, ±10 ppm precursor and ±20 ppm fragment
tolerances.

| Preset | Search |
|---|---|
| `minimal` | Only the required settings: trypsin (2 missed cleavages), carbamidomethyl C, b/y ions |
| `full` | Every option, set to the value Sage uses when it is left out |
| `trypsin-hcd` | `minimal` plus variable Met oxidation, 7-50 residues, isotope errors -1..3 |
| `trypsin-hcd-tmt` | TMTpro on K and peptide N-termini, MS2 TMTpro 18-plex quant |
| `phospho` | Variable STY phosphorylation with site localization |
| `etd` | c and z-dot ions (add `"b"` and `"y"` for EThcD) |
| `nonspecific` | Non-specific digest of 8-15 residues, no alkylation, with the prefilter |

```shell
sage --write-config list
sage --write-config trypsin-hcd config.json
```

Use `--events-jsonl <path>` to stream versioned, newline-delimited JSON events while a
search runs. `--events-jsonl -` writes events to standard output. Human-readable logs remain
on standard error, so standard output can be consumed directly by workflow engines and other
applications.

```shell
sage config.json --events-jsonl run.events.jsonl
```

Every event contains `schema_version`, a monotonically increasing `sequence`, `elapsed_ms`,
and an `event` discriminator. Events cover configuration validation, database construction,
file reads, spectra processing, search progress, model fitting or fallback, FDR, written
outputs, and terminal job state. Consumers should ignore unknown fields and event names so
that compatible events can be added to schema version 1.

Rust callers can use `sage_cli::api::SageRunner` rather than invoking the CLI. `JobOptions`
accepts an `EventEmitter` and a cloneable `CancellationToken`; `run` returns a structured
`RunSummary`. This application layer is intended to be shared by other
front ends.

## Configuration file schema

### Notes

- Most parameters are optional. Required: `precursor_tol`, `fragment_tol`, a FASTA (`database.fasta` or `--fasta`) or peptide list, `database.static_mods` (may be `{}`), `database.ion_kinds`, and, when a FASTA is digested, `database.enzyme` with `cleave_at`, `restrict`, `missed_cleavages` and `semi_enzymatic`. A missing setting is an error that names it and gives a snippet to paste. `sage --write-config minimal` prints a configuration with exactly these settings.
- At startup Sage logs, at info level, the defaults it used for search-space settings left unset (peptide length and mass range, missed-cleavage handling, decoys, peak limits, precursor charge, isotope errors and similar).
- **Breaking (Beta 16):** `enzyme`, `static_mods` and `ion_kinds` no longer have defaults. Before Beta 16 an absent `enzyme` meant trypsin with 0 missed cleavages and `restrict: "P"`, a partial `enzyme` block meant 1 missed cleavage and `restrict: ""`, absent `static_mods` meant none, and absent `ion_kinds` meant b and y. To keep an old result, write those values out explicitly.
- Tolerances are specified on the *experimental* m/z values. To perform a -100 to +500 Da open search (mass window applied to *theoretical*), you would use `"da": [-500, 100]`

### Decoys

Using decoy sequences is critical to controlling the false discovery rate in proteomics experiments. Sage can use decoy sequences in the supplied FASTA file, or it can generate internal sequences. Sage reverses tryptic peptides (not proteins), so that the [picked-peptide](https://pubmed.ncbi.nlm.nih.gov/36166314/) approach to FDR can be used.

If `database.generate_decoys` is set to true (or unspecified), then decoy sequences in the FASTA database matching `database.decoy_tag` will be *ignored*, and Sage will internally generate decoys. It is __critical__ that you ensure you use the proper `decoy_tag` if you are using a FASTA database containing decoys and have internal decoy generation turned on - otherwise Sage will treat the supplied decoys as hits!

Internally generated decoys will have protein accessions matching "{decoy_tag}{accession}", e.g. if `decoy_tag` is "rev_" then a protein accession like "rev_sp|P01234|HUMAN" will be listed in the output file.

### FASTA digestion

Sage will process a protein into peptides via several routes listed below. Currently, one and only one is supported.

- Enzymatic: `database.enzyme.cleave_at = "KR"` - configuration option set to a sequence of amino acids (e.g. "KR" for trypsin, "FWYL" for chymotrypsin)
- Non-enzymatic: `database.enzyme.cleave_at = ""` - All potential peptides between `min_len` and `max_len` will be generated from the sequence
- No digestion: `database.enzyme.cleave_at = "$"` - FASTA entries will be used as-is, subject to `min_len` and `max_len` options

Protein-specific cleavage sites can be added to any FASTA digest with
`database.custom_cleavage_sites = "cleavage-sites.tsv"`. TSV and Parquet files
are supported and require `protein` and `position` columns. In Parquet,
`protein` must be UTF-8 and `position` must be an integer. `position` is the
zero-based index of the residue immediately before the cut; for example,
position `0` cuts between the first and second residues. An optional UTF-8
`context` column validates a short sequence window, with `|` marking the cut:

```text
protein	position	context
P12345	86	KLGF|APQT
```

Both products adjacent to each site are generated using the configured enzyme
boundaries, missed-cleavage allowance, length, mass, and modification limits.
Normal digest peptides remain unchanged. Context mismatches and terminal or
out-of-range positions are errors; sites without context are accepted with a
warning.

#### Initiator methionine clipping

Methionine aminopeptidase (MetAP) removes a protein's initiator methionine when
the second residue is small: G, A, S, T, C, P, or V. With
`database.clip_n_term_met` set to true (the default), each FASTA protein that
starts with M followed by one of those residues is also digested as if the Met
were gone. Clipping is often incomplete, so the unclipped peptides stay; only
peptides starting at residue 2 are added. For `MSDEREVAEAK` with trypsin and one
missed cleavage, the digest gains `SDER` and `SDEREVAEAK` next to `MSDER` and
`MSDEREVAEAK`.

On a HEK SILAC K6R6 search with variable Met oxidation and protein N-terminal acetylation,
turning clipping on gave 3.4% more PSMs (3,362 to 3,475), 3.4% more peptides and 2.3% more
proteins at 1% FDR (measured for Beta 16). Most clipped protein N-termini are acetylated, so
without protein N-terminal acetylation in the search the gain on the same file is 0.2%.

- Clipped peptides are protein N-terminal: `protein_n_term` and `protein_first:X`
  sites and PTM-library `protein_n_term` records apply to them (for example,
  N-terminal acetylation of the new first residue), and a motif's `<` anchor
  matches at residue 2. The anchor matches there only for peptides digested with
  clipping on, both during the search and in the exported site library, so with
  `clip_n_term_met` false or a non-specific digest residue 2 is an ordinary
  internal position even when the peptide is protein N-terminal in another
  protein.
- Their enzymatic state and missed cleavages are those of the unclipped
  N-terminal peptide, so they are never semi-enzymatic because of the clip. A
  semi-enzymatic or custom-cleavage peptide that already starts at residue 2 is
  reported once, as the clipped N-terminal peptide.
- Protein coordinates stay relative to the FASTA sequence: a clipped peptide
  starts at protein position 2 and its previous residue is the M.
- Generated decoys are reversed clipped peptides and are N-terminal too, so
  targets and decoys stay balanced (`generate_decoys: true`, the recommended
  setup). FASTA decoy proteins are clipped by the same rule on the sequence as
  written; a fully reversed decoy protein ends in `...[GASTCPV]M` and is rarely
  clipped, so FASTA-supplied decoys get fewer added peptides than their targets.
  The prefilter produces the same clipped peptides as the full database.
- Clipping applies to enzymatic digests, including no digestion (`"$"`, which
  adds the whole protein without its Met). A non-specific digest already
  contains every peptide from residue 2 and is unchanged. Peptide TSV input is
  searched as written.

Set `clip_n_term_met` to false to search only the FASTA sequences as written. The
rule is fixed to the MetAP residues; to search another processed form, put it in
the FASTA.

#### Ambiguous residues

J (Ile or Leu) is always searched with the shared I/L mass and reported as J.
Static or variable modifications declared on I or L do not apply to J.

I, L and J have the same mass, so peptides that differ only in them (twins,
such as `PEPIDEK`, `PEPLDEK` and `PEPJDEK`) give identical spectra. With
`database.merge_isoleucine_leucine: true` (the default) twins become one
peptide when their modifications (positions and masses) and decoy flag also
match:

- The merged peptide lists every twin's proteins and positions. Its
  enzymatic state (`semi_enzymatic`, missed cleavages, terminal position) is
  the most enzymatic twin's, as for a peptide found in several proteins.
- It shows the sequence of the twin found first in protein order (by
  accession, then position). Generated decoys merge the same way, so each
  merged target keeps one decoy, and a generated decoy that is a twin of a
  target is dropped like a decoy equal to a target.
- A modification declared only on I or only on L keeps the modified twin
  apart (J carries neither); the unmodified twins still merge.
- Merging happens in the shared deduplication step, so results with and
  without the prefilter are identical. `--estimate` counts digests before
  deduplication and stays an overcount.

With `merge_isoleucine_leucine: false`, twins stay separate peptides: the
best PSM ties with a twin (`delta_next` 0) and protein inference sees the
twins' proteins as separate groups.

B (Asp or Asn), Z (Glu or Gln) and X (any residue) have no single mass. By
default, peptides containing them are dropped with a warning. With
`database.expand_ambiguous_residues: true`, each digest containing them is
replaced by one peptide per combination: B becomes D or N, Z becomes E or Q,
and X each of the 20 standard residues. Digests with more than
`database.max_ambiguous_variants` (default 20, one X) combinations are dropped.
The log reports how many digests were expanded, the variants created and the
digests dropped.

- Cleavage uses the residue as written: an X is never a K/R site, so
  `PEPXIDEK` gives `PEPKIDEK` uncleaved, and `prev_aa`/`next_aa` report the
  FASTA residues.
- Each variant keeps its protein and position, and merges with the same
  sequence from other proteins. The `database_peptide` results column shows
  the FASTA sequence it came from, and `substitutions` lists the replaced
  residues (`X4T` for a `PEPTIDE` match to `PEPXIDE`). A peptide that is
  also written plainly in another protein reports no substitutions.
- Decoy proteins in the FASTA are expanded like targets; generated decoys are
  reversed from the expanded targets.
- Expansion happens per digest, so it applies equally with and without the
  prefilter and in `--estimate`.
- A `database.peptides` TSV row containing B, Z or X is expanded the same
  way, with the same `max_ambiguous_variants` cap (a row over it is skipped
  with a warning), and its variants fill `substitutions`; `database_peptide`
  stays empty, since a row has no FASTA position. With expansion off, such a
  row is skipped with a warning.
- A `database.ptm_library` record at a B, Z or X position matches when its
  residue is one the FASTA residue expands to (N at a B, for example), also
  with `strict: true`, and modifies only that variant. Without expansion such
  a record is a mismatch: strict libraries abort, others warn. A record whose
  residue is itself B, Z or X never applies, because no searched peptide
  contains it.


### Example configuration file

For additional information about configuration options and output file formats, please see [the new documentation](https://sage-docs.vercel.app/docs)

```jsonc
// Note that json does not allow comments, they are here just as explanation
// but need to be removed in a real config.json file
{
  "database": {
    "bucket_size": 32768,           // Optional[int] {default=8192}, Maximum fragments in each internal search bucket (rounded up to a power of two)
    "enzyme": {               // Required when a FASTA is digested
      "missed_cleavages": 2,  // Required[int | "unlimited"], Number of missed cleavages
      "min_len": 5,           // Optional[int] {default=5}, Minimum AA length of peptides to search
      "max_len": 50,          // Optional[int | "unlimited"] {default=50}, Maximum AA length of peptides to search
      "cleave_at": "KR",      // Required[str]. Amino acids to cleave at ("" non-specific, "$" no digestion)
      "restrict": "P",        // Required[str]. Do not cleave if one of these AAs follows the cleavage site
      "c_terminal": false,      // Optional[bool] {default=true}. Cleave at c terminus of matching amino acid
      "semi_enzymatic": false      // Required[bool]. Generate semi-enzymatic peptides
    },
    "peptide_min_mass": 500.0,      // Optional[float] {default=500.0}, Minimum monoisotopic mass of peptides to fragment
    "peptide_max_mass": 5000.0,     // Optional[float] {default=5000.0}, Maximum monoisotopic mass of peptides to fragment
    "ion_kinds": ["b", "y"],        // Required[List[str]]. Which fragment ions to generate and search?
    "min_ion_index": 2,     // Optional[int] {default=2}, Do not generate b1/b2/y1/y2 ions for preliminary searching. Does not affect full scoring of PSMs
    "static_mods": {                // Required; {} for none
      "TMT": {"mass": 304.207, "sites": ["peptide_n_term", "K"]},
      "Carbamidomethyl": {"mass": 57.0215, "sites": ["C"]}
    },
    "variable_mods": {
      "Oxidation": {"mass": 15.9949, "sites": ["M"], "max_count": 1},
      "Acetyl": {"mass": 42.0106, "sites": ["K"], "max_count": 1},
      "PyroGlu-Q": {"mass": -17.026549, "sites": ["first_residue:Q"]},
      "PyroGlu-E": {"mass": -18.010565, "sites": ["first_residue:E"]}
    },
    "max_variable_mods": 2, // Optional[int] {default=2} Limit modifications on each peptide
    "max_total_variable_mods": 2, // Exhaustive + PTM-library placements
    "max_combinations": 8,  // Optional[int] {default=null} Limit total variants per peptide
    "decoy_tag": "rev_",    // Optional[str] {default="rev_"}: See notes above
    "generate_decoys": false, // Optional[bool] {default=true}: Ignore decoys in FASTA database matching `decoy_tag`
    "clip_n_term_met": true, // Optional[bool] {default=true}: Also search proteins without the initiator Met (MetAP rule)
    "fasta": "dual.fasta",  // str: mandatory path to FASTA file
    "contaminant_fasta": "contaminants.fasta", // Optional[str] {default=null}: searched alongside `fasta`, flagged in `is_contaminant`
    "entrapment_fasta": "arabidopsis.fasta", // Optional[str] {default=null}: a proteome that cannot be in the sample, for the FDP estimate
    "variant_fasta": "variants.fasta", // Optional[str] {default=null}: variant proteins; their peptides get a separate q-value
    "expand_ambiguous_residues": false, // Optional[bool] {default=false}: Search B, Z and X as the residues they stand for
    "max_ambiguous_variants": 20, // Optional[int] {default=20}: Drop peptides with more expanded variants
    "merge_isoleucine_leucine": true, // Optional[bool] {default=true}: Merge peptides that differ only in I, L and J
    "custom_cleavage_sites": "cleavage-sites.tsv" // Optional protein-specific sites
  },
  "quant": {                // Optional - specify only if TMT or LFQ
    "tmt": "Tmt16",         // Optional[str] {default=null}, one of "Tmt6", "Tmt10", "Tmt11", "Tmt16", or "Tmt18"
    "tmt_settings": {
      "level": 3,           // Optional[int] {default=3}, MS-level to perform TMT quantification on
      "sn": false           // Optional[bool] {default=false}, use Signal/Noise instead of intensity for TMT quant. Requires noise values in mzML
    },
    "lfq": true,            // Optional[bool] {default=false}, perform MS1 feature quantification
    "lfq_settings": {
      "peak_scoring": "Hybrid", // See DOCS.md for details - recommend that you do not change this setting
      "integration": "Sum",   // Optional["Sum" | "Apex"], use sum of MS1 traces in peak, or MS1 intensity at peak apex
      "spectral_angle": 0.7,  // Optional[float] {default = 0.7}, normalized spectral angle cutoff for calling an MS1 peak
      "ppm_tolerance": 5.0,    // Optional[float] {default = 5.0}, tolerance (in p.p.m.) for DICE window around calculated precursor mass
      "ppm_window": "fixed",   // Optional["fixed" | "centered"] {default = "fixed"}, place that window around the theoretical m/z or on each file's MS1 error
      "rt_pct_tolerance": 0.5, // Optional[float] {default = 0.5}, symmetric match-between-runs RT tolerance as percent of total gradient length
      "mbr": true,             // Optional[bool] {default = true}, trace precursors into runs without direct MS2 evidence
      "recenter_on_apex": false, // Optional[bool] {default = false}, center each peak on its MS1 elution apex instead of the MS2 identification RT
      // Optional[bool] {default = true}. Combine all charge states for quantification. Setting this to false
      // quantifies each peptide-charge precursor in `precursor_charge` range (see below) separately
      "combine_charge_states": true
    }
  },
  "precursor_tol": {        // Tolerance can be either "ppm" or "da"
    "da": [
      -500,                 // This value is substracted from the experimental precursor to match theoretical peptides
      100                   // This value is added to the experimental precursor to match theoretical peptides
    ]
  },
  "fragment_tol": {         // Tolerance can be either "ppm" or "da"
    "ppm": [
     -10,                   // This value is subtracted from the experimental fragment to match theoretical fragments 
     10                     // This value is added to the experimental fragment to match theoretical fragments 
    ]
  },
  // Optional[Tuple[int, int]] {default=[2, 4]}
  // If charge states are not annotated in the mzML, or if `wide_window` mode is turned on, then consider
  // all precursors at z=2, z=3, z=4
  "precursor_charge": [2, 4]
  "isotope_errors": [       // Optional[Tuple[int, int]] {default=[0,0]}: C13 isotopic envelope to consider for precursor
    -1,                     // Consider -1 C13 isotope
    3                       // Consider up to +3 C13 isotope (-1/0/1/2/3) 
  ],
  "deisotope": true,        // Optional[bool|object] {default=true}: perform MS2 deisotoping and charge deconvolution
  "chimera": false,         // Optional[bool] {default=false}: search for chimeric/co-fragmenting PSMS
  "wide_window": false,     // Optional[bool] {default=false}: _ignore_ `precursor_tol` and search in wide-window/DIA mode
  "predict_rt": false,    // Optional[bool] {default=true}: use retention time prediction model as a feature for LDA
  "diagnostic_ions": false, // Optional[bool|list] {default=false}: scan MS2 for diagnostic ions into diagnostic_ions.tsv
  "immonium": false,        // Optional[bool|object] {default=false}: per-PSM immonium-ion evidence in results.sage.parquet, the PIN file and the LDA
  "in_source": false,       // Optional[bool|object] {default=on for semi-enzymatic and non-specific digests}: flag in-source fragments and neutral losses
  "polymer_check": true,    // Optional[bool] {default=true}: scan MS1 spectra for polymer contamination; the only QC that reads MS1 peaks
  "ion_mobility_model": {
    "enabled": false       // Optional[bool] {default=true}: retain observed mobility without fitting a prediction model
  },
  "retention_time_alignment": "nonlinear", // Optional["linear" | "nonlinear"] {default="nonlinear"}: cross-run observed-RT alignment method
  "min_peaks": 15,          // Optional[int] {default=15}: only process MS2 spectra with at least N peaks
  "max_peaks": 150,         // Optional[int] {default=150}: take the top N most intense MS2 peaks to search,
  "min_matched_peaks": 6,   // Optional[int] {default=4}: minimum # of matched b+y ions to use for reporting PSMs
  "max_fragment_charge": 1, // Optional[int] {default=null}: maximum fragment ion charge states to consider,
  "report_psms": 1,         // Optional[int] {default=1}: number of PSMs to report for each spectra. Higher values might disrupt PSM rescoring.
  "output_filter": {         // Optional: rows written to PSM and matched-fragment Parquet files
    "psm_q_value": 0.1       // Optional[float] {default=0.1}: maximum spectrum-level q-value, inclusive
  },
  "max_memory_gb": 16,      // Optional[float] {default=null}: stop Sage if its measured memory reaches this many GiB; 0 disables
  "batch_size": 1,          // Optional[int] {default=# of CPUs/2}: number of input files to load and search at once
  "threads": 8,             // Optional[int] {default=all cores}: worker threads; `--threads` overrides, RAYON_NUM_THREADS applies when neither is set
  "output_directory": "s3://bucket/prefix", // Optional[str] {default=`.`}: Place output files in a given directory or S3 bucket/prefix
  "mzml_paths": [           // List[str]: representing paths to mzML (or gzipped-mzML) files for search
    "local/path.mzML",
    "s3://bucket/PXD0000001/foo.mzML.gz"
  ]       
}
```

## Using the docker image

Sage can be used from a docker image!

```shell
$ docker pull ghcr.io/pgarrett-scripps/sage-plus:v0.1.0-beta.23
$ docker run -it --rm -v ${PWD}:/data ghcr.io/pgarrett-scripps/sage-plus:v0.1.0-beta.23 sage -o /data /data/config.json
# The sage executable is located in /app/sage in the image
```

Container images currently target Linux AMD64. Use the native ARM64 executable archive from
the GitHub release on ARM64 systems until a native multi-architecture image is available.

> `-v ${PWD}:/data` means it will mount your current directory as `/data`
> in the docker image. Make sure all the paths in your command and configuration
> use the location in the image and not your local directory

# Further Details

This documentation covers the parameters in the JSON configuration file for the proteomics search engine. The configuration file contains information about the search engine's settings, including database, enzyme, modifications, and other settings. For a complete example of a configuration file, please see the [online docs](https://sage-docs.vercel.app/docs)

## Database

- **bucket_size**: Integer. The maximum number of theoretical-fragment records in one internal search bucket (default: 8192). Values are normalized to a power of two. A mass-prefix group containing more records is split into multiple buckets with the same prefix, while smaller groups allocate only the records they contain. Tweaking this parameter can affect search performance for wide precursor or fragment searches.

The preliminary fragment index stores each fragment as a 32-bit peptide index and a 16-bit exact
mass suffix. The shared upper bits of the original `f32` mass are stored once per mass-prefix
group. Recombining the prefix and suffix reproduces the original floating-point bit pattern, so
this representation does not round or quantize fragment masses. Empty mass-prefix groups are not
stored.

### Enzyme

The enzyme section describes the digestion. It is required whenever a FASTA is digested; a
peptide-list-only search does not need it. `cleave_at`, `restrict`, `missed_cleavages` and
`semi_enzymatic` have no defaults and must be stated.

- **missed_cleavages**: Required. Integer, or `"unlimited"` to keep every peptide within the length and mass limits regardless of internal cleavage sites.
- **min_len**: Integer. The minimum amino acid (AA) length of peptides to search (default: 5).
- **max_len**: Integer, or `"unlimited"`. The maximum AA length of peptides to search (default: 50). `"unlimited"` leaves length bounded only by `peptide_max_mass` and the 255-residue limit of Sage's peptide encoding. Combined with `"missed_cleavages": "unlimited"` or `"cleave_at": ""`, every residue can start hundreds of peptides and the digest can be very large; Sage logs one warning in that case.
- **cleave_at**: Required. String. Amino acids to cleave at, `""` for a non-specific digest, or `"$"` for no digestion.
- **restrict**: Required. String. Do not cleave if one of these amino acids follows the cleavage site; `""` for none.
- **semi_enzymatic**: Required. Boolean. Also generate semi-enzymatic peptides.
- Both accept only the uppercase one-letter codes `ACDEFGHIKLMNPQRSTVWYUO`; `cleave_at` also accepts `""` and `"$"`. Ambiguity codes such as `B`, `Z`, `J` and `X`, lowercase letters and other symbols are configuration errors.
- **c_terminal**: Boolean. Cleave at the C-terminus of matching amino acids (default:true).

Example: 
```json
"database": {
  "enzyme": {
    "missed_cleavages": 2,
    "min_len": 5,
    "max_len": 50,
    "cleave_at": "KR",
    "restrict": "P",
    "c_terminal": true,
    "semi_enzymatic": false
  }
}
```

### Fragment Settings

- **peptide_min_mass**: Float. The minimum monoisotopic mass of peptides to fragment *in silico* (default: 500.0).
- **peptide_max_mass**: Float. The maximum monoisotopic mass of peptides to fragment *in silico* (default: 5000.0).
- **ion_kinds**: List of strings. Which fragment ions to produce? Allowed values: "a", "b", "c", "x", "y", "z", "z_dot" (also accepted for the last: "zdot", "z." and "z_radical", upstream Sage's name for it; Sage Plus writes "z_dot"). `"z"` is the even-electron z ion (y − NH3); `"z_dot"` is the radical z• ion (z + H) that ETD and EThcD produce, so ETD searches should usually use `["b", "y", "c", "z_dot"]`. On the dual HCD/ETD dataset PXD018176, `["b", "y", "c", "z_dot"]` gave 5,832 ETD PSMs at 1% FDR against 4,067 with `["b", "y", "c", "z"]` (+43%), with HCD scans unchanged and EThcD flat (measured for Beta 9, before the c/x/z fragment-mass fix in v0.1.0-beta.20; re-measured after it on the deposited `.raw` in [head-to-head](benchmarks/HEADTOHEAD-2026-10.md#re-measured-2026-11-14-after-the-cxz-fragment-mass-fix)). Required; there is no default.
- **min_ion_index**: Integer. Do not generate b1/bN/y1/yN ions for preliminary searching if `min_ion_index = N`. Does not affect full scoring of PSMs (default: 2).

Example:
```json
"database": {
  "peptide_min_mass": 500.0,
  "peptide_max_mass": 5000.0,
  "ion_kinds": ["b", "y"],
  "min_ion_index": 2
}
```

#### Generic fragment losses

`fragment_losses` adds water- and ammonia-style loss ions (for example b-H2O
or y-NH3) that depend on the residues a fragment contains, not on a
modification. It is off unless the key is present; without it scores,
identifications and q-values are unchanged and the two loss columns of
`results.sage.parquet` are null. It is separate from a modification's
`neutral_losses`, which keeps its own behaviour.

```json
"database": {
  "fragment_losses": {
    "Water":   {"mass": 18.010565, "sites": ["S", "T", "E", "D"], "ion_kinds": ["b", "y"], "allow_modified": false},
    "Ammonia": {"mass": 17.026549, "sites": ["R", "K", "N", "Q"], "ion_kinds": ["y"]}
  },
  "max_fragment_losses": 1
}
```

- The key (`Water`, `Ammonia`) is a label only. Formulas are not parsed:
  `mass` is the neutral mass lost, in daltons, and must be positive and finite.
- `sites` uses the modification site vocabulary (residues such as `"S"`,
  `"first_residue:E"`, `"peptide_n_term"`, `"peptide_c_term"`; motif sites are
  rejected). A fragment can carry the loss when it contains at least one site.
- `ion_kinds` must be a subset of `database.ion_kinds`.
- `allow_modified` (default false): whether a residue or terminus that carries
  any modification still counts as a site. Static labels count as
  modifications: TMT-labelled K and 15N SILAC labels (K8, R10) are correctly
  excluded from ammonia loss, while 13C-only labels (K6, R6), whose lost
  ammonia keeps its unlabelled mass, are excluded too. Set `allow_modified:
  true` on the ammonia entry to keep them (see
  [`benchmarks/FRAGMENT_LOSSES.md`](benchmarks/FRAGMENT_LOSSES.md)).
- `max_fragment_losses` (default 1): the most generic losses stacked on one
  fragment. A loss is never used more often than the fragment has sites for it.
- Loss ions are matched at the same fragment charges as the intact ions
  (`max_fragment_charge`); there is no separate charge setting.

Loss ions are never in the preliminary fragment index; they are matched only
when a candidate is fully scored. They do not change the hyperscore,
`matched_peaks` or `matched_intensity_pct`. Instead each PSM gets two
rescoring features, `matched_loss_peaks` and `loss_intensity_pct`, which the
linear discriminant uses (after the base features and before any immonium
features) and which are written to the nullable `matched_loss_peaks` and
`loss_intensity_pct` columns of `results.sage.parquet` and, as
`matched_loss_peaks` and `ln(loss_intensity_pct)`, to `results.sage.pin`
before the immonium columns and `Peptide`. Scoring loss
ions inside the hyperscore lost 1-12% of PSMs in our benchmarks, because a
loss-only match raises the matched-ion count and wrong candidates collect more
of them than the correct peptide; count-free, parent-supported and
Comet-style down-weighted variants only reached parity. The
separate features changed identifications by less than 1% at 1% FDR on HCD,
ion-trap CID and ETciD data, with no entrapment FDP inflation (see
[`benchmarks/FRAGMENT_LOSSES.md`](benchmarks/FRAGMENT_LOSSES.md)). The
setting is therefore optional and not part of the default configuration.

### Modifications

Define each modification once under its stable name in `static_mods` or
`variable_mods`. Each definition contains `mass` and a nonempty `sites` list.
The same site syntax works for static, indexed variable, and mass-offset search.
`static_mods` is required; use `{}` for a search without fixed modifications.

```json
{
  "database": {
    "static_mods": {
      "Carbamidomethyl": {"mass": 57.021464, "sites": ["C"]}
    },
    "variable_mods": {
      "Acetyl": {
        "mass": 42.010565,
        "sites": ["first_residue:K", "internal_residue:K", "protein_last:K"],
        "max_count": 2
      },
      "Phospho": {
        "mass": 79.966331,
        "sites": ["S", "T", "Y"],
        "max_count": 3,
        "neutral_losses": {"S": [97.976896], "T": [97.976896]}
      }
    },
    "max_variable_mods": 3
  }
}
```

The dictionary key is the modification identity used by localization and site
libraries. A separate `name` field is unnecessary. If present, it must equal the
key. Equal masses do not merge distinct identities. All sites in one definition
share its `max_count`, neutral losses, channel offsets, and search policy.
Use distinct names when those policies need to differ.

#### Explicit site vocabulary

| Site | Attachment |
| --- | --- |
| `K` | Any K residue |
| `first_residue:K` | First peptide residue, if K |
| `internal_residue:K` | K strictly between the first and last peptide residues |
| `last_residue:K` | Last peptide residue, if K |
| `protein_first:K` | First protein residue, if K |
| `protein_last:K` | Last protein residue, if K |
| `peptide_n_term` | Peptide N-terminal group, any boundary residue |
| `peptide_c_term` | Peptide C-terminal group, any boundary residue |
| `protein_n_term` | Protein N-terminal group |
| `protein_c_term` | Protein C-terminal group |
| `peptide_n_term:K` | Peptide N-terminal group only when the first residue is K |
| `peptide_c_term:K` | Peptide C-terminal group only when the last residue is K |
| `protein_n_term:K` | Protein N-terminal group only when the first residue is K |
| `protein_c_term:K` | Protein C-terminal group only when the last residue is K |
| `motif:N*-{P}-[ST]` | Residue marked `*`, where the protein sequence matches the motif |

Substitute any supported uppercase one-letter residue for K. Each string encodes
one complete rule. Entries are alternatives. Overlapping entries count the same
physical attachment once.

A terminal-group attachment and a modification on its adjacent residue are distinct
sites and can coexist if the limits allow it. For example,
`["peptide_n_term:K", "first_residue:K"]` allows either attachment on a peptide
starting with K. A limit of one permits alternatives, while a limit of two also
permits both simultaneously. Identical fragment evidence does not establish which
attachment occurred.

Use `["peptide_n_term", "peptide_c_term"]` to permit either terminal group regardless
of boundary residue. No residue wildcard or additional field is required.

#### Static and variable behavior

Static definitions apply at matching unoccupied sites after variable modifications,
preserving the existing variable-before-static behavior. Conflicting fixed
definitions that can occupy the same site are rejected. One name cannot appear in
both static and variable sections.

For indexed variable modifications, `max_count` limits new (exhaustive) placements of
that identity across all its sites. `max_total_count` limits all its placements,
library-supported included, and defaults to `max_count`, so a library site uses up the
`max_count` allowance unless `max_total_count` is raised. For example,
`{"max_count": 1, "max_total_count": 3}` allows up to three library acetyl sites but
only one new one. The pair mirrors the global limits: `max_variable_mods` limits exhaustive placements per peptide.
`max_total_variable_mods` limits exhaustive and library-supported placements combined
and defaults to `max_variable_mods`. `max_combinations` caps generated variants,
including the unmodified form. Existing mass-offset limitations are described below.

Optional `immonium_ions` gives the singly charged m/z of the modification's
immonium ions, used only by the opt-in [`immonium`](#immonium-ions) evidence. It takes
a list, which applies to every site of the modification, or a map from site to list,
which applies to the listed sites only. Map keys must be sites from `sites`, spelled
the same way (`"Y"`, `"internal_residue:K"`); any other key is rejected. Values must
be finite and positive. Static and variable modifications both accept it; mass-offset
modifications do not. For example:

```json
"Phospho": {"mass": 79.966331, "sites": ["S", "T", "Y"], "immonium_ions": {"Y": [216.0420]}},
"Acetyl":  {"mass": 42.010565, "sites": ["K"], "immonium_ions": [126.0913]}
```

The phosphotyrosine immonium ion at 216.0420 is a sensitive, specific marker of pY
(Steen et al. 2001, *Anal. Chem.* 73:1440); pS and pT give no comparable ion, so the
map lists only Y. The acetyl-lysine immonium ion at 126.0913 is 98% specific for acK
(Trelle & Jensen 2008, *Anal. Chem.* 80:3422); its precursor at 143.118 is not
specific and is left out.

Optional `neutral_losses` contains positive fragment-loss masses.
`neutral_loss_mode` is `optional` by default or `required` to omit the retained
fragment form. Required mode needs at least one loss. Masses and channel offsets
must be finite. Static definitions do not accept variable-only limits or policies.

`neutral_losses` takes one of two forms:

- A list, such as `[97.976896]`, applies the losses at every site of the definition.
- A map from site to list applies losses only at the listed sites. Sites left out of
  the map have no loss.

Phosphoserine and phosphothreonine lose phosphoric acid (H3PO4, 97.976896 Da)
readily in CID and HCD. Phosphotyrosine rarely does, and Unimod lists the loss for S
and T only. The map form expresses this:

```json
"Phospho": {
  "mass": 79.966331,
  "sites": ["S", "T", "Y"],
  "max_count": 3,
  "neutral_losses": {"S": [97.976896], "T": [97.976896]}
}
```

Map keys must repeat a site from `sites` exactly, positional and motif forms
included (`"first_residue:K"`, not `"K"`). Any other key is a configuration error.
The loss follows the placed site everywhere: fragment generation, scoring, and
localization. Site-determining ions used by localization carry no losses in either
form. If two sites can match the same residue, for example `"K"` and
`"protein_last:K"`, they must list the same losses.

With `neutral_loss_mode: "required"`, the map must list at least one loss in total.
Fragments at a site without losses keep their retained form, since there is nothing
to require. A mass offset with a per-site map shifts preliminary fragments by the
smallest loss only when every site has a loss; otherwise it uses the full mass.

#### Positional residue modifications

The Acetyl example includes first and internal lysines, plus protein-last lysines.
It therefore includes H3K9 when K is the first residue of `KSTGGKAPR`.
An internal-only rule would exclude that placement. Protein position is evaluated
from the digest context, independently of which enzyme generated the peptide.

Length-one and length-two peptides have no internal residues. On a length-one
peptide, first and last refer to the same residue and do not double-apply a mod.

#### Motif sites

A `motif:` site restricts a residue modification to a sequence motif, written in
PROSITE pattern syntax. Elements are separated by `-`. Exactly one single-residue
element carries a trailing `*`, which marks the modified residue.

| Element | Matches |
| --- | --- |
| `N` | That residue |
| `x` | Any residue |
| `[ST]` | Any listed residue |
| `{P}` | Any residue except those listed |
| `x(2)` | The element repeated exactly that many times |
| `<` before the first element | The motif starts at the protein N-terminus |
| `>` after the last element | The motif ends at the protein C-terminus |

```json
{
  "variable_mods": {
    "HexNAc": {"mass": 203.079373, "sites": ["motif:N*-{P}-[ST]"], "max_count": 2},
    "Phospho": {"mass": 79.966331, "sites": ["S", "T", "Y"], "max_count": 3},
    "Phospho-basophilic": {"mass": 79.966331, "sites": ["motif:R-x(2)-[ST]*"], "max_count": 1},
    "Farnesyl": {"mass": 204.187801, "sites": ["motif:C*-x(3)>"], "max_count": 1}
  }
}
```

The first rule is the N-glycosylation sequon, N followed by any residue except P and
then S or T. The second is a basophilic kinase motif, and the last is a CaaX box: a
cysteine four residues from the protein C-terminus.

A site must be written in canonical form, which the error message prints. Classes
list residues in the order `ACDEFGHIKLMNPQRSTVWYUO` (alphabetical for the standard
residues, then U and O), and exclusions such as `{P}` are used where they are shorter. The canonical string is the site key in preview output.
Motifs are allowed only in named definitions. A legacy residue-keyed section rejects
them.

Motifs are evaluated against each peptide's source protein, so a motif may extend
past either end of the peptide. `AANK` from `…AANKST…` carries a sequon although S
is not part of the peptide. A peptide shared by several proteins is eligible at a
position if any occurrence matches. Protein coordinates, library records, and site
reports keep each occurrence separately. The `<` and `>` anchors follow each
occurrence's protein coordinates, so a peptide shared between a protein terminus and
a protein interior keeps its terminal sites. When no protein is known, as for peptide
TSV input, only the peptide sequence is matched. Letters such as `X` in the FASTA
match `x` and exclusions but no listed residue.

Generated decoys carry the sites of their target, mirrored as the decoy sequence is
reversed. The target and decoy search spaces are therefore the same size, and
localization of a decoy considers the mirrored target sites. With
`generate_decoys: false`, decoy proteins from the FASTA are matched literally, like
any other protein. Decoy rows in a peptide TSV have no protein, and at search time
they cannot be told apart from decoys generated from peptide TSV targets. They are
therefore treated as reversed targets as well: the motif is matched on the reversed
decoy sequence and the sites are mirrored. A decoy row `GTGNAK` carries HexNAc at its
N because its reversal `GANGTK` holds a sequon; a decoy row `GANGTK` carries none.

Motif sites follow the same rules as other explicit sites. They share `max_count` and
the variable modification limits, work for static, indexed variable, and
mass-offset definitions, and combine with PTM site libraries and channels. A motif and
a residue rule for the same residue in one definition describe one attachment, which
is counted once. Localization only moves a modification between positions that
satisfy one of its rules. Residues that fail the motif are not used as decoy
localization sites, because they are the same residue as the target sites.
Only residues are motif attachments. Terminal groups use the terminal site names.

#### Mass offset modifications

Set `search_mode` to `mass_offset` on a named variable definition:

```json
{
  "variable_mods": {
    "Phospho": {
      "mass": 79.966331,
      "sites": ["S", "T", "Y"],
      "search_mode": "mass_offset"
    },
    "Oxidation": {"mass": 15.994915, "sites": ["M"]}
  }
}
```

An offset is searched at scoring time instead of expanded into the fragment index.
Each spectrum is searched against a translated precursor window with both shifted
and unshifted fragment lookups. Every eligible placement competes as a candidate.
Offsets and ordinary indexed candidates are scored and target-decoy competed together.

At most one offset copy is placed on a peptide. This is independent of `max_count`,
`max_variable_mods`, `max_total_variable_mods`, and `max_combinations`, which govern
indexed modifications. Multiple offsets are not combined. Offset and indexed
modifications can coexist at different unoccupied sites.

Offsets follow explicit sites and typed library restrictions. They require nonzero
mass, cannot use `channel_offsets`, and are limited to 254 distinct definitions.
Fragments retain the offset mass, or mass minus the first required neutral loss
(per-site maps: see neutral losses above).
The placed peptidoform supplies mass error, FDR, quantification, localization, and
output identity. The offset is not reported as precursor mass error. Prefiltering
uses the same offset-aware retrieval.

##### Recipe: crosslinker monolinks (DSSO, DSBU)

A monolink (dead-end) is a crosslinker with one arm on the peptide and the other
arm quenched by water, ammonia or Tris. Each quenched form is a fixed mass on K or
the protein N-terminus, so monolinks can be searched as mass offsets without a
crosslink search. The cleavable spacer adds optional fragment losses that leave a
stub on the peptide.

```json
{
  "variable_mods": {
    "DSSO_hydrolyzed": {
      "mass": 176.014330,
      "sites": ["K", "protein_n_term"],
      "search_mode": "mass_offset",
      "neutral_losses": [122.003770, 90.031700, 72.021135]
    },
    "DSSO_Tris": {
      "mass": 279.077658,
      "sites": ["K", "protein_n_term"],
      "search_mode": "mass_offset",
      "neutral_losses": [225.067098, 193.095028]
    }
  },
  "isotope_errors": [0, 2]
}
```

| Crosslinker | Quench | Mass | Neutral losses |
| --- | --- | --- | --- |
| DSSO | Hydrolyzed (water) | 176.014330 | 122.003770, 90.031700, 72.021135 |
| DSSO | Amidated (ammonia) | 175.030314 | 121.019754, 89.047684 |
| DSSO | Tris | 279.077658 | 225.067098, 193.095028 |
| DSBU | Hydrolyzed (water) | 214.095357 | 129.042593, 103.063329 |
| DSBU | Amidated (ammonia) | 213.111341 | 128.058577, 102.079313 |
| DSBU | Tris | 317.158685 | 232.105921, 206.126657 |

The DSBU losses leave the Bu (85.052764) or BuUr (111.032028) stub on the peptide.
The losses are optional, so fragments that kept the whole monolink still match.
The neutral losses can be dropped if the spectra do not show stub ions.

Add the amidated form only if the sample was quenched with ammonia or ammonium
bicarbonate. It is 0.984 Da lighter than the hydrolyzed form, which is
close to one isotope spacing. With `isotope_errors: [0, 2]`, a hydrolyzed monolink
picked on its second isotope can match as amidated: in one DSSO test, 135 of 299
amidated PSMs were hydrolyzed monolinks. Either leave amidated out, or set
`isotope_errors` to `[0, 0]` when it is included.

On a DSSO crosslinked peptide library (Q Exactive HF-X, stepped HCD), searched
with K sites only, the counts of target PSMs at 1% FDR were:

| Search | PSMs | With a monolink |
| --- | --- | --- |
| No monolinks | 130 | 0 |
| Hydrolyzed only | 791 | 666 |
| Hydrolyzed, Tris, amidated | 973 | 849 |

Monolink rows are ordinary PSMs: the modification name appears in `peptide`, and
localization and site reports treat it like any other variable modification.

#### Preview modification placement

```shell
sage config.json --preview-modifications KSTGGKAPR
sage config.json --preview-modifications ASQKSTGGK --peptide-position cterm --preview-limit 100
sage library-config.json --preview-modifications KSTGGKAPR --preview-protein P68431 --preview-start 9
```

Preview prints explicit rules, eligible physical sites, limits, and bounded generated
variants without reading spectra. `--peptide-position` supplies protein boundary
context and defaults to `internal`. Preview does not read the FASTA. For motif sites,
pass the neighbouring protein residues with `--preview-before` and `--preview-after`,
for example `--preview-modifications AANK --preview-after ST`. Residues that are not
supplied are unknown and never satisfy a motif. Library preview loads the configured TSV or
Parquet library and requires an accession and one-based peptide start coordinate.
It trusts the supplied sequence and boundary context rather than loading a FASTA.
The limit ranges from 1 to 10000. `truncated` reports when returned variants were
limited. Static and variable occupancy is reflected in generated variants.

#### Symbol-keyed configurations

The basic symbol-keyed form still loads for simple searches. Sage Plus does not aim to
accept upstream Sage configurations: the two have diverged, and new options are added only
as named definitions. Keys are a residue or a terminal symbol (`^ $ [ ]`, optionally
followed by a residue). Static values are masses; variable values are mass arrays,
for example `"static_mods": {"C": 57.021464}` and `"variable_mods": {"M": [15.9949]}`.

Sage Plus-only extensions of this syntax were replaced by named definitions in Beta 6
and are rejected since Beta 10, with an error that suggests the named form:

- `~K` keys and explicit-site keys such as `first_residue:K` in a symbol-keyed map.
- Object values, such as `{"C": {"mass": 57.021464, "name": "Carbamidomethyl"}}` or
  `{"M": [{"mass": 15.9949, "max_count": 1}]}`. Move `name`, `max_count`, neutral
  losses, channel offsets, and search or site modes into a named definition.

Do not mix named and symbol-keyed entries within one section. There is no automatic
converter. To rewrite a symbol-keyed entry as a named definition, map its key to an
explicit site:

| Symbol key | Explicit site |
| --- | --- |
| `K` | `K` |
| `^`, `$` | `peptide_n_term`, `peptide_c_term` |
| `[`, `]` | `protein_n_term`, `protein_c_term` |
| `^K`, `$K` | `first_residue:K`, `last_residue:K` |
| `[K`, `]K` | `protein_first:K`, `protein_last:K` |
| `~K` (no longer accepted) | `internal_residue:K` |

#### Modification channels

Both static and variable definitions may contain `channel_offsets`. Effective mass
is the base mass plus the selected offset. All channel-aware modifications on one
peptide resolve to one coherent channel.

```json
{
  "static_mods": {
    "SILAC-K": {
      "mass": 0.0,
      "sites": ["K"],
      "channel_offsets": {"light": 0.0, "heavy": 8.014199}
    },
    "SILAC-R": {
      "mass": 0.0,
      "sites": ["R"],
      "channel_offsets": {"light": 0.0, "heavy": 10.008269}
    }
  }
}
```

All channel dictionaries must contain the same names and at least two chemically
distinct channels. The unique channel whose offsets are all zero is the reference.
Variable channel modifications consume normal indexed-modification budgets.
Zero-offset duplicates are searched once while channel partners remain available
for LFQ. Complete incorporation and fixed mass shifts are assumed. Partial
incorporation and isotope-purity correction are not modeled.

#### PTM site libraries

A library contains observed locations. Modification chemistry and search settings
remain in the named definitions. `site_mode` selects:

- `exhaustive`, the default, generates candidates from the configured sites.
- `library` requires a matching typed library attachment as well as a configured site.
- `both` allows exhaustive placement and recognizes matching library-supported sites.

Set `database.ptm_library` to `{"path": "sites.tsv", "strict": true}`; `path` is required and
`strict` defaults to true, which turns a library record that matches no searched site into an
error instead of a warning.
TSV, TSV.gz, and Parquet are supported. When a library is configured, indexed
variable modifications require `max_count`. Names are supplied by dictionary keys.
Library-supported indexed placements bypass `max_variable_mods` but still consume
`max_total_variable_mods` and the shared per-modification limit. Library evidence
never overrides the configured site restrictions.

Beta 6 writes five columns: `protein`, `position`, `residue`, `modification`, and
`attachment`. Position is a one-based protein coordinate. Modification is the exact
configured identity. Attachment is `residue`, `peptide_n_term`, `peptide_c_term`,
`protein_n_term`, or `protein_c_term`. Additional evidence columns may be present.

For a terminal-group record, position identifies its adjacent boundary residue.
A peptide N-terminal record supports only peptides starting there, and a C-terminal
record supports only peptides ending there. Protein-terminal records additionally
require the corresponding protein-terminal digest context. Terminal observations
are exported with peptide-terminal attachment names and remain constrained by the
configured protein-terminal rules when reused.

A residue observation never supports a terminal-group attachment at the same
coordinate. Library unions must include attachment in their identity key.
Legacy four-column libraries are read as residue attachments. Manually authored
legacy terminal libraries must add explicit attachment values before reuse.
Consumers that insist on exactly four columns need an update before reading Beta 6
output. Do not silently discard attachment when merging libraries.

With localization enabled, FASTA searches emit
`results.sage.ptm-library.tsv` and `results.sage.ptm-library.parquet`.
The typed Parquet library embeds schema version 2, and the site reports
(`ptm_sites`, `protein_sites`) embed version 3. Equal-scoring or
indistinguishable attachment alternatives are excluded from the reusable library,
even with a permissive localization threshold. Preserve the named definitions
alongside the library, because the location table does not embed chemical masses.

### Decoys

- **decoy_tag**: String. The tag used to identify decoy entries in the FASTA database (default: "rev_").
- **generate_decoys**: Boolean. If true, ignore decoys in the FASTA database matching `decoy_tag`, and generate internally reversed peptides (default: true).

### FASTA

- **fasta**: String. The path to the FASTA file, either a local path or s3 object URI.
- **entrapment_fasta**: String. Path to a FASTA of entrapment proteins — a proteome that cannot
  be in the sample (default: unset). Its proteins are ordinary targets with their own decoys, so
  target-decoy competition stays fair; because no discovery of one can be true, the discoveries
  of each class estimate how well the search controlled its false discovery rate. Every PSM says
  whether its peptide is entrapment, in `is_entrapment`, and `run-summary.json` reports the
  estimate for PSMs, peptides and proteins. Unset leaves every output column as it was. See
  [Entrapment proteins](#entrapment-proteins).
- **variant_fasta**: String. Path to a FASTA of variant proteins — sample proteins carrying
  sequence variants, such as single amino acid variants, frameshifts or fusions (default:
  unset). Its proteins are ordinary targets with their own decoys. A peptide is a variant
  peptide only when every protein it belongs to is a variant protein; its PSMs get a separate,
  class-specific q-value in `variant_spectrum_q` and `variant_peptide_q` and are kept out of
  protein inference. Entries must be whole protein sequences. Needs generated decoys
  (`generate_decoys: false` is refused) and `database.fasta`, and cannot be combined with
  `database.peptides`. Unset leaves every output as it was. See [Variant proteins](#variant-proteins).
- **contaminant_fasta**: String. Path to a FASTA of common contaminant proteins, searched
  alongside `fasta` (default: unset). Its proteins are ordinary targets with the same enzyme,
  modifications and decoy rules; what it adds is that every PSM says whether its peptide
  belongs to a contaminant, in the `is_contaminant` column, and `run-summary.json` reports the
  contaminant percent of the confident PSMs for the run and per file. Unset leaves every output
  column as it was. One is bundled, `assets/contaminants/universal-contaminants.fasta`, and
  searched only when this key names it. See [Contaminant proteins](#contaminant-proteins) and
  [The bundled contaminant FASTA](#the-bundled-contaminant-fasta).
- **clip_n_term_met**: Boolean. Also digest each protein without its initiator methionine
  when the second residue is G, A, S, T, C, P, or V. The added peptides start at residue 2
  and are protein N-terminal. Enzymatic digests only (default: true). See
  [Initiator methionine clipping](#initiator-methionine-clipping).
- **expand_ambiguous_residues**: Boolean. Search peptides containing B, Z or X as every
  sequence they may stand for (default: false, such peptides are dropped). See
  [Ambiguous residues](#ambiguous-residues).
- **max_ambiguous_variants**: Integer. Peptides that expand into more sequences than this are
  dropped (default: 20; values below 1 become 1).
- **merge_isoleucine_leucine**: Boolean. Merge peptides that differ only in I, L and J into
  one peptide listing all their proteins (default: true). See
  [Ambiguous residues](#ambiguous-residues).
- **prefilter**: Boolean. Retain only peptides that match the spectra well enough to be worth
  searching before building the search index (default: false). The spectra are indexed once, and proteins are
  streamed through the spectrum index in parallel: each protein is digested, modified, and
  checked on its own, and only its survivors are kept, so neither the whole digest nor a
  fragment index for discarded peptides is ever held. A peptide is kept when one precursor hypothesis (charge, isotope error, mass
  offset) of a spectrum has at least `prefilter_min_matched_peaks` preliminary fragment matches,
  counted as the search counts them. Targets, paired decoys, and label-channel partners are
  retained together. The default of four matches keeps a small fraction of a large database and
  can drop a few weak identifications. With `prefilter_min_matched_peaks: 1` and no
  `prefilter_max_peaks`, every peptide that could enter the preliminary search is kept, and the
  results equal a full database search.
  The spectrum index is limited to a quarter of `max_memory_gb`, or 8 GiB without a limit. Larger
  inputs are indexed in file batches, and the proteins are streamed once per batch. Spectra read by the
  prefilter are kept for the search, from the first file batch up to the same budget, so those
  files are read and processed once. If keeping them would push the final fragment index past
  the memory limit, they are released and read again by the search.
  Digests whose sequence, or generated decoy sequence, occurs more than once in the database
  (shared peptides, repeated proteins, decoy collisions) are tested one copy at a time while
  streaming; only the sequences some copy could match are then grouped with every digest that
  shares the sequence or its decoy, and each group is filtered as a small database of its own,
  as a whole-database digest would filter it, so results are unchanged. With a `motif:`
  modification rule, whose sites depend on the protein around each copy, every shared sequence
  is grouped and filtered this way instead (logged; it needs more memory on large databases).
  The prefilter's log counts reflect this: "peptides checked" leaves out the peptides of shared
  sequences no copy could match, and "shared sequences handled together" counts only the
  digests of the groups that were built.
- **prefilter_chunk_size**: Deprecated and ignored; accepted so older configurations parse.
- **prefilter_min_matched_peaks**: Integer. Preliminary fragment matches one precursor
  hypothesis of a spectrum needs to keep a peptide (default: 4, and never more than
  `min_matched_peaks`). Preliminary fragments skip the first `min_ion_index` ions, so this counts
  fewer ions than `min_matched_peaks`. Set it to 1 for results identical to a full search.
- **prefilter_max_peaks**: Integer. Only each spectrum's most intense peaks are used by the
  prefilter (default: every processed peak). Fewer peaks make the spectrum index smaller and
  faster and keep fewer peptides.
- **prefilter_low_memory**: Deprecated and ignored. Prefiltering always uses compact survivor
  tracking.

## Quantification

The quant section is optional and should be specified only if TMT or LFQ is used. Precursor channel
chemistry remains on modification definitions through `channel_offsets`. LFQ automatically becomes
channel-aware when these offsets are configured.


- **tmt**: String or object. One of "Tmt6", "Tmt10", "Tmt11", "Tmt16", or "Tmt18" (default: null). `{"User": [126.1277, 127.1248, ...]}` quantifies a
  custom set of reporter ions instead, given as their monoisotopic masses. A custom set carries no reagent mass, so its label is not added to the
  search as a modification, and its quantification columns are named `user_1`, `user_2`, ... instead of `tmt_1`, `tmt_2`, ...
- **tmt_settings**: Object containing TMT-specific settings.
  - **level**: Integer. The MS-level to perform TMT quantification on (default: 3).
  - **sn**: Boolean. Use Signal/Noise instead of intensity for TMT quantification. Requires noise values in mzML (default: false).
- **lfq**: Boolean. Perform MS1 feature quantification. This is label-free without channel-aware
  modifications and channel-aware when `channel_offsets` are configured (default: false).
- **lfq_settings**: Object containing LFQ-specific settings.
  - **peak_scoring**: String. The method used for scoring peaks in LFQ, one of: "Hybrid", "RetentionTime", "SpectralAngle", "Intensity" (default: "Hybrid").
  - **integration**: String. The method used for integrating peak intensities, either "Sum" or "Apex" (default: "Sum").
  - **spectral_angle**: Float. Threshold for the spectral angle similarity measure, ranging from 0 to 1 (default: 0.7).
  - **ppm_tolerance**: Float. Tolerance for matching MS1 ions in parts per million (default: 5.0). A file gets a warning, in the log and in `run-summary.json` `warnings` with code `lfq_ms1_error_outside_window`, when fewer than half of the MS1 peaks of its identified precursors are within this tolerance of the theoretical m/z. The peaks are the most intense ones within 30 ppm, one per peptide and charge at 0.1% spectrum q-value, and at least 200 are needed. The warning changes no result.
  - **ppm_window**: `"fixed"` (default) or `"centered"`. `fixed` searches `ppm_tolerance` around the theoretical m/z. `centered` moves that window, in each file, by the file's own MS1 mass error: a line in m/z through the errors of the MS1 peaks that the warning above is measured on. A file with fewer than 200 measured precursors, or with fewer than half of its errors within 5 ppm of the line, keeps the fixed window; the run log says which window each file got. Use `centered` when files get the warning `lfq_ms1_error_outside_window`. It finds more, and more of what it finds is wrong: in a search of 9 TripleTOF 6600 runs (PXD028735: 8 human, yeast and *E. coli* mixtures and one pure *E. coli* run; 4 of the 9 get the warning), precursors with an intensity in every mixture run rose from 10,487 to 18,809, and the median CV of the precursors quantified both ways fell from 0.310 to 0.144. False transfers, human and yeast precursors given an intensity in the pure *E. coli* run at 1% `extraction_q_value`, rose from 0.47% to 1.10%. Without the warning keep `fixed`. `ppm_window` is written to `results.json` only when it is `centered`.
  - **rt_pct_tolerance**: Float. Symmetric retention-time tolerance for match-between-runs, as a percentage of total gradient length (default: 0.5). For example, `0.5` searches +/-0.5% around the aligned retention time.
  - **mbr**: Boolean. Trace identified precursors into runs without direct MS2 evidence. Set this to `false` to quantify a precursor only in runs where it was identified (default: true).
  - **peptide_q_value**: Float from 0 to 1. Peptide q-value a PSM must reach before its precursor is quantified and traced (default: 0.01).
  - **mobility_pct_tolerance**: Float. Symmetric ion-mobility tolerance for matching MS1 ions, as a percentage of the precursor 1/K0 (default: 1.0).
    It applies only to inputs that carry ion mobility; for others it is ignored.
  - **combine_charge_states**: Boolean. Quantify all charge states of a peptide together (default: true). With `false`, each peptide-charge precursor
    in the `precursor_charge` range is quantified separately.
  - **recenter_on_apex**: Boolean. Experimental. Center each LFQ peak on its MS1 elution apex rather than on the MS2 identification RT (default: false). With MBR, the traced window is centered on the median aligned identification RT across files instead of the single most confident PSM. In each identified file, Sage climbs from the identification bin to the apex of the isotope-consistent trace; the cross-run apex is the median of those apexes, each identified file is aligned on its own apex, and files without an identification get the usual warp search towards the aligned identified traces. Integration bounds follow the summed trace down to a valley or half the apex height, with no fixed bin caps. Shifted decoys are picked from the same identification bins. On the PXD028735 HYE benchmark it picked a point more than half a peak width from the true apex for 6% of MS2-confirmed rows (12% by default), gave 2% more precursors at 1% and similar ratio accuracy, but slightly more foreign-species rows in the human-only control at `extraction_q_value` <= 0.01 (3.2% vs 2.6%), so it stays off by default. On 15 min timsTOF E. coli replicates it raised the median replicate CV from 0.171 to 0.269 on the same precursors, so leave it off for timsTOF data.

Example: 
```json
 "quant": {
    "tmt": "Tmt16",
    "tmt_settings": {
      "level": 3,
      "sn": false
    },
    "lfq": true,
    "lfq_settings": {
      "peak_scoring": "Hybrid",
      "integration": "Sum",
      "spectral_angle": 0.7,
      "ppm_tolerance": 5.0,
      "rt_pct_tolerance": 0.5,
      "mbr": true
    }
  }
```

### What quantification does not do

- **No protein rollup.** TMT reporter intensities are per PSM row in `results.sage.parquet`, and
  LFQ intensities are per precursor and file in `lfq.parquet`. Sage does not combine them into
  peptide or protein abundances. Use `proteins` or `protein_groups` to aggregate downstream.
- **No normalization.** LFQ intensities are integrated MS1 signal, and TMT values are raw reporter
  intensities (or signal-to-noise with `sn`). Sage applies no between-file, between-channel or
  total-intensity scaling, and no reporter isotope-impurity correction.
- **No imputation.** A missing LFQ signal is null, never zero.


## Precursor Tolerance

- **precursor_tol**: Required. Dictionary with "ppm", "da" or "pct" as the key, and a list of two numbers as the value. `pct` is a percentage of the
  precursor mass, so `{"pct": [-0.001, 0.001]}` is the same window as `{"ppm": [-10, 10]}`.
  - Example: Tolerance of [-500, 100] in daltons.
    ```json
    "precursor_tol": {
      "da": [-500, 100]
    }
    ```

## Fragment Tolerance

- **fragment_tol**: Required. Dictionary with "ppm", "da" or "pct" as the key, and a list of two numbers as the value. `pct` is a percentage of the
  fragment mass, so `{"pct": [-0.001, 0.001]}` is the same window as `{"ppm": [-10, 10]}`. `immonium.tolerance` and a `diagnostic_ions` entry's
  `tolerance` take the same three forms.
  As for `precursor_tol`, the window is applied to the experimental mass: a theoretical fragment
  matches when it lies in `experimental + [lo, hi]`, in candidate selection, scoring, PTM
  localization, immonium ions and diagnostic ions alike (`immonium.tolerance` and a
  `diagnostic_ions` entry's `tolerance` follow the same rule). A symmetric
  tolerance is the same either way round; an asymmetric one is not. For example, a run whose
  fragments read 10 ppm high (experimental minus theoretical about +10 ppm) needs `[-20, 0]`,
  not `[0, 20]`.
  For TOF data, 50 ppm is wider than needed. On 6 TripleTOF 6600 runs, 20 ppm gave 4.2% more PSMs at 1% FDR than 50 ppm.
  On 2 Synapt XS runs, 30 ppm gave 2.5% more than 50 ppm and 15 ppm gave 5.3% fewer (PXD028735, profile spectra
  centroided by Sage Plus; the Synapt comparison was exploratory).
  - Example: Tolerance of [-10, 10] in parts per million.
    ```json
    "fragment_tol": {
      "ppm": [-10, 10]
    }
    ```

## Isotope Errors

- **isotope_errors**: List of two integers. The C13 isotopic envelope to consider for precursor (default: [0, 0]).
  - Example: Consider -1 and up to +3 C13 isotopes (-1/0/1/2/3).
    ```json
    "isotope_errors": [-1, 3]
    ```

**NOTE**: Searching with isotope errors is slower than searching with a wider precursor tolerance that encompasses the isotope errors, e.g. `"da": [-3.5, 1.25]`. Using the wider precursor tolerance will generally increase the number of confidently identified PSMs as well.

## Other Settings

Note on the settings below:

Retention-time alignment and prediction are separate features. Alignment runs when `retention_time_alignment` is set, when `predict_rt` is true (the default), or when LFQ is enabled; setting `retention_time_alignment` aligns observed times even when `predict_rt` is false. When no method is specified, nonlinear alignment is used, and `results.json` records the method that ran.

- **deisotope**: Boolean or object. Perform scored averagine deisotoping and charge state deconvolution on MS2 spectra (default: true). Use `false` to disable deconvolution or an object to tune the bounded isotope-envelope scoring. Sage excludes the reporter-ion region from MS2 deisotoping when TMT or iTRAQ quantification is configured.

  ```json
  "deisotope": {
    "enabled": true,
    "ppm_tolerance": 10.0,
    "max_charge": null,
    "min_envelope_peaks": 2,
    "max_envelope_peaks": 4,
    "min_score": 0.45,
    "max_isotope_log2_ratio": 1.5
  }
  ```

  `ppm_tolerance` controls isotope-spacing matches. `max_charge` optionally caps the precursor-derived charge search. Envelope sizes are bounded between two and four peaks. `min_score` is the minimum Bhattacharyya isotope-pattern score required to merge an envelope and treat its charge as known. `max_isotope_log2_ratio` limits the difference between observed and averagine-predicted adjacent isotope ratios. Boolean `true` uses the object defaults shown above. When mzML or mzMLb provides the fragment charge binary array `MS:1000516`, positive values constrain isotope-envelope assignment and are used directly for charge-aware fragment matching. Zero values remain unknown and use scored inference.
- **chimera**: Boolean. Search for chimeric/co-fragmenting PSMs (default: false).
- **score_type**: `"SageHyperScore"` (default) or `"OpenMSHyperScore"`. Which hyperscore formula ranks candidates. The Sage form multiplies the
  summed b and y intensities; the OpenMS form adds them. Both add the log factorials of the matched b and y counts. Changing it changes every score,
  so q-values and identifications are not comparable between the two.
- **override_precursor_charge**: Boolean. Ignore the precursor charge annotated in the file and search every scan at each charge in
  `precursor_charge` instead (default: false). Without it, an annotated charge is used and `precursor_charge` applies only to scans that have none.
- **write_report**: Boolean. Write the interactive HTML report `results.sage.report.html` next to the other outputs (default: false). The report
  summarizes identifications, score distributions and the fitted models at 1% q-value.
- **wide_window**: Boolean. Ignore `precursor_tol` and search spectra in wide-window/dynamic precursor tolerance mode (default: false). All-ion MS2 spectra of vendor files (Waters MSe, Agilent All Ions, Thermo AIF), which have an isolation window and no selected ion, are searched only with this on; otherwise they are left out with a warning.
- **dia**: Object. Opt-in DIA pseudo-spectrum search (default: off). See [DIA pseudo-spectrum search](#dia-pseudo-spectrum-search).
- **predict_rt**: Boolean. Use retention time prediction model as a feature for LDA (default: true).
- **diagnostic_ions**: Boolean or list. Search raw MS2 spectra for diagnostic ions and write `diagnostic_ions.tsv` (default: false). `true` uses the built-in ions below; a list of `{name, mz, tolerance}` objects replaces them. `tolerance` takes the same form as `fragment_tol` and defaults to `{"ppm": [-20, 20]}`. See [Diagnostic ions](#diagnostic-ions-diagnostic_ionstsv).
  - Built-in ions (singly charged m/z): `HexNAc` 204.0867, `HexNAc_fragment` 138.0550, `Hex` 163.0601, `NeuAc` 292.1027, `acetyl_K_immonium` 126.0913, `phospho_Y_immonium` 216.0426. TMT reporter ions are not included; use `quant.tmt` for those.
  - Example:
    ```json
    "diagnostic_ions": [
      {"name": "HexNAc", "mz": 204.0867},
      {"name": "HexHexNAc", "mz": 366.1395, "tolerance": {"da": [-0.01, 0.01]}}
    ]
    ```
- **in_source**: Boolean or object. Flag the PSMs that are in-source fragmentation or in-source neutral loss products of a longer co-eluting peptide, in the `in_source_parent_peptide` and `in_source_type` columns of `results.sage.parquet` and `lfq.parquet` (default: on for a semi-enzymatic or non-specific digest, off otherwise). `true` and `false` override that default. Nothing is removed, rescored, requantified or reweighted: the annotation is there for you to filter or group on, and the two columns are null when it is off. See [In-source fragmentation](#in-source-fragmentation).
  - `rt_tolerance`: Float greater than 0. Co-elution tolerance in the file's retention-time units, used where a product and its parent were not both quantified in the file. Without it, each file's tolerance is derived from the spread of its own repeated peptides.
  - `apex_fwhm_fraction`: Float greater than 0. Co-elution tolerance where both were quantified, as a fraction of the peak width (default: 0.25). Two peaks co-elute when their apexes are closer than this fraction of the narrower peak's full width at half maximum.
  - `rescue`: Boolean. After the search, search each file's unidentified MS2 spectra a second time for the in-source products of its confident peptides, each only where its parent elutes (default: false). Rescued PSMs get their own target-decoy q-values and never enter the main FDR, protein inference or quantification. Setting it also turns the annotation on. See [In-source rescue](#in-source-rescue).
- **immonium**: Boolean or object. Record, for every PSM, which immonium ions its peptide explains, in seven `immonium_*` columns of `results.sage.parquet` and five `.pin` columns, and add the counts to the linear discriminant (default: false). `true` uses the defaults below. See [Immonium ions](#immonium-ions).
  - `rescore`: Boolean. Add the five immonium counts to the linear discriminant (default: true). `false` only reports them; scores and q-values are then those of a search without `immonium`.
  - `residue_ions`: Boolean. Global switch for the unmodified-residue ions of P, V, L/I, H, F, Y and W (default: true). With `false`, only the modified-residue ions are used, and at least one modification must declare `immonium_ions`.
  - `tolerance`: Same form as `fragment_tol`, which it defaults to.
  - Modified-residue ions are declared on the modification with `immonium_ions` (see [Modifications](#static-and-variable-behavior)); there are none by default.
  - Example:
    ```json
    "immonium": {"rescore": true, "residue_ions": true}
    ```
- **ion_mobility_model.enabled**: Boolean. Fit and use the ion-mobility model when mobility observations are present (default: true). Set this to `false` to keep observed mobility data without fitting predictions.
  - Example:
    ```json
    "ion_mobility_model": {
      "enabled": false
    }
    ```
- **retention_time_model**: Object. Tunes the retention-time prediction model fitted when `predict_rt` is true. `features` selects the sequence feature
  set: `"basic"` (default), `"physicochemical"` or `"additive_ptm"`; `folds` is the number of peptide-grouped cross-validation folds (default: 3, from 2 through 10); `seed`
  seeds the deterministic peptide-level fold assignment (default: 42); `ptm_regularization` is the ridge penalty on additive variable-PTM retention-time
  offsets (default: 25.0). Alignment is a separate setting, `retention_time_alignment`.
- **ion_mobility_model**: Object. The same four fields with the same defaults for the ion-mobility model, plus `enabled` (default: true) and
  `min_training_psms`, the fewest high-confidence mobility observations required before a model is fitted (default: 200). Below that, observed
  mobility is reported and no prediction is made.
- **retention_time_alignment**: Method used to align observed retention times across experiments (default: `"nonlinear"`). `"nonlinear"` rejects outlier landmarks with a robust affine fit, then fits a monotone piecewise-linear warp; runs with fewer than 16 shared landmarks, or landmarks spanning less than a quarter of the gradient, use the robust affine fit alone, and single-file searches are left unwarped. `"linear"` restores the ordinary least-squares alignment that was the default before Beta 9. Setting this field enables alignment even when `predict_rt` is false. `run-summary.json` records the method used under `models.retention_time_alignment`.
- **mass_recalibration**: `"off"` (default), `"static"`, `"linear"`, or `"auto"`. Correct precursor and fragment m/z during the search. Each file is first searched on a sample of up to 25,000 MS2 spectra with a precursor, stratified by acquisition group: each group keeps its share of the sample (at least one spectrum), taken at even positions across its own spectra, so interleaved scan cycles cannot be sampled unevenly; rank-1 target PSMs at 1% Poisson spectrum q-value supply signed precursor errors (isotope error 0, no mass offset) and per-PSM median signed fragment errors. Q-values are computed within each acquisition group, so a low-accuracy group searched with a wide fragment window cannot swamp an accurate group with decoys; the precursor model is fitted on the union of every group's confident PSMs and each fragment model on its own group's. Every PSM is assigned to a fit or validation set (30%) by a stable hash of its spectrum ID. Each file gets one precursor model and one fragment model per acquisition group, where a group is the MS2 mass analyzer (Orbitrap, Astral, TOF, ion trap) and activation (HCD, CID, ETD, EThcD, ETciD) of the spectrum. Groups are read from the Thermo filter string (mzML `MS:1000512`, mzMLb, Thermo RAW), otherwise from mzML or mzMLb instrument configurations (scan `instrumentConfigurationRef` or the run default; the Astral analyzer is `MS:1003379`) and precursor activation terms; Bruker TDF is TOF/CID. An unknown analyzer is not treated as low accuracy, so the `unknown/unknown` group is fitted and validated like any other. Resolution and AGC target are not part of the key: they are rarely recorded per scan and would split files too thinly. Each group's fragment model is selected independently with the same gates below, so an ion-trap CID group and an Orbitrap HCD group in the same file never share a pooled correction. Ion-trap groups are never corrected (`skipped: "low_accuracy_analyzer"`), groups with too few PSMs keep no correction (`"too_few_psms"`), and spectra whose group has no model are left uncorrected. The precursor model stays per file because precursor m/z comes from the survey scan. The mode sets the most flexible model allowed:
  - `static`: one ppm offset.
  - `linear`: offset plus linear terms in retention time and/or m/z.
  - `auto`: additionally a smooth additive curve in retention time and/or m/z (piecewise linear, at most five intervals, curvature penalty). There are no RT-by-m/z surfaces.

  A more flexible model is accepted only when it lowers the validation median absolute residual (2% for static, 5% for each further step), no retention-time or m/z tercile gets more than 2% worse, and there are enough PSMs (50 static, 200 linear, 1,000 smooth with 50 per interval) spread over at least 10 minutes and 100 m/z (200 for fragments). Otherwise the next simpler model, or no correction, is kept. The accepted form is refit on all inlier PSMs, is flat outside the fitted range, and is capped at the tolerance half-width (fragment Da tolerances are converted at m/z 2000). A Da precursor tolerance disables the precursor model. The full search then reruns with corrected masses on targets and decoys alike, using the configured tolerances; the preliminary prefilter is widened by one tolerance half-width on each side (the precursor window only for ppm tolerances) so corrected windows remain covered. Wide-window searches ignore this setting. Chosen models, candidate validation scores, and residual bins are written per file (fragment: one entry per acquisition group, with `analyzer`, `activation`, and `spectra`) to `run-summary.json` under `models.mass_recalibration`, and the post-search mass-error feature alignment is then fitted on the errors left after correction, so drift a simpler search-time model leaves (for example, retention-time drift under `static`) and groups left uncorrected are still aligned.
- **min_peaks**: Integer. Only process MS2 spectra with at least N peaks (default: 15).
- **max_peaks**: Integer. Take the top N most intense MS2 peaks to search (default: 150).
- **min_matched_peaks**: Integer. The minimum number of matched b+y ions to use for reporting PSMs (default: 4).
- **max_fragment_charge**: Integer. The maximum fragment ion charge states to consider (default: null - use precursor z-1).
- **report_psms**: Integer. The number of PSMs to report for each spectrum. Higher values might disrupt LDA (default: 1).
- **protein_grouping**: Boolean. Group proteins by IDPicker parsimony before protein-group FDR (default: true). See [Protein inference](#protein-inference).
- **protein_grouping_peptide_fdr**: Float from 0 to 1. Peptide q-value below which peptides seed the first grouping pass (default: 0.01).
- **record_input_hashes**: Boolean. Record the SHA-256 of every local spectrum file in the output provenance (default: false). It reads each file once more, at about 0.36 GB/s per core. The FASTA and other database files are always hashed. See [Output provenance](#output-provenance).
- **annotate_matches**: Boolean. Write `matched_fragments.sage.parquet` for PSMs passing `output_filter.psm_q_value` (default: false). Detailed annotations are reconstructed in a batched post-FDR MS2 pass rather than allocated for every candidate during scoring. When PTM localization is also enabled, both operations share the same pass. It uses the searched spectra that have a PSM, kept in memory up to 1 GiB (about 100 MB for a file of 60,000 MS2 spectra) and within `max_memory_gb`; the files of a batch that does not fit are read again. Chimera ranks replay preceding-rank peak removal before annotation.
- **spectral_library**: Object. Build an empirical library from confident target PSMs. See [Empirical Spectral Libraries](#empirical-spectral-libraries).
- **output_filter.psm_q_value**: Float from 0 to 1. Maximum spectrum-level PSM q-value written to `results.sage.parquet` and `matched_fragments.sage.parquet` (default: 0.1). The boundary is inclusive. Set it to `1.0` to retain every scored PSM. This is an output-only filter: scoring, FDR estimation, LFQ, PTM localization, `.pin` output, and the HTML report continue to use their existing inputs and thresholds. Target and decoy PSMs that pass the threshold are retained so downstream target-decoy analyses remain possible.
- **max_memory_gb**: Number. Abort the search if Sage's measured (resident) memory reaches this many GiB. Zero disables this limit (default: disabled). It also sizes the prefilter's streamed digest and spectrum batches.
- **min_free_memory_gb**: Ignored since Beta 11 and accepted only so older configurations still parse. Keeping memory free for other programs is left to the system.
- **batch_size**: Integer. Number of input files to load and search at once. Smaller values reduce temporary spectrum memory at the cost of throughput (default: half the number of CPUs, with a minimum of one). The `--batch-size` command-line option overrides this value.
- **threads**: Integer, at least 1. Number of worker threads used for parallel work (database build, search, rescoring, quantification). The `--threads` command-line option overrides this value. When neither is set, Sage uses the `RAYON_NUM_THREADS` environment variable if present, and otherwise every core. The effective count is logged at startup (`using N worker threads`) and recorded in `run-summary.json` as `execution.rayon_threads`. `threads` does not change `batch_size`, whose default still follows the CPU count.

Sage never refuses or stops a search because of a memory estimate: database size cannot be predicted reliably, especially with PTM libraries, custom cleavages, or peptide lists. Only measured memory is checked against `max_memory_gb`. To preview database memory before a search, run `sage config.json --estimate`; it reads the FASTA, prints rough peptide, fragment, and memory counts and whether the prefilter is on, and exits without reading spectra.

## DIA pseudo-spectrum search

DIA files can be searched in two ways. The default is the wide-window search: set
`wide_window` (and usually `chimera`) and every MS2 scan is searched with its isolation
window as the precursor tolerance. The opt-in pseudo-spectrum mode instead turns each
file into DDA-like spectra before the search:

```json
"dia": { "mode": "pseudo" }
```

or `--dia pseudo` on the command line. For each file Sage Plus:

1. detects chromatographic hills on MS1 and, per isolation window, on MS2 with
   [koth](https://github.com/pgarrett-scripps/koth), and groups MS1 hills into charged
   isotope features;
2. for every feature and every window that contains its monoisotopic m/z, collects the
   fragment hills whose apex is within `apex_tolerance` cycles of the precursor apex and
   whose elution profile correlates with the precursor's at `min_corr` or better;
3. writes one centroided MS2 spectrum per (feature, window) with the feature's monoisotopic
   m/z, charge and apex retention time, and searches it closed, like DDA, with
   `precursor_tol`, `isotope_errors` and the other settings as configured.

`wide_window` and `chimera` are ignored in this mode (Sage logs a warning). Use a DDA-style
precursor tolerance such as `{"ppm": [-10, 10]}` and `"isotope_errors": [-1, 1]`. The
settings and their defaults:

```json
"dia": {
  "mode": "pseudo",       // "off" (default) or "pseudo"
  "min_corr": 0.5,        // fragment-precursor profile Pearson correlation
  "apex_tolerance": 2,    // fragment apex within this many cycles of the precursor apex
  "ms2_min_scans": 3,     // minimum consecutive scans for a fragment hill
  "min_peaks": 6,         // drop pseudo-spectra with fewer fragments
  "max_peaks": 150,       // keep the most intense fragments
  "im_tolerance": 0.03    // timsTOF: max 1/K0 difference between fragment and precursor hills
}
```

Pseudo-spectrum ids are `pseudo=<n> window=<w>`. Precursors without an MS1 isotope feature
are not searched. The mode supports Thermo RAW, mzML and mzMLb DIA files with m/z isolation
windows, and Bruker timsTOF diaPASEF `.d` directories.

For diaPASEF, every frame is first processed like [dnoise](https://github.com/pgarrett-scripps/dnoise)
v0.5.0 does, with dnoise's defaults. That means the vertical ion-mobility filter (using its MS/MS
settings for MS2 frames), then the horizontal-halo filter, then watershed centroiding in
(scan, TOF) space, so each centroid keeps its 1/K0. MS2 frames are processed per diaPASEF box:
one m/z × 1/K0 rectangle of a window group, from `DiaFrameMsMsWindows`. koth links hills by m/z
and 1/K0, and isotope features get a 1/K0 apex. A feature is paired only with boxes that contain
both its m/z and its 1/K0, and fragment hills must be within `im_tolerance` (1/K0) of the
feature's apex. MS1 frames are streamed, and MS2 frames are read one window group at a time.
`im_tolerance` has no effect on files without ion mobility.

On an Orbitrap E. coli DIA run (PRIDE PXD028735, `LFQ_Orbitrap_AIF_Ecoli_01`, 151 windows of
8 m/z), pseudo mode found 5,567 peptides at 1% FDR in 6 s with 2.3 GB peak memory. The
wide-window chimeric search found 6,975 in 30 s with 3.0 GB. The wide-window search
therefore stays the default for DIA, and pseudo mode is the fast option.

On a timsTOF diaPASEF E. coli run (PRIDE PXD070049, `LFQ_Ultra2_diaPASEF_15min_50ng_Ecoli_01`,
50 ng, 15 min), pseudo mode found 6,403 peptides in 3 min 7 s with 6.1 GB peak memory. The
wide-window chimeric search found 3,897 in 18 s with 5.8 GB using the default
`bruker_config.ms2` (one spectrum per diaPASEF window), and 6,386 in 1 min 54 s with 8.9 GB with
finer mobility splitting (see "diaPASEF spectra" below). Beta 2 to Beta 9 read diaPASEF as
timsrust's precursor-anchored spectra instead, which found 8,087 in 12 min 50 s with 16.6 GB.

When `dia` is off or absent, spectra are read and searched exactly as before and
`results.json` has no `dia` entry.

### diaPASEF spectra

Outside pseudo mode, each diaPASEF MS2 frame gives one spectrum per isolation window, summed over
the window's scan range, as in upstream Sage. The precursor m/z is the window center, the isolation
window is the full window width, and no charge is assigned, so search diaPASEF with
`wide_window`. `bruker_config.ms2.frame_splitting_params` splits each window along ion mobility:
`{"Quadrupole": {"Even": n}}` (default n = 1) cuts it into n equal scan ranges, and
`{"Quadrupole": {"UniformMobility": [[width, step], null]}}` uses overlapping 1/K0 slices of
`width` every `step`. `spectrum_processing_params.centroiding_window` merges neighboring TOF
bins. On the E. coli diaPASEF run above, with the same wide-window chimeric search:

| `frame_splitting_params` | `centroiding_window` | Spectra | Peptides at 1% | Time | Peak memory |
|---|---|---|---|---|---|
| `Even` 1 (default) | 1 | 40k | 3,897 | 18 s | 5.8 GB |
| `Even` 1 | 3 | 40k | 4,195 | 18 s | 5.0 GB |
| `Even` 2 | 1 | 80k | 4,477 | 30 s | 7.1 GB |
| `Even` 4 | 5 | 161k | 5,572 | 56 s | 6.7 GB |
| `Even` 8 | 3 | 321k | 6,092 | 1 min 43 s | 8.6 GB |
| `UniformMobility` [0.05, 0.025] | 3 | 358k | 6,386 | 1 min 54 s | 8.9 GB |

## Empirical Spectral Libraries

Set `spectral_library.enabled` to build a library directly from the spectra identified in the
current search. `--spectral-library` is a shortcut that enables the feature with the configured
values or defaults.

```json
"spectral_library": {
  "enabled": true,
  "psm_q_value": 0.01,
  "peptide_q_value": 0.01,
  "strategy": "best_psm",
  "min_matched_peaks": 6,
  "max_fragments": 20,
  "min_relative_intensity": 0.01,
  "min_consensus_psms": 1,
  "min_fragment_frequency": 0.5,
  "include_chimeric": false,
  "formats": ["sage_parquet", "mzspeclib"]
}
```

The current `best_psm` strategy groups eligible target PSMs by exact modified peptide and
precursor charge, then chooses one representative deterministically: lowest spectrum q-value,
lowest peptide q-value, highest discriminant score, highest hyperscore, and finally lowest PSM
ID. By default, only rank-one PSMs are eligible. `include_chimeric: true` also permits later
chimera ranks. The PSM and peptide cutoffs are independent of `output_filter.psm_q_value`.

The `consensus` strategy combines every eligible PSM in each peptidoform and charge group.
Retention time, aligned retention time, ion mobility, and normalized fragment intensities use
robust medians. `min_consensus_psms` controls the minimum group size. Groups of one remain valid
by default. `min_fragment_frequency` controls the fraction of supporting spectra in which a
fragment must appear before it enters the consensus spectrum.

For the selected spectrum, Sage retains matched fragments at or above
`min_relative_intensity`, keeps at most `max_fragments` by observed intensity, and reports them
in theoretical-m/z order. Intensities are normalized to the most intense retained candidate
peak. Detailed annotations are reconstructed in the same deferred MS2 pass used by matched-ion
output and PTM localization, so enabling more than one of these features does not add a separate
pass over the spectra.

Available formats are:

- `sage_parquet`: `spectral_library.sage.parquet`, the canonical long-form table with one row
  per transition. It includes source-spectrum provenance, mass-delta ProForma, precursor data,
  aligned retention time, ion mobility, q-values, supporting-PSM count, fragment identity,
  theoretical fragment m/z, and relative intensity. Its versioned schema is in
  `schemas/spectral_library.sage.v1.parquet.schema`.
- `mzspeclib`: `spectral_library.mzspeclib.txt`, a PSI mzSpecLib 1.0 text library containing
  singleton or consensus spectra and mzPAF peak annotations.

This empirical export is distinct from `database.ptm_library`, which restricts which protein
modification sites are searched and is not a spectral library.

- **ptm_localization**: Object. Configure PTM site localization and site-level reports. See [PTM Site Localization](#ptm-site-localization).
  - **enabled**: Boolean. Enable localization (default: false). The `--localize` CLI flag is a shortcut that sets this to true.
  - **psm_q_value**: Float from 0 through 1. Spectrum-level identification q-value cutoff for PSMs localized and included in the site reports (default: 0.01). It is not a PTM localization probability or false-localization-rate threshold.
  - **localization_q_value**: Float from 0 through 1. Arrangement-level false localization rate cutoff for reported PTM localizations (default: 0.01). On known-site libraries this cutoff behaves as a **rank, not a calibrated rate**: the estimate is two to three times optimistic at the default margin, and 1% and 5% select the same sites. See [PTM Site Localization](#ptm-site-localization) for the measured calibration before quoting it as a rate.
  - **min_separating_margin**: Integer, 0 or more. Fewest matched separating ions by which the best arrangement must beat the runner-up to enter the FLR competition (default: 1). See [PTM Site Localization](#ptm-site-localization).

## PTM Site Localization

When `ptm_localization.enabled` is true, sage attempts to pinpoint which physical attachment carries each variable modification on a confidently-identified peptide, analogous to MaxQuant's site tables or MSFragger/PTMProphet.

Example configuration:

```json
"ptm_localization": {
  "enabled": true,
  "psm_q_value": 0.01,
  "localization_q_value": 0.01,
  "min_separating_margin": 1
}
```

For each FDR-passing PSM (spectrum q-value ≤ `ptm_localization.psm_q_value`), and for each distinct variable-modification identity it carries, sage:
1. recovers candidate residue and terminal attachments from the configured sites and library restrictions,
2. enumerates every way to distribute the modification(s) across those candidate sites, keeping all other modifications pinned,
3. re-scores each arrangement against the experimental spectrum using only *site-determining ions* (fragments whose mass differs between arrangements), and
4. scores a balanced set of impossible-site decoy arrangements alongside the valid target arrangements,
5. converts target/decoy competition scores across the dataset into monotonic localization q-values, with a separate competition for each modification type, and
6. reports target arrangements at or below `ptm_localization.localization_q_value`, together with an AScore-style delta and per-site localization probabilities.

The false localization rate (FLR) is estimated per modification type. A named modification (a configured name or a known Unimod label) is one type whatever its delta mass, so Phospho written as 79.9663 and as 79.966 is one type. Unnamed mass-only modifications are grouped by delta mass: masses sorted and chained while neighbours are within 0.002 Da, with no fixed grid, so two masses that differ by less than that are never split by a rounding boundary. Site FDR (`site_q_value`) uses the same types. Phospho, oxidation and every other variable modification each get their own target/decoy competition and their own q-values, so one type's decoy wins never set another type's q-values. Pooling them does distort the result: a single oxidized Met has nothing to localize, yet when its PSM is a wrong peptidoform the decoy arrangement often wins. On a phospho dataset searched with Met oxidation, those decoy wins sat at the top of the pooled ranking and cut the phospho localizations at 1% FLR by more than tenfold. Per-type FLR follows the published decoy-residue designs, which estimate the FLR for one modification at a time: LuciPHOr (Fermin et al. 2013, *Mol Cell Proteomics*), LuciPHOr2 (Fermin et al. 2015, *Bioinformatics*) and the decoy-amino-acid FLR of Ramsbottom et al. 2022 (*J Proteome Res*). A PSM that carries several types, such as phospho and oxidation, has one localization per type. Each is scored with the other types held at their placed sites and enters the competition of its own type. A decoy PSM reads its localization q-value off the target curve of its own type; a type with no target localizations gives q-value 1.

**Fully occupied and unseparated localizations.** When a modification has as many candidate sites as copies, such as a peptide with one Met and one oxidation, there is nothing to localize: its sites have probability 1, localization q-value 0, and it does not enter the FLR competition. A localization also stays out of the competition, with q-value 1, unless the best arrangement beats the runner-up by at least `min_separating_margin` matched *separating ions*: fragments, at charges 1 to the fragment charge limit, whose mass differs between those two arrangements. Two arrangements tied on those ions have no spectral evidence between them, which also happens when a spectrum is a mixture of both isomers. The margin rule is our own addition, not a published method.

### What `localization_q_value` is worth, measured

`localization_q_value` is a **rank, not a calibrated rate**. Two synthetic known-site libraries
were searched and every reported site compared with the synthesis answer key: PRIDE
**PXD000138** (Marx et al. 2013, *Nat Biotechnol* 31:557-564, 11 HCD files against the
101,520-sequence synthetic library) and **PXD007058** (Ferries et al. 2017, *J Proteome Res*
16:3448-3459, 10 HCD-Orbitrap files against the 127-sequence library, one pool per file).

Scoring rule: a PSM-site is one reported phospho position on a rank-1 target PSM with spectrum
q-value at most 0.01, whose stripped sequence is in the key and which reports as many phospho as
the key records for that sequence; the site is **wrong** when its position is not a key position.
The scope is key peptides carrying two or more S/T/Y, where there is something to localize.
"True FLR" is wrong PSM-sites over reported PSM-sites, at the setting's own claimed 1%.

| `min_separating_margin` | PXD000138: sites / wrong / true FLR / claimed / coverage | PXD007058: sites / wrong / true FLR / claimed / coverage |
|---|---|---|
| 0 | 9,457 / 135 / **1.43%** / 0.57% / 70.3% | 811 / 10 / **1.23%** / 0.92% / 65.8% |
| 1 (default) | 9,448 / 129 / **1.37%** / 0.48% / 70.3% | 816 / 11 / **1.35%** / 0.86% / 66.2% |
| 2 | 6,332 / 3 / **0.05%** / 0.36% / 47.1% | 467 / 2 / **0.43%** / 0.67% / 37.9% |

Coverage is the share of localizable PSM-sites reported (13,446 and 1,232 respectively). Three
things to take from this table:

- **At the default margin the claimed rate is two to three times optimistic**: 0.48% claimed
  against 1.37% true, and 0.86% against 1.35%. The same factor appears on both libraries, two
  instruments and two library designs, so it is a property of the estimator, not of one file.
  Treat the q-value as a ranking of localizations, and the claimed percentage as a floor.
- **1% and 5% select the same sites.** The estimate is built from impossible-site decoy
  arrangements, and almost every decoy "win" is an exact tie, which puts it at the bottom of the
  ranking. The q-values a run produces are therefore either at or below about 0.005 or exactly
  1.0, with nothing in between: on PXD000138, 13,028 localizations at or below 0.005, 1,611
  above 0.05 and 2,377 at 1.0. Loosening the cutoff from 1% to 5% returns the same set.
- **`min_separating_margin: 2` is the setting for near-zero wrong sites**: 3 wrong of 6,332 and
  2 of 467, at 47% and 38% of the localizable PSM-sites instead of 70% and 66%. It gets there by
  being conservative, not by estimating better: its claimed rate (0.36%, 0.67%) is still not the
  true one (0.05%, 0.43%), in the other direction.

In the scope the earlier releases reported (every key peptide of PXD000138, including
single-S/T/Y ones), the same 11 files give 12,869 / 135 / 1.05% at margin 0, 12,860 / 129 /
1.00% at margin 1 and 9,744 / 3 / 0.03% at margin 2. The numbers published for Beta 14 (3,640 /
35 / 0.96%, 3,639 / 34 / 0.93%, 2,751 / 0 / 0%) were measured on a **three-file subset** of this
library in that scope and are consistent with it: three-file subsets of this run give 3,633 to
3,651 sites with 38 to 44 wrong, a true FLR of 1.04% to 1.07%, and per-file true FLR ranges from
0% to 6.5%. The 7,231 and 5,413 localization counts once quoted for PXD007058 came from a
phospho-enriched search of the full dataset against a proteome database, not from the library
key above, so they say nothing about accuracy.

Not every localized PSM reaches the site reports, and `run-summary.json` says how many do not:
`ptm_localization.decoy_arrangement_wins` counts the localizations left out because an
impossible-site decoy arrangement won their competition, whatever the cutoff, and
`ptm_localization.below_localization_q_value` those above `localization_q_value`. On the two
libraries the first is 16.6% and 22.6% of localized phospho PSMs. That set is mislocalized about
two to two and a half times as often as the reported one, so the refusal is well aimed, but it
is the reason site rows per PSM do not add up to one.

The current implementation combines one AScore-inspired, site-determining-ion strategy with balanced impossible-site target/decoy competition. It is intentionally not presented as a configurable strategy yet: a future strategy name should select a genuinely different, validated scoring or FLR model rather than act as an alias for the same calculation.

Two Parquet site reports are written:

- **`localized_peptide`** in `results.sage.parquet`: every PSM localized above (spectrum q-value at most `ptm_localization.psm_q_value`), written in ProForma 2.0 with each modification moved to its best sites. A modification that passes `localization_q_value`, or whose candidates are all occupied, is written plainly, for example `PEPS[Phospho]TIDEK`. Any other modification is written as a ProForma scored position group (LeDuc et al. 2022): the modification with its label and score on each best site, and every other candidate with a score of at least 0.005 as a bare group tag, for example `PEPT[#g1(0.10)]IS[Phospho#g1(0.90)]K`. A ProForma group stands for one modification, so `k` copies get `k` groups, one per best site in sequence order, and every other candidate carries one tag per group: `PES[Phospho#g1(0.95)]PT[#g1(0.20)][#g2(0.20)]IS[Phospho#g2(0.85)]K` is two phosphorylations, preferred on the two S, with T a candidate for either. A best site is not listed in the other copies' groups. Every tag on a residue shows that site's own probability, so a conforming parser reads the full mass. Scores are the site localization probabilities rounded to two decimals. They rank sites but are not calibrated, and tend to be overconfident, so use `localization_q_value` to decide what is localized. A modification with a terminal candidate is written plainly on its best site, because position groups do not cover termini. Decoy PSMs are included.
- **results.sage.ptm-sites.parquet** (schema `ptm_sites` version 3): one row per localized modification site of each target PSM. Columns include `peptide`, `modification`, `position` (1-based, within the peptide), `residue`, `localization_probability`, `delta_localization_score`, `target_decoy_score`, `localization_q_value`, `candidate_sites`, site-determining-ion counts, `site_probabilities`, and `site_q_value`, the best site-level q-value among the protein sites the row supports.
- **results.sage.protein-sites.parquet** (schema `protein_sites` version 3): one row per target protein site, the best localization for each (protein, modified peptide site) aggregated across all supporting PSMs. Columns include `num_psms`, `best_localization_probability`, `best_localization_q_value`, `best_spectrum_q`, `site_score` and `site_q_value`.

### Site-level FDR

`site_q_value` is a target-decoy q-value estimated at the site level, separately from the PSM, peptide and protein levels. Use `site_q_value <= 0.01` to report sites at 1% site FDR.

1. Decoy PSMs pass through the same gates as target PSMs: spectrum q-value ≤ `ptm_localization.psm_q_value`, localization, no impossible-site decoy win, and localization q-value ≤ `ptm_localization.localization_q_value`. Decoy PSMs never enter the false-localization-rate competition. Each takes the localization q-value of the target competition at its own score, so the localization cutoff is the same score threshold for both.
2. Target and decoy site rows are collapsed with the same key: protein, modified peptide, position in the peptide, modification and attachment. Decoy sites sit on decoy proteins.
3. Each site is scored by the best discriminant score of its supporting PSMs, the same score used for PSM, peptide and protein FDR.
4. Target and decoy sites compete without pairing, separately for each modification type, as for the localization FLR. Q-values are `(decoys + 1) / targets` at complete score thresholds, the estimator used for the peptide and protein levels. Tied site scores share the most conservative q-value in the tie.

Site FDR is about identity: is this modified site on this protein real? Localization confidence is a separate question and stays in `best_localization_probability` and `best_localization_q_value`.

Every filter comes before estimation. Site FDR is estimated once, on exactly the set of sites written to the report, so no filter is applied afterwards. Filtering by `site_q_value` is the estimated cutoff itself. Any further filter on another column, such as localization probability, number of PSMs or protein, does not keep the 1% guarantee for the filtered set.

The spectrum q-value cutoff needs no correction. A site passes it exactly when its best PSM clears the score threshold that the cutoff sets. That is a threshold on the site score itself, applied to targets and decoys alike. A looser `ptm_localization.psm_q_value`, up to 1.0, leaves more decoy sites to estimate from and is allowed.

`best_spectrum_q` is the lowest PSM q-value among supporting PSMs. It is not a site-level FDR. Sites supported by one PSM are the most likely to be false, and taking the minimum PSM q-value across a site's PSMs hides that. Reports written before schema version 3 have only this column.

`run-summary.json` records `target_protein_sites`, `decoy_protein_sites` and `protein_sites_at_one_percent_fdr` under `ptm_localization`.

For example, the PSM-site report contains rows shaped like this (positions are 1-based within the peptide):

```text
psm_id  peptide            modification  position  residue  localization_probability  localization_q_value  site_probabilities
42      AAS[+79.966]AATAA  Phospho       3         S        0.982                     0.008                 S3:0.982;T6:0.018
```

Notes:
- Residue and terminal-group modifications are localized within their configured rules. Site reports include `attachment`, and terminal coordinates identify the adjacent residue.
- The current backbone-ion model cannot distinguish equal masses on a terminal group and its adjacent residue in some configurations. Such alternatives retain ambiguity and are excluded from reusable libraries. Terminal localization is experimental and has synthetic regression coverage, not an empirical FLR calibration study.
- Localization runs after spectrum FDR assignment, for target and decoy PSMs that pass `ptm_localization.psm_q_value`. Only target PSMs are written to the site reports and counted in `localized_psms`. Sage re-reads MS2 spectra for this optional pass rather than retaining the full experiment in memory.
- `ptm_localization.psm_q_value` controls identification quality; `ptm_localization.localization_q_value` controls arrangement-level localization FLR. `localization_probability` remains a within-PSM marginal site probability.
- A modification without enough eligible impossible residues to construct a balanced decoy search space is not included in the FDR-controlled reports.
- FASTA searches preserve protein coordinates during indexing. The canonical PSM output attaches each protein accession to its one-based inclusive start and end positions plus the preceding and following amino acids. Pre-digested peptide TSV and spectral-library inputs omit coordinates when they are unavailable. A peptide present in both the FASTA and a peptide TSV keeps the FASTA copy's protein position, enzymatic state and missed cleavages, so protein-terminal modification rules follow the FASTA; the TSV row only adds its protein.

## Spectrum Paths

- **mzml_paths**: List of strings. Despite the legacy field name, Sage accepts mzML, mzMLb, MGF, Bruker TDF, and Thermo Fisher RAW inputs. mzML and MGF paths may be local or use a configured object-store URL. mzMLb, Thermo RAW, and Bruker TDF inputs must be local because their readers require seekable files. mzMLb support is included in standard builds and release binaries. Minimal source builds created with `--no-default-features` omit it. For timsTOF runs converted to mzML or mzMLb with msconvert `--combineIonMobilitySpectra`, the MS1 inverse ion mobility array (`MS:1003006`) is read and LFQ matches MS1 peaks by mass and mobility. A precursor's mobility is read from `MS:1002815`; in mzML, failing that, from the middle of msconvert's `ion mobility lower/upper limit` when the spectrum has one precursor and the range is at most 0.1 V*s/cm^2 (`--ddaProcessing` output). A precursor of unknown mobility is traced by mass alone. Files ending in ".gz" or ".gzip" are inferred to be compressed. MGF spectra that cannot be searched (no TITLE, no PEPMASS, an invalid precursor mass, no peaks, mismatched peak arrays, or non-finite peak values) are skipped with one warning per file; unparseable values and missing BEGIN IONS/END IONS markers stop the search.
  - Thermo RAW input is read by sage-plus-raw, Sage Plus's fork of OpenTFRaw, and uses centroid peak lists directly. MS levels, precursors, filter strings and the master scan of each dependent scan (the MS2 link of an SPS-MS3 TMT scan) come from the reader's scan events and trailers. A scan that cannot be decoded is skipped with one warning per file giving the count; it does not stop the search. Peaks with a non-finite or non-positive m/z or a non-finite intensity are dropped with a warning. TMT signal-to-noise mode (`quant.tmt_settings.sn: true`) still requires mzML containing a noise array.
  - Bruker TDF ion mobility (1/K0) uses each frame's `TimsCalibration` model from `analysis.tdf`, matching the Bruker SDK. Every scan is converted before MS1 centroiding, and DDA precursors convert their fractional average scan. DIA window centers use the calibration row shared by most frames. Inputs that point at a file inside the `.d` directory, such as `analysis.tdf_bin`, read the same `analysis.tdf`. Only ModelType 2 is supported; other models stop the search. Set `"bruker_config": {"ion_mobility_scale": "linear"}` to reproduce the uncalibrated scale of Beta 6 and earlier, which interpolates √(1/K0) linearly between the acquisition limits, as timsrust 0.6.5 did. timsrust 0.6.6 and later, which upstream Sage uses, interpolate 1/K0 itself, so this scale is not upstream's: the two meet at the top of the range, and on a 0.64-1.45 1/K0 acquisition range this one reads up to about 4% lower in between. TDF m/z is not calibrated by default (see `bruker_config.mz_scale`): every MS1 and MS2 peak uses the linear TOF-to-m/z scale timsrust uses, not the frame's `MzCalibration` model, and precursor m/z is the recorded `Precursors.MonoisotopicMz`. A run recalibrated after acquisition is the exception: when its `.d` holds a `calibration.sqlite` with a calibration state that covers every frame, MS1 and MS2 m/z and 1/K0 come from that state, frame by frame, as in Bruker software and ProteoWizard. The run log names the state. Precursor m/z and isolation windows are recorded on the acquisition's calibration, so they are converted to the state's before the search (ProteoWizard writes the recorded values). With `ion_mobility_scale` set to `linear`, only m/z uses the state, and Sage Plus warns. `run-summary.json` records the scale applied as `models.ion_mobility_scale`, or `mixed` when only some inputs fell back to the linear scale. Mobility tolerances are relative and apply unchanged.
  - Bruker TSF acquisitions (a `.d` directory with `analysis.tsf` and `analysis.tsf_bin`, from timsTOF fleX and TIMS-off methods) are read from their line (centroid) spectra; profile-only TSF is not read. m/z comes from each frame's `MzCalibration` model, which matches the Bruker SDK to under 0.001 ppm, rather than the linear scale TimsRust used (up to about 30 ppm off). MS/MS frames take their precursor m/z, isolation width and charge (when recorded) from `FrameMsMsInfo`; spectrum ids are frame Ids. TSF has no ion mobility. TimsRust gave TSF MS/MS spectra no precursor, so Beta 16 searched none of them.
  - ProteoScape miniTDF MS2 spectra are read from a directory (or either file) holding one `<name>.ms2spectrum.bin` and `<name>.ms2spectrum.parquet` pair, as ProteoScape writes them. Spectra, precursors and ids match TimsRust 0.6.6 exactly, including its assumed isolation width (2 Th up to m/z 700, 3 Th from m/z 800, linear between). Precursor 1/K0 is the recorded `ooK0`, whatever `ion_mobility_scale` says. miniTDF MS1 frames are not read, so `quant.lfq` stops with an error for miniTDF inputs. TimsRust parquet spectrum files are not read.
  - Waters `.raw`, SCIEX `.wiff`, Agilent `.d`, Bruker BAF `.d` and Shimadzu `.lcd` inputs are read through rawbridge's msconvert adapters with msconvert's default reader settings, except that ion mobility scans are always combined, as msconvert's `--combineIonMobilitySpectra` does and as Sage Plus does for timsTOF: one spectrum per scan or frame instead of one per drift bin. The run log says so for each file it applies to. Drift times are not used. Each MS2 spectrum's mass analyzer is the one msconvert reports for it, mapped as the mzML reader maps the same term. Profile spectra are centroided (see `vendor_config.peak_picking`).
  - **vendor_config.peak_picking**: `true` (default) or `false`. When true, the profile spectra of these vendor formats are centroided as msconvert's `--filter "peakPicking false 1-"` centroids them (pwiz's local maximum picker, every MS level) before the search. For Thermo RAW it centroids the scans stored as a profile only, without centroids (ion-trap scans, mostly zoom scans); Thermo scans with stored centroids use those either way. The run log has one line for each file with spectra it centroided, and spectra stored as centroids are not changed. When false, spectra are read as stored: a file whose MS2 spectra are profile data is refused, and Thermo scans without centroids are read without peaks, with a warning per file and their number as `empty_profile_only` in the file's `read_report`. timsTOF, mzML, mzMLb and MGF inputs ignore it. `results.json` always records the setting in effect.
  - **bruker_config.ms1**: MS1 frame centroiding for Bruker TDF inputs, which are read only when `quant.lfq` is true. `mz_ppm` is the m/z window
    within which neighbouring points are merged (default: 5.0 ppm) and `ims_pct` the ion-mobility window, as a percentage of 1/K0 (default: 3.0).
  - **bruker_config.ms2.spectrum_processing_params**: how each diaPASEF or PASEF frame is turned into peaks. `smoothing_window` (default: 1) and
    `centroiding_window` (default: 1) are TOF-index widths, where 1 means no smoothing and no merging; `calibrate` runs the reader's m/z
    recalibration (default: false) and `calibration_tolerance` is its tolerance (default: 0.1).
  - **bruker_config.ms2.frame_splitting_params**: `{"Quadrupole": <strategy>}` (the default) splits each frame by its quadrupole isolation windows,
    `{"Window": <strategy>}` by the acquisition's recorded windows. The strategy is `"None"`, `{"Even": n}` (the default, n = 1), equal scan ranges;
    `{"UniformMobility": [[width, step], null]}`, overlapping 1/K0 slices; or `{"UniformScan": [span, step]}`, the same in scan numbers. See
    [diaPASEF spectra](#diapasef-spectra).
  - **bruker_config.ion_mobility_scale**: `"calibrated"` (default) or `"linear"`, described above.
  - **bruker_config.mz_scale**: `"linear"` (default) or `"calibrated"`. `calibrated` converts TOF indices of TDF MS1 and MS2 peaks with each frame's `MzCalibration` model and temperatures, as Bruker software does; a calibration model the reader does not support stops the search. A recalibrated run uses its recalibration with either setting. DIA pseudo-spectrum mode and TSF input ignore this setting. With `linear`, a run whose linear scale is more than 10 ppm from its own calibration anywhere between m/z 400 and 1200 gets a warning in the log with the difference; such runs can lose identifications and most of their label-free quantification, which looks for MS1 peaks within `lfq_settings.ppm_tolerance` (default 5 ppm) of the theoretical m/z.
  - **bruker_config.denoise**: optional timsTOF MS1 denoising with [dnoise](https://github.com/pgarrett-scripps/dnoise) v0.5.0. It is off by default. When `enabled` is true, every MS1 frame of a Bruker TDF input is filtered before MS1 centroiding. The filter keeps runs of points that persist across adjacent mobility scans, removes halos around intense peaks, and keeps points inside the MS/MS isolation region: the PASEF selection polygon for DDA, or the DIA window boxes for DIA. MS2 spectra are not changed, and neither is the dnoise CLI's default output. Sage reads MS1 frames only for LFQ, so the setting has no effect unless `quant.lfq` is true. Non-TDF inputs ignore it, and Sage logs a warning in both cases. The log reports how many MS1 points were kept. Keys and defaults, which match the dnoise CLI:
    - `enabled` (false).
    - Streak filter: `mz_half_width` (3 TOF indices), `min_feature_length` (5 scans), `max_internal_gap` (2 scans), `min_window_intensity` (0), `min_feature_intensity` (0), and `iterations` (2).
    - Halo removal: `halo` (true), `halo_peak_fraction` (0.10), `halo_mz_idx_half_width` (80), and `halo_scan_half_width` (2).
    - DDA selection-polygon gate: `ms1_polygon` (true), `ms1_polygon_overlap` (true: keep a whole streak feature if any part of it touches the gate, rather than gating point by point), `ms1_polygon_mz_pad` (3.0 Th), and `ms1_polygon_im_pad` (0.015 1/K0).
    - DIA window gate: `dia_ms1_window` (true), `dia_ms1_overlap` (true), `dia_ms1_mz_pad` (3.0 Th), and `dia_ms1_im_pad` (0.015 1/K0).
    - `mobility_scale` (`"calibrated"`, the default, or `"linear"`): the 1/K0 scale used to place the gates.
    - Invalid values, such as `halo_peak_fraction` outside 0 to 1 or a negative pad, stop the search before any file is read. A gate is built only when the file has the tables it needs.
  - Example:
    ```json
    "mzml_paths": [
      "local/path.mzML",
      "local/path.mzMLb",
      "local/path.raw",
      "s3://my-mass-spec-data/PXD0000001/foo.mzML.gz"
    ]
    ```
  
## Output directory:

- **output_directory**: Local directory, or S3 location where output files will be written. If the local directory does not already exist, it will be created. Write permissions are required for the directory or S3 path.
  - Possible analytical output files are `results.sage.parquet`, `lfq.parquet`, `matched_fragments.sage.parquet`, `results.sage.ptm-sites.parquet`, `results.sage.protein-sites.parquet`, and `spectral_library.sage.parquet`. Optional purpose-specific artifacts include `spectral_library.mzspeclib.txt`, `results.sage.pin`, the HTML report, and PTM-library Parquet/TSV files. The quality-control tables `digestion.tsv`, `qc.tsv`, `qc.gradient.tsv`, `qc.composition.tsv` and `qc.chromatography.tsv` are always written, `qc.modifications.tsv` when the search has a variable modification, `diagnostic_ions.tsv` when `diagnostic_ions` is enabled (see [Quality-control outputs](#quality-control-outputs)), and, with `immonium` enabled, the `immonium_*` columns of `results.sage.parquet` are filled. `results.json` and `run-summary.json` are always written after a successful run; the summary contains runtime, database size, 1% FDR counts, localized-PTM counts and thresholds, spectral-library entries and transitions, model/alignment outcomes, quantification counts, memory and batching controls, input-format counts, modification-expansion limits, recommended tolerances, and output paths.
  - `recommended_tolerances` suggests precursor and fragment tolerances from the rank-1 target PSMs at 1% spectrum q-value, pooled over all files. For each, `bias_ppm` is the median signed error (observed − theoretical), `sigma_ppm` is 1.4826 × the median absolute deviation around it, `required_ppm` is `|bias_ppm| + 4 × sigma_ppm`, and `recommended_ppm` is the smallest of ±5, 10, 20, 50 and 100 ppm that covers `required_ppm` (`null` when even 100 ppm does not). Precursor errors are `precursor_ppm`. Fragment errors start from each PSM's signed, intensity-weighted mean fragment error; the spread of those means understates how far single ions stray, so the median within-PSM standard deviation of the ion errors is added in quadrature to `sigma_ppm`. All errors are raw, before any `mass_recalibration`. Fewer than 100 such PSMs leave both estimates `null` and set `skipped`. The log prints the same result, for example `recommended tolerances: precursor ±10 ppm, fragment ±20 ppm (from 5321 PSMs)`. Only PSMs inside the configured windows are measured, so a recommendation at or above a configured half-width means the window may be clipping real errors: widen it and search again.
  - The HTML report's per-file table shows the median signed precursor error (`Median MS1 Mass Bias (ppm)`), the median signed fragment error (`Median MS2 Mass Bias (ppm)`) and the median absolute fragment error (`Median MS2 Absolute Error (ppm)`, a spread that is never negative) of target PSMs passing the report's q-value filter.
  - Example:
  ```json
  "output_directory": "s3://my-mass-spec-results/PXD003881/"
  ```

## Performance and complexity

Let S be the number of MS2 spectra, k the peaks kept per spectrum (`max_peaks`), N the peptides
after modifications and decoys, F the fragments per peptide (about 2 × (length − 1) × fragment
charges, less `min_ion_index` at each end), M the MS1 spectra, and T the worker threads.

- **Index build**: digestion and modification expansion take time proportional to N, and N grows
  combinatorially with `max_variable_mods`. The fragment index holds N × F entries of 6 bytes,
  sorted by mass: O(N·F log(N·F)) time spread over T threads, and O(N·F) memory. This is usually
  the peak memory of a search.
- **Search**: each spectrum looks up its k peaks in the index, restricted to peptides inside
  the precursor window. Time is O(S · k · (log(N·F) + c)), where c is the fragment hits per peak.
  c grows with the precursor window, so wide-window and open searches cost more. Candidates that
  pass `min_matched_peaks` are fully scored. Spectra are split over T threads, and memory for
  spectra scales with the files loaded at once (`batch_size`).
- **Prefilter**: the spectra are indexed once (O(S·k) memory, capped at a quarter of
  `max_memory_gb`). Each streamed peptide checks its F fragments against that index, in
  O(N · F · log(S·k)) time. Only the N′ surviving peptides enter the fragment index, so index
  memory becomes O(N′·F).
- **LFQ**: every MS1 spectrum is matched against the precursors inside its retention-time window.
  Time is O(M × peaks per MS1 spectrum × precursors in window). Memory is one retention-time grid
  per quantified precursor, across files.
- **Files**: total time is roughly linear in the number of files. Files are loaded in batches of
  `batch_size`.

### Limiting CPU cores

Sage uses one Rayon thread pool with one worker per logical core. Set the `RAYON_NUM_THREADS`
environment variable to use fewer, for example `RAYON_NUM_THREADS=8 sage config.json`.
`run-summary.json` records the count used in `execution.rayon_threads`. `batch_size` controls how
many files are loaded at once, not the thread count.

# Interpreting Sage Output

The `results.sage.parquet` file contains the following columns:

Rows satisfy the configured `output_filter.psm_q_value` threshold. The same PSM IDs define the rows emitted to `matched_fragments.sage.parquet`, so that file never contains fragments for a PSM omitted from the main result table. Both files record the effective threshold as `sage.output_filter.spectrum_q_max` in Parquet key-value metadata.

Columns are listed in file order. "Higher is better" and "lower is better" give the direction for
scores; columns without one are descriptive. `results.sage.v7.parquet.schema` (unlabeled) and
`results.sage.v8.parquet.schema` (labeled) in [`schemas/`](schemas/) are the exact contract.
They are v1 and v2 plus twelve nullable columns at the end: the two fragment-loss columns, the
seven `immonium_*` columns, `localized_peptide`, then `in_source_parent_peptide` and
`in_source_type`. With `in_source.rescue` on, and the pass completed, the file is
`results.sage.v9.parquet.schema` or `results.sage.v10.parquet.schema` instead: the same plus
`in_source_rescued` at the end. With `database.variant_fasta` set, the file is
`results.sage.v11.parquet.schema` or `results.sage.v12.parquet.schema`: v9 or v10 plus
`is_variant`, `variant_spectrum_q` and `variant_peptide_q`, with `in_source_rescued` null when the
rescue pass is off.

- `psm_id`: Identifier of the PSM, shared with `matched_fragments.sage.parquet`.
- `filename`: File containing this PSM.
- `scannr`: Spectrum identifier from the mzML file.
- `peptide`: Peptide sequence, including modifications (e.g., NC\[+57.021\]HKGSFK).
- `ambiguity_sequence`, `mass_shift`: Fragment-evidence annotation; see [Sequence-ambiguity annotation](#sequence-ambiguity-annotation).
- `stripped_peptide`: Peptide sequence without modifications.
- `database_peptide`: The peptide as written in the FASTA when it was expanded from ambiguous residues (e.g. `PEPXIDE` for a `PEPTIDE` match; see `database.expand_ambiguous_residues`), or null. Distinct FASTA spans are joined by `;`. A generated decoy reports its target span reversed the same way as the decoy. Always present; null when expansion is off.
- `substitutions`: The ambiguous FASTA residues replaced to make the peptide, as `X4K;B7D`: the residue as written, its one-based position in the peptide and the residue searched, in position order and joined by `;`. Empty when there are none, including whenever expansion is off. J is never listed: it is scored as I/L, not substituted. For a peptide in several proteins, the occurrences are read in protein order (the order of `proteins` and `protein_sites`). If any occurrence has the residues as written (a FASTA span without B, Z or X, a merged I/L/J twin, or a peptide TSV row without B, Z or X), the column is empty; otherwise the first expanded occurrence gives it. A generated decoy reports its target's residues at the decoy positions.
- `label_channel`, `label_group`: Precursor label channel and the group joining a peptide's channels. Only in labeled searches (schema version 6).
- `proteins`: Proteins containing the peptide sequence, joined by `;`.
- `protein_sites`: Typed list of protein occurrences. Each item contains `protein`, one-based inclusive `start` and `end`, plus nullable `prev_aa` and `next_aa` flanking residues.
- `protein_groups`: Protein groups for the peptide, joined by `;`. With `protein_grouping` on, these are the IDPicker groups; with it off, the peptide's proteins. See [Protein inference](#protein-inference).
- `num_proteins`: Number of proteins assigned to the peptide sequence.
- `num_protein_groups`: Number of protein groups assigned to the peptide. Only peptides with exactly one group take part in `protein_group_q`.
- `rank`: Rank of the PSM. If `report_psms > 1`, then the best match will have rank = 1, the second best match will have rank = 2, etc.
- `is_decoy`: True for decoy PSMs.
- `is_contaminant`: Whether the peptide belongs to at least one protein of
  `database.contaminant_fasta`. Null on every row when no contaminant FASTA was searched, and on
  decoy rows, which are never split by class; see [Contaminant proteins](#contaminant-proteins).
- `is_entrapment`: Whether **every** protein of the peptide comes from `database.entrapment_fasta`.
  Null on every row when no entrapment FASTA was searched, and on decoy rows; see
  [Entrapment proteins](#entrapment-proteins).
- `expmass`: Experimental mass of the peptide.
- `calcmass`: Calculated mass of the peptide.
- `charge`: Reported precursor charge.
- `peptide_len`: Length of the peptide sequence.
- `missed_cleavages`: Number of missed cleavages.
- `semi_enzymatic`: True for peptides from semi-enzymatic digestion.
- `ms2_intensity`: Summed intensity of the matched fragment ions (not the total MS2 intensity; `matched_intensity_pct` relates the two). Higher is better.
- `isotope_error`: C13 isotope error.
- `precursor_ppm`: Difference between experimental mass and calculated mass, reported in parts-per-million. Always the raw, uncorrected error, and `expmass` is always the raw experimental mass, even with `mass_recalibration`. Closer to zero is better.
- `fragment_ppm`: Average parts-per-million (delta mass) for matched fragment ions compared to theoretical ions. Always computed from raw fragment m/z. Closer to zero is better.
- `calibrated_precursor_ppm` / `calibrated_fragment_ppm`: Residual errors after mass correction: the search-time `mass_recalibration` model when one was applied, otherwise the post-search per-file alignment.
- `hyperscore`: X!Tandem hyperscore for the PSM. Higher is better.
- `delta_next`: Hyperscore of this candidate minus that of the next-ranked candidate (its full hyperscore when there is none). Higher is better.
- `delta_best`: Hyperscore of the best candidate (rank 1) minus that of this candidate; 0 for rank 1. Lower is better.
- `rt`: Retention time.
- `aligned_rt`: Globally aligned retention time.
- `predicted_rt`: Predicted retention time, if enabled.
- `delta_rt_model`: Absolute difference between predicted and aligned retention time. Lower is better.
- `ion_mobility`: Observed ion mobility, when the spectra have it.
- `predicted_mobility`: Predicted ion mobility, when `ion_mobility_model` is enabled.
- `delta_mobility`: Absolute difference between predicted and observed ion mobility. Lower is better.
- `matched_peaks`: Number of matched theoretical fragment ions. Higher is better.
- `longest_b`: Longest b-ion series. Higher is better.
- `longest_y`: Longest y-ion series. Higher is better.
- `longest_y_pct`: Longest y-ion series divided by peptide length, as a fraction from 0 to 1. Higher is better.
- `matched_intensity_pct`: Percentage of the MS2 spectrum's total intensity explained by matched fragment ions. Higher is better.
- `spectral_angle`, `explained_library_intensity`, `explained_query_intensity`: Former library-search columns, kept for schema compatibility. Always 0.
- `scored_candidates`: Number of scored candidates for this spectrum.
- `poisson`: log10 of the Poisson probability of matching exactly this many fragment peaks, with the expected count set to the average over all candidates for the spectrum. It is 0 or negative. For a top-ranked PSM, which matches more peaks than the average, more negative is better. It is not a p-value or a tail probability.
- `sage_discriminant_score`: Combined score from linear discriminant analysis, used to rank PSMs for FDR. Higher is better.
- `posterior_error`: log10 of the posterior error probability (local FDR) for this PSM, 0 or negative; -324 stands for a probability that underflows to zero. `10^posterior_error` gives the probability. Lower (more negative) is better.
- `spectrum_q`: Spectrum-level q-value. Lower is better.
- `peptide_q`: Peptide-level q-value. Lower is better.
- `protein_q`: Protein-level q-value from picked-protein FDR over peptides unique to one protein; 1 for shared peptides. Lower is better.
- `protein_group_q`: Protein-group q-value from picked group FDR over peptides in exactly one group; 1 for peptides shared between groups. Lower is better.
- `reporter_ion_intensity`: Isobaric reporter-ion intensities (or signal-to-noise with `quant.tmt_settings.sn`), one list element per channel in the order of the configured tag (`tmt_1`, `tmt_2`, ...). The list is null when TMT is off or no reporter spectrum matched the PSM. A channel with no peak inside the ±20 ppm window is a null element, never 0.0. Only finite, positive peaks count: a zero-intensity centroid or a non-finite S/N value (from a zero noise estimate) is ignored, so a measured value is always greater than 0. No imputation, normalisation or isotopic-impurity correction is applied. Before v0.1.0-beta.13, missing channels were written as 0.0.
- `matched_loss_peaks`, `loss_intensity_pct`: Generic fragment-loss evidence (cleavage and charge pairs whose loss form matched, and the percent of MS2 intensity those loss peaks carry); see [Generic fragment losses](#generic-fragment-losses). They do not count toward `matched_peaks` or the hyperscore. Null when `database.fragment_losses` is not configured. Higher is better.
- `immonium_explained`, `immonium_missing`, `immonium_unexplained`, `immonium_residue_ions`, `immonium_modified_explained`, `immonium_modified_unexplained`, `immonium_modified_ions`: Immonium-ion evidence; see [Immonium ions](#immonium-ions). Null when `immonium` is off.
- `localized_peptide`: The peptide in ProForma 2.0 with each localized modification on its best sites; see [PTM site localization](#ptm-site-localization). Null when `ptm_localization` is off or the PSM was not localized.
- `in_source_parent_peptide`, `in_source_type`: The longer co-eluting peptide this PSM's ion came from, and what kind of product it is: `fragment:suffix`, `fragment:prefix`, `fragment:internal`, `loss:<mass>`, or a fragment and a loss together, as in `fragment:suffix+loss:17.0265`; see [In-source fragmentation](#in-source-fragmentation). Null when `in_source` is off and on any PSM it did not flag.
- `in_source_rescued`: True on the rows of the [in-source rescue](#in-source-rescue) pass, false on every other row. Present only when `in_source.rescue` is on (schema version 9, or 10 with precursor labels), and null on every row of a version 11 or 12 file written with the pass off.
- `is_variant`: Whether **every** protein of the peptide comes from `database.variant_fasta`. Null on decoy rows. Present only with `database.variant_fasta` (schema version 11, or 12 with precursor labels); see [Variant proteins](#variant-proteins).
- `variant_spectrum_q`, `variant_peptide_q`: The PSM- and peptide-level q-values of the variant class alone, for target and decoy rows of variant peptides; null on every other row, and on the rows of the in-source rescue pass. Lower is better. Present only with `database.variant_fasta`.

These columns provide comprehensive information about each candidate peptide spectrum match (PSM) identified by the Sage search engine.

## Protein inference

Sage reports peptide-level evidence with protein assignments. It does not report a protein
table, and it does not roll PSM or LFQ intensities up to proteins.

- **Grouping** (`protein_grouping`, default true): IDPicker parsimony (Zhang et al. 2007).
  Proteins with identical peptide evidence are merged into one group, and a greedy set cover
  keeps the fewest groups that explain every peptide. Proteins with a unique peptide are always
  kept. The first pass uses target peptides with `peptide_q` below
  `protein_grouping_peptide_fdr` (default 0.01); a second pass assigns the remaining peptides.
  Groups are written to `protein_groups` and counted in `num_protein_groups`. With grouping off,
  each peptide's proteins are written instead.
- **`protein_q`**: picked-protein FDR (Savitski et al. 2015) over peptides unique to one protein.
  Each protein and its decoy take their best `sage_discriminant_score`. Peptides shared between
  proteins get `protein_q = 1`.
- **`protein_group_q`**: picked protein-group FDR over peptides that map to exactly one group.
  A decoy competes with the target group of the protein it was generated from. Peptides shared
  between groups get `protein_group_q = 1`.
- **Estimator**: peptide, protein and protein-group q-values use picked target-decoy
  competition. Each target is paired with its own decoy: a peptide with its reversed sequence,
  a protein with its decoy protein, a group with the decoys of its member proteins. The pair's
  score is its best PSM `sage_discriminant_score`. Only the winner of each pair is ranked (a tie
  goes to the decoy); the loser gets q = 1. q is `(decoys + 1) / targets` after each complete
  tied-score group, then the reverse cumulative minimum, capped at 1. With decoys supplied in
  the FASTA (`generate_decoys: false`) decoy proteins do not pair with their targets, so
  `protein_q` reduces to classic, conservative protein-level target-decoy counting.

`sage.protein_inference` in the Parquet footer and `provenance.metadata.protein_inference` in
`run-summary.json` record the strategy used (`idpicker_parsimony`, or `protein_lists` with
grouping off) and the grouping peptide q-value.

## Label-free quantification output

`lfq.parquet` is a separate long-form table with one row per quantified precursor and acquisition file. All intensities are produced by Sage's cross-run feature-tracing workflow; `ms2_confirmed` records whether that precursor also has an accepted target PSM in the specific file.

- `peptide`: Modified peptide sequence.
- `stripped_peptide`: Unmodified amino-acid sequence.
- `charge`: Precursor charge, or null when charge states were combined.
- `proteins`: Protein assignments.
- `is_decoy`: Whether the LFQ precursor is a decoy.
- `q_value`: Precursor-level q-value: every target and shifted-decoy precursor is ranked by `score`, and q is (decoys + 1) / targets at each score, made monotonic. Targets and decoys are counted together, without pairing (not picked competition). The same value repeats on every file row of a precursor. Lower is better.
- `score`: Cross-run LFQ peak score used to rank precursors for `q_value`. Higher is better.
- `spectral_angle`: Intensity-weighted normalized isotope-pattern spectral angle for the selected cross-run peak.
- `filename`: Acquisition file represented by this row.
- `intensity`: Integrated MS1 signal. A missing signal is a Parquet null, never a numeric zero sentinel.
- `ms2_confirmed`: Boolean indicating direct accepted MS2 identification evidence for this precursor in this file. `false` does not mean the intensity used a different quantification algorithm; all LFQ intensities use the same cross-run workflow.
- `ms2_confirmed_strict`, `file_score`, `file_spectral_angle`, `file_trace_cosine`, `file_rt_shift_bins`, `transfer_candidate`: per-file evidence diagnostics, defined in [`schemas/scores.v1.md`](schemas/scores.v1.md).
- `apex_rt`, `peak_start_rt`, `peak_end_rt`: Retention time, in the file's own RT units (minutes), of the selected peak apex and of the first and last integrated points in this file. Null when intensity is null.
- `fwhm`: Full width at half maximum of the file's traced peak, in minutes. Null when the trace does not fall to half height inside the traced window.
- `id_apex_offset`: Retention time of this file's best accepted PSM minus `apex_rt`, in minutes. Negative means the precursor was sampled before its apex (the usual DDA case). Null when the file has no accepted PSM of this precursor.
- `extraction_q_value`: Per-row (precursor and file) extraction q-value, given for every target row with a signal, MS2-backed and transferred alike. Each target's shifted decoy is evaluated at the target's own peak, and these paired decoy rows compete with all target rows by `file_score`. Null for decoy precursors and for rows without a signal. It is a diagnostic: it does not filter output, does not replace the precursor `q_value`, and on a pure-human control roughly a fifth of transfers passing 1% were still foreign-species, so it is not a calibrated transfer FDR. `lfq_settings.mbr` defaults are unchanged.
- `in_source_parent_peptide`, `in_source_type`: The longer co-eluting peptide this quantified precursor's signal came from, and what kind of product it is; see [In-source fragmentation](#in-source-fragmentation). A row is judged on the peak quantification gave that row — that precursor, that charge where charge states are not combined — against the parent's peaks in the same file, within `in_source.apex_fwhm_fraction` of the peak width and never on a PSM's retention time, so a row transferred between runs is judged too. A row flag asks less of the parent than a PSM flag: the parent must be confident somewhere in the run and quantified in this file, but need not have a PSM in it. A row without a peak in the file is never flagged and a precursor can be flagged in one file and not in another. Decoy rows are never annotated, and both columns are null when `in_source` is off.

### Which LFQ rows to use

`lfq.parquet` is not filtered. Which rows to keep depends on the question.

- **Compare intensities between similar samples:** target rows with `q_value` <= 0.01 and an intensity. The precursor was found in the experiment; this does not say that each of its intensities belongs to it.
- **Compare conditions when the experiment also has a very different sample**, such as another species: also require `ms2_confirmed` in at least one run of the conditions compared. A precursor identified only in the other sample often gets the intensity of another peak. In a benchmark of human, yeast and *E. coli* mixtures searched together with a pure *E. coli* run, *E. coli* precursors identified only in the pure run had a median log2 ratio of 0.27 (Q Exactive HF-X) and 0.69 (ZenoTOF 7600) where 2 was expected. Precursors identified in no mixture were 2.8% and 8.7% of those with an intensity in every mixture. This advice comes from looking at those data and was not a planned test.
- **Ask whether a precursor is present in one particular run:** use that run's `ms2_confirmed`. An intensity alone is not evidence: of the human and yeast precursors, 95% (Q Exactive HF-X) and 99.5% (ZenoTOF 7600) got one in the pure *E. coli* run, and 3.4% and 1.1% did with `extraction_q_value` <= 0.01.

`extraction_q_value` <= 0.01 also leaves many missing values. In the same benchmark, precursors with an intensity in every mixture run fell from 32,447 to 25,990 (Q Exactive HF-X), 23,498 to 19,520 (Orbitrap Fusion), 31,026 to 8,815 (timsTOF Ultra 2) and 5,914 to 434 (ZenoTOF 7600). It is not an estimate of the share of false transfers.

Sage does not report a `missing_reason`: it cannot reliably distinguish biological absence from detection-limit, alignment, extraction, or scoring causes for a null intensity.

## Entrapment proteins

A q-value is a claim about how many of the reported identifications are wrong. An entrapment
experiment tests that claim: search a proteome that cannot be in the sample alongside the one
that can, and every discovery of the foreign proteome is false by construction. The count of
those discoveries, against the count of sample discoveries, estimates the false discovery
proportion the search actually achieved.

`database.entrapment_fasta` searches that second proteome. Its proteins are ordinary targets —
same enzyme, same modifications, and their own decoys, so target-decoy competition is fair and
the entrapment proteins compete for spectra as the sample's do.

A PSM is an entrapment discovery when **every** protein of its peptide comes from the entrapment
FASTA. A peptide a sample protein also explains is an original target: the spectrum is not
evidence of a false discovery, and counting it as one would inflate the estimate. The method's own
foreign-proteome databases are built the same way — entrapment peptides that match an original
target peptide are removed — so such peptides count with the targets, and `shared_peptides` in
the summary says how many there were.

**The estimate.** Wen *et al.* (*Assessment of false discovery rate control in tandem mass
spectrometry analysis using entrapment*, Nature Methods 2025,
[doi 10.1038/s41592-025-02719-x](https://doi.org/10.1038/s41592-025-02719-x)) compare four ways of
turning entrapment counts into an estimate and show that two of them cannot support a claim of FDR
control. Sage Plus reports their **combined** estimate, their equation 1, and names it in the
output:

```
FDP = N_E * (1 + 1/r) / (N_T + N_E)
```

`N_E` is the entrapment discoveries, `N_T` the original target discoveries, and `r` the ratio of
the entrapment to the original target database size, in the units of the level being estimated:
peptides for the peptide level, proteins for the protein level. The estimate is an upper bound on
the proportion of false discoveries among all reported discoveries.

The three methods not used, and why:

| Method | Formula | Why not |
| --- | --- | --- |
| paired (their eq. 4) | tighter upper bound | needs each entrapment sequence paired with an original target sequence, which a foreign proteome does not give |
| lower bound (their eq. 2) | `N_E / (N_T + N_E)` | a lower bound: it can show that a search fails to control the FDR, never that it controls it |
| sample (their eq. 3) | `N_E * (1/r) / N_T` | the paper calls it inherently flawed; it supports neither conclusion |

**What it writes.** `is_entrapment` in `results.sage.parquet`, null when no entrapment FASTA was
searched and on decoy rows, and an `entrapment` block in `run-summary.json`: the file, the
protein and peptide counts of each class, `shared_peptides`, the `method` name, and for PSMs,
peptides and proteins the discoveries of each class, that level's `database_ratio` and
`estimated_fdp`. The paper applies the estimate at the peptide and protein level; the PSM row is
reported for completeness and uses the peptide-level ratio. Counts are the run's confident
discoveries: PSMs at 1% spectrum and peptide q-value, peptides at 1% peptide q-value, proteins at
1% protein q-value. Decoys take no part, since they are not split by class.

An estimate much larger than the q-value threshold it is compared against means the search did
not control the FDR at that threshold on this data — not that this run is broken. Read it with
the ratio: a small entrapment database makes `1/r` large and the bound loose.

## Variant proteins

Patient-specific (proteogenomic) searches add proteins the reference proteome does not have:
sample proteins carrying single amino acid variants, frameshifts, fusions or novel junctions.
`database.variant_fasta` searches them alongside `database.fasta`. Its proteins are ordinary
targets — same enzyme, same modifications and their own decoys — so variant peptides compete for
spectra as every other peptide does, and the global `spectrum_q`, `peptide_q` keep their meaning.

**Write whole proteins.** Each entry must be the whole protein sequence with the variant applied,
under its own accession (for example `P04637_R175H`). Peptides are compared at the digest level:
a PSM is a variant identification when **every** protein its digested peptide came from is a
variant protein. A peptide the reference digest also produces is a reference peptide — the
reference explains the spectrum without the variant — and it is reported on its `database.fasta`
proteins only: the variant accessions are dropped from it, so a variant copy does not make every
peptide of its reference protein shared and protein inference keeps its evidence. A variant that
creates a cleavage site yields a peptide on the far side of the new site that carries no variant
residue yet is in no reference digest; it is a variant peptide, because it exists only if the
variant does. An entry written as a window around the variant, or as the variant peptide alone,
has artificial ends: its first and last digested peptides are not in the reference digest, so
they are classed as variant peptides although the reference contains their sequences, and they
are false candidates. Position-level input (protein, position, residue) is a later variant
table, not this option. A peptide that only a contaminant or entrapment protein shares with a
variant protein keeps both accessions.

**Refused before any spectrum is read:** `generate_decoys: false` (the class would have no decoys
of its own); a missing or empty `database.fasta`; `database.peptides` (a listed peptide's protein
is outside every class, so a variant peptide it repeats would lose its class without notice); a
variant protein whose accession is already in `database.fasta` or the contaminant or entrapment
FASTA (classes are read per accession); and a variant FASTA with no target protein. With
`merge_isoleucine_leucine: false`, an I/L variant (Ile to Leu or back) has the mass and fragments
of its reference peptide and is not told apart from it; with the default merge it becomes the same
peptide and so a reference peptide.

**Why a separate q-value.** The variant class is small next to the proteome and its false
discoveries need not follow the run's overall rate, so a global 1% says little about the error
among the variant identifications. Sage Plus therefore also estimates the FDR within the class
alone, a separate (class-specific) FDR as recommended for proteogenomics (Nesvizhskii,
*Proteogenomics: concepts, applications and computational strategies*, Nature Methods 2014): the
run's own target-decoy estimate, `(decoys + 1) / targets` with a running minimum, over
variant-class PSMs only (`variant_spectrum_q`), and the picked-peptide competition over
variant-class peptides only (`variant_peptide_q`). Scores are the run's discriminant score; no
separate model is trained. A decoy of a variant peptide keeps that peptide's proteins, so the
class has its own decoys. Reversed decoys model a random match, not the error a variant search
fears most — the spectrum of a reference peptide, or of a modified reference peptide, matched to
the variant one residue away — so the class q-value can be optimistic for exactly those cases.

**What it measures.** A control on one human file (PXD028735 HYE, Orbitrap DDA): for each of a set
of confidently identified human peptides, the reference FASTA was given a substitution so that
only `variant_fasta` holds the true sequence, beside 19,000-20,000 made-up variants that no sample
carries. Each made-up variant identification is false, so their share is a lower bound on the
class's false discovery proportion (FDP).

| At 1% | 1,000 true variants | 50 true variants |
| --- | --- | --- |
| variant PSMs by `variant_spectrum_q` (true / false, FDP) | 1,518 / 25, 1.6% | 0 / 0 |
| variant PSMs by `spectrum_q` | 1,510 / 13, 0.9% | 69 / 15, 17.9% |
| variant PSMs by both | 1,510 / 13, 0.9% | 0 / 0 |
| variant peptides by `variant_peptide_q` | 1,029 / 19, 1.8% | 0 / 0 |
| variant peptides by `peptide_q` | 1,029 / 7, 0.7% | 52 / 8, 13.3% |
| true peptides found (of those the reference search found) | 1,000 of 1,000 | 0 of 50 |

Read it this way. With many true variants, the class q-value alone is looser than the global one
(1.6-1.8% measured at a claimed 1%, a lower bound), so report a variant identification only where
**both** `spectrum_q` and `variant_spectrum_q` pass (0.9% in the control). With few true variants
in a large library, the global q-value alone lets about one false variant through for every five
true ones, and the class cannot reach 1% at all: with the +1, no class q-value falls below one
over the number of targets that outscore the class's best decoy (here 1/64 = 0.016, reported as
`lowest_q`), and never below `q_floor`, one over all its targets. Keep `variant_fasta` to
variants that can be in the samples searched (the samples' own variants), not a population
catalogue: every variant no sample carries adds false candidates and decoys and raises the floor.

**Proteins.** Variant PSMs are kept out of protein inference: they take no part in the picked
protein and protein-group FDR or in protein grouping, and are reported with `protein_q` and
`protein_group_q` 1 and their own protein list as their group. Counted as protein evidence, variant
false discoveries would move the protein results; the protein numbers of a run with variants are
those of its reference PSMs.

**What it writes.** In `results.sage.parquet` (schema version 11, or 12 with precursor labels):
`is_variant`, null on decoy rows, and `variant_spectrum_q` and `variant_peptide_q`, null on rows
whose peptide is not a variant peptide. Rows of the in-source rescue pass are not classed:
`is_variant` and both class q-values are null on them, and their proteins follow the same
reference mapping as database peptides. In `run-summary.json`, a `variants` block: the file,
`variant_proteins`, `variant_peptides`, `shared_peptides` (target peptides of a variant protein
that a `database.fasta` protein also explains, reported on that protein only),
`unpaired_peptides` (variant target peptides whose decoy collided with a target and was dropped,
so they compete without one), and for `psms` and `peptides` the class `targets` and `decoys` that
took part, the targets passing 1% by the variant q-value (`passing_variant_q`) and by the global
one (`passing_global_q`), `q_floor` (`1 / targets`, the smallest q-value the class could reach
with no decoy at all) and `lowest_q` (the smallest it did reach; above 0.01, nothing passes). Peptide counts are of database peptidoforms, so the two
channels of a SILAC peptide count twice. `lfq.parquet`, the PIN file and the quality-control tables
do not mark variant peptides, and the protein-level quality-control and report counts leave
variant PSMs out, since their `protein_q` is 1. With an entrapment FASTA as well, variant peptides
count as original targets in the peptide-level entrapment ratio; the protein-level ratio counts
the `database.fasta` proteins only, since variant proteins take no part in protein inference.

Three edge cases follow from reporting reference peptides on their reference proteins. With
`in_source` on and a semi- or non-enzymatic digest, a truncation of a variant peptide that no
longer covers the variant residue is a reference peptide, so it is not paired with its variant
parent. With the default I/L merge, an Ile-to-Leu variant merges with its reference peptide, and
the sequence shown may be the variant's spelling of it. A `ptm_library` site that names a variant
accession applies to variant peptides only.

Not built: a table of variants applied to the reference proteins at digestion, sample sheets that
say which file or channel carries which variant, and a flag for variants that have the mass of a
reference peptide plus a modification (Asn to Asp against deamidation). The FASTA must hold every
variant sequence you want searched.

## Contaminant proteins

Keratins, trypsin, serum albumin and the rest of the laboratory background are identified by
every search whether you list them or not: left out of the FASTA their spectra go to the best
wrong peptide, and left in they are indistinguishable from the sample. `database.contaminant_fasta`
keeps them in the search and tells them apart in the output.

The contaminant proteins are ordinary targets. They are digested by the same enzyme, carry the
same modifications, and get decoys by the same rule, so target-decoy competition and FDR are
what they were. The class is a second axis next to target/decoy: a decoy is a decoy whatever
file its protein came from, and only targets are split by class.

A PSM is a contaminant when **any** protein its peptide belongs to is a contaminant. A peptide
shared between a sample protein and a contaminant is therefore reported as a contaminant: the
spectrum cannot say which protein it came from, and a share that leaves such peptides out would
understate the background. The same accession or sequence may appear in both files; both are
kept, and that rule decides.

What it writes:

- `is_contaminant` in `results.sage.parquet`, null on every row when no contaminant FASTA was
  searched, and null on decoy rows.
- `contaminants` in `run-summary.json`: the file, its protein count, how many database peptides
  belong to a contaminant, and the contaminant percent of the **confident PSMs**
  (`contaminant_psm_pct`), for the run and per acquisition file. `confident_psms` is the denominator of that share: target PSMs whose
  `spectrum_q` **and** `peptide_q` are both at most 0.01. It is therefore smaller than
  `psms_at_one_percent_fdr`, which counts target PSMs at 1% spectrum q-value alone — on one
  PXD028735 file, 51,164 against 51,729.
- The file's path and SHA-256 in the provenance, under `database_inputs`, with role
  `contaminant_fasta`.

Nothing else changes: no PSM is removed, rescored or requantified, and no other column moves.
Filtering is yours — the column is there to be filtered or grouped on.

### The bundled contaminant FASTA

Sage Plus ships one, `assets/contaminants/universal-contaminants.fasta`: 381 entries covering the laboratory background that appears whatever the experiment was. It is **opt-in and off by default**. Point `database.contaminant_fasta` at it, and a configuration that does not name it searches exactly what it searched before:

```json
{
  "database": {
    "fasta": "my-proteome.fasta",
    "contaminant_fasta": "assets/contaminants/universal-contaminants.fasta"
  }
}
```

The same file is in the release archives under `assets/contaminants/` and in the container at `/app/assets/contaminants/universal-contaminants.fasta`, so a path relative to the archive root or that absolute path works without downloading anything.

The list of proteins is the universal contaminant library of Frankenfield et al. (*J. Proteome Res.* 2022, 21(9), 2104-2113, doi:10.1021/acs.jproteome.2c00145), built from 3,667 experiments. The sequences are not copied from it: that library states no license, so only its accession list was used and every sequence was downloaded again from UniProtKB release 2026_04, which publishes under CC BY 4.0. 367 of the 379 UniProt sequences are identical to the 2022 library and 12 have been revised by UniProt since; the remaining two entries are the FLAG and HA epitope tags, which have no UniProt record. `assets/contaminants/README.md` beside the file records the source, release, license, citation, checksum and how to rebuild it, and [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) carries the attribution.

No accession is tagged and no keyword is involved: as above, a protein is a contaminant because it came from the contaminant file.

**Splitting a combined FASTA.** Many distributions ship one file with the contaminants tagged in
the accession, such as MaxQuant's `CON__` entries or `Cont_` in a UniProt-style header. One line
of `awk` writes the two files this option expects (here for `CON__`; use the tag your file
carries):

```
awk '/^>/{keep = /CON__/} keep' combined.fasta > contaminants.fasta
awk '/^>/{keep = !/CON__/} keep' combined.fasta > sample.fasta
```

The tag itself is not needed afterwards: the class comes from which file a protein was read
from, and Sage Plus adds no class tag to any accession.

## In-source fragmentation

A peptide can reach the mass analyzer as a fragment of a longer peptide, or having lost a small neutral molecule, because it fragmented in the ion source instead of the collision cell. The spectrum is real and the search identifies it correctly, but the peptide was not in the sample as a peptide: it is a product of one that was. Left unmarked, such a PSM is counted as an experimental peptide and its intensity is quantified as one.

`in_source` annotates those PSMs. It is on by default for a semi-enzymatic or non-specific digest, whose search space contains the shorter peptides in the first place, and off for a fully enzymatic one; `true` and `false` override that. It runs after FDR, and it is annotation only: no score, q-value, intensity or row changes, and quantification itself is untouched. An existing configuration keeps every value it produced before; what it gains is two columns, `in_source_parent_peptide` and `in_source_type`, which are null when the annotation is off.

A confident target PSM (spectrum and peptide q-values of at most 0.01) is flagged when both hold **in the same file**:

1. its peptide occupies a span of a longer confident peptide of the same protein, or that peptide's own span with a lower mass; the modifications on the shared residues are equal except at one site; and its mass is the mass a product of that span would have; and
2. it co-elutes with the parent in that file.

The flag names the **parent**: the longest co-eluting peptide that contains the product. A product of a product therefore points at the intact peptide, with no chain to follow. The decision is per PSM, not per peptide: the same peptide can be an experimental peptide at one retention time and an in-source product at another in the same file, which is what happens when a labile modification is lost in the source.

Containment is decided in protein coordinates, not by searching one peptide's sequence inside another, so a product and its parent come from the same place in the same protein. A peptide whose sequence also occurs in an unrelated protein is not flagged because of that other protein. Modifications are compared residue by residue over the shared span, so a modification moved to another residue is a difference and not an equal total.

**Which mass a product must have.** Cleavage in the source gives the same two ion types as cleavage in the collision cell, and the mass follows from which terminus the product keeps:

| Where the product sits in its parent | `in_source_type` | Mass it must have |
| --- | --- | --- |
| Ends where the parent ends (y-type) | `fragment:suffix` | the ordinary peptide mass of its own sequence |
| Starts where the parent starts (b-type) | `fragment:prefix` | that mass **minus 18.010565** (water) |
| Shares neither terminus | `fragment:internal` | that mass minus 18.010565 |
| The parent's own span | `loss:<mass>` | that mass minus one neutral loss |

A peptide at the ordinary peptide mass of an N-terminal or internal span is therefore **not** flagged: an in-source N-terminal product is water-light, and a peptide that is not is an experimental peptide that happens to be contained in a longer one. In a search space without water-light peptidoforms — an ordinary closed search — the prefix and internal rows are consequently empty, and only suffix products are flagged.

**Candidate losses.** No new vocabulary: water (18.010565) and ammonia (17.026549), the losses configured under [`database.fragment_losses`](#generic-fragment-losses), and the losses the parent's own modifications declare in `neutral_losses` at the differing site. There is no implicit whole-modification loss: a modification's full mass counts only where you declared it among that modification's neutral losses, so an unmodified peptide co-eluting with its modified form is not flagged by itself. A labelling modification never contributes a loss, so the light channel of a labelling pair is never a product of its heavy partner. A product carries at most one loss on top of its placement's own deficit, a mass difference matches a loss within 0.005 Da, and a product that is *heavier* than its span of the parent is never flagged.

**How co-elution is decided.** An apex is a property of a peak; a PSM's retention time is only where MS2 happened to fire inside it. So where quantification gave both the product and the parent a peak in the file, the two peaks' apexes decide, and the tolerance is a fraction of the peak width: a pair co-elutes when the apexes are closer than `in_source.apex_fwhm_fraction` (default 0.25) times the narrower peak's full width at half maximum, with the file's median width standing in for a peak whose own width could not be measured. A PSM takes that verdict only if it fired inside the product peak that co-elutes, between its integration bounds: a PSM outside it belongs to another elution of the same peptide. Everywhere else — no quantification, one of the two not quantified in that file, or a PSM outside its peak — the product's PSM retention time is compared with the parent's median retention time in the file, against a tolerance in minutes. Both modes ask the file itself to have identified the parent confidently.

Judging on the peaks is cleaner than judging on PSM retention times. On a semi-enzymatic search of one PXD028735 file with quantification on, the search gives 4,168 candidate pairs; 2,513 of them had both peaks in the file with the PSM inside the product's peak (median peak width 0.2613 min) and were judged on apexes, the other 1,655 on retention times. Those 2,513 pairs, judged each way:

| Decided by | Window | Co-eluting pairs | Expected by chance |
| --- | ---: | ---: | ---: |
| apexes | **0.25 peak widths** (the default) | 153 | 6.2 (4.0%) |
| apexes | 0.20 peak widths | 134 | 5.0 (3.7%) |
| apexes | 0.15 peak widths | 109 | 3.7 (3.4%) |
| apexes | 0.10 peak widths | 84 | 2.5 (2.9%) |
| PSM retention times | 0.50 min | 238 | 45.1 (19.0%) |
| PSM retention times | 0.25 min | 170 | 22.6 (13.3%) |
| PSM retention times | 0.15 min | 110 | 13.5 (12.3%) |
| PSM retention times | 0.05 min | 24 | 4.5 (18.8%) |

At a comparable number of pairs — 153 on apexes against 170 on retention times — the apexes cut the coincidence from 13.3% to 4.0%, and no retention-time window reaches 5%: below about 0.15 min the window starts cutting real products faster than coincidence, and the chance fraction rises again. The 1,655 pairs without both peaks keep the retention-time rule, where they give 87 co-eluting with 13.6 expected (15.6%).

**The retention-time tolerance.** Derived from each file, not fixed: the median of how far each of two PSMs of one peptide sits from the centre of the pair, over every pair of PSMs of every peptide seen more than once in the file. Distances from a peptide's median retention time would be biased low — the median PSM is zero from itself by construction — and the pair's half distance is the quantity the window applies, since a PSM is compared with the parent's median. Different charge states count as repeats, so no MS1 data and no quantification are needed. A file with fewer than 20 such pairs, or whose repeats all sit at one retention time, falls back to 0.2% of its retention-time span. `in_source.rt_tolerance` replaces the derivation. Both windows are symmetric, and a pair co-elutes when the difference is smaller than the tolerance.

The median rather than a high percentile, because the window sets how much of the flagged set is coincidence. On the file above it is 0.255 min, and a search of it without quantification — where every pair is judged on retention times — flags 241 PSMs from 265 co-eluting pairs of 4,168, with 36.6 expected by chance (13.8%). With quantification on, the same search flags 217: 136 on apexes and 81 on retention times.

**What the check reports.** `run-summary.json` gains an `in_source` block: `flagged_psms`, then one `modes` entry per way co-elution was decided (`apex` or `rt`, each with its own `unit`, `tolerance` and `tolerance_source`), and inside each mode `totals` and one `placements` entry per placement, with `candidate_pairs` (pairs that passed the sequence and mass test), `coeluting_pairs`, `expected_by_chance` and `flagged_psms`. The same records appear per file under `files`, together with that file's `median_fwhm`. No record pools the modes: a difference in peak widths is not a difference in minutes, and a pair is counted in the mode that decided it and in no other. In-source products pile up at a difference of zero while unrelated pairs spread out, so each record carries a `rt_difference_histogram` on a fixed grid of 0.05-unit bins, each centred on a multiple of 0.05, out to 5 units of that mode's own scale, and `expected_by_chance` is the density of candidate pairs between 1 and 5 units from zero, scaled to the window's width. A `coeluting_pairs` count close to `expected_by_chance` means the flag found nothing but chance; reading the histogram is how you choose a tighter tolerance.

**What it does not do.** Unless `in_source.rescue` is on (below), it does not rescue unidentified MS2 spectra, look for products in MS1 only, sum a product's intensity into its parent, or exclude any row from quantification. Filtering is yours: the columns are there to be filtered or grouped on.

### In-source rescue

In a fully enzymatic search an in-source product, such as a truncated tryptic peptide, is not in the database, so its MS2 spectrum stays unidentified and the annotation above never sees it. `"in_source": {"rescue": true}` adds a second pass for those spectra. It runs per file, after the main search, its FDR, protein inference and quantification:

1. **Parents** are the file's confident target PSMs, at the thresholds the annotation uses (spectrum and peptide q-value at most 0.01).
2. **Candidates** of each parent are every N-terminal truncation (a C-terminal piece, `fragment:suffix`, at the ordinary peptide mass of its span) and every C-terminal truncation (an N-terminal piece, `fragment:prefix`, which is b-type and 18.010565 Da light, searched as its span carrying a C-terminal −18.010565 Da so the y-series fragments shift with it), down to `database.enzyme.min_len` residues, and the parent after losing water or ammonia (`loss:18.0106`, `loss:17.0265`), placed on the N-terminus where the dominant in-source losses happen (pyroglutamate from an N-terminal E or Q). Modifications on the residues a piece keeps stay where they were; a terminal modification stays only on a piece that keeps that terminus. Internal pieces and losses declared by modifications are not generated in this version. A candidate already in the database is dropped, because the main search scored it. A piece's missed cleavages are counted on the piece itself.
3. **Decoys:** every candidate gets the decoy every database peptide gets, its interior reversed. A candidate whose decoy reads the same as itself (a palindromic interior), as another candidate, or as a database peptide is dropped together with its decoy, as the database digest drops such decoys, so every candidate that is searched has its own decoy; `dropped_decoy_collisions` counts them.
4. **Spectra:** each file is read again, and only its MS2 spectra without a confident PSM are processed, filtered by `min_peaks` and searched, with the main search's tolerances, scorer and spectrum processing, against a small database built from that file's candidates, without the search's mass offsets. A spectrum is its ID and its occurrence among the file's spectra of that ID, as in the search, so a repeated ID is told apart. A spectrum whose precursor has no charge is not searched (`skipped_without_charge`): trying every charge would read a parent's own spectrum at a fraction of its mass, where its truncations lie. A piece that keeps no labelled residue of a SILAC parent is in no channel, as the database digest leaves such a peptide. The pass is all or nothing: if it fails on any file, for example because the file cannot be read again, no rescue rows are written for any file, every output is written exactly as a run without the pass writes it (version 7 or 8 `results.sage.parquet`, no `in_source_rescued` column; with `database.variant_fasta`, version 11 or 12 with that column null), `run-summary.json` records only the failure, in `in_source.rescue_error` (`file_id`, `path`, `message`), with no per-file counts, an error naming the file is logged, and Sage exits with an error after writing them.
5. **Co-elution:** a spectrum keeps its best-scoring hit among the candidates whose parent elutes where the spectrum was acquired: inside one of the parent's quantified peaks in that file when quantification gave it one, otherwise within the file's retention-time tolerance (derived as above, or `in_source.rt_tolerance`) of the parent's median retention time. A candidate that several parents give is reported against the longest of them that co-elutes. Each spectrum is searched against only the candidates of parents that co-elute with it: the others are dropped before any candidate is cut, in every precursor window, isotope error and charge, as if the database held no others, so they cannot crowd one out. A candidate that several parents give lies in all of their proteins.
6. **Error control:** the kept hits of a file, targets and decoys, compete on the score, and each gets a q-value from that competition alone: the smallest `(decoys + 1) / targets`, counted over the hits at or above a score threshold, of any threshold at or below its own score, as the main spectrum FDR computes it. Equal scores share a threshold. A rescued PSM is a target at rescue q-value at most 0.01.
7. **Precursor tolerance:** the pass needs the precursor window to stay well short of the smallest product-to-parent mass difference, the parent less ammonia at 17.0265 Da: the configured tolerance at `database.peptide_max_mass` plus the largest isotope error must be below 16 Da. Wider, as in an open search, a parent's own spectra that missed the main threshold would match its truncations, which share its fragment series, and reversed decoys cannot model that, so the rescue q-value would be optimistic. Such a configuration is refused before the search starts.

**Output.** The rescue rows, targets and decoys (label −1) alike, are added to `results.sage.parquet` after the search's own, subject to `output_filter.psm_q_value` like every row, with `in_source_parent_peptide` and `in_source_type` filled and one more column, `in_source_rescued`, true on them and false on every other row. The column exists only when `rescue` is on and the pass completed on every file, so the file is schema version 9 (10 with precursor labels) then, and every other search writes the version 7 or 8 file it always did. A rescue row's `spectrum_q` is its rescue q-value; its `peptide_q`, `protein_q` and `protein_group_q` are 1, its `sage_discriminant_score` is 0 and its `posterior_error` is 1, because it was never in those calculations. Its `aligned_rt` is on the run's aligned scale when the run was aligned, and its `immonium_*` columns are filled when `immonium` is on. Rescue rows appear in no other output: not in `lfq.parquet`, the PIN file, the site reports or the quality-control tables. `run-summary.json` gets `in_source.rescue`, one record per file: `parents`, `candidates`, `searched_spectra`, `target_hits`, `decoy_hits`, `rescued_psms` and those split into `rescued_suffix`, `rescued_prefix` and `rescued_loss`, `dropped_decoy_collisions` and `skipped_without_charge`. A run whose pass failed has `rescue_error` instead.

The pass searches DDA spectra only: a configuration that turns it on with `wide_window` or `dia` is refused, as is one with `override_precursor_charge`, which would try every charge on each scan.

## Quality-control outputs

Every search summarizes how the sample was digested, measures how much of each file was identified, compares the amino acid composition of what was identified with what the database predicts, reports the charge states and chromatographic width of its confident precursors, and checks MS1 spectra for polymer contamination. The per-file headline numbers of all of it are in `qc.tsv`; the identification rate across each gradient is in `qc.gradient.tsv`. The digestion summary is written to `digestion.tsv` and to `run-summary.json` under `qc.digestion`; the composition comparison to `qc.composition.tsv`, with its headline numbers under `qc.composition`; the charge and chromatography table to `qc.chromatography.tsv`, with the same rows under `qc.chromatography`; polymer shares are logged and written to `run-summary.json` under `qc.polymers`; the MS2 spectra (MS level 2; MS3 reporter scans are not counted) of each file by the mass analyzer that recorded them (`orbitrap`, `astral`, `tof`, `ion_trap`, `other`, `unknown` when the file does not say) are under `qc.acquisition.files[].ms2_by_analyzer`, counted when the file is read; and, where the MS1 spectra were decoded by an Orbitrap, Astral or TOF analyzer without ion mobility, `isolation`: the precursor isolation purity of its MS2 spectra (`ms2_judged`, `median_purity_pct`, `ms2_below_75_pct`, `ms2_below_50_pct`), the share of the MS1 intensity in each isolation window that belongs to the precursor's own isotopes. A search with at least one variable modification also writes the occupancy of each searched definition to `qc.modifications.tsv` and `qc.modifications`. These outputs report numbers, never a pass or a fail: there are no thresholds, and an outlier file is one you see by sorting the table. The judgements are in `findings.json`, from the same numbers ([findings](#findings)).

### Findings

Every search also writes `findings.json`: coded checks of the finished run (an empty file, a mass offset, a precursor window that clips real errors, depleted cysteine, too few decoys, and others), each with the number measured, the threshold, the evidence in the output files and, where the fix is a configuration change, an RFC 6902 JSON Patch against the run's configuration. `run-summary.json` then has `schema_version` 10 and a `findings` block with the counts by severity and the codes. The checks read only what the run wrote: they never change a search or another output. `"findings": false` turns them off and writes the version 9 summary. `sage diagnose <output_directory>` runs the same checks on any existing local output directory, including runs made before findings existed, and writes `findings.json` there (`--output PATH` writes elsewhere, `--output -` to stdout). Codes, thresholds and the agent guide are in [docs/findings.md](docs/findings.md); the schema is [`schemas/findings.v1.schema.json`](schemas/findings.v1.schema.json).

- **findings**: Boolean. Write `findings.json` and the `findings` block of `run-summary.json` (default: true).

### Per-file QC table (`qc.tsv`)

One row per input file, one column per metric, repeating the headline number of every other QC output so that one table shows a whole run. There is no `total` row: a retention-time span and an identification rate do not pool across files, and the pooled digestion counts are in `digestion.tsv`. The column order, types and meaning are published in [`schemas/qc.v1.tsv.schema.json`](schemas/qc.v1.tsv.schema.json).

- `file`: Input file name, as in `digestion.tsv` and the PSM output.
- `ms1_spectra`, `ms2_spectra`: Spectra read from the file. `ms2_spectra` counts MS level 2 and above and is the denominator of the identification rate. `ms1_spectra` counts full MS1 scans only: selected ion monitoring (SIM) and zoom scans, which record one narrow m/z range, are left out of every MS1 measure, of label-free quantification and of DIA, and counted in `run-summary.json` under `excluded_ms1_scans` (see [findings](docs/findings.md#sp-io-005)). This applies only when the file also has full MS1 scans: a file whose MS1 is all SIM (WiSIM-DIA) or all zoom keeps those scans as its MS1. A BoxCar run (box scans are multiplexed SIM, `SIM msx ms [a-b, c-d, ...]`) is measured from its full scans only.
- `rt_start_min`, `rt_end_min`: First and last scan start time read, in minutes.
- `ms1_read`: 1 when the file's MS1 spectra were read, 0 when they were not (an MGF; a Bruker TDF file searched without `quant.lfq`; or a Thermo `.raw`, mzML or mzMLb file searched without `quant.lfq`, without DIA and with `polymer_check` off, the configuration where their MS1 peaks are not decoded at all). These files still report the retention-time span and the gradient bins of every scan the file holds, because the reader keeps each undecoded spectrum's metadata. Every MS1 column is zero when this is 0 because nothing was measured, not because the measurement was zero.
- `ms1_tic`: MS1 total ion current summed over the file: each spectrum's stated total ion current, or its summed peak intensities where the file states none. This includes profile MS1 spectra, which the polymer check skips, so it is not the `total_ion_current` of `qc.polymers`.
- `psms`, `peptides`, `proteins`: Rank-1 target PSMs at 1% spectrum q-value; distinct target peptide sequences (modifications ignored) among those that also pass the peptide q-value; distinct protein accessions among those that also pass the protein q-value, which only proteotypic peptides can. `peptides` counts what was identified, with no decoy correction; `digestion_peptides` is that same count with the decoy sequences subtracted, so the two differ by how many of those identifications are expected to be false.
- `ms2_identified`, `ms2_identified_pct`: MS2 spectra carrying at least one of those PSMs, and their percent of `ms2_spectra`. `ms2_identified` is below `psms` when a chimeric search reported several rank-1 PSMs for one spectrum.
- `q_value`: The q-value threshold every count in the row used (0.01).
- `digestion_peptides`, `missed_cleavage_pct`, `semi_n_pct`, `semi_c_pct`, `non_enzymatic_pct`: This file's row of `digestion.tsv`, repeated. `digestion_peptides` is `peptides` minus the distinct decoy sequences passing the same filter, floored at zero, and is the denominator of the four percentages beside it; it is in the table because those percentages are meaningless without it.
- `top_polymer`, `top_polymer_tic_pct`: The polymer carrying the largest share of this file's MS1 TIC, and that share, from `qc.polymers`; `-` and 0 when the file's MS1 spectra were not read.
- `largest_shift_residue`, `largest_shift_log2_ratio`, `jensen_shannon_distance`: This file's headline numbers from `qc.composition.tsv`: the residue whose observed share moved furthest from the database's expectation, that shift as a log2 ratio, and the Jensen-Shannon distance over the whole profile. All three are empty, as in `qc.composition.tsv`, when no residue has a finite ratio or neither profile counted residues, because an absent shift is not a shift of zero.
- `charge_1_pct`, `charge_2_pct`, `charge_3_pct`, `charge_4_plus_pct`, `charge_unknown_pct`: Charge-state shares of this file's confident precursors, from `qc.chromatography.tsv`. Charge 4 stands for 4 and above, and the unknown column is there so the five sum to 100.
- `peak_width`, `peak_width_kind`: The file's chromatographic width in its own retention-time unit, and which quantity that width is (`lfq_median_fwhm` with quantification, otherwise the repeat-PSM spread or its fallback). A width in one file's unit is not comparable with another's unless the kind matches.
- `quantified_precursors`, `transferred_pct`: Precursors with an integrated intensity in this file, and the percent of them carried in by match-between-runs with no direct MS2 evidence here. Empty without quantification.
- `modifications_searched`, `top_modification`, `top_modification_occupancy_pct`: How many searched variable-modification definitions `qc.modifications.tsv` reports for this file, the one with the highest occupancy, named as that table names it, and its percent of eligible sites. Empty when no modification was searched.
- `contaminant_psms`, `contaminant_psm_pct`: This file's confident PSMs from the contaminant FASTA and their percent of its confident PSMs, the same number `run-summary.json` reports under `contaminants.files`. Empty without `database.contaminant_fasta`.
- `in_source_flagged_psms`: PSMs of this file flagged as in-source fragmentation or in-source neutral-loss products. Empty when `in_source` is off.
- `gradient_bins`, `empty_gradient_bins`, `no_ms2_gradient_bins`, `min_bin_identified_pct`, `max_bin_identified_pct`: Summary of this file's rows in `qc.gradient.tsv`: how many bins it was split into (10, or 0 for a file with no spectra), how many of them acquired MS2 spectra and identified none, how many acquired no MS2 spectrum at all, and the lowest and highest identification rate among the bins that count. A bin with no MS2 spectrum is not an empty bin: nothing was tried in it, which is ordinary at the start and end of a gradient, so it is counted separately in `no_ms2_gradient_bins` and left out of the two rates. **`empty_gradient_bins`, `min_bin_identified_pct` and `max_bin_identified_pct` consider only the bins that acquired at least 1% of the file's MS2 spectra**, because a rate over a handful of scans is noise: on one PXD028735 file the last bin acquired 2 MS2 spectra and identified both, which would otherwise report the file's best region as 100%. `no_ms2_gradient_bins` stays literal, counting only bins with no MS2 spectrum at all, and `qc.gradient.tsv` keeps every bin with its own counts, so the small bins are still there to read.

### Identification rate across the gradient (`qc.gradient.tsv`)

The identification rate of a whole file hides where it was lost. Each file is split into ten equal-width retention-time bins over its own first and last scan start time, and each bin reports what was acquired and what was identified, so a spray dropout, a dead region of the gradient or a file that simply failed is visible as a run of empty bins. One row per file and bin, published in [`schemas/qc_gradient.v1.tsv.schema.json`](schemas/qc_gradient.v1.tsv.schema.json).

- `file`, `bin`: Input file name and the zero-based bin index in retention-time order, 0 to 9.
- `rt_start_min`, `rt_end_min`: The bin's edges in minutes. They divide each file's own span into ten equal widths, so they differ between files; the last bin includes its end.
- `ms2_acquired`, `ms2_identified`, `ms2_identified_pct`: MS2 spectra whose scan start time falls in the bin, those carrying a confident PSM (binned by the PSM's retention time), and the percent.
- `ms1_spectra`, `ms1_tic`: MS1 spectra in the bin and their summed total ion current, defined as in `qc.tsv`; both zero when the file's MS1 spectra were not read. Summed MS1 intensity is what distinguishes a bin where the spray stopped from one where the peptides ran out.

Both tables cost nothing extra to read: the spectrum census is one pass over the spectra already in memory, taken in the same place as the polymer scan, and the identification counts are one pass over the PSMs after FDR. With `dia.mode = "pseudo"` the denominator is the acquired isolation windows while the PSMs come from pseudo-spectra built from them, so `ms2_identified_pct` can exceed 100.

### Digestion summary (`digestion.tsv`)

The summary counts distinct peptide sequences (modifications ignored), not PSMs, from rank-1 PSMs with spectrum and peptide q-values of at most 0.01. Decoy peptides passing the same filter estimate the false targets: each count is the number of distinct target peptides minus the number of distinct decoy peptides in the same class, floored at zero. `digestion.tsv` has one row per input file and a final `total` row; the total counts each sequence once across all files, so it is not the sum of the file rows.

- `file`: Input file name, or `total`.
- `target_peptides` / `decoy_peptides`: Distinct target and decoy sequences passing the filter.
- `peptides`: Denominator of every rate: `target_peptides - decoy_peptides`.
- `missed_cleavages_0`, `missed_cleavages_1`, `missed_cleavages_2_plus`: Peptides with 0, 1, and 2 or more internal enzymatic sites. Sites are counted from the residues with the configured enzyme rule (`cleave_at`, `restrict`, `c_terminal`), so semi-enzymatic and custom-cleavage peptides are counted the same way.
- `semi_n` / `semi_c`: Peptides whose N-terminus (ragged N-terminus) or C-terminus (ragged C-terminus) was not produced by the enzyme, while the other terminus was.
- `non_enzymatic`: Peptides with neither terminus produced by the enzyme.
- `missed_cleavage_pct`, `semi_n_pct`, `semi_c_pct`, `non_enzymatic_pct`: Each count as a percentage of `peptides`; `missed_cleavage_pct` covers peptides with at least one missed cleavage.

A terminus is enzymatic when it is a protein terminus, a custom cleavage site of that protein (`custom_cleavage_sites`), or the enzyme cuts the bond between the flanking residue and the peptide. A peptide found in several proteins is classified at its most enzymatic occurrence. A peptide expanded from ambiguous FASTA residues (`expand_ambiguous_residues`) is classified on its residues as written, as the digest cleaved them: an X searched as K or R is not a missed cleavage, and an X searched as P after a K does not make the N-terminus ragged. Ragged and non-enzymatic peptides can only be identified when the database contains them, so these rates are zero for a fully enzymatic search unless semi-enzymatic digestion (`semi_enzymatic`) or a peptide list add such peptides. Peptides without recorded protein occurrences (for example from a peptide list without flanking residues) count towards `peptides` and missed cleavages but not towards the termini classes. Non-specific digestion (`cleave_at: ""`) reports every peptide as enzymatic with no missed cleavages.

### Amino acid composition (`qc.composition.tsv`)

A residue that goes missing from the identifications is a search problem, not a sample problem: cysteine low means the alkylation or its static modification is wrong, methionine low means oxidation was not searched, lysine low means the lysines are blocked, and every residue shifted at once means the FASTA is wrong or a second species is present. The comparison that shows this needs an expectation, and the expectation Sage uses is the search database itself.

For each file, the observed profile counts the residues of its distinct confident target peptide sequences: rank-1 PSMs with spectrum and peptide q-values of at most 0.01, counted once per sequence however many PSMs or peptidoforms carry it, modifications ignored. The expected profile counts the residues of the distinct in-silico peptide sequences in the search database that belong to the proteins identified in that file. Because the expectation comes from the database, it carries the same enzyme, length limits, missed cleavages and protein composition as the observations: no species or vertebrate reference table is involved, and a search of one organism, a mixture or a metagenome is handled the same way.

Both profiles count **interior residues only**. The residue at a terminus the enzyme produced is dictated by the enzyme rather than the protein, and counting it would report the digest rule: with trypsin, nearly every peptide ends in K or R. A terminus the enzyme did not produce keeps its residue, so a ragged terminus contributes it, and a non-specific digest (`cleave_at: ""`) contributes every residue of every peptide. Peptides without recorded protein occurrences also keep every residue. A peptide is classified at its most enzymatic protein occurrence, as in the digestion summary, except that custom cleavage sites are not treated as enzymatic here; both profiles are classified by the same rule, so the ratio between them is unaffected.

`qc.composition.tsv` has one row per file and residue, then the same residues for a `total` row. The total counts each sequence once across the run and expects the database peptides of every protein identified anywhere in it, so it is not the sum of the file rows.

- `file`: Input file name, or `total`.
- `residue`: One-letter amino acid code. A row appears when the residue was counted in either profile, so a residue absent from both is absent from the table.
- `observed` / `observed_fraction`: Interior residues of this kind, and their share of all interior residues observed in that file.
- `expected` / `expected_fraction`: The same for the database peptides of the identified proteins.
- `log2_ratio`: `log2(observed_fraction / expected_fraction)`. Negative means the residue is identified less often than the database predicts. Empty when either fraction is zero, where the ratio has no finite value.

`run-summary.json` records the headline numbers per file and for the run under `qc.composition`: the peptide and residue counts of both profiles, the residue with the largest absolute `log2_ratio` and that value (`largest_shift_residue`, `largest_shift_log2_ratio`), and the Jensen-Shannon distance between the whole profiles (`jensen_shannon_distance`), which is the square root of their Jensen-Shannon divergence in bits: 0 for identical profiles, 1 for profiles with no residue in common. The distance is absent when either profile counted no residues, and the largest shift is absent when no residue has a finite ratio.

No p-value is reported and no threshold is applied. A profile holds hundreds of thousands of residues, so any statistical test is significant in every run, and significance would say nothing about size. Read the ratios, and compare them with the range seen in runs known to be good.

**The two profiles are matched on missed cleavages.** Each missed cleavage leaves a cleavage residue inside the peptide, and the database holds every missed cleavage the digest allows while the peptides that are actually identified are mostly fully cleaved, so comparing the two directly reports that difference and little else: on four PXD028735 files searched with trypsin and two missed cleavages, the identified peptides carried 0.097 interior K or R each against 1.173 for the database peptides of the same proteins, putting K and R near a log2 ratio of -3.0 in every file and making one of them the largest shift every time. The expected profile is therefore a weighted average of the database profile of each missed-cleavage class, weighted by the share of that file's observed interior residues in the same class, which cancels the digest without naming an enzyme or a residue. `matched_observed_residues` in `run-summary.json` counts the observed residues whose class the database could match and which therefore carry the weights; it equals `observed_residues` unless the database holds no peptide of some observed class, and when no class can be matched at all the expected fractions fall back to the plain database profile.

In `qc.composition.tsv` the `expected` column stays the raw residue count of the matched database peptides, while `expected_fraction` is the weighted fraction, so `expected_fraction` is not `expected` divided by the column's total.

Two further caveats. The expectation is the database as built: with `prefilter` enabled, or any peptide limit that drops peptides, the expected profile describes the database that was searched and not the whole in-silico digest. And a protein identified by one peptide contributes all of its database peptides to the expectation, which is the point (it removes the bias from which proteins are abundant) but makes the expectation noisier for a file with few identifications.

The comparison reads data the run already holds: no spectrum is re-read, and the work is one pass over the retained PSMs and one over the database peptides, taking under a second for a 2.8 million peptide database.

### Charge and chromatography (`qc.chromatography.tsv`)

One row per file, then a `total` row, from the rank-1 target PSMs at 1% spectrum and peptide q-value. Charge states are counted as PSMs rather than peptides, because a charge state belongs to a PSM: `charge_1_pct` through `charge_4_plus_pct` and `charge_unknown_pct` are percentages of `confident_precursors` and sum to 100. Charge 4 and above share one bucket, and a file that states no charge for a spectrum is counted in `charge_unknown_pct` rather than being dropped, so the denominator is every confident PSM.

`peak_width` is a chromatographic width in the file's own retention-time unit, and `peak_width_kind` says which of two quantities it is. They are not interchangeable:

- `lfq_median_fwhm`, when `quant.lfq` is on: the median full width at half maximum of that file's integrated precursor peaks, taken from the same per-file peak geometry `lfq.parquet` reports. A peak whose trace never falls to half height inside the traced window contributes no width.
- `repeat_psm_spread`, when quantification did not run, or for a file where no peak gave a width: the median of half the distance between every pair of PSMs of one peptide in that file, over every peptide identified more than once. Different charge states of one peptide count as repeats, so the estimate needs neither MS1 data nor quantification. This is the same quantity, computed by the same code, that the in-source check derives its co-elution tolerance from (see [In-source fragmentation](#in-source-fragmentation-and-neutral-losses)), and it is a spread between identifications, not a peak width: for the same file it is typically a fraction of the LFQ width, and the two should never be compared across rows of different kinds.
- `repeat_psm_spread_fallback`: the same, for a file with fewer than 20 such pairs or whose repeats all sit at one retention time, where a fixed fraction of the file's retention-time span stands in. A row with this kind says the file had too few repeats to measure, not that it eluted that sharply.

With quantification on, `quantified_precursors` counts the precursors with an integrated MS1 intensity in that file and `transferred_precursors` counts the ones among them with no direct MS2 evidence in that file, which is how match-between-runs carries a quantity into a file that did not identify the precursor; `transferred_pct` is their share. With `quant.lfq_settings.mbr` off the transferred count is zero, and without quantification all three columns are empty. The `total` row pools the charge counts and the quantification counts but leaves `peak_width` empty: a width in one file's retention-time unit does not average with another's.

The whole table comes from data the run already holds, in one pass over the retained PSMs and one over the quantification map; no spectrum is re-read.

### Variable modification occupancy (`qc.modifications.tsv`)

How often the sites a searched variable modification could occupy actually carry it. One row per input file and searched definition, then the same rows for the whole run under `total`; written only when the search has at least one variable modification, and also recorded in `run-summary.json` under `qc.modifications`. The table is PTM-neutral: every rule and mass comes from the configuration, so a modification Sage knows nothing about is reported like any other.

Rows are counted over **distinct peptidoforms**, not PSMs, so an abundant peptide does not weigh more than a scarce one. A peptidoform counts when a rank-1 target PSM identifies it with spectrum and peptide q-values of at most 0.01, however many PSMs support it; decoys are excluded. The `total` rows count each peptidoform once across files, so they are not the sum of the file rows.

- `file`: Input file name, or `total`.
- `site_rule`: The definition's site rule as a configuration key writes it, for example `M`, `peptide_n_term` or `internal_residue:K`. A definition configured at several site rules has one row per rule, so `M` and `W` oxidation are reported separately.
- `mass`, `name`: The definition's monoisotopic mass, and its configured name (empty for a definition written as a bare mass).
- `search_mode`: `database` for a definition expanded into the fragment index, `mass_offset` for one tested at search time.
- `peptidoforms`: Peptidoforms with at least one site this rule selects.
- `modified_peptidoforms`: Those carrying this definition on at least one of those sites.
- `eligible_sites`: Sites the rule selects, summed over `peptidoforms`.
- `modified_sites`: Eligible sites carrying this definition.
- `occupancy_pct`: `modified_sites` as a percent of `eligible_sites`, zero when no site is eligible.

Eligible sites come from the same resolver the search and the PTM localizer use, so a site is eligible exactly when the search could have modified it: the rule's own site rules, protein context for a `motif:` rule, and, for a definition with `site_mode: library`, only the sites the PTM library supports. A site counts as modified when the modification applied there is this definition - the same mass, name, neutral losses and channel offsets - so a different modification at an eligible site, or the same mass applied by a different definition, does not count.

Read it as a site-level share of the identified peptidoforms, not as stoichiometry: it says how much of what was identified carries the modification, not how much of the protein in the sample does, which needs the intensities of the modified and unmodified forms. Two consequences are worth knowing. A `mass_offset` definition is placed at most once per peptide, so its occupancy cannot exceed one site per peptidoform however many sites are eligible. And a modification that makes a peptide easier to identify is over-represented among identified peptidoforms, which is why the denominator is the eligible sites of the peptidoforms that were identified, not of the database.

Low occupancy of a modification you searched says the search space was wider than the sample needed; high occupancy of one you expected to be rare (artefactual oxidation, carbamylation, a label that should be complete) says the sample preparation, not the search, is what to look at. The complement is the amino acid composition check, which names a residue that goes missing because of a modification that was *not* searched.

### Polymer contamination (`qc.polymers`)

Detergents and plastics ionize as ladders of peaks one repeat unit apart. Sage searches each centroided MS1 spectrum for three ladders: polyethylene glycol (PEG, 44.0262 Da repeat, water end group), polypropylene glycol (PPG, 58.0419 Da, water end group) and cyclic polysiloxane (74.0188 Da, e.g. the 445.12 lock mass), at charges 1 to 3 with H+, Na+ and NH4+ adducts. A peak counts only when at least 4 consecutive ladder members are found within 10 ppm; each peak counts once per polymer.

For each file, `qc.polymers` reports the number of centroided MS1 spectra scanned (`ms1_spectra`), profile MS1 spectra skipped (`skipped_profile_spectra`), the summed MS1 intensity (`total_ion_current`), and per polymer the ladder intensity and its percent of the MS1 TIC (`polymers[].tic_pct`). A log line gives the shares per file. When one polymer carries more than 5% of a file's MS1 TIC, Sage logs a warning and records it in `run-summary.json` `warnings` with code `polymer_contamination`.

The check is on by default and needs no extra reading: mzML, mzMLb and Thermo RAW readers already parse MS1 spectra in DDA searches, and the scan adds about 1% to spectrum reading (85 ms against 9.2 s of file IO for a 1.2 GB Orbitrap DDA mzML with 26,352 MS1 spectra, debug build; up to 2% on a loaded machine). Files without MS1 spectra (MGF), and Bruker TDF files, DDA or diaPASEF, whose MS1 frames are only read with `quant.lfq`, have no `qc.polymers` entry. Profile-mode MS1 spectra are skipped.

It is the only quality control that reads MS1 peaks, so `polymer_check: false` is what lets a Thermo `.raw` search that does not quantify skip MS1 decoding altogether: the reader then passes over every MS1 scan before its peak block is read, which on a 3.2 GB PXD028735 `.raw` took the file read from 0.94 to 0.53 seconds and peak memory from 2.69 to 2.29 GiB at 8 threads (release build, inside an exclusive reservation, two runs each). The search and every other output are unchanged; `qc.tsv` reports no MS1 measurement, as it does for a Bruker file. mzML and mzMLb input follow the same rule: with the check off and no quantification or DIA, the MS1 arrays are neither copied out of the XML nor decoded, and each MS1 spectrum is kept with its metadata only, which on a 1.2 GB PXD028735 mzML took the file read from 4.07 to 3.48 seconds and peak memory from 4.37 to 4.02 GiB at 8 threads (release build, inside an exclusive reservation, median of three runs each). With the check on, which is the default, a `.raw`, mzML or mzMLb search decodes its MS1 spectra exactly as it did before.

### Diagnostic ions (`diagnostic_ions.tsv`)

With `diagnostic_ions` enabled, every MS2 spectrum is searched for each configured ion on its raw peak list, before deisotoping and peak trimming, with one binary search per ion per spectrum. When several peaks fall inside an ion's tolerance window, the most intense one is reported. `diagnostic_ions.tsv` has one row per ion found in a spectrum; spectra without any hit have no rows. PSM output columns are unchanged: join on `file` and `scannr` to relate hits to PSMs.

- `file`: Input file name.
- `scannr`: Spectrum identifier, as in the PSM output.
- `ion`: Configured ion name.
- `mz`: Observed m/z of the matched peak.
- `relative_intensity`: Matched peak intensity divided by the summed intensity of the spectrum's raw peaks.

In DIA pseudo mode the scan runs on the raw wide-window MS2 spectra before they are converted to pseudo-spectra, by design: diagnostic ions are fragments of whatever co-isolated in the window, so `scannr` names the raw window scan, not a pseudo-spectrum. timsTOF diaPASEF pseudo-spectra are built straight from the frames, so their raw window spectra are read, and scanned, only with `quant.lfq`; without it a diaPASEF file has no QC entry.

A log line gives the percent of MS2 spectra containing each ion, and `run-summary.json` records per ion and per file the number and percent of MS2 spectra containing it under `qc.diagnostic_ions`. On a 1.2 GB Orbitrap DDA mzML with 109,507 MS2 spectra, the scan with the six built-in ions added 20-50 ms to about 9 s of file IO (debug build).

### Immonium ions

An immonium ion is the single-residue internal fragment of a peptide, at the residue mass minus CO plus a proton. With `immonium` enabled, every scored PSM is checked against its processed spectrum (after deisotoping and peak trimming, the peaks the search scored) for:

- **Residue ions** of unmodified P (70.0651), V (72.0808), L/I (86.0964), H (110.0713), F (120.0808), Y (136.0757) and W (159.0917), unless `residue_ions` is false. Their intensity tracks the presence of the residue in the peptide (Hohmann et al. 2008, *Anal. Chem.* 80:5596).
- **Modified-residue ions** that the search's modifications declare in `immonium_ions`, for example phosphotyrosine at 216.0420 and acetyl-lysine at 126.0913 (see [Static and variable behavior](#static-and-variable-behavior)). None are used by default. Each ion is labeled `Name@Sites`, for example `Phospho@Y` or `Acetyl@K`.

A peak counts when it is within `tolerance` and singly charged (or its charge is unknown). A residue counts as present only where it is unmodified, so the Y ion is unexplained for a peptide whose only Y is phosphorylated. A modified ion is explained only when the peptide carries that modification on a site the ion was declared for: `Phospho@Y` is explained by a phosphorylated Y, not by a phosphorylated S or T. The evidence fills seven columns of `results.sage.parquet`, null when `immonium` is off:

- `immonium_explained`: residue ions observed whose unmodified residue is in the peptide.
- `immonium_missing`: residue ions of the peptide that are not observed. An ion below the lowest retained peak is not counted, since it may be outside the scan range.
- `immonium_unexplained`: residue ions observed whose residue is not in the peptide.
- `immonium_residue_ions`: labels of the residue ions observed, comma-separated.
- `immonium_modified_explained` / `immonium_modified_unexplained` / `immonium_modified_ions`: the same for the modified-residue ions.

With `write_pin`, the five counts are added to `results.sage.pin` before `Peptide` for external rescoring. With `rescore` (the default when `immonium` is on) they are also appended to the linear discriminant's features; with `rescore: false` scores, identifications and q-values are those of a search without the option. The ions never enter the fragment index, the hyperscore or PTM localization. Mass-offset PSMs are checked against the unmodified peptide, and peaks are matched at their observed m/z, without `mass_recalibration` corrections. DIA pseudo-spectra are checked like DDA spectra, although an immonium ion in a wide window may come from any co-isolated peptide. With `immonium` off or absent, scores, identifications and q-values are unchanged and the `immonium_*` columns are null.

The counts are evidence, not a site call: a pY ion supports a phosphotyrosine somewhere in the spectrum's peptides (co-isolated peptides included), not a particular site. See [`benchmarks/IMMONIUM.md`](benchmarks/IMMONIUM.md) for the literature and benchmark results.
