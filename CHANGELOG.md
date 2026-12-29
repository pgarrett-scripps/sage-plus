# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Sage Plus uses an independent release sequence beginning with `v0.1.0-beta.1`. Earlier Sage
entries are retained below for provenance.

## [Unreleased]

### Added
- `lfq_settings.ppm_window`: `"centered"` places the LFQ m/z window on each file's own MS1 mass error
  instead of the theoretical m/z. For files that get the warning `lfq_ms1_error_outside_window`, which
  names the setting. The default, `"fixed"`, is as before and is not written to `results.json`.
- A warning for each file whose MS1 peaks lie mostly outside the m/z window of label-free
  quantification (`lfq_settings.ppm_tolerance`), in the log and in `run-summary.json` with code
  `lfq_ms1_error_outside_window`. It changes no result. The docs now say which rows of
  `lfq.parquet` to use for which question.
- `bruker_config.mz_scale`: `"calibrated"` reads timsTOF TDF peaks on each frame's `MzCalibration`
  model instead of the uncalibrated line. The default, `"linear"`, reads as before and is not written
  to `results.json`. A run read on the linear scale gets a warning when that scale is more than 10 ppm
  from the calibration stored in the file.
- Waters `.raw`, SCIEX `.wiff`, Agilent `.d`, Bruker BAF `.d` and Shimadzu `.lcd` input, read
  through rawbridge's msconvert adapters with msconvert's default reader settings, except that
  ion mobility scans are combined into one spectrum (`--combineIonMobilitySpectra`). Formats are
  told apart by content, not extension: a Waters `.raw` directory is no longer read as Thermo, nor
  an Agilent or BAF `.d` as timsTOF. Profile spectra are centroided as msconvert's
  `peakPicking false 1-` filter does, with a line in the run log for each such file.
  `"vendor_config": {"peak_picking": false}` reads spectra as stored and refuses a file whose
  MS2 spectra are profile data; `results.json` always records the setting. Each vendor spectrum carries the mass analyzer msconvert reports for it, so precursor
  purity QC and mass-calibration groups apply to TOF and Orbitrap vendor data as to their mzML. `run-summary.json` gains `qc.acquisition.files[].read_report` for
  each file rawbridge read (spectra read and by MS level, spectra centroided, failures by kind, dropped peaks, MSn
  without a precursor m/z, scans excluded and why); additive, the schema version is unchanged.
- `findings.json` (default on, `"findings": false` turns it off): coded checks of the finished
  run, each with the number measured, the threshold, evidence paths into the output files and,
  where the fix is a configuration change, an RFC 6902 JSON Patch against the run's recorded
  configuration. The three run warnings become `SP-ID-000`, `SP-ID-003` and `SP-CON-001` with
  unchanged meaning (`warnings` is unchanged); ten checks are new: an empty or failed file
  (`SP-IO-001`), a dead gradient stretch (`SP-IO-002`), a precursor window that clips real
  errors (`SP-MASS-001`), a systematic mass offset (`SP-MASS-002`), incomplete digestion
  (`SP-DIG-001`), an FDR resting on few decoys (`SP-ID-001`), no contaminants searched
  (`SP-DB-001`), depleted cysteine (`SP-MOD-001`), another depleted residue with the probably
  unsearched modification (`SP-MOD-002`), and a low identification rate with its likely cause
  (`SP-ID-002`). Thresholds, severity and confidence come from 33 validation searches on five
  datasets with planted problems and clean runs (`benchmarks/FINDINGS_VALIDATION-2026-12.md`):
  SP-MASS-001, SP-MASS-002, SP-MOD-001 and SP-ID-001 report `warning`, the others `info`; a file
  with no MS2 spectra is an `error`. The validation found PXD003881 incompletely alkylated (searching
  C +57.021 as a variable modification gains 9,700 PSMs). `run-summary.json` becomes
  `schema_version` 10, version 9 plus a `findings` block with counts and codes
  (`schemas/run-summary.v10.schema.json`; version 9 when findings are off); every other output is
  unchanged. `sage diagnose <output_directory>` runs the same checks on any existing local
  output directory and reproduces the run's own `findings.json`. Codes and the agent guide: `docs/findings.md`; schema:
  `schemas/findings.v1.schema.json`.
- Six more findings, all `info`: a fragment tolerance that does not fit the mass analyzer
  (`SP-MASS-005`: ion-trap MS2 searched with a ppm window, or Orbitrap, Astral or TOF MS2 with a
  wide Da window), read from a new optional `run-summary.json` block, `qc.acquisition`, with each
  file's MS2 spectra by mass analyzer; and five facts: the results table's rows are not identifications
  (`SP-ID-008`, with the PSM, peptide and protein counts at 1% FDR); what the search did not look
  for, on every search (`SP-ID-009`: common modifications not searched, the digestion, the
  proteins searched); timsTOF spectra converted to mzML without ion mobility (`SP-IO-006`);
  contaminant proteins identical to target proteins, whose peptides are all flagged
  `is_contaminant` (`SP-DB-004`); and TMT reporter intensities not corrected for isotope
  impurities (`SP-QNT-006`). Search outputs are unchanged; `run-summary.json` gains only the
  `qc.acquisition` block and the new codes in `findings`.
- Seven findings from one pass over data the run already holds, all `info`, each judged only
  with enough data and phrased as what was observed: a precursor mass error drifting over a file's
  gradient (`SP-MASS-006`); a modification whose PSMs show a shifted or second mass population,
  with near-isobaric explanations "consistent with" its offset (`SP-MOD-009`); Gly-Gly sites
  concentrated on N-terminal lysines, as over-alkylation produces (`SP-MOD-007`); co-isolated
  precursors left unsearched with `chimera` off (`SP-ID-007`); a minor species resting on
  single-peptide proteins (`SP-DB-005`); one LFQ feature credited to two peptides (`SP-QNT-004`);
  and TMT reporters read at MS2 from impure isolation windows (`SP-QNT-007`). `qc.acquisition`
  gains each file's precursor isolation purity (`isolation`, optional). Search outputs are
  unchanged.

### Changed
- Waters, SCIEX, Agilent, Bruker BAF and Shimadzu files are decoded on every thread instead of one, and
  the post-FDR pass (matched fragments, PTM localization, spectral library) uses spectra kept from the
  search, up to 1 GiB, instead of reading every file again. Results are unchanged.

### Fixed
- Ultraviolet spectra of a diode array detector (electromagnetic radiation, emission and absorption
  spectra) are left out of the search. An mzML or mzMLb file with such spectra, as msconvert writes
  them, stopped the run with "its m/z and intensity arrays differ in length". Vendor spectra of MS
  level 0 are left out too and counted under `excluded` in the file's `read_report`.
- Thermo scans stored as a profile only, without centroids (ion-trap scans, mostly zoom scans), were read
  without peaks in silence. They are centroided now. With `vendor_config.peak_picking` false they are read
  without peaks as before, the run warns once per file, and `read_report` gives their number as
  `empty_profile_only`.
- Retention-time alignment no longer depends on the iteration order of a concurrent map. Repeats of one
  search gave slightly different aligned retention times, and with them scores, q-values and a few PSMs.
- All-ion MS2 spectra (Waters MSe, Agilent All Ions, Thermo AIF) are no longer searched against the
  middle of their isolation window as if it were a precursor. Without `wide_window` they are left
  out, with one warning per file that gives their number; with `wide_window` they are searched by
  their window as before. Vendor files only: an mzML of such a run states that middle as a selected
  ion.
- Recalibrated timsTOF runs: a calibration state in the `.d` folder's `calibration.sqlite`, written
  by Bruker software after (or, for a lock mass, during) the acquisition, is applied to MS1 and MS2
  m/z and to 1/K0, frame by frame, as Bruker software and ProteoWizard do. It was ignored without a
  message; on one public run that left m/z a median of 17 ppm off. ddaPASEF, diaPASEF and the DIA
  pseudo-spectrum mode are covered. Runs without such a state read exactly as before. Precursor m/z
  and isolation windows, recorded on the old calibration, are converted to the new one. `ion_mobility_scale: "linear"` still gives the
  uncalibrated 1/K0 scale and now warns on such a run.
- Thermo `.raw` and timsTOF `.d` are read through rawbridge (the readers sage-plus-raw and
  sage-plus-tdf became), with identical search output. Thermo scans that fail to decode, which
  were skipped uncounted, are now counted in `unreadable_spectra` and reported by `SP-IO-007`; a
  timsTOF frame stored with no peaks decodes as an empty frame instead of failing.
- Reading spectra, from an audit of the readers: isolation windows are placed where the file's
  isolation target puts them, not around the selected m/z (mzML, mzMLb, Thermo; wide-window
  searches); an annotated charge of 0 (mzML, MGF `CHARGE=0+`) is an unknown charge; an SPS-MS3
  scan without a precursor m/z keeps its link to the MS2 scan; a truncated or malformed mzML, an
  unreadable mzMLb spectrum, and m/z and intensity arrays of different lengths are errors instead
  of a shorter search or a panic; mzMLb drift time and FAIMS compensation voltage are no longer
  read as 1/K0; an mzMLb spectrum without arrays no longer panics; diaPASEF `Window` splitting
  covers the windows each piece overlaps, and `Even` splitting keeps the remainder scans.
- Two input files with the same file name, which the outputs could not tell apart, are an error.
- Findings, from sweeps of 30 timsTOF and 35 Thermo searches: `SP-MASS-001` no longer fires on
  wide-window (DIA) searches or on a DIA acquisition searched as DDA, where it patched
  `precursor_tol` to as much as +-53,819 ppm (precursor errors there are distances from the
  window centre), and `SP-MASS-002` no longer judges their precursor errors; `SP-IO-002` bounds
  the gradient by identified MS2 spectra and needs a dip, so a ramp-up or the wash after elution
  is not a dead stretch (4 of 24 DDA runs); `SP-ID-002` judges a file whose MS2 spectra repeat
  their precursors (msconvert timsTOF mzML, 2.7 spectra per precursor) by its distinct identified
  precursors over its distinct precursors, names a DIA acquisition searched as DDA, lists
  `SP-MASS-005` among the causes, and reports a file with no identification as a `warning` (an
  `error` when the whole run has none, wide-window searches included);
  `SP-DIG-001` and the digestion QC (`digestion.tsv`, `qc.tsv`, `/qc/digestion`) no longer count a
  cleavage site carrying a variable modification (Gly-Gly or acetyl on lysine) as missed, so a
  diGly enrichment is not reported as under-digested. New: `SP-MASS-007`, a fragment window
  that clips real errors (`info`), and `SP-IO-007`, spectra the reader could not decode and
  left out (`warning`). `qc.acquisition` gains each file's distinct MS2 precursors
  (`ms2_precursors`), the MS2 spectra with a precursor charge (`ms2_with_charge`) and the
  spectra left out (`unreadable_spectra`, absent when none were).
- A timsTOF frame that fails to decode was logged one line each and silently dropped; the
  count is now logged once with the first reason, recorded per file and reported (`SP-IO-007`).
- A search whose database is estimated to need more memory than the run has (`max_memory_gb`,
  else the container limit or physical memory) now warns before the index is built, naming
  `database.prefilter`; it started with no message and was killed for memory. Runs that fit are
  unchanged.
- Selected ion monitoring (SIM) and zoom MS1 scans are no longer treated as full MS1 scans. They
  were added to label-free quantification like any MS1 scan, so a precursor a SIM or zoom scan
  covered gained a second sample: on an Orbitrap run with SIM-like +-5 m/z scans inserted around
  20 identified precursors, their LFQ intensity rose a median 1.89-fold and other precursors in
  the same windows moved 0.26- to 3.4-fold. MS1 quality control counted them as full scans too.
  They are now recognized when a file is read (mzML or mzMLb `SIM spectrum`/`zoom scan` terms or
  Thermo filter `SIM`/`Z`; Thermo .raw filter; otherwise a scan window under 0.25 of the file's
  widest full-scan MS1 window), left out of LFQ, MS1 QC (`ms1_spectra`, `ms1_tic`,
  `qc.gradient.tsv`, the polymer scan) and DIA, logged, and counted in `run-summary.json`
  (`excluded_ms1_scans`, absent when there are none) and findings (`SP-IO-005`). Files without
  such scans give the same results as before. Narrow scans are left out only when the file also
  has full MS1 scans: a file whose MS1 is all SIM (WiSIM-DIA tiles its range with SIM scans) or all
  zoom keeps them as its MS1 and logs that it did. BoxCar runs lose their box scans (`SIM msx ms
  [a-b, c-d, ...]`) and are quantified from their interleaved full scans. Thermo .raw SIM scans
  failed to decode and were skipped until now; this keeps them out once the reader decodes them.

## [v0.1.0-beta.23] - 2026-12-16

### Added
- `database.variant_fasta` (default unset): a FASTA of variant proteins, for example sample
  proteins carrying single amino acid variants, searched alongside `fasta` as ordinary targets
  with their own decoys. A peptide is a variant peptide only when every protein it belongs to is a
  variant protein; a sequence any other protein explains is a reference peptide, and one that a
  `database.fasta` protein explains is reported on its reference proteins only, so a variant copy
  of a protein does not make its peptides shared and protein inference keeps its evidence. Variant PSMs get
  a separate, class-specific target-decoy q-value at the PSM and peptide level, estimated from the
  variant-class PSMs and their decoys alone, in two new columns `variant_spectrum_q` and
  `variant_peptide_q`, beside `is_variant`; the global q-values are unchanged in meaning. Variant
  PSMs are kept out of protein inference (picked protein and protein-group FDR and grouping) and
  reported with `protein_q` and `protein_group_q` 1. `run-summary.json` gets a `variants` block
  with the class targets and decoys and the targets passing 1% by each q-value. The results file
  is schema version 11 (12 with precursor labels), v9 or v10 plus the three columns, with
  `in_source_rescued` null when the rescue pass is off; rows of the in-source rescue pass are not
  classed. `run-summary.json` also gives each level's `q_floor` and `lowest_q`, so a class that
  cannot reach 1% says so, and `unpaired_peptides`. Entries must be whole protein sequences.
  Refused before any spectrum is read: `generate_decoys: false`, a missing or empty
  `database.fasta`, `database.peptides`, a variant protein whose accession is already in another
  FASTA of the search, and a variant FASTA with no target protein. On a control with 1,000 true
  variants among 19,392 false ones, 1% by both the global and the variant q-value measured 0.9%
  false variant PSMs (1.6% by the variant q-value alone); with 50 true variants the global q-value
  alone measured 17.9% and the variant q-value passed none. With the option unset, which is the
  default, every output is unchanged.

### Changed
- The prefilter tests each copy of a shared digest (a sequence, or generated decoy sequence,
  that occurs more than once in the database) against the spectrum index as it streams, and
  groups and filters only the shared sequences some copy could match, per spectrum batch. Peak
  memory of the human + 100x gut catalog search falls from 22.2 GiB to 6.85 GiB at 16 threads,
  with every output identical and no slower (exclusive median 4:31.5 before, 4:24.6 after), in
  `benchmarks/LARGE_DB_MEMORY-2026-11.md`. A `motif:` modification rule keeps the previous
  whole-group path, logged. The log counts "peptides checked" and "shared sequences handled
  together" now leave out shared sequences no copy could match.

### Fixed
- An asymmetric `fragment_tol` was applied with opposite signs (upstream Sage issue #256).
  Candidate selection and the prefilter apply it to the experimental mass, as documented and as
  for `precursor_tol`: a theoretical fragment matches in `experimental + [lo, hi]`. Scoring
  (hyperscore, chimera, matched peaks, in-source rescue), PTM localization and immonium ions
  applied it around the theoretical mass, as did diagnostic ions with their own `tolerance`, so a fragment had to pass both windows and, for
  example, `[-5, 15]` ppm acted as `[-5, 5]`. All now use the documented window. Searches with a
  symmetric `fragment_tol` (every preset) are unchanged.
- mzML and mzMLb readers keep the inverse ion mobility array (`MS:1003006`, V*s/cm^2) of MS1
  spectra, as msconvert writes for timsTOF runs converted with `--combineIonMobilitySpectra`.
  It was dropped, so LFQ of such a file traced MS1 features without ion mobility, unlike the same
  run read from its `.d` folder. A mobility array of the wrong length or without V*s/cm^2 units
  is an error. MS2 mobility arrays are still not read, and files without the array are unchanged.
  Ported from upstream Sage 3b403bb (lazear/sage#247, by tentrillion). Two additions the port
  alone needs, or LFQ of such a file quantifies nothing: in mzML, the only precursor of a spectrum
  without `MS:1002815` takes the middle of msconvert's `ion mobility lower/upper limit`
  userParams (V*s/cm^2) as its mobility when that range is at most 0.1 V*s/cm^2 wide (one PASEF
  isolation, as `--ddaProcessing` writes); and LFQ traces a precursor of unknown mobility by mass
  alone instead of at mobility 0. mzMLb has no such fallback: its precursors of unknown mobility
  are traced by mass alone.
- `results.json` writes unnamed `static_mods` and `variable_mods` in site order. They are hash
  maps, so their keys came out in a different order from run to run, and two runs of the same
  configuration differed in `results.json` (for example `"^"` before `"M"` in one and after it in
  the other) though every key and value was the same. Keys and values are unchanged.
- `README.md` and `FEATURES.md` gave 19 GiB for the human + 100x gut catalog search, a Beta 11
  run on a pre-release binary; the current code measures 22.2 GiB at 8 threads (21.6 GiB at 16),
  in `benchmarks/LARGE_DB_MEMORY-2026-11.md`.

## [v0.1.0-beta.22] - 2026-11-17

### Added
- `in_source.rescue` (default false): a second pass that searches each file's unidentified MS2
  spectra for the in-source products of its confident peptides, N- and C-terminal truncations
  down to the enzyme's minimum length and water and ammonia losses, each only where its parent
  elutes. Rescued PSMs get their own target-decoy q-values, never enter the main FDR, protein
  inference or quantification, and are added to `results.sage.parquet` with their parent and a
  new `in_source_rescued` column, written only when the option is on (schema version 9, or 10
  with precursor labels). The pass is all or nothing: if it fails on any file, the main results are
  written in full, exactly as without the pass, the failure is recorded in `run-summary.json`,
  and Sage exits with an error naming the file. A configuration with a precursor window of
  16 Da or more (open searches), where the rescue q-value would be optimistic, or with
  `wide_window`, `dia` or `override_precursor_charge`, is refused; spectra without a recorded
  precursor charge are skipped by the pass and counted. With the option off, which is the default,
  every output is unchanged.
- `run-summary.json` says how many localizations the site reports leave out, and why:
  `ptm_localization.decoy_arrangement_wins` counts those where an impossible-site decoy
  arrangement won the competition -- which holds whatever `localization_q_value` is set to --
  and `ptm_localization.below_localization_q_value` those above that cutoff. Both are optional
  additions to `schema_version` 9, which allows them without a version bump, and one log line
  reports them. Nothing passes or fails differently: `results.sage.parquet` and all three site
  reports are byte-identical to the previous commit's on a phospho search. On two synthetic
  known-site libraries the first count is 16.6% and 22.6% of localized phospho PSMs, a set that
  is mislocalized two to two and a half times as often as the reported one, and until now it was
  visible nowhere.

### Changed
- `DOCS.md` states what `localization_q_value` is worth, measured rather than asserted. It is a
  rank, not a calibrated rate: on PRIDE PXD000138 and PXD007058, with the synthesis answer key
  as truth, the default `min_separating_margin: 1` claims 0.48% and 0.86% where the true false
  localization rate is 1.37% and 1.35%, and because almost every impossible-site decoy win is an
  exact tie the q-values a run produces are either at or below about 0.005 or exactly 1.0 -- so
  1% and 5% select the same sites. `min_separating_margin: 2` is documented as the setting for
  near-zero wrong sites (3 of 6,332 and 2 of 467) at 47% and 38% coverage. The scoring rule, the
  accessions and the per-margin table are published with the numbers, and the Beta 14 figures
  are marked as the three-file subset they were measured on. No behaviour changes.
- mzML and mzMLb searches skip MS1 decoding under the rule the Thermo `.raw` reader already
  follows: with `polymer_check` off, no `quant.lfq` and no DIA, MS1 arrays are not decoded and
  each MS1 spectrum is kept with its metadata only, so quality control still has the file's
  retention-time span and `ms1_read` is 0. On a 1.2 GB PXD028735 mzML at 8 threads that took the
  file read from 4.07 to 3.48 seconds, the whole run from 26.3 to 24.8 seconds and peak memory
  from 4.37 to 4.02 GiB (release build, exclusive reservation, median of three runs each). No
  configuration key is added, PSMs are unchanged, and with the default `polymer_check: true`
  every output is byte-identical.
- `FEATURES.md`, `README.md` and `DOCS.md` no longer say timsTOF m/z uses the instrument's
  calibration model. TDF m/z has used timsrust's linear scale since the reader moved to
  `sage-plus-tdf`; only 1/K0 (TDF) and TSF m/z use the stored models. `DOCS.md` also says that
  `ion_mobility_scale: "linear"` is the scale of Beta 6 (timsrust 0.6.5, linear in √(1/K0)),
  not that of upstream Sage on timsrust 0.6.6 and later. No behaviour changes.
- `FEATURES.md` and `DOCS.md` no longer describe PEFF support. No PEFF file is read (the
  `peff` module has no caller), and `database.max_peff_variable_mods` is not a configuration key:
  a configuration that sets it is refused as an unknown field. No behaviour changes.

### Fixed
- timsTOF ddaPASEF precursors whose `MonoisotopicMz` and `Charge` Bruker left NULL can now be
  identified. About 1.3% of the precursors of a timsTOF Ultra 2 run have no monoisotopic m/z,
  and the reader searched them at m/z 0, so none could match. They are now searched at the
  quadrupole isolation centre with the charge unknown, so the configured charge range is tried,
  as upstream Sage does since its timsrust 0.6.7 update. **Results change for timsTOF DDA
  input**: on two PXD070049 timsTOF Ultra 2 ddaPASEF runs, PSMs at 1% FDR rise from 37,149 to
  37,772 and from 38,367 to 39,017 (+1.7%), peptides from 25,386 to 25,417 and from 26,263 to
  26,308, and protein groups move from 4,736 to 4,746 and from 4,759 to 4,755. A spectrum that
  had a recorded monoisotopic m/z is searched exactly as before: every PSM row of the earlier
  build is still there with the same peptide, score and match evidence, and only the
  discriminant and the q-values move, because the new PSMs join the same rescoring and FDR.
  diaPASEF, TSF and miniTDF input is unchanged.

## [v0.1.0-beta.21] - 2026-11-14

v0.1.0-beta.20 was tagged and its release run published nothing, because the container build
failed on the context described below; that tag is left unpublished. This release carries
everything listed under v0.1.0-beta.20 as well as the fixes here.

### Fixed
- The release workflow builds its container again. The `docker` job does not build from the
  repository: it stages a minimal context in `.release/docker` and builds from that, and the
  staging step copied the Dockerfile, `THIRD_PARTY_NOTICES.md` and `licenses` but not `assets`.
  Since `4d2ceb9` the Dockerfile has `COPY assets/contaminants/`, so the AMD64 build failed with
  `"/assets/contaminants": not found` and the v0.1.0-beta.20 run published nothing. The staging
  step now copies `assets` as well (208 KB, the contaminant FASTA and its provenance).
- `scripts/check-release-container.sh` keeps that class of break out of a release. It replays the
  staging commands read out of the release workflow itself, so the two cannot drift, and fails if
  any `COPY` source in the Dockerfile is missing from the staged context; the Rust workflow runs
  it beside `check-release-version.sh`, which costs about a second and needs no Docker. With
  `--build PATH` it also assembles the context around a statically linked binary, builds the
  image and checks that `sage --version` and the bundled contaminant FASTA work inside it.

## [v0.1.0-beta.20] - 2026-11-14

### Added
- A contaminant FASTA ships with Sage Plus: `assets/contaminants/universal-contaminants.fasta`,
  381 entries of laboratory background, in the release archives under `assets/contaminants/` and
  in the container at `/app/assets/contaminants/`. It is opt-in and off by default, searched only
  when `database.contaminant_fasta` names it, with no keyword and no tagged accession, so a
  configuration that does not name it searches what it searched before. Which proteins to
  include comes from the universal contaminant library of Frankenfield et al. (J. Proteome Res.
  2022, 21(9), 2104-2113), built from 3,667 experiments. The sequences are not copied from it:
  that library states no license, so only its accession list was used and every sequence was
  downloaded again from UniProtKB release 2026_04, which publishes under CC BY 4.0. 367 of the
  379 UniProt sequences are identical to the 2022 library and 12 have been revised by UniProt
  since; the other two entries are the FLAG and HA epitope tags, which have no UniProt record.
  `assets/contaminants/README.md` records the source, release, download date, license, citation,
  checksum and rebuild procedure, and `THIRD_PARTY_NOTICES.md` carries the attribution.
- `qc.chromatography.tsv` reports, per searched file and for the run, the charge-state shares of
  the confident precursors (1+, 2+, 3+, 4+ and above, plus the share whose charge the file did
  not state, so the five sum to 100), a chromatographic peak width, and what quantification did
  in that file. The width carries the name of the quantity it is, because two different ones are
  available and they are not interchangeable: with `quant.lfq` on it is `lfq_median_fwhm`, the
  median full width at half maximum of that file's integrated peaks; without quantification, or
  for a file whose peaks never fell to half height, it is `repeat_psm_spread`, the median of half
  the distance between every pair of PSMs of one peptide, which is the quantity the in-source
  check already derives its co-elution tolerance from and is now computed for both by the same
  code, or `repeat_psm_spread_fallback` for a file with too few repeats to measure. With
  quantification on, `quantified_precursors` counts the precursors with an integrated intensity
  in the file and `transferred_precursors` those among them with no direct MS2 evidence there,
  which is what match-between-runs transferred. The same rows appear in `run-summary.json` under
  `qc.chromatography`. Everything comes from data the run already holds, in one pass over the
  retained PSMs and one over the quantification map. Schema in
  `schemas/qc_chromatography.v1.tsv.schema.json`; details in
  [DOCS.md](DOCS.md#charge-and-chromatography-qcchromatographytsv).
- Occupancy of every searched variable modification, per file, in a new `qc.modifications.tsv`
  (schema `qc.modifications.v1.tsv.schema.json`) and in `run-summary.json` under
  `qc.modifications`. One row per input file and searched definition, then the same rows for the
  whole run: the sites the definition's own site rules select in the confident target
  peptidoforms of that file, how many of them carry it, and the share. Counted over distinct
  peptidoforms, not PSMs, so an abundant peptide does not weigh more than a scarce one, and
  eligible sites come from the resolver the search and the PTM localizer already use, so a site
  is eligible exactly when the search could have modified it (protein context for a `motif:`
  rule, PTM-library support for a `site_mode: library` definition). Mass-offset definitions are
  reported like indexed ones and named by their `search_mode`. The table is written only when the
  search has at least one variable modification; no existing output changes, and the numbers are
  a site-level share of what was identified, not stoichiometry.
- `database.entrapment_fasta` searches a proteome that cannot be in the sample alongside
  `database.fasta`, which is how a reported q-value is tested: every discovery of an entrapment
  protein is false by construction, so the discoveries of each class estimate the false discovery
  proportion the search achieved. The entrapment proteins are ordinary targets with their own
  decoys, so target-decoy competition stays fair. A PSM is an entrapment discovery only when
  every protein of its peptide is an entrapment protein; a peptide a sample protein also explains
  is an original target, as in the method's own foreign-proteome databases, and the summary counts
  those as `shared_peptides`. New `is_entrapment` column in `results.sage.parquet`, null when no
  entrapment FASTA was searched and on decoy rows, and an `entrapment` block in
  `run-summary.json` with the protein and peptide counts of each class, the method's name, and
  for PSMs, peptides and proteins the discoveries of each class with that level's database ratio
  and estimated false discovery proportion. The estimate is the combined one of Wen et al. 2025
  (Nature Methods, doi 10.1038/s41592-025-02719-x), their equation 1,
  `N_E * (1 + 1/r) / (N_T + N_E)`, an upper bound; their paired estimate needs paired sequences a
  foreign proteome does not give, and the two methods the paper shows cannot support a claim of
  FDR control — the lower bound and the sample estimate — are not reported. The results schema
  stays at version 7 (8 with precursor labels), with the new column null.
- `qc.composition.tsv` reports the amino acid composition of what was identified against the
  composition the search database predicts for the same proteins, one row per file and residue,
  then a `total` row set for the run. The observed profile counts the residues of each file's
  distinct confident target peptide sequences (rank 1, spectrum and peptide q-value at most
  0.01, one count per sequence, modifications ignored); the expected profile counts the residues
  of the distinct in-silico peptides in the database that belong to the proteins identified in
  that file, so the expectation carries the same enzyme, length limits and protein composition
  as the observations and no species reference table is involved. Both count interior residues
  only: a terminus the enzyme produced is dictated by the enzyme, so with trypsin counting it
  would mostly report K and R, while a ragged terminus keeps its residue and a non-specific
  digest keeps every residue. Each row gives the observed and expected counts and fractions and
  their `log2_ratio`, which is empty when one side has none of the residue. `run-summary.json`
  gains a `qc.composition` block with the peptide and residue counts, the residue whose share
  moved most and by how much, and the Jensen-Shannon distance between the whole profiles. The
  point is to name the residue that goes missing: cysteine low means the alkylation or its
  static modification is wrong, methionine low means oxidation was not searched, lysine low
  means the lysines are blocked, every residue shifted means the FASTA is wrong or a second
  species is present. No p-value and no threshold: a profile holds hundreds of thousands of
  residues, so every test is significant and significance would say nothing about size. The
  comparison re-reads nothing, costing one pass over the retained PSMs and one over the
  database peptides. The two profiles are matched on missed cleavages, because the database
  holds every missed cleavage the digest allows while the identified peptides are mostly fully
  cleaved, and each missed cleavage keeps a cleavage residue inside the peptide: compared
  directly, the enzyme's own residues (K and R for trypsin) read near a log2 ratio of -3 in
  every run and are always the largest shift, which is the digest and not the sample. The
  expected profile is therefore the database profile of each missed-cleavage class, weighted by
  the share of the file's observed residues in that class; no enzyme or residue is named to do
  it, and `matched_observed_residues` reports how much of the observed profile carried a
  weight. Schema in `schemas/qc_composition.v1.tsv.schema.json`; details in
  [DOCS.md](DOCS.md#amino-acid-composition-qccompositiontsv).
- Every search writes `qc.tsv`, one row per input file and one column per metric: spectra read,
  retention-time span, summed MS1 total ion current, PSMs, peptides, proteins, the share of
  acquired MS2 spectra that were identified, this file's `digestion.tsv` headline numbers, its
  largest polymer share, the residue whose composition moved furthest from the database's
  expectation with that shift and the Jensen-Shannon distance from `qc.composition.tsv`, the
  charge-state shares, labelled peak width and match-between-runs share from
  `qc.chromatography.tsv`, the most occupied modification from `qc.modifications.tsv`, the
  contaminant percent and the in-source flagged count where those features are on, and a summary
  of its gradient bins: how many bins acquired MS2 spectra and identified none, how many acquired
  no MS2 spectrum at all, and the lowest and highest identification rate among the bins that
  count. Those three bin columns consider only the bins that acquired at least 1% of the file's
  MS2 spectra, because a rate over a handful of scans is noise: on one PXD028735 file the last bin
  acquired 2 MS2 spectra and identified both, which would otherwise report the file's best region
  as 100%. `no_ms2_gradient_bins` stays literal and `qc.gradient.tsv` keeps every bin with its own
  counts. Every share in the table is a percent named `*_pct`, including `contaminant_psm_pct`,
  which `run-summary.json` now also reports as a percent under `contaminants` instead of the
  fraction `contaminant_psm_share`. Every one of those is the number its own output reports, read
  from the stats that pass already computed, and a column whose pass measured nothing is empty,
  not zero. It repeats the per-file headline number of every other QC output so one table shows a
  whole run, and it has no `total` row because a retention-time span and an identification rate do
  not pool across files.
- Every search also writes `qc.gradient.tsv`: each file split into ten equal-width
  retention-time bins over its own span, with MS2 spectra acquired, MS2 spectra identified and
  summed MS1 total ion current per bin, which is where a spray dropout or a dead region of the
  gradient becomes visible. Both tables have published Table Schemas
  (`schemas/qc.v1.tsv.schema.json`, `schemas/qc_gradient.v1.tsv.schema.json`) checked against a
  real run by `crates/sage-cli/tests/integration.rs`. The numbers come from data the search
  already holds: one pass over each file's spectra where the polymer scan already runs, and one
  pass over the PSMs after FDR. Nothing existing changes beyond that one renamed summary key;
  `run-summary.json` otherwise gains only the two new paths in `output_paths`.

- `database.contaminant_fasta` searches a second FASTA of contaminant proteins alongside
  `database.fasta`. Its proteins are ordinary targets: same enzyme, same modifications, same
  decoy rule, so FDR and target-decoy competition are unchanged. What it adds is a class per
  protein, carried through digestion to every peptide, and two places it is reported: the new
  `is_contaminant` column of `results.sage.parquet`, null on every row when no contaminant
  FASTA was searched and on every decoy row, and a `contaminants` block in `run-summary.json` with the file, its
  protein count, the database peptides belonging to a contaminant, and the contaminant share of
  the confident PSMs for the run and per acquisition file. A PSM is a contaminant when any
  protein of its peptide is one, so a peptide shared with a sample protein counts; a decoy is a
  decoy whatever file its protein came from. The contaminant FASTA's path and SHA-256 are
  recorded in the provenance under `database_inputs`. No accession is tagged, nothing is
  removed or rescored, and a configuration without the key produces what it produced before:
  `results.sage.parquet` keeps schema version 7 (8 with precursor labels), with the new column
  null. DOCS has a one-line recipe for splitting a combined FASTA, such as MaxQuant `CON__`
  entries, into the two files.
- `in_source` flags the PSMs that are in-source fragmentation or in-source neutral loss products
  of a longer peptide, in two new nullable columns of `results.sage.parquet` and `lfq.parquet`,
  `in_source_parent_peptide` and `in_source_type`. A confident target PSM is flagged when, in the
  same file, its peptide occupies a span of a longer confident peptide of the same protein (or
  that peptide's own span with a lower mass), the modifications on the shared residues are equal
  except at one site, its mass is the mass a product of that span would have, and it co-elutes
  with the parent in that file. The flag names the longest such parent, so a product of a product
  points at the intact peptide. The decision is per PSM, not per peptide, so a peptide can be an
  experimental peptide at one retention time and a product at another in the same file.

  The mass follows the ion type: a C-terminal (y-type) product carries the ordinary peptide mass
  of its own sequence, while an N-terminal (b-type) or internal product is 18.010565 Da lighter,
  so a peptide at the ordinary mass of an N-terminal or internal span is not a product of that
  parent and is not flagged. `in_source_type` records which case it is: `fragment:suffix`,
  `fragment:prefix`, `fragment:internal`, `loss:<mass>`, or a fragment and a loss together, as in
  `fragment:suffix+loss:17.0265`. Candidate losses are water, ammonia, the losses configured under
  `database.fragment_losses`, and the losses the parent's own modifications declare at the
  differing site; a modification's full mass counts only where it was declared as one of that
  modification's neutral losses, and a labelling modification contributes nothing, so the light
  channel of a labelling pair is never a product of its heavy partner. Modifications are compared
  residue by residue, so a modification moved to another residue is a difference and not an equal
  total.

  Co-elution is decided on the peaks wherever quantification found them. An apex is a property of
  a peak, while a PSM's retention time is only where MS2 fired inside it, so where both the
  product and the parent were quantified in the file and the PSM fired between the bounds of the
  product's own peak, their apexes decide, within `in_source.apex_fwhm_fraction` (default 0.25)
  of the narrower peak's full width at half maximum. On a semi-enzymatic search of one PXD028735
  file, 2,513 of 4,168 candidate pairs were judged that way and give 153 co-eluting with 6.2
  expected by chance (4.0%), where the same pairs judged on PSM retention times give 170 with
  22.6 expected (13.3%) and no retention-time window reaches 5%.

  Without both peaks, or for a PSM outside its peak, the product's PSM retention time is compared
  with the parent's median retention time, against a tolerance derived per file from the spread of
  its own repeated peptides: the median of how far each of two PSMs of one peptide sits from the
  centre of the pair, which needs no MS1 data and no quantification. `in_source.rt_tolerance`
  replaces that derivation. On the same file it is 0.255 min, and a search of it without
  quantification flags 241 PSMs from 265 co-eluting pairs with 36.6 expected by chance (13.8%),
  where the quantified search flags 217: 136 on apexes and 81 on retention times. A quantified
  LFQ row is judged on the peak quantification gave that row — that precursor, that charge where
  charge states are not combined — against the parent's peaks in the same file, so a row
  transferred between runs is judged too; a row with no peak in the file, and every decoy row,
  are never annotated.

  The annotation runs after FDR and changes nothing else: no score, q-value, intensity or row
  moves, and quantification is untouched. It is on by default for a semi-enzymatic or
  non-specific digest, whose search space contains those products, and off otherwise; `true` and
  `false` override that. An existing configuration keeps every value it produced before and gains
  the two columns, which are null when the annotation is off, as every optional column before
  them: `results.sage.parquet` moves to schema version 7 (8 with precursor labels) and
  `lfq.parquet` to 9 (10 with labels), and the `in_source` keys of `results.json` and
  `run-summary.json` are omitted when it is off.

  `run-summary.json` gains an `in_source` block with the built-in check: candidate pairs,
  co-eluting pairs, PSMs flagged, and the pairs expected by chance, for each way co-elution was
  decided (`apex` in peak widths, `rt` in retention-time units), for each placement of a product
  in its parent, and per file with that file's difference histogram on a fixed grid of 0.05-unit
  bins centred on multiples of 0.05, and its median peak width. No record pools the two modes: a
  difference in peak widths is not a difference in minutes. In-source products pile up at a
  difference of zero while unrelated pairs spread out, so the density of pairs 1 to 5 units from
  zero says how much of a flagged set could be coincidence.
- A searched file whose MS2 scans record no precursor now says so, as one warning per file in
  file order: how many MS2 scans were not searched because no precursor was recorded for them.
  Such a scan is dropped by the searchability filter, and nothing said so, so a converted file
  that lost its precursor information was searched, reported nothing and gave no reason for it.
  A file whose MS2 scans all carry a precursor says nothing, and a scan dropped for carrying too
  few peaks is a different reason and is not counted here. No output column changes.

### Changed
- A Thermo `.raw` search decodes an MS1 scan only when something reads MS1 peaks. Every scan's
  peak block was read, parsed and centroided whether the run used it or not, and on a DDA file
  the MS1 scans are most of the file; the MS level now comes from the scan index and the scan
  event before any peaks are read, which is the rule the Bruker reader already followed. Two
  things read MS1 peaks: `quant.lfq`, and the polymer contamination check, which is the subject
  of the new `polymer_check` setting below. With either of them on, which is the default, a
  `.raw` search decodes exactly the scans it decoded before and every output is unchanged.
- `polymer_check` (default true) turns the polymer contamination scan off. It is the only
  quality control that reads MS1 peaks, so `"polymer_check": false` in a search that does not
  quantify is what lets a Thermo `.raw` read skip MS1 decoding: on a 3.2 GB PXD028735 `.raw`
  (124,726 scans, 33,002 of them MS1) at 8 threads, release build, one run at a time on an idle
  machine, the file read falls from 0.94 to 0.53 seconds with the file in the page cache and
  peak memory from 2.69 to 2.29 GiB, while the same configuration with the check on reads and
  reports exactly what the previous commit did. `results.sage.parquet` is byte-identical either way, and
  the reader keeps each undecoded scan's metadata, so the file's retention-time span and its ten
  gradient bins are the ones it reports with MS1 decoded; what `qc.tsv` loses is the MS1
  measurements themselves (`ms1_spectra`, `ms1_read`, `ms1_tic`, `top_polymer`,
  `top_polymer_tic_pct`), as it already does for a Bruker file searched without `quant.lfq`.
  A scan whose metadata cannot be read is still decoded.

- The database build produces the same peptide list and the same fragment index in less time.
  Both fragment generation passes looked a mass prefix up in a hash map once per generated
  fragment, hundreds of millions of times in a modified search, and hashing a `u32` key cost
  more than generating the mass did; the counts, the write positions and their limits now live
  in a flat array indexed by the prefix, with a map kept for a prefix outside the band that real
  fragment masses occupy. A peptide whose placements carry no neutral loss, with no generic
  fragment losses configured, reads its retained fragment masses straight from the ion series
  instead of building an ion group and a loss variant per fragment. The digest's grouping sort
  and its target-sequence set are built in parallel rather than on one thread. On one PXD028735
  file against a human FASTA, release build, 8 threads, the reported build time falls from 3.97
  to 2.19 seconds with no variable modification and from 15.07 to 9.36 seconds with `M`
  +15.9949 and `S/T/Y` +79.966331, against 2.12 and 8.17 seconds for upstream v0.15.0-beta.2 on
  the same configurations. Nothing about the search changes: on both configurations every column
  of `results.sage.parquet` is identical, row for row, to the output of a binary built from the
  previous commit, and the file is byte-identical once both binaries stamp the same commit into
  its provenance. The build's stages are now logged at debug level, as
  `database build: <stage> <elapsed>`.

### Fixed
- c, x, z and z-dot fragment masses were off by one electron mass (0.549 mDa). The ammonia
  constant in `IonSeries::new` was `N + 2H + proton` (17.026001) instead of neutral
  `N + 3H` (17.026549), so every c ion was 0.549 mDa too light and every x, z and z-dot ion
  0.549 mDa too heavy: 4.8 ppm at c1 and 4.2 ppm at z-dot 1, falling to about 0.8 ppm at
  m/z 670. With a 20 ppm fragment tolerance that moved which matches a c/z search found; a
  b/y search never used the constant and is unchanged. Upstream fixed the same constant in
  `cb9934f`, which is an ancestor of this tree, but the merge kept the Sage Plus
  `ion_series.rs`. A radical z ion is now `y - NH2` with `NH2 = N + 2H`, the way upstream
  writes it, and the whole a/b/c/x/y/z/z-dot series of PEPTIDE is pinned in
  `crates/sage/tests/unit/ion_series.rs` against m/z computed by hand from the element
  masses, to 0.2 mDa.
- `z_radical`, upstream's name for the z-dot ion (`cb9934f`), is accepted in `ion_kinds`
  beside `z_dot`, `zdot` and `z.`. Sage Plus still writes `z_dot` everywhere, so a
  configuration using either name produces the same output and the same provenance.
- A modification key that is not a site specificity is reported instead of panicking.
  `validate_mods`, `validate_var_mods` and `Database::make_parameters` now return
  `Result`, carrying `invalid modification key \`<key>\`` — the message
  `validate_modification_keys` already gave — so the key as written reaches the error a
  user sees wherever the configuration is assembled, including by a caller that builds the
  settings in Rust rather than from JSON. A configuration whose keys are all valid produces
  exactly what it did before.
- A peptide sharing a picked-peptide competition key with another peptide is reported with the
  q-value their competition earned instead of 1.0. `picked_peptide` records one peptide index
  per competition, and the map that carried that competition's q-value to the other peptides of
  the same key was built only for peptides carrying a label channel; a clash on any unlabelled
  path, of which two library peptidoforms recorded under one group identity is the reachable
  one, reported a peptide as though it had failed. Where no key is shared nothing changes: on a
  plain and on a SILAC configuration `results.sage.parquet` is byte-identical to the output of a
  binary built from the previous commit.

## [v0.1.0-beta.19] - 2026-11-12

### Added
- `sage_core::spectral_library::write_mzspeclib` writes an mzSpecLib 1.0 library entry by entry
  to any `io::Write` and reports a sink's error, instead of building the whole library text in
  memory. `serialize_mzspeclib` keeps its signature and its bytes, and now calls the streaming
  writer into a `Vec<u8>`; a test pins the two outputs byte for byte, including the header-only
  case. No behaviour changes: the CLI still serializes and writes as before.

### Changed
- Required `sage-plus-raw` 0.2.0 (was 0.1.2) in `sage-cloudpath`. Opening a Thermo `.raw` file
  no longer keeps every scan's trailer and instrument-log record, only the compact trailer
  table that decoding reads: 0.2.0 makes that the default for `SpectrumReader::open_path`, and
  one open of a 136k-scan Orbitrap file goes from 10,027,700 allocations and 756 MiB resident
  to 543,991 and 79 MiB. Over the five PXD028735 files at 20 threads, peak resident memory of
  the whole search falls from 11.710 GiB to 7.750 GiB, sampled ten times a second (the
  program's own figure, 11.708 to 7.801 GiB, agrees), and over one 3.5 GB file from 2.939 to
  2.246 GiB. Search time is unchanged within the run-to-run spread: 61 s for the reference
  against 63 s pinned, both binaries measured alone on the machine in one job whose busy cores
  averaged 2,536 MHz against their usual 2,826. Output is unchanged: all 405,032 PSM rows of
  the five-file run hash the same, as do the single-file `.raw`, mzML and `.d` runs. No source
  line changed, because 0.2.0's two breaking changes are in the per-scan record accessors that
  Sage Plus never calls (`OpenOptions::default` is now `spectra_only`, and `scan_parameters`,
  `scan_params`, `inst_log_record` and `status_log_entry` return `Result` instead of `Option`).
- Required `sage-plus-tdf` 0.2.4 (was 0.2.3) in `sage-cloudpath` and `sage-dia`, which adds
  `DecodeBuffers` and the `*_into_buffers` readers, keeping the buffer the Zstandard decoder
  writes into as well as the output vectors; the crate reads every frame of a 2.0 GB
  acquisition in 9.03 s against 9.39 s. Sage Plus calls none of the new methods, so it takes
  the existing ones unchanged, and a `.d` search returns identical rows.
- Reading a Thermo RAW file is faster and holds less memory, with identical output. The file is
  opened once instead of twice, each scan is decoded into an m/z buffer and a record-block buffer
  kept for the whole file instead of three allocations per scan, and each scan becomes its Sage
  spectrum as it is read, so the f64 m/z array of every scan in the file is no longer alive at
  once. On a 3.5 GB Q Exactive file the read stage falls from 1,392 ms to 1,161 ms and peak
  memory from 2.44 GiB to 2.10 GiB, with a byte-identical `results.sage.parquet`.

## [v0.1.0-beta.18] - 2026-11-11

### Security
- Updated `rustix` 1.1.4 to 1.1.6 in the lockfile for RUSTSEC-2026-0486, an unsoundness in its
  xattr functions, which mark unwritten bytes of a zero-length buffer as initialized. Sage Plus
  calls none of them; `rustix` is reached through `tempfile` and `is-terminal`, and the advisory
  was published after Beta 18's dependencies were last audited, so the release workflow's
  `cargo audit --deny unsound` is what found it. Lockfile only, no manifest change. Cargo also
  moved the crates whose `windows-sys` requirement spans several minor versions from 0.61.2 onto
  the 0.60.2 and 0.52.0 entries already in the lockfile, because `rustix` 1.1.6 itself requires
  0.52: Windows-only edges, no crate version added or removed.
- Updated nine transitive dependencies flagged by `cargo audit`, lockfile only, no manifest
  change: rustls 0.23.45 → 0.23.46 (RUSTSEC-2026-0346/0347/0348/0349), rustls-webpki
  0.103.15 → 0.103.16 (RUSTSEC-2026-0382), webpki-root-certs 1.0.9 → 1.0.11
  (RUSTSEC-2026-0383), quinn-proto 0.11.15 → 0.11.19 (RUSTSEC-2026-0338 through 0342), zstd
  0.14.2 → 0.14.3 (RUSTSEC-2026-0391), zstd-safe 8.1.0 → 8.2.0 (RUSTSEC-2026-0398/0403 plus
  the ten unsound advisories RUSTSEC-2026-0395 through 0406), zstd-sys 2.1.1 → 2.1.2
  (RUSTSEC-2026-0410), libz-sys 1.1.29 → 1.1.33 (RUSTSEC-2026-0418) and tokio 1.53.2 → 1.54.1
  (RUSTSEC-2026-0386). None is a direct dependency of a Sage Plus crate; all are reached
  through reqwest/object_store, parquet or mzdata.
- Required `sage-plus-tdf` 0.2.2 (was 0.2.1) in `sage-cloudpath` and `sage-dia`. 0.2.1 pinned
  `ruzstd` exactly at 0.9.0, which made RUSTSEC-2026-0344 unreachable from this repository;
  0.2.2 relaxes the pin and the lockfile now takes ruzstd 0.9.1, clearing that advisory.
- Required `rusqlite` 0.41 (was 0.35) in `sage-cloudpath`, which takes libsqlite3-sys from
  0.33.0 to 0.39.1 and clears RUSTSEC-2026-0459 (the C SQLite CVE-2026-119375; the advisory is
  first patched in libsqlite3-sys 0.39.0, and rusqlite 0.41 is the first release that accepts
  it). `rusqlite` reads the Bruker TDF/TSF SQLite databases in `denoise.rs`; the read-only
  connection, prepared statements and row accessors Sage Plus uses are unchanged across the six
  minor versions, so no call site moved and no search behaviour changes. The lockfile also takes
  hashlink 0.10.0 to 0.12.2 and adds foldhash, rsqlite-vfs and sqlite-wasm-rs, the last two
  reached only on wasm targets.

### Changed
- Required `sage-plus-tdf` 0.2.3 (was 0.2.2) and `sage-plus-raw` 0.1.2 (was 0.1.1), which make
  reading instrument files faster with the same decoded values. Thermo RAW: each scan's peak,
  label, noise and profile record blocks are read in one read into a reused buffer instead of
  roughly 2,364 four-byte reads per scan, and the seeks per scan fall from six to two, which the
  reader measures as centroid decoding of 20,000 scans in 0.147 s instead of 0.190 s and profile
  decoding of 8,000 scans in 0.92 s instead of 1.78 s. Bruker TDF: the Zstandard frame layout is
  split into its byte planes once instead of reading each word through a bounds-checking closure,
  the acquisition type is decided in one pass over the frames, and the schema object list is
  cached so opening an acquisition issues one `sqlite_master` query per database rather than one
  per typed table; the reader measures every frame of a 1.0 GB acquisition in 9.95 s instead of
  10.24 s. Searches of mzML, Thermo RAW and Bruker `.d` inputs produce byte-identical
  `results.sage.parquet` and `lfq.parquet` across the bump.
- Searching is faster, with identical output. A spectrum's fragment tolerance windows and
  the index buckets they touch are planned once per mass offset instead of once per isotope
  error, and every isotope error's per-bucket precursor range is then resolved in one pass
  over those buckets, so a bucket's search path is read from memory once rather than once
  per isotope error. On five PXD028735 files at 20 threads the search stage falls from 23.8 s
  to 17.0 s and the run from 59.7 s to 52.3 s; with variable modifications (M oxidation,
  N-terminal acetyl) the run falls from 98.5 s to 77.7 s. `results.sage.parquet` and
  `lfq.parquet` are byte-identical in every case, and peak memory is unchanged.
- A search uses less memory, with identical output. The MS1 spectra retained for label-free
  quantification no longer carry the two per-peak charge columns that quantification never
  reads, and which are constants for an MS1 scan without ion mobility. They were 2 of the 10
  bytes of every retained MS1 peak, held from the first file to the end of quantification. On
  five PXD028735 files at 20 threads peak memory falls from 5.27 GiB to 4.92 GiB, and with
  variable modifications (M oxidation, N-terminal acetyl) from 7.74 GiB to 7.42 GiB; wall time
  is unchanged (52.28 s to 52.57 s and 77.66 s to 77.76 s, both inside run-to-run noise) and
  `results.sage.parquet` and `lfq.parquet` are byte-identical.
- A search uses less memory again, with identical output, by shrinking the two structs a
  search holds millions of. `Peptide` falls from 144 to 120 bytes and `Feature` from 528 to
  344 bytes: the labeling channel and library group identity move into one boxed
  `PeptideLabel`, and the matched-fragment detail is boxed. Both are absent in an ordinary
  label-free search that writes no fragment table, so an inline `None` was the common case.
  On five PXD028735 files at 20 threads peak memory falls from 4.91 GiB to 4.78 GiB, and with
  variable modifications (M oxidation, N-terminal acetyl) from 7.39 GiB to 7.09 GiB. Wall time
  is unchanged (54.5 s to 54.3 s and 80.1 s to 79.3 s, from runs of the two binaries
  alternated inside one exclusive job), and `results.sage.parquet` and `lfq.parquet` are
  byte-identical.
- The MS1 spectra retained for label-free quantification are freed as soon as quantification
  is done, instead of at the end of the run, so output serialization and upload no longer run
  with them resident. On five PXD028735 files resident memory at the start of the write phase
  falls from 4.76 GiB to 4.22 GiB; the run's peak is unchanged, because it is inside
  quantification, and `results.sage.parquet` and `lfq.parquet` are byte-identical.
- `sage-core` API, for users of the library crate: `Peptide::label_channel` and
  `Peptide::label_group_override` are no longer fields. They are the `channel` and
  `group_override` fields of `PeptideLabel`, held as `Peptide::label`
  (`Option<Box<PeptideLabel>>`), which is `None` when both are. Read them with the new
  `label_channel()`, `label_channel_str()`, `label_group_override()` and
  `label_group_override_str()`, and write them with `set_label_channel()` and
  `set_label_group_override()`, which keep that invariant so peptide equality and ordering
  are unchanged. `Feature::fragments` is now `Option<Box<Fragments>>`. No configuration key,
  CLI flag, output column, parquet schema or serialized form changes:
  `SpectralLibraryEntry::label_channel` and the `label_channel` output column keep their
  names and types.
- Merged upstream Sage through `4a051b2` (2026-10-22). Where upstream and Sage Plus solve the
  same problem, the Sage Plus implementation is kept: named modifications with explicit sites
  (not upstream's named PTMs), `z_dot` ions (not upstream's radical z ions), per-modification
  `max_count`/`max_total_count` (not upstream's per-mod variable limits), and the Bruker and
  Thermo readers from `sage-plus-tdf`/`sage-plus-raw` (not timsrust 0.6.7). Telemetry stays
  removed. Upstream's LFQ and score-ordering fixes are taken; see below.
- Dependencies: parquet 60 (was 59), mzdata 0.67.4 (was 0.65.5; reads mzMLb input), base64
  0.22, itertools 0.15, thiserror 2; num_cpus is replaced by the standard library. Results and
  the Parquet schema are unchanged. mzMLb isolation windows pick up mzdata's fixes: both offsets
  are kept when they come before the target m/z (pwiz Waters files), and a window with no
  offsets or limits gets correct bounds.
- The Bruker and Thermo readers now come from crates.io (`sage-plus-tdf` 0.2.1, `sage-plus-raw`
  0.1.1) instead of git revisions, so Sage Plus builds with one parquet version. The reader
  updates are additive: `.raw` input decodes ETD and EThcD activation from the version 66
  scan-event preamble for MS2 events whose reaction tag is unresolved, and TSF line spectra and
  miniTDF spectra reject non-finite and negative intensities as corrupt data instead of handing
  NaN intensities to the caller.
- mzML reading is about twice as fast. The binary data arrays of one spectrum are now
  base64-decoded and inflated in parallel on the configured thread pool, in batches of 32 MB
  of base64, instead of one array at a time on the thread walking the document; the decoder
  and its buffers are reused for a whole file instead of being rebuilt for each of the
  roughly 300,000 arrays in a 1.2 GB file. On five 1.2 GB Thermo mzML files the read stage
  falls from 37.7 s to 18.9 s and the whole search from 80.0 s to 60.5 s, with
  byte-identical `results.sage.parquet` and `lfq.parquet` and no more memory. Whole-file
  gzip and mzMLb input are unchanged.

### Fixed
- mzML binary arrays in a numpress encoding are rejected with the accession and encoding
  named, instead of being read as IEEE floats. `MS:1002312`, `MS:1002313`, `MS:1002314` and the
  numpress-plus-zlib terms `MS:1002746` through `MS:1002748` matched no branch of the cvParam
  dispatch, so a numpress array was decoded as raw floats: wrong m/z and intensity values with
  no error at all. Sage has no numpress decoder, so the array is now an error
  (`unsupported cvParam MS:1002312 (MS-Numpress linear prediction compression): ...`). Files
  without numpress arrays are unaffected.
- LFQ integration windows contain only bins that pass both the score and spectral-angle
  thresholds, on both sides (upstream `75a5300`, `63f10e7`). The window previously always included
  one bin either side of the apex whether or not it passed, and then dropped the last passing bin
  on the right; a window may now be a single bin. The apex-recentering path had the matching
  off-by-one, because `peak_bounds` returned an exclusive right bound while the integration sliced
  it inclusively. Peak areas, `peak_start_rt` and `peak_end_rt` change for affected precursors.
  Alignment also prefers the smallest displacement when two retention-time shifts correlate
  equally well, and the spectral-angle distance is accumulated in f64 instead of f32.
- PSM ordering is total (upstream `df16dec`, lazear/sage#236). `Score` compared hyperscores with
  a partial comparison, so a NaN hyperscore could make the ranking of a whole spectrum's
  candidates depend on heap order.
- `localized_peptide` gives each copy of a multi-copy ambiguous modification its own ProForma group
  (`#g1`, `#g2`, ...), with every other candidate tagged in each group:
  `PES[Phospho#g1(0.95)]PT[#g1(0.20)][#g2(0.20)]IS[Phospho#g2(0.85)]K`. Beta 17 put every copy in one
  group, which ProForma 2.0 reads as a single modification, so conforming parsers (mzcore) read those
  peptides one modification light. Single-copy groups are unchanged.
- Localization output is the same from run to run. Modifications were numbered in hash-map order,
  so `#g1`/`#g2` in `localized_peptide` and the row order of `results.sage.ptm-sites.parquet` could
  change between two runs of the same search.

### Notes
- 2026-11-11: the Beta 9 entry below reports 24,038 LFQ precursors at 1% q-value for linear
  alignment on five PXD028735 files. That was measured before the LFQ warp tie rule of upstream
  `75a5300` (listed under Fixed above), which keeps a trace whose reference carries no signal at
  zero shift instead of pushing it out of its window. The traces that rule used to discard are
  almost all shifted decoys, so the surviving decoy population grows and the 1% precursor cut
  rises. On the current code the same configuration gives 20,714 for linear and 31,376 for
  nonlinear; target precursors and their peak scores are unchanged, as are PSMs, peptides and
  proteins. The Beta 9 entry is left as measured; `docs/design/NONLINEAR_RT_ALIGNMENT.md` carries
  both sets of numbers and the configuration they were measured with.

## [v0.1.0-beta.17] - 2026-10-09

### Changed
- Thermo RAW input is read by sage-plus-raw, Sage Plus's fork of OpenTFRaw, in place of
  OpenTFRaw 1.4.1. The fork decodes scan events in step with the scans on the Orbitrap Fusion
  and Lumos files where 1.4.1 did not, so the trailer-based workarounds are removed: MS levels,
  precursors and filter strings come straight from the reader. Those files keep their filter
  strings, so their scans get real acquisition groups (analyzer and activation) for per-group
  fragment recalibration instead of `unknown/unknown`. The SPS-MS3 TMT reporter link is the
  reader's master scan number, taken from the "Master Scan Number" trailer or, when that is
  missing, the nearest earlier scan of the parent level.
- Bruker TDF input is read by sage-plus-tdf, Sage Plus's fork of MannLabs TimsRust, in place
  of TimsRust 0.6.6. Sage Plus now assembles ddaPASEF and diaPASEF spectra itself; spectra are
  bit-identical to Beta 16 apart from MS1 spectrum order, which now follows frame Id. Peak
  memory while reading is lower (LFQ diaPASEF 6.8 → 4.1 GB). A ddaPASEF spectrum whose
  precursor cannot be resolved is skipped with one aggregated warning instead of failing the run.
- The timsTOF mobility code reads `analysis.tdf` through sage-plus-tdf instead of SQLite. Only the
  opt-in denoiser still uses rusqlite.
- Bruker TSF and ProteoScape miniTDF inputs are read by sage-plus-tdf. TSF MS/MS spectra now
  carry their precursor from `FrameMsMsInfo` and are searched (TimsRust gave them none, so
  Beta 16 searched no TSF MS/MS spectra), with m/z from the calibrated model instead of the
  linear scale (up to about 30 ppm off). miniTDF spectra match TimsRust 0.6.6 exactly and are
  now found under the `<name>.ms2spectrum.*` names ProteoScape writes, which TimsRust missed.
  miniTDF with LFQ is an error, since its MS1 frames are not read. TimsRust parquet spectrum
  inputs are no longer read and return an error naming the format.
- Building from source needs Rust 1.97 or newer (was 1.88).
- Release archives and the container ship the reader licenses under `licenses/`.
- A Thermo RAW scan that cannot be decoded is skipped with one warning per file giving the
  count and the first error; it no longer stops the file. Peaks with an invalid m/z or
  intensity are dropped with a warning.
- Dependencies: tokio 1.53.2, sysinfo 0.39, quick-xml 0.42 (the mzML parser now matches tag
  and attribute names as strings).

## [v0.1.0-beta.16] - 2026-10-08

### Changed
- **Breaking:** search-space settings must be stated. `database.static_mods` (may be `{}`),
  `database.ion_kinds`, and, when a FASTA is digested, `database.enzyme` with `cleave_at`,
  `restrict`, `missed_cleavages` and `semi_enzymatic` no longer have defaults. A missing setting
  is an error naming it, with a snippet to paste. The old implicit values were: no enzyme block =
  trypsin, 0 missed cleavages, `restrict: "P"`; partial block = 1 missed cleavage, `restrict: ""`;
  no static mods; b and y ions. The JSON Schema marks the same fields required.
- Committed configurations, tests and benchmark generators state these settings explicitly.

### Added
- `sage --write-config <NAME> [PATH]` writes a starting configuration: `minimal`, `full`,
  `trypsin-hcd`, `trypsin-hcd-tmt`, `phospho`, `etd` or `nonspecific` (`list` shows them).
  Without `PATH` it prints to standard output; an existing file is replaced only with
  `--overwrite`. Every preset is tested to pass validation.
- `"missed_cleavages": "unlimited"` keeps every peptide within the length and mass limits.
- `"max_len": "unlimited"` bounds peptide length only by `peptide_max_mass` and the 255-residue
  encoding limit. Sage logs one warning when it is combined with unlimited missed cleavages or a
  non-specific digest (`cleave_at: ""`).
- Startup logs, at info level, the defaults used for search-space settings left unset.

### Fixed
- The fragment index no longer panics past 4,294,967,295 fragments. Bucket offsets are 64-bit
  (24-byte buckets, one per up to `bucket_size` fragments), so the only index cap left is the
  32-bit peptide index inherited from Sage.
- A missing input file or FASTA names the path: ``cannot open `/x/y.mzML`: No such file or
  directory``. An output directory that cannot be created is named the same way.
- A search whose database has no target peptides fails instead of exiting 0 with empty results.
  The error names the length and mass ranges in force. `enzyme.min_len` above `max_len`, or
  `peptide_min_mass` above `peptide_max_mass`, is rejected when the configuration is validated.

- `missed_cleavages` above 254 no longer overflows. In a release build 255 wrapped and searched
  as 0 missed cleavages.

### Removed
- Telemetry. Sage Plus no longer sends run statistics to upstream Sage's endpoint, and the
  `reqwest` dependency is gone. `--disable-telemetry-i-dont-want-to-improve-sage` is still
  accepted as a hidden no-op so existing scripts keep working. `Runner::run` and
  `run_with_summary` return the `RunSummary`, and `JobResult` has no `telemetry` field.
- `min_free_memory_gb` from seven benchmark configurations; Sage already ignored it.

### Documentation
- `benchmarks/HEADTOHEAD.md`: Beta 16 against upstream Sage v0.15.0-beta.2 on four PXD028735 HYE
  runs with one shared config. Sage Plus finds 1.2% more PSMs and peptides and 1.6% more protein
  groups at 1%, peaks at 6.2 vs 7.5 GiB, and matches upstream's LFQ species-ratio accuracy.
- Initiator Met clipping re-measured on HEK SILAC: +3.4% PSMs at 1% when protein N-terminal
  acetylation is searched, +0.2% when it is not. README and DOCS state the condition.
- README rewritten for new users: measured results, install options and a quickstart.
  Internal design notes moved to `docs/design/` and old benchmark notes to `benchmarks/archive/`.

## [v0.1.0-beta.15] - 2026-09-29

### Documentation
- `allow_modified: false` and labelled residues, analysed in `benchmarks/FRAGMENT_LOSSES.md`:
  excluding TMT/iTRAQ-labelled K and 15N SILAC labels (K8, R10) from ammonia loss is correct
  (acylated ε-amine; lost ammonia would be 15NH3, 18.0236 Da). 13C-only labels (K6, R6) are
  excluded conservatively; `allow_modified: true` keeps them. No code change.

### Added
- `localized_peptide` in `results.sage.parquet` (schema v5 unlabeled, v6 labeled): the peptide in
  ProForma 2.0 with each localized modification on its best sites. A localization that is not
  confident is written as a ProForma scored position group (LeDuc et al. 2022), for example
  `PEPT[#g1(0.10)]IS[Phospho#g1(0.90)]K`. Scores are the uncalibrated site probabilities.
- `ptm_localization.min_separating_margin` (default 1): a localization enters the FLR competition
  only when the best arrangement beats the runner-up by this many matched separating ions;
  otherwise its q-value is 1. `separating_margin` is our own rule, validated on the PXD000138
  known-site library (true FLR 0.96% to 0.93% at margin 1, 0% at margin 2).

### Changed
- Modifications with as many candidate sites as copies (one Met, one oxidation) are certain:
  site probability 1, localization q-value 0, and no FLR competition. Before, they competed
  against impossible-site decoys and rarely passed; Met oxidation localizations on PXD007058 at
  1% went from 0 to 256.
- Per-modification FLR and site FDR group named modifications by name alone, and cluster unnamed
  mass-only modifications by delta mass within 0.002 Da without a fixed grid. Before, a type was
  the name plus the delta mass rounded to 0.001 Da, so two spellings of one modification, or two
  masses on either side of a rounding boundary, could fall into separate competitions.
- `benchmarks/FRAGMENT_LOSSES.md` adds a third round: an in-score loss contribution plus the two
  loss features did not beat the features alone at a fixed 1% entrapment FDP, so scoring is
  unchanged.

### Known limitations
- With `recenter_on_apex`, a precursor whose identified rows find no apex within 10 bins of their
  identification is not quantified; it does not fall back to the window search.
- On 15 min timsTOF E. coli replicates, `recenter_on_apex` raises the median replicate CV from
  0.171 to 0.269 on the same precursors. Leave it off for timsTOF data.
- Immonium modified-residue ions count as explained only when the search placed the
  modification on the ion's residue, before PTM localization can move it.
- At `min_separating_margin` 1 the estimated localization FLR is about half the true FLR on the
  PXD000138 single-site peptides (0.44% against 0.93%).

## [v0.1.0-beta.14] - 2026-09-28

### Added
- Opt-in per-PSM immonium-ion evidence (`immonium`, default off). For each PSM, the processed
  spectrum is checked for the immonium ions of unmodified P, V, L/I, H, F, Y and W (Hohmann et
  al. 2008; global switch `residue_ions`, default on) and for the modified-residue ions that
  modifications declare. Each is counted as explained, missing or unexplained by the peptide.
  The evidence goes into seven nullable `immonium_*` columns of `results.sage.parquet` (null when
  off; results schema v3 unlabeled, v4 labeled) and, with `write_pin`, five `.pin` columns.
  With the option on, `rescore` (default true) adds the counts to the linear discriminant;
  `rescore: false` only reports them. The ions never enter the fragment index, the hyperscore or
  localization. With the option off, scores, identifications and q-values are unchanged. On the
  benchmarks `rescore` added 0.4-1.3% PSMs at 1% and moved the HYE entrapment FDP from 1.67% to
  1.73%. See `benchmarks/IMMONIUM.md`.
- Modifications accept `immonium_ions`: the singly charged m/z of their immonium ions, as a list
  for every site or a map from declared site to list (`"Phospho": {..., "immonium_ions": {"Y":
  [216.0420]}}`). Map keys must be declared sites. Ions are labeled `Name@Sites` (`Phospho@Y`) and
  explained only when the peptide carries that modification on such a site. There are no
  built-in modified ions; DOCS.md gives pY 216.0420 (Steen et al. 2001) and acK 126.0913 (Trelle &
  Jensen 2008) as examples. The list-or-map form is the generic `SiteMap` type.
- `neutral_losses` now also accepts a map from site to loss list (the same `SiteMap` form as
  `immonium_ions`), such as `{"S": [97.976896], "T": [97.976896]}` for Phospho on S, T and Y.
  Sites left out of the map get no loss; keys must repeat a site from `sites` exactly and
  unknown keys are rejected. The list form is unchanged and gives byte-identical output. With `neutral_loss_mode: "required"`,
  a site without losses keeps its retained fragment form. On PXD000138 the S/T map gives 4,142
  phospho localizations at `localization_q_value` <= 0.01, against 3,883 with the loss on S, T
  and Y and 3,841 without losses; single-phospho known-site true FLR is 1.05% (estimate 0.99%).
- `lfq.parquet` reports peak geometry per precursor and file: `apex_rt`, `peak_start_rt`,
  `peak_end_rt`, `fwhm` and `id_apex_offset` (best PSM RT minus apex), in each file's own RT
  units, via the inverse of its RT alignment. New schemas `lfq.v7` (unlabeled) and `lfq.v8`
  (labeled); metadata key `sage.lfq.peak_center`. On PXD028735 the median MS2-confirmed row was
  identified about 4 s before its apex (median FWHM about 16 s).
- Experimental `lfq_settings.recenter_on_apex` (default false) centers LFQ on the MS1 elution
  apex: the MBR window is centered on the median identification RT across files, each
  identified file climbs to its own isotope-consistent apex, and bounds follow the peak down to
  a valley or half height without fixed caps. On PXD028735 HYE it halves non-apex picks (12% to
  6% of MS2-confirmed rows more than half a FWHM off), adds 2% precursors at 1% and 10% rows at
  `extraction_q_value` <= 0.01 with unchanged ratio accuracy, but the human-only control's
  foreign rate at that cutoff rises from 2.6% to 3.2%, so it stays opt-in.
- Generic fragment losses: `database.fragment_losses` configures water- and ammonia-style
  losses by label, `mass`, `sites` (the modification site vocabulary), `ion_kinds` (a subset
  of `database.ion_kinds`) and `allow_modified` (default false); `database.max_fragment_losses`
  (default 1) caps stacking. Loss ions are matched only in full candidate scoring, never in
  the preliminary fragment index, and enter the linear discriminant as two separate features,
  `matched_loss_peaks` and `loss_intensity_pct`. Both are nullable columns of
  `results.sage.parquet` (null when off; the same schema v3/v4 as the immonium columns, placed
  before them) and, with `write_pin`, `.pin` columns before the immonium ones. With both
  options on, the discriminant row is the base features, then the loss features, then the
  immonium features. The hyperscore, `matched_peaks` and modification `neutral_losses` are
  unchanged. Off unless the key is present, and then scores, identifications and q-values are
  unchanged. On five HCD, ion-trap CID and ETciD datasets the separate
  features changed identifications at 1% FDR by under 1% with no entrapment FDP inflation,
  while scoring losses in the hyperscore lost 1-12% of PSMs (loss-only matches raise the
  matched-ion count, which favours wrong candidates; count-free, parent-supported and
  Comet-weighted in-score variants were only neutral); see
  `benchmarks/FRAGMENT_LOSSES.md`. The setting is not enabled by default.

### Changed
- PTM localization FLR is now estimated per modification type. Each type (reported name plus
  delta mass) gets its own target/decoy competition, following the per-modification decoy FLR
  of LuciPHOr (Fermin et al. 2013), LuciPHOr2 (Fermin et al. 2015) and Ramsbottom et al. 2022.
  Before, every type was pooled into one competition. Decoy wins of single-Met oxidation rows,
  which have nothing to localize, then set the phospho q-values: on PXD007058 phospho
  localizations at `localization_q_value` <= 0.01 go from 303 to 6,973. On the PXD000138
  known-site libraries the single-phospho true FLR stays at 0.96% against an estimate of 0.96%
  at the 1% cutoff. A PSM with several types contributes one
  localization to each type's competition; decoy PSMs read their q-value off their own type's
  curve. Site-level `site_q_value` is likewise estimated per modification type. No schema
  change; `localization_q_value` and `site_q_value` values change.

### Known limitations
- With `recenter_on_apex`, a precursor whose identified rows find no apex within 10 bins of their
  identification is not quantified; it does not fall back to the window search.
- Immonium `modified_explained` counts use the modification sites before PTM localization
  relocates them.
- `fragment_losses` with `allow_modified: false` also excludes label-carrying residues (TMT,
  SILAC), and loss ions are matched at every fragment charge.
- The per-modification FLR groups types by name and delta mass rounded to 0.001 Da.

## [v0.1.0-beta.13] - 2026-09-27

### Fixed
- TMT/isobaric reporter channels that are not observed are now missing values instead of 0.0
  (grounding HC-QUANT-02). `TmtQuant::peaks` is `Vec<Option<f32>>`, and
  `reporter_ion_intensity` in `results.sage.parquet` writes a null element for each missing
  channel; the schema already allowed it. Only finite, positive peaks count as observed: a
  zero-intensity centroid or a non-finite signal-to-noise value (zero noise estimate) is skipped,
  and a real peak in the same window is still used. Readers that summed or averaged the list
  must now skip nulls. `run-summary.json` gains an optional `quantification.tmt_channels`
  (observed and missing counts and the median observed intensity per channel, skipping missing
  channels); the run-summary schema stays at version 9. Sage has no other consumer of reporter
  intensities: the PIN, TSV and HTML report outputs do not include them, and no reporter
  normalisation or ratio is computed.
- timsTOF diaPASEF files searched without LFQ are now scanned for diagnostic ions; they were
  left out of `diagnostic_ions.tsv` and the run summary. Their polymer QC stays absent because
  no MS1 is read. A file without any QC scan now logs a warning.
- The PTM library locates merged I/L peptides in every listed protein, including those with the
  other isoform (and, with `expand_ambiguous_residues`, B, Z or X spans); such proteins were
  dropped. An I/L site records the residue as written in the FASTA.
- `Tmt18` reports the TMTpro reagent mass 304.2071, as `Tmt16` does, instead of 304.2135
  (inherited from upstream Sage).

### Added
- Every Parquet output records run provenance in its key-value footer: `sage.version`,
  `sage.git_commit`, the effective configuration (`sage.config`), spectrum files with sizes
  (`sage.inputs`), the FASTA with its SHA-256, protein and decoy counts, decoy strategy and
  UniProt organisms (`sage.fasta`), hashed peptide, cleavage-site and PTM-library inputs
  (`sage.database_inputs`), and the protein inference strategy (`sage.protein_inference`).
  `run-summary.json` holds the same object under `provenance.metadata`; its schema stays at
  version 9. See "Output provenance" in DOCS.md.
- `record_input_hashes` (default false) also records the SHA-256 of each local spectrum file.
  It reads each file once more.
- `matched_fragments.sage.parquet` now carries `sage.schema.name` and `sage.schema.version`, and
  its schema is published as `schemas/matched_fragments.sage.v1.parquet.schema`.
- `--threads <N>` and the configuration key `threads` set the worker thread count (the flag wins;
  `RAYON_NUM_THREADS` still applies when neither is set, then all cores). The effective count is
  logged and recorded in `run-summary.json` as `execution.rayon_threads`.
- `run-summary.json` records `peak_rss_bytes`, the process's peak resident memory (Linux `VmHWM`,
  else `getrusage`; `null` where unavailable), and the end of the run logs it. The field is
  optional and the run-summary schema stays at version 9.
- Published schemas for `run-summary.json` (`schemas/run-summary.v9.schema.json`, JSON Schema),
  `digestion.tsv` and `diagnostic_ions.tsv` (`schemas/*.v1.tsv.schema.json`, Table Schema). An
  integration test validates real outputs against them.
- Site-level FDR for PTM site reports. `results.sage.protein-sites.parquet` gains `site_score`
  (best supporting PSM discriminant score) and `site_q_value`, a target-decoy q-value estimated
  over protein sites with the same target-decoy estimator as the peptide and protein levels.
  `results.sage.ptm-sites.parquet` gains `site_q_value`, the best q-value of the protein sites
  each row supports. Filter on `site_q_value <= 0.01` for 1% site FDR. Schemas `protein_sites`
  and `ptm_sites` move to version 3 (`schemas/*.v3.parquet.schema`); all version 2 columns are
  kept, and `best_spectrum_q` is documented as a PSM-level minimum, not a site FDR.
- `run-summary.json` records `target_protein_sites`, `decoy_protein_sites` and
  `protein_sites_at_one_percent_fdr` under `ptm_localization`. The fields are optional and the
  run-summary schema version is unchanged.
- `lfq.parquet` gains `extraction_q_value`, a target-decoy q-value for every precursor/file row
  (MS2-backed and transferred). Each target's shifted decoy is scored at the target's own peak,
  with its own per-file warp search, and competes by `file_score`. LFQ schemas move to version 5
  (unlabeled) and 6 (labeled). The log prints how many target rows pass 1%. The value is a
  diagnostic, not a calibrated transfer FDR, and the MBR default is unchanged.

### Changed
- Peptide, protein and protein-group q-values are now textbook picked FDR (Savitski et al.
  2015; The et al. 2022). Only the winner of each target-decoy pair is ranked, q is
  `(decoys + 1) / targets` over complete tied-score groups, and the losing member is reported
  with q = 1. Previously both members were ranked and the numerator was a running sum of a
  KDE posterior error fitted on the winners, so a target beaten by its own decoy could still
  pass. On two human-only entrapment searches the entrapment FDP at 1% is unchanged within
  noise and identifications at 1% change by at most 0.3% (`benchmarks/PICKED_FDR.md`).
  Spectrum q-values and the per-PSM `posterior_error` are unchanged. Output columns and
  schemas are unchanged.
- PTM localization also runs on decoy PSMs that pass `ptm_localization.psm_q_value`, so decoy
  sites exist to count. Decoy PSMs stay out of the false-localization-rate competition and take
  the target curve's localization q-value at their own score, so every PSM and localization gate
  is applied identically to targets and decoys before site FDR is estimated (HC-FDR-04). Site
  reports, the PTM library and `localized_psms` still contain target PSMs only.

### Documentation
- The PSM column list in DOCS.md now matches `results.sage.parquet`. `label` and `ms1_intensity`
  are removed, the `delta_bext` and `pepide_len` typos are fixed, and `protein_groups`,
  `num_protein_groups`, `protein_group_q` and the other missing columns are added. Every score
  states whether higher or lower is better.
- `poisson` and `posterior_error` are documented as log10 values, as Sage has always written
  them. `ms2_intensity` is the matched fragment intensity, and `longest_y_pct` is a fraction.
- New "Protein inference" section: IDPicker parsimony grouping (`protein_grouping`,
  `protein_grouping_peptide_fdr`), picked-protein and picked protein-group FDR over unique
  peptides, and the q-value estimator.
- The LFQ `q_value` is described as a cumulative target-decoy count, not picked competition.
- The `generate_decoys` default is documented as true, which the code has always used.
- Sage does no protein rollup, intensity normalization or imputation; DOCS.md now says so.
- New "Performance and complexity" section, with `RAYON_NUM_THREADS` for limiting cores.
- `benchmarks/GROUNDING.md` maps each grounding rule to its tests and lists the gaps.

## [v0.1.0-beta.12] - 2026-09-27

### Added
- `run-summary.json` records `recommended_tolerances`: signed precursor and fragment mass bias,
  robust spread (1.4826 × MAD), and the smallest of ±5/10/20/50/100 ppm covering
  `|bias| + 4 × sigma`, from rank-1 target PSMs at 1% spectrum q-value (at least 100). The log
  prints one `recommended tolerances: ...` line. The field is optional and the run-summary
  schema stays at version 9.
- Unimod attribution: `THIRD_PARTY_NOTICES.md` credits the compiled-in Unimod data, and
  `crates/sage/data/LICENSE-unimod.txt` carries its notice and the Design Science License text.
  Release archives ship it as `LICENSE-unimod.txt`; containers at `/app/licenses/unimod.txt`.
- Initiator methionine clipping, on by default (`database.clip_n_term_met`, default true).
  Proteins starting with M followed by G, A, S, T, C, P, or V are also digested without the Met,
  as methionine aminopeptidase does. The added peptides start at residue 2, count as protein
  N-terminal (so `protein_n_term` modifications such as N-terminal acetylation apply), are not
  semi-enzymatic, and keep FASTA coordinates. The unclipped peptides stay. Generated decoys, the
  prefilter, and the memory estimate include them. FASTA-supplied decoy proteins are clipped by
  the same rule as written, so fully reversed decoys (ending in `M`) rarely gain peptides; use
  generated decoys for a balanced search space. Non-specific digests and peptide TSV input
  are unchanged. A motif's `<` anchor matches at residue 2 only for occurrences digested with
  clipping, so a peptide that is protein N-terminal in another protein no longer satisfies it
  at residue 2 when clipping is off or the digest is non-specific; the exported site library
  follows the same rule. On human Swiss-Prot with isoforms (trypsin, 2 missed cleavages, length 7-50)
  this adds 0.9% digests.
- `database.expand_ambiguous_residues` (default false) searches FASTA peptides containing B
  (D or N), Z (E or Q) or X (any of the 20 standard residues) as each sequence they may stand
  for, keeping their proteins and positions. `database.max_ambiguous_variants` (default 20)
  drops peptides with more combinations; the log reports expanded, created and dropped counts.
  FASTA proteins containing B, Z or X are logged at info level when expansion is on, and with a
  warning that their peptides are not searched when it is off. `database.peptides` TSV rows
  with B, Z or X are expanded the same way, under the same cap, instead of being skipped;
  with expansion off they are still skipped with a warning.
  Cleavage uses the residue as written (an X is never a K/R site). Results with and without the
  prefilter are identical. A PTM library record at a B, Z or X position validates, also in
  strict mode, when its residue is one the FASTA residue expands to, and modifies only that
  variant.
- `database.merge_isoleucine_leucine` (default true) merges peptides that differ only in I,
  L and J, with the same modifications and decoy flag, into one peptide listing every
  protein. It keeps the most enzymatic occurrence and shows the sequence of the twin found
  first in protein order; generated decoys merge the same way. Previously twins tied
  (`delta_next` 0) and split protein inference. Set false for the previous behavior.
- `results.sage.parquet` has a nullable `database_peptide` column with the FASTA sequence of
  expanded peptides (e.g. `PEPXIDE` for a `PEPTIDE` match).
- `results.sage.parquet` has a `substitutions` column listing the ambiguous residues replaced in
  an expanded peptide, as `X4K;B7D` (residue as written, one-based position, residue searched).
  It is empty for other peptides and when any protein has the residues as written. J is not
  listed, since it is scored as I/L. It is computed at output time from the protein
  occurrences, so peptides take no extra memory.
- Every search writes a digestion summary, `digestion.tsv`, with one row per file and a total
  row, and adds it to `run-summary.json` under `qc.digestion`. From rank-1 PSMs at 1% spectrum
  and peptide q-value it counts distinct peptide sequences with 0, 1, and 2+ missed cleavages
  and with ragged N-terminal, ragged C-terminal, or non-enzymatic termini, subtracting distinct
  decoy peptides class by class. Met-clipped peptides count as protein N-terminal. Peptides
  expanded from ambiguous residues are classified on the FASTA residues as written, and a
  terminus at a custom cleavage site counts as enzymatic. A one-line
  summary is logged. The run-summary schema stays at
  version 9.
- Every search checks centroided MS1 spectra for PEG, PPG and polysiloxane ladders (charges
  1-3; H+, Na+ and NH4+ adducts; at least 4 consecutive members) and reports each polymer's
  percent of the MS1 TIC per file in the log and in `run-summary.json` under `qc.polymers`.
  A `polymer_contamination` warning is raised above 5%. The scan reuses MS1 spectra that DDA
  searches already read and adds about 1% to spectrum reading; Bruker TDF files, DDA and
  diaPASEF, are checked only with `quant.lfq`, which reads their MS1 frames.
- Opt-in `diagnostic_ions` searches raw MS2 spectra for glycan oxonium (HexNAc, HexNAc
  fragment, Hex, NeuAc), acetyl-lysine immonium and phosphotyrosine immonium ions, or a
  user list of `{name, mz, tolerance}` (20 ppm default). Hits go to a long-format
  `diagnostic_ions.tsv` (file, scannr, ion, mz, relative_intensity); the percent of MS2
  spectra containing each ion is logged and written to `run-summary.json` under
  `qc.diagnostic_ions`. PSM columns are unchanged. Overhead is under 0.5% of file IO.
  DIA files are scanned on their raw wide-window MS2 before pseudo-spectrum conversion;
  timsTOF diaPASEF files only when `quant.lfq` makes Sage read their raw frames.
- Library: `Enzyme::cleaves_between` tests one bond against the enzyme rule, and
  `sage_core::digestion` classifies and summarizes peptide termini (optionally with custom
  cleavage sites);
  `sage_core::polymer` and `sage_core::diagnostic` scan raw spectra.
- The README credits NIST [sageRecon](https://github.com/usnistgov/sageRecon), which inspired
  initiator Met clipping, ambiguous-residue expansion, the QC outputs, and tolerance
  recommendations. Sage Plus implements them independently.

### Changed
- The documentation no longer promises that upstream Sage configurations load unchanged.
  The basic symbol-keyed modification form still works; new options use named definitions.
- Results change with the new default: searches of FASTA proteins with a clippable Met gain the
  clipped N-terminal peptides and their decoys. Set `clip_n_term_met` to false for the previous
  search space.
- When the same peptide comes from digests with different enzymatic state, the kept copy is now
  the one with the fewest semi-enzymatic flags and missed cleavages, instead of depending on
  sort order or protein accession order. This also holds between proteins that share a
  peptide at the same terminal position (for example a Met-clipped fully enzymatic N-terminal
  peptide and a semi-enzymatic N-terminal copy in another protein). A FASTA copy is kept over a peptide TSV copy, whose placeholder state (whole protein, fully
  enzymatic) would otherwise let protein-terminal modification rules apply to an internal
  FASTA peptide.
- FASTA residue J (Ile or Leu) is scored with the shared I/L mass instead of dropping its
  peptides. Peptides keep J in `peptide` and `stripped_peptide`; static or variable
  modifications declared on I or L do not apply to J. Retention-time and mobility models embed J
  as L.
- Preliminary fragment matching resolves each spectrum's fragment-index buckets together: each
  distinct bucket's precursor range is found once per candidate window, and 16 buckets' binary
  searches run interleaved so their memory loads overlap. Adapted, with credit, from Matteo
  Lacki's MIT-licensed Sage fork (MatteoLacki/sage 950641f and 062f7b3). Results are identical
  (every PSM row and column matched the previous build on all three benchmarks). Median of 3
  runs, 8 threads, previous build vs this one:
  - HEK SILAC, closed search: search 0.71 s to 0.52 s (-27%), wall 6.43 s to 6.18 s (-4%).
  - PXD028735 LFQ file (1.2 GB mzML), closed search: search 9.96 s to 8.07 s (-19%), wall
    27.2 s to 25.0 s (-8%).
  - HEK SILAC, open search (`prefilter-open`, -150 to +500 Da): prefilter 16.9 s to 15.8 s,
    search 40.5 s to 38.9 s (-4%), wall 61.9 s to 60.5 s (-2%).
  Peak memory is unchanged. The upstream fork's 2.27x came from a larger, memory-bound index;
  wide searches here are dominated by scanning fragments, not by the bucket searches.
- Lower peak memory without the prefilter. Modified peptides are now expanded in chunks of 65,536
  digest groups instead of one parallel collect over the whole digest. The single collect left
  per-thread pieces as large as the whole peptide list, and the allocator kept their pages
  through the fragment index build, where peak memory occurs. Peptides come out in the same
  order and PSMs are byte-identical. Human reviewed FASTA, 8 threads, 3 runs: peak RSS 1.44-1.53
  GB to 1.25 GB with standard mods, and 7.76-8.30 GB to 7.00 GB with broad PTMs (seven variable
  mods, 18.4 million peptides); wall time unchanged. Adapted from theGreatHerrLebert/sage
  (commit ccce5da, chunked peptide materialisation).

### Fixed
- The HTML report's "Median MS2 Delta Mass" column showed the median absolute fragment error,
  so it could never reveal a bias. It is now `Median MS2 Mass Bias (ppm)`, the median signed
  fragment error, next to a labelled `Median MS2 Absolute Error (ppm)`; the MS1 column is
  renamed `Median MS1 Mass Bias (ppm)`.
- `database.enzyme.cleave_at` or `restrict` with unsupported residues (for example `B`, `Z`,
  `J`, `X`, or lowercase letters) now fails configuration validation with a message naming the
  residues instead of panicking. `Enzyme::try_new` is the fallible constructor.

## [v0.1.0-beta.11] - 2026-09-26

### Added
- `prefilter_min_matched_peaks` (default 4) and `prefilter_max_peaks` (default: all peaks). The
  prefilter keeps a peptide only when one precursor hypothesis of a spectrum has at least
  `prefilter_min_matched_peaks` preliminary fragment matches, using only each spectrum's
  `prefilter_max_peaks` most intense peaks. The threshold never exceeds `min_matched_peaks`.
- The prefilter streams proteins through the spectrum index in parallel, one protein per
  worker, instead of digesting the database whole or in chunks. Digests shared between proteins
  or colliding with a generated decoy are grouped by sequence and filtered group by group, so the
  retained peptides are unchanged. Its memory no longer grows with the full digest.
- `sage config.json --estimate` prints a rough database memory estimate (peptides, fragments,
  whether the prefilter is on) and exits without searching.
- Library: `ml::qvalue::grouped_q_values` computes target-decoy q-values separately per group
  key (for example intra- vs inter-protein crosslinks or glycan classes) with the same
  conventions as `spectrum_q_value`. `Scorer::with_db` builds a scorer with the same settings
  against another `IndexedDatabase`. Search results are unchanged.

### Changed
- Memory estimates no longer refuse or stop a search. Estimates could not predict database size
  reliably (PTM libraries, custom cleavages, peptide lists) and rejected searches that would
  have fit. `max_memory_gb` is now enforced only on measured memory. Use `--estimate` for a
  preview.
- `prefilter_chunk_size` is deprecated and ignored with a warning; turning the prefilter on
  always prefilters. The `database_estimated` event is no longer emitted, and
  `prefilter_chunk_size` no longer appears in the parameters written to `results.json`.
- The `SAGE_PREFILTER_INDEX_GB` environment variable is removed; the prefilter's budgets come
  only from `max_memory_gb`.
- `min_free_memory_gb` is ignored with a warning. It is still accepted so older configurations
  parse; keeping memory free for other programs is left to the system.
- The prefilter now requires three preliminary fragment matches by default instead of one. On a
  human plus 10x gut catalog search it kept 19% of peptides instead of 76%, halved peak memory,
  and accepted 0.7% fewer PSMs at the same entrapment FDP. Set `prefilter_min_matched_peaks: 1`
  to keep the previous exact behavior.
- The default `prefilter_min_matched_peaks` is now four. Against three on human plus gut
  catalog searches it accepted 1.3% fewer PSMs at 10x and 0.5% fewer at 30x, used 60% and 46%
  less peak memory, and let the 100x search finish in 19 GiB (14,459 PSMs in 451 s).

### Fixed
- mzML files read without an MS-level filter no longer gain an empty spectrum (blank id, MS
  level 0) for every spectrum with zero total ion current.
- A modification site such as `peptide_n_term:Z` now reports an invalid residue instead of a
  too-long specificity.
- `Matrix::get_mut` returns `None` for an out-of-range column instead of another row's entry,
  and `Matrix::is_close` compares shapes and every entry of non-square matrices.

## [v0.1.0-beta.10] - 2026-09-25

### Added
- Per-modification `max_total_count` for PTM-library searches. `max_count` now limits new
  (exhaustive) placements of a modification, and `max_total_count` limits all its placements,
  library-supported included. `max_total_count` defaults to `max_count`, which reproduces
  Beta 9 exactly, so existing configs give the same results. Setting
  `{"max_count": 1, "max_total_count": 3}` lets a peptide carry up to three library acetyl
  sites plus one new one, where Beta 9 allowed one acetyl in total. Library and `both`
  definitions need `max_count` or `max_total_count`.
- `dia` (off by default): DIA pseudo-spectrum search (`"dia": {"mode": "pseudo"}` or
  `--dia pseudo`). The new `sage-dia` crate detects MS1 and per-window MS2 hills with koth-core
  v0.11.0 and anchors on each charged MS1 isotope feature. Fragment hills whose apex and elution
  profile match the precursor become one centroided MS2 spectrum. That spectrum is searched
  closed at the feature's monoisotopic m/z and charge, and `wide_window` and `chimera` are
  ignored. On an Orbitrap E. coli DIA run (PXD028735) it found 5,567 peptides at 1% FDR in
  6 s and 2.3 GB. A wide-window chimeric search found 6,975 in 30 s and 3.0 GB, so wide-window
  stays the default. With `dia` off, spectra and results are unchanged, and `results.json`
  omits `dia`. See "DIA pseudo-spectrum search" in `DOCS.md`.
- `dia` pseudo mode reads timsTOF diaPASEF `.d` input. Frames get dnoise-core v0.5.0's
  vertical ion-mobility and halo filters, then watershed centroiding. MS2 frames are processed
  per diaPASEF m/z × 1/K0 box. koth hills and features carry 1/K0, a feature is paired only
  with boxes that contain its m/z and 1/K0, and fragment hills must match its 1/K0 within the
  new `dia.im_tolerance` (default 0.03). On a diaPASEF E. coli run (PXD070049, 50 ng, 15 min)
  it found 6,403 peptides in 3 min 7 s and 6.1 GB. A wide-window chimeric search found 3,897
  in 18 s and 5.8 GB with the default diaPASEF reader (see Fixed).
- `bruker_config.denoise` (off by default): timsTOF MS1 denoising with dnoise v0.5.0
  (`dnoise-core`), applied to each Bruker TDF MS1 frame before centroiding. It runs the dnoise
  mobility-streak filter, halo removal, and the DDA selection-polygon or DIA window gate, with
  the dnoise CLI defaults. MS2 spectra are unchanged. The setting affects LFQ only, and Sage
  warns when it is set without `quant.lfq` or for non-TDF inputs.
- Offset hook: `Scorer::score_offset_hypotheses` scores peptides against caller-supplied precursor
  masses and mass offsets (`OffsetHypothesis`, `OffsetMatch`), for modules that derive offsets
  from each spectrum. Configured mass offsets now share its preliminary-matching helper.
  `Fragments` records matched peak indices (not serialized) and `Scorer` is `Clone`. Normal
  searches do not call the hook and their results are unchanged.
- A shared path for optional search passes to write their own output file next to
  `results.sage.parquet`. The file names are registered in `output::SIDECAR_OUTPUTS`
  (`glyco.sage.parquet`, `crosslinks.sage.parquet`), and `Runner::write_sidecar` writes a
  registered file once per run and adds it to `output_paths`, so it is listed in
  `results.json` and `run-summary.json`. `--overwrite` now also removes stale sidecar files,
  and a fresh run into a directory that holds one is refused. The `results.sage.parquet`
  columns and the `results.json` schema are unchanged.

### Changed
- CI, security and release workflows run on pinned runner images (`ubuntu-24.04`,
  `windows-2025`) instead of `ubuntu-latest` and `windows-latest`, so a GitHub image rollover
  cannot change release builds unannounced. macOS runners were already pinned.
- S3, GCS, and Azure storage is now the `cloud` Cargo feature of `sage-cli` and `sage-cloudpath`.
  It stays on in default builds and release binaries. `--no-default-features` builds are local-only,
  drop `object_store` and the cloud SDK clients, and reject cloud URLs with an error naming the feature.
- Isotope tie-break: when two candidates for a spectrum have exactly the same hyperscore, the one
  with the smaller absolute precursor isotope error now ranks first, before the lighter peptide
  mass. A peptidoform 0.984 Da lighter (amidated vs hydrolyzed monolink, N vs D) read at isotope
  +1 no longer displaces the isotope-0 match it ties with. Only exact ties are affected.
- The linear discriminant model now gives zero weight to feature columns that are constant
  across all PSMs (ion mobility on Orbitrap data, rank when only rank 1 is reported, model
  deltas without a model) and solves over the rest. Before, these columns could make the solve
  fail and silently drop scoring to the heuristic: on a DIA pseudo-spectrum search this raised
  peptides at 1% FDR from 3,121 to 5,532. Scores on runs that already fitted change by rounding
  only.
- The linear discriminant model is now also rejected when there are fewer than 20 target or
  20 decoy PSMs, when the within-class scatter matrix is singular (previously the solver's
  ridge silently set the coefficients), or when the model does not separate targets from
  decoys. NaN or infinite features are a warning, not an error asking for a bug report. The
  warning and the `discriminant_model_fallback` event now say why the model was not used.
- The heuristic fallback score `ln(1 - poisson) + longest_y_pct / 3` caps the Poisson term at 8,
  so an underflowed match probability no longer produces an infinite score, and the fallback
  now estimates `posterior_error` (log10 PEP) from the heuristic score when both targets and
  decoys are present, or reports 0 (PEP 1) otherwise. Previously it left the placeholder 1.0.

### Removed
- `--migrate-modifications` is removed. Symbol-keyed configurations still load; DOCS.md lists the
  explicit site for each symbol key for rewriting them as named definitions.
- Symbol-keyed modification maps accept only upstream Sage syntax: residue or terminal-symbol
  keys (`^ $ [ ]`, optionally with a residue) mapped to masses. The Sage Plus-only extensions that
  named definitions replaced in Beta 6 are rejected with an error suggesting the named form:
  `~K` and explicit-site keys (such as `first_residue:K`), and object values (such as
  `{"C": {"mass": 57.021464, "name": "Carbamidomethyl"}}`). Benchmark configurations and scripts
  now use named definitions.
- The `sage-mcp` server crate and binary are removed; release archives and the container image no
  longer ship `sage-mcp`. The Rust runner API, JSONL events, and `run-summary.json` are unchanged.

### Fixed
- The preflight memory estimate now counts modified peptides exactly, honoring each
  modification's `max_count` and `max_total_count`. It previously ignored per-modification
  caps, overestimated PTM-library searches and could refuse a database that would fit.
- diaPASEF files are read as quadrupole-window spectra again, honoring `bruker_config.ms2`
  splitting. Beta 2 to Beta 9 silently used timsrust 0.6's precursor-anchored reader, which
  ignored these settings. diaPASEF identification counts will change. Each MS2 frame now gives
  one spectrum per isolation window (split by `frame_splitting_params`), with the window center
  as the precursor m/z, as in upstream Sage with timsrust 0.4. DDA and other inputs are
  unchanged. On the E. coli diaPASEF run (PXD070049, wide-window chimeric search) the default
  finds 3,897 peptides in 18 s and 5.8 GB, against 8,087 in 12 min 50 s and 16.6 GB before:

  | `frame_splitting_params`, `centroiding_window` | Peptides at 1% | Time | Peak memory |
  |---|---|---|---|
  | Beta 2 to Beta 9 (precursor-anchored, settings ignored) | 8,087 | 12 min 50 s | 16.6 GB |
  | `Even` 1, 1 (default) | 3,897 | 18 s | 5.8 GB |
  | `Even` 1, 3 | 4,195 | 18 s | 5.0 GB |
  | `Even` 2, 1 | 4,477 | 30 s | 7.1 GB |
  | `Even` 4, 1 | 5,296 | 53 s | 8.4 GB |
  | `Even` 4, 3 | 5,546 | 55 s | 7.3 GB |
  | `Even` 4, 5 | 5,572 | 56 s | 6.7 GB |
  | `Even` 8, 1 | 6,038 | 1 min 41 s | 9.8 GB |
  | `Even` 8, 3 | 6,092 | 1 min 43 s | 8.6 GB |
  | `UniformMobility` [0.05, 0.025], 1 | 6,359 | 1 min 54 s | 10.2 GB |
  | `UniformMobility` [0.05, 0.025], 3 | 6,386 | 1 min 54 s | 8.9 GB |

### Documentation
- DOCS.md has a recipe for searching DSSO and DSBU monolinks (hydrolyzed, amidated and Tris
  forms) as mass offsets with optional stub neutral losses. It also covers the amidated vs
  hydrolyzed isotope-error trap.

## [v0.1.0-beta.9] - 2026-09-25

### Added
- `"z_dot"` ion kind (aliases `"zdot"`, `"z."`): the radical z• ion (z + 1.007825 Da) produced by
  ETD and EThcD. The existing `"z"` kind is the even-electron z ion (y − NH3). Parquet and
  spectral-library outputs label it `z_dot`; library annotations use `z.`.
- `mass_recalibration` (`"off"` by default; `"static"`, `"linear"`, or `"auto"`) corrects
  precursor and fragment m/z during the search. A sampled discovery search of each file (up to
  25,000 MS2 spectra, stratified by acquisition group so interleaved scan cycles do not alias
  with the sampling stride) selects rank-1 target PSMs at 1% Poisson q-value computed within
  each acquisition group, fits a per-file precursor model on the union of those PSMs and a
  fragment model per group on its own PSMs, each on a deterministic fit split, and accepts a static offset, a linear RT and/or m/z term, or a
  smooth additive curve (`auto` only, at most five intervals) only when it improves held-out
  residuals without worsening any RT or m/z tercile. The file is then searched again with
  corrected masses for targets and decoys alike, and the post-search mass-error feature
  alignment is fitted on what the correction leaves. `precursor_ppm`, `fragment_ppm`, and
  `expmass` stay raw, `calibrated_*_ppm` report residuals, and `run-summary.json` records
  the chosen model, candidate scores, and residual bins per file under
  `models.mass_recalibration`.
- Spectra now carry an acquisition group (MS2 mass analyzer and activation) read from Thermo
  filter strings, mzML or mzMLb instrument configurations and activation terms, or fixed as TOF/CID
  for Bruker TDF. The Astral analyzer is read from the `ASTMS` filter or from mzML
  `MS:1003379`, as msconvert and ThermoRawFileParser write it. Activations are HCD, CID, ETD, EThcD, and ETciD (`etcid`, ETD with
  supplemental CID, kept apart from ETD). `mass_recalibration` selects fragment models
  separately per group, never corrects ion-trap groups, and leaves groups with too few PSMs
  uncorrected; the run summary
  lists each group's model.

### Changed
- Nonlinear retention-time alignment is the default. When `retention_time_alignment` is not
  set, RT prediction and LFQ align runs with a robust affine fit followed by a monotone
  piecewise-linear warp; runs with fewer than 16 shared landmarks fall back to the robust
  affine fit, and single-file searches are unchanged. Set `"retention_time_alignment":
  "linear"` for the previous ordinary least-squares alignment, which reproduces earlier
  results byte for byte. On five PXD028735 LFQ files, LFQ precursors at 1% q-value rose from
  24,038 to 31,418 and those quantified in all five files from 23,055 to 30,828; the spread of
  human log2(A/B) ratios (MAD) fell from 0.213 to 0.191, and the median cross-run aligned-RT
  residual fell from 0.128 to 0.077 min. PSMs, peptides, and proteins at 1% FDR changed by
  less than 0.1% (312,533 to 312,487 PSMs), and runtime was unchanged within noise.
  `run-summary.json` already records the method, and `results.json` now records it too when
  it was left unset; the run-summary schema stays at version 9.
- The retention-time and ion-mobility models are fit on standardized features with a fixed,
  tiny ridge penalty and a Cholesky solve, replacing Gaussian elimination that retried with a
  growing perturbation. The default feature sets contain exactly redundant columns; fitted
  values no longer depend on how those columns are laid out. Additive PTM offsets keep their
  `ptm_regularization` penalty and use the same Cholesky solve. On benchmark data, predictions
  change by rounding only (a few rare-terminus peptides with physicochemical mobility features
  by up to 0.017), and identification counts are unchanged or within 5 PSMs.

### Fixed
- The vendored `filemanager` (Bruker TDF storage) now uses `arrow`/`parquet` 59, which drop the
  `thrift` crate and its excessive-allocation advisory (thrift < 0.23.0).
- MS2 spectra without a precursor are skipped by the search, the discovery pass, and the
  prefilter spectrum index. Thermo RAW files whose scan events are out of step with their
  trailers can contain MS2 scans without a plausible precursor m/z; the reader already
  reported that they would not be searched, but they were searched and the run aborted with
  `missing MS1 precursor` (also in Beta 8).
- Thermo RAW files whose scan events are out of step with their trailers no longer take
  acquisition groups from those events. Their filter strings belong to other scans, so an
  Orbitrap HCD scan could be labelled ion trap and skipped by fragment recalibration. Such files
  now report every scan as `unknown/unknown`, with a warning, since the trailers do not name
  the analyzer or activation.

## [v0.1.0-beta.8] - 2026-09-24

### Fixed
- Labeled searches no longer panic when a channel has a non-zero base mass and a non-zero
  offset, such as dimethyl labels. The base definition is recovered by identity instead of by
  recomputing its mass in single precision.
- FASTA files containing `X`, `B`, `Z`, or `J` load again, as in upstream Sage. Peptides that
  contain residues without a defined mass are skipped, and one warning reports how many
  proteins contain them. Lowercase letters, digits, and symbols are still rejected.
- LFQ with `mbr: false` quantifies each file against its own identification. Files previously
  shared one retention-time grid whose centre and reference file depended on thread timing, so
  intensities were wrong and changed between runs.
- Protein-group FDR pairs each decoy with the group of the target protein it was reversed
  from. Decoys were never grouped, so no decoy group key matched a target group and picked
  competition reduced to plain target-decoy counting. On five PXD028735 LFQ files, protein
  groups at 1% FDR rose from 7,046 to 7,177; PSM, peptide, and protein results are unchanged.
- Linear regression for the retention-time and mobility models and the kernel density estimate
  for PEP and q-values sum in a fixed order. Repeated runs, including multi-file searches, now
  produce byte-identical results.
- Required neutral losses on mass offsets shift preliminary fragments by the smallest loss,
  matching the fragment index, regardless of the order losses are listed in.
- `mass_shift` and `ambiguity_sequence` exclude the matched isotope error. PSMs at a non-zero
  isotope error previously reported a spurious shift of about 1.003 Da per isotope.
- Ion-mobility residue-class features count the intended residues.
- Thermo RAW MS levels and precursors come from the scan trailers wherever OpenTFRaw's scan
  event contradicts them, as on some Orbitrap Fusion files where events are decoded out of step
  with the scans. Once any scan is contradicted, every scan with a trailer master takes its level
  and precursor from the trailer. Otherwise dependent scans follow their master scan chain, and
  scans without a master keep an MSn event only when it has a plausible precursor, as DIA and
  targeted scans do. The trailer chain uses only "Master Scan Number"; "Master Index", a 0/1 flag
  on QE and LTQ Orbitrap files, is ignored. An SPS-MS3 TMT file
  previously read as 104,433 MS1 scans and 1 MS2 scan; it now matches msconvert (14,239 MS1,
  45,139 MS2, 45,056 MS3), and MS3 scans keep their MS2 parent for reporter ions. MS2 scans
  without a plausible precursor m/z (50-20,000) are reported with a warning and are not
  searched.
- Non-finite peak and precursor m/z values are dropped during spectrum processing, so they no
  longer abort prefiltered searches.
- Calibrated 1/K0 finds `analysis.tdf` for Bruker inputs given as a path inside the `.d`
  directory, such as `analysis.tdf_bin`. Inputs without `analysis.tdf`, such as miniTDF `.ms2`
  directories, fall back to the linear scale with a warning, and `run-summary.json` records the
  scale applied (`mixed` when only some inputs fell back).
- mzML array type, compression, precursor, isolation-window, and noise state are reset for
  every array, precursor, and spectrum, so values no longer leak between them.
- MGF spectra without a title, a valid precursor mass, or finite peaks are skipped with one warning per file
  instead of failing the file. File-level `CHARGE`, `TOL`, and `TOLU` apply to the first
  spectrum, multi-digit charges parse correctly, and an empty `CHARGE=` means unknown charge.
- Spectra that share an ID within a file are annotated and localized against their own peaks
  after FDR, and MS2 TMT reporter ions stay with their own spectrum, instead of failing or
  borrowing another spectrum's features. `TmtQuant` gains an `occurrence` field and
  `serialize_features` takes the repeated-spectrum occurrence map.
- File progress events are emitted once per file; the prefilter and post-FDR rereads no longer
  repeat them.
- The HTML report keeps inputs with the same file name in different directories separate.
- The MCP `query_results` modification filter matches inside bracketed tags of PSM and
  spectral-library sequences (plain residue letters no longer match), and a job that finished
  before a cancellation request is reported as completed.
- `DOCS.md` states the correct `predict_rt` default (true).

### Added
- Motif modification sites. A `motif:` site in a named definition restricts a residue
  modification to a PROSITE-style pattern, with `*` marking the modified residue, for example
  `motif:N*-{P}-[ST]` for N-glycosylation sequons or `motif:R-x(2)-[ST]*`. Motifs are matched
  against each peptide's source protein, so they can extend past the peptide. Shared peptides
  are eligible if any occurrence matches, generated decoys mirror their target's sites, and
  localization only considers matching positions. Motifs work with static, variable,
  mass-offset, and library-restricted definitions. `--preview-before` and `--preview-after`
  supply protein context to `--preview-modifications`. Configurations without motifs produce
  identical results.

### Changed
- Prefiltered searches are 1.06 to 1.40 times faster, with byte-identical results. Spectra read
  by the prefilter are kept for the search instead of being read and processed again, up to the
  prefilter's spectrum index budget. The database memory estimate runs in parallel, and prefilter
  survivors are no longer sorted a second time. On five PXD028735 LFQ files the search took
  105-109 s instead of 133-140 s, and peak memory rose from 6.47 to 6.67 GiB.
- Update timsrust from 0.6.5 to 0.6.6, with the vendored `filemanager` patch rebased on 0.6.6.
  timsrust 0.6.6 changed its uncalibrated scan-to-1/K0 conversion from linear in sqrt(1/K0)
  to linear in 1/K0. The default calibrated scale does not use it. `ion_mobility_scale:
  "linear"` now computes the earlier conversion in Sage Plus and still reproduces Beta 6.
  Spans of the opt-in `UniformMobility` DIA window splitting follow timsrust's new scale.
- Update OpenTFRaw from 1.4.0 to 1.4.1. The fix affects profile spectra only, and Thermo RAW
  search output is unchanged.

## [v0.1.0-beta.7] - 2026-09-23

### Fixed
- Bruker timsTOF ion mobility now applies each frame's `TimsCalibration` model and matches
  the Bruker SDK. timsrust interpolated between the acquisition limits, which differed from
  the calibrated scale by up to 0.054 1/K0 on a PXD070049 run and 0.12 1/K0 on example runs. MS1 peaks are converted before
  centroiding, and DDA precursors use their fractional average scan instead of a truncated one.
  Unsupported calibration models stop the search.

### Added
- `bruker_config.ion_mobility_scale` selects `calibrated` (default) or `linear`, which reproduces
  earlier releases byte for byte. `bruker_config.ms1` and `ms2` may now be omitted. `run-summary.json` reports the scale as `models.ion_mobility_scale` for
  Bruker inputs. The field is optional and the run-summary schema stays at version 9.

### Changed
- Database prefiltering indexes the spectra and streams generated peptides through the
  spectrum index. It no longer builds a fragment index for every database chunk or searches
  every spectrum against each one, and spectra are read once instead of once per chunk.
  Retained peptides, and therefore search results, are unchanged.
- The spectrum index stores each peak once and computes tolerance and mass-offset windows at
  lookup. Wide precursor windows switch to a global peak index by estimated lookup cost.
- When the spectrum index would exceed a quarter of `max_memory_gb` (8 GiB when no limit is
  set), spectra are indexed in batches and the database is streamed once per batch.
  `SAGE_PREFILTER_INDEX_GB` overrides the budget.
- Decoy-pair closure and survivor collection after prefiltering run in parallel.
- The memory preflight no longer budgets a fragment index per prefilter chunk.
- Update DashMap from 5.5.3 to 6.2.1. Searches, LFQ, and cross-run retention alignment produced
  identical results with both versions.

## [v0.1.0-beta.6] - 2026-09-20

### Added
- Named static and variable modification dictionaries with one definition and shared
  limits across explicit site strings. Terminal groups, boundary residues, internal
  residues, and residue-conditioned terminal groups have distinct spellings.
- Configuration migration through `--migrate-modifications` and library-aware
  modification preview with protein accession and one-based peptide coordinates.
- Typed terminal-group localization and version 2 PTM libraries and site reports.
  TSV and Parquet outputs preserve attachment identity alongside protein coordinates.

### Fixed
- Library evidence for a residue cannot license an adjacent terminal-group attachment.
- Localization obeys library-only site restrictions and excludes indistinguishable
  attachment alternatives from reusable libraries.
- Shared site matching covers static application, indexed and mass-offset placement,
  memory estimation, localization, and retention and mobility feature counting.
- Conflicting overlapping static definitions fail validation instead of depending
  on hash-map iteration order.

### Compatibility
- Legacy symbol-keyed configuration remains readable and has an explicit migration path.
  Four-column PTM libraries are read as residue attachments. Legacy terminal evidence
  requires an attachment column, and strict four-column consumers need an update.
- The Beta 5 tag was retained without publication. Beta 6 includes those changes.
- No dependency upgrades are included. Terminal localization remains experimental.

## [v0.1.0-beta.5] - 2026-09-20

### Added
- Internal residue specificity such as `~K` for static, indexed variable, and
  search-time mass-offset modifications. Combine positional keys for the same
  named modification while preserving shared occurrence limits.
- `--preview-modifications PEPTIDE` prints eligible sites, limits, and bounded
  generated variants as JSON. Protein-boundary context and output limits are
  configurable, without loading spectra or writing search outputs.
- A synthetic positional-modification benchmark covers H3K9 at the first peptide
  residue, internal lysines, peptide-terminal and protein-terminal placements,
  and agreement between indexed and mass-offset search.

### Fixed
- Localization retains residue-position restrictions and full modification
  definitions, so equal-mass named modifications are not pooled and other
  modifications remain fixed during relocation.
- Modification placement, memory estimation, and retention and mobility feature
  counting consistently recognize internal residues.

### Changed
- Malformed modification keys now fail configuration loading instead of being
  logged and omitted. Runtime and JSON schema validation enforce the same syntax.

## [v0.1.0-beta.4] - 2026-09-19

### Added
- Variable modifications accept `search_mode`. `"mass_offset"` searches a modification as
  a search-time precursor and fragment offset instead of expanding it into the fragment
  index, placing at most one copy per peptide. Offset candidates compete with ordinary
  candidates in scoring, FDR, quantification, localization, and PTM site libraries, and
  are restricted to library sites under `site_mode: "library"`. Offsets are never combined
  with each other, so cost grows linearly with the number configured while index size and
  database-build memory follow the indexed modifications only. Run summaries report
  `mass_offset_definitions`, `mass_offset_psms`, and `mass_offset_peptidoforms`.
- Label-free quantification records strict MS2 confirmation and experimental per-file
  signal diagnostics (spectral angle, trace cosine, retention-time shift, and an
  uncalibrated ranking score) in new `lfq.v3` and `lfq.v4` Parquet schemas.
- `benchmarks/run_mass_offset.py` runs the mass offset evaluation matrix with recorded
  executable, configuration, input, and output identities.

### Security
- Update `rustls` to 0.23.45, resolving RUSTSEC-2026-0285, where TLS 1.3 handshake
  messages were accepted across encryption level boundaries.

### Changed
- Peptide and protein confidence fall back to count-based target-decoy q-values when the
  kernel density model is underdetermined or returns a non-finite posterior. Precursor
  q-values use the same tie-preserving counter.
- PTM localization reports no confidence for a modification whose best target arrangements
  score equally, instead of accepting one arbitrary site. Those arrangements remain in the
  false-localization-rate competition population.

## [v0.1.0-beta.3] - 2026-09-10

### Fixed
- API and MCP searches honor the configured file batch size and explicit request overrides.
- Gzip outputs finish their compression stream before returning success.
- Concurrent event output preserves sequence and elapsed-time order. Active MCP readers defer incomplete trailing records.
- Logical validation rejects unsupported percentage precursor tolerances and invalid numeric model settings before searching.
- Cancellation is checked at postprocessing and completion boundaries. MCP job records are replaced atomically.
- Mass-alignment summaries report actual per-file fits and skipped fits.

### Added
- Run-summary schema 9 records warnings, effective worker count, build feature selection, and explicitly labeled input metadata identity.
- Verified benchmark stage manifests, complete experiment checks, and typed run comparisons.
- Minimal-feature and benchmark tests in CI, macOS and Windows worker smoke tests, and scheduled dependency auditing.

### Changed
- Local output directories containing Sage artifacts require `--overwrite` or `"overwrite": true`. Explicit overwrite removes known Sage artifacts while preserving unrelated files. Use a separate directory for each concurrent run and a fresh prefix for remote outputs.
- Updated patched dependencies for crossbeam-epoch, h2, anyhow, memmap2, and direct quick-xml usage. Updated timsrust to 0.6.5 and chacha20 to 0.10.2. A pinned, licensed filemanager compatibility patch uses object_store 0.14.1 to remove the remaining vulnerable XML dependency.
- Consolidated maintenance updates for anyhow 1.0.104, clap 4.6.1, itoa 1.0.18, and schemars 1.2.2. Coverage artifact uploads now use the same pinned upload-artifact v7.0.1 as release packaging. DashMap's major upgrade remains deferred for separate validation.
- mzML binary arrays containing XML entity references now fail explicitly. Literal base64 arrays remain supported.

### Validation scope
- Representative HEK searches and a bounded 20-seed entrapment comparison preserve identification outcomes. This is regression evidence on one dataset and a reduced FASTA, not broad scientific calibration. Expanded independent-study validation remains planned. See `benchmarks/archive/HARDENING_RESULTS.md` and `benchmarks/archive/BETA3_RELEASE.md` for evidence and release status.

## [v0.1.0-beta.2] - 2026-08-28

### Added
- Standard builds and release binaries now read local mzMLb files.
- mzML parsing now resolves referenceable parameter groups used for shared spectrum and instrument metadata.
- Canonical PSM Parquet output now includes typed protein occurrences with one-based inclusive start and end positions plus flanking residues.
- LFQ can disable match-between-runs with `quant.lfq_settings.mbr`, and ion-mobility model fitting can be disabled independently with `ion_mobility_model.enabled`.
- A committed JSON configuration schema supports editor completion, static validation, and export with `sage --write-config-schema`.
- Searches now warn when no decoys are available for false-discovery-rate estimation.

### Changed
- **Breaking:** `Peptide::modifications` now uses `CompactModifications` instead of a dense `Vec<f32>`, and applied metadata is exposed through `Peptide::applied_modifications()`. Use `CompactModifications::from_dense`, `from_sparse`, or `from_applied` when constructing peptides directly.
- **Breaking:** Target peptide sequences now use immutable spans into shared protein storage. Generated decoys and pre-digested TSV peptides retain owned storage. Sequence equality, ordering, and hashing remain content-based.
- Peptide modifications now use two-byte position and definition IDs, modification definitions are shared across the database, and common single-protein mappings remain inline.
- The preliminary fragment index now stores lossless six-byte records. Exact floating-point mass prefixes are shared across bounded search buckets, and `database.bucket_size` remains the maximum number of fragment records in one bucket.
- Linux GNU libc builds return unused database-construction pages to the operating system before searching.
- Replaced MS2 deconvolution with averagine-scored isotope envelopes. Mass tolerance, charge ceiling, envelope length, isotope score, and intensity-ratio tolerance are configurable. Scored envelopes assign peaks exclusively and preserve charge confidence for charge-aware fragment matching. Boolean `deisotope` settings remain supported, with `true` selecting the scored defaults. mzML and mzMLb fragment charge arrays now constrain envelope assignment and flow into charge-aware matching.
- Clarified that Bioconda installs upstream Sage rather than Sage Plus.
- Added low-noise monthly dependency checks for Cargo and GitHub Actions.
- Removed the experimental bitmap preliminary search path and its configuration options.
- Updated network, compression, Parquet, Bruker, logging, and reporting dependencies to patched releases.
- Pinned CI actions to immutable commits and added dependency review for new pull requests.

### Removed
- Removed the experimental DDA spectral-library search mode. Empirical spectral-library export in Sage Parquet and PSI mzSpecLib formats remains supported.

### Fixed
- Release archives now build HDF5 and mzMLb support natively on each CPU architecture, including
  static musl builds inside matching official Rust Alpine containers and CMake 4 compatibility for
  bundled native libraries. macOS release builds also bypass an obsolete zlib 1.2.11 compatibility
  macro that conflicts with Xcode 16.3 and newer.
- Database prefiltering now filters targets and paired decoys together, preserves label-channel partners, and uses deterministic score ties. Prefiltered and full searches therefore use the same competition and FDR model.
- LFQ mass lookup now derives its coarse search margin from configured precursor ranges, avoiding missed matches at wider tolerances. Mobility boundaries remain inclusive and configuration-driven.
- Updated Bruker TDF parsing for the current `timsrust` API without dropping existing processing configuration.

## [v0.1.0-beta.1] - 2026-08-25

### Added
- **Library calibration and quantification:** Library search supports isotope-error windows, matched-fragment export, per-file precursor and fragment calibration, RT and mobility alignment, LFQ, and TMT.
- **Library rescoring:** A regularized target-decoy model combines spectral angle, explained intensity, isotope, mass-error, RT, and mobility evidence. Small searches fall back safely to spectral-angle scoring and emit a structured warning.
- **Consensus library generation:** Combine supporting PSMs with median RT, mobility, and normalized fragment intensities. Minimum PSM support and fragment frequency are configurable.
- **Modification-defined label channels:** Structured static and variable modifications can define coherent `channel_offsets` for SILAC, dimethyl, and custom precursor labels.
- **Channel-aware LFQ and outputs:** Identified channels seed exact-mass partner extraction and reference ratios. Version 2 results, LFQ, and spectral-library schemas preserve channel and label-group metadata through export.
- **MCP worker isolation:** Searches run in dedicated processes. Panics, signals, and memory-limit exits fail only the affected job, while cancellation escalates from a cooperative request to worker termination.
- **Library FDR validation:** Added a held-out and entrapment validation guide, a reporting script, and warnings when query files overlap library source files.

### Changed
- **Breaking:** Replaced `database.labels` with `channel_offsets` on structured static and variable modifications. Placement controls occupancy, while channel offsets define coherent precursor states.
- Pre-digested peptide TSV input now receives configured static, variable, and channel-aware modifications like FASTA-derived peptides.
- Embedded runner jobs now report memory-limit failures through cancellation and structured events. CLI and MCP worker processes retain exit-code 137 protection.
- Moved unit tests out of production modules and added an 80% workspace line-coverage requirement in CI.

### Fixed
- Assign equal-score PSMs as one FDR threshold group and use deterministic feature ordering for repeatable PSM identifiers and library selection.
- Preserve site-specific modification names in ambiguity annotations when labels share a mass, and serialize LFQ rows deterministically.
- Reject nonfinite, negative, or out-of-range LFQ tolerances and thresholds instead of silently normalizing them.
- Stop searches on empty, unreadable, or malformed spectrum files and emit a structured `file_failed` event. MGF errors now identify invalid fields, missing markers, and line numbers.
- Skip unavailable HTML QC plots and nonfinite plot values instead of failing report generation.
- Skip invalid historical MCP job records during server startup and report invalid local output URLs directly.
- Use portable release-version checks that do not require `ripgrep`.

### Earlier additions
- Additive protein-specific cleavage-site TSV or Parquet input with optional FASTA sequence-context validation.
- Optional `max_memory_gb` and `min_free_memory_gb` safeguards that preflight unmodified peptides, variable-modification expansion, and fragment indexes, then monitor the running process to stop Sage before configured limits are crossed.
- A top-level `batch_size` configuration option; the existing `--batch-size` command-line option takes precedence.
- **Pre-digested peptide file input** (`database.peptides`): supply a TSV of peptide sequences instead of (or in addition to) a FASTA file.
  - TSV must have a header row with a required `sequence` column; optional `protein` and `decoy` columns are also supported.
  - Ordinary variable and static modifications are not applied from config. Precursor label channels are applied when configured.
  - Decoys are still generated automatically by reversal when `generate_decoys: true`.
- If both `database.fasta` and `database.peptides` are provided, peptides from both sources are merged and deduplicated before building the index.
- Supports cloud paths (S3, GCS) via the same mechanism as FASTA loading.
- Per-modification occurrence limits using `{"mass": <mass>, "max_count": <limit>}` entries in `database.variable_mods`; existing bare-mass entries remain supported.
- `database.max_combinations` to cap the number of peptide variants (including the unmodified form) generated from variable modifications, preferring variants with fewer modifications.
- Optional names for structured static and variable modifications; named modifications are preserved on exact peptide sites and rendered in peptide output.
- Neutral-loss fragment variants for structured modifications, with `neutral_loss_mode` controlling whether retained fragments are optional or suppressed.
- Neutral-loss annotations in matched-fragment TSV and Parquet output.
- Deterministic empirical spectral-library generation from FDR-filtered target PSMs, with
  canonical long-form Parquet and PSI mzSpecLib text output.

### Earlier changes
- **Breaking:** Parquet is now the canonical analytical output. Sage no longer emits TSV variants of PSM, LFQ, matched-fragment, or PTM-site result tables, and the `--parquet` option has been removed. Purpose-specific `.pin`, JSON, HTML, and PTM-library interchange outputs are unchanged.
- LFQ remains a separate long-form `lfq.parquet`. Missing integrated signals are encoded as Parquet nulls instead of zero; each precursor/file row now includes `ms2_confirmed`, plus the LFQ peak `score` and `spectral_angle`.
- MCP result queries now scan canonical Parquet result files and return typed JSON values.
- PSM and matched-fragment Parquet output now share `output_filter.psm_q_value` (default `0.1`), an inclusive spectrum-level q-value cutoff. The effective cutoff is embedded in both files' Parquet metadata; setting it to `1.0` retains all scored PSMs.
- Matched-fragment details are now reconstructed only for retained PSMs in a batched post-FDR MS2 pass. This removes fragment-detail allocation from candidate scoring, preserves rank-ordered chimera peak removal, and shares spectrum rereads with PTM localization when both are enabled.

The entries below predate independent Sage Plus versioning and are retained from upstream Sage.

## [v0.15.0]
### Added
- Memory guard: a background watchdog that terminates Sage cleanly (exit 137) before it can exhaust system RAM and freeze the host, rather than letting the OS OOM-killer or swap-thrash take over. Aborts if Sage's resident memory exceeds a ceiling (default 90% of total RAM) or if system available memory falls below a safety floor. Configurable via `--max-memory <GiB>` / `SAGE_MAX_MEMORY_GB`; `--max-memory 0` disables it. Polls from a single thread with no allocation-hot-path overhead.
- `database.max_peff_variable_mods`: an optional, independent per-peptide budget for PEFF/positional modifications. When unset, PEFF mods continue to share the `max_variable_mods` budget with global variable mods (no behavior change); when set, the two pools get independent budgets, so a peptide may carry up to `max_variable_mods` global mods *and* up to `max_peff_variable_mods` PEFF-annotated mods simultaneously (e.g. cap global mods at 1 while allowing 3 PEFF mods).
- Sequence-ambiguity annotation, computed natively for every search (a port of the standalone SagePeptideAmbiguityAnnotator tool). Two new columns are added to `results.sage.tsv`/`.parquet`: `ambiguity_sequence`, the peptide string with residue runs lacking flanking fragment-ion evidence wrapped in `(?...)` and any residual precursor mass shift placed (`[+mass]` localized, `(...)[+mass]` regional, or leading `{+mass}` labile); and `mass_shift`, the residual `expmass - calcmass` (0.0 within `mass_shift_ppm`). The threshold for deciding a real shift is configurable via the top-level `mass_shift_ppm` parameter (default: 50.0), independent of `precursor_tol`.
- PTM site localization (`ptm_localization` setting / `--localize` flag). After spectrum FDR assignment, each passing target PSM carrying a variable modification is re-scored across candidate sites using site-determining ions. Balanced impossible-site decoy competition provides arrangement-level localization q-values, filtered by `ptm_localization.localization_q_value` (default: 0.01), alongside AScore-style deltas and per-site probabilities. Keeping localization out of the main scoring hot path avoids work on rejected PSMs. Site reports are written in the selected TSV or Parquet format.
- IDPicker-based protein grouping with picked group FDR control (`protein_grouping` setting, enabled by default). Proteins are grouped using a bipartite graph greedy set cover approach, and protein group-level q-values are reported via target-decoy competition. New output columns: `protein_groups`, `num_protein_groups`, `protein_group_q`.
- `protein_grouping_peptide_fdr` parameter to control the peptide FDR threshold used for confident peptides during protein grouping (default: 0.01)
- Initial support for LFQ on data with ion mobility.
- Speedup on the generation of databases when large number of peptides are redundant.
- Database splitting and prefiltering to reduce memory usage (`database.prefilter`, `database.prefilter_chunk_size`, and `database.prefilter_low_memory` settings)
- Per-modification occurrence limits using `{"mass": <mass>, "max_count": <limit>}` entries in `database.variable_mods`; existing bare-mass entries remain supported.
- `database.max_combinations` to cap the number of peptide variants (including the unmodified form) generated from variable modifications, preferring variants with fewer modifications.
- Initial support for searching diaPASEF data
- `override_precursor_charge` setting that forces multiple charge states to be searched
- Cross-cloud storage support: Replaced AWS SDK with the `object_store` crate. Sage now natively supports reading/writing from Amazon S3, Google Cloud Storage, and Azure Blob Storage using `s3://`, `gs://`, and `az://` URL schemes.
- HTML QC report generation (`--write-report`)
- `lfq_settings.peptide_q_value` parameter for controlling which peptides are quantified
- Stack size configuration for Rayon threads
- Allow zero or multiple amino-acids as cleavage restrictions
- CITATION.cff file

### Fixed
- Use neutral NH3 mass in c, x, and non-radical z fragment calculations.
- Handle negative mass errors for .pin files
- Extract precursor m/z from 'isolation window target m/z' if missing
- Selected ion m/z of 0.0 was overwriting precursor.mz
- C/N-term mixup in modification handling
- Bruker `.tdf` filename handling (use parent directory name)
- Performance optimizations on prefiltering
- Picked protein FDR now correctly uses only proteotypic peptides for competition
- Fixed bug in MS1 picked-precursor FDR where target and decoy q-values were not distinguished when assigning them to peaks
- Fixed bug in candidate score ordering that could retain lower-scoring peptide matches during prefiltering
- Track charges on deisotoped ions to correctly report fragment charges and m/z in matched fragment annotations

### Breaking Changes
- Variable modifications must be specified as lists (e.g. `[15.9949]`), rather than single values (e.g. `15.9949`)
- `precursor_ppm` field reports the non-absoluted average mass error, rather than the absoluted average mass error.
- Don't deisotope reporter ion regions if MS2-based TMT/iTRAQ is used
- Removed `fragment_min_mz` and `fragment_max_mz` parameters. These were decreasing the accuracy of preliminary scoring estimation when attempting to annotate multiply-charged, high-m/z ions.
- `sage-cloudpath` no longer exposes the `CloudPath` type. All paths are represented as URLs (`url::Url`). Local paths are converted to `file://` URLs internally.

## [v0.14.7]
### Added
- Added columns missing from parquet output: `semi_enzymatic` and `missed_cleavages`
### Changed
- Fixed ion mobility parsing from some mzMLs
- MGF paths were being lowercased prior to parsing

## [v0.14.6]
### Added
- Support for MGF files
- Support for writing ion mobility measurements to output files: `ion_mobility`, `predicted_mobility`, `delta_mobility` added to primary tsv and parquet reports. Ion mobility is predicted in a similar manner to RT, using a linear model trained on the data from the search.

## [v0.14.5]
### Added
- Support for semi-enzymatic digests (`database.enzyme.semi_enzymatic` parameter)
- Ability to directly export matched fragment ions (e.g. for spectral library or rescoring) with the `--annotate-matches` CLI option. This is compatible with the `--parquet` CLI option as well. Annotations will be written to `matched_fragments.sage.tsv` or `matched_fragments.sage.parquet`
- Sage sends basic telemetry data (version of Sage, run time, OS, # of CPU cores, # of peptides in database, whether LFQ is used) to a remote server. No information about your actual data is sent - e.g. identifications, quantities, organism, or modifications are NOT tracked or reported.  This data will be used to help focus efforts on improving Sage and figuring which features are most used. Please take a look at `crates/sage-cli/src/telemetry.rs` to see exactly what is sent! You can disable sending telemetry data  by using the `--disable-telemetry-i-dont-want-to-improve-sage` CLI flag.
### Changed
- Modified visibility on some crate internals to support the [sagepy project](https://github.com/theGreatHerrLebert/sagepy)
- Added `psm_id` field to various output files to match the new `--annotate-matches` option.
### Removed
- Removed the `ms1_intensity` field from CSV output, since it is essentially useless


## [v0.14.4]
### Added
- **Unstable feature**: Preliminary support for reading Bruker .d folders (ddaPASEF; no MS1/LFQ support yet)
### Changed
- Retention times are converted to minutes
### Fixed
- Fixed bug where charge state 1 would never be searched

## [v0.14.3]
### Fixed
- Hotfix for bug in parquet LFQ writer

## [v0.14.2]
### Added
- `quant.lfq_settings.combine_charge_state` boolean option. By default this is set to `true`, and LFQ is performed on the peptide-level, where all charge states are treated as the same precursor. Setting this to `false` performs LFQ on the peptide-charge-level, where each charge state will be treated separately.
### Changed
- Percolator output format now contains the integer-valued charge state encoded in the `z=other` column, if the charge state is outside the range 2-6 (e.g. a value of 7 will appear in the `z=other` column, rather than it being one-hot encoded)
- LFQ uses the the charge state range from the `precursor_charge` configuration option for tracing MS1 peaks

## [v0.14.1]
### Added
- Added additional output showing search progress if `SAGE_LOG=trace` environment variable is set
- Added additional warnings about precursor tolerances
- Added configuration option `precursor_charge` to make it explicit what charge states are being searched in the case where the mzML does not contain charge state information, or where `wide_window` is turned on.
### Changed
- Added a warning message if variable modifications are specified as single values (e.g. `15.9949`) instead of lists of values (e.g. `[15.9949]`). By v0.15 this will become a hard error and will not parse, to simply some of the internal logic.

## [v0.14.0]
### Added
- Support for parquet file format output. Search results and reporter ion quantification will be written to one file (`results.sage.parquet`) and label-free quant will be written to another (`lfq.parquet`). Parquet files tend to be significantly smaller than TSV files, faster to parse, and are compatible with a variety of distributed SQL engines.
### Changed
- Implement heapselect algorithm for faster sorting of candidate matches (#80). This is a backwards-incompatible change with respect to output - small changes in PSM ranks will be present between v0.13.4 and v0.14.0

## [v0.13.4]
### Fixed
- Bug in mzML parser, where some older specification-compliant mzMLs would not parse. If your mzMLs previously parsed, then there will be no change in behavior. Added a test case

## [v0.13.3]
### Fixed
- Bug in `database.enzyme.restrict` parameter, where `null` values were being overriden with "P" (causing Trypsin/P to behave like Trypsin)

## [v0.13.2]
### Changed
- Subtle change to TMT integration tolerance, and selection of which ion to quantify (most intense). As a result, TMT integration should be more in agreement (if not 100% so) with ProteomeDiscover/FragPipe/etc
- Remove `delta_mass` (precursor ppm) LDA feature - instead, build a delta mass (or ppm) profile using KDE/posterior error calculation code, and use the P(decoy) as a feature for LDA.

## [v0.13.1]
### Changed
- Internal performance and stability improvements for RT prediction & LDA

## [v0.13.0]
### Added
- Better error reporting thanks to @Elendol
- Added support for multiple variable mods for the same amino acid
- Added support for N/C-terminal modifications specific to an individual amino acid

New syntax:
```json
"variable_mods": {
    "M": [15.9949],
    "^Q": -17.026549,
    "^E": -18.010565,
    "[": 42.010565
}
```

Either a single floating point number (-18.0) or a list of floating point numbers ([-18.0, -15.2]) can be supplied as modifications. Support for single values may eventually be phased out to simplify the parser.

### Changed
- Changed "_fdr" columns to "_q" (e.g. "spectrum_q") in "results.sage.tsv" file
- Changed internal data representation of `Peptide` struct to allow for sharing of sequences (using `Arc`) among modified peptides
- Fragment index creation should now be faster

## [0.12.0]
### Added
- Add `wide_window` option to configuration file. This option turns off `precursor_tol`, instead using the isolation window written in the mzML file.
### Changed
- Changed internal calculation of precursor tolerances when searching with `isotope_errors`. The new version should be more accurate. This change also enables a significant boost to search speed for open searches.

## [0.11.2]
### Added
- Add rank & charge features to LDA
### Changed
- One-hot encode charge state information for percolator `.pin` files
- Change PSMId -> SpecId for Mokapot compatibility with `.pin` files

## [0.11.1]
### Added
- Support for additional fragment ion types, via the "database.ion_kinds" configuration option. Valid values are "a", "b", "c", "x", "y", "z"
### Changed
- Sort protein names alphanumerically for each peptide entry. This should enhance stability across runs, and fixes a bug with picked-protein group FDR
- Fix another bug where picked-FDR approaches assume internal decoy generation

### Changed
- Modify order of operations during deisotoping. Deisotoped peaks can contribute intensity to only 1 parent peak now, rather than potentially multiple parent peaks

## [0.11.0]
### Added
- Support for percolator output files (`--write-pin` CLI flag)
- Support for modifying file batch size (`--batch-size N` CLI flag)
- Add `delta_best` feature, which reports the delta hyperscore from the best match to current ranked PSM
- Add Sage version to `results.json` files

### Changed
- Breaking changes to `quant` section of the configuration file format
- Rename `delta_hyperscore` to `delta_next`
- Altered internal scoring algorithm. Rather than consider all MS2 peaks within a m/z tolerance window to be matches to a theoretical spectrum, consider only the closest peak. This should increase the accuracy of # of matched peaks, and subsequent scores
- Overhaul of chimeric scoring, `report_psms` can now be used to search for multiple chimeric spectra
- Completely overhauled the LFQ algorithm: added match-between runs, peak scoring using normalized spectral angle relative to theoretical isotopic envelope, target decoy scoring of MS1 integration
- Fixed bug in picked-peptide FDR that could lead to liberal FDR
- Fixed bug in picked-protein FDR that could lead to conservative FDR
- Fixed bug where using variable protein terminal (e.g. protein N-terminal acetylation) modifications could cause some determinism. This also improves the accuracy of peptide => protein assignment. Unfortunately this fix has performance implications, causing creation of the fragment index to take up to ~2x as long.

### Removed
- Remove `no-parallel` CLI flag, and `parallel` configuration file entry

## [0.10.0]
### Added
- Retention times are now globally aligned across files
- RT prediction is then performed on all files at once (on aligned RTs), rather than one file at a time - previously, there were many instances where some files in a search could not have RTs predicted, decreasing the effectiveness of delta_rt as a feature for LDA.

### Changed
- Peptide sequences within a protein are now deduplicated - previously, repeated peptides would be called multiple times for the same protein (e.g. num_proteins > 1 even if the peptide was unique)

## [0.9.4]
### Changed
- Fix issues with RT prediction (and occasionally LDA) that arise from 0's being present on the diagonals of the covariance matrix (small amount of regularization added)

## [0.9.3]
### Added
- Allow users to set minimum number of matched b+y ions for reporting PSMs (`min_matched_peaks`)

### Changed
- Internal code for calculating factorials

## [0.9.2]
### Added
- Added option for TMT signal/noise quantification, if noise values are present in mzML

## [0.9.1]
### Changed
- FASTA file path, JSON configuration file can now be specified as "s3://" paths, allowing Sage to run completely disk-free

## [0.9.0]
### Added
- Support for non-specific digests, N-terminal enzymatic digestion

## [0.8.1]
### Added
- `quant.tmt_level` configuration option to enable MS2 (or MSn) isobaric quantification

## [0.8.0]
### Added
- Support for protein N-terminal ('['), C-terminal (']') as well as peptide C-terminal ('$') modifications
- Support for k-combinations of variable modifications. This can be specified with the `database.max_variable_mods` parameter

## [0.7.1] - 2022-11-04
### Changed
- Fix bug with in silico digest: Logic around overwriting decoys with target sequences was incorrect peptides shared between targets/decoys were being annotated as decoy peptides but assigned to non-decoy proteins. We now make sure that they are assigned to non-decoy proteins and also annotated as target sequences.

## [0.7.0] - 2022-11-03
### Added
- Add support for user-specified enzymes to JSON file.  `database.enzyme.sites` and `database.enzyme.restrict` are limited to valid amino acids
- Sage can now search MS2 spectra without annotated precursor charge states. Default behavior is to search with z=2, z=3, z=4, and then merge the PSMs for scoring

### Changed
- Configuration file schema changed. `peptide_min_len`, `peptide_max_len`, `missed_cleavages` are now specified under `database.enzyme` in the JSON file
- Internal behavior of Sage was changed to enable deterministic searching
- Docker file changed from Alpine to Debian


## [0.6.0] - 2022-11-01
### Added
- Changelog
- `rank` column added to output file
- `database.generate_decoys` parameter, which turns off internal decoy generation. This enables the use of FASTA databases for SearchGUI/PeptideShaker

### Changed
- Base ProForma v2 notation is used for peptide modifications, i.e. "\[+304.2071\]-PEPTIDEM\[+15.9949\]AAC\[+57.0214\]H"
- `scannr` column now contains the full nativeID/spectrum title from the mzML file, i.e. "controllerType=0 controllerNumber=1 scan=30069"
- `discriminant_score` column renamed to `sage_discriminant_score` for PeptideShaker recognition
- `database.decoy_prefix` JSON option changed to `database.decoy_tag`. This allows decoy tagging to occur anywhere within the accession: "sp|P01234_REVERSED|HUMAN"
- Output file renamed:  `results.pin` to `results.sage.tsv`
- Output file renamed: `quant.csv` to `quant.tsv`
- Rename `pin_paths` to `output_paths` in results.json file


## [0.5.1] - 2022-10-31
### Added
- Support for selenocysteine and pyrrolysine amino acids

## [0.5.0] - 2022-10-28
### Added
- Ability to directly read/write files from AWS S3

### Changed
- Processing files in parallel processes them in batches of `num_cpus / 2` to avoid memory issues
- Fixed bug where `protein_fdr` was erroneously assigned to `peptide_fdr` output field
- Additional parallelization for assignment of PEP, FDR, writing output files

## [0.4.0] - 2022-10-18
### Added
- Label free quantification can be enabled by turning on `quant.lfq` JSON parameter 
- Commmand line arguments can be used to override configuration file

## [0.3.1] - 2022-10-06
### Added
- Workflow contributions from [@wfondrie](https://github.com/wfondrie).

### Changed
- Don't parse empty MS2 spectra

## [0.3.0] - 2015-09-15
### Added
- Retention time prediction
- Ability to filter low-number b/y-ions for faster preliminary scoring (`database.min_ion_index` option)
- Ability to toggle retention time prediction (`predict_rt`)
