use crate::memory::MemoryLimits;
use anyhow::{ensure, Context};
use clap::ArgMatches;
use sage_cloudpath::tdf::BrukerProcessingConfig;
use sage_cloudpath::vendor::VendorConfig;
use sage_cloudpath::Url;
use sage_core::scoring::ScoreType;
use sage_core::{
    database::{Builder, Parameters},
    diagnostic::{DiagnosticIon, DiagnosticIonsConfig},
    immonium::{ImmoniumConfig, ImmoniumSettings},
    in_source::{InSourceConfig, InSourceSettings},
    lfq::LfqSettings,
    mass::Tolerance,
    mass_recalibration::MassRecalibrationMode,
    ml::mobility_model::IonMobilitySettings,
    ml::retention_alignment::AlignmentMethod,
    ml::retention_model::RetentionTimeSettings,
    spectral_library::SpectralLibrarySettings,
    spectrum::{DeisotopeConfig, DeisotopeSettings},
    tmt::Isobaric,
};
use sage_dia::DiaSettings;
use serde::{Deserialize, Serialize};

#[derive(Serialize, Deserialize, Clone, Copy, Debug, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct PtmLocalizationSettings {
    /// Compute PTM site localization and write site-level reports.
    pub enabled: bool,
    /// Identification q-value cutoff for PSMs included in PTM site reports.
    #[serde(alias = "q_value")]
    #[schemars(range(min = 0.0, max = 1.0))]
    pub psm_q_value: f32,
    /// Arrangement-level false-localization-rate q-value cutoff.
    #[schemars(range(min = 0.0, max = 1.0))]
    pub localization_q_value: f32,
    /// Fewest matched separating ions (fragments whose mass differs between the
    /// best and runner-up arrangements) by which the best arrangement must win
    /// to enter the false-localization-rate competition. Localizations below
    /// the margin keep q-value 1. Use 0 to let tied arrangements compete, 2 for
    /// fewer localizations with fewer wrong sites.
    pub min_separating_margin: u32,
}

impl Default for PtmLocalizationSettings {
    fn default() -> Self {
        Self {
            enabled: false,
            psm_q_value: 0.01,
            localization_q_value: 0.01,
            min_separating_margin: sage_core::ptm::DEFAULT_MIN_SEPARATING_MARGIN,
        }
    }
}

/// The default of [`Search::polymer_check`], which is not serialized.
fn polymer_check_is_default(polymer_check: &bool) -> bool {
    *polymer_check
}

#[derive(Serialize, Clone)]
/// Actual search parameters - may include overrides or default values not set by user
pub struct Search {
    pub version: String,
    pub database: Parameters,
    pub quant: QuantSettings,
    pub precursor_tol: Tolerance,
    pub fragment_tol: Tolerance,
    pub precursor_charge: (u8, u8),
    pub override_precursor_charge: bool,
    pub isotope_errors: (i8, i8),
    pub deisotope: DeisotopeSettings,
    pub chimera: bool,
    pub wide_window: bool,
    pub min_peaks: usize,
    pub max_peaks: usize,
    pub max_fragment_charge: Option<u8>,
    pub min_matched_peaks: u16,
    pub report_psms: usize,
    pub output_filter: OutputFilter,
    pub predict_rt: bool,
    pub retention_time_model: RetentionTimeSettings,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub retention_time_alignment: Option<AlignmentMethod>,
    pub ion_mobility_model: IonMobilitySettings,
    pub mzml_paths: Vec<Url>,
    pub output_paths: Vec<Url>,
    pub bruker_config: BrukerProcessingConfig,
    /// Vendor-format reading; omitted when the configuration does not set it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vendor_config: Option<VendorConfig>,
    pub protein_grouping: bool,
    pub protein_grouping_peptide_fdr: f32,
    /// Maximum resident memory Sage may use, in GiB. `None` or zero disables the limit.
    pub max_memory_gb: Option<f64>,
    /// Number of input files to load and search at once.
    pub batch_size: usize,
    /// Configured Rayon worker threads; omitted when unset (all cores, or
    /// `RAYON_NUM_THREADS`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub threads: Option<usize>,

    pub ptm_localization: PtmLocalizationSettings,
    pub spectral_library: SpectralLibrarySettings,

    /// ppm threshold below which a precursor delta mass is treated as no shift
    /// for sequence-ambiguity annotation (`ambiguity_sequence` / `mass_shift`)
    pub mass_shift_ppm: f32,

    /// Search-time precursor and fragment mass recalibration.
    pub mass_recalibration: MassRecalibrationMode,

    /// Diagnostic ions searched in raw MS2 spectra; omitted when off.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub diagnostic_ions: Option<Vec<DiagnosticIon>>,

    /// Per-PSM immonium-ion evidence; omitted when off.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub immonium: Option<ImmoniumSettings>,

    /// In-source fragmentation and neutral-loss annotation; omitted when off.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub in_source: Option<InSourceSettings>,

    /// Scan MS1 spectra for polymer contamination. The only quality control
    /// that reads MS1 peaks.
    ///
    /// Serialized only when it is off, so the configuration recorded in a
    /// default run's output provenance is the one earlier versions recorded:
    /// an absent key means the check ran, as it always has.
    #[serde(skip_serializing_if = "polymer_check_is_default")]
    pub polymer_check: bool,

    #[serde(skip_serializing)]
    pub output_directory: Url,

    #[serde(skip_serializing)]
    pub write_pin: bool,

    #[serde(skip_serializing)]
    pub write_report: bool,

    /// Write `findings.json` and the `findings` block of `run-summary.json`.
    /// Not serialized, so `results.json` and the recorded configuration are
    /// what they were before findings existed.
    #[serde(skip_serializing)]
    pub findings: bool,

    #[serde(skip_serializing)]
    pub annotate_matches: bool,

    /// Hash every local spectrum file (SHA-256) into the output provenance.
    pub record_input_hashes: bool,

    pub score_type: ScoreType,

    /// DIA search mode; omitted from results.json when off.
    #[serde(skip_serializing_if = "DiaSettings::is_off")]
    pub dia: DiaSettings,

    /// Prefilter budgets overriding those from `max_memory_gb`, so tests can
    /// force streaming on tiny inputs. Not configurable.
    #[serde(skip)]
    pub(crate) prefilter_budgets: Option<crate::runner::prefilter::PrefilterBudgets>,
}

#[derive(Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(title = "Sage search configuration")]
/// Input search parameters deserialized from JSON file
pub struct Input {
    #[schemars(required)]
    pub database: Option<Builder>,
    pub precursor_tol: Tolerance,
    pub fragment_tol: Tolerance,
    #[schemars(range(min = 1))]
    pub report_psms: Option<usize>,
    pub output_filter: Option<OutputFilter>,
    pub chimera: Option<bool>,
    pub wide_window: Option<bool>,
    #[schemars(range(min = 1))]
    pub min_peaks: Option<usize>,
    #[schemars(range(min = 1))]
    pub max_peaks: Option<usize>,
    #[schemars(range(min = 1))]
    pub max_fragment_charge: Option<u8>,
    #[schemars(range(min = 1))]
    pub min_matched_peaks: Option<u16>,
    pub precursor_charge: Option<(u8, u8)>,
    pub override_precursor_charge: Option<bool>,
    pub isotope_errors: Option<(i8, i8)>,
    pub deisotope: Option<DeisotopeConfig>,
    pub quant: Option<QuantOptions>,
    pub predict_rt: Option<bool>,
    pub retention_time_model: Option<RetentionTimeSettings>,
    /// Cross-run retention-time alignment method (default: `nonlinear`). Alignment runs when
    /// this is set, `predict_rt` is true, or LFQ is enabled; `linear` restores the
    /// ordinary least-squares alignment used before Beta 9.
    pub retention_time_alignment: Option<AlignmentMethod>,
    pub ion_mobility_model: Option<IonMobilitySettings>,
    pub output_directory: Option<String>,
    /// Replace known Sage artifacts in an existing local output directory.
    pub overwrite: Option<bool>,
    #[schemars(required, length(min = 1))]
    pub mzml_paths: Option<Vec<String>>,
    pub bruker_config: Option<BrukerProcessingConfig>,
    /// Reading of Waters, SCIEX, Agilent, Bruker BAF and Shimadzu files, which
    /// Sage reads through msconvert's adapters.
    pub vendor_config: Option<VendorConfig>,
    pub protein_grouping: Option<bool>,
    #[schemars(range(min = 0.0, max = 1.0))]
    pub protein_grouping_peptide_fdr: Option<f32>,
    #[schemars(range(min = 0.0))]
    pub max_memory_gb: Option<f64>,
    /// Ignored since Beta 11: Sage enforces only `max_memory_gb`. Still
    /// accepted so older configurations parse.
    #[schemars(range(min = 0.0))]
    pub min_free_memory_gb: Option<f64>,
    #[schemars(range(min = 1))]
    pub batch_size: Option<usize>,
    /// Worker threads for parallel work (default: all cores, or
    /// `RAYON_NUM_THREADS` when set). The `--threads` flag overrides it.
    #[schemars(range(min = 1))]
    pub threads: Option<usize>,

    pub ptm_localization: Option<PtmLocalizationSettings>,
    pub spectral_library: Option<SpectralLibrarySettings>,
    #[schemars(range(min = 0.0))]
    pub mass_shift_ppm: Option<f32>,
    /// Search-time mass recalibration: `off` (default), `static`, `linear`,
    /// or `auto`. When enabled, each file is first searched to collect
    /// confident PSMs, validated per-file precursor and fragment mass-error
    /// models are fitted, and the file is searched again with corrected
    /// masses. Ignored for wide-window searches.
    pub mass_recalibration: Option<MassRecalibrationMode>,
    /// Diagnostic-ion scan of MS2 spectra, written to `diagnostic_ions.tsv`.
    /// `true` searches the built-in glycan oxonium, acetyl-lysine and
    /// phosphotyrosine immonium ions; a list of `{name, mz, tolerance}`
    /// replaces them (tolerance defaults to 20 ppm). Default off.
    pub diagnostic_ions: Option<DiagnosticIonsConfig>,
    /// Per-PSM immonium-ion evidence, written to `results.sage.parquet` and
    /// the PIN file and added to the linear discriminant. `true` looks for the
    /// unmodified P, V, L/I, H, F, Y and W ions and for the modified-residue
    /// ions that modifications declare in `immonium_ions`. An object sets
    /// `rescore` (default true; false only reports the counts),
    /// `residue_ions` (the global switch for the unmodified-residue ions,
    /// default true) and `tolerance` (default `fragment_tol`). Default off.
    pub immonium: Option<ImmoniumConfig>,
    /// In-source fragmentation and in-source neutral loss annotation, written
    /// as the `in_source_parent_peptide` and `in_source_type` columns of
    /// `results.sage.parquet` and `lfq.parquet`. A confident PSM is flagged
    /// when its peptide is a co-eluting product of a longer confident peptide
    /// of the same protein, or the same peptide having lost one neutral
    /// molecule. Nothing is removed, rescored or requantified. Unset is on for
    /// a semi-enzymatic or non-specific digest and off otherwise; `true` and
    /// `false` override that, and an object sets `apex_fwhm_fraction`, the
    /// co-elution tolerance between two quantified peaks, and `rt_tolerance`,
    /// the retention-time tolerance that is otherwise derived per file.
    pub in_source: Option<InSourceConfig>,
    /// Scan each file's MS1 spectra for polymer contamination, reported in
    /// `qc.tsv`, `qc.gradient.tsv` and `run-summary.json` under
    /// `qc.polymers` (default true). It is the only quality control that
    /// reads MS1 peaks, so turning it off lets a Thermo `.raw` search that
    /// does not quantify decode no MS1 scan at all, which is most of such a
    /// file; every MS1 column of `qc.tsv` is then empty, as it already is for
    /// a Bruker file searched without `quant.lfq`.
    pub polymer_check: Option<bool>,

    pub annotate_matches: Option<bool>,
    /// Record the SHA-256 of every local spectrum file in the Parquet footers
    /// and `run-summary.json` (default false). Each file is read once more after
    /// the search, at disk speed; remote files are never hashed. The FASTA and
    /// other database files are always hashed.
    pub record_input_hashes: Option<bool>,
    pub write_pin: Option<bool>,
    pub write_report: Option<bool>,
    /// Judge the finished run and write `findings.json`, plus a count block in
    /// `run-summary.json` (default true). The checks read what the run wrote and
    /// never change a search; `false` writes the outputs of a search without
    /// them. See docs/findings.md.
    pub findings: Option<bool>,
    pub score_type: Option<ScoreType>,
    /// DIA search. `{"mode": "pseudo"}` builds MS1-anchored pseudo-MS2
    /// spectra from co-eluting fragment hills and searches them closed (like
    /// DDA); `wide_window` and `chimera` are ignored in that mode. Default off.
    pub dia: Option<DiaSettings>,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct OutputFilter {
    /// Maximum spectrum-level q-value written to the PSM and matched-fragment tables.
    #[schemars(range(min = 0.0, max = 1.0))]
    pub psm_q_value: f32,
}

impl Default for OutputFilter {
    fn default() -> Self {
        Self { psm_q_value: 0.1 }
    }
}

#[derive(Serialize, Deserialize, Debug, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LfqOptions {
    pub peak_scoring: Option<sage_core::lfq::PeakScoringStrategy>,
    pub integration: Option<sage_core::lfq::IntegrationStrategy>,
    #[schemars(range(min = 0.0, max = 1.0))]
    pub spectral_angle: Option<f64>,
    #[schemars(range(min = 0.0))]
    pub ppm_tolerance: Option<f32>,
    #[schemars(range(min = 0.0))]
    pub rt_pct_tolerance: Option<f32>,
    #[schemars(range(min = 0.0))]
    pub mobility_pct_tolerance: Option<f32>,
    pub combine_charge_states: Option<bool>,
    #[schemars(range(min = 0.0, max = 1.0))]
    pub peptide_q_value: Option<f32>,
    pub mbr: Option<bool>,
    /// Center extraction on the MS1 elution apex rather than the MS2
    /// identification RT.
    pub recenter_on_apex: Option<bool>,
    /// Where the m/z window is placed: `fixed` (default), `centered` on each
    /// file's MS1 error, or `adaptive`, centered with a width from its spread.
    pub ppm_window: Option<sage_core::lfq::PpmWindow>,
    /// Experimental: let the center of the window be a line in m/z.
    pub ppm_window_line: Option<bool>,
    /// Experimental: half width of an adaptive window in scaled MADs.
    pub ppm_window_mads: Option<f32>,
}

impl From<LfqOptions> for LfqSettings {
    fn from(value: LfqOptions) -> LfqSettings {
        let default = LfqSettings::default();
        let settings = LfqSettings {
            peak_scoring: value.peak_scoring.unwrap_or(default.peak_scoring),
            integration: value.integration.unwrap_or(default.integration),
            spectral_angle: value.spectral_angle.unwrap_or(default.spectral_angle),
            ppm_tolerance: value.ppm_tolerance.unwrap_or(default.ppm_tolerance),
            rt_pct_tolerance: value.rt_pct_tolerance.unwrap_or(default.rt_pct_tolerance),
            peptide_q_value: value.peptide_q_value.unwrap_or(default.peptide_q_value),
            mbr: value.mbr.unwrap_or(default.mbr),
            recenter_on_apex: value.recenter_on_apex.unwrap_or(default.recenter_on_apex),
            ppm_window: value.ppm_window.unwrap_or(default.ppm_window),
            ppm_window_line: value.ppm_window_line.unwrap_or(default.ppm_window_line),
            ppm_window_mads: value.ppm_window_mads.unwrap_or(default.ppm_window_mads),
            mobility_pct_tolerance: value
                .mobility_pct_tolerance
                .unwrap_or(default.mobility_pct_tolerance),
            combine_charge_states: value
                .combine_charge_states
                .unwrap_or(default.combine_charge_states),
        };
        if settings.ppm_tolerance > 20.0 {
            log::warn!("lfq_settings.ppm_tolerance is higher than expected");
        }
        if settings.rt_pct_tolerance > 2.0 {
            log::warn!("lfq_settings.rt_pct_tolerance is higher than expected");
        }
        if settings.rt_pct_tolerance < 0.05 {
            log::warn!("lfq_settings.rt_pct_tolerance is smaller than expected");
        }
        if settings.mobility_pct_tolerance > 4.0 {
            log::warn!("lfq_settings.mobility_pct_tolerance is higher than expected");
        }
        if settings.mobility_pct_tolerance < 0.05 {
            log::warn!("lfq_settings.mobility_pct_tolerance is smaller than expected");
        }
        if settings.spectral_angle < 0.50 {
            log::warn!("lfq_settings.spectral_angle is lower than expected");
        }
        if settings.peptide_q_value > 0.01 {
            log::info!("lfq_settings.peptide_q_value is higher than expected, expect increased runtime and memory usage");
        }
        if settings.peptide_q_value < 0.01 {
            log::warn!("lfq_settings.peptide_q_value is lower than expected, not all identified peptides will have MS1 intensities extracted");
        }

        settings
    }
}

#[cfg(test)]
#[path = "../tests/unit/input/tests.rs"]
mod tests;

#[derive(Serialize, Deserialize, Debug, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TmtOptions {
    pub level: Option<u8>,
    pub sn: Option<bool>,
}

#[derive(Copy, Clone, Serialize, Debug)]
pub struct TmtSettings {
    pub level: u8,
    pub sn: bool,
}

impl From<TmtOptions> for TmtSettings {
    fn from(value: TmtOptions) -> Self {
        let default = Self::default();
        Self {
            level: value.level.unwrap_or(default.level),
            sn: value.sn.unwrap_or(default.sn),
        }
    }
}

impl Default for TmtSettings {
    fn default() -> Self {
        Self {
            level: 3,
            sn: false,
        }
    }
}

#[derive(Serialize, Deserialize, Default, Debug, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct QuantOptions {
    pub tmt: Option<Isobaric>,
    #[serde(rename = "tmt_settings")]
    pub tmt_options: Option<TmtOptions>,

    pub lfq: Option<bool>,
    #[serde(rename = "lfq_settings")]
    pub lfq_options: Option<LfqOptions>,
}

#[derive(Serialize, Default, Clone)]
pub struct QuantSettings {
    pub tmt: Option<Isobaric>,
    pub tmt_settings: TmtSettings,
    pub lfq: bool,
    pub lfq_settings: LfqSettings,
}

impl From<QuantOptions> for QuantSettings {
    fn from(value: QuantOptions) -> Self {
        Self {
            tmt: value.tmt,
            tmt_settings: value.tmt_options.map(Into::into).unwrap_or_default(),

            lfq: value.lfq.unwrap_or(false),
            lfq_settings: value.lfq_options.map(Into::into).unwrap_or_default(),
        }
    }
}

impl Input {
    pub fn from_arguments(matches: ArgMatches) -> anyhow::Result<Self> {
        let path = matches
            .get_one::<String>("parameters")
            .expect("required parameters");
        let mut input = Input::load(path)
            .with_context(|| format!("Failed to read parameters from `{path}`"))?;

        // Handle JSON configuration overrides
        if let Some(output_directory) = matches.get_one::<String>("output_directory") {
            input.output_directory = Some(output_directory.into());
        }
        if matches
            .try_get_one::<bool>("overwrite")
            .ok()
            .flatten()
            .copied()
            .unwrap_or(false)
        {
            input.overwrite = Some(true);
        }
        if let Some(fasta) = matches.get_one::<String>("fasta") {
            input.database.get_or_insert_default().fasta = Some(fasta.into());
        }
        if let Some(mzml_paths) = matches.get_many::<String>("mzml_paths") {
            input.mzml_paths = Some(mzml_paths.into_iter().map(|p| p.into()).collect());
        }

        if matches.get_flag("write-pin") {
            input.write_pin = Some(true);
        }

        if matches.get_flag("write-report") {
            input.write_report = Some(true);
        }

        if matches.get_flag("annotate-matches") {
            input.annotate_matches = Some(true);
        }
        if let Some(batch_size) = matches.get_one::<u16>("batch-size").copied() {
            input.batch_size = Some(batch_size as usize);
        }
        if let Some(mode) = matches.try_get_one::<String>("dia").ok().flatten() {
            input.dia.get_or_insert_default().mode = match mode.as_str() {
                "pseudo" => sage_dia::DiaMode::Pseudo,
                _ => sage_dia::DiaMode::Off,
            };
        }
        if let Some(max_memory_gb) = matches.get_one::<f64>("max-memory").copied() {
            input.max_memory_gb = Some(max_memory_gb);
        }
        input.threads = resolve_threads(
            matches
                .try_get_one::<usize>("threads")
                .ok()
                .flatten()
                .copied(),
            input.threads,
        );

        // Only override the config-file value when the flag is explicitly set.
        if matches.get_flag("localize") {
            input.ptm_localization.get_or_insert_default().enabled = true;
        }
        if matches.get_flag("spectral-library") {
            input.spectral_library.get_or_insert_default().enabled = true;
        }

        input.validate()?;
        Ok(input)
    }

    pub fn load<S: AsRef<str>>(path: S) -> anyhow::Result<Self> {
        sage_cloudpath::util::read_json(path).map_err(anyhow::Error::from)
    }

    fn check_mass_tolerances(tolerance: &Tolerance) {
        let (lo, hi) = match tolerance {
            Tolerance::Ppm(lo, hi) => (*lo, *hi),
            Tolerance::Pct(lo, hi) => {
                log::warn!(
                    "Pct tolerances are very rarely used for mass tolerances, did you mean ppm?"
                );
                (*lo, *hi)
            }
            Tolerance::Da(lo, hi) => (*lo, *hi),
        };
        if hi.abs() > lo.abs() {
            log::warn!(
                "Tolerances are applied to experimental masses, not theoretical: [{}, {}]",
                lo,
                hi
            );
        }
        if lo > 0.0 {
            log::warn!(
                "The `left` tolerance should probably be negative, for example: [{}, {}]",
                -lo,
                hi.abs()
            )
        }
        if hi < 0.0 {
            log::warn!(
                "The `right` tolerance should probably be positive, for example: [{}, {}]",
                -lo.abs(),
                hi
            )
        }
    }

    /// Validate logical configuration constraints without reading inputs or writing outputs.
    pub fn validate(&self) -> anyhow::Result<()> {
        if let Some(dia) = &self.dia {
            dia.validate().map_err(anyhow::Error::msg)?;
        }
        for (name, tolerance) in [
            ("precursor_tol", self.precursor_tol),
            ("fragment_tol", self.fragment_tol),
        ] {
            let (low, high) = match tolerance {
                Tolerance::Ppm(low, high) | Tolerance::Da(low, high) => (low, high),
                Tolerance::Pct(low, high) => {
                    ensure!(
                        name != "precursor_tol",
                        "percentage precursor tolerances are unsupported, use ppm or da"
                    );
                    (low, high)
                }
            };
            ensure!(
                low.is_finite() && high.is_finite() && low <= high,
                "`{name}` must contain finite ordered bounds [low, high]"
            );
        }
        ensure!(self.database.is_some(), "`database` must be configured");
        if let Some(database) = &self.database {
            database
                .validate_modification_keys()
                .map_err(anyhow::Error::msg)?;
            database.validate_enzyme().map_err(anyhow::Error::msg)?;
            database
                .validate_peptide_ranges()
                .map_err(anyhow::Error::msg)?;
            database
                .validate_fragment_losses()
                .map_err(anyhow::Error::msg)?;
            ensure!(
                database.fasta.is_some() || database.peptides.is_some(),
                "Either `database.fasta` or `database.peptides` must be set"
            );
            ensure!(
                database.variant_fasta.is_none()
                    || database
                        .fasta
                        .as_deref()
                        .is_some_and(|fasta| !fasta.is_empty()),
                "`database.variant_fasta` requires `database.fasta`"
            );
            ensure!(
                database.variant_fasta.is_none() || database.peptides.is_none(),
                "`database.variant_fasta` cannot be combined with `database.peptides`: a listed \
                 peptide's protein is outside every protein class, so a variant peptide it repeats \
                 would lose its class without notice"
            );
            ensure!(
                database.variant_fasta.is_none() || database.generate_decoys != Some(false),
                "`database.variant_fasta` needs generated decoys: with `generate_decoys: false` \
                 the variant peptides have no decoys of their own, so their q-value cannot be \
                 estimated"
            );
            ensure!(
                database.custom_cleavage_sites.is_none() || database.fasta.is_some(),
                "`database.custom_cleavage_sites` requires `database.fasta`"
            );
            validate_required_settings(database)?;
            let parameters = database
                .clone()
                .make_parameters()
                .map_err(anyhow::Error::msg)?;
            parameters.validate_channels().map_err(anyhow::Error::msg)?;
            parameters
                .validate_compact_modifications()
                .map_err(anyhow::Error::msg)?;
            ensure!(
                database.ptm_library.is_none() || database.fasta.is_some(),
                "`database.ptm_library` requires `database.fasta`"
            );
            parameters
                .validate_ptm_library(&sage_core::ptm_library::PtmLibrary::default())
                .map_err(anyhow::Error::msg)?;
        }
        ensure!(
            self.mzml_paths.as_ref().map(Vec::len).unwrap_or_default() > 0,
            "`mzml_paths` must contain at least one spectra file"
        );
        if let Some((low, high)) = self.isotope_errors {
            ensure!(
                low <= high,
                "isotope errors must be specified [low, high], received [{low}, {high}]"
            );
        }
        if let Some((low, high)) = self.precursor_charge {
            ensure!(
                low > 0 && low <= high,
                "precursor charges must be specified [low, high], received [{low}, {high}]"
            );
        }
        ensure!(
            self.max_fragment_charge != Some(0),
            "`max_fragment_charge` must be greater than zero"
        );
        ensure!(
            self.min_peaks.unwrap_or(DEFAULT_MIN_PEAKS)
                <= self.max_peaks.unwrap_or(DEFAULT_MAX_PEAKS),
            "`min_peaks` cannot exceed `max_peaks`, including defaults"
        );
        if let Some(value) = self.protein_grouping_peptide_fdr {
            ensure!(
                value.is_finite() && (0.0..=1.0).contains(&value),
                "`protein_grouping_peptide_fdr` must be between zero and one"
            );
        }
        if let Some(value) = self.mass_shift_ppm {
            ensure!(
                value.is_finite() && value >= 0.0,
                "`mass_shift_ppm` must be finite and nonnegative"
            );
        }
        for (name, folds, regularization) in self
            .retention_time_model
            .as_ref()
            .map(|s| ("retention_time_model", s.folds, s.ptm_regularization))
            .into_iter()
            .chain(
                self.ion_mobility_model
                    .as_ref()
                    .map(|s| ("ion_mobility_model", s.folds, s.ptm_regularization)),
            )
        {
            ensure!(
                (2..=10).contains(&folds),
                "`{name}.folds` must be between 2 and 10"
            );
            ensure!(
                regularization.is_finite() && regularization >= 0.0,
                "`{name}.ptm_regularization` must be finite and nonnegative"
            );
        }
        if let Some(settings) = &self.ion_mobility_model {
            ensure!(
                settings.min_training_psms > 0,
                "`ion_mobility_model.min_training_psms` must be greater than zero"
            );
        }
        self.deisotope
            .unwrap_or(DeisotopeConfig::Enabled(true))
            .resolve()
            .validate()
            .map_err(anyhow::Error::msg)?;
        ensure!(
            self.report_psms.unwrap_or(1) > 0,
            "`report_psms` must be greater than zero"
        );
        let output_psm_q_value = self.output_filter.unwrap_or_default().psm_q_value;
        ensure!(
            output_psm_q_value.is_finite() && (0.0..=1.0).contains(&output_psm_q_value),
            "output_filter.psm_q_value must be between 0 and 1"
        );
        self.memory_limits()?;
        resolve_batch_size(self.batch_size)?;
        ensure!(
            self.threads != Some(0),
            "`threads` must be greater than zero"
        );
        if let Some(bruker) = &self.bruker_config {
            bruker.denoise.validate()?;
        }
        if let Some(lfq) = self
            .quant
            .as_ref()
            .and_then(|quant| quant.lfq_options.as_ref())
        {
            if let Some(value) = lfq.ppm_tolerance {
                ensure!(
                    value.is_finite() && value > 0.0,
                    "`lfq_settings.ppm_tolerance` must be finite and greater than zero"
                );
            }
            if let Some(value) = lfq.rt_pct_tolerance {
                ensure!(
                    value.is_finite() && value > 0.0,
                    "`lfq_settings.rt_pct_tolerance` must be finite and greater than zero"
                );
            }
            if let Some(value) = lfq.mobility_pct_tolerance {
                ensure!(
                    value.is_finite() && value > 0.0,
                    "`lfq_settings.mobility_pct_tolerance` must be finite and greater than zero"
                );
            }
            if let Some(value) = lfq.spectral_angle {
                ensure!(
                    value.is_finite() && (0.0..=1.0).contains(&value),
                    "`lfq_settings.spectral_angle` must be between 0 and 1"
                );
            }
            if let Some(value) = lfq.peptide_q_value {
                ensure!(
                    value.is_finite() && (0.0..=1.0).contains(&value),
                    "`lfq_settings.peptide_q_value` must be between 0 and 1"
                );
            }
        }
        if let Some(settings) = self.ptm_localization {
            ensure!(
                settings.psm_q_value.is_finite() && (0.0..=1.0).contains(&settings.psm_q_value),
                "ptm_localization.psm_q_value must be between 0 and 1"
            );
            ensure!(
                settings.localization_q_value.is_finite()
                    && (0.0..=1.0).contains(&settings.localization_q_value),
                "ptm_localization.localization_q_value must be between 0 and 1"
            );
        }
        if let Some(settings) = &self.spectral_library {
            settings.validate().map_err(anyhow::Error::msg)?;
        }
        if let Some(DiagnosticIonsConfig::Ions(ions)) = &self.diagnostic_ions {
            ensure!(
                !ions.is_empty(),
                "`diagnostic_ions` must be `true`, `false`, or a non-empty list of ions"
            );
            for ion in ions {
                ensure!(
                    !ion.name.is_empty() && !ion.name.contains(['\t', '\n', '\r']),
                    "diagnostic ion names must be non-empty and free of tabs and newlines"
                );
                ensure!(
                    ion.mz.is_finite() && ion.mz > 0.0,
                    "diagnostic ion `{}` must have a positive m/z",
                    ion.name
                );
                let (low, high) = ion.tolerance().bounds(ion.mz);
                ensure!(
                    low.is_finite() && high.is_finite() && low <= ion.mz && ion.mz <= high,
                    "diagnostic ion `{}` needs a tolerance window that contains its m/z",
                    ion.name
                );
            }
        }
        if let (Some(config), Some(database)) = (&self.immonium, &self.database) {
            let modified = sage_core::immonium::modified_ions(
                &sage_core::modification::validate_mods(database.static_mods.clone())
                    .map_err(anyhow::Error::msg)?,
                &sage_core::modification::validate_var_mods(database.variable_mods.clone())
                    .map_err(anyhow::Error::msg)?,
            );
            if let Some(settings) = config.clone().resolve(self.fragment_tol, modified) {
                settings.validate().map_err(anyhow::Error::msg)?;
            }
        }
        Ok(())
    }

    pub fn build(self) -> anyhow::Result<Search> {
        self.validate()?;
        let memory_limits = self.memory_limits()?;
        if self.min_free_memory_gb.is_some() {
            log::warn!("`min_free_memory_gb` is ignored; Sage enforces only `max_memory_gb`");
        }
        let batch_size = resolve_batch_size(self.batch_size)?;
        let builder = self.database.expect("validated database configuration");
        let unset_database = UnsetSearchSpace::from(&builder);
        let database = builder.make_parameters().map_err(anyhow::Error::msg)?;
        database.validate_channels().map_err(anyhow::Error::msg)?;
        database
            .validate_compact_modifications()
            .map_err(anyhow::Error::msg)?;
        database
            .validate_ptm_library(&sage_core::ptm_library::PtmLibrary::default())
            .map_err(anyhow::Error::msg)?;
        Self::check_mass_tolerances(&self.fragment_tol);
        Self::check_mass_tolerances(&self.precursor_tol);
        if let Some(warning) = database.unbounded_length_warning() {
            log::warn!("{warning}");
        }
        let defaults = unset_database.describe(
            &database,
            [
                (
                    "min_peaks",
                    self.min_peaks.is_none(),
                    DEFAULT_MIN_PEAKS.to_string(),
                ),
                (
                    "max_peaks",
                    self.max_peaks.is_none(),
                    DEFAULT_MAX_PEAKS.to_string(),
                ),
                (
                    "min_matched_peaks",
                    self.min_matched_peaks.is_none(),
                    DEFAULT_MIN_MATCHED_PEAKS.to_string(),
                ),
                (
                    "precursor_charge",
                    self.precursor_charge.is_none(),
                    format!(
                        "[{}, {}]",
                        DEFAULT_PRECURSOR_CHARGE.0, DEFAULT_PRECURSOR_CHARGE.1
                    ),
                ),
                (
                    "isotope_errors",
                    self.isotope_errors.is_none(),
                    format!(
                        "[{}, {}]",
                        DEFAULT_ISOTOPE_ERRORS.0, DEFAULT_ISOTOPE_ERRORS.1
                    ),
                ),
            ],
        );
        if !defaults.is_empty() {
            log::info!("defaults used for unset settings: {}", defaults.join(", "));
        }

        let mzml_paths = self
            .mzml_paths
            .expect("'mzml_paths' must be provided!")
            .iter()
            .map(|s| sage_cloudpath::to_url(s))
            .collect::<Result<Vec<_>, _>>()?;
        reject_same_file_names(&mzml_paths)?;

        let output_directory = match self.output_directory {
            Some(path) => {
                match sage_cloudpath::try_parse_url(&path) {
                    Some(mut url) => {
                        // Valid URL, might still be a local directory that doesn't exist
                        if url.scheme() == "file" {
                            let path = url.to_file_path().expect("url scheme is file");
                            std::fs::create_dir_all(&path).with_context(|| {
                                format!("cannot create output directory `{}`", path.display())
                            })?;
                        }

                        if !url.path().ends_with("/") {
                            url.set_path(&format!("{}/", url.path()));
                        }
                        url
                    }
                    None => {
                        // Treat as a local path (covers Windows `C:\...` which
                        // otherwise parses as a URL with scheme `c`).
                        let path = std::path::Path::new(&path);
                        std::fs::create_dir_all(path)
                            .and_then(|_| path.canonicalize())
                            .map(|path| Url::from_directory_path(path).expect("valid path"))
                            .with_context(|| {
                                format!("cannot create output directory `{}`", path.display())
                            })?
                    }
                }
            }
            None => {
                let dir = std::env::current_dir()?;
                Url::from_directory_path(dir).expect("valid path")
            }
        };

        crate::output::prepare_local_directory(&output_directory, self.overwrite.unwrap_or(false))?;
        let score_type = self.score_type.unwrap_or(ScoreType::SageHyperScore);

        let ptm_localization = self.ptm_localization.unwrap_or_default();
        ensure!(
            ptm_localization.psm_q_value.is_finite()
                && (0.0..=1.0).contains(&ptm_localization.psm_q_value),
            "ptm_localization.psm_q_value must be between 0 and 1"
        );
        ensure!(
            ptm_localization.localization_q_value.is_finite()
                && (0.0..=1.0).contains(&ptm_localization.localization_q_value),
            "ptm_localization.localization_q_value must be between 0 and 1"
        );
        let spectral_library = self.spectral_library.unwrap_or_default();
        spectral_library.validate().map_err(anyhow::Error::msg)?;

        let dia = self.dia.unwrap_or_default();
        let pseudo = !dia.is_off();
        if pseudo && self.wide_window == Some(true) {
            log::warn!("`dia.mode = \"pseudo\"` searches closed; ignoring `wide_window`");
        }
        if pseudo && self.chimera == Some(true) {
            log::warn!("`dia.mode = \"pseudo\"` ignores `chimera`");
        }

        let diagnostic_ions = self.diagnostic_ions.and_then(DiagnosticIonsConfig::resolve);
        let modified_immonium_ions =
            sage_core::immonium::modified_ions(&database.static_mods, &database.variable_mods);
        let immonium = self
            .immonium
            .and_then(|config| config.resolve(self.fragment_tol, modified_immonium_ions.clone()));
        if immonium.is_none() && !modified_immonium_ions.is_empty() {
            log::warn!(
                "modifications declare `immonium_ions` but `immonium` is off; the ions are not used"
            );
        }

        // An unset `in_source` is on exactly for the digests whose peptides
        // are pieces of longer ones: semi-enzymatic and non-specific.
        let semi_or_nonspecific = database.enzyme.semi_enzymatic.unwrap_or(false)
            || database.enzyme.cleave_at.as_deref() == Some("");
        let in_source = InSourceConfig::resolve(self.in_source, semi_or_nonspecific);
        let polymer_check = self.polymer_check.unwrap_or(true);
        if let Some(settings) = in_source.as_ref() {
            settings.validate().map_err(anyhow::Error::msg)?;
        }
        // The rescue pass refuses up front a search it could not run soundly,
        // rather than skipping it after the search: DIA and wide-window
        // spectra are not one precursor's, and a precursor window that reaches
        // a parent's own mass would let the parent's spectra match its products.
        if in_source.is_some_and(|settings| settings.rescue()) {
            let dia_on = self.dia.as_ref().is_some_and(|dia| !dia.is_off());
            if dia_on || self.wide_window == Some(true) {
                anyhow::bail!(
                    "`in_source.rescue` searches DDA spectra only; it cannot be combined with `dia` or `wide_window`"
                );
            }
            // Every charge tried on one scan reads a parent's own spectrum at
            // a fraction of its mass, where its truncations lie.
            if self.override_precursor_charge == Some(true) {
                anyhow::bail!(
                    "`in_source.rescue` needs each scan's own precursor charge; it cannot be combined with `override_precursor_charge`"
                );
            }
            if let Some(problem) = sage_core::in_source_rescue::precursor_reach_problem(
                self.precursor_tol,
                self.isotope_errors.unwrap_or(DEFAULT_ISOTOPE_ERRORS),
                database.peptide_max_mass,
            ) {
                anyhow::bail!("`in_source.rescue`: {problem}");
            }
        }

        let quant: QuantSettings = self.quant.map(Into::into).unwrap_or_default();
        let predict_rt = self.predict_rt.unwrap_or(true);
        // Record the alignment method that will run, so results.json states it.
        let retention_time_alignment = self
            .retention_time_alignment
            .or_else(|| (predict_rt || quant.lfq).then(AlignmentMethod::default));

        Ok(Search {
            version: clap::crate_version!().into(),
            database,
            quant,
            mzml_paths,
            output_directory,
            precursor_tol: self.precursor_tol,
            fragment_tol: self.fragment_tol,
            report_psms: self.report_psms.unwrap_or(1),
            output_filter: self.output_filter.unwrap_or_default(),
            max_peaks: self.max_peaks.unwrap_or(DEFAULT_MAX_PEAKS),
            min_peaks: self.min_peaks.unwrap_or(DEFAULT_MIN_PEAKS),
            min_matched_peaks: self.min_matched_peaks.unwrap_or(DEFAULT_MIN_MATCHED_PEAKS),
            max_fragment_charge: self.max_fragment_charge,
            annotate_matches: self.annotate_matches.unwrap_or(false),
            record_input_hashes: self.record_input_hashes.unwrap_or(false),
            precursor_charge: self.precursor_charge.unwrap_or(DEFAULT_PRECURSOR_CHARGE),
            override_precursor_charge: self.override_precursor_charge.unwrap_or(false),
            isotope_errors: self.isotope_errors.unwrap_or(DEFAULT_ISOTOPE_ERRORS),
            deisotope: self
                .deisotope
                .unwrap_or(DeisotopeConfig::Enabled(true))
                .resolve(),
            chimera: self.chimera.unwrap_or(false) && !pseudo,
            wide_window: self.wide_window.unwrap_or(false) && !pseudo,
            predict_rt,
            retention_time_model: self.retention_time_model.unwrap_or_default(),
            retention_time_alignment,
            ion_mobility_model: self.ion_mobility_model.unwrap_or_default(),
            output_paths: Vec::new(),
            write_pin: self.write_pin.unwrap_or(false),
            bruker_config: self.bruker_config.unwrap_or_default(),
            // The default reads as no setting, so naming it changes no output.
            vendor_config: self
                .vendor_config
                .filter(|config| *config != VendorConfig::default()),
            write_report: self.write_report.unwrap_or(false),
            findings: self.findings.unwrap_or(true),
            protein_grouping: self.protein_grouping.unwrap_or(true),
            protein_grouping_peptide_fdr: self.protein_grouping_peptide_fdr.unwrap_or(0.01),
            max_memory_gb: memory_limits.max_gib(),
            batch_size,
            threads: self.threads,
            ptm_localization,
            spectral_library,
            mass_shift_ppm: self
                .mass_shift_ppm
                .unwrap_or(sage_core::ambiguity::DEFAULT_MASS_SHIFT_PPM),
            mass_recalibration: self.mass_recalibration.unwrap_or_default(),
            diagnostic_ions,
            immonium,
            in_source,
            polymer_check,
            score_type,
            dia,
            prefilter_budgets: None,
        })
    }

    /// Validate and convert the configured memory limits.
    pub fn memory_limits(&self) -> anyhow::Result<MemoryLimits> {
        MemoryLimits::from_gib(self.max_memory_gb)
    }
}

const DEFAULT_MIN_PEAKS: usize = 15;
const DEFAULT_MAX_PEAKS: usize = 150;
const DEFAULT_MIN_MATCHED_PEAKS: u16 = 4;
const DEFAULT_PRECURSOR_CHARGE: (u8, u8) = (2, 4);
const DEFAULT_ISOTOPE_ERRORS: (i8, i8) = (0, 0);

/// Search-space settings a configuration left unset, so the startup log
/// can state the defaults the search uses for them.
struct UnsetSearchSpace {
    min_len: bool,
    max_len: bool,
    peptide_min_mass: bool,
    peptide_max_mass: bool,
    max_variable_mods: bool,
    max_total_variable_mods: bool,
    generate_decoys: bool,
    decoy_tag: bool,
    clip_n_term_met: bool,
    min_ion_index: bool,
    merge_isoleucine_leucine: bool,
}

impl From<&Builder> for UnsetSearchSpace {
    fn from(builder: &Builder) -> Self {
        let enzyme = builder.enzyme.as_ref();
        Self {
            min_len: enzyme.and_then(|enzyme| enzyme.min_len).is_none(),
            max_len: enzyme.and_then(|enzyme| enzyme.max_len).is_none(),
            peptide_min_mass: builder.peptide_min_mass.is_none(),
            peptide_max_mass: builder.peptide_max_mass.is_none(),
            max_variable_mods: builder.max_variable_mods.is_none(),
            max_total_variable_mods: builder.max_total_variable_mods.is_none(),
            generate_decoys: builder.generate_decoys.is_none(),
            decoy_tag: builder.decoy_tag.is_none(),
            clip_n_term_met: builder.clip_n_term_met.is_none(),
            min_ion_index: builder.min_ion_index.is_none(),
            merge_isoleucine_leucine: builder.merge_isoleucine_leucine.is_none(),
        }
    }
}

impl UnsetSearchSpace {
    /// `name=value` for each unset setting, database settings first, then
    /// the given search-level ones.
    fn describe<const N: usize>(
        &self,
        database: &Parameters,
        search: [(&str, bool, String); N],
    ) -> Vec<String> {
        let enzyme = &database.enzyme;
        let decoys = database.generate_decoys;
        [
            (
                "min_len",
                self.min_len,
                enzyme.min_len.unwrap_or(5).to_string(),
            ),
            (
                "max_len",
                self.max_len,
                enzyme.effective_max_len().to_string(),
            ),
            (
                "peptide_min_mass",
                self.peptide_min_mass,
                database.peptide_min_mass.to_string(),
            ),
            (
                "peptide_max_mass",
                self.peptide_max_mass,
                database.peptide_max_mass.to_string(),
            ),
            (
                "max_variable_mods",
                self.max_variable_mods,
                database.max_variable_mods.to_string(),
            ),
            (
                "max_total_variable_mods",
                self.max_total_variable_mods,
                database.max_total_variable_mods.to_string(),
            ),
            ("generate_decoys", self.generate_decoys, decoys.to_string()),
            (
                "decoy_tag",
                self.decoy_tag,
                format!("{:?}", database.decoy_tag),
            ),
            (
                "clip_n_term_met",
                self.clip_n_term_met,
                database.clip_n_term_met.to_string(),
            ),
            (
                "min_ion_index",
                self.min_ion_index,
                database.min_ion_index.to_string(),
            ),
            (
                "merge_isoleucine_leucine",
                self.merge_isoleucine_leucine,
                database.merge_isoleucine_leucine.to_string(),
            ),
        ]
        .into_iter()
        .chain(search)
        .filter(|(_, unset, _)| *unset)
        .map(|(name, _, value)| format!("{name}={value}"))
        .collect()
    }
}

/// Paste-ready trypsin/HCD values for each mandatory database setting.
const REQUIRED_SNIPPETS: [(&str, &str); 3] = [
    (
        "enzyme",
        r#""enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 2, "semi_enzymatic": false}"#,
    ),
    ("static_mods", r#""static_mods": {"C": 57.021464}"#),
    ("ion_kinds", r#""ion_kinds": ["b", "y"]"#),
];

/// Settings a configuration must state because they define the search
/// space: `static_mods`, `ion_kinds`, and, when a FASTA is digested, the
/// enzyme's `cleave_at`, `restrict`, `missed_cleavages` and
/// `semi_enzymatic`. A peptide-list-only search needs no enzyme.
/// The outputs name each input file by its file name alone, so two inputs
/// with the same name (`/conditionA/run.mzML`, `/conditionB/run.mzML`)
/// would be indistinguishable in every table: an error, before any search.
fn reject_same_file_names(paths: &[url::Url]) -> anyhow::Result<()> {
    let mut seen: std::collections::BTreeMap<String, Vec<&str>> = Default::default();
    for url in paths {
        let name = sage_cloudpath::filename(url).unwrap_or_else(|| url.as_str());
        seen.entry(name.to_string()).or_default().push(url.as_str());
    }
    let clashes = seen
        .iter()
        .filter(|(_, urls)| urls.len() > 1)
        .map(|(name, urls)| format!("{name} ({})", urls.join(", ")))
        .collect::<Vec<_>>();
    anyhow::ensure!(
        clashes.is_empty(),
        "input files share a file name, which the outputs use to tell them apart; give them distinct names (a symbolic link resolves to the name it points to): {}",
        clashes.join("; ")
    );
    Ok(())
}

fn validate_required_settings(database: &Builder) -> anyhow::Result<()> {
    let mut missing = Vec::new();
    let mut blocks = Vec::new();
    if database.fasta.is_some() {
        match &database.enzyme {
            None => {
                missing.push("database.enzyme".to_string());
                blocks.push("enzyme");
            }
            Some(enzyme) => {
                let fields = enzyme.missing_required_fields();
                if !fields.is_empty() {
                    missing.extend(
                        fields
                            .iter()
                            .map(|field| format!("database.enzyme.{field}")),
                    );
                    blocks.push("enzyme");
                }
            }
        }
    }
    if database.static_mods.is_none() {
        missing.push("database.static_mods".into());
        blocks.push("static_mods");
    }
    if database.ion_kinds.is_none() {
        missing.push("database.ion_kinds".into());
        blocks.push("ion_kinds");
    }
    if missing.is_empty() {
        return Ok(());
    }
    let snippets = REQUIRED_SNIPPETS
        .iter()
        .filter(|(block, _)| blocks.contains(block))
        .map(|(_, snippet)| format!("  {snippet}"))
        .collect::<Vec<_>>()
        .join(",\n");
    anyhow::bail!(
        "missing required setting(s): {}. Since Beta 16 these have no defaults \
         (`static_mods` may be `{{}}`). For a standard trypsin/HCD search, add to \
         \"database\" (use only the keys you are missing):\n{snippets}\n\
         `sage --write-config minimal` prints a complete starting configuration.",
        missing.join(", ")
    )
}

/// Worker thread count: the `--threads` flag wins over the configuration's
/// `threads`. `None` leaves the choice to Rayon, which honours
/// `RAYON_NUM_THREADS` and otherwise uses every core.
pub fn resolve_threads(cli: Option<usize>, config: Option<usize>) -> Option<usize> {
    cli.or(config)
}

/// Default number of files processed at once: half the available cores, at
/// least one.
pub fn default_batch_size() -> usize {
    (std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get) / 2).max(1)
}

fn resolve_batch_size(batch_size: Option<usize>) -> anyhow::Result<usize> {
    match batch_size {
        Some(batch_size) => {
            ensure!(batch_size > 0, "`batch_size` must be greater than zero");
            Ok(batch_size)
        }
        None => Ok(default_batch_size()),
    }
}

#[cfg(test)]
#[path = "../tests/unit/input/test.rs"]
mod test;
