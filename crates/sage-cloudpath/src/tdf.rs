use crate::denoise::{BrukerDenoiseConfig, DenoiseError, Ms1Denoiser};
use crate::tdf_spectra::{self, DiaSlice, Expansion, IsolationWindow};
use crate::tims_mobility::{
    analysis_tdf, BrukerMobilityScale, LinearMobilityScale, MobilityCalibration,
    RecalibratedMobility,
};
use rawbridge::bruker::tdf::{AcquisitionType, Frame, LinearMzScale, MzModel};
use rayon::prelude::*;
use sage_core::{
    mass::Tolerance,
    spectrum::{
        AcquisitionGroup, Activation, MassAnalyzer, Precursor, RawSpectrum, Representation,
    },
};
use serde::{Deserialize, Serialize};
use std::sync::atomic::{AtomicU64, Ordering as AtomicOrdering};
use std::sync::Mutex;
use std::{
    cmp::Ordering,
    collections::{BTreeSet, HashMap},
    path::{Path, PathBuf},
};

/// timsTOF spectra are all measured by the TOF analyzer after CID.
pub(crate) const TIMS_TOF: AcquisitionGroup = AcquisitionGroup {
    analyzer: MassAnalyzer::Tof,
    activation: Activation::Cid,
};

pub struct TdfReader;

#[derive(Deserialize, Serialize, Debug, Clone, Copy, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BrukerSpectrumProcessingConfig {
    pub smoothing_window: u32,
    pub centroiding_window: u32,
    pub calibration_tolerance: f64,
    pub calibrate: bool,
}

impl Default for BrukerSpectrumProcessingConfig {
    fn default() -> Self {
        Self {
            smoothing_window: 1,
            centroiding_window: 1,
            calibration_tolerance: 0.1,
            calibrate: false,
        }
    }
}

#[derive(Deserialize, Serialize, Debug, Clone, Copy, schemars::JsonSchema)]
pub enum BrukerQuadWindowExpansionStrategy {
    None,
    Even(usize),
    UniformMobility((f64, f64), Option<()>),
    UniformScan((usize, usize)),
}

impl Default for BrukerQuadWindowExpansionStrategy {
    fn default() -> Self {
        Self::Even(1)
    }
}

#[derive(Deserialize, Serialize, Debug, Clone, Copy, schemars::JsonSchema)]
pub enum BrukerFrameWindowSplittingConfig {
    Quadrupole(BrukerQuadWindowExpansionStrategy),
    Window(BrukerQuadWindowExpansionStrategy),
}

impl Default for BrukerFrameWindowSplittingConfig {
    fn default() -> Self {
        Self::Quadrupole(BrukerQuadWindowExpansionStrategy::default())
    }
}

#[derive(Default, Deserialize, Serialize, Debug, Clone, Copy, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BrukerSpectrumConfig {
    pub spectrum_processing_params: BrukerSpectrumProcessingConfig,
    pub frame_splitting_params: BrukerFrameWindowSplittingConfig,
}

#[derive(Deserialize, Serialize, Debug, Clone, Copy, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BrukerMS1CentoidingConfig {
    pub mz_ppm: f32,
    pub ims_pct: f32,
}

impl Default for BrukerMS1CentoidingConfig {
    fn default() -> Self {
        BrukerMS1CentoidingConfig {
            mz_ppm: 5.0,
            ims_pct: 3.0,
        }
    }
}

/// Which TOF-to-m/z scale timsTOF peaks are read on.
#[derive(
    Default, Deserialize, Serialize, Debug, Clone, Copy, PartialEq, Eq, schemars::JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum BrukerMzScale {
    /// timsrust's uncalibrated scale between the acquisition range limits.
    #[default]
    Linear,
    /// Per-frame `MzCalibration` model, as used by Bruker software.
    Calibrated,
}

impl BrukerMzScale {
    /// Omitted from `results.json` when it is the default.
    fn is_linear(&self) -> bool {
        *self == Self::Linear
    }
}

#[derive(Default, Deserialize, Serialize, Debug, Clone, Copy, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BrukerProcessingConfig {
    #[serde(default)]
    pub ms2: BrukerSpectrumConfig,
    #[serde(default)]
    pub ms1: BrukerMS1CentoidingConfig,
    /// Scan-to-1/K0 scale for reported ion mobilities. `calibrated` applies the
    /// acquisition's TimsCalibration model; `linear` uses timsrust's interpolation
    /// between the acquisition range limits, as in Beta 6 and earlier.
    #[serde(default)]
    pub ion_mobility_scale: BrukerMobilityScale,
    /// TOF-to-m/z scale of MS1 and MS2 peaks. `linear` (default) is timsrust's
    /// uncalibrated scale, one line per run; `calibrated` applies each frame's
    /// MzCalibration model. A recalibrated run always uses its recalibration.
    #[serde(default, skip_serializing_if = "BrukerMzScale::is_linear")]
    pub mz_scale: BrukerMzScale,
    /// Opt-in dnoise denoising of MS1 frames before centroiding. Off by default.
    #[serde(default)]
    pub denoise: BrukerDenoiseConfig,
}

impl BrukerSpectrumConfig {
    /// diaPASEF splitting: `(per isolation window, expansion)`.
    fn splitting(self) -> (bool, Expansion) {
        let expansion = |strategy| match strategy {
            BrukerQuadWindowExpansionStrategy::None => Expansion::None,
            BrukerQuadWindowExpansionStrategy::Even(count) => Expansion::Even(count),
            BrukerQuadWindowExpansionStrategy::UniformMobility((span, step), _) => {
                Expansion::UniformMobility { span, step }
            }
            BrukerQuadWindowExpansionStrategy::UniformScan((span, step)) => {
                Expansion::UniformScan { span, step }
            }
        };
        match self.frame_splitting_params {
            BrukerFrameWindowSplittingConfig::Quadrupole(strategy) => (true, expansion(strategy)),
            BrukerFrameWindowSplittingConfig::Window(strategy) => (false, expansion(strategy)),
        }
    }
}

/// Scan-to-1/K0 conversion for one acquisition.
enum MobilityScale {
    Calibrated {
        calibration: MobilityCalibration,
        precursors: HashMap<usize, (usize, f64)>,
    },
    /// The calibration state of a recalibrated run (`calibration.sqlite`).
    Recalibrated {
        calibration: RecalibratedMobility,
        precursors: HashMap<usize, (usize, f64)>,
    },
    /// The scale of Beta 6 and earlier.
    Linear(LinearMobilityScale),
}

impl MobilityScale {
    fn new(
        path: &Path,
        reader: &rawbridge::bruker::tdf::TdfReader,
        scale: BrukerMobilityScale,
    ) -> Result<Self, crate::Error> {
        Ok(match scale {
            BrukerMobilityScale::Calibrated if reader.calibration_state().is_some() => {
                Self::Recalibrated {
                    calibration: RecalibratedMobility::new(reader)?,
                    precursors: MobilityCalibration::dda_precursor_scans(path)?,
                }
            }
            BrukerMobilityScale::Calibrated => Self::Calibrated {
                calibration: MobilityCalibration::from_path(path)?,
                precursors: MobilityCalibration::dda_precursor_scans(path)?,
            },
            BrukerMobilityScale::Linear => Self::Linear(LinearMobilityScale::from_path(path)?),
        })
    }

    /// Precursor 1/K0. DDA precursors convert the fractional average scan with
    /// their parent frame's model; DIA window centers use the run's dominant model.
    /// A calibration state converts DIA window centers with their own frame's model.
    /// `scan` is the truncated scan timsrust reported.
    fn precursor(&self, index: usize, frame: usize, scan: u32) -> Result<f32, String> {
        Ok(match self {
            Self::Linear(linear) => linear.one_over_k0(scan) as f32,
            Self::Calibrated {
                calibration,
                precursors,
            } => match precursors.get(&index) {
                Some(&(parent, scan)) if parent == frame => {
                    calibration.frame(parent).one_over_k0(scan) as f32
                }
                _ => calibration.dominant().one_over_k0(f64::from(scan)) as f32,
            },
            Self::Recalibrated {
                calibration,
                precursors,
            } => {
                let scan = match precursors.get(&index) {
                    Some(&(parent, scan)) if parent == frame => scan,
                    _ => f64::from(scan),
                };
                calibration.one_over_k0(frame as u64, scan)? as f32
            }
        })
    }
}

/// TOF index to m/z conversion for one acquisition.
enum MzScale<'a> {
    /// timsrust's uncalibrated scale, one for the whole run.
    Linear(LinearMzScale),
    /// One model per frame: the calibration state of a recalibrated run (`calibration.sqlite`),
    /// else the acquisition's `MzCalibration`.
    Calibrated(&'a rawbridge::bruker::tdf::TdfReader),
}

/// Difference between the two m/z scales, in ppm, above which a run read on the linear one is
/// warned about. Of the 16 data sets in `benchmarks/tdf_mz_scale` thirteen differ by at most
/// 6.3 ppm, and the three that lose many identifications or their MS1 quantification by 19 or more.
const LINEAR_MZ_WARNING_PPM: f64 = 10.0;

/// The runs [`linear_scale_warning`] was logged for.
static LINEAR_MZ_WARNED: Mutex<BTreeSet<PathBuf>> = Mutex::new(BTreeSet::new());

/// Whether `path` was not in `seen`, which it is added to.
fn first_time(seen: &Mutex<BTreeSet<PathBuf>>, path: &Path) -> bool {
    seen.lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
        .insert(path.to_path_buf())
}

/// The largest difference, in ppm, of the linear scale from the `MzCalibration` model of the
/// run's first frame between m/z 400 and 1200, where peptide precursors lie, and the m/z it is
/// found at. `None` without a supported model: the linear scale does not need one.
fn linear_mz_difference(
    reader: &rawbridge::bruker::tdf::TdfReader,
    linear: &LinearMzScale,
) -> Option<(f64, f64)> {
    let model = reader.mz_model(reader.frames().next()?.id).ok()?;
    [400.0, 600.0, 800.0, 1000.0, 1200.0_f64]
        .into_iter()
        .filter_map(|mz| {
            let calibrated = model.mz(linear.tof_index(mz)).ok()?;
            Some(((mz / calibrated - 1.0) * 1e6, mz))
        })
        .max_by(|a, b| a.0.abs().total_cmp(&b.0.abs()))
}

/// What to tell the user of a run whose linear m/z scale is far from its calibration.
fn linear_scale_warning(
    reader: &rawbridge::bruker::tdf::TdfReader,
    linear: &LinearMzScale,
) -> Option<String> {
    let (ppm, mz) = linear_mz_difference(reader, linear)?;
    (ppm.abs() > LINEAR_MZ_WARNING_PPM).then(|| {
        format!(
            "the linear m/z scale differs from the calibration stored in this file by {ppm:+.1} \
             ppm at m/z {mz}, so identifications and MS1 quantification can be lost; set \
             `bruker_config.mz_scale` to \"calibrated\""
        )
    })
}

/// [`MzScale`] for the peaks of one frame.
enum FrameMzScale {
    Linear(LinearMzScale),
    Calibrated(MzModel),
}

impl<'a> MzScale<'a> {
    fn new(
        reader: &'a rawbridge::bruker::tdf::TdfReader,
        scale: BrukerMzScale,
    ) -> Result<Self, crate::Error> {
        if reader.calibration_state().is_none() && scale == BrukerMzScale::Linear {
            return Ok(Self::Linear(reader.linear_mz_scale()?));
        }
        // An unsupported calibration model stops the search here, not frame by frame.
        if let Some(frame) = reader.frames().next() {
            reader.mz_model(frame.id)?;
        }
        Ok(Self::Calibrated(reader))
    }

    /// A recorded m/z of `frame` (a precursor or an isolation window edge), which is on the
    /// acquisition's calibration, on the scale of the spectra: through the TOF index to the
    /// calibration state. Unchanged without a state.
    fn recorded(&self, frame: u64, mz: f64) -> Result<f64, String> {
        match self {
            Self::Linear(_) => Ok(mz),
            Self::Calibrated(reader) => reader
                .recalibrated_mz(frame, mz)
                .map_err(|e| format!("m/z {mz} of frame {frame}: {e}")),
        }
    }

    /// [`Self::recorded`] for both edges of an isolation window.
    fn recorded_window(
        &self,
        frame: u64,
        window: IsolationWindow,
    ) -> Result<IsolationWindow, String> {
        Ok(match self {
            Self::Calibrated(reader) if reader.calibration_state().is_some() => {
                IsolationWindow::from_bounds(
                    self.recorded(frame, window.lower)?,
                    self.recorded(frame, window.upper)?,
                    window.collision_energy,
                )
            }
            _ => window,
        })
    }

    fn frame(&self, id: u64) -> Result<FrameMzScale, String> {
        Ok(match self {
            Self::Linear(scale) => FrameMzScale::Linear(*scale),
            Self::Calibrated(reader) => {
                FrameMzScale::Calibrated(reader.mz_model(id).map_err(|e| e.to_string())?)
            }
        })
    }

    /// m/z of the peaks of one spectrum, whose TOF indices were summed over `frames`. With
    /// calibrated m/z each peak gets the mean of the m/z values its frames give that index.
    /// Consecutive frames differ by far less than one TOF bin.
    fn spectrum(&self, frames: &[u64], tof_indices: &[u32]) -> Result<Vec<f32>, String> {
        if let Self::Linear(scale) = self {
            return Ok(tof_indices
                .iter()
                .map(|&tof| scale.mz(f64::from(tof)) as f32)
                .collect());
        }
        let models = frames
            .iter()
            .map(|&id| self.frame(id))
            .collect::<Result<Vec<_>, _>>()?;
        tof_indices
            .iter()
            .map(|&tof| {
                let sum: f64 = models.iter().map(|model| model.mz(tof)).sum();
                let mz = (sum / models.len() as f64) as f32;
                mz.is_finite()
                    .then_some(mz)
                    .ok_or_else(|| format!("TOF index {tof} is outside the m/z calibration"))
            })
            .collect()
    }
}

impl FrameMzScale {
    /// NaN for a TOF index outside the calibration's domain.
    fn mz(&self, tof: u32) -> f64 {
        match self {
            Self::Linear(scale) => scale.mz(f64::from(tof)),
            Self::Calibrated(model) => model.mz(f64::from(tof)).unwrap_or(f64::NAN),
        }
    }
}

/// The scan range `begin..end` of `frame`, or an error if the frame has fewer scans.
fn scan_slice(frame: &Frame, begin: usize, end: usize) -> Result<(&[u32], &[u32]), String> {
    let (Some(&start), Some(&stop)) = (frame.scan_offsets.get(begin), frame.scan_offsets.get(end))
    else {
        return Err(format!(
            "frame {} has {} scans, scans {begin}..{end} were requested",
            frame.id,
            frame.scan_count()
        ));
    };
    if start > stop {
        return Err(format!(
            "frame {}: scans {begin}..{end} are reversed",
            frame.id
        ));
    }
    Ok((
        &frame.tof_indices[start..stop],
        &frame.intensities[start..stop],
    ))
}

/// Count of MS2 spectra that could not be read, with the first reason, logged once.
#[derive(Default)]
struct Dropped {
    count: AtomicU64,
    first: Mutex<Option<String>>,
}

impl Dropped {
    fn drop_spectrum(&self, why: String) {
        self.count.fetch_add(1, AtomicOrdering::Relaxed);
        self.first.lock().unwrap().get_or_insert(why);
    }

    /// Log the count and the first reason once; returns the count.
    fn log(self, path: &Path, what: &str) -> usize {
        let count = self.count.into_inner();
        if count > 0 {
            log::warn!(
                "{}: skipped {count} {what} spectra that could not be read, first: {}",
                path.display(),
                self.first.into_inner().unwrap().unwrap_or_default()
            );
        }
        count as usize
    }
}

impl TdfReader {
    pub fn parse(
        &self,
        path_name: impl AsRef<Path>,
        file_id: usize,
        config: BrukerProcessingConfig,
        requires_ms1: bool,
    ) -> Result<Vec<RawSpectrum>, crate::Error> {
        self.parse_counted(path_name, file_id, config, requires_ms1)
            .map(|(spectra, _)| spectra)
    }

    /// [`Self::parse`], also returning how many spectra could not be read
    /// and were left out (a frame that fails to decode, a precursor whose
    /// frames are missing).
    pub fn parse_counted(
        &self,
        path_name: impl AsRef<Path>,
        file_id: usize,
        config: BrukerProcessingConfig,
        requires_ms1: bool,
    ) -> Result<(Vec<RawSpectrum>, crate::UnreadableSpectra), crate::Error> {
        let path = path_name.as_ref();
        let mut unreadable = crate::UnreadableSpectra::default();
        // timsrust's detection order: TDF, then TSF, then miniTDF.
        let Some(tdf) = analysis_tdf(path) else {
            if let Some(directory) = crate::bruker_formats::tsf_directory(path) {
                return crate::bruker_formats::read_tsf(path, &directory, file_id, requires_ms1)
                    .map(|spectra| (spectra, unreadable));
            }
            if let Some(directory) = crate::bruker_formats::minitdf_directory(path)? {
                return crate::bruker_formats::read_minitdf(
                    path,
                    &directory,
                    file_id,
                    requires_ms1,
                )
                .map(|spectra| (spectra, unreadable));
            }
            return Err(crate::Error::Unsupported(format!(
                "{}: not a Bruker TDF, TSF or miniTDF acquisition (a .d directory with \
                 analysis.tdf and analysis.tdf_bin, or analysis.tsf and analysis.tsf_bin, or a \
                 directory with ms2spectrum.bin and ms2spectrum.parquet); timsrust parquet \
                 spectra are not supported",
                path.display()
            )));
        };
        let directory = tdf.parent().expect("analysis.tdf lives in a .d directory");
        let reader = rawbridge::bruker::tdf::TdfReader::open(directory)?;
        if let Some(state) = reader.calibration_state() {
            log::info!(
                "{}: applying calibration state {} of calibration.sqlite, written by {}",
                path.display(),
                state.id(),
                state.source()
            );
            if config.ion_mobility_scale == BrukerMobilityScale::Linear {
                log::warn!(
                    "{}: `bruker_config.ion_mobility_scale` is \"linear\", so ion mobilities \
                     ignore the recalibration of this run; only m/z values use it",
                    path.display()
                );
            }
        }
        let scale = MobilityScale::new(path, &reader, config.ion_mobility_scale)?;
        let mz_scale = MzScale::new(&reader, config.mz_scale)?;
        if let MzScale::Linear(linear) = &mz_scale {
            if let Some(message) = linear_scale_warning(&reader, linear) {
                // A search can read a file more than once.
                if first_time(&LINEAR_MZ_WARNED, path) {
                    log::warn!("{}: {message}", path.display());
                }
            }
        }
        let (mut spectra, ms2_unreadable) = match reader.acquisition_type() {
            AcquisitionType::DdaPasef => {
                self.read_dda_spectra(path, file_id, &reader, &mz_scale, &scale, config.ms2)?
            }
            AcquisitionType::DiaPasef => {
                self.read_dia_spectra(path, file_id, &reader, &mz_scale, &scale, config.ms2)?
            }
            AcquisitionType::Unknown => {
                return Err(crate::Error::Unsupported(format!(
                    "{}: the acquisition is neither ddaPASEF nor diaPASEF",
                    path.display()
                )))
            }
        };
        unreadable.ms2 = ms2_unreadable;
        if requires_ms1 {
            let (ms1s, ms1_unreadable) = self.read_ms1_spectra(
                path,
                file_id,
                &reader,
                &mz_scale,
                config.ms1,
                config.denoise,
                &scale,
            )?;
            spectra.extend(ms1s);
            unreadable.ms1 = ms1_unreadable;
        }

        Ok((spectra, unreadable))
    }

    #[allow(clippy::too_many_arguments)]
    fn read_ms1_spectra(
        &self,
        path: &Path,
        file_id: usize,
        reader: &rawbridge::bruker::tdf::TdfReader,
        mz_scale: &MzScale,
        config: BrukerMS1CentoidingConfig,
        denoise: BrukerDenoiseConfig,
        scale: &MobilityScale,
    ) -> Result<(Vec<RawSpectrum>, usize), crate::Error> {
        let start = std::time::Instant::now();
        let dropped = Dropped::default();
        // The denoiser borrows its parameters, so both live for the whole read.
        let denoise_params = denoise.enabled.then(|| denoise.params());
        let denoiser = match &denoise_params {
            Some(params) => Some(params.denoiser(&reader.directory().join("analysis.tdf"))?),
            None => None,
        };
        let raw_points = AtomicU64::new(0);
        let kept_points = AtomicU64::new(0);
        let tol_ppm = config.mz_ppm;
        let im_tol_pct = config.ims_pct;

        let frames: Vec<(u64, f64, usize)> = reader
            .frames()
            .filter(|info| info.ms_level() == Some(1))
            .map(|info| (info.id, info.retention_time_seconds, info.scan_count))
            .collect();
        let ms1_spectra: Vec<RawSpectrum> = frames
            .par_iter()
            .map_init(
                || PeakBuffer::with_capacity(2 * MAX_PEAKS),
                |buffer, &(id, rt, num_scans)| match reader
                    .read_frame(id)
                    .map_err(|e| e.to_string())
                    .and_then(|frame| Ok((frame, mz_scale.frame(id)?)))
                {
                    Ok((frame, frame_mz)) => {
                        let tof_to_mz = |tof| frame_mz.mz(tof) as f32;
                        buffer.clear();
                        let survivors = match &denoiser {
                            Some(denoiser) => {
                                let survivors = denoise_frame(denoiser, &frame, num_scans)?;
                                raw_points.fetch_add(
                                    frame.intensities.len() as u64,
                                    AtomicOrdering::Relaxed,
                                );
                                kept_points
                                    .fetch_add(survivors.len() as u64, AtomicOrdering::Relaxed);
                                Some(survivors)
                            }
                            None => None,
                        };
                        let survivors = survivors.as_deref();
                        // Convert every scan before centroiding so the reported
                        // mobility is an average of calibrated values.
                        match scale {
                            MobilityScale::Calibrated { calibration, .. } => {
                                let model = calibration.frame(id as usize);
                                buffer.load(
                                    &frame,
                                    survivors,
                                    |scan| model.one_over_k0(scan as f64) as f32,
                                    tof_to_mz,
                                )
                            }
                            MobilityScale::Recalibrated { calibration, .. } => {
                                let mobility = (0..frame.scan_count())
                                    .map(|scan| calibration.one_over_k0(id, scan as f64))
                                    .collect::<Result<Vec<f64>, _>>();
                                let mobility = match mobility {
                                    Ok(mobility) => mobility,
                                    Err(why) => {
                                        dropped.drop_spectrum(format!("frame {id}: {why}"));
                                        return Ok(None);
                                    }
                                };
                                buffer.load(
                                    &frame,
                                    survivors,
                                    |scan| mobility[scan] as f32,
                                    tof_to_mz,
                                )
                            }
                            MobilityScale::Linear(linear) => buffer.load(
                                &frame,
                                survivors,
                                |scan| {
                                    let scan =
                                        u32::try_from(scan).expect("scan index exceeds u32 range");
                                    linear.one_over_k0(scan) as f32
                                },
                                tof_to_mz,
                            ),
                        }

                        // Squash the mobility dimension
                        let (mz, (intensity, mobility)): (Vec<f32>, (Vec<f32>, Vec<f32>)) =
                            buffer.fastcentroid_frame(tol_ppm, im_tol_pct);

                        let scan_start_time = rt as f32 / 60.0;
                        let ion_injection_time = 100.0; // This is made up, in theory we can read
                                                        // if from the tdf file
                        let total_ion_current = intensity.iter().sum::<f32>();

                        let spec = RawSpectrum {
                            file_id,
                            precursors: vec![],
                            representation: Representation::Centroid,
                            scan_start_time,
                            ion_injection_time,
                            mz,
                            ms_level: 1,
                            id: id.to_string(),
                            intensity,
                            total_ion_current,
                            fragment_charges: None,
                            mobility: Some(mobility),
                            acquisition: TIMS_TOF,
                            ms1_scan: Default::default(),
                            scan_window: None,
                            metadata_only: false,
                        };
                        Ok(Some(spec))
                    }
                    Err(x) => {
                        dropped.drop_spectrum(format!("frame {id}: {x}"));
                        Ok(None)
                    }
                },
            )
            .filter_map(Result::transpose)
            .collect::<Result<_, DenoiseError>>()?;
        let unreadable = dropped.log(path, "MS1");
        log::info!(
            "read {} ms1 spectra in {:#?}",
            ms1_spectra.len(),
            start.elapsed()
        );
        if denoiser.is_some() {
            let raw = raw_points.into_inner();
            let kept = kept_points.into_inner();
            log::info!(
                "{}: denoising kept {kept} of {raw} MS1 points ({:.1}%)",
                path.display(),
                100.0 * kept as f64 / raw.max(1) as f64
            );
        }
        Ok((ms1_spectra, unreadable))
    }

    /// ddaPASEF spectra, one per precursor, in precursor `Id` order. The id is
    /// the precursor `Id`.
    fn read_dda_spectra(
        &self,
        path: &Path,
        file_id: usize,
        reader: &rawbridge::bruker::tdf::TdfReader,
        mz_scale: &MzScale,
        scale: &MobilityScale,
        ms2: BrukerSpectrumConfig,
    ) -> Result<(Vec<RawSpectrum>, usize), crate::Error> {
        let start = std::time::Instant::now();
        let rows = reader.pasef_frame_msms_info()?;
        // timsrust paired the n-th spectrum with the n-th Precursors row; pairing by
        // Id is the same when every precursor has PASEF rows, and correct otherwise.
        let precursors: HashMap<u64, rawbridge::bruker::tdf::Precursor> = reader
            .precursors()?
            .into_iter()
            .map(|precursor| (precursor.id, precursor))
            .collect();
        let processing = ms2.spectrum_processing_params;
        let dropped = Dropped::default();
        let spectra: Vec<RawSpectrum> = tdf_spectra::dda_groups(&rows)
            .par_iter()
            .filter_map(|(id, indices)| {
                let spectrum = (|| {
                    let precursor = precursors
                        .get(id)
                        .ok_or_else(|| format!("precursor {id} is not in Precursors"))?;
                    let parent = precursor
                        .parent
                        .ok_or_else(|| format!("precursor {id} has no Parent frame"))?;
                    let scan = precursor
                        .scan_number
                        .ok_or_else(|| format!("precursor {id} has no ScanNumber"))?;
                    let rt = reader
                        .frame(parent)
                        .ok_or_else(|| format!("precursor {id}: unknown Parent frame {parent}"))?
                        .retention_time_seconds;
                    let mut tofs = Vec::new();
                    let mut intensities = Vec::new();
                    let mut frames = Vec::new();
                    let mut last = &rows[indices[0]];
                    for &index in indices {
                        let row = &rows[index];
                        last = row;
                        let frame = reader.read_frame(row.frame).map_err(|e| e.to_string())?;
                        if frame.intensities.is_empty() {
                            continue;
                        }
                        let (t, i) = scan_slice(
                            &frame,
                            row.scan_num_begin as usize,
                            row.scan_num_end as usize,
                        )?;
                        frames.push(row.frame);
                        tofs.extend_from_slice(t);
                        intensities.extend(i.iter().map(|&x| u64::from(x)));
                    }
                    let (tofs, intensities) = tdf_spectra::process(
                        tofs,
                        intensities,
                        processing.smoothing_window,
                        processing.centroiding_window,
                    );
                    let scan = scan as u32;
                    let inverse_ion_mobility =
                        scale.precursor(*id as usize, parent as usize, scan)?;
                    let mz = dda_precursor_mz(precursor.monoisotopic_mz, last.isolation_mz);
                    let precursor = Precursor {
                        mz: mz_scale.recorded(parent, mz)? as f32,
                        charge: crate::known_charge(precursor.charge),
                        intensity: Some(precursor.intensity as f32),
                        spectrum_ref: Some(parent.to_string()),
                        inverse_ion_mobility: Some(inverse_ion_mobility),
                        ..Precursor::default()
                    };
                    let window = mz_scale.recorded_window(
                        last.frame,
                        IsolationWindow::from_center(
                            last.isolation_mz,
                            last.isolation_width,
                            last.collision_energy,
                        ),
                    )?;
                    Ok::<_, String>(Self::ms2_spectrum(
                        file_id,
                        id.to_string(),
                        precursor,
                        rt,
                        window,
                        mz_scale.spectrum(&frames, &tofs)?,
                        &intensities,
                    ))
                })();
                spectrum.map_err(|why| dropped.drop_spectrum(why)).ok()
            })
            .collect();
        let unreadable = dropped.log(path, "ddaPASEF");
        log::info!(
            "read {} ddaPASEF spectra in {:#?}",
            spectra.len(),
            start.elapsed()
        );
        Ok((spectra, unreadable))
    }

    /// diaPASEF MS2 spectra, one per window split, with the window center as the precursor
    /// m/z and the full window as the isolation window. The id is the spectrum index.
    ///
    /// timsrust 0.6's `SpectrumReader` sent diaPASEF to its precursor-anchored centroid
    /// reader, which ignores `bruker_config.ms2`; Sage used its TDF window reader
    /// instead, reproduced here: one spectrum per diaPASEF window, split by
    /// `ms2.frame_splitting_params`.
    fn read_dia_spectra(
        &self,
        path: &Path,
        file_id: usize,
        reader: &rawbridge::bruker::tdf::TdfReader,
        mz_scale: &MzScale,
        scale: &MobilityScale,
        ms2: BrukerSpectrumConfig,
    ) -> Result<(Vec<RawSpectrum>, usize), crate::Error> {
        let start = std::time::Instant::now();
        let failed =
            |why: String| crate::Error::Unsupported(format!("{}: diaPASEF {why}", path.display()));
        let groups = tdf_spectra::quad_groups(&reader.dia_frame_msms_windows()?)
            .map_err(|why| failed(format!("windows could not be read: {why}")))?;
        let (per_window, expansion) = ms2.splitting();
        // UniformMobility splits on timsrust's uncalibrated linear scale, also in a recalibrated
        // run, for which the reader itself no longer offers it.
        let mobility = match reader.calibration_state() {
            None => reader.linear_mobility_scale()?,
            Some(_) => {
                let (lower, upper) = reader.global_metadata().one_over_k0_acq_range()?;
                let last = reader.max_scan_count().saturating_sub(1) as u32;
                rawbridge::bruker::tdf::LinearMobilityScale::new(lower, upper, last)?
            }
        };
        let slices = tdf_spectra::dia_slices(
            &reader.dia_frame_msms_info()?,
            &groups,
            per_window,
            expansion,
            &mobility,
        )
        .map_err(|why| failed(format!("windows could not be read: {why}")))?;
        let processing = ms2.spectrum_processing_params;
        let dropped = Dropped::default();
        // Consecutive slices of one frame share a frame read.
        let mut by_frame: Vec<(usize, &[DiaSlice])> = Vec::new();
        let mut offset = 0;
        for chunk in slices.chunk_by(|a, b| a.frame == b.frame) {
            by_frame.push((offset, chunk));
            offset += chunk.len();
        }
        let spectra: Vec<RawSpectrum> = by_frame
            .par_iter()
            .flat_map_iter(|&(offset, chunk)| {
                let frame_id = chunk[0].frame;
                let frame = reader.read_frame(frame_id).map_err(|e| e.to_string());
                // timsrust took the retention time of the frame before (Id - 1).
                let rt = reader
                    .frame(frame_id.wrapping_sub(1))
                    .map(|info| info.retention_time_seconds)
                    .ok_or_else(|| format!("frame {frame_id} has no preceding frame"));
                let dropped = &dropped;
                chunk.iter().enumerate().filter_map(move |(k, slice)| {
                    let index = offset + k;
                    let spectrum = (|| {
                        let frame = frame.as_ref().map_err(Clone::clone)?;
                        let rt = rt.clone()?;
                        let (t, i) = scan_slice(frame, slice.scan_start, slice.scan_end)?;
                        let (tofs, intensities) = tdf_spectra::process(
                            t.to_vec(),
                            i.iter().map(|&x| u64::from(x)).collect(),
                            processing.smoothing_window,
                            processing.centroiding_window,
                        );
                        let scan = ((slice.scan_start + slice.scan_end) as f32 / 2.0) as u32;
                        let isolated = mz_scale.recorded_window(slice.frame, slice.window)?;
                        let precursor = Precursor {
                            mz: isolated.center() as f32,
                            spectrum_ref: Some(slice.frame.to_string()),
                            inverse_ion_mobility: Some(scale.precursor(
                                index,
                                slice.frame as usize,
                                scan,
                            )?),
                            ..Precursor::default()
                        };
                        let window = IsolationWindow::from_center(
                            isolated.center(),
                            isolated.width(),
                            isolated.collision_energy,
                        );
                        Ok::<_, String>(Self::ms2_spectrum(
                            file_id,
                            index.to_string(),
                            precursor,
                            rt,
                            window,
                            mz_scale.spectrum(&[slice.frame], &tofs)?,
                            &intensities,
                        ))
                    })();
                    spectrum.map_err(|why| dropped.drop_spectrum(why)).ok()
                })
            })
            .collect();
        let unreadable = dropped.log(path, "diaPASEF");
        log::info!(
            "read {} diaPASEF window spectra in {:#?}",
            spectra.len(),
            start.elapsed()
        );
        Ok((spectra, unreadable))
    }

    #[allow(clippy::too_many_arguments)]
    fn ms2_spectrum(
        file_id: usize,
        id: String,
        mut precursor: Precursor,
        rt_seconds: f64,
        window: IsolationWindow,
        mz: Vec<f32>,
        intensities: &[u64],
    ) -> RawSpectrum {
        let isolation_width = window.width();
        precursor.isolation_window = Some(Tolerance::Da(
            -isolation_width as f32 / 2.0,
            isolation_width as f32 / 2.0,
        ));
        RawSpectrum {
            file_id,
            precursors: vec![precursor],
            representation: Representation::Centroid,
            scan_start_time: rt_seconds as f32 / 60.0,
            ion_injection_time: rt_seconds as f32,
            total_ion_current: 0.0,
            mz,
            ms_level: 2,
            id,
            // timsrust reported f64 intensities; keep its double rounding.
            intensity: intensities
                .iter()
                .map(|&value| value as f64 as f32)
                .collect(),
            fragment_charges: None,
            mobility: None,
            acquisition: TIMS_TOF,
            ms1_scan: Default::default(),
            scan_window: None,
            metadata_only: false,
        }
    }
}

/// Denoise one MS1 frame, returning its surviving `(scan, tof, intensity)` points.
///
/// LZF frames can store more scans than `Frames.NumScans`; trailing empty
/// scans beyond it are dropped so the denoiser sees the frame's real extent.
fn denoise_frame(
    denoiser: &Ms1Denoiser<'_>,
    frame: &Frame,
    num_scans: usize,
) -> Result<Vec<(u32, u32, u32)>, DenoiseError> {
    if frame.intensities.is_empty() {
        return Ok(Vec::new());
    }
    let mut offsets = frame.scan_offsets.as_slice();
    while offsets.len() > num_scans + 1 && offsets[offsets.len() - 1] == offsets[offsets.len() - 2]
    {
        offsets = &offsets[..offsets.len() - 1];
    }
    denoiser.denoise(
        frame.id as usize,
        offsets,
        frame.tof_indices.clone(),
        frame.intensities.clone(),
    )
}

#[derive(Clone, Copy)]
struct ImsPeak {
    mz: f32,
    intensity: f32,
    im: f32,
}
const MAX_PEAKS: usize = 10_000;

/// Buffer that gets re-used on each thread to store the intermediates
/// of the centroiding for a single frame.
#[derive(Clone)]
struct PeakBuffer {
    peaks: Vec<ImsPeak>,
    order: Vec<usize>,
    agg_buff: Vec<ImsPeak>,
}

impl PeakBuffer {
    fn with_capacity(capacity: usize) -> Self {
        Self {
            peaks: Vec::with_capacity(capacity),
            order: Vec::with_capacity(capacity),
            agg_buff: Vec::with_capacity(MAX_PEAKS),
        }
    }

    fn with_frame(
        &mut self,
        frame: &Frame,
        scan_to_im: impl Fn(usize) -> f32,
        tof_to_mz: impl Fn(u32) -> f32,
    ) {
        let expect_len = frame.tof_indices.len();
        self.expand_to_capacity(expect_len);

        let mz_iter = frame.tof_indices.iter().map(|&index| tof_to_mz(index));
        let intensities_iter = frame.intensities.iter().map(|&value| value as f32);
        let imss_iter = Self::expand_mobility_iter(&frame.scan_offsets, &scan_to_im);

        let peak_iter = mz_iter
            .zip(intensities_iter)
            .zip(imss_iter)
            .map(|((mz, intensity), im)| ImsPeak { mz, intensity, im });
        self.peaks.extend(peak_iter);
        assert_eq!(self.peaks.len(), expect_len);
        self.sort_and_order();
    }

    /// Load the frame's raw points, or only `survivors` of denoising when set.
    fn load(
        &mut self,
        frame: &Frame,
        survivors: Option<&[(u32, u32, u32)]>,
        scan_to_im: impl Fn(usize) -> f32,
        tof_to_mz: impl Fn(u32) -> f32,
    ) {
        match survivors {
            Some(survivors) => self.with_survivors(survivors, scan_to_im, tof_to_mz),
            None => self.with_frame(frame, scan_to_im, tof_to_mz),
        }
    }

    /// Load denoised `(scan, tof, intensity)` points, which arrive in scan order.
    fn with_survivors(
        &mut self,
        survivors: &[(u32, u32, u32)],
        scan_to_im: impl Fn(usize) -> f32,
        tof_to_mz: impl Fn(u32) -> f32,
    ) {
        self.expand_to_capacity(survivors.len());
        let mut current = None;
        let mut im = 0.0;
        for &(scan, tof, intensity) in survivors {
            if current != Some(scan) {
                current = Some(scan);
                im = scan_to_im(scan as usize);
            }
            self.peaks.push(ImsPeak {
                mz: tof_to_mz(tof),
                intensity: intensity as f32,
                im,
            });
        }
        self.sort_and_order();
    }

    fn sort_and_order(&mut self) {
        // A corrupt frame, or a degenerate m/z calibration, can decode to a
        // non-finite m/z. Such a point has no position in the m/z ordering the
        // rest of this type binary searches on, and `fastcentroid_frame` can
        // neither window nor accumulate it, so drop it rather than abort the
        // whole run on one bad point.
        let decoded = self.peaks.len();
        self.peaks.retain(|peak| peak.mz.is_finite());
        let dropped = decoded - self.peaks.len();
        if dropped > 0 {
            log::warn!("dropped {dropped} of {decoded} peaks with a non-finite m/z");
        }

        // sort by mz ... bc binary searching on the mz space
        // for neighbors is the fastest way to find neighbors that I have tried.
        // `total_cmp` rather than `partial_cmp().unwrap()`: the unwrap panicked
        // on a non-finite m/z, naming no file or frame.
        self.peaks.sort_by(|a, b| a.mz.total_cmp(&b.mz));

        // The "order" is sorted by intensity
        // This will be used later during the centroiding (for details check that implementation)
        self.order.extend(0..self.len());
        self.order.sort_unstable_by(|&a, &b| {
            self.peaks[b]
                .intensity
                .partial_cmp(&self.peaks[a].intensity)
                .unwrap_or(Ordering::Equal)
        });
    }

    fn clear(&mut self) {
        self.peaks.clear();
        self.order.clear();
        self.agg_buff.clear();
    }

    fn expand_to_capacity(&mut self, capacity: usize) {
        if capacity <= self.len() {
            return;
        }
        let diff = capacity - self.len();
        // Grow by whatever is the largest 20% of the current capacity
        // or the difference.
        let diff = diff.max(self.len() / 5);

        self.peaks.reserve(diff);
        self.order.reserve(diff);
        self.agg_buff.reserve(capacity);
    }

    fn len(&self) -> usize {
        self.peaks.len()
    }

    /// Expand the scan offset slice to mobilities.
    ///
    /// The scan offsets is in essence a run-length
    /// encoded vector of scan numbers that can be converter to the 1/k0
    /// values.
    ///
    /// Essentially ... the slice [0,4,5,5], would expand to
    /// [0,0,0,0,1]; 0 to 4 have index 0, 4 to 5 have index 1, 5 to 5 would
    /// have index 2 but its empty!
    ///
    /// Then this index can be converted to 1/K0.
    fn expand_mobility_iter<'a>(
        scan_offsets: &'a [usize],
        scan_to_im: &'a impl Fn(usize) -> f32,
    ) -> impl Iterator<Item = f32> + 'a {
        scan_offsets
            .windows(2)
            .enumerate()
            .filter_map(|(scan, w)| {
                let (lo, hi) = (w[0], w[1]);
                (hi > lo).then(|| (scan_to_im(scan), lo, hi))
            })
            .flat_map(|(im, lo, hi)| (lo..hi).map(move |_| im))
    }

    /// Centroiding of the IM-containing spectra
    ///
    /// This is a very rudimentary centroiding algorithm but... it seems to work well.
    /// It iterativelty goes over the peaks in decreasing intensity order and
    /// accumulates the intensity of the peaks surrounding the peak. (sort of
    /// like the first pass in dbscan).
    ///
    /// The preserved mobility and mz are the ones from the apex peak.
    /// A more complex version where the weighted mean is preserved is possible
    /// but I have seen only marginal gains and a lot more complexity + time.
    ///
    /// This dramatically reduces the number of peaks in the spectra
    /// which saves a ton of memory and time when doing LFQ, since we
    /// iterate over each peak.
    fn fastcentroid_frame(
        &mut self,
        mz_tol_ppm: f32,
        im_tol_pct: f32,
    ) -> (Vec<f32>, (Vec<f32>, Vec<f32>)) {
        // Make sure the array is mz sorted ... I should delete
        // this assertions once I am confident of the implementation.
        // but tbh, its not that slow and its simple.
        assert!(
            self.peaks.windows(2).all(|x| x[0].mz <= x[1].mz),
            "mz_array is not sorted"
        );
        assert!(self.agg_buff.is_empty(), "agg_buff is not empty");

        let mut global_num_included = 0;

        let utol = mz_tol_ppm / 1e6;
        let im_tol = im_tol_pct / 100.0;

        for &idx in &self.order {
            if self.peaks[idx].intensity <= 0.0 {
                continue;
            }
            if self.agg_buff.len() > MAX_PEAKS {
                let curr_loc_int = self.peaks[idx].intensity;
                if curr_loc_int > 200.0 {
                    log::debug!(
                        "Reached limit of the agg buffer at index {}/{} curr int={}",
                        idx,
                        self.len(),
                        curr_loc_int
                    );
                }
                break;
            }

            let mz = self.peaks[idx].mz;
            let im = self.peaks[idx].im;
            let da_tol = mz * utol;
            let left_e = mz - da_tol;
            let right_e = mz + da_tol;

            let ss_start = self.peaks.partition_point(|&x| x.mz < left_e);
            let ss_end = self.peaks.partition_point(|&x| x.mz <= right_e);

            let abs_im_tol = im * im_tol;
            let left_im = im - abs_im_tol;
            let right_im = im + abs_im_tol;

            let mut curr_intensity = 0.0;

            let mut num_includable = 0;
            for i in ss_start..ss_end {
                let im_i = self.peaks[i].im;
                if (self.peaks[i].intensity > 0.0) && im_i >= left_im && im_i <= right_im {
                    curr_intensity += self.peaks[i].intensity;
                    self.peaks[i].intensity = -1.0;
                    num_includable += 1;
                }
            }

            assert!(num_includable > 0, "At least 'itself' should be included");

            self.agg_buff.push(ImsPeak {
                mz,
                intensity: curr_intensity,
                im,
            });
            global_num_included += num_includable;

            if global_num_included == self.len() {
                log::debug!("All peaks were included in the centroiding");
                break;
            }
        }

        self.agg_buff.sort_unstable_by(|a, b| a.mz.total_cmp(&b.mz));
        // println!("Centroiding: Start len: {}; end len: {};", arr_len, result.len());
        // Ultra data is usually start: 40k end 10k,
        // HT2 data is usually start 400k end 40k, limiting to 10k
        // rarely leaves peaks with intensity > 200 ... ive never seen
        // it happen. -JSP 2025-Jan

        self.agg_buff
            .drain(..)
            .map(|x| (x.mz, (x.intensity, x.im)))
            .unzip()
    }
}

/// The precursor m/z a ddaPASEF spectrum is searched at.
///
/// Bruker leaves `Precursors.MonoisotopicMz` (and `Charge`) NULL when its
/// feature finder could not assign a monoisotopic peak, about 1% of precursors
/// on a timsTOF Ultra 2 run. Such a precursor was still isolated, so it is
/// searched at the quadrupole isolation centre, with the charge left unknown so
/// the configured charge range is tried, as upstream Sage does since a9c2ecb. A
/// zero or non-finite value is treated as missing, as upstream does.
fn dda_precursor_mz(monoisotopic_mz: Option<f64>, isolation_mz: f64) -> f64 {
    match monoisotopic_mz {
        Some(mz) if mz.is_finite() && mz > 0.0 => mz,
        _ => isolation_mz,
    }
}

#[cfg(test)]
#[path = "../tests/unit/tdf.rs"]
mod tests;
