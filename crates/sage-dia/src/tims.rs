//! timsTOF diaPASEF input for pseudo-spectrum mode.
//!
//! Frames are centroided with dnoise-core's watershed centroider in integer
//! `(scan, TOF index)` space, so every centroid keeps its ion mobility. MS2
//! frames are centroided per diaPASEF box (one sub-window of a window group:
//! an m/z × 1/K0 rectangle, from `DiaFrameMsMsWindows`), as dnoise does, so no
//! centroid straddles two boxes.
//!
//! koth then links MS1 centroids into hills by m/z and ion mobility, groups
//! them into isotope features with an ion-mobility apex, and detects MS2 hills
//! per box. MS1 frames are streamed in chunks; MS2 frames are read one window
//! group at a time, so only one group's centroids are in memory at once.

use crate::hills::Channel;
use crate::pipeline::RunHills;
use crate::pseudo::PrecursorTrace;
use anyhow::{anyhow, Context};
use dnoise_core::{
    filter::filter_iterated, halo::horizontal_halo_keep_mask, watershed::watershed_centroid,
    FilterParams, FlatFrame, HaloParams, MsmsFilterParams, WatershedParams,
};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap};
use std::path::Path;
use std::sync::Mutex;
use std::time::Instant;

use rawbridge::bruker::tdf::{
    AcquisitionType, Frame, LinearMobilityScale, LinearMzScale, TdfReader,
};
use sage_cloudpath::tims_mobility::RecalibratedMobility;

/// Guard against pathological frames (same cap as dnoise).
const MAX_CENTROIDS: usize = 100_000;
/// MS1 frames centroided in parallel per streamed chunk.
const CHUNK: usize = 64;

/// Is `path` a Bruker timsTOF `.d` directory with TDF data?
pub fn is_tdf(path: &Path) -> bool {
    path.join("analysis.tdf").is_file()
}

/// Conversion of TOF indices to m/z and scans to 1/K0.
enum Scales<'a> {
    /// timsrust's uncalibrated scales, one pair for the whole run.
    Linear {
        mz: LinearMzScale,
        im: LinearMobilityScale,
    },
    /// The calibration state of a recalibrated run (`calibration.sqlite`), per frame.
    Recalibrated {
        reader: &'a TdfReader,
        im: RecalibratedMobility,
    },
}

impl<'a> Scales<'a> {
    fn new(reader: &'a TdfReader) -> anyhow::Result<Self> {
        Ok(match reader.calibration_state() {
            Some(_) => Self::Recalibrated {
                reader,
                im: RecalibratedMobility::new(reader).context("no ion mobility recalibration")?,
            },
            None => Self::Linear {
                mz: reader.linear_mz_scale().context("no m/z scale")?,
                im: reader
                    .linear_mobility_scale()
                    .context("no ion mobility scale")?,
            },
        })
    }

    fn one_over_k0(&self, frame: u64, scan: u32) -> Result<f32, String> {
        Ok(match self {
            Self::Linear { im, .. } => im.one_over_k0(f64::from(scan)) as f32,
            Self::Recalibrated { im, .. } => im.one_over_k0(frame, f64::from(scan))? as f32,
        })
    }

    /// A recorded isolation window edge, which is on the acquisition's calibration, on the scale
    /// of the spectra.
    fn recorded(&self, frame: u64, mz: f64) -> Result<f64, String> {
        match self {
            Self::Linear { .. } => Ok(mz),
            Self::Recalibrated { reader, .. } => reader
                .recalibrated_mz(frame, mz)
                .map_err(|e| format!("m/z {mz} of frame {frame}: {e}")),
        }
    }

    /// m/z of `tof_indices` of `frame`.
    fn mz(&self, frame: u64, tof_indices: impl Iterator<Item = u32>) -> Result<Vec<f32>, String> {
        match self {
            Self::Linear { mz, .. } => Ok(tof_indices
                .map(|tof| mz.mz(f64::from(tof)) as f32)
                .collect()),
            Self::Recalibrated { reader, .. } => {
                let model = reader.mz_model(frame).map_err(|e| e.to_string())?;
                tof_indices
                    .map(|tof| model.mz(f64::from(tof)).map(|mz| mz as f32))
                    .collect::<Result<_, _>>()
                    .map_err(|e| e.to_string())
            }
        }
    }
}

struct Centroider<'a> {
    scales: Scales<'a>,
    ms1_filter: FilterParams,
    ms2_filter: FilterParams,
    halo: HaloParams,
    params: WatershedParams,
}

impl Centroider<'_> {
    /// Watershed-centroid the scans `lo..hi` of `frame` into koth peaks
    /// (sorted by m/z, intensity corrected for the frame's accumulation time).
    fn centroid(
        &self,
        frame: &Frame,
        factor: f32,
        lo: usize,
        hi: usize,
        ms2: bool,
    ) -> Result<Vec<koth_core::Peak>, String> {
        let offsets = &frame.scan_offsets;
        if offsets.len() < 2 {
            return Ok(Vec::new());
        }
        let n = offsets.len() - 1;
        let (lo, hi) = (lo.min(n), hi.min(n));
        if hi <= lo {
            return Ok(Vec::new());
        }
        let (tofs, ints) = (&frame.tof_indices, &frame.intensities);
        // The slice in a local scan origin, so the filters cannot link across
        // a box edge (as dnoise's `filter_per_window`).
        let len = offsets[hi] - offsets[lo];
        let mut flat = FlatFrame {
            frame_id: 0,
            num_scans: hi - lo,
            scan: Vec::with_capacity(len),
            tof: Vec::with_capacity(len),
            intensity: Vec::with_capacity(len),
        };
        for scan in lo..hi {
            for k in offsets[scan]..offsets[scan + 1] {
                flat.scan.push((scan - lo) as u32);
                flat.tof.push(tofs[k]);
                flat.intensity.push(ints[k]);
            }
        }
        // dnoise stage 1 (vertical-IM filter; its MS/MS knobs for MS2) and
        // stage 2 (horizontal halo), then watershed, all with dnoise defaults.
        let filter = if ms2 {
            &self.ms2_filter
        } else {
            &self.ms1_filter
        };
        let mut keep = filter_iterated(&flat, filter);
        let idx: Vec<usize> = (0..flat.len()).filter(|&i| keep[i]).collect();
        let pick = |v: &[u32]| idx.iter().map(|&i| v[i]).collect::<Vec<u32>>();
        let (s, t, n) = (pick(&flat.scan), pick(&flat.tof), pick(&flat.intensity));
        let halo = horizontal_halo_keep_mask(&s, &t, &n, flat.num_scans, &self.halo);
        for (k, &i) in idx.iter().enumerate() {
            keep[i] &= halo[k];
        }
        let points: Vec<(u32, u32, u32)> = (0..flat.len())
            .filter(|&i| keep[i])
            .map(|i| (flat.scan[i] + lo as u32, flat.tof[i], flat.intensity[i]))
            .collect();
        drop(flat);
        let mut centroids = watershed_centroid(&points, &self.params, MAX_CENTROIDS);
        centroids.retain(|p| p.2 > 0);
        let mz = self.scales.mz(frame.id, centroids.iter().map(|p| p.1))?;
        let mut peaks = centroids
            .into_iter()
            .zip(mz)
            .map(|((scan, _, intensity), mz)| {
                Ok(koth_core::Peak {
                    mz,
                    intensity: intensity as f32 * factor,
                    ion_mobility: self.scales.one_over_k0(frame.id, scan)?,
                })
            })
            .collect::<Result<Vec<_>, String>>()?;
        peaks.sort_by(|a, b| a.mz.total_cmp(&b.mz));
        Ok(peaks)
    }
}

fn spectrum(
    index: usize,
    rt: f64,
    ms_level: u8,
    peaks: Vec<koth_core::Peak>,
    window: Option<koth_core::IsolationWindow>,
) -> koth_core::Spectrum {
    koth_core::Spectrum {
        scan_index: index,
        retention_time: rt,
        peaks,
        ms_level,
        isolation_window: window,
        faims_cv: None,
    }
}

/// One diaPASEF box: scan range and isolation window within a window group.
struct DiaBox {
    scan_lo: usize,
    scan_hi: usize,
    lower: f64,
    upper: f64,
}

/// Detect MS1 hills + isotope features and per-box MS2 hills of a diaPASEF
/// run. Channels carry their box's m/z and 1/K0 bounds, hills and precursors
/// their ion mobility.
pub fn detect_hills(path: &Path, ms2_min_scans: u32) -> anyhow::Result<RunHills> {
    let reader =
        TdfReader::open(path).map_err(|e| anyhow!("{}: not a timsTOF .d: {e}", path.display()))?;
    let ctx = Centroider {
        scales: Scales::new(&reader)?,
        ms1_filter: FilterParams::default(),
        ms2_filter: MsmsFilterParams::default().as_filter_params(),
        halo: HaloParams::default(),
        params: WatershedParams::default(),
    };
    let kcfg = koth_core::KothConfig {
        hills_ms2: Some(koth_core::config::HillsMs2Overrides {
            min_scans: Some(ms2_min_scans as usize),
            ..Default::default()
        }),
        ..Default::default()
    };

    // Frame table without ion data: (frame id, rt in minutes, intensity factor).
    let dia = reader.acquisition_type() == AcquisitionType::DiaPasef;
    let window_groups: HashMap<u64, u32> = reader
        .dia_frame_msms_info()
        .context("cannot read DiaFrameMsMsInfo")?
        .into_iter()
        .map(|row| (row.frame, row.window_group))
        .collect();
    let mut ms1: Vec<(u64, f64, f32)> = Vec::new();
    let mut groups: BTreeMap<u32, Vec<(u64, f64, f32)>> = BTreeMap::new();
    for info in reader.frames() {
        let rt = info.retention_time_seconds / 60.0;
        let factor = info.intensity_correction_factor().unwrap_or(1.0) as f32;
        match info.ms_level() {
            Some(1) => ms1.push((info.id, rt, factor)),
            Some(2) if dia => {
                if let Some(&g) = window_groups.get(&info.id) {
                    groups.entry(g).or_default().push((info.id, rt, factor));
                }
            }
            _ => {}
        }
    }
    // diaPASEF boxes per window group, sorted by first scan.
    let mut quads: HashMap<u32, Vec<DiaBox>> = HashMap::new();
    for row in reader
        .dia_frame_msms_windows()
        .context("cannot read DiaFrameMsMsWindows")?
    {
        let half_width = row.isolation_width / 2.0;
        quads.entry(row.window_group).or_default().push(DiaBox {
            scan_lo: row.scan_num_begin as usize,
            scan_hi: row.scan_num_end as usize,
            lower: row.isolation_mz - half_width,
            upper: row.isolation_mz + half_width,
        });
    }
    for boxes in quads.values_mut() {
        boxes.sort_by_key(|b| b.scan_lo);
    }
    ms1.sort_by(|a, b| a.1.total_cmp(&b.1));
    let error: Mutex<Option<String>> = Mutex::new(None);
    let fail = |e: String| {
        error.lock().unwrap().get_or_insert(e);
    };

    // MS1: stream chunks of frames, centroided in parallel, into koth.
    let start = Instant::now();
    let ms1_rts: Vec<f32> = ms1.iter().map(|x| x.1 as f32).collect();
    let ms1_spectra = ms1.chunks(CHUNK).flat_map(|chunk| {
        chunk
            .par_iter()
            .map(|&(index, rt, factor)| {
                let peaks = match reader
                    .read_frame(index)
                    .map_err(|e| e.to_string())
                    .and_then(|frame| ctx.centroid(&frame, factor, 0, usize::MAX, false))
                {
                    Ok(peaks) => peaks,
                    Err(e) => {
                        fail(format!("MS1 frame {index}: {e}"));
                        Vec::new()
                    }
                };
                (rt, peaks)
            })
            .collect::<Vec<_>>()
    });
    let ms1_hills = koth_core::hills::detect_hills_from_iter(
        ms1_spectra
            .enumerate()
            .map(|(i, (rt, peaks))| spectrum(i, rt, 1, peaks, None)),
        &kcfg.hills,
        &kcfg.file,
    );
    if let Some(e) = error.lock().unwrap().take() {
        return Err(anyhow!(e));
    }
    let hill_time = start.elapsed();
    let features = koth_core::run_features(&ms1_hills, &kcfg.features, &kcfg.file)?;
    log::info!(
        "timsTOF MS1: {} frames, {} hills in {:.1?}, {} isotope features in {:.1?}",
        ms1_rts.len(),
        ms1_hills.len(),
        hill_time,
        features.len(),
        start.elapsed() - hill_time
    );
    let precursors: Vec<PrecursorTrace> = features
        .iter()
        .filter_map(PrecursorTrace::from_koth)
        .collect();
    drop(features);
    let ms1 = Channel::from_hills(0.0, f64::INFINITY, ms1_rts, ms1_hills);

    // MS2: one window group at a time; its boxes' hills in parallel.
    let ms2_cfg = kcfg.ms2_hills();
    let start = Instant::now();
    let mut windows = Vec::new();
    for (g, mut frames) in groups {
        frames.sort_by(|a, b| a.1.total_cmp(&b.1));
        let boxes: Vec<DiaBox> = quads
            .get(&g)
            .map_or(&[][..], Vec::as_slice)
            .iter()
            .map(|b| {
                Ok(DiaBox {
                    lower: ctx.scales.recorded(frames[0].0, b.lower)?,
                    upper: ctx.scales.recorded(frames[0].0, b.upper)?,
                    ..*b
                })
            })
            .collect::<Result<_, String>>()
            .map_err(|e| anyhow!(e))?;
        // [frame][box] centroids.
        let per_frame: Vec<Vec<Vec<koth_core::Peak>>> = frames
            .par_iter()
            .map(|&(index, _, factor)| {
                let per_box = reader
                    .read_frame(index)
                    .map_err(|e| e.to_string())
                    .and_then(|frame| {
                        boxes
                            .iter()
                            .map(|b| ctx.centroid(&frame, factor, b.scan_lo, b.scan_hi, true))
                            .collect::<Result<Vec<_>, _>>()
                    });
                per_box.unwrap_or_else(|e| {
                    fail(format!("MS2 frame {index}: {e}"));
                    boxes.iter().map(|_| Vec::new()).collect()
                })
            })
            .collect();
        if let Some(e) = error.lock().unwrap().take() {
            return Err(anyhow!(e));
        }
        let rts: Vec<f32> = frames.iter().map(|x| x.1 as f32).collect();
        let mut per_box: Vec<Vec<Vec<koth_core::Peak>>> = boxes
            .iter()
            .map(|_| Vec::with_capacity(frames.len()))
            .collect();
        for frame in per_frame {
            for (k, peaks) in frame.into_iter().enumerate() {
                per_box[k].push(peaks);
            }
        }
        let channels: Vec<Channel> = per_box
            .into_par_iter()
            .zip(boxes.par_iter())
            .map(|(spectra, b)| {
                let iw = koth_core::IsolationWindow {
                    target: (b.lower + b.upper) / 2.0,
                    lower: b.lower,
                    upper: b.upper,
                };
                let hills = koth_core::hills::detect_ms2_hills_from_iter(
                    spectra
                        .into_iter()
                        .enumerate()
                        .map(|(i, peaks)| spectrum(i, rts[i] as f64, 2, peaks, Some(iw))),
                    &ms2_cfg,
                    &kcfg.file,
                );
                // A box is bounded in scans; its 1/K0 bounds are those of the group's first frame.
                let im = |scan: usize| ctx.scales.one_over_k0(frames[0].0, scan as u32);
                let (a, z) = (im(b.scan_lo)?, im(b.scan_hi)?);
                Ok(Channel::from_hills(b.lower, b.upper, rts.clone(), hills)
                    .with_im(a.min(z) as f64, a.max(z) as f64))
            })
            .collect::<Result<_, String>>()
            .map_err(|e| anyhow!(e))?;
        windows.extend(channels);
    }
    log::info!(
        "timsTOF MS2: {} boxes, {} hills in {:.1?}",
        windows.len(),
        windows.iter().map(|w| w.len()).sum::<usize>(),
        start.elapsed()
    );
    Ok(RunHills {
        ms1,
        windows,
        precursors,
    })
}

#[cfg(test)]
#[path = "../tests/unit/tims.rs"]
mod tests;
