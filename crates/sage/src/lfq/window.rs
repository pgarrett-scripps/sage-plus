//! Where LFQ looks for MS1 peaks: the m/z window of each file, and the file's
//! MS1 mass error it can be centered on.
//!
//! Errors are `observed - theoretical` in ppm. They are measured on MS1 peaks,
//! never on the precursor m/z a file records, which can be on another scale.

use super::LfqSettings;
use crate::mass::Tolerance;
use crate::mass_recalibration::{median, median_mad};
use crate::scoring::Feature;
use crate::spectrum::ProcessedSpectrum;
use fnv::FnvHashSet;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

/// PSMs used to measure a file's MS1 error.
const MAX_SPECTRUM_Q: f32 = 0.001;
/// Half width of the search for a precursor's MS1 peak while measuring.
const SEARCH_PPM: f32 = 30.0;
/// Fewer measured precursors leave the window as it is.
const MIN_PRECURSORS: usize = 200;
/// Half width around the center that must hold most errors.
const CENTER_PPM: f32 = 5.0;
const MIN_CENTERED_SHARE: f32 = 0.5;
/// Limits of the adaptive half width.
const MIN_ADAPTIVE_PPM: f32 = 3.0;
pub(super) const MAX_ADAPTIVE_PPM: f32 = 15.0;
/// Points used for the slope: all their pairs are compared.
const MAX_SLOPE_POINTS: usize = 1000;

/// How the m/z window of LFQ is placed around the theoretical m/z.
#[derive(
    Copy, Clone, Debug, Default, Deserialize, Eq, PartialEq, Serialize, schemars::JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum PpmWindow {
    /// `ppm_tolerance` around the theoretical m/z.
    #[default]
    Fixed,
    /// `ppm_tolerance` around the theoretical m/z plus the file's MS1 error.
    Centered,
    /// Centered, with a half width from the spread of the file's MS1 errors.
    Adaptive,
}

impl PpmWindow {
    /// Omitted from `results.json` when it is the default.
    pub(super) fn is_fixed(&self) -> bool {
        *self == Self::Fixed
    }
}

/// The m/z window of one file.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct FileWindow {
    /// Center in ppm at `pivot`, and its change per unit of mass over charge.
    offset: f32,
    slope: f32,
    pivot: f32,
    /// Masses over charge the center was measured on; constant outside.
    range: (f32, f32),
    /// Half width in ppm.
    pub ppm: f32,
    /// Precursors measured, and the MAD of their errors around the center.
    pub precursors: usize,
    pub mad: f32,
    /// False when the file keeps the fixed window.
    pub centered: bool,
}

impl FileWindow {
    pub fn fixed(ppm: f32) -> Self {
        Self {
            offset: 0.0,
            slope: 0.0,
            pivot: 0.0,
            range: (f32::NEG_INFINITY, f32::INFINITY),
            ppm,
            precursors: 0,
            mad: f32::NAN,
            centered: false,
        }
    }

    /// Expected error in ppm at a mass over charge.
    pub fn center(&self, mass: f32) -> f32 {
        self.offset + self.slope * (mass.clamp(self.range.0, self.range.1) - self.pivot)
    }

    /// `mass` without the file's error.
    pub(super) fn correct(&self, mass: f32) -> f32 {
        if self.centered {
            (f64::from(mass) / (1.0 + f64::from(self.center(mass)) * 1e-6)) as f32
        } else {
            mass
        }
    }

    /// Fit the window to `(mass over charge, error in ppm)` points.
    pub(super) fn fit(points: &mut [(f32, f32)], settings: &LfqSettings) -> Self {
        let fixed = Self {
            precursors: points.len(),
            ..Self::fixed(settings.ppm_tolerance)
        };
        if points.len() < MIN_PRECURSORS {
            return fixed;
        }
        points.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1)));
        let errors = points.iter().map(|point| point.1).collect::<Vec<_>>();
        let (offset, mad) = median_mad(&errors);
        let mut window = Self {
            offset,
            range: (points[0].0, points[points.len() - 1].0),
            pivot: points[points.len() / 2].0,
            mad,
            centered: true,
            ..fixed
        };
        if settings.ppm_window_line {
            window.slope = theil_sen(points);
            let rest = points
                .iter()
                .map(|&(mass, error)| error - window.slope * (mass - window.pivot))
                .collect::<Vec<_>>();
            (window.offset, window.mad) = median_mad(&rest);
        }
        let near = points
            .iter()
            .filter(|&&(mass, error)| (error - window.center(mass)).abs() <= CENTER_PPM)
            .count();
        if (near as f32) < MIN_CENTERED_SHARE * points.len() as f32 {
            return fixed;
        }
        if settings.ppm_window == PpmWindow::Adaptive {
            window.ppm = (settings.ppm_window_mads * 1.4826 * window.mad)
                .clamp(MIN_ADAPTIVE_PPM, MAX_ADAPTIVE_PPM);
        }
        window
    }
}

/// Median of the slopes of all pairs of (evenly thinned) points, sorted by mass.
fn theil_sen(points: &[(f32, f32)]) -> f32 {
    let used = points.len().min(MAX_SLOPE_POINTS);
    let points = (0..used)
        .map(|i| points[i * points.len() / used])
        .collect::<Vec<_>>();
    let mut slopes = Vec::with_capacity(used * used / 2);
    for (i, a) in points.iter().enumerate() {
        for b in &points[i + 1..] {
            if b.0 > a.0 {
                slopes.push((b.1 - a.1) / (b.0 - a.0));
            }
        }
    }
    if slopes.is_empty() {
        0.0
    } else {
        median(&slopes)
    }
}

/// The window of every file: fixed, or fitted to the MS1 peaks of its own
/// confident PSMs. `features` are sorted by confidence.
pub(super) fn file_windows(
    settings: &LfqSettings,
    features: &[Feature],
    spectra: &[ProcessedSpectrum],
    n_files: usize,
) -> Vec<FileWindow> {
    if settings.ppm_window == PpmWindow::Fixed {
        return vec![FileWindow::fixed(settings.ppm_tolerance); n_files];
    }
    (0..n_files)
        .into_par_iter()
        .map(|file_id| {
            let mut scans = spectra
                .iter()
                .filter(|spectrum| spectrum.file_id == file_id && !spectrum.masses.is_empty())
                .collect::<Vec<_>>();
            scans.sort_by(|a, b| a.scan_start_time.total_cmp(&b.scan_start_time));
            let mut seen = FnvHashSet::default();
            let mut points = features
                .iter()
                .filter(|feat| {
                    feat.file_id == file_id
                        && feat.label == 1
                        && feat.spectrum_q <= MAX_SPECTRUM_Q
                        && feat.charge > 0
                })
                .filter(|feat| seen.insert((feat.peptide_idx, feat.charge)))
                .filter_map(|feat| ms1_error(feat, nearest(&scans, feat.rt)?, settings))
                .collect::<Vec<_>>();
            FileWindow::fit(&mut points, settings)
        })
        .collect()
}

/// The spectrum closest in time, of spectra sorted by time.
fn nearest<'a>(scans: &[&'a ProcessedSpectrum], rt: f32) -> Option<&'a ProcessedSpectrum> {
    let after = scans.partition_point(|scan| scan.scan_start_time < rt);
    scans[after.saturating_sub(1)..(after + 1).min(scans.len())]
        .iter()
        .copied()
        .min_by(|a, b| {
            let distance = |scan: &ProcessedSpectrum| (scan.scan_start_time - rt).abs();
            distance(a).total_cmp(&distance(b))
        })
}

/// Theoretical mass over charge of a PSM's precursor and the error in ppm of
/// the most intense monoisotopic MS1 peak near it.
fn ms1_error(
    feat: &Feature,
    scan: &ProcessedSpectrum,
    settings: &LfqSettings,
) -> Option<(f32, f32)> {
    let mass = feat.calcmass / f32::from(feat.charge);
    let (lo, hi) = Tolerance::Ppm(-SEARCH_PPM, SEARCH_PPM).bounds(mass);
    let first = scan.masses.partition_point(|&peak| peak < lo);
    let last = scan.masses.partition_point(|&peak| peak <= hi);
    let pct = settings.mobility_pct_tolerance;
    let (ims_lo, ims_hi) = Tolerance::Pct(-pct, pct).bounds(feat.ims);
    let peak = (first..last)
        .filter(|&i| {
            feat.ims <= 0.0
                || scan
                    .mobilities
                    .get(i)
                    .is_none_or(|&ims| ims >= ims_lo && ims <= ims_hi)
        })
        .filter(|&i| scan.intensities[i] > 0.0)
        .max_by(|&a, &b| scan.intensities[a].total_cmp(&scan.intensities[b]))?;
    let observed = f64::from(scan.masses[peak]);
    Some((mass, ((observed / f64::from(mass) - 1.0) * 1e6) as f32))
}

#[cfg(test)]
#[path = "../../tests/unit/lfq_window.rs"]
mod tests;
