//! Whether LFQ looks for MS1 peaks in the right place: the MS1 mass error of
//! each file, measured on the MS1 peaks of its own confident PSMs.
//!
//! Errors are `observed - theoretical` in ppm. They come from MS1 peaks, never
//! from the precursor m/z a file records, which can be on another scale.

use super::LfqSettings;
use crate::mass::Tolerance;
use crate::mass_recalibration::median;
use crate::scoring::Feature;
use crate::spectrum::ProcessedSpectrum;
use fnv::FnvHashSet;
use rayon::prelude::*;

/// PSMs used to measure a file's MS1 error.
const MAX_SPECTRUM_Q: f32 = 0.001;
/// Half width of the search for a precursor's MS1 peak.
const SEARCH_PPM: f32 = 30.0;
/// Fewer measured precursors say nothing about a file.
pub(super) const MIN_PRECURSORS: usize = 200;
/// Smallest share of the peaks that must lie within `ppm_tolerance`.
/// In 54 files of 8 data sets it was 0.04 to 0.09 in the four files of the set without a
/// precursor quantified in every run, and 0.53 to 0.98 in the others.
const MIN_SHARE_WITHIN: f32 = 0.5;

/// MS1 mass error of one file against the m/z window of LFQ.
#[derive(Clone, Debug, PartialEq)]
pub struct Ms1Error {
    /// Precursors with an MS1 peak within 30 ppm.
    pub precursors: usize,
    /// Median error in ppm; NaN without precursors.
    pub median: f32,
    /// Share of the errors within `ppm_tolerance`; NaN without precursors.
    pub share_within: f32,
    /// Theoretical mass over charge and error in ppm of every precursor.
    pub points: Vec<(f32, f32)>,
}

impl Ms1Error {
    fn new(points: Vec<(f32, f32)>, ppm_tolerance: f32) -> Self {
        let errors = points.iter().map(|point| point.1).collect::<Vec<_>>();
        let within = errors
            .iter()
            .filter(|error| error.abs() <= ppm_tolerance)
            .count();
        Self {
            precursors: errors.len(),
            median: median(&errors),
            share_within: within as f32 / errors.len() as f32,
            points,
        }
    }

    /// Whether most MS1 peaks lie outside the window, so that LFQ misses them.
    pub fn outside_window(&self) -> bool {
        self.precursors >= MIN_PRECURSORS && self.share_within < MIN_SHARE_WITHIN
    }
}

/// The MS1 error of every file. `features` are sorted by confidence, so that
/// each peptide and charge counts once per file, with its best PSM.
pub fn ms1_errors(
    settings: &LfqSettings,
    features: &[Feature],
    spectra: &[ProcessedSpectrum],
    n_files: usize,
) -> Vec<Ms1Error> {
    let mut files = vec![(Vec::new(), Vec::new()); n_files];
    for scan in spectra.iter().filter(|scan| !scan.masses.is_empty()) {
        files[scan.file_id].0.push(scan);
    }
    for feat in features
        .iter()
        .filter(|feat| feat.label == 1 && feat.spectrum_q <= MAX_SPECTRUM_Q && feat.charge > 0)
    {
        files[feat.file_id].1.push(feat);
    }
    files
        .into_par_iter()
        .map(|(mut scans, features)| {
            scans.sort_by(|a, b| a.scan_start_time.total_cmp(&b.scan_start_time));
            let mut seen = FnvHashSet::default();
            let points = features
                .into_iter()
                .filter(|feat| seen.insert((feat.peptide_idx, feat.charge)))
                .filter_map(|feat| ms1_error(feat, nearest(&scans, feat.rt)?, settings))
                .collect::<Vec<_>>();
            Ms1Error::new(points, settings.ppm_tolerance)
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
    let error = (f64::from(scan.masses[peak]) / f64::from(mass) - 1.0) * 1e6;
    Some((mass, error as f32))
}

#[cfg(test)]
#[path = "../../tests/unit/lfq_ms1_error.rs"]
mod tests;
