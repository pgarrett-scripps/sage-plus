//! Narrow MS1 scans: selected ion monitoring (SIM) and zoom scans.
//!
//! A SIM or zoom scan records one narrow m/z range, usually around a
//! precursor and often with its own injection time. Label-free quantification
//! adds every MS1 peak inside a precursor's tolerance to its trace, so a
//! narrow scan covering a precursor gives it an extra sample: its intensity
//! is inflated and no longer comparable with the precursors and files that
//! were not targeted. MS1 quality control (the census, MS1 TIC, gradient
//! bins, polymer scan) would count it as a full scan. Such scans are left out
//! of all of these, and of DIA's MS1, when a file is read, and counted.

use sage_core::spectrum::{Ms1Scan, RawSpectrum};
use serde::{Deserialize, Serialize};

/// A scan window narrower than this fraction of the file's widest full-scan
/// MS1 window marks a narrow scan when the file names no scan mode. The
/// full-scan windows of one run are the same or close (an LTQ Velos run
/// alternates 400-1400 and 300-2000 m/z, a ratio of 0.59), while SIM and
/// zoom windows are 10 to about 100 m/z wide, under a tenth of a full scan;
/// 0.25 leaves at least twice that margin on either side.
pub const NARROW_WINDOW_FRACTION: f32 = 0.25;

/// Narrow MS1 scans left out of one file, by how they were recognized.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct ExcludedMs1 {
    /// Named selected ion monitoring (`MS:1000582`, Thermo filter `SIM`).
    pub selected_ion_monitoring: usize,
    /// Named zoom scans (`MS:1000497`, Thermo filter `Z`).
    pub zoom: usize,
    /// Not named, but with a scan window under [`NARROW_WINDOW_FRACTION`] of
    /// the file's widest full-scan MS1 window.
    pub narrow_window: usize,
}

impl ExcludedMs1 {
    pub fn total(&self) -> usize {
        self.selected_ion_monitoring + self.zoom + self.narrow_window
    }

    fn add(&mut self, other: &Self) {
        self.selected_ion_monitoring += other.selected_ion_monitoring;
        self.zoom += other.zoom;
        self.narrow_window += other.narrow_window;
    }
}

/// One file's excluded narrow MS1 scans, for `run-summary.json`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ExcludedMs1File {
    pub file: String,
    #[serde(flatten)]
    pub counts: ExcludedMs1,
}

/// Narrow MS1 scans the run left out, in `run-summary.json`. Absent when
/// there were none, so a run without them writes the summary it wrote before.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ExcludedMs1Run {
    #[serde(flatten)]
    pub total: ExcludedMs1,
    /// Files with at least one, in file order.
    pub files: Vec<ExcludedMs1File>,
}

impl ExcludedMs1Run {
    /// The run block from each file's counts; `None` when nothing was left
    /// out.
    pub fn from_files(files: Vec<ExcludedMs1File>) -> Option<Self> {
        let files = files
            .into_iter()
            .filter(|file| file.counts.total() > 0)
            .collect::<Vec<_>>();
        let mut total = ExcludedMs1::default();
        for file in &files {
            total.add(&file.counts);
        }
        (total.total() > 0).then_some(Self { total, files })
    }
}

/// Remove one file's narrow MS1 scans and count them. Every other spectrum,
/// MS2 and above included, is kept in order; a file without narrow scans is
/// returned untouched.
///
/// Narrow scans are left out only next to full ones. A file whose MS1 is
/// all SIM (WiSIM-DIA tiles its MS1 range with SIM scans, `SIM ms
/// [400-640]`, `[640-880]`, `[880-1200]`) or all zoom has no full scan to
/// prefer: its scans are its MS1 and are all kept, as before.
pub fn exclude_narrow_ms1(spectra: &mut Vec<RawSpectrum>) -> ExcludedMs1 {
    let ms1 = spectra
        .iter()
        .filter(|spectrum| spectrum.ms_level == 1)
        .collect::<Vec<_>>();
    if !ms1.is_empty() && ms1.iter().all(|spectrum| spectrum.ms1_scan.is_narrow()) {
        log::info!(
            "- file {}: all {} MS1 scans are selected ion monitoring or zoom scans; with no full \
             scan to prefer, they are kept as the file's MS1",
            ms1[0].file_id,
            ms1.len()
        );
        return ExcludedMs1::default();
    }
    let width = |(lo, hi): (f32, f32)| hi - lo;
    let widest = spectra
        .iter()
        .filter(|spectrum| spectrum.ms_level == 1 && spectrum.ms1_scan == Ms1Scan::Full)
        .filter_map(|spectrum| spectrum.scan_window)
        .map(width)
        .fold(0.0f32, f32::max);
    let mut excluded = ExcludedMs1::default();
    spectra.retain(|spectrum| {
        if spectrum.ms_level != 1 {
            return true;
        }
        match spectrum.ms1_scan {
            Ms1Scan::SelectedIonMonitoring => excluded.selected_ion_monitoring += 1,
            Ms1Scan::Zoom => excluded.zoom += 1,
            Ms1Scan::Full => match spectrum.scan_window {
                Some(window) if width(window) < NARROW_WINDOW_FRACTION * widest => {
                    excluded.narrow_window += 1
                }
                _ => return true,
            },
        }
        false
    });
    excluded
}

#[cfg(test)]
#[path = "../../tests/unit/runner/narrow_ms1.rs"]
mod test;
