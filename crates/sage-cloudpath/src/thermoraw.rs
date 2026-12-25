use sage_core::{
    mass::Tolerance,
    spectrum::{
        thermo_filter_scan_window, AcquisitionGroup, Ms1Scan, Precursor, RawSpectrum,
        Representation,
    },
};
use std::path::Path;

/// Reads a local Thermo Fisher `.raw` file into Sage spectra through
/// rawbridge, whose Thermo reader is the one sage-plus-raw became.
///
/// rawbridge's Thermo defaults (`centroid = true`, `include_sim = true`,
/// `precursors = "reader"`) read what sage-plus-raw 0.3.0 read: profile-mode
/// scans resolve to their centroid peak lists, which matches Sage's search
/// input requirements, and every scan of the file is a spectrum.
pub struct ThermoRawReader {
    file_id: usize,
    peak_picking: bool,
}

/// The spectra of a file, and how rawbridge read it.
pub struct ThermoRead {
    pub spectra: Vec<RawSpectrum>,
    /// Scans that failed to decode and were left out, by MS level.
    pub unreadable: crate::UnreadableSpectra,
    pub report: rawbridge::ReadReport,
}

impl ThermoRawReader {
    pub fn with_file_id(file_id: usize) -> Self {
        Self {
            file_id,
            peak_picking: crate::vendor::VendorConfig::default().peak_picking,
        }
    }

    /// Centroid the scans the file stores as a profile only, without
    /// centroids (ion-trap scans), as [`VendorConfig::peak_picking`] says; on by
    /// default. Off, they are read without peaks. Scans with stored centroids return those
    /// either way.
    ///
    /// [`VendorConfig::peak_picking`]: crate::vendor::VendorConfig::peak_picking
    pub fn set_peak_picking(mut self, peak_picking: bool) -> Self {
        self.peak_picking = peak_picking;
        self
    }

    /// Read the file's spectra. MS1 scans are decoded only when
    /// `requires_ms1` is set: a search reads MS2 scans, and only
    /// quantification (and DIA) reads MS1, which is the same rule the Bruker
    /// reader already follows.
    pub fn parse(
        &self,
        path: impl AsRef<Path>,
        requires_ms1: bool,
    ) -> Result<Vec<RawSpectrum>, rawbridge::Error> {
        self.parse_counted(path, requires_ms1)
            .map(|read| read.spectra)
    }

    /// [`Self::parse`], also returning the scans left out and rawbridge's
    /// read report.
    pub fn parse_counted(
        &self,
        path: impl AsRef<Path>,
        requires_ms1: bool,
    ) -> Result<ThermoRead, rawbridge::Error> {
        let path = path.as_ref();
        let mut settings = rawbridge::Settings::default();
        // An MS1 scan the run will not search is not decoded: its peak block
        // is not read, parsed or centroided, and on a 3 GB DDA file those are
        // most of the bytes. It still dates the file: quality control takes a
        // file's retention-time span, and the gradient bins over it, from the
        // scans it is given, so the spectrum is kept with its metadata and
        // without peaks.
        settings.thermo.decode_ms1 = requires_ms1;
        settings.peak_picking.enabled = self.peak_picking;
        let run = rawbridge::open_with(path, &settings)?;
        if run.format() != rawbridge::Format::Thermo {
            return Err(rawbridge::Error::Unsupported {
                path: path.to_path_buf(),
                format: Some(run.format()),
                reason: "not a Thermo .raw file".into(),
            });
        }

        let mut spectra = Vec::with_capacity(run.len());
        let mut tally = crate::vendor::Tally::default();
        let mut unsearchable = 0usize;
        let mut picked = false;
        for index in 0..run.len() {
            match run.get(index) {
                Ok(spectrum) => {
                    tally.ok(&spectrum);
                    picked |= self.peak_picking && was_picked(&spectrum);
                    let spectrum = self.convert(spectrum);
                    if spectrum.ms_level == 2 && spectrum.precursors.is_empty() {
                        unsearchable += 1;
                    }
                    spectra.push(spectrum);
                }
                Err(error) => {
                    // The scan index says which level failed.
                    let level = run.get_metadata(index).map(|meta| meta.ms_level).ok();
                    tally.failed(level, error);
                }
            }
        }

        let report = tally.report(run.read_report());
        let unreadable = tally.unreadable;
        let skipped = tally.skipped;
        if report.metadata_only > 0 {
            log::debug!(
                "{}: {} MS1 scans were not decoded; this search reads only MS2",
                path.display(),
                report.metadata_only
            );
        }
        if let Some((failed, error)) = skipped {
            log::warn!(
                "skipped {} of {} scans in {} that could not be decoded; first error: {}",
                failed,
                run.len(),
                path.display(),
                error
            );
        }
        if report.dropped_peaks > 0 {
            log::warn!(
                "dropped {} peaks with an invalid m/z or intensity from {}",
                report.dropped_peaks,
                path.display()
            );
        }
        if picked {
            log::info!(
                "{}: scans stored as a profile only, without centroids, are centroided as \
                 msconvert's `peakPicking false 1-` filter does (`vendor_config.peak_picking`)",
                path.display()
            );
        }
        if report.empty_profile_only > 0 {
            log::warn!(
                "{} of {} scans in {} are stored as a profile only, without centroids, and are \
                 read without peaks; `vendor_config.peak_picking` is false, and its default, \
                 true, centroids them",
                report.empty_profile_only,
                run.len(),
                path.display()
            );
        }
        if unsearchable > 0 {
            log::warn!(
                "{} MS2 scans in {} have no plausible precursor m/z and will not be \
                 searched; convert the file to mzML with msconvert to search them",
                unsearchable,
                path.display()
            );
        }
        Ok(ThermoRead {
            spectra,
            unreadable,
            report,
        })
    }

    /// Build a Sage spectrum from one rawbridge Thermo spectrum. A scan
    /// whose peaks were not decoded (`metadata_only`) keeps its metadata and
    /// no peaks: it dates the file for quality control and measures nothing.
    fn convert(&self, mut spectrum: rawbridge::Spectrum) -> RawSpectrum {
        if self.peak_picking {
            // The picker keeps zeros between the peaks it finds.
            crate::vendor::drop_zero_intensity(&mut spectrum);
        }
        let ms_level = spectrum.ms_level;
        let filter = spectrum.filter_string.as_deref();
        let precursor = spectrum
            .precursors
            .first()
            .filter(|_| !spectrum.metadata_only)
            .and_then(|value| self.precursor(value, ms_level));

        RawSpectrum {
            file_id: self.file_id,
            ms_level,
            id: spectrum.native_id.clone(),
            precursors: precursor.into_iter().collect(),
            // Scans are read with `centroid` set, which resolves every scan
            // to its centroid peak list even when the nominal mode is
            // profile.
            representation: Representation::Centroid,
            scan_start_time: spectrum.rt_minutes() as f32,
            ion_injection_time: spectrum.injection_time_ms.unwrap_or_default() as f32,
            total_ion_current: spectrum.tic.unwrap_or_default() as f32,
            mz: spectrum.mz.iter().map(|&mz| mz as f32).collect(),
            intensity: spectrum.intensity,
            fragment_charges: None,
            mobility: None,
            acquisition: filter
                .map(AcquisitionGroup::from_thermo_filter)
                .unwrap_or_default(),
            ms1_scan: filter.map(Ms1Scan::from_thermo_filter).unwrap_or_default(),
            scan_window: filter.and_then(thermo_filter_scan_window),
            metadata_only: spectrum.metadata_only,
        }
    }

    fn precursor(&self, value: &rawbridge::Precursor, ms_level: u8) -> Option<Precursor> {
        // MS3 reporter-ion quantification (SPS-MS3 TMT) needs only the link
        // to the MS2 scan, which the reader keeps even when the m/z is
        // unknown.
        let mz = match plausible_mz(value) {
            Some(mz) => mz as f32,
            None if ms_level > 2 && value.spectrum_ref.is_some() => 0.0,
            None => return None,
        };
        let target = value
            .isolation_target_mz
            .filter(|&target| plausible_precursor_mz(target));
        // The width is centred on the isolation target; the window is kept
        // relative to the selected m/z, often an isotope below it.
        let shift = target
            .filter(|_| mz > 0.0)
            .map_or(0.0, |target| target as f32 - mz);
        // rawbridge gives half the isolation width on each side; the width
        // is rebuilt exactly (halving and doubling are exact in binary) so
        // the window is computed as it was from the width itself.
        let isolation_window = value.isolation_lower_offset.map(|half| {
            let half_width = (half * 2.0) as f32 / 2.0;
            Tolerance::Da(shift - half_width, shift + half_width)
        });

        Some(Precursor {
            mz,
            charge: crate::known_charge(value.charge),
            spectrum_ref: value.spectrum_ref.clone(),
            isolation_window,
            isolation_target: target.map(|mz| mz as f32),
            no_selected_ion: value.selected_mz.is_none(),
            ..Default::default()
        })
    }
}

/// Whether a scan shows that the picker centroided it. rawbridge does not say
/// so; the picker keeps zeros between most of the peaks it finds, and centroids
/// a file stores have none. A picked scan without zeros is not recognised, so
/// this tells whether a file has such scans, not how many.
fn was_picked(spectrum: &rawbridge::Spectrum) -> bool {
    spectrum.intensity.contains(&0.0)
}

/// Record a scan that could not be decoded: how many failed, and the first
/// error. A scan that fails is skipped rather than failing the whole file.
pub(crate) fn note_skipped<E>(skipped: &mut Option<(usize, E)>, error: E) {
    match skipped {
        Some((failed, _)) => *failed += 1,
        None => *skipped = Some((1, error)),
    }
}

pub(crate) fn plausible_precursor_mz(mz: f64) -> bool {
    (50.0..20_000.0).contains(&mz)
}

/// The selected m/z, or else the isolation target, when it is plausible.
/// rawbridge's `selected_mz` is the reader's selected m/z, or the isolation
/// target when the reader has none. It is `None` for all-ion fragmentation:
/// the target then only places the isolation window (`no_selected_ion`).
fn plausible_mz(precursor: &rawbridge::Precursor) -> Option<f64> {
    [precursor.selected_mz, precursor.isolation_target_mz]
        .into_iter()
        .flatten()
        .find(|&mz| plausible_precursor_mz(mz))
}

#[cfg(test)]
#[path = "../tests/unit/thermoraw.rs"]
mod tests;
