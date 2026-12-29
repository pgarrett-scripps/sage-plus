//! Vendor formats Sage reads only through rawbridge's msconvert adapters:
//! Waters `.raw`, SCIEX `.wiff`, Agilent `.d`, Bruker BAF `.d` and Shimadzu
//! `.lcd`. Each spectrum is msconvert's conversion of the vendor file under
//! msconvert's default reader settings plus `--combineIonMobilitySpectra`, so it
//! carries what an mzML written by msconvert would: Sage maps it as its mzML
//! reader maps such a file.

use rayon::prelude::*;
use sage_core::{
    mass::Tolerance,
    spectrum::{
        AcquisitionGroup, Activation, MassAnalyzer, Precursor, RawSpectrum, Representation,
    },
};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// How Sage reads Waters, SCIEX, Agilent, Bruker BAF, Shimadzu and Thermo files
/// (`vendor_config`).
#[derive(Deserialize, Serialize, Debug, Clone, Copy, PartialEq, Eq, schemars::JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct VendorConfig {
    /// Centroid profile spectra as msconvert's `--filter "peakPicking false 1-"`
    /// does (pwiz's local maximum picker, every MS level), so a vendor file
    /// stored in profile mode can be searched. On by default. When false, spectra
    /// are read as the file stores them, and a file with profile MS2 spectra is
    /// refused. In a Thermo `.raw` file it centroids the scans stored without
    /// centroids (ion-trap scans in profile mode), which are otherwise read
    /// without peaks, with a warning; scans with stored centroids use those either
    /// way. timsTOF frames have their own centroiding and ignore it.
    pub peak_picking: bool,
}

impl Default for VendorConfig {
    fn default() -> Self {
        Self { peak_picking: true }
    }
}

impl VendorConfig {
    /// The rawbridge settings these choices apply. Ion mobility scans are combined,
    /// rawbridge's default: msconvert's, one spectrum per drift bin, spreads the
    /// fragments of a precursor over up to 200 spectra.
    pub fn settings(&self) -> rawbridge::Settings {
        let mut settings = rawbridge::Settings::default();
        settings.peak_picking.enabled = self.peak_picking;
        settings
    }
}

/// The spectra of a vendor file, the spectra left out, and how rawbridge
/// read it.
pub struct VendorRead {
    pub spectra: Vec<RawSpectrum>,
    pub unreadable: crate::UnreadableSpectra,
    pub report: rawbridge::ReadReport,
}

/// Read every spectrum of a vendor file. MS1 peaks are decoded only when
/// `requires_ms1` is set; otherwise an MS1 spectrum keeps its metadata and no
/// peaks, as the Thermo reader keeps it.
pub fn read(
    path: &Path,
    file_id: usize,
    requires_ms1: bool,
    config: VendorConfig,
) -> Result<VendorRead, rawbridge::Error> {
    let mut settings = config.settings();
    settings.decode_ms1 = requires_ms1;
    let run = rawbridge::open_with(path, &settings)?;
    // Decoding, not the disk, takes the time of a read, so spectra are decoded
    // on every thread and kept in file order.
    let decoded = (0..run.len())
        .into_par_iter()
        .map(|index| match run.get(index) {
            Ok(spectrum) if spectrum.ms_level == 0 => Ok(None),
            Ok(spectrum) => Ok(Some(convert(spectrum, file_id))),
            Err(error) => Err((index, error)),
        })
        .collect::<Vec<_>>();
    let mut spectra = Vec::with_capacity(run.len());
    let mut failed = Vec::new();
    for spectrum in decoded {
        match spectrum {
            Ok(spectrum) => spectra.extend(spectrum),
            Err(failure) => failed.push(failure),
        }
    }
    let combined = spectra.iter().filter(|s| is_combined(&s.id)).count();
    if combined > 0 {
        log::info!(
            "{}: ion mobility scans combined, {} of {} spectra (as msconvert --combineIonMobilitySpectra)",
            path.display(),
            combined,
            spectra.len()
        );
    }
    let VendorOutcome {
        report,
        unreadable,
        skipped,
    } = outcome(&run, failed);
    if report.centroided > 0 {
        log::info!(
            "{}: spectra stored as profile data are centroided as msconvert's \
             `peakPicking false 1-` filter does (`vendor_config.peak_picking`)",
            path.display()
        );
    }
    if let Some(message) = all_failed(spectra.len(), &skipped) {
        return Err(rawbridge::Error::Reader {
            path: path.to_path_buf(),
            format: run.format(),
            message,
        });
    }
    if let Some((failed, error)) = skipped {
        log::warn!(
            "skipped {} of {} spectra in {} that could not be decoded; first error: {}",
            failed,
            run.len(),
            path.display(),
            error
        );
    }
    Ok(VendorRead {
        spectra,
        unreadable,
        report,
    })
}

/// Whether a native id is that of a combined ion mobility spectrum: `merged=`
/// with a `block` (Waters) or a `frame` (Agilent, Mobilion). Agilent's
/// `merged= row=` ids are its non-MS scans.
pub(crate) fn is_combined(id: &str) -> bool {
    id.starts_with("merged=") && (id.contains(" block=") || id.contains(" frame="))
}

/// Why a read that returned no spectrum failed, when every spectrum failed to
/// decode: the count and the first error, so the run stops on the cause and
/// not on "no spectra".
pub(crate) fn all_failed(
    read: usize,
    skipped: &Option<(usize, rawbridge::Error)>,
) -> Option<String> {
    match skipped {
        Some((failed, error)) if read == 0 => Some(format!(
            "all {failed} spectra failed to decode; the first: {error}"
        )),
        _ => None,
    }
}

/// How a read went.
pub(crate) struct VendorOutcome {
    pub(crate) report: rawbridge::ReadReport,
    pub(crate) unreadable: crate::UnreadableSpectra,
    /// How many mass spectra failed, and the first error.
    pub(crate) skipped: Option<(usize, rawbridge::Error)>,
}

/// The entry of the read report's `excluded` for spectra of MS level 0.
pub(crate) const NOT_MASS_SPECTRA: &str =
    "not mass spectra (MS level 0, such as ultraviolet spectra)";

/// The outcome of reading every spectrum of `run`, of which those in `failed`
/// (index and error, in file order) could not be read.
pub(crate) fn outcome(
    run: &rawbridge::Run,
    failed: Vec<(usize, rawbridge::Error)>,
) -> VendorOutcome {
    // Before the levels are asked for: a spectrum whose metadata can be read
    // no longer counts as failed.
    let report = mass_spectra_only(run.read_report());
    let levels = failed.into_iter().map(|(index, error)| {
        let level = run.get_metadata(index).map(|meta| meta.ms_level).ok();
        (level, error)
    });
    let (unreadable, skipped) = left_out(levels);
    VendorOutcome {
        report,
        unreadable,
        skipped,
    }
}

/// Count the failed spectra at their MS level when the scan index gives it;
/// one without counts as MS2, the level a search reads. One of MS level 0 is
/// no loss to the search.
fn left_out(
    failed: impl Iterator<Item = (Option<u8>, rawbridge::Error)>,
) -> (crate::UnreadableSpectra, Option<(usize, rawbridge::Error)>) {
    let mut unreadable = crate::UnreadableSpectra::default();
    let mut skipped = None;
    for (level, error) in failed {
        match level {
            Some(0) => continue,
            Some(1) => unreadable.ms1 += 1,
            _ => unreadable.ms2 += 1,
        }
        crate::thermoraw::note_skipped(&mut skipped, error);
    }
    (unreadable, skipped)
}

/// rawbridge's report as Sage states it. Spectra of MS level 0 (a diode
/// array's ultraviolet spectra) hold wavelengths, not m/z: they are left out
/// of the search and counted under `excluded`. The warnings come last and
/// sorted, as their order depends on the threads.
fn mass_spectra_only(mut report: rawbridge::ReadReport) -> rawbridge::ReadReport {
    if let Some(count) = report.by_ms_level.remove(&0) {
        report.read = report.read.saturating_sub(count);
        report.excluded.insert(NOT_MASS_SPECTRA.into(), count);
    }
    report
        .notes
        .sort_by_key(|note| note.starts_with("warning: ").then(|| note.clone()));
    report
}

/// The MSn spectra of a read that are profile data. Sage searches centroided
/// MSn spectra only (a profile MS2 spectrum stops the search), and
/// rawbridge's adapters return what the vendor file stores, as msconvert does
/// without `peakPicking`, when [`VendorConfig::peak_picking`] is false.
pub fn profile_msn(spectra: &[RawSpectrum]) -> usize {
    spectra
        .iter()
        .filter(|s| s.ms_level > 1 && s.representation == Representation::Profile)
        .count()
}

/// A rawbridge spectrum as a Sage spectrum.
pub(crate) fn convert(mut spectrum: rawbridge::Spectrum, file_id: usize) -> RawSpectrum {
    if spectrum.centroided {
        drop_zero_intensity(&mut spectrum);
    }
    let ms_level = spectrum.ms_level;
    let precursors = spectrum
        .precursors
        .iter()
        .filter_map(|p| precursor(p, ms_level, &spectrum))
        .collect::<Vec<_>>();
    let activation = spectrum
        .precursors
        .first()
        .map_or(Activation::Unknown, |p| activation(&p.activation));
    let scan_start_time = spectrum.rt_minutes() as f32;
    // Sage reads per-peak 1/K0 for timsTOF MS1 (LFQ); drift times and MSn
    // arrays are not used.
    let peaks = spectrum.mz.len();
    let mobility = spectrum
        .ion_mobility
        .filter(|array| {
            ms_level == 1
                && array.unit == rawbridge::IonMobilityUnit::InverseK0VsPerCm2
                && array.values.len() == peaks
        })
        .map(|array| array.values.iter().map(|&v| v as f32).collect());
    RawSpectrum {
        file_id,
        ms_level,
        id: spectrum.native_id,
        precursors,
        representation: if spectrum.centroided {
            Representation::Centroid
        } else {
            Representation::Profile
        },
        scan_start_time,
        ion_injection_time: spectrum.injection_time_ms.unwrap_or_default() as f32,
        total_ion_current: spectrum.tic.unwrap_or_default() as f32,
        mz: spectrum.mz.iter().map(|&mz| mz as f32).collect(),
        intensity: spectrum.intensity,
        fragment_charges: None,
        mobility,
        acquisition: AcquisitionGroup {
            analyzer: spectrum
                .mass_analyzer
                .as_ref()
                .and_then(|analyzer| MassAnalyzer::from_psi_ms(analyzer.accession()))
                .unwrap_or_default(),
            activation,
        },
        ms1_scan: Default::default(),
        scan_window: spectrum.scan_window.map(|(lo, hi)| (lo as f32, hi as f32)),
        metadata_only: spectrum.metadata_only,
    }
}

/// Remove the points without intensity from a centroided spectrum. msconvert's
/// local maximum picker keeps zeros between peaks; in Bruker BAF files they are
/// more than 99% of the points. They are not peaks, yet each takes memory and,
/// in a spectrum with fewer than `max_peaks` real peaks, could match a fragment.
pub(crate) fn drop_zero_intensity(spectrum: &mut rawbridge::Spectrum) {
    let points = spectrum.mz.len();
    if spectrum.intensity.len() != points || spectrum.intensity.iter().all(|&i| i > 0.0) {
        return;
    }
    let keep: Vec<bool> = spectrum.intensity.iter().map(|&i| i > 0.0).collect();
    spectrum.ion_mobility = spectrum.ion_mobility.take().and_then(|mut array| {
        let mut kept = keep.iter();
        (array.values.len() == points).then(|| {
            array.values.retain(|_| *kept.next().unwrap());
            array
        })
    });
    let mut kept = keep.iter();
    spectrum.mz.retain(|_| *kept.next().unwrap());
    spectrum.intensity.retain(|&i| i > 0.0);
    spectrum.mz.shrink_to_fit();
    spectrum.intensity.shrink_to_fit();
}

/// A precursor as Sage's mzML reader takes it: the selected m/z, else the
/// isolation target; the isolation window relative to the selected m/z.
/// Without a selected m/z (all-ion fragmentation) the target only places the
/// window, and the precursor says so (`no_selected_ion`).
/// A precursor without an m/z is dropped, except the link an MS3 scan keeps
/// to its MS2 scan.
fn precursor(
    p: &rawbridge::Precursor,
    ms_level: u8,
    spectrum: &rawbridge::Spectrum,
) -> Option<Precursor> {
    let target = p.isolation_target_mz.filter(|&t| t > 0.0).map(|t| t as f32);
    let mz = p
        .selected_mz
        .filter(|&mz| mz > 0.0)
        .map(|mz| mz as f32)
        .or(target)
        .unwrap_or(0.0);
    if mz == 0.0 && !(ms_level > 2 && p.spectrum_ref.is_some()) {
        return None;
    }
    let shift = target.filter(|_| mz != 0.0).map_or(0.0, |t| t - mz);
    let isolation_window = match (p.isolation_lower_offset, p.isolation_upper_offset) {
        (Some(lo), Some(hi)) => Some(Tolerance::Da(shift - lo as f32, shift + hi as f32)),
        _ => None,
    };
    let mobility = p
        .ion_mobility
        .or(spectrum.scan_ion_mobility)
        .filter(|im| im.unit == rawbridge::IonMobilityUnit::InverseK0VsPerCm2)
        .map(|im| im.value as f32);
    Some(Precursor {
        mz,
        intensity: p.intensity.map(|i| i as f32),
        charge: crate::known_charge(p.charge),
        spectrum_ref: p.spectrum_ref.clone(),
        isolation_window,
        inverse_ion_mobility: mobility,
        isolation_target: target,
        no_selected_ion: p.selected_mz.is_none(),
    })
}

fn activation(methods: &[rawbridge::Dissociation]) -> Activation {
    use rawbridge::Dissociation as D;
    let etd = methods.contains(&D::Etd);
    if etd && methods.contains(&D::SupplementalHcd) {
        Activation::Ethcd
    } else if etd && methods.contains(&D::SupplementalCid) {
        Activation::Etcid
    } else if etd {
        Activation::Etd
    } else if methods.contains(&D::Hcd) {
        Activation::Hcd
    } else if methods.contains(&D::Cid) {
        Activation::Cid
    } else if methods.is_empty() {
        Activation::Unknown
    } else {
        Activation::Other
    }
}

#[cfg(test)]
#[path = "../tests/unit/vendor.rs"]
mod test;
