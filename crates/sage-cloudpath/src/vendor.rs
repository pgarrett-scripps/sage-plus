//! Vendor formats Sage reads only through rawbridge's msconvert adapters:
//! Waters `.raw`, SCIEX `.wiff`, Agilent `.d`, Bruker BAF `.d` and Shimadzu
//! `.lcd`. Each spectrum is msconvert's conversion of the vendor file under
//! msconvert's default reader settings, so it carries what an mzML written by
//! msconvert would: Sage maps it as its mzML reader maps such a file.

use sage_core::{
    mass::Tolerance,
    spectrum::{AcquisitionGroup, Activation, Precursor, RawSpectrum, Representation},
};
use std::path::Path;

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
) -> Result<VendorRead, rawbridge::Error> {
    let run = rawbridge::open(path)?;
    let mut spectra = Vec::with_capacity(run.len());
    let mut unreadable = crate::UnreadableSpectra::default();
    let mut skipped: Option<(usize, rawbridge::Error)> = None;
    for index in 0..run.len() {
        let read = if requires_ms1 {
            run.get(index)
        } else {
            run.get_metadata(index).and_then(|meta| {
                if meta.ms_level == 1 {
                    Ok(meta)
                } else {
                    run.get(index)
                }
            })
        };
        match read {
            Ok(spectrum) => spectra.push(convert(spectrum, file_id)),
            Err(error) => {
                match run.get_metadata(index).map(|meta| meta.ms_level) {
                    Ok(1) => unreadable.ms1 += 1,
                    _ => unreadable.ms2 += 1,
                }
                crate::thermoraw::note_skipped(&mut skipped, error);
            }
        }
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
    let profile = spectra
        .iter()
        .filter(|s| s.ms_level > 1 && s.representation == Representation::Profile)
        .count();
    if profile > 0 {
        log::warn!(
            "{} MSn spectra in {} are profile data; Sage searches peaks as given, so \
             centroid the file first (msconvert --filter \"peakPicking vendor\") for a \
             meaningful search",
            profile,
            path.display()
        );
    }
    Ok(VendorRead {
        spectra,
        unreadable,
        report: run.read_report(),
    })
}

/// A rawbridge spectrum as a Sage spectrum.
pub(crate) fn convert(spectrum: rawbridge::Spectrum, file_id: usize) -> RawSpectrum {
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
            activation,
            ..Default::default()
        },
        ms1_scan: Default::default(),
        scan_window: spectrum.scan_window.map(|(lo, hi)| (lo as f32, hi as f32)),
        metadata_only: spectrum.metadata_only,
    }
}

/// A precursor as Sage's mzML reader takes it: the selected m/z, else the
/// isolation target; the isolation window relative to the selected m/z.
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
