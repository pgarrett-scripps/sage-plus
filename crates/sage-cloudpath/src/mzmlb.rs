use std::io;
use std::path::Path;

use mzdata::io::{DetailLevel, MzMLbReader as MzMLbReaderImpl};
use mzdata::params::ParamValue;
use mzdata::prelude::{
    MSDataFileMetadata, ParamDescribed, PrecursorSelection, SpectrumLike, SpectrumSource,
};
use mzdata::spectrum::{MultiLayerSpectrum, RawSpectrum as MzDataSpectrum, SignalContinuity};
use sage_core::mass::Tolerance;
use sage_core::spectrum::{
    thermo_filter_scan_window, AcquisitionGroup, Activation, MassAnalyzer, Ms1Scan, Precursor,
    RawSpectrum, Representation,
};

pub struct MzMLbReader {
    file_id: usize,
    /// Whether MS1 arrays are read from the HDF5 file, as in
    /// [`crate::mzml::MzMLReader::set_decode_ms1`].
    decode_ms1: bool,
}

/// PSI-MS CURIE for an accession number, e.g. `MS:1000484`.
fn psi_ms(accession: u32) -> String {
    format!("MS:{accession:07}")
}

/// The MS1 inverse reduced ion mobility array (`MS:1003006`), read as the
/// mzML reader reads it: MS1 only, in V*s/cm^2, one value per peak.
fn ms1_mobility(
    arrays: &mzdata::spectrum::BinaryArrayMap,
    ms_level: u8,
    peak_count: usize,
    id: &str,
) -> io::Result<Option<Vec<f32>>> {
    use mzdata::params::Unit;
    use mzdata::prelude::ByteArrayView;
    use mzdata::spectrum::bindata::ArrayType;
    if ms_level != 1 {
        return Ok(None);
    }
    let Some(array) = arrays.get(&ArrayType::MeanInverseReducedIonMobilityArray) else {
        return Ok(None);
    };
    let invalid = |message: String| io::Error::new(io::ErrorKind::InvalidData, message);
    if array.unit != Unit::VoltSecondPerSquareCentimeter {
        return Err(invalid(format!(
            "spectrum {id}: an inverse ion mobility array (MS:1003006) needs MS:1002814 (V*s/cm^2) units"
        )));
    }
    let values = array.to_f64().map_err(|error| {
        invalid(format!(
            "spectrum {id}: inverse ion mobility array: {error}"
        ))
    })?;
    if values.len() != peak_count {
        return Err(invalid(format!(
            "spectrum {id}: inverse ion mobility array has {} values for {peak_count} peaks",
            values.len()
        )));
    }
    Ok(Some(values.iter().map(|&value| value as f32).collect()))
}

fn normalize_fragment_charges(
    charges: &[i32],
    peak_count: usize,
    spectrum_id: &str,
) -> Option<Vec<u8>> {
    if charges.len() != peak_count {
        log::warn!(
            "ignoring fragment charge array with length different from m/z array for spectrum {}",
            spectrum_id
        );
        return None;
    }
    let converted = charges
        .iter()
        .map(|&charge| u8::try_from(charge).ok())
        .collect::<Option<Vec<_>>>();
    if converted.is_none() {
        log::warn!(
            "ignoring fragment charge array with values outside 0 through 255 for spectrum {}",
            spectrum_id
        );
    }
    converted
}

impl MzMLbReader {
    pub fn with_file_id(file_id: usize) -> Self {
        Self {
            file_id,
            decode_ms1: true,
        }
    }

    /// Read MS1 arrays (the default), or keep MS1 spectra without peaks, as
    /// [`crate::mzml::MzMLReader::set_decode_ms1`] does for mzML.
    pub fn set_decode_ms1(&mut self, decode_ms1: bool) -> &mut Self {
        self.decode_ms1 = decode_ms1;
        self
    }

    pub fn parse(&self, path: impl AsRef<Path>) -> io::Result<Vec<RawSpectrum>> {
        let mut reader = MzMLbReaderImpl::new(&path.as_ref().to_path_buf())?;
        // The analyzer of each instrument configuration, as in mzML.
        let analyzers = reader
            .instrument_configurations()
            .iter()
            .map(|(&id, configuration)| {
                let analyzer = configuration
                    .components
                    .iter()
                    .filter_map(|component| component.mass_analyzer())
                    .filter_map(|term| MassAnalyzer::from_psi_ms(&psi_ms(term.accession())))
                    .fold(MassAnalyzer::Unknown, MassAnalyzer::combine);
                (id, analyzer)
            })
            .collect::<std::collections::HashMap<_, _>>();
        let convert = |spectrum: MultiLayerSpectrum| {
            let ms_level = spectrum.ms_level();
            let id = spectrum.id().to_string();
            let scan_start_time = spectrum.start_time() as f32;
            let ion_injection_time = spectrum
                .acquisition()
                .first_scan()
                .map(|scan| scan.injection_time)
                .unwrap_or_default();
            let scan_mobility = spectrum
                .acquisition()
                .first_scan()
                .and_then(inverse_reduced_mobility);
            let scan = spectrum.acquisition().first_scan();
            let (ms1_scan, scan_window) = ms1_scan_and_window(&spectrum);
            let activation = spectrum
                .precursor_iter()
                .flat_map(|precursor| precursor.activation.methods())
                .filter_map(|method| Activation::from_psi_ms(&psi_ms(method.accession())))
                .fold(Activation::Unknown, Activation::combine);
            let acquisition = AcquisitionGroup::resolve(
                scan.and_then(|scan| scan.filter_string()).as_deref(),
                scan.and_then(|scan| analyzers.get(&scan.instrument_configuration_id))
                    .copied()
                    .unwrap_or_default(),
                activation,
            );
            let representation = match spectrum.signal_continuity() {
                SignalContinuity::Centroid => Representation::Centroid,
                SignalContinuity::Profile | SignalContinuity::Unknown => Representation::Profile,
            };
            let total_ion_current = spectrum.peaks().tic();
            let precursors = spectrum
                .precursor_iter()
                .flat_map(|precursor| {
                    let window = precursor.isolation_window();
                    // The window's bounds, kept relative to each selected
                    // m/z (which may sit an isotope or more from the target).
                    let isolation_window = |mz: f32| {
                        (!window.is_empty()).then_some(Tolerance::Da(
                            window.lower_bound - mz,
                            window.upper_bound - mz,
                        ))
                    };
                    let spectrum_ref = precursor.precursor_id().cloned();
                    let ions = precursor
                        .iter()
                        .map(|ion| Precursor {
                            mz: ion.mz as f32,
                            intensity: Some(ion.intensity),
                            charge: crate::known_charge(ion.charge),
                            spectrum_ref: spectrum_ref.clone(),
                            isolation_window: isolation_window(ion.mz as f32),
                            inverse_ion_mobility: inverse_reduced_mobility(ion).or(scan_mobility),
                            isolation_target: (window.target > 0.0).then_some(window.target),
                            no_selected_ion: false,
                        })
                        .collect::<Vec<_>>();
                    // An SPS-MS3 scan may name its MS2 scan without an m/z;
                    // the link is all quantification needs.
                    if ions.is_empty() && window.target <= 0.0 && ms_level > 2 {
                        return spectrum_ref
                            .map(|spectrum_ref| Precursor {
                                spectrum_ref: Some(spectrum_ref),
                                inverse_ion_mobility: scan_mobility,
                                ..Precursor::default()
                            })
                            .into_iter()
                            .collect();
                    }
                    if ions.is_empty() && window.target > 0.0 {
                        vec![Precursor {
                            mz: window.target,
                            spectrum_ref,
                            isolation_window: isolation_window(window.target),
                            isolation_target: Some(window.target),
                            inverse_ion_mobility: scan_mobility,
                            ..Precursor::default()
                        }]
                    } else {
                        ions
                    }
                })
                .collect();
            let raw: MzDataSpectrum = spectrum.into();
            // An empty spectrum may be written without arrays; mzdata's
            // accessors panic on a missing array, so read them fallibly.
            let mz = raw
                .arrays
                .mzs()
                .map(|values| values.iter().map(|&value| value as f32).collect::<Vec<_>>())
                .unwrap_or_default();
            let intensity = raw
                .arrays
                .intensities()
                .map(|values| values.to_vec())
                .unwrap_or_default();
            if mz.len() != intensity.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("spectrum {id}: its m/z and intensity arrays differ in length"),
                ));
            }
            let fragment_charges = raw
                .arrays
                .charges()
                .ok()
                .and_then(|charges| normalize_fragment_charges(&charges, mz.len(), &id));
            let mobility = ms1_mobility(&raw.arrays, ms_level, mz.len(), &id)?;

            Ok(RawSpectrum {
                file_id: self.file_id,
                ms_level,
                id,
                precursors,
                representation,
                scan_start_time,
                ion_injection_time,
                total_ion_current,
                mz,
                intensity,
                fragment_charges,
                mobility,
                acquisition,
                ms1_scan,
                scan_window,
                metadata_only: false,
            })
        };
        // mzdata chooses whether to read a spectrum's arrays before it parses
        // the spectrum, and the MS level is inside it, so a search that reads
        // only MS2 reads each spectrum's metadata first, through the index,
        // and the arrays only for a spectrum that is not MS1. Without an index
        // there is nothing to seek to, and every spectrum is read whole.
        // A spectrum that fails to read is an error, not the end of the
        // file: a damaged file must not pass as a complete, shorter one.
        let unreadable = |index: usize| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "{}: spectrum {index} could not be read; the file is damaged or truncated",
                    path.as_ref().display()
                ),
            )
        };
        if self.decode_ms1 || reader.get_index().is_empty() {
            let indexed = reader.len();
            let mut read = 0usize;
            let spectra = reader
                .inspect(|_| read += 1)
                .filter(|spectrum| !is_radiation(spectrum))
                .map(convert)
                .collect::<io::Result<Vec<_>>>()?;
            if indexed > 0 && read < indexed {
                return Err(unreadable(read));
            }
            log_radiation(path.as_ref(), read - spectra.len());
            return Ok(spectra);
        }
        let mut spectra = Vec::with_capacity(reader.len());
        let mut undecoded_ms1 = 0usize;
        let mut radiation_spectra = 0usize;
        for index in 0..reader.len() {
            reader.set_detail_level(DetailLevel::MetadataOnly);
            let metadata = reader
                .get_spectrum_by_index(index)
                .ok_or_else(|| unreadable(index))?;
            if is_radiation(&metadata) {
                radiation_spectra += 1;
                continue;
            }
            if metadata.ms_level() == 1 {
                spectra.push(self.undecoded(metadata, &analyzers));
                undecoded_ms1 += 1;
                continue;
            }
            reader.set_detail_level(DetailLevel::Full);
            let spectrum = reader
                .get_spectrum_by_index(index)
                .ok_or_else(|| unreadable(index))?;
            spectra.push(convert(spectrum)?);
        }
        log_radiation(path.as_ref(), radiation_spectra);
        if undecoded_ms1 > 0 {
            log::debug!(
                "{}: {} MS1 spectra were not decoded; this search reads only MS2",
                path.as_ref().display(),
                undecoded_ms1
            );
        }
        Ok(spectra)
    }

    /// An MS1 spectrum kept without its arrays: the metadata fields `parse`
    /// fills for a decoded MS1 spectrum, the total ion current from its
    /// `MS:1000285` parameter, and no peaks. It dates the file for quality
    /// control and measures nothing.
    fn undecoded(
        &self,
        spectrum: MultiLayerSpectrum,
        analyzers: &std::collections::HashMap<u32, MassAnalyzer>,
    ) -> RawSpectrum {
        let scan = spectrum.acquisition().first_scan();
        let (ms1_scan, scan_window) = ms1_scan_and_window(&spectrum);
        RawSpectrum {
            file_id: self.file_id,
            ms_level: spectrum.ms_level(),
            id: spectrum.id().to_string(),
            precursors: Vec::new(),
            representation: match spectrum.signal_continuity() {
                SignalContinuity::Centroid => Representation::Centroid,
                SignalContinuity::Profile | SignalContinuity::Unknown => Representation::Profile,
            },
            scan_start_time: spectrum.start_time() as f32,
            ion_injection_time: scan.map(|scan| scan.injection_time).unwrap_or_default(),
            total_ion_current: spectrum
                .get_param_by_curie(&mzdata::curie!(MS:1000285))
                .and_then(|param| param.to_f32().ok())
                .unwrap_or_default(),
            mz: Vec::new(),
            intensity: Vec::new(),
            fragment_charges: None,
            mobility: None,
            acquisition: AcquisitionGroup::resolve(
                scan.and_then(|scan| scan.filter_string()).as_deref(),
                scan.and_then(|scan| analyzers.get(&scan.instrument_configuration_id))
                    .copied()
                    .unwrap_or_default(),
                Activation::Unknown,
            ),
            ms1_scan,
            scan_window,
            metadata_only: true,
        }
    }
}

/// Whether a spectrum is one of light, not ions, as the mzML reader tells it.
fn is_radiation(spectrum: &MultiLayerSpectrum) -> bool {
    spectrum
        .params()
        .iter()
        .filter_map(|param| param.curie())
        .any(|curie| crate::mzml::is_radiation_spectrum(&curie.to_string()))
}

fn log_radiation(path: &Path, spectra: usize) {
    if spectra > 0 {
        log::info!(
            "{}: {spectra} spectra left out: ultraviolet or other light spectra, not mass spectra",
            path.display()
        );
    }
}

/// The MS1 scan mode and m/z window a spectrum states, read as the mzML
/// reader reads them: a `SIM spectrum` or `zoom scan` term, else the Thermo
/// filter; the span of its scan windows, else the filter's bracket.
fn ms1_scan_and_window(spectrum: &MultiLayerSpectrum) -> (Ms1Scan, Option<(f32, f32)>) {
    let scan = spectrum.acquisition().first_scan();
    let filter = scan.and_then(|scan| scan.filter_string());
    let mode = if spectrum
        .get_param_by_curie(&mzdata::curie!(MS:1000582))
        .is_some()
    {
        Ms1Scan::SelectedIonMonitoring
    } else if spectrum
        .get_param_by_curie(&mzdata::curie!(MS:1000497))
        .is_some()
    {
        Ms1Scan::Zoom
    } else {
        filter
            .as_deref()
            .map(Ms1Scan::from_thermo_filter)
            .unwrap_or_default()
    };
    let window = scan
        .and_then(|scan| {
            scan.scan_windows
                .iter()
                .map(|window| (window.lower_bound, window.upper_bound))
                .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
        })
        .or_else(|| filter.as_deref().and_then(thermo_filter_scan_window))
        .filter(|(lo, hi)| lo < hi);
    (mode, window)
}

/// The inverse reduced ion mobility (1/K0, `MS:1002815`) of a scan or
/// selected ion. Drift time (ms) and FAIMS or SelexION compensation voltage
/// (V), which mzdata also calls ion mobility, are other quantities.
fn inverse_reduced_mobility(item: &impl ParamDescribed) -> Option<f32> {
    item.get_param_by_curie(&mzdata::curie!(MS:1002815))
        .and_then(|param| param.to_f32().ok())
}

#[cfg(test)]
#[path = "../tests/unit/mzmlb.rs"]
mod test;
