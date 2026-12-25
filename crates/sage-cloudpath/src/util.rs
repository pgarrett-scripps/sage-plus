use crate::{read_and_execute, tdf::BrukerProcessingConfig, Error};
use sage_core::spectrum::RawSpectrum;
use tokio::io::AsyncReadExt;
use url::Url;

#[derive(Debug, PartialEq, Eq)]
pub enum FileFormat {
    MzML,
    MzMLb,
    MGF,
    TDF,
    ThermoRaw,
    /// Waters `.raw`, SCIEX `.wiff`, Agilent `.d`, Bruker BAF `.d` or
    /// Shimadzu `.lcd`, read through rawbridge's msconvert adapters.
    Vendor,
    Unidentified,
}

impl FileFormat {
    /// Does this file format support parallel reading?
    /// By this I mean that there is 'within' file parallelism that
    /// would make it faster to read than reading mutiple files in
    /// parallel. (is giving 4 cores to read 1 file 4 times, faster
    /// than giving 1 cores to read 1 file and read 4 at the same time)
    pub fn within_file_parallel(&self) -> bool {
        match self {
            FileFormat::MzML => false,
            FileFormat::MzMLb => false,
            FileFormat::MGF => false,
            FileFormat::TDF => true,
            FileFormat::ThermoRaw => false,
            FileFormat::Vendor => false,
            FileFormat::Unidentified => false,
        }
    }
}

impl From<&str> for FileFormat {
    fn from(s: &str) -> Self {
        let path_lower = s.to_lowercase();
        if path_lower.ends_with(".mgf.gz") || path_lower.ends_with(".mgf") {
            FileFormat::MGF
        } else if path_lower.ends_with(".raw") {
            FileFormat::ThermoRaw
        } else if is_bruker(&path_lower) {
            FileFormat::TDF
        } else if path_lower.ends_with(".mzmlb") {
            FileFormat::MzMLb
        } else if path_lower.ends_with(".mzml.gz") || path_lower.ends_with(".mzml") {
            FileFormat::MzML
        } else if [".wiff", ".wiff2", ".lcd"]
            .iter()
            .any(|ext| path_lower.ends_with(ext))
        {
            FileFormat::Vendor
        } else {
            FileFormat::Unidentified
        }
    }
}

impl FileFormat {
    /// The format of an input: its extension, then, for a local vendor
    /// file, its content. A `.raw` may be Thermo or Waters and a `.d` Bruker
    /// TDF/TSF, Bruker BAF or Agilent; rawbridge tells them apart by what the
    /// file holds. Cloud paths, mzML, mzMLb and MGF keep their extension's
    /// format, and so does a file rawbridge does not recognise (a miniTDF
    /// spectrum table, a path that does not exist yet), which its reader
    /// then reports.
    pub fn detect(url: &Url) -> Self {
        let by_extension = Self::from(url.as_ref());
        if !matches!(
            by_extension,
            FileFormat::TDF | FileFormat::ThermoRaw | FileFormat::Vendor
        ) || url.scheme() != "file"
        {
            return by_extension;
        }
        let Ok(path) = url.to_file_path() else {
            return by_extension;
        };
        match rawbridge::detect(&path) {
            Ok(rawbridge::Format::Thermo) => FileFormat::ThermoRaw,
            Ok(rawbridge::Format::BrukerTdf | rawbridge::Format::BrukerTsf) => FileFormat::TDF,
            Ok(
                rawbridge::Format::Waters
                | rawbridge::Format::BrukerBaf
                | rawbridge::Format::Agilent
                | rawbridge::Format::SciexWiff
                | rawbridge::Format::SciexWiff2
                | rawbridge::Format::Shimadzu,
            ) => FileFormat::Vendor,
            Ok(rawbridge::Format::MzML) => FileFormat::MzML,
            Ok(rawbridge::Format::MzMLb) => FileFormat::MzMLb,
            Ok(rawbridge::Format::Mgf) => FileFormat::MGF,
            Ok(_) | Err(_) => by_extension,
        }
    }
}

/// How a file was read, beside its spectra: the spectra the reader left out
/// and, for a file read through rawbridge, rawbridge's read report.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ReadOutcome {
    pub unreadable: crate::UnreadableSpectra,
    pub report: Option<rawbridge::ReadReport>,
}

const BRUKER_EXTENSIONS: [&str; 8] = [
    ".d",
    ".tdf",
    ".tdf_bin",
    ".tsf",
    ".tsf_bin",
    "ms2",
    ".ms2spectrum.bin",
    ".ms2spectrum.parquet",
];

fn is_bruker(path: &str) -> bool {
    BRUKER_EXTENSIONS.iter().any(|ext| {
        if path.ends_with(std::path::MAIN_SEPARATOR) {
            path.strip_suffix(std::path::MAIN_SEPARATOR)
                .unwrap()
                .ends_with(ext)
        } else {
            path.ends_with(ext)
        }
    })
}

pub fn read_spectra(
    url: &Url,
    file_id: usize,
    sn: Option<u8>,
    bruker_processor: BrukerProcessingConfig,
    requires_ms1: bool,
) -> Result<Vec<RawSpectrum>, Error> {
    read_spectra_counted(
        url,
        file_id,
        sn,
        bruker_processor,
        crate::vendor::VendorConfig::default(),
        requires_ms1,
    )
    .map(|(spectra, _)| spectra)
}

/// [`read_spectra`], also returning the spectra the reader could not decode
/// and left out, and rawbridge's read report for a file it read.
pub fn read_spectra_counted(
    url: &Url,
    file_id: usize,
    sn: Option<u8>,
    bruker_processor: BrukerProcessingConfig,
    vendor: crate::vendor::VendorConfig,
    requires_ms1: bool,
) -> Result<(Vec<RawSpectrum>, ReadOutcome), Error> {
    let plain = |spectra| (spectra, ReadOutcome::default());
    match FileFormat::detect(url) {
        FileFormat::TDF => read_tdf_counted(url, file_id, bruker_processor, requires_ms1).map(
            |(spectra, unreadable)| {
                (
                    spectra,
                    ReadOutcome {
                        unreadable,
                        report: None,
                    },
                )
            },
        ),
        FileFormat::MzML => read_mzml_spectra(url, file_id, sn, requires_ms1).map(plain),
        FileFormat::MzMLb => read_mzmlb_spectra(url, file_id, sn, requires_ms1).map(plain),
        FileFormat::MGF => read_mgf(url, file_id).map(plain),
        FileFormat::ThermoRaw => read_thermoraw_counted(url, file_id, sn, vendor, requires_ms1),
        FileFormat::Vendor => read_vendor(url, file_id, sn, vendor, requires_ms1),
        FileFormat::Unidentified => Err(Error::Unsupported(format!(
            "unable to determine the spectra format for `{url}`"
        ))),
    }
}

/// Read a local vendor file that only rawbridge's msconvert adapters read
/// (Waters, SCIEX, Agilent, Bruker BAF, Shimadzu).
fn read_vendor(
    url: &Url,
    file_id: usize,
    signal_to_noise: Option<u8>,
    config: crate::vendor::VendorConfig,
    requires_ms1: bool,
) -> Result<(Vec<RawSpectrum>, ReadOutcome), Error> {
    if signal_to_noise.is_some() {
        return Err(Error::Unsupported(
            "TMT signal-to-noise quantification is not yet available for vendor input".into(),
        ));
    }
    if url.scheme() != "file" {
        log::error!("Vendor files must be local: {}", url);
        return Err(Error::InvalidUri);
    }
    let path = url.to_file_path().map_err(|_| Error::InvalidUri)?;
    let read = crate::vendor::read(&path, file_id, requires_ms1, config)?;
    let profile = crate::vendor::profile_msn(&read.spectra);
    if profile > 0 {
        return Err(Error::Unsupported(format!(
            "{profile} MS2 spectra in `{url}` are profile data, and Sage searches centroided \
             spectra only; `vendor_config.peak_picking` is false, and its default, true, \
             centroids them as msconvert's peakPicking filter does"
        )));
    }
    Ok((
        read.spectra,
        ReadOutcome {
            unreadable: read.unreadable,
            report: Some(read.report),
        },
    ))
}

/// Read every spectrum of a local mzMLb file, MS1 arrays included.
pub fn read_mzmlb(
    url: &Url,
    file_id: usize,
    signal_to_noise: Option<u8>,
) -> Result<Vec<RawSpectrum>, Error> {
    read_mzmlb_spectra(url, file_id, signal_to_noise, true)
}

/// [`read_mzmlb`], decoding MS1 arrays only when `requires_ms1` is set, as
/// [`read_thermoraw`] does.
#[cfg(feature = "mzmlb")]
fn read_mzmlb_spectra(
    url: &Url,
    file_id: usize,
    signal_to_noise: Option<u8>,
    requires_ms1: bool,
) -> Result<Vec<RawSpectrum>, Error> {
    if signal_to_noise.is_some() {
        return Err(Error::Unsupported(
            "TMT signal-to-noise quantification is not yet available for mzMLb input".into(),
        ));
    }
    if url.scheme() != "file" {
        return Err(Error::Unsupported(
            "mzMLb input currently requires a local file because HDF5 needs random access".into(),
        ));
    }
    let path = url.to_file_path().map_err(|_| Error::InvalidUri)?;
    crate::mzmlb::MzMLbReader::with_file_id(file_id)
        .set_decode_ms1(requires_ms1)
        .parse(path)
        .map_err(Error::IO)
}

#[cfg(not(feature = "mzmlb"))]
fn read_mzmlb_spectra(
    _url: &Url,
    _file_id: usize,
    _signal_to_noise: Option<u8>,
    _requires_ms1: bool,
) -> Result<Vec<RawSpectrum>, Error> {
    Err(Error::Unsupported(
        "mzMLb support is optional. Rebuild Sage with the `mzmlb` feature enabled".into(),
    ))
}

/// Read a local Thermo `.raw` file. `requires_ms1` passes through to the
/// reader, which decodes MS1 scans only when the run reads them, as
/// [`read_tdf`] does for Bruker input.
pub fn read_thermoraw(
    url: &Url,
    file_id: usize,
    signal_to_noise: Option<u8>,
    requires_ms1: bool,
) -> Result<Vec<RawSpectrum>, Error> {
    read_thermoraw_counted(
        url,
        file_id,
        signal_to_noise,
        crate::vendor::VendorConfig::default(),
        requires_ms1,
    )
    .map(|(spectra, _)| spectra)
}

fn read_thermoraw_counted(
    url: &Url,
    file_id: usize,
    signal_to_noise: Option<u8>,
    config: crate::vendor::VendorConfig,
    requires_ms1: bool,
) -> Result<(Vec<RawSpectrum>, ReadOutcome), Error> {
    if signal_to_noise.is_some() {
        return Err(Error::Unsupported(
            "TMT signal-to-noise quantification is not yet available for Thermo RAW input"
                .to_string(),
        ));
    }
    if url.scheme() != "file" {
        log::error!("Thermo RAW files must be local: {}", url);
        return Err(Error::InvalidUri);
    }

    let path = url.to_file_path().map_err(|_| Error::InvalidUri)?;
    let read = crate::thermoraw::ThermoRawReader::with_file_id(file_id)
        .set_peak_picking(config.peak_picking)
        .parse_counted(path, requires_ms1)?;
    Ok((
        read.spectra,
        ReadOutcome {
            unreadable: read.unreadable,
            report: Some(read.report),
        },
    ))
}

/// Read every spectrum of an mzML file, MS1 arrays included.
pub fn read_mzml(
    url: &Url,
    file_id: usize,
    signal_to_noise: Option<u8>,
) -> Result<Vec<RawSpectrum>, Error> {
    read_mzml_spectra(url, file_id, signal_to_noise, true)
}

/// [`read_mzml`], decoding MS1 arrays only when `requires_ms1` is set, as
/// [`read_thermoraw`] does.
fn read_mzml_spectra(
    url: &Url,
    file_id: usize,
    signal_to_noise: Option<u8>,
    requires_ms1: bool,
) -> Result<Vec<RawSpectrum>, Error> {
    read_and_execute(url, |bf| async move {
        Ok(crate::mzml::MzMLReader::with_file_id(file_id)
            .set_signal_to_noise(signal_to_noise)
            .set_decode_ms1(requires_ms1)
            .parse(bf)
            .await?)
    })
}

pub fn read_tdf(
    url: &Url,
    file_id: usize,
    bruker_spectrum_processor: BrukerProcessingConfig,
    requires_ms1: bool,
) -> Result<Vec<RawSpectrum>, Error> {
    read_tdf_counted(url, file_id, bruker_spectrum_processor, requires_ms1)
        .map(|(spectra, _)| spectra)
}

fn read_tdf_counted(
    url: &Url,
    file_id: usize,
    bruker_spectrum_processor: BrukerProcessingConfig,
    requires_ms1: bool,
) -> Result<(Vec<RawSpectrum>, crate::UnreadableSpectra), Error> {
    if url.scheme() != "file" {
        log::error!("Bruker files must be local: {}", url);
        return Err(Error::InvalidUri);
    }

    let path = url.to_file_path().map_err(|_| Error::InvalidUri)?;
    crate::tdf::TdfReader.parse_counted(&path, file_id, bruker_spectrum_processor, requires_ms1)
}

pub fn read_mgf(url: &Url, file_id: usize) -> Result<Vec<RawSpectrum>, Error> {
    read_and_execute(url, |mut bf| async move {
        let mut contents = String::new();
        bf.read_to_string(&mut contents)
            .await
            .map_err(crate::Error::IO)?;
        let res = crate::mgf::MgfReader::with_file_id(file_id)
            .with_source(url.as_str())
            .parse(contents);
        match res {
            Ok(m) => Ok(m),
            Err(e) => Err(Error::MGF(e)),
        }
    })
}

pub fn read_text<S: AsRef<str>>(path: S) -> Result<String, Error> {
    read_and_execute(path, |mut bf| async move {
        let mut contents = String::new();
        bf.read_to_string(&mut contents)
            .await
            .map_err(crate::Error::IO)?;
        Ok(contents)
    })
}

pub fn read_bytes<S: AsRef<str>>(path: S) -> Result<Vec<u8>, Error> {
    read_and_execute(path, |mut bf| async move {
        let mut contents = Vec::new();
        bf.read_to_end(&mut contents)
            .await
            .map_err(crate::Error::IO)?;
        Ok(contents)
    })
}

pub fn read_fasta<S>(
    url: &Url,
    decoy_tag: S,
    generate_decoys: bool,
) -> Result<sage_core::fasta::Fasta, Error>
where
    S: AsRef<str>,
{
    read_and_execute(url, |mut bf| async move {
        let mut contents = String::new();
        bf.read_to_string(&mut contents)
            .await
            .map_err(crate::Error::IO)?;
        Ok(sage_core::fasta::Fasta::parse(
            contents,
            decoy_tag.as_ref(),
            generate_decoys,
        )?)
    })
}

pub fn read_json<S, T>(path: S) -> Result<T, Error>
where
    S: AsRef<str>,
    T: for<'de> serde::Deserialize<'de>,
{
    read_and_execute(path, |mut bf| async move {
        let mut contents = String::new();
        bf.read_to_string(&mut contents).await?;
        Ok(serde_json::from_str(&contents)?)
    })
}

#[cfg(test)]
#[path = "../tests/unit/util.rs"]
mod test;
