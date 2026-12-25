use base64::engine::{general_purpose, DecodePaddingMode, GeneralPurpose};
use base64::Engine;
use flate2::{Decompress, FlushDecompress, Status};
use quick_xml::events::Event;
use quick_xml::Reader;
use rayon::prelude::*;
use sage_core::spectrum::{
    thermo_filter_scan_window, AcquisitionGroup, Activation, MassAnalyzer, Ms1Scan, Precursor,
    Representation,
};
use sage_core::{mass::Tolerance, spectrum::RawSpectrum};
use std::collections::HashMap;
use tokio::io::AsyncBufRead;

/// Standard alphabet that accepts padded and unpadded input, as base64 0.13
/// `decode` did.
const BASE64: GeneralPurpose = GeneralPurpose::new(
    &base64::alphabet::STANDARD,
    general_purpose::PAD.with_decode_padding_mode(DecodePaddingMode::Indifferent),
);

#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
/// Which tag are we inside?
enum State {
    Spectrum,
    Scan,
    BinaryDataArray,
    Binary,
    Precursor,
    SelectedIon,
}

#[derive(Copy, Clone, Debug)]
enum BinaryKind {
    Intensity,
    Mz,
    Noise,
    Charge,
    /// MS1 inverse reduced ion mobility per peak (`MS:1003006`).
    Mobility,
}

#[derive(Copy, Clone, Debug)]
enum Dtype {
    F32,
    F64,
    I32,
    I64,
}

/// Base64 held per batch before the arrays are decoded in parallel. One
/// 1.2 GB Thermo mzML is about 600 MB of base64, so a batch is a small part of
/// a file.
///
/// This bounds the queue, not the reader: `decode_batch` gives every worker
/// thread a base64 buffer and an inflate buffer that grow to the largest array
/// that worker has seen and are never shrunk, so a file's resident decode
/// memory is this batch plus threads x (largest base64 array + largest
/// inflated array). Profile-mode MS1 arrays are what make that term large.
const DECODE_BATCH_BYTES: usize = 32 * 1024 * 1024;

/// One mzML binary data array, still base64-encoded.
struct PendingArray {
    kind: BinaryKind,
    dtype: Dtype,
    compression: bool,
    base64: Vec<u8>,
}

/// A fully parsed spectrum whose arrays have not been decoded yet.
struct PendingSpectrum {
    spectrum: RawSpectrum,
    arrays: Vec<PendingArray>,
    /// The spectrum's `defaultArrayLength`, when its arrays should hold
    /// that many values (no array states its own `arrayLength`).
    declared: Option<usize>,
}

/// Decode one batch of spectra in parallel and append them in file order.
///
/// The XML scan has to stay serial, but base64 and inflate do not, and they
/// are most of the cost of reading an mzML. `signal_to_noise` divides
/// intensities by the noise array for that MS level, as the serial decoder
/// did. Buffers and the decompressor are per worker thread, so the reuse from
/// the serial version is kept.
fn decode_batch(
    batch: Vec<PendingSpectrum>,
    signal_to_noise: Option<u8>,
    spectra: &mut Vec<RawSpectrum>,
) -> Result<(), MzMLError> {
    if batch.is_empty() {
        return Ok(());
    }
    let decoded = batch
        .into_par_iter()
        .map_init(
            || (Vec::<u8>::new(), Vec::<u8>::new(), Decompress::new(true)),
            |(base64_buffer, inflate_buffer, inflater), pending| {
                let PendingSpectrum {
                    mut spectrum,
                    arrays,
                    declared,
                } = pending;
                let mut noise_array = Vec::new();
                for array in &arrays {
                    base64_buffer.clear();
                    BASE64.decode_vec(&array.base64, base64_buffer)?;
                    let bytes = match array.compression {
                        false => &base64_buffer[..],
                        true => {
                            inflate_into(inflater, base64_buffer, inflate_buffer)?;
                            &inflate_buffer[..]
                        }
                    };
                    match array.kind {
                        BinaryKind::Intensity => {
                            spectrum.intensity = decode_float_array(bytes, array.dtype)?;
                        }
                        BinaryKind::Mz => {
                            spectrum.mz = decode_float_array(bytes, array.dtype)?;
                        }
                        BinaryKind::Noise => {
                            noise_array = decode_float_array(bytes, array.dtype)?;
                        }
                        BinaryKind::Charge => {
                            spectrum.fragment_charges =
                                Some(decode_charge_array(bytes, array.dtype)?);
                        }
                        BinaryKind::Mobility => {
                            spectrum.mobility = Some(decode_float_array(bytes, array.dtype)?);
                        }
                    }
                }
                // Arrays shorter than the spectrum declares lost peaks in
                // transfer or conversion. A spectrum with no arrays at all
                // (an excerpt, or metadata only) is not judged.
                if spectrum.mz.len() != spectrum.intensity.len()
                    || declared.is_some_and(|declared| {
                        !arrays.is_empty()
                            && !spectrum.metadata_only
                            && spectrum.mz.len() != declared
                    })
                {
                    return Err(MzMLError::ArrayLengths(spectrum.id));
                }
                if spectrum.mobility.as_ref().is_some_and(|mobility| {
                    mobility.len() != spectrum.mz.len()
                        || mobility.len() != spectrum.intensity.len()
                }) {
                    return Err(MzMLError::Malformed);
                }
                if spectrum
                    .fragment_charges
                    .as_ref()
                    .is_some_and(|charges| charges.len() != spectrum.mz.len())
                {
                    log::warn!(
                        "ignoring fragment charge array with length different from m/z array for spectrum {}",
                        spectrum.id
                    );
                    spectrum.fragment_charges = None;
                }
                if signal_to_noise == Some(spectrum.ms_level) && !noise_array.is_empty() {
                    spectrum
                        .intensity
                        .iter_mut()
                        .zip(noise_array.iter())
                        .for_each(|(int, noise)| *int /= noise);
                }
                Ok(spectrum)
            },
        )
        .collect::<Vec<Result<RawSpectrum, MzMLError>>>();
    // `collect::<Result<_, _>>` would short-circuit on whichever worker failed
    // first; walking the results in index order reports the earliest bad array
    // in the file, as the serial decoder did.
    for spectrum in decoded {
        spectra.push(spectrum?);
    }
    Ok(())
}

/// Inflate one zlib-compressed mzML binary array into `output`, reusing both
/// the decompressor and the output buffer across arrays.
///
/// A 1.2 GB Thermo mzML holds on the order of 300,000 arrays, and the previous
/// `async_compression` decoder built a decompressor, a future and an output
/// allocation for every one of them while the parse loop awaited it.
fn inflate_into(
    inflater: &mut Decompress,
    input: &[u8],
    output: &mut Vec<u8>,
) -> Result<(), MzMLError> {
    fn invalid(error: impl std::fmt::Display) -> MzMLError {
        MzMLError::IOError(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            error.to_string(),
        ))
    }

    inflater.reset(true);
    output.clear();
    // mzML arrays inflate to roughly 1.7x their compressed size; ask for twice
    // that and grow only if a stream beats the guess.
    output.reserve(input.len().saturating_mul(2).max(64));
    loop {
        let consumed = inflater.total_in() as usize;
        let before_out = inflater.total_out();
        let status = inflater
            .decompress_vec(&input[consumed..], output, FlushDecompress::Finish)
            .map_err(invalid)?;
        match status {
            Status::StreamEnd => return Ok(()),
            // `decompress_vec` only writes into spare capacity, so no progress
            // means the buffer is full, not that the stream is truncated.
            Status::Ok | Status::BufError => {
                if inflater.total_out() == before_out && inflater.total_in() as usize == consumed {
                    if output.len() < output.capacity() {
                        return Err(invalid("truncated zlib stream in a binary array"));
                    }
                    output.reserve(output.capacity().max(64));
                }
            }
        }
    }
}

fn decode_float_array(bytes: &[u8], dtype: Dtype) -> Result<Vec<f32>, MzMLError> {
    match dtype {
        Dtype::F32 => {
            let (chunks, remainder) = bytes.as_chunks::<4>();
            let values = chunks
                .iter()
                .map(|chunk| f32::from_le_bytes(*chunk))
                .collect();
            if remainder.is_empty() {
                Ok(values)
            } else {
                Err(MzMLError::Malformed)
            }
        }
        Dtype::F64 => {
            let (chunks, remainder) = bytes.as_chunks::<8>();
            let values = chunks
                .iter()
                .map(|chunk| f64::from_le_bytes(*chunk) as f32)
                .collect();
            if remainder.is_empty() {
                Ok(values)
            } else {
                Err(MzMLError::Malformed)
            }
        }
        Dtype::I32 | Dtype::I64 => Err(MzMLError::InvalidFloatArrayType),
    }
}

fn decode_charge_array(bytes: &[u8], dtype: Dtype) -> Result<Vec<u8>, MzMLError> {
    let values = match dtype {
        Dtype::I32 => {
            let (chunks, remainder) = bytes.as_chunks::<4>();
            let values = chunks
                .iter()
                .map(|chunk| i32::from_le_bytes(*chunk) as i64)
                .collect::<Vec<_>>();
            if remainder.is_empty() {
                values
            } else {
                return Err(MzMLError::Malformed);
            }
        }
        Dtype::I64 => {
            let (chunks, remainder) = bytes.as_chunks::<8>();
            let values = chunks
                .iter()
                .map(|chunk| i64::from_le_bytes(*chunk))
                .collect::<Vec<_>>();
            if remainder.is_empty() {
                values
            } else {
                return Err(MzMLError::Malformed);
            }
        }
        Dtype::F32 | Dtype::F64 => return Err(MzMLError::InvalidChargeArrayType),
    };
    values
        .into_iter()
        .map(|charge| u8::try_from(charge).map_err(|_| MzMLError::InvalidFragmentCharge(charge)))
        .collect()
}

#[derive(Clone, Debug)]
struct CvParam {
    accession: Vec<u8>,
    value: Option<String>,
    unit_accession: Option<Vec<u8>>,
}

impl CvParam {
    fn from_event(ev: &quick_xml::events::BytesStart<'_>) -> Result<Self, MzMLError> {
        let accession = ev
            .try_get_attribute("accession")?
            .ok_or(MzMLError::Malformed)?
            .value
            .into_owned()
            .into_bytes();
        let value = ev
            .try_get_attribute("value")?
            .map(|attribute| attribute.value.into_owned());
        let unit_accession = ev
            .try_get_attribute("unitAccession")?
            .map(|attribute| attribute.value.into_owned().into_bytes());
        Ok(Self {
            accession,
            value,
            unit_accession,
        })
    }

    fn parse_value<T>(&self) -> Result<T, MzMLError>
    where
        T: std::str::FromStr,
        MzMLError: From<T::Err>,
    {
        self.value
            .as_deref()
            .ok_or(MzMLError::Malformed)?
            .parse()
            .map_err(Into::into)
    }
}

// MUST supply only one of the following
const ZLIB_COMPRESSION: &[u8] = b"MS:1000574";
const NO_COMPRESSION: &[u8] = b"MS:1000576";

// Numpress encodings, alone or followed by zlib. Sage has no numpress
// decoder: an array in one of these is rejected by name, because the bytes
// are not IEEE floats and reading them as floats gives wrong numbers quietly.
const NUMPRESS_LINEAR: &[u8] = b"MS:1002312";
const NUMPRESS_PIC: &[u8] = b"MS:1002313";
const NUMPRESS_SLOF: &[u8] = b"MS:1002314";
const NUMPRESS_LINEAR_ZLIB: &[u8] = b"MS:1002746";
const NUMPRESS_PIC_ZLIB: &[u8] = b"MS:1002747";
const NUMPRESS_SLOF_ZLIB: &[u8] = b"MS:1002748";

/// The name of a numpress compression term, for the error message.
fn numpress_name(accession: &[u8]) -> Option<&'static str> {
    match accession {
        NUMPRESS_LINEAR => Some("MS-Numpress linear prediction compression"),
        NUMPRESS_PIC => Some("MS-Numpress positive integer compression"),
        NUMPRESS_SLOF => Some("MS-Numpress short logged float compression"),
        NUMPRESS_LINEAR_ZLIB => Some("MS-Numpress linear prediction compression followed by zlib"),
        NUMPRESS_PIC_ZLIB => Some("MS-Numpress positive integer compression followed by zlib"),
        NUMPRESS_SLOF_ZLIB => Some("MS-Numpress short logged float compression followed by zlib"),
        _ => None,
    }
}

// MUST supply only one of the following
const INTENSITY_ARRAY: &[u8] = b"MS:1000515";
const MZ_ARRAY: &[u8] = b"MS:1000514";
const NOISE_ARRAY: &[u8] = b"MS:1002744";
const CHARGE_ARRAY: &[u8] = b"MS:1000516";

// MUST supply only one of the following
const FLOAT_64: &[u8] = b"MS:1000523";
const FLOAT_32: &[u8] = b"MS:1000521";
const INT_64: &[u8] = b"MS:1000522";
const INT_32: &[u8] = b"MS:1000519";

const MS_LEVEL: &[u8] = b"MS:1000511";
const PROFILE: &[u8] = b"MS:1000128";
const CENTROID: &[u8] = b"MS:1000127";
const TOTAL_ION_CURRENT: &[u8] = b"MS:1000285";

const SCAN_START_TIME: &[u8] = b"MS:1000016";
const UNIT_SECONDS: &[u8] = b"UO:0000010";
const UNIT_MINUTES: &[u8] = b"UO:0000031";
const ION_INJECTION_TIME: &[u8] = b"MS:1000927";

const SELECTED_ION_MZ: &[u8] = b"MS:1000744";
const SELECTED_ION_INT: &[u8] = b"MS:1000042";
const SELECTED_ION_CHARGE: &[u8] = b"MS:1000041";

const ISO_WINDOW_TARGET: &[u8] = b"MS:1000827";
const ISO_WINDOW_LOWER: &[u8] = b"MS:1000828";
const ISO_WINDOW_UPPER: &[u8] = b"MS:1000829";

const INVERSE_ION_MOBILITY: &[u8] = b"MS:1002815";
/// Mean inverse reduced ion mobility array, one value per peak, as msconvert
/// writes for timsTOF MS1 spectra with combined ion mobility.
const INVERSE_ION_MOBILITY_ARRAY: &[u8] = b"MS:1003006";
/// Volt-second per square centimeter.
const UNIT_VOLT_SECOND_PER_SQUARE_CM: &[u8] = b"MS:1002814";
/// Widest `ion mobility lower/upper limit` range (V*s/cm^2) read as one
/// precursor's isolation. A PASEF precursor's range is about 0.02 (0.0211 to
/// 0.0220 in a timsTOF Ultra 2 run converted with `--ddaProcessing`); a
/// spectrum summed over a whole frame spans about 0.8 and says nothing about
/// its precursors' mobility.
const MAX_PRECURSOR_MOBILITY_RANGE: f32 = 0.1;
/// msconvert's userParams for the mobility range of a timsTOF spectrum.
const ION_MOBILITY_LOWER_LIMIT: &str = "ion mobility lower limit";
const ION_MOBILITY_UPPER_LIMIT: &str = "ion mobility upper limit";

const FILTER_STRING: &[u8] = b"MS:1000512";
/// Spectrum types of a narrow targeted MS1 scan.
const SIM_SPECTRUM: &[u8] = b"MS:1000582";
const ZOOM_SCAN: &[u8] = b"MS:1000497";

/// Whether a spectrum type is that of light, not ions: an electromagnetic
/// radiation, emission or absorption spectrum, such as those of a diode array
/// detector. Its x values are wavelengths and it has no MS level.
pub(crate) fn is_radiation_spectrum(accession: &str) -> bool {
    matches!(accession, "MS:1000804" | "MS:1000805" | "MS:1000806")
}
/// A scan's m/z window, in `<scanWindow>`.
const SCAN_WINDOW_LOWER: &[u8] = b"MS:1000501";
const SCAN_WINDOW_UPPER: &[u8] = b"MS:1000500";

/// Activation methods, from `<precursor><activation>`.
fn activation_flag(accession: &[u8]) -> Option<Activation> {
    Activation::from_psi_ms(std::str::from_utf8(accession).ok()?)
}

/// Mass analyzers, from `<instrumentConfiguration><componentList><analyzer>`.
fn analyzer_term(accession: &[u8]) -> Option<MassAnalyzer> {
    MassAnalyzer::from_psi_ms(std::str::from_utf8(accession).ok()?)
}

pub struct MzMLReader {
    ms_level: Option<u8>,
    // If set to Some(level) and noise intensities are present in the MzML file,
    // divide intensities at this MS-level by noise to calculate S/N
    signal_to_noise: Option<u8>,
    /// Whether MS1 arrays are decoded. When false an MS1 spectrum is kept
    /// with its metadata and no peaks ([`RawSpectrum::metadata_only`]), as
    /// the Thermo `.raw` reader does for a search that reads only MS2.
    decode_ms1: bool,

    file_id: usize,
    /// How much base64 one decode batch holds, [`DECODE_BATCH_BYTES`] unless a
    /// test lowers it to reach the mid-parse flush without a 32 MB fixture.
    decode_batch_bytes: usize,
}

impl MzMLReader {
    /// Create a new [`MzMLReader`] with a minimum MS level filter
    ///
    /// # Example
    ///
    /// A minimum level of 2 will not parse or return MS1 scans
    pub fn with_file_id_and_level_filter(file_id: usize, ms_level: u8) -> Self {
        Self {
            ms_level: Some(ms_level),
            file_id,
            signal_to_noise: None,
            decode_ms1: true,
            decode_batch_bytes: DECODE_BATCH_BYTES,
        }
    }

    pub fn with_file_id(file_id: usize) -> Self {
        Self {
            ms_level: None,
            signal_to_noise: None,
            decode_ms1: true,
            file_id,
            decode_batch_bytes: DECODE_BATCH_BYTES,
        }
    }

    pub fn set_file_id(&mut self, file_id: usize) -> &mut Self {
        self.file_id = file_id;
        self
    }

    /// Decode a batch as soon as it holds this much base64. Only tests change
    /// it; the search path always uses [`DECODE_BATCH_BYTES`].
    #[cfg(test)]
    fn set_decode_batch_bytes(&mut self, bytes: usize) -> &mut Self {
        self.decode_batch_bytes = bytes.max(1);
        self
    }

    pub fn set_signal_to_noise(&mut self, sn: Option<u8>) -> &mut Self {
        self.signal_to_noise = sn;
        self
    }

    /// Decode MS1 arrays (the default), or keep MS1 spectra without peaks.
    ///
    /// A search that reads only MS2 passes false: the MS1 base64 is neither
    /// copied, decoded nor inflated, and each MS1 spectrum is returned with
    /// its metadata, `metadata_only` set and no peaks. It still dates the file
    /// for quality control and measures nothing.
    pub fn set_decode_ms1(&mut self, decode_ms1: bool) -> &mut Self {
        self.decode_ms1 = decode_ms1;
        self
    }

    /// Whether the arrays of a spectrum at this MS level are passed over. A
    /// spectrum whose level is not known yet (0) is decoded, so nothing is
    /// dropped on a guess.
    fn skips_arrays(&self, ms_level: u8) -> bool {
        !self.decode_ms1 && ms_level == 1
    }

    /// Here be dragons -
    /// Seriously, this kinda sucks because it's a giant imperative, stateful loop.
    /// But I also don't want to spend any more time working on an mzML parser...
    pub async fn parse<B: AsyncBufRead + Unpin>(
        &self,
        b: B,
    ) -> Result<Vec<RawSpectrum>, MzMLError> {
        let mut reader = Reader::from_reader(b);
        let mut buf = Vec::new();

        let mut state = None;
        let mut compression = false;
        let mut pending_arrays: Vec<PendingArray> = Vec::new();
        let mut pending: Vec<PendingSpectrum> = Vec::new();
        let mut pending_bytes = 0usize;
        let mut binary_dtype = Dtype::F64;
        let mut binary_array = None;

        let mut spectrum = RawSpectrum::default_with_file_id(self.file_id);
        let mut precursor = Precursor::default();
        let mut iso_window_lo: Option<f32> = None;
        // msconvert's spectrum-level `ion mobility lower/upper limit`
        // userParams (V*s/cm^2): the precursor mobility of a timsTOF MS2
        // spectrum when no MS:1002815 is written.
        let mut mobility_limits: (Option<f32>, Option<f32>) = (None, None);
        let mut iso_window_hi: Option<f32> = None;
        let mut spectra = Vec::new();
        let mut undecoded_ms1 = 0usize;
        // The current spectrum is one of light, and how many there were.
        let mut radiation = false;
        let mut radiation_spectra = 0usize;

        let mut referenceable_params: HashMap<String, Vec<CvParam>> = HashMap::new();
        let mut current_referenceable_group: Option<String> = None;

        // Analyzer of each instrument configuration; a scan names its
        // configuration or inherits the run default.
        let mut analyzers: HashMap<String, MassAnalyzer> = HashMap::new();
        let mut current_instrument: Option<String> = None;
        let mut in_analyzer = false;
        let mut default_instrument: Option<String> = None;
        let mut scan_instrument: Option<String> = None;
        let mut filter_string: Option<String> = None;
        let mut activation = Activation::Unknown;

        macro_rules! extract {
            ($ev:expr, $key:expr) => {
                $ev.try_get_attribute($key)?
                    .ok_or(MzMLError::Malformed)?
                    .value
            };
        }

        macro_rules! apply_cv_param {
            ($param:expr) => {{
                let param = $param;
                match state {
                    Some(State::BinaryDataArray) => match param.accession.as_slice() {
                        ZLIB_COMPRESSION => compression = true,
                        NO_COMPRESSION => compression = false,
                        FLOAT_64 => binary_dtype = Dtype::F64,
                        FLOAT_32 => binary_dtype = Dtype::F32,
                        INT_64 => binary_dtype = Dtype::I64,
                        INT_32 => binary_dtype = Dtype::I32,
                        INTENSITY_ARRAY => binary_array = Some(BinaryKind::Intensity),
                        MZ_ARRAY => binary_array = Some(BinaryKind::Mz),
                        NOISE_ARRAY => binary_array = Some(BinaryKind::Noise),
                        CHARGE_ARRAY => binary_array = Some(BinaryKind::Charge),
                        // MS1 only: LFQ reads MS1 mobility, and an MS2 array
                        // would be one more array to decode for nothing.
                        INVERSE_ION_MOBILITY_ARRAY if spectrum.ms_level == 1 => {
                            if param.unit_accession.as_deref()
                                != Some(UNIT_VOLT_SECOND_PER_SQUARE_CM)
                            {
                                return Err(MzMLError::UnsupportedCV(
                                    "an inverse ion mobility array (MS:1003006) needs \
                                     MS:1002814 (V*s/cm^2) units"
                                        .into(),
                                ));
                            }
                            binary_array = Some(BinaryKind::Mobility);
                        }
                        accession if numpress_name(accession).is_some() => {
                            return Err(MzMLError::UnsupportedCV(format!(
                                "{} ({}): Sage reads zlib-compressed or uncompressed \
                                 binary arrays only",
                                String::from_utf8_lossy(accession),
                                numpress_name(accession).expect("matched just above"),
                            )));
                        }
                        _ => {}
                    },
                    Some(State::Spectrum) => match param.accession.as_slice() {
                        MS_LEVEL => {
                            let level = param.parse_value()?;
                            if let Some(filter) = self.ms_level {
                                if level != filter {
                                    spectrum = RawSpectrum::default_with_file_id(self.file_id);
                                    state = None;
                                }
                            }
                            spectrum.ms_level = level;
                        }
                        accession
                            if std::str::from_utf8(accession).is_ok_and(is_radiation_spectrum) =>
                        {
                            radiation = true;
                        }
                        PROFILE => spectrum.representation = Representation::Profile,
                        CENTROID => spectrum.representation = Representation::Centroid,
                        SIM_SPECTRUM => spectrum.ms1_scan = Ms1Scan::SelectedIonMonitoring,
                        ZOOM_SCAN => spectrum.ms1_scan = Ms1Scan::Zoom,
                        TOTAL_ION_CURRENT => {
                            let value = param.parse_value()?;
                            if value == 0.0 {
                                spectrum = RawSpectrum::default_with_file_id(self.file_id);
                                state = None;
                            } else {
                                spectrum.total_ion_current = value;
                            }
                        }
                        _ => {}
                    },
                    Some(State::Precursor) => match param.accession.as_slice() {
                        accession if activation_flag(accession).is_some() => {
                            let next = activation_flag(accession).expect("checked above");
                            activation = activation.combine(next);
                        }
                        ISO_WINDOW_TARGET => {
                            let target: f32 = param.parse_value()?;
                            precursor.isolation_target = (target > 0.0).then_some(target);
                            if precursor.mz == 0.0 {
                                precursor.mz = target;
                            }
                        }
                        ISO_WINDOW_LOWER => iso_window_lo = Some(param.parse_value()?),
                        ISO_WINDOW_UPPER => iso_window_hi = Some(param.parse_value()?),
                        _ => {}
                    },
                    Some(State::SelectedIon) => match param.accession.as_slice() {
                        SELECTED_ION_CHARGE => {
                            // A charge of 0 is the converter's "unknown": the
                            // search then tries its charge range.
                            let charge: u8 = param.parse_value()?;
                            precursor.charge = (charge > 0).then_some(charge);
                        }
                        SELECTED_ION_MZ => {
                            let value = param.parse_value()?;
                            if value != 0.0 {
                                precursor.mz = value;
                            }
                        }
                        SELECTED_ION_INT => precursor.intensity = Some(param.parse_value()?),
                        INVERSE_ION_MOBILITY => {
                            precursor.inverse_ion_mobility = Some(param.parse_value()?);
                        }
                        _ => {}
                    },
                    Some(State::Scan) => match param.accession.as_slice() {
                        SCAN_START_TIME => {
                            let scan_start_time: f32 = param.parse_value()?;
                            spectrum.scan_start_time = match param.unit_accession.as_deref() {
                                Some(UNIT_SECONDS) => scan_start_time / 60.0,
                                Some(UNIT_MINUTES) => scan_start_time,
                                _ => return Err(MzMLError::Malformed),
                            };
                        }
                        ION_INJECTION_TIME => {
                            spectrum.ion_injection_time = param.parse_value()?;
                        }
                        FILTER_STRING => {
                            filter_string = param.value.as_deref().map(str::to_string);
                        }
                        // Several windows: the span of all of them.
                        SCAN_WINDOW_LOWER => {
                            let lower: f32 = param.parse_value()?;
                            let (lo, hi) = spectrum.scan_window.unwrap_or((lower, f32::MIN));
                            spectrum.scan_window = Some((lo.min(lower), hi));
                        }
                        SCAN_WINDOW_UPPER => {
                            let upper: f32 = param.parse_value()?;
                            let (lo, hi) = spectrum.scan_window.unwrap_or((f32::MAX, upper));
                            spectrum.scan_window = Some((lo, hi.max(upper)));
                        }
                        INVERSE_ION_MOBILITY => {
                            precursor.inverse_ion_mobility = Some(param.parse_value()?);
                        }
                        _ => {}
                    },
                    _ => {}
                }
            }};
        }

        // Whether the spectrum list was opened, and closed.
        let mut spectrum_list = (false, false);
        let mut declared_length: Option<usize> = None;
        loop {
            match reader.read_event_into_async(&mut buf).await {
                Ok(Event::Start(ref ev)) => {
                    // State transition into child tag
                    state = match (ev.name().into_inner(), state) {
                        ("spectrum", _) => Some(State::Spectrum),
                        ("scan", Some(State::Spectrum)) => Some(State::Scan),
                        ("binaryDataArray", Some(State::Spectrum)) => Some(State::BinaryDataArray),
                        ("binary", Some(State::BinaryDataArray)) => Some(State::Binary),
                        ("precursor", Some(State::Spectrum)) => Some(State::Precursor),
                        ("selectedIon", Some(State::Precursor)) => Some(State::SelectedIon),
                        _ => state,
                    };
                    match ev.name().into_inner() {
                        "spectrumList" => spectrum_list.0 = true,
                        "spectrum" => {
                            let id = extract!(ev, "id");
                            let id = &*id;
                            spectrum.id = id.to_string();
                            declared_length = ev
                                .try_get_attribute("defaultArrayLength")?
                                .and_then(|length| length.value.parse::<usize>().ok());
                        }
                        "binaryDataArray" => {
                            // An array with its own length overrides the
                            // spectrum's; the check is left to the pairing.
                            if ev.try_get_attribute("arrayLength")?.is_some() {
                                declared_length = None;
                            }
                            // Each array declares its own kind, compression, and
                            // dtype. Unknown or empty arrays must not inherit them.
                            binary_array = None;
                            compression = false;
                            binary_dtype = Dtype::F64;
                        }
                        "precursor" => {
                            // Not all precursor fields have a spectrumRef
                            if let Some(scan) = ev.try_get_attribute("spectrumRef")? {
                                let scan = &*scan.value;
                                precursor.spectrum_ref = Some(scan.to_string())
                            }
                        }
                        "instrumentConfiguration" => {
                            let id = extract!(ev, "id");
                            current_instrument = Some(id.to_string());
                        }
                        "analyzer" => in_analyzer = current_instrument.is_some(),
                        "run" => {
                            if let Some(id) =
                                ev.try_get_attribute("defaultInstrumentConfigurationRef")?
                            {
                                default_instrument = Some(id.value.to_string());
                            }
                        }
                        "scan" => {
                            if let Some(id) = ev.try_get_attribute("instrumentConfigurationRef")? {
                                scan_instrument = Some(id.value.to_string());
                            }
                        }
                        "referenceableParamGroup" => {
                            let id = extract!(ev, "id");
                            let id = id.to_string();
                            referenceable_params.entry(id.clone()).or_default();
                            current_referenceable_group = Some(id);
                        }
                        _ => {}
                    }
                }
                Ok(Event::Empty(ref ev)) => {
                    if ev.name().into_inner() == "cvParam" {
                        let param = CvParam::from_event(ev)?;
                        if in_analyzer {
                            if let (Some(id), Some(analyzer)) =
                                (current_instrument.as_ref(), analyzer_term(&param.accession))
                            {
                                let slot = analyzers.entry(id.clone()).or_default();
                                *slot = slot.combine(analyzer);
                            }
                        } else if let Some(group) = current_referenceable_group.as_ref() {
                            referenceable_params
                                .get_mut(group)
                                .ok_or(MzMLError::Malformed)?
                                .push(param);
                        } else {
                            apply_cv_param!(&param);
                        }
                    } else if ev.name().into_inner() == "userParam"
                        && matches!(state, Some(State::Spectrum))
                    {
                        let name = ev.try_get_attribute("name")?.map(|a| a.value.into_owned());
                        let unit = ev
                            .try_get_attribute("unitAccession")?
                            .map(|a| a.value.into_owned());
                        if unit.as_deref().map(str::as_bytes)
                            == Some(UNIT_VOLT_SECOND_PER_SQUARE_CM)
                        {
                            let value = || -> Result<Option<f32>, MzMLError> {
                                Ok(ev
                                    .try_get_attribute("value")?
                                    .map(|a| a.value.parse::<f32>())
                                    .transpose()?)
                            };
                            match name.as_deref() {
                                Some(ION_MOBILITY_LOWER_LIMIT) => mobility_limits.0 = value()?,
                                Some(ION_MOBILITY_UPPER_LIMIT) => mobility_limits.1 = value()?,
                                _ => {}
                            }
                        }
                    } else if ev.name().into_inner() == "referenceableParamGroupRef" {
                        let id = extract!(ev, "ref");
                        let id = &*id;
                        let params = referenceable_params
                            .get(id)
                            .ok_or_else(|| MzMLError::UnknownReferenceableParamGroup(id.into()))?
                            .clone();
                        for param in &params {
                            apply_cv_param!(param);
                        }
                    }
                }
                Ok(Event::Text(text)) => {
                    if let Some(State::Binary) = state {
                        if let Some(filter) = self.ms_level {
                            if spectrum.ms_level != filter {
                                continue;
                            }
                        }
                        // An MS1 array this search does not read, or an
                        // array of a spectrum of light, is not copied out of
                        // the XML buffer.
                        if radiation || self.skips_arrays(spectrum.ms_level) {
                            binary_array = None;
                        }
                        let raw = text.into_inner();
                        // There are occasionally empty binary data arrays, or unknown CVs
                        if raw.is_empty() || binary_array.is_none() {
                            continue;
                        }
                        if let Some(kind) = binary_array.take() {
                            pending_bytes += raw.len();
                            pending_arrays.push(PendingArray {
                                kind,
                                dtype: binary_dtype,
                                compression,
                                base64: raw.into_owned().into_bytes(),
                            });
                        }
                    }
                }
                Ok(Event::GeneralRef(_)) if matches!(state, Some(State::Binary)) => {
                    return Err(MzMLError::BinaryEntityReference);
                }
                Ok(Event::End(ev)) => {
                    if ev.name().into_inner() == "spectrumList" {
                        spectrum_list.1 = true;
                    }
                    state = match (state, ev.name().into_inner()) {
                        (Some(State::Binary), "binary") => Some(State::BinaryDataArray),
                        (Some(State::BinaryDataArray), "binaryDataArray") => Some(State::Spectrum),
                        (Some(State::SelectedIon), "selectedIon") => Some(State::Precursor),
                        (Some(State::Precursor), "precursor") => {
                            // An MS3 reporter scan (SPS-MS3) may name its MS2 scan
                            // without an m/z; the link is all quantification needs.
                            let ms3_link =
                                spectrum.ms_level > 2 && precursor.spectrum_ref.is_some();
                            if precursor.mz != 0.0 || ms3_link {
                                // The offsets are relative to the isolation target;
                                // the window is kept relative to the selected m/z,
                                // which may sit an isotope or more from it.
                                let shift = precursor
                                    .isolation_target
                                    .filter(|_| precursor.mz != 0.0)
                                    .map_or(0.0, |target| target - precursor.mz);
                                precursor.isolation_window = match (iso_window_lo, iso_window_hi) {
                                    (Some(lo), Some(hi)) => {
                                        Some(Tolerance::Da(shift - lo, shift + hi))
                                    }
                                    _ => None,
                                };
                                spectrum.precursors.push(precursor);
                            }
                            // Other precursors without an m/z are dropped whole, so
                            // their charge, spectrumRef, and mobility cannot leak onward.
                            precursor = Precursor::default();
                            iso_window_lo = None;
                            iso_window_hi = None;
                            Some(State::Spectrum)
                        }
                        (Some(State::Scan), "scan") => Some(State::Spectrum),
                        (_, "referenceableParamGroup") => {
                            current_referenceable_group = None;
                            state
                        }
                        (_, "analyzer") => {
                            in_analyzer = false;
                            state
                        }
                        (_, "instrumentConfiguration") => {
                            current_instrument = None;
                            state
                        }
                        (_, "spectrum") => {
                            let configured = scan_instrument
                                .take()
                                .or_else(|| default_instrument.clone())
                                .and_then(|id| analyzers.get(&id).copied())
                                .unwrap_or_default();
                            // A narrow scan the spectrum type does not name
                            // may still be named by its Thermo filter, which
                            // also gives the window when no scanWindow does.
                            if let Some(filter) = filter_string.as_deref() {
                                if spectrum.ms1_scan == Ms1Scan::Full {
                                    spectrum.ms1_scan = Ms1Scan::from_thermo_filter(filter);
                                }
                                if spectrum.scan_window.is_none() {
                                    spectrum.scan_window = thermo_filter_scan_window(filter);
                                }
                            }
                            spectrum.scan_window = spectrum.scan_window.filter(|(lo, hi)| lo < hi);
                            spectrum.acquisition = AcquisitionGroup::resolve(
                                filter_string.take().as_deref(),
                                configured,
                                activation,
                            );
                            activation = Activation::Unknown;
                            // A single precursor without MS:1002815 takes the
                            // middle of the spectrum's mobility range when that
                            // range is one precursor's isolation (msconvert
                            // --ddaProcessing). A wide range, or several
                            // precursors sharing it, leaves the mobility unknown,
                            // and LFQ then traces by mass alone.
                            if let ((Some(lower), Some(upper)), [precursor]) =
                                (mobility_limits, spectrum.precursors.as_mut_slice())
                            {
                                if lower <= upper && upper - lower <= MAX_PRECURSOR_MOBILITY_RANGE {
                                    precursor
                                        .inverse_ion_mobility
                                        .get_or_insert((lower + upper) / 2.0);
                                }
                            }
                            mobility_limits = (None, None);
                            // A spectrum discarded mid-parse (zero TIC or a filtered
                            // MS level) leaves `state` empty; never emit its
                            // reset placeholder.
                            let radiation = std::mem::take(&mut radiation);
                            radiation_spectra += usize::from(radiation);
                            let allow = state.is_some()
                                && !radiation
                                && self
                                    .ms_level
                                    .as_ref()
                                    .map(|&level| level == spectrum.ms_level)
                                    .unwrap_or(true);

                            if allow && self.skips_arrays(spectrum.ms_level) {
                                // The level is read before the arrays, so
                                // none were kept; clearing covers a file that
                                // states it after them.
                                pending_arrays.clear();
                                spectrum.metadata_only = true;
                                undecoded_ms1 += 1;
                            }
                            if allow {
                                pending.push(PendingSpectrum {
                                    spectrum,
                                    arrays: std::mem::take(&mut pending_arrays),
                                    declared: declared_length.take(),
                                });
                            } else {
                                pending_arrays.clear();
                            }
                            if pending_bytes >= self.decode_batch_bytes {
                                decode_batch(
                                    std::mem::take(&mut pending),
                                    self.signal_to_noise,
                                    &mut spectra,
                                )?;
                                pending_bytes = 0;
                            }
                            spectrum = RawSpectrum::default_with_file_id(self.file_id);
                            // Scan-level mobility of a spectrum without precursors
                            // belongs to that spectrum only.
                            precursor = Precursor::default();
                            iso_window_lo = None;
                            iso_window_hi = None;
                            None
                        }
                        _ => state,
                    };
                }
                Ok(Event::Eof) => {
                    if spectrum_list == (true, false) {
                        return Err(MzMLError::Truncated);
                    }
                    break;
                }
                Ok(_) => {}
                // A read error is not the end of the file: a partial file must
                // not pass as a complete search.
                Err(err) => return Err(err.into()),
            }
            buf.clear();
        }
        decode_batch(pending, self.signal_to_noise, &mut spectra)?;
        if radiation_spectra > 0 {
            log::info!(
                "{radiation_spectra} spectra left out: ultraviolet or other light spectra, \
                 not mass spectra"
            );
        }
        if undecoded_ms1 > 0 {
            log::debug!(
                "{} MS1 spectra were not decoded; this search reads only MS2",
                undecoded_ms1
            );
        }
        Ok(spectra)
    }
}

#[derive(thiserror::Error, Debug)]
pub enum MzMLError {
    #[error("malformed MzML")]
    Malformed,
    #[error("spectrum {0}: its m/z and intensity arrays differ in length")]
    ArrayLengths(String),
    #[error("the file ends inside its spectrum list: it is truncated")]
    Truncated,
    #[error("unsupported cvParam {0}")]
    UnsupportedCV(String),
    #[error("m/z, intensity, and noise arrays must use floating-point values")]
    InvalidFloatArrayType,
    #[error("fragment charge arrays must use 32-bit or 64-bit integers")]
    InvalidChargeArrayType,
    #[error("fragment charge {0} is outside the supported range 0 through 255")]
    InvalidFragmentCharge(i64),
    #[error("unknown referenceableParamGroup `{0}`")]
    UnknownReferenceableParamGroup(String),
    #[error("XML parsing error: {0}")]
    XMLError(#[from] quick_xml::Error),
    #[error("XML attribute error: {0}")]
    XMLAttributeError(#[from] quick_xml::events::attributes::AttrError),
    #[error("XML encoding error: {0}")]
    XMLEncodingError(#[from] quick_xml::encoding::EncodingError),
    #[error(
        "XML entity references in mzML binary arrays are unsupported, use literal base64 data"
    )]
    BinaryEntityReference,
    #[error("io error: {0}")]
    IOError(#[from] std::io::Error),
    #[error("utf8 error: {0}")]
    Utf8Error(#[from] std::str::Utf8Error),
    #[error("error parsing float: {0}")]
    FloatError(#[from] std::num::ParseFloatError),
    #[error("error parsing int: {0}")]
    IntError(#[from] std::num::ParseIntError),
    #[error("error decoding base64: {0}")]
    Base64Error(#[from] base64::DecodeError),
}

#[cfg(test)]
#[path = "../tests/unit/mzml.rs"]
mod test;
