use super::*;
use mzdata::io::{
    mzmlb::{MzMLbWriter, MzMLbWriterBuilder},
    SpectrumWriter,
};
use mzdata::spectrum::{
    bindata::{ArrayType, BinaryArrayMap, BinaryDataArrayType, DataArray},
    Acquisition, IsolationWindow, IsolationWindowState, Precursor as MzDataPrecursor,
    RawSpectrum as MzDataRawSpectrum, ScanEvent, SelectedIon, SpectrumDescription,
};
use mzdata::{mzpeaks::CentroidPeak, mzpeaks::MZPeakSetType};

#[test]
fn reads_mzmlb_spectra_and_precursor_metadata() -> io::Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("tiny.mzMLb");
    let peaks = MZPeakSetType::new(vec![
        CentroidPeak::new(100.0, 10.0, 0),
        CentroidPeak::new(200.0, 20.0, 1),
    ]);
    let mut acquisition = Acquisition::default();
    acquisition.scans.push(ScanEvent {
        start_time: 12.5,
        injection_time: 7.0,
        ..ScanEvent::default()
    });
    let mut arrays = BinaryArrayMap::from(&peaks);
    let mut charge_array =
        DataArray::from_name_and_type(&ArrayType::ChargeArray, BinaryDataArrayType::Int32);
    charge_array.extend(&[2i32, 0]).unwrap();
    arrays.add(charge_array);
    let spectrum = MzDataRawSpectrum {
        description: SpectrumDescription {
            id: "scan=42".into(),
            ms_level: 2,
            signal_continuity: SignalContinuity::Centroid,
            acquisition,
            precursor: vec![MzDataPrecursor {
                ions: vec![SelectedIon {
                    mz: 500.25,
                    intensity: 123.0,
                    charge: Some(2),
                    ..SelectedIon::default()
                }],
                isolation_window: IsolationWindow::new(
                    500.0,
                    499.5,
                    500.75,
                    IsolationWindowState::Complete,
                ),
                precursor_id: Some("scan=41".into()),
                ..MzDataPrecursor::default()
            }],
            ..SpectrumDescription::default()
        },
        arrays,
    };
    let mut writer: MzMLbWriter = MzMLbWriterBuilder::new(&path).create()?;
    writer.write(&spectrum)?;
    writer.close().map_err(io::Error::from)?;

    let spectra = MzMLbReader::with_file_id(3).parse(&path)?;
    assert_eq!(spectra.len(), 1);
    let spectrum = &spectra[0];
    assert_eq!(spectrum.file_id, 3);
    assert_eq!(spectrum.id, "scan=42");
    assert_eq!(spectrum.scan_start_time, 12.5);
    assert_eq!(spectrum.ion_injection_time, 7.0);
    assert_eq!(spectrum.mz, [100.0, 200.0]);
    assert_eq!(spectrum.intensity, [10.0, 20.0]);
    assert_eq!(spectrum.fragment_charges, Some(vec![2, 0]));
    assert_eq!(spectrum.precursors[0].mz, 500.25);
    assert_eq!(spectrum.precursors[0].charge, Some(2));
    // The written bounds 499.5-500.75, relative to the selected 500.25 (not
    // to the target 500.0).
    assert_eq!(
        spectrum.precursors[0].isolation_window,
        Some(Tolerance::Da(-0.75, 0.5))
    );
    Ok(())
}

fn written_spectrum(id: &str, ms_level: u8, start_time: f64, mz: f64) -> MzDataRawSpectrum {
    let peaks = MZPeakSetType::new(vec![
        CentroidPeak::new(mz, 10.0, 0),
        CentroidPeak::new(mz + 100.0, 20.0, 1),
    ]);
    let mut acquisition = Acquisition::default();
    acquisition.scans.push(ScanEvent {
        start_time,
        injection_time: 3.0,
        ..ScanEvent::default()
    });
    let precursor = (ms_level == 2)
        .then(|| MzDataPrecursor {
            ions: vec![SelectedIon {
                mz: 600.5,
                charge: Some(2),
                ..SelectedIon::default()
            }],
            ..MzDataPrecursor::default()
        })
        .into_iter()
        .collect();
    MzDataRawSpectrum {
        description: SpectrumDescription {
            id: id.into(),
            ms_level,
            signal_continuity: SignalContinuity::Centroid,
            acquisition,
            precursor,
            ..SpectrumDescription::default()
        },
        arrays: BinaryArrayMap::from(&peaks),
    }
}

#[test]
fn ms1_arrays_are_not_read_when_the_search_reads_only_ms2() -> io::Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("dda.mzMLb");
    let mut writer: MzMLbWriter = MzMLbWriterBuilder::new(&path).create()?;
    for spectrum in [
        written_spectrum("scan=1", 1, 1.0, 400.0),
        written_spectrum("scan=2", 2, 1.5, 150.0),
        written_spectrum("scan=3", 2, 2.0, 160.0),
        written_spectrum("scan=4", 1, 2.5, 410.0),
    ] {
        writer.write(&spectrum)?;
    }
    writer.close().map_err(io::Error::from)?;

    let full = MzMLbReader::with_file_id(2).parse(&path)?;
    let skipped = MzMLbReader::with_file_id(2)
        .set_decode_ms1(false)
        .parse(&path)?;

    assert_eq!(skipped.len(), 4);
    assert_eq!(skipped.len(), full.len());
    for (skipped, full) in skipped.iter().zip(&full) {
        assert_eq!(skipped.id, full.id);
        assert_eq!(skipped.file_id, full.file_id);
        assert_eq!(skipped.ms_level, full.ms_level);
        assert_eq!(skipped.scan_start_time, full.scan_start_time);
        assert_eq!(skipped.ion_injection_time, full.ion_injection_time);
        assert_eq!(skipped.representation, full.representation);
        assert_eq!(skipped.acquisition, full.acquisition);
        if full.ms_level == 1 {
            assert!(skipped.metadata_only, "{}", skipped.id);
            assert!(skipped.mz.is_empty() && skipped.intensity.is_empty());
        } else {
            assert!(!skipped.metadata_only);
            assert_eq!(skipped.mz, full.mz);
            assert_eq!(skipped.intensity, full.intensity);
            assert_eq!(skipped.total_ion_current, full.total_ion_current);
            assert_eq!(
                format!("{:?}", skipped.precursors),
                format!("{:?}", full.precursors)
            );
        }
    }
    assert!(full.iter().all(|s| !s.metadata_only && s.mz.len() == 2));
    Ok(())
}

/// Write one centroid MS1 spectrum with peaks at 100 and 200 m/z.
fn write_ms1_spectrum(path: &Path) -> io::Result<()> {
    let peaks = MZPeakSetType::new(vec![
        CentroidPeak::new(100.0, 10.0, 0),
        CentroidPeak::new(200.0, 20.0, 1),
    ]);
    let arrays = BinaryArrayMap::from(&peaks);
    let spectrum = MzDataRawSpectrum {
        description: SpectrumDescription {
            id: "scan=7".into(),
            ms_level: 1,
            signal_continuity: SignalContinuity::Centroid,
            ..SpectrumDescription::default()
        },
        arrays,
    };
    let mut writer: MzMLbWriter = MzMLbWriterBuilder::new(path).create()?;
    writer.write(&spectrum)?;
    writer.close().map_err(io::Error::from)
}

/// mzdata's mzMLb writer cannot write an `MS:1003006` array, so the
/// conversion is tested on the array map mzdata's reader builds for one (its
/// mzML and mzMLb readers map `MS:1003006` to
/// `MeanInverseReducedIonMobilityArray` with the file's unit).
#[test]
fn reads_ms1_inverse_ion_mobility_arrays_from_mzmlb() {
    use mzdata::params::Unit;
    let arrays = |values: &[f64], unit: Unit| {
        let peaks = MZPeakSetType::new(vec![
            CentroidPeak::new(100.0, 10.0, 0),
            CentroidPeak::new(200.0, 20.0, 1),
        ]);
        let mut arrays = BinaryArrayMap::from(&peaks);
        let mut array = DataArray::from_name_and_type(
            &ArrayType::MeanInverseReducedIonMobilityArray,
            BinaryDataArrayType::Float64,
        );
        array.extend(values).unwrap();
        array.unit = unit;
        arrays.add(array);
        arrays
    };
    let good = arrays(&[1.2, 0.9], Unit::VoltSecondPerSquareCentimeter);
    assert_eq!(
        ms1_mobility(&good, 1, 2, "s").unwrap(),
        Some(vec![1.2, 0.9])
    );
    assert_eq!(ms1_mobility(&good, 2, 2, "s").unwrap(), None);
    let short = arrays(&[1.2], Unit::VoltSecondPerSquareCentimeter);
    assert!(ms1_mobility(&short, 1, 2, "s").is_err());
    let unitless = arrays(&[1.2, 0.9], Unit::Unknown);
    assert!(ms1_mobility(&unitless, 1, 2, "s").is_err());
}

#[test]
fn an_mzmlb_ms1_spectrum_without_a_mobility_array_has_none() -> io::Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("none.mzMLb");
    write_ms1_spectrum(&path)?;
    let spectra = MzMLbReader::with_file_id(0).parse(&path)?;
    assert_eq!(spectra[0].mz, [100.0, 200.0]);
    assert_eq!(spectra[0].mobility, None);
    Ok(())
}

/// An MS2 spectrum whose scan carries `param` (a mobility-like value).
fn ms2_with_scan_param(id: &str, param: Option<mzdata::params::Param>) -> MzDataRawSpectrum {
    let mut spectrum = written_spectrum(id, 2, 1.0, 300.0);
    if let Some(param) = param {
        spectrum.description.acquisition.scans[0]
            .params_mut()
            .push(param);
    }
    spectrum
}

fn mobility_param(accession: u32, value: f64) -> mzdata::params::Param {
    mzdata::params::Param::builder()
        .name("mobility")
        .value(value)
        .curie(mzdata::params::CURIE {
            controlled_vocabulary: mzdata::params::ControlledVocabulary::MS,
            accession,
        })
        .build()
}

#[test]
fn only_inverse_reduced_mobility_is_read_as_ion_mobility() -> io::Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("mobility.mzMLb");
    let mut writer: MzMLbWriter = MzMLbWriterBuilder::new(&path).create()?;
    // 1/K0, FAIMS compensation voltage (V), drift time (ms).
    writer.write(&ms2_with_scan_param(
        "scan=1",
        Some(mobility_param(1002815, 0.95)),
    ))?;
    writer.write(&ms2_with_scan_param(
        "scan=2",
        Some(mobility_param(1001581, -45.0)),
    ))?;
    writer.write(&ms2_with_scan_param(
        "scan=3",
        Some(mobility_param(1002476, 21.5)),
    ))?;
    writer.close().map_err(io::Error::from)?;
    let spectra = MzMLbReader::with_file_id(0).parse(&path)?;
    let mobility = |n: usize| spectra[n].precursors[0].inverse_ion_mobility;
    assert_eq!(mobility(0), Some(0.95));
    assert_eq!(mobility(1), None);
    assert_eq!(mobility(2), None);
    Ok(())
}

#[test]
fn an_arrayless_empty_spectrum_is_kept_empty() -> io::Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("empty.mzMLb");
    let mut empty = written_spectrum("scan=1", 2, 1.0, 300.0);
    empty.arrays = BinaryArrayMap::default();
    let mut writer: MzMLbWriter = MzMLbWriterBuilder::new(&path).create()?;
    writer.write(&empty)?;
    writer.write(&written_spectrum("scan=2", 2, 2.0, 400.0))?;
    writer.close().map_err(io::Error::from)?;
    let spectra = MzMLbReader::with_file_id(0).parse(&path)?;
    assert_eq!(spectra.len(), 2);
    assert!(spectra[0].mz.is_empty() && spectra[0].intensity.is_empty());
    assert_eq!(spectra[1].mz.len(), 2);
    Ok(())
}

#[test]
fn an_mzmlb_charge_of_zero_is_unknown_and_an_ms3_keeps_its_link() -> io::Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("charges.mzMLb");
    let mut zero = written_spectrum("scan=1", 2, 1.0, 300.0);
    zero.description.precursor[0].ions[0].charge = Some(0);
    // An SPS-MS3 scan that names its MS2 scan, with no selected ion and no
    // isolation target.
    let mut ms3 = written_spectrum("scan=2", 3, 2.0, 400.0);
    ms3.description.precursor = vec![MzDataPrecursor {
        precursor_id: Some("scan=1".into()),
        ..MzDataPrecursor::default()
    }];
    let mut writer: MzMLbWriter = MzMLbWriterBuilder::new(&path).create()?;
    writer.write(&zero)?;
    writer.write(&ms3)?;
    writer.close().map_err(io::Error::from)?;
    let spectra = MzMLbReader::with_file_id(0).parse(&path)?;
    assert_eq!(spectra[0].precursors[0].charge, None);
    assert_eq!(
        spectra[1].precursors.len(),
        1,
        "{:?}",
        spectra[1].precursors
    );
    assert_eq!(
        spectra[1].precursors[0].spectrum_ref.as_deref(),
        Some("scan=1")
    );
    Ok(())
}

#[test]
fn spectra_of_light_are_left_out() -> io::Result<()> {
    use mzdata::params::ControlledVocabulary;
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("uv.mzMLb");
    let light = |id: &str, ms_level: u8, name: &str, accession: u32| {
        let mut spectrum = written_spectrum(id, ms_level, 1.0, 210.0);
        spectrum
            .description
            .params
            .push(ControlledVocabulary::MS.param(accession, name));
        // Its wavelengths are no m/z array; mzdata's writer cannot name one.
        spectrum.arrays.byte_buffer_map.remove(&ArrayType::MZArray);
        spectrum
    };
    let mut writer: MzMLbWriter = MzMLbWriterBuilder::new(&path).create()?;
    for spectrum in [
        light("uv=1", 0, "electromagnetic radiation spectrum", 1000804),
        written_spectrum("scan=1", 1, 1.0, 400.0),
        light("uv=2", 0, "emission spectrum", 1000805),
        written_spectrum("scan=2", 2, 1.5, 150.0),
        light("uv=3", 1, "absorption spectrum", 1000806),
    ] {
        writer.write(&spectrum)?;
    }
    writer.close().map_err(io::Error::from)?;
    for decode_ms1 in [true, false] {
        let mut reader = MzMLbReader::with_file_id(0);
        let spectra = reader.set_decode_ms1(decode_ms1).parse(&path)?;
        let read: Vec<_> = spectra.iter().map(|s| (&s.id[..], s.ms_level)).collect();
        assert_eq!(read, [("scan=1", 1), ("scan=2", 2)]);
    }
    Ok(())
}

#[test]
fn a_mass_spectrum_without_its_mz_array_still_fails() -> io::Result<()> {
    let directory = tempfile::tempdir()?;
    let path = directory.path().join("damaged.mzMLb");
    let mut damaged = written_spectrum("scan=1", 2, 1.0, 400.0);
    damaged.arrays.byte_buffer_map.remove(&ArrayType::MZArray);
    let mut writer: MzMLbWriter = MzMLbWriterBuilder::new(&path).create()?;
    writer.write(&damaged)?;
    writer.close().map_err(io::Error::from)?;
    for decode_ms1 in [true, false] {
        let error = MzMLbReader::with_file_id(0)
            .set_decode_ms1(decode_ms1)
            .parse(&path)
            .unwrap_err();
        assert_eq!(
            error.to_string(),
            "spectrum scan=1: its m/z and intensity arrays differ in length"
        );
    }
    Ok(())
}
