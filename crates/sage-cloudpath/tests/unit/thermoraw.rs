use super::*;
use rawbridge::{Precursor as RbPrecursor, Spectrum};

const SCAN: &str = "controllerType=0 controllerNumber=1 scan=";

/// A rawbridge Thermo spectrum as the reader returns it, at MS level
/// `ms_level` with no precursor, filter or peaks.
fn record(scan_number: u32, ms_level: u8) -> Spectrum {
    let mut spectrum = Spectrum::default();
    spectrum.index = scan_number as usize - 1;
    spectrum.native_id = format!("{SCAN}{scan_number}");
    spectrum.ms_level = ms_level;
    spectrum
}

/// A precursor as rawbridge's Thermo reader states it: `selected_mz` is the
/// reader's selected m/z, else the isolation target, and the isolation width
/// is split evenly between the two offsets.
fn thermo_precursor(
    selected: Option<f64>,
    target: Option<f64>,
    width: Option<f64>,
    charge: Option<i32>,
    master: Option<u32>,
) -> RbPrecursor {
    let mut precursor = RbPrecursor::default();
    precursor.selected_mz = selected.or(target);
    precursor.isolation_target_mz = target;
    precursor.isolation_lower_offset = width.map(|w| w / 2.0);
    precursor.isolation_upper_offset = width.map(|w| w / 2.0);
    precursor.charge = charge.filter(|&c| c != 0);
    precursor.spectrum_ref = master.map(|n| format!("{SCAN}{n}"));
    precursor
}

fn converted(reader: &ThermoRawReader, spectrum: &Spectrum) -> RawSpectrum {
    reader.convert(spectrum.clone())
}

#[test]
fn converts_raw_record() {
    let mut spectrum = record(42, 2);
    spectrum.rt = 12.5 * 60.0;
    spectrum.tic = Some(1234.0);
    spectrum.injection_time_ms = Some(8.25);
    // The reader keeps the nominal instrument mode even when it returns the
    // centroid list.
    spectrum.centroided = false;
    spectrum.mz = vec![100.1, 200.2];
    spectrum.intensity = vec![10.0, 20.0];
    spectrum.precursors = vec![thermo_precursor(
        Some(500.25),
        Some(500.2),
        Some(1.6),
        Some(2),
        Some(40),
    )];

    let spectrum = ThermoRawReader::with_file_id(7).convert(spectrum);
    assert_eq!(spectrum.file_id, 7);
    assert_eq!(spectrum.id, "controllerType=0 controllerNumber=1 scan=42");
    assert_eq!(spectrum.ms_level, 2);
    assert_eq!(spectrum.representation, Representation::Centroid);
    assert_eq!(spectrum.scan_start_time, 12.5);
    assert_eq!(spectrum.total_ion_current, 1234.0);
    assert_eq!(spectrum.ion_injection_time, 8.25);
    assert!(!spectrum.metadata_only);
    assert_eq!(spectrum.precursors[0].mz, 500.25);
    assert_eq!(spectrum.precursors[0].charge, Some(2));
    assert_eq!(spectrum.precursors[0].isolation_target, Some(500.2));
    assert_eq!(
        spectrum.precursors[0].spectrum_ref.as_deref(),
        Some("controllerType=0 controllerNumber=1 scan=40")
    );
    // 1.6 wide around the target 500.2, relative to the selected 500.25.
    let Some(Tolerance::Da(lo, hi)) = spectrum.precursors[0].isolation_window else {
        panic!("{:?}", spectrum.precursors[0].isolation_window)
    };
    assert!(
        (lo + 0.85).abs() < 1e-3 && (hi - 0.75).abs() < 1e-3,
        "{lo} {hi}"
    );
    assert_eq!(spectrum.mz, vec![100.1, 200.2]);
    assert_eq!(spectrum.intensity, vec![10.0, 20.0]);
}

/// The half-width rawbridge reports is turned back into the window
/// sage-plus-raw's width gave, to the bit.
#[test]
fn the_isolation_window_is_the_one_the_width_gave() {
    for width in [1.6f64, 0.7, 2.0, 1.2000000476837158, 3.3] {
        let mut spectrum = record(1, 2);
        spectrum.precursors = vec![thermo_precursor(
            Some(600.0),
            Some(600.0),
            Some(width),
            None,
            None,
        )];
        let window =
            converted(&ThermoRawReader::with_file_id(0), &spectrum).precursors[0].isolation_window;
        let half = width as f32 / 2.0;
        assert_eq!(window, Some(Tolerance::Da(-half, half)), "{width}");
    }
}

#[test]
fn implausible_precursor_mz_is_not_searched() {
    let record = |selected_mz: f64, target_mz: Option<f64>| {
        let mut spectrum = record(217, 2);
        spectrum.mz = vec![200.0];
        spectrum.intensity = vec![1.0];
        spectrum.precursors = vec![thermo_precursor(
            Some(selected_mz),
            target_mz,
            None,
            None,
            None,
        )];
        spectrum
    };
    let reader = ThermoRawReader::with_file_id(0);
    // A denormal precursor m/z is not searched.
    let implausible = record(2.1e-314, None);
    assert!(converted(&reader, &implausible).precursors.is_empty());
    // A plausible isolation target is used when the selected m/z is not.
    let target_only = record(0.0, Some(810.16));
    let spectrum = converted(&reader, &target_only);
    assert_eq!(spectrum.precursors[0].mz, 810.16);
    // An implausible target is not kept as the target either.
    let spectrum = converted(&reader, &record(810.16, Some(1e-300)));
    assert_eq!(spectrum.precursors[0].isolation_target, None);
}

/// A scan whose peaks were not decoded keeps its metadata, says so, and
/// carries no precursor.
#[test]
fn an_undecoded_scan_keeps_its_metadata_only() {
    let mut ms1 = record(3, 1);
    ms1.metadata_only = true;
    ms1.rt = 90.0;
    ms1.filter_string = Some("FTMS + p NSI Full ms [350.00-1650.00]".into());
    ms1.precursors = vec![thermo_precursor(Some(500.0), None, None, None, None)];
    let spectrum = converted(&ThermoRawReader::with_file_id(0), &ms1);
    assert!(spectrum.metadata_only);
    assert!(spectrum.precursors.is_empty());
    assert!(spectrum.mz.is_empty());
    assert_eq!(spectrum.scan_start_time, 1.5);
    assert_eq!(spectrum.scan_window, Some((350.0, 1650.0)));
}

/// The same MS2 spectra reach the search whether or not MS1 is read.
#[test]
fn skipping_ms1_keeps_every_ms2_scan() {
    let path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/thermo/Angiotensin_325-CID.raw");
    let reader = ThermoRawReader::with_file_id(0);
    let with_ms1 = reader.parse(&path, true).unwrap();
    let without_ms1 = reader.parse(&path, false).unwrap();

    assert_eq!(with_ms1.len(), 10);
    assert!(with_ms1.iter().all(|spectrum| spectrum.ms_level == 2));
    assert_eq!(without_ms1.len(), with_ms1.len());
    for (kept, reference) in without_ms1.iter().zip(&with_ms1) {
        assert_eq!(kept.id, reference.id);
        assert_eq!(kept.ms_level, reference.ms_level);
        assert_eq!(kept.mz, reference.mz);
        assert_eq!(kept.intensity, reference.intensity);
        assert_eq!(kept.precursors.len(), reference.precursors.len());
    }
}

#[test]
fn parses_real_raw_file() {
    let path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/thermo/Angiotensin_325-CID.raw");
    let url = crate::Url::from_file_path(path).unwrap();
    let spectra = crate::util::read_spectra(
        &url,
        3,
        None,
        crate::tdf::BrukerProcessingConfig::default(),
        false,
    )
    .unwrap();

    assert_eq!(spectra.len(), 10);
    assert!(spectra.iter().all(|spectrum| {
        spectrum.file_id == 3
            && spectrum.ms_level == 2
            && spectrum.representation == Representation::Centroid
            && !spectrum.mz.is_empty()
            && spectrum.mz.len() == spectrum.intensity.len()
    }));

    let first = &spectra[0];
    assert_eq!(first.id, "controllerType=0 controllerNumber=1 scan=1");
    assert!((first.total_ion_current - 37_687_076.0).abs() < 100.0);
    assert!((first.ion_injection_time - 7.422).abs() < 0.001);
    assert_eq!(first.precursors.len(), 1);
    assert_eq!(first.precursors[0].mz, 325.0);
    assert_eq!(first.precursors[0].charge, Some(1));
}

#[test]
fn undecodable_scans_are_skipped() {
    // The read loop keeps going past a scan it cannot decode, counting the
    // failures and keeping the first error for the warning it logs.
    let mut skipped = None;
    note_skipped(&mut skipped, "scan 2");
    note_skipped(&mut skipped, "scan 4");
    let (failed, error) = skipped.unwrap();
    assert_eq!(failed, 2);
    assert_eq!(error, "scan 2");
}

#[test]
fn plausible_precursor_bounds() {
    assert!(plausible_precursor_mz(806.96));
    assert!(!plausible_precursor_mz(7.7e-304));
    assert!(!plausible_precursor_mz(f64::NAN));
}

#[test]
fn ms3_without_precursor_mz_keeps_its_parent_scan() {
    let mut ms3 = record(9, 3);
    ms3.precursors = vec![thermo_precursor(None, None, None, None, Some(8))];
    let spectrum = converted(&ThermoRawReader::with_file_id(0), &ms3);
    assert_eq!(
        spectrum.precursors[0].spectrum_ref.as_deref(),
        Some("controllerType=0 controllerNumber=1 scan=8")
    );
    assert_eq!(spectrum.precursors[0].mz, 0.0);

    let mut ms2 = record(8, 2);
    ms2.precursors = vec![thermo_precursor(None, None, None, None, Some(7))];
    assert!(converted(&ThermoRawReader::with_file_id(0), &ms2)
        .precursors
        .is_empty());
}

/// Checks MS level counts on local files that are too large for the
/// repository. `SAGE_THERMO_LEVEL_CHECK` holds `path=ms1,ms2,ms3` entries
/// separated by `;`, with counts taken from a vendor mzML conversion.
#[test]
#[ignore]
fn raw_ms_levels_match_vendor_conversion() {
    let spec = std::env::var("SAGE_THERMO_LEVEL_CHECK").expect("SAGE_THERMO_LEVEL_CHECK");
    for entry in spec.split(';').filter(|entry| !entry.is_empty()) {
        let (path, counts) = entry.split_once('=').unwrap();
        let expected = counts
            .split(',')
            .map(|count| count.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        let spectra = ThermoRawReader::with_file_id(0).parse(path, true).unwrap();
        let observed = (1..=expected.len())
            .map(|level| {
                spectra
                    .iter()
                    .filter(|spectrum| spectrum.ms_level as usize == level)
                    .count()
            })
            .collect::<Vec<_>>();
        assert_eq!(observed, expected, "{path}");
        let missing = spectra
            .iter()
            .filter(|spectrum| spectrum.ms_level == 2 && spectrum.precursors.is_empty())
            .count();
        let unlinked = spectra
            .iter()
            .filter(|spectrum| {
                spectrum.ms_level > 2
                    && spectrum
                        .precursors
                        .first()
                        .and_then(|precursor| precursor.spectrum_ref.as_ref())
                        .is_none()
            })
            .count();
        let mut groups = std::collections::BTreeMap::new();
        for spectrum in spectra.iter().filter(|spectrum| spectrum.ms_level == 2) {
            *groups.entry(spectrum.acquisition.label()).or_insert(0usize) += 1;
        }
        println!(
            "{path}: levels {observed:?}, {missing} MS2 scans without a precursor, \
             {unlinked} MSn scans above MS2 without a parent scan, MS2 groups {groups:?}"
        );
    }
}

#[test]
fn records_without_a_filter_have_an_unknown_acquisition_group() {
    use sage_core::spectrum::{AcquisitionGroup, MassAnalyzer};
    // A scan without a filter has an unknown group rather than a guess,
    // and unknown is not low accuracy.
    let unfiltered = record(5, 2);
    let spectrum = converted(&ThermoRawReader::with_file_id(0), &unfiltered);
    assert_eq!(spectrum.acquisition, AcquisitionGroup::default());
    assert_eq!(spectrum.acquisition.analyzer, MassAnalyzer::Unknown);
    assert!(!spectrum.acquisition.analyzer.is_low_accuracy());
}

#[test]
fn the_filter_names_a_narrow_ms1_scan_and_its_window() {
    use sage_core::spectrum::Ms1Scan;
    let reader = ThermoRawReader::with_file_id(0);
    let mut sim = record(1, 1);
    sim.filter_string = Some("FTMS + p NSI SIM ms [500.00-510.00]".into());
    let spectrum = converted(&reader, &sim);
    assert_eq!(spectrum.ms1_scan, Ms1Scan::SelectedIonMonitoring);
    assert_eq!(spectrum.scan_window, Some((500.0, 510.0)));
    let mut full = record(2, 1);
    full.filter_string = Some("FTMS + p NSI Full ms [350.00-1650.00]".into());
    let spectrum = converted(&reader, &full);
    assert_eq!(spectrum.ms1_scan, Ms1Scan::Full);
    assert_eq!(spectrum.scan_window, Some((350.0, 1650.0)));
    // No filter: nothing is said, nothing is left out.
    let spectrum = converted(&reader, &record(3, 1));
    assert_eq!(
        (spectrum.ms1_scan, spectrum.scan_window),
        (Ms1Scan::Full, None)
    );
}

#[test]
fn the_isolation_target_is_kept_beside_the_selected_mz() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/thermo/IsolationMzOffset-ReportedMassOffset.raw");
    let url = crate::Url::from_file_path(path).unwrap();
    let spectra = crate::util::read_spectra(
        &url,
        0,
        None,
        crate::tdf::BrukerProcessingConfig::default(),
        true,
    )
    .unwrap();
    let precursors = spectra
        .iter()
        .filter(|spectrum| spectrum.ms_level == 2)
        .flat_map(|spectrum| spectrum.precursors.first())
        .collect::<Vec<_>>();
    assert!(!precursors.is_empty());
    assert!(precursors.iter().all(|p| p.isolation_target.is_some()));
    // In this file the selected (monoisotopic) m/z sits away from the
    // isolation target for some scans.
    let offset = precursors
        .iter()
        .filter(|p| (p.mz - p.isolation_target.unwrap()).abs() > 0.1)
        .count();
    assert!(
        offset > 0,
        "{:?}",
        precursors
            .iter()
            .map(|p| (p.mz, p.isolation_target))
            .collect::<Vec<_>>()
    );
    // Every window, relative to the selected m/z, is centred on the target.
    for p in &precursors {
        let Some(Tolerance::Da(lo, hi)) = p.isolation_window else {
            panic!("{:?}", p.isolation_window)
        };
        let centre = p.mz + (lo + hi) / 2.0;
        assert!((centre - p.isolation_target.unwrap()).abs() < 1e-3, "{p:?}");
    }
}

#[test]
fn a_thermo_charge_of_zero_is_an_unknown_charge() {
    let mut spectrum = record(42, 2);
    // rawbridge already reports a charge of 0 as unknown; a 0 that reached
    // the conversion would be unknown too.
    let mut precursor = thermo_precursor(Some(500.25), Some(500.2), Some(1.6), None, Some(40));
    precursor.charge = Some(0);
    spectrum.precursors = vec![precursor];
    let spectrum = ThermoRawReader::with_file_id(7).convert(spectrum);
    assert_eq!(spectrum.precursors[0].charge, None);
}

/// A Thermo file reports how rawbridge read it, and an MS2-only read keeps
/// the MS1 scans as metadata only.
#[test]
fn a_thermo_read_carries_its_read_report() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/thermo/IsolationMzOffset-ReportedMassOffset.raw");
    let read = ThermoRawReader::with_file_id(0)
        .parse_counted(&path, false)
        .unwrap();
    // The fixtures in the repository hold MS2 scans only, so no scan is
    // left undecoded here.
    let ms1 = read.spectra.iter().filter(|s| s.ms_level == 1).count();
    assert!(read
        .spectra
        .iter()
        .all(|s| s.metadata_only == (s.ms_level == 1)));
    assert_eq!(read.report.format, Some(rawbridge::Format::Thermo));
    assert_eq!(read.report.spectra, read.spectra.len());
    assert_eq!(read.report.metadata_only, ms1);
    assert_eq!(
        read.report.read + read.report.metadata_only,
        read.spectra.len()
    );
    assert_eq!(read.unreadable, crate::UnreadableSpectra::default());
}

/// A scan stored as a profile only is read without peaks and counted, unless
/// peak picking is on; then it has peaks, none of zero intensity.
#[test]
fn a_scan_without_stored_centroids_is_counted_or_centroided() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/thermo/IT-HCD-SPS.raw");
    let url = crate::Url::from_file_path(path).unwrap();
    let read = |peak_picking| {
        let (spectra, outcome) = crate::util::read_spectra_counted(
            &url,
            0,
            None,
            crate::tdf::BrukerProcessingConfig::default(),
            crate::vendor::VendorConfig { peak_picking },
            true,
        )
        .unwrap();
        assert_eq!(spectra.len(), 1);
        assert_eq!(spectra[0].representation, Representation::Centroid);
        (spectra, outcome.report.unwrap())
    };
    let (spectra, report) = read(false);
    assert!(spectra[0].mz.is_empty());
    assert_eq!(report.empty_profile_only, 1);
    assert!(report.notes.iter().any(|n| n.contains("profile only")));

    let (spectra, report) = read(true);
    assert!(!spectra[0].mz.is_empty());
    assert_eq!(spectra[0].mz.len(), spectra[0].intensity.len());
    assert!(spectra[0].intensity.iter().all(|&i| i > 0.0));
    assert_eq!(report.empty_profile_only, 0);
    assert!(!report.notes.iter().any(|n| n.contains("profile only")));
}

/// The run log names a file with scans centroided from their profile, not one
/// whose profile scans are returned with the centroids they store.
#[test]
fn only_scans_without_stored_centroids_are_told_as_centroided() {
    let mut settings = rawbridge::Settings::default();
    settings.peak_picking.enabled = true;
    for (name, picked) in [("IT-HCD-SPS.raw", 1), ("Angiotensin_325-CID.raw", 0)] {
        let path = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/thermo")
            .join(name);
        let run = rawbridge::open_with(path, &settings).unwrap();
        let count = run.spectra().filter(|s| was_picked(s.as_ref().unwrap()));
        assert_eq!(count.count(), picked, "{name}");
    }
}

/// Peak picking leaves scans with stored centroids as they are.
#[test]
fn peak_picking_keeps_stored_centroids() {
    let path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/thermo/Angiotensin_325-CID.raw");
    let off = ThermoRawReader::with_file_id(0)
        .set_peak_picking(false)
        .parse(&path, true)
        .unwrap();
    // On by default.
    let on = ThermoRawReader::with_file_id(0).parse(&path, true).unwrap();
    assert_eq!(on.len(), off.len());
    for (on, off) in on.iter().zip(&off) {
        assert_eq!((&on.mz, &on.intensity), (&off.mz, &off.intensity));
    }
}

/// A file that is not a Thermo `.raw` is refused, not misread.
#[test]
fn a_file_that_is_not_thermo_is_refused() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/thermo");
    assert!(ThermoRawReader::with_file_id(0).parse(&path, true).is_err());
}

/// Thermo all-ion fragmentation (AIF): the window without a selected m/z.
#[test]
fn a_missing_selected_mz_marks_the_precursor_and_keeps_the_window() {
    let reader = ThermoRawReader::with_file_id(0);
    let converted = |set: fn(&mut RbPrecursor)| {
        let mut spectrum = record(3, 2);
        let mut precursor = thermo_precursor(None, Some(700.0), Some(800.0), None, Some(1));
        set(&mut precursor);
        spectrum.precursors = vec![precursor];
        reader.convert(spectrum).precursors[0].clone()
    };
    let all_ion = converted(|p| p.selected_mz = None);
    assert!(all_ion.no_selected_ion);
    assert_eq!(all_ion.mz, 700.0);
    assert_eq!(all_ion.isolation_window, Some(Tolerance::Da(-400.0, 400.0)));
    assert!(!converted(|_| ()).no_selected_ion);
    // A selected m/z out of range is a bad value, not all-ion fragmentation: the target is searched.
    let implausible = converted(|p| p.selected_mz = Some(0.0));
    assert_eq!(
        (implausible.mz, implausible.no_selected_ion),
        (700.0, false)
    );
}
