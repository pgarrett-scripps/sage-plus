use super::*;
use rawbridge::{Dissociation, IonMobility, IonMobilityArray, IonMobilityUnit, Spectrum};

fn ms2(precursor: rawbridge::Precursor) -> Spectrum {
    Spectrum {
        native_id: "function=2 process=0 scan=7".into(),
        ms_level: 2,
        rt: 120.0,
        centroided: true,
        mz: vec![110.5, 220.25],
        intensity: vec![3.0, 4.0],
        tic: Some(7.0),
        injection_time_ms: Some(50.0),
        precursors: vec![precursor],
        ..Default::default()
    }
}

#[test]
fn converts_a_vendor_spectrum_as_an_mzml_reader_would() {
    let spectrum = convert(
        ms2(rawbridge::Precursor {
            selected_mz: Some(500.25),
            isolation_target_mz: Some(500.5),
            isolation_lower_offset: Some(1.0),
            isolation_upper_offset: Some(1.5),
            charge: Some(2),
            intensity: Some(1e5),
            activation: vec![Dissociation::Cid],
            ..Default::default()
        }),
        4,
    );
    assert_eq!(spectrum.file_id, 4);
    assert_eq!(spectrum.id, "function=2 process=0 scan=7");
    assert_eq!(spectrum.ms_level, 2);
    assert_eq!(spectrum.scan_start_time, 2.0);
    assert_eq!(spectrum.total_ion_current, 7.0);
    assert_eq!(spectrum.ion_injection_time, 50.0);
    assert_eq!(spectrum.representation, Representation::Centroid);
    assert_eq!(spectrum.mz, vec![110.5, 220.25]);
    assert_eq!(spectrum.intensity, vec![3.0, 4.0]);
    assert_eq!(spectrum.acquisition.activation, Activation::Cid);
    let p = &spectrum.precursors[0];
    assert_eq!(p.mz, 500.25);
    assert_eq!(p.charge, Some(2));
    assert_eq!(p.intensity, Some(1e5));
    assert_eq!(p.isolation_target, Some(500.5));
    // The offsets are relative to the target, the window to the selected m/z.
    assert_eq!(
        p.isolation_window,
        Some(Tolerance::Da(0.25 - 1.0, 0.25 + 1.5))
    );
}

#[test]
fn a_precursor_without_mz_is_dropped_unless_it_links_an_ms3_scan() {
    let none = rawbridge::Precursor {
        spectrum_ref: Some("scan=6".into()),
        ..Default::default()
    };
    assert!(convert(ms2(none.clone()), 0).precursors.is_empty());
    let mut ms3 = ms2(none);
    ms3.ms_level = 3;
    let spectrum = convert(ms3, 0);
    assert_eq!(spectrum.precursors[0].mz, 0.0);
    assert_eq!(
        spectrum.precursors[0].spectrum_ref.as_deref(),
        Some("scan=6")
    );
    // The isolation target stands in for a missing selected m/z.
    let target = convert(
        ms2(rawbridge::Precursor {
            isolation_target_mz: Some(640.0),
            ..Default::default()
        }),
        0,
    );
    assert_eq!(target.precursors[0].mz, 640.0);
    assert_eq!(target.precursors[0].charge, None);
}

#[test]
fn profile_spectra_stay_profile() {
    let mut spectrum = ms2(rawbridge::Precursor {
        selected_mz: Some(500.0),
        ..Default::default()
    });
    spectrum.centroided = false;
    assert_eq!(convert(spectrum, 0).representation, Representation::Profile);
}

#[test]
fn only_inverse_reduced_mobility_is_kept() {
    let mut ms1 = Spectrum {
        ms_level: 1,
        mz: vec![400.0, 500.0],
        intensity: vec![1.0, 2.0],
        ion_mobility: Some(IonMobilityArray {
            values: vec![0.8, 0.9],
            unit: IonMobilityUnit::InverseK0VsPerCm2,
        }),
        ..Default::default()
    };
    assert_eq!(convert(ms1.clone(), 0).mobility, Some(vec![0.8, 0.9]));
    // An MSn array is not read: Sage takes per-peak mobility from MS1 only.
    let mut msn = ms1.clone();
    msn.ms_level = 2;
    assert_eq!(convert(msn, 0).mobility, None);
    // Nor an array that does not match the peaks.
    let mut short = ms1.clone();
    short.mz.push(600.0);
    short.intensity.push(3.0);
    assert_eq!(convert(short, 0).mobility, None);
    ms1.ion_mobility = Some(IonMobilityArray {
        values: vec![3.0, 4.0],
        unit: IonMobilityUnit::DriftTimeMs,
    });
    assert_eq!(convert(ms1, 0).mobility, None);

    let mut drift = ms2(rawbridge::Precursor {
        selected_mz: Some(500.0),
        ..Default::default()
    });
    drift.scan_ion_mobility = Some(IonMobility {
        value: 4.2,
        unit: IonMobilityUnit::DriftTimeMs,
    });
    assert_eq!(convert(drift, 0).precursors[0].inverse_ion_mobility, None);
}

#[test]
fn activation_from_the_dissociation_methods() {
    use Dissociation as D;
    assert_eq!(activation(&[]), Activation::Unknown);
    assert_eq!(activation(&[D::Hcd]), Activation::Hcd);
    assert_eq!(activation(&[D::Cid]), Activation::Cid);
    assert_eq!(activation(&[D::Etd]), Activation::Etd);
    assert_eq!(activation(&[D::Etd, D::SupplementalHcd]), Activation::Ethcd);
    assert_eq!(activation(&[D::Etd, D::SupplementalCid]), Activation::Etcid);
    assert_eq!(activation(&[D::Uvpd]), Activation::Other);
}

/// A pwiz vendor-reader fixture under `~/.cache/msconvert-rs`, where the
/// rawbridge tests read them (the pwiz checkout, else the extracted fixture
/// cache); `None`, and the fixture is skipped, where it is absent, as in CI.
fn fixture(vendor: &str, name: &str) -> Option<std::path::PathBuf> {
    let home = std::path::PathBuf::from(std::env::var_os("HOME")?);
    let found = [
        format!(".cache/msconvert-rs/pwiz/pwiz/data/vendor_readers/{vendor}/Reader_{vendor}_Test.data/{name}"),
        format!(".cache/msconvert-rs/fixtures/Reader_{vendor}_Test.data/{name}"),
    ]
    .into_iter()
    .map(|relative| home.join(relative))
    .find(|path| path.exists());
    if found.is_none() {
        eprintln!("skipped: fixture {vendor}/{name} is not under ~/.cache/msconvert-rs");
    }
    found
}

/// Each vendor format rawbridge adds is recognised by content and read: the
/// spectra count is msconvert's for the file.
#[test]
fn vendor_fixtures_are_detected_and_read() {
    for (vendor, name, spectra) in [
        ("Waters", "Minimal_DDA.raw", Some(9)),
        ("Waters", "HDDDA_Short_noLM.raw", Some(400)),
        ("Agilent", "RS080806_APCI_PIscan_CE35.d", Some(170)),
        (
            "Agilent",
            "TOFsulfasMS4GHzDualMode+DADSpectra+UVSignal272-NoProfile.d",
            Some(732),
        ),
        ("Bruker", "CsI_Pos_0_G1_000003.d", Some(1)),
        ("Shimadzu", "10nmol_Negative_MS_ID_ON_055.lcd", Some(150)),
        // SCIEX's test WIFF holds MRM transitions only: msconvert reads them
        // as chromatograms, so the run has no spectra, and the report says why.
        ("ABI", "Enolase_repeats_AQv1.4.2.wiff", Some(0)),
    ] {
        let Some(path) = fixture(vendor, name) else {
            continue;
        };
        let url = crate::Url::from_file_path(&path).unwrap();
        assert_eq!(
            crate::FileFormat::detect(&url),
            crate::FileFormat::Vendor,
            "{name}"
        );
        let read = read(&path, 2, true).unwrap();
        eprintln!(
            "{name}: {} spectra, levels {:?}, failed {}, excluded {:?}",
            read.spectra.len(),
            read.report.by_ms_level,
            read.report.failed,
            read.report.excluded
        );
        match spectra {
            Some(expected) => assert_eq!(read.spectra.len(), expected, "{name}"),
            None => assert!(!read.spectra.is_empty(), "{name}"),
        }
        if read.spectra.is_empty() {
            assert!(!read.report.excluded.is_empty(), "{name}");
        }
        assert!(read.spectra.iter().all(|s| s.file_id == 2), "{name}");
        assert_eq!(
            read.report.spectra,
            read.spectra.len() + read.report.failed,
            "{name}"
        );
        assert_eq!(
            read.unreadable.ms1 + read.unreadable.ms2,
            read.report.failed
        );
    }
}

#[test]
fn profile_msn_counts_profile_spectra_above_ms1() {
    let spectrum = |ms_level, representation| RawSpectrum {
        ms_level,
        representation,
        ..Default::default()
    };
    assert_eq!(
        profile_msn(&[
            spectrum(1, Representation::Profile),
            spectrum(2, Representation::Profile),
            spectrum(3, Representation::Profile),
            spectrum(2, Representation::Centroid),
        ]),
        2
    );
}

/// A vendor file whose MS2 spectra are profile data is refused with the fix,
/// before the search would stop on its first profile spectrum.
#[test]
fn a_profile_vendor_file_is_refused_with_the_fix() {
    let Some(path) = fixture("Waters", "Minimal_DDA.raw") else {
        return;
    };
    let url = crate::Url::from_file_path(&path).unwrap();
    let error = crate::util::read_spectra(
        &url,
        0,
        None,
        crate::tdf::BrukerProcessingConfig::default(),
        false,
    )
    .unwrap_err();
    assert!(
        matches!(&error, crate::Error::Unsupported(m) if m.contains("profile data") && m.contains("peakPicking")),
        "{error}"
    );
}

fn decode_error(index: usize) -> rawbridge::Error {
    rawbridge::Error::Spectrum {
        path: "run.raw".into(),
        index,
        message: format!("bad block at {index}"),
    }
}

/// A file whose every spectrum failed is an error naming the count and the
/// first failure; one spectrum read is enough to go on.
#[test]
fn a_read_where_every_spectrum_failed_names_the_first_failure() {
    let mut tally = Tally::default();
    tally.failed(Some(2), decode_error(3));
    tally.failed(None, decode_error(7));
    let message = all_failed(0, &tally.skipped).unwrap();
    assert!(message.contains("all 2 spectra failed"), "{message}");
    assert!(message.contains("bad block at 3"), "{message}");
    assert_eq!(all_failed(1, &tally.skipped), None);
    assert_eq!(all_failed(0, &None), None);
}

/// Each spectrum is counted once, whatever rawbridge was asked for it.
#[test]
fn the_tally_counts_each_spectrum_once() {
    let mut tally = Tally::default();
    let mut ms1 = Spectrum {
        ms_level: 1,
        metadata_only: true,
        ..Default::default()
    };
    tally.ok(&ms1);
    ms1.metadata_only = false;
    tally.ok(&ms1);
    tally.ok(&ms2(rawbridge::Precursor::default()));
    tally.failed(Some(1), decode_error(4));
    tally.failed(Some(2), decode_error(5));
    tally.failed(None, decode_error(6));
    // rawbridge's own counts, inflated by a second call, are replaced.
    let report = tally.report(rawbridge::ReadReport {
        spectra: 6,
        read: 9,
        metadata_only: 9,
        by_ms_level: [(1, 9), (2, 9)].into_iter().collect(),
        failed: 9,
        dropped_peaks: 2,
        ..Default::default()
    });
    assert_eq!(
        (report.read, report.metadata_only, report.failed),
        (2, 1, 3)
    );
    assert_eq!(report.by_ms_level, [(1, 2), (2, 1)].into_iter().collect());
    assert_eq!(report.msn_without_precursor_mz, 1);
    assert_eq!(report.failures.values().sum::<usize>(), 3);
    assert_eq!(report.failures.len(), 1, "{:?}", report.failures);
    // What only rawbridge knows is kept.
    assert_eq!((report.spectra, report.dropped_peaks), (6, 2));
    assert_eq!(
        tally.unreadable,
        crate::UnreadableSpectra { ms1: 1, ms2: 2 }
    );
}

/// On a real file, a search that reads only MS2 still counts every MS2
/// spectrum once, though its metadata is read before its peaks.
#[test]
fn an_ms2_only_read_reports_each_ms2_spectrum_once() {
    let Some(path) = fixture("Waters", "HDDDA_Short_noLM.raw") else {
        return;
    };
    for requires_ms1 in [false, true] {
        let read = read(&path, 0, requires_ms1).unwrap();
        assert_eq!(
            read.report.by_ms_level,
            [(1, 200), (2, 200)].into_iter().collect(),
            "requires_ms1 {requires_ms1}"
        );
        let undecoded = if requires_ms1 { 0 } else { 200 };
        assert_eq!(read.report.metadata_only, undecoded);
        assert_eq!(read.report.read, 400 - undecoded);
    }
}
