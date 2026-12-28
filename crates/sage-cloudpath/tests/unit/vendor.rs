use super::*;
use rawbridge::{Dissociation, IonMobility, IonMobilityArray, IonMobilityUnit, Spectrum};

fn ms2(precursor: rawbridge::Precursor) -> Spectrum {
    let mut spectrum = Spectrum::default();
    spectrum.native_id = "function=2 process=0 scan=7".into();
    spectrum.ms_level = 2;
    spectrum.rt = 120.0;
    spectrum.centroided = true;
    spectrum.mz = vec![110.5, 220.25];
    spectrum.intensity = vec![3.0, 4.0];
    spectrum.tic = Some(7.0);
    spectrum.injection_time_ms = Some(50.0);
    spectrum.precursors = vec![precursor];
    spectrum
}

/// A default rawbridge precursor (the struct is `#[non_exhaustive]`), changed by `set`.
fn precursor(set: impl FnOnce(&mut rawbridge::Precursor)) -> rawbridge::Precursor {
    let mut precursor = rawbridge::Precursor::default();
    set(&mut precursor);
    precursor
}

#[test]
fn converts_a_vendor_spectrum_as_an_mzml_reader_would() {
    let spectrum = convert(
        ms2(precursor(|p| {
            p.selected_mz = Some(500.25);
            p.isolation_target_mz = Some(500.5);
            p.isolation_lower_offset = Some(1.0);
            p.isolation_upper_offset = Some(1.5);
            p.charge = Some(2);
            p.intensity = Some(1e5);
            p.activation = vec![Dissociation::Cid];
        })),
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

/// The analyzer is the spectrum's own, mapped as the mzML reader maps the
/// same PSI-MS term, so purity QC and calibration groups see a vendor file as
/// they see its mzML conversion.
#[test]
fn the_analyzer_is_the_spectrum_mass_analyzer() {
    use rawbridge::MassAnalyzer as R;
    use sage_core::spectrum::MassAnalyzer as S;
    for (analyzer, expected) in [
        (Some(R::Tof), S::Tof),
        (Some(R::Orbitrap), S::Orbitrap),
        (Some(R::Astral), S::Astral),
        (Some(R::RadialEjectionLinearIonTrap), S::IonTrap),
        (Some(R::AxialEjectionLinearIonTrap), S::IonTrap),
        (Some(R::QuadrupoleIonTrap), S::IonTrap),
        (Some(R::Quadrupole), S::Other),
        (Some(R::Fticr), S::Other),
        (
            Some(R::Other {
                accession: "MS:1000288".into(),
                name: "cyclotron".into(),
            }),
            S::Unknown,
        ),
        (None, S::Unknown),
    ] {
        let mut spectrum = ms2(rawbridge::Precursor::default());
        spectrum.mass_analyzer = analyzer.clone();
        assert_eq!(
            convert(spectrum, 0).acquisition.analyzer,
            expected,
            "{analyzer:?}"
        );
    }
}

#[test]
fn a_precursor_without_mz_is_dropped_unless_it_links_an_ms3_scan() {
    let none = precursor(|p| p.spectrum_ref = Some("scan=6".into()));
    assert!(convert(ms2(none.clone()), 0).precursors.is_empty());
    let mut ms3 = ms2(none);
    ms3.ms_level = 3;
    let spectrum = convert(ms3, 0);
    assert_eq!(spectrum.precursors[0].mz, 0.0);
    assert_eq!(
        spectrum.precursors[0].spectrum_ref.as_deref(),
        Some("scan=6")
    );
}

/// All-ion fragmentation (Waters MSe, Agilent All Ions): rawbridge gives the window and no selected
/// m/z. Sage keeps the window and marks its middle as no selected ion.
#[test]
fn a_missing_selected_mz_marks_the_precursor_and_keeps_the_window() {
    let window = |selected| {
        convert(
            ms2(precursor(|p| {
                p.selected_mz = selected;
                p.isolation_target_mz = Some(640.0);
                p.isolation_lower_offset = Some(590.0);
                p.isolation_upper_offset = Some(590.0);
            })),
            0,
        )
        .precursors[0]
            .clone()
    };
    let all_ion = window(None);
    assert!(all_ion.no_selected_ion);
    assert_eq!(all_ion.mz, 640.0);
    assert_eq!(all_ion.isolation_window, Some(Tolerance::Da(-590.0, 590.0)));
    assert_eq!(all_ion.charge, None);
    assert!(!window(Some(640.0)).no_selected_ion);
}

#[test]
fn profile_spectra_stay_profile() {
    let mut spectrum = ms2(precursor(|p| p.selected_mz = Some(500.0)));
    spectrum.centroided = false;
    assert_eq!(convert(spectrum, 0).representation, Representation::Profile);
}

/// msconvert's local maximum picker keeps zeros between peaks; they are left
/// out with their mobility values. A profile spectrum keeps its zeros.
#[test]
fn zero_intensity_points_of_a_centroided_spectrum_are_left_out() {
    let mut ms1 = ms2(rawbridge::Precursor::default());
    ms1.ms_level = 1;
    ms1.mz = vec![100.0, 200.0, 300.0, 400.0];
    ms1.intensity = vec![0.0, 5.0, 0.0, 7.0];
    ms1.ion_mobility = Some(IonMobilityArray {
        unit: IonMobilityUnit::InverseK0VsPerCm2,
        values: vec![0.7, 0.8, 0.9, 1.0],
    });
    let picked = convert(ms1.clone(), 0);
    assert_eq!(picked.mz, [200.0, 400.0]);
    assert_eq!(picked.intensity, [5.0, 7.0]);
    assert_eq!(picked.mobility, Some(vec![0.8, 1.0]));

    // Two values for four points: not the mobility of the two peaks left.
    ms1.ion_mobility.as_mut().unwrap().values.truncate(2);
    assert_eq!(convert(ms1.clone(), 0).mobility, None);

    ms1.centroided = false;
    assert_eq!(convert(ms1, 0).intensity, [0.0, 5.0, 0.0, 7.0]);
}

#[test]
fn only_inverse_reduced_mobility_is_kept() {
    let mut ms1 = Spectrum::default();
    ms1.ms_level = 1;
    ms1.mz = vec![400.0, 500.0];
    ms1.intensity = vec![1.0, 2.0];
    ms1.ion_mobility = Some(IonMobilityArray {
        values: vec![0.8, 0.9],
        unit: IonMobilityUnit::InverseK0VsPerCm2,
    });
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

    let mut drift = ms2(precursor(|p| p.selected_mz = Some(500.0)));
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
/// spectra count is msconvert's for the file, less the ultraviolet spectra,
/// which are left out and counted.
#[test]
fn vendor_fixtures_are_detected_and_read() {
    let ultraviolet = |name: &str| if name.contains("DADSpectra") { 520 } else { 0 };
    for (vendor, name, spectra) in [
        ("Waters", "Minimal_DDA.raw", Some(9)),
        ("Waters", "HDDDA_Short_noLM.raw", Some(2)),
        ("Agilent", "RS080806_APCI_PIscan_CE35.d", Some(170)),
        (
            "Agilent",
            "TOFsulfasMS4GHzDualMode+DADSpectra+UVSignal272-NoProfile.d",
            Some(732 - 520),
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
        let read = read(&path, 2, true, VendorConfig::default()).unwrap();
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
        let excluded = read.report.excluded.get(NOT_MASS_SPECTRA);
        assert_eq!(excluded.copied().unwrap_or(0), ultraviolet(name), "{name}");
        assert_eq!(
            read.report.spectra,
            read.spectra.len() + read.report.failed + ultraviolet(name),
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

const AS_STORED: VendorConfig = VendorConfig {
    peak_picking: false,
};

/// With peak picking turned off, a vendor file whose MS2 spectra are profile
/// data is refused with the fix, before the search would stop on its first
/// profile spectrum.
#[test]
fn a_profile_vendor_file_is_refused_with_the_fix() {
    let Some(path) = fixture("Waters", "Minimal_DDA.raw") else {
        return;
    };
    let url = crate::Url::from_file_path(&path).unwrap();
    let error = crate::util::read_spectra_counted(
        &url,
        0,
        None,
        crate::tdf::BrukerProcessingConfig::default(),
        AS_STORED,
        false,
    )
    .unwrap_err();
    assert!(
        matches!(&error, crate::Error::Unsupported(m) if m.contains("profile data") && m.contains("vendor_config.peak_picking")),
        "{error}"
    );
}

/// By default the profile spectra of a vendor file are centroided as
/// msconvert's `peakPicking` filter centroids them, and the file is read.
#[test]
fn peak_picking_centroids_a_profile_vendor_file() {
    let Some(path) = fixture("Waters", "Minimal_DDA.raw") else {
        return;
    };
    let off = read(&path, 0, true, AS_STORED).unwrap();
    assert!(profile_msn(&off.spectra) > 0);
    let on = read(&path, 0, true, VendorConfig::default()).unwrap();
    // The spectra the picker's own read gives, from the first one on.
    let picked = read_with(&path, 0, true, VendorConfig { peak_picking: true }, false)
        .unwrap()
        .unwrap();
    assert_eq!(on.report, picked.report);
    for (on, picked) in on.spectra.iter().zip(&picked.spectra) {
        assert_eq!((&on.id, &on.mz), (&picked.id, &picked.mz));
        assert_eq!(on.intensity, picked.intensity);
    }
    assert_eq!(on.spectra.len(), off.spectra.len());
    assert_eq!(profile_msn(&on.spectra), 0);
    assert!(on
        .spectra
        .iter()
        .all(|s| s.representation == Representation::Centroid));
    let url = crate::Url::from_file_path(&path).unwrap();
    let spectra = crate::util::read_spectra(
        &url,
        0,
        None,
        crate::tdf::BrukerProcessingConfig::default(),
        false,
    )
    .unwrap();
    assert_eq!(spectra.len(), off.spectra.len());
}

/// A file is read again with the picker only when it holds profile spectra; one
/// of centroid spectra is read as with peak picking off, report included.
#[test]
fn a_file_of_centroid_spectra_does_not_meet_the_picker() {
    let stored = |name: &str| {
        let path = fixture("Waters", name)?;
        Some((read_with(&path, 0, true, AS_STORED, true).unwrap(), path))
    };
    if let Some((read, _)) = stored("Minimal_DDA.raw") {
        assert!(read.is_none(), "profile spectra");
    }
    if let Some((_, path)) = stored("QC_LCMS2-2_23_268-1-1.raw") {
        let on = read(&path, 0, true, VendorConfig::default()).unwrap();
        let off = read(&path, 0, true, AS_STORED).unwrap();
        assert_eq!(on.report, off.report);
        assert_eq!(on.spectra.len(), off.spectra.len());
        for (on, off) in on.spectra.iter().zip(&off.spectra) {
            assert_eq!((&on.id, &on.mz), (&off.id, &off.mz));
            assert_eq!(on.intensity, off.intensity);
        }
    }
}

#[test]
fn peak_picking_is_on_by_default_and_maps_to_msconvert_local_maximum() {
    let mut combined = rawbridge::Settings::default();
    combined.waters.combine_ion_mobility_spectra = true;
    combined.agilent.combine_ion_mobility_spectra = true;
    combined.mobilion.combine_ion_mobility_spectra = true;
    assert_eq!(AS_STORED.settings(), combined);
    let on = VendorConfig::default().settings();
    assert_eq!(
        on.peak_picking.msconvert_filter().as_deref(),
        Some("peakPicking false 1-")
    );
    let config: VendorConfig = serde_json::from_str("{}").unwrap();
    assert_eq!(config, VendorConfig::default());
    assert!(serde_json::from_str::<VendorConfig>(r#"{"peak_picking": true, "x": 1}"#).is_err());
}

/// Ion mobility scans become one spectrum per scan with every point of its
/// drift bins; a file without ion mobility is read as msconvert's default.
#[test]
fn ion_mobility_scans_are_combined_and_other_files_unchanged() {
    let open = |path: &std::path::Path, settings: &rawbridge::Settings| {
        let run = rawbridge::open_with(path, settings).unwrap();
        (0..run.len())
            .map(|i| run.get(i).unwrap())
            .collect::<Vec<_>>()
    };
    let settings = AS_STORED.settings();
    let msconvert_default = rawbridge::Settings::default();
    if let Some(path) = fixture("Waters", "HDDDA_Short_noLM.raw") {
        let bins = open(&path, &msconvert_default);
        let combined = open(&path, &settings);
        assert_eq!((bins.len(), combined.len()), (400, 2));
        assert!(combined.iter().all(|s| is_combined(&s.native_id)));
        let total = |spectra: &[Spectrum]| -> f64 {
            spectra
                .iter()
                .flat_map(|s| &s.intensity)
                .map(|&i| f64::from(i))
                .sum()
        };
        assert!(total(&combined) > 0.0);
        assert_eq!(total(&bins), total(&combined));
    }
    for (vendor, name) in [
        ("Waters", "Minimal_DDA.raw"),
        ("Agilent", "RS080806_APCI_PIscan_CE35.d"),
    ] {
        let Some(path) = fixture(vendor, name) else {
            continue;
        };
        let read = open(&path, &settings);
        assert_eq!(read, open(&path, &msconvert_default), "{name}");
        assert!(!read.iter().any(|s| is_combined(&s.native_id)), "{name}");
    }
}

#[test]
fn combined_ion_mobility_spectra_are_told_by_their_native_id() {
    assert!(is_combined("merged=17496 function=4 block=904"));
    assert!(is_combined("merged=3 frame=3"));
    assert!(!is_combined("merged=12 row=4"));
    assert!(!is_combined("function=1 process=0 scan=1"));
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
    let mut ms1 = Spectrum::default();
    ms1.ms_level = 1;
    ms1.metadata_only = true;
    tally.ok(&ms1);
    ms1.metadata_only = false;
    tally.ok(&ms1);
    tally.ok(&ms2(rawbridge::Precursor::default()));
    tally.failed(Some(1), decode_error(4));
    tally.failed(Some(2), decode_error(5));
    tally.failed(None, decode_error(6));
    // rawbridge's own counts, inflated by a second call, are replaced.
    let mut inflated = rawbridge::ReadReport::default();
    inflated.spectra = 6;
    inflated.read = 9;
    inflated.metadata_only = 9;
    inflated.by_ms_level = [(1, 9), (2, 9)].into_iter().collect();
    inflated.failed = 9;
    inflated.dropped_peaks = 2;
    let report = tally.report(inflated);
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
        let read = read(&path, 0, requires_ms1, VendorConfig::default()).unwrap();
        assert_eq!(
            read.report.by_ms_level,
            [(1, 1), (2, 1)].into_iter().collect(),
            "requires_ms1 {requires_ms1}"
        );
        let undecoded = if requires_ms1 { 0 } else { 1 };
        assert_eq!(read.report.metadata_only, undecoded);
        assert_eq!(read.report.read, 2 - undecoded);
    }
}

/// A spectrum of MS level 0 is a diode array's: left out and counted as not a
/// mass spectrum, whether or not it could be decoded.
#[test]
fn spectra_of_ms_level_0_are_left_out_and_counted_apart() {
    let mut tally = Tally::default();
    let mut ultraviolet = Spectrum::default();
    ultraviolet.ms_level = 0;
    ultraviolet.mz = vec![210.0, 211.2];
    ultraviolet.intensity = vec![1.0, 2.0];
    assert!(!tally.ok(&ultraviolet));
    ultraviolet.metadata_only = true;
    assert!(!tally.ok(&ultraviolet));
    tally.failed(Some(0), decode_error(3));
    assert!(tally.ok(&ms2(rawbridge::Precursor::default())));

    let mut from_rawbridge = rawbridge::ReadReport::default();
    from_rawbridge.spectra = 4;
    from_rawbridge.excluded.insert("SRM scans".into(), 5);
    let report = tally.report(from_rawbridge);
    assert_eq!(
        (report.read, report.metadata_only, report.failed),
        (1, 0, 0)
    );
    assert_eq!(report.by_ms_level, [(2, 1)].into_iter().collect());
    assert!(report.failures.is_empty() && tally.skipped.is_none());
    assert_eq!(tally.unreadable, crate::UnreadableSpectra::default());
    assert_eq!(
        report.excluded,
        [(NOT_MASS_SPECTRA.into(), 3), ("SRM scans".into(), 5)]
            .into_iter()
            .collect()
    );

    // Without one, the report has no entry for them.
    assert!(Tally::default()
        .report(rawbridge::ReadReport::default())
        .excluded
        .is_empty());
}

/// Counts taken spectrum by spectrum on several threads and merged in file
/// order are those of one count over the file, the first error included.
#[test]
fn merged_tallies_count_as_one() {
    let count = |tally: &mut Tally, index: usize| match index % 5 {
        0 => {
            let mut ms1 = Spectrum::default();
            ms1.ms_level = 1;
            ms1.metadata_only = true;
            tally.ok(&ms1);
        }
        1 => tally.failed(Some((index % 3) as u8), decode_error(index)),
        _ => {
            tally.ok(&ms2(rawbridge::Precursor::default()));
        }
    };
    let (mut whole, mut merged) = (Tally::default(), Tally::default());
    for index in 0..60 {
        count(&mut whole, index);
        let mut one = Tally::default();
        count(&mut one, index);
        merged.merge(one);
    }
    let report = |tally: &Tally| tally.report(rawbridge::ReadReport::default());
    assert_eq!(report(&merged), report(&whole));
    assert_eq!(merged.unreadable, whole.unreadable);
    let first = |tally: &Tally| {
        let (failed, error) = tally.skipped.as_ref().unwrap();
        (*failed, error.to_string())
    };
    assert_eq!(first(&merged), first(&whole));
    assert!(report(&whole).failed > 1 && report(&whole).msn_without_precursor_mz > 0);
}

/// A read gives the same spectra in the same order on one thread and on many.
#[test]
fn threads_do_not_change_a_read() {
    for (vendor, name) in [
        ("Waters", "Minimal_DDA.raw"),
        ("Waters", "HDDDA_Short_noLM.raw"),
        ("Agilent", "RS080806_APCI_PIscan_CE35.d"),
        ("Shimadzu", "10nmol_Negative_MS_ID_ON_055.lcd"),
    ] {
        let Some(path) = fixture(vendor, name) else {
            continue;
        };
        let on = |threads| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
                .install(|| read(&path, 0, true, VendorConfig::default()).unwrap())
        };
        let (one, many) = (on(1), on(8));
        assert!(!one.spectra.is_empty());
        assert_eq!(
            format!("{:?}", one.spectra),
            format!("{:?}", many.spectra),
            "{name}"
        );
        assert_eq!(one.report, many.report, "{name}");
    }
}
