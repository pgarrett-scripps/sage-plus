use super::*;
use crate::tims_mobility::{BrukerMobilityScale, MobilityCalibration};

fn buffer(peaks: Vec<ImsPeak>) -> PeakBuffer {
    let mut order = (0..peaks.len()).collect::<Vec<_>>();
    order.sort_unstable_by(|left, right| {
        peaks[*right]
            .intensity
            .partial_cmp(&peaks[*left].intensity)
            .unwrap()
    });
    PeakBuffer {
        peaks,
        order,
        agg_buff: Vec::new(),
    }
}

#[test]
fn scan_slice_takes_the_scan_range_and_rejects_short_frames() {
    let frame = Frame {
        id: 7,
        scan_offsets: vec![0, 2, 2, 5],
        tof_indices: vec![10, 11, 12, 13, 14],
        intensities: vec![1, 2, 3, 4, 5],
    };
    assert_eq!(
        scan_slice(&frame, 1, 3).unwrap(),
        (&[12u32, 13, 14][..], &[3u32, 4, 5][..])
    );
    assert_eq!(scan_slice(&frame, 0, 1).unwrap().0, &[10u32, 11][..]);
    assert!(scan_slice(&frame, 2, 4).is_err());
}

#[test]
fn directories_without_analysis_tdf_are_unsupported() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("run.d");
    std::fs::create_dir(&path).unwrap();
    let error = TdfReader
        .parse(&path, 0, BrukerProcessingConfig::default(), true)
        .unwrap_err();
    assert!(matches!(error, crate::Error::Unsupported(_)), "{error}");
}

#[test]
fn parses_real_bruker_directory() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/bruker/example_dia.d");
    let url = crate::Url::from_file_path(path).unwrap();
    let spectra =
        crate::util::read_spectra(&url, 3, None, BrukerProcessingConfig::default(), true).unwrap();

    assert!(!spectra.is_empty());
    assert!(spectra.iter().all(|spectrum| {
        spectrum.file_id == 3 && spectrum.mz.len() == spectrum.intensity.len()
    }));
    assert!(spectra.iter().any(|spectrum| spectrum.ms_level == 1));
    assert!(spectra.iter().any(|spectrum| spectrum.ms_level > 1));
    assert!(spectra
        .iter()
        .filter(|spectrum| spectrum.ms_level == 1)
        .all(|spectrum| spectrum
            .mobility
            .as_ref()
            .is_some_and(|values| { !values.is_empty() && values.len() == spectrum.mz.len() })));
    assert!(spectra
        .iter()
        .filter(|spectrum| spectrum.ms_level > 1)
        .all(|spectrum| !spectrum.precursors.is_empty()));
}

#[test]
fn mobility_offsets_expand_run_lengths_and_skip_empty_scans() {
    let scan_to_im = |scan: usize| 2.0 - scan as f32 * 0.25;
    let mobility = PeakBuffer::expand_mobility_iter(&[0, 2, 2, 5], &scan_to_im).collect::<Vec<_>>();

    assert_eq!(mobility, vec![2.0, 2.0, 1.5, 1.5, 1.5]);
}

#[test]
fn mobility_scale_can_be_set_alone() {
    let config: BrukerProcessingConfig =
        serde_json::from_str(r#"{"ion_mobility_scale": "linear"}"#).unwrap();
    assert_eq!(config.ion_mobility_scale, BrukerMobilityScale::Linear);
    let config: BrukerProcessingConfig = serde_json::from_str("{}").unwrap();
    assert_eq!(config.ion_mobility_scale, BrukerMobilityScale::Calibrated);
}

#[test]
fn calibrated_mobility_differs_from_linear_scale() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/bruker/example_dia.d");
    let url = crate::Url::from_file_path(&path).unwrap();
    let read = |scale| {
        let config = BrukerProcessingConfig {
            ion_mobility_scale: scale,
            ..BrukerProcessingConfig::default()
        };
        crate::util::read_spectra(&url, 0, None, config, true).unwrap()
    };
    let calibrated = read(BrukerMobilityScale::Calibrated);
    let linear = read(BrukerMobilityScale::Linear);
    assert_eq!(calibrated.len(), linear.len());

    let model = *MobilityCalibration::from_path(&path).unwrap().dominant();
    // Acquisition range limits used by the linear scale.
    let (lower, upper) = (0.6f32, 1.6f32);
    // Spectrum order is not stable between reads, so pair by level and id.
    let linear = linear
        .iter()
        .map(|spectrum| ((spectrum.ms_level, spectrum.id.clone()), spectrum))
        .collect::<std::collections::HashMap<_, _>>();
    let mut largest_shift = 0.0f32;
    for calibrated in &calibrated {
        let linear = linear[&(calibrated.ms_level, calibrated.id.clone())];
        if calibrated.ms_level == 1 {
            // MS1 centroiding merges peaks within a mobility tolerance, so the
            // peak lists can differ. Compare mean mobility instead.
            let mean = |values: &Vec<f32>| values.iter().sum::<f32>() / values.len().max(1) as f32;
            let (a, b) = (
                calibrated.mobility.as_ref().unwrap(),
                linear.mobility.as_ref().unwrap(),
            );
            largest_shift = largest_shift.max((mean(a) - mean(b)).abs());
            continue;
        }
        // MS2 spectra do not depend on the mobility scale.
        assert_eq!(calibrated.mz, linear.mz);
        assert_eq!(calibrated.intensity, linear.intensity);
        for (a, b) in calibrated.precursors.iter().zip(&linear.precursors) {
            let (a, b) = (
                a.inverse_ion_mobility.unwrap(),
                b.inverse_ion_mobility.unwrap(),
            );
            assert!((lower..=upper).contains(&b));
            // Invert timsrust's scale, linear in sqrt(1/K0) over 918 scans, to
            // recover the window-center scan. DIA centers use the dominant row.
            let slope = (lower.sqrt() - upper.sqrt()) / 918.0;
            let scan = ((b.sqrt() - upper.sqrt()) / slope).round() as f64;
            assert!((a - model.one_over_k0(scan) as f32).abs() < 1e-4);
        }
    }
    // On this run the scales differ by up to 0.087 1/K0 per scan (at scan 395).
    assert!(largest_shift > 1e-3, "largest shift {largest_shift}");
    assert!(largest_shift < 0.15, "largest shift {largest_shift}");
}

#[test]
fn centroiding_combines_nearby_mass_and_mobility_peaks() {
    let mut buffer = buffer(vec![
        ImsPeak {
            mz: 100.0,
            intensity: 10.0,
            im: 1.0,
        },
        ImsPeak {
            mz: 100.0004,
            intensity: 5.0,
            im: 1.01,
        },
        ImsPeak {
            mz: 101.0,
            intensity: 7.0,
            im: 1.2,
        },
    ]);

    let (mz, (intensity, mobility)) = buffer.fastcentroid_frame(5.0, 2.0);

    assert_eq!(mz, vec![100.0, 101.0]);
    assert_eq!(intensity, vec![15.0, 7.0]);
    assert_eq!(mobility, vec![1.0, 1.2]);
}

#[test]
fn centroiding_keeps_close_masses_separate_when_mobility_differs() {
    let mut buffer = buffer(vec![
        ImsPeak {
            mz: 100.0,
            intensity: 10.0,
            im: 1.0,
        },
        ImsPeak {
            mz: 100.0004,
            intensity: 5.0,
            im: 1.2,
        },
    ]);

    let (mz, (intensity, mobility)) = buffer.fastcentroid_frame(5.0, 2.0);

    assert_eq!(mz, vec![100.0, 100.0004]);
    assert_eq!(intensity, vec![10.0, 5.0]);
    assert_eq!(mobility, vec![1.0, 1.2]);
}

#[test]
fn clear_resets_all_reusable_storage() {
    let mut buffer = buffer(vec![ImsPeak {
        mz: 100.0,
        intensity: 10.0,
        im: 1.0,
    }]);
    buffer.agg_buff.push(buffer.peaks[0]);

    buffer.clear();

    assert!(buffer.peaks.is_empty());
    assert!(buffer.order.is_empty());
    assert!(buffer.agg_buff.is_empty());
}

#[test]
fn calibrated_mobility_reads_inputs_that_point_inside_the_directory() {
    let directory = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/bruker/example_dia.d");
    let read = |path: &Path| {
        let url = crate::Url::from_file_path(path).unwrap();
        let mut spectra =
            crate::util::read_spectra(&url, 0, None, BrukerProcessingConfig::default(), false)
                .unwrap();
        spectra.sort_by(|a, b| (a.ms_level, &a.id).cmp(&(b.ms_level, &b.id)));
        spectra
    };
    let expected = read(&directory);
    for file in ["analysis.tdf_bin", "analysis.tdf"] {
        let spectra = read(&directory.join(file));
        assert_eq!(spectra.len(), expected.len(), "{file}");
        for (actual, expected) in spectra.iter().zip(&expected) {
            assert_eq!(actual.id, expected.id, "{file}");
            let mobility = |spectrum: &RawSpectrum| {
                spectrum
                    .precursors
                    .iter()
                    .map(|precursor| precursor.inverse_ion_mobility)
                    .collect::<Vec<_>>()
            };
            assert_eq!(mobility(actual), mobility(expected), "{file}");
        }
    }
}

#[test]
fn calibrated_mobility_falls_back_to_linear_without_analysis_tdf() {
    let directory = tempfile::tempdir().unwrap();
    let path = directory.path().join("run.ms2");
    std::fs::create_dir(&path).unwrap();
    assert_eq!(
        BrukerMobilityScale::Calibrated.effective_for(&path),
        BrukerMobilityScale::Linear
    );
    let tdf = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/bruker/example_dia.d/analysis.tdf_bin");
    assert_eq!(
        BrukerMobilityScale::Calibrated.effective_for(&tdf),
        BrukerMobilityScale::Calibrated
    );
    assert_eq!(
        BrukerMobilityScale::Linear.effective_for(&tdf),
        BrukerMobilityScale::Linear
    );
}

#[test]
fn linear_scale_keeps_the_beta6_conversion() {
    // timsrust 0.6.6 changed its uncalibrated conversion; the linear scale
    // keeps the sqrt(1/K0) interpolation of timsrust 0.6.5 and Beta 6.
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/bruker/example_dia.d");
    let linear = LinearMobilityScale::from_path(&path).unwrap();
    assert_eq!(linear, LinearMobilityScale::new(0.6, 1.6, 918));
    let (lower, upper) = (0.6f64, 1.6f64);
    for scan in [0u32, 1, 395, 917, 918] {
        let expected = upper.sqrt() + (lower.sqrt() - upper.sqrt()) / 918.0 * f64::from(scan);
        assert_eq!(linear.one_over_k0(scan), expected * expected);
    }
    assert!(matches!(
        MobilityScale::new(
            &path,
            &rawbridge::bruker::tdf::TdfReader::open(&path).unwrap(),
            BrukerMobilityScale::Linear
        )
        .unwrap(),
        MobilityScale::Linear(scale) if scale == linear
    ));
}

#[test]
fn diapasef_reads_one_spectrum_per_window_split() {
    // Regression test: timsrust 0.6 (Beta 2) read diaPASEF as precursor-anchored spectra
    // and ignored `ms2.frame_splitting_params`.
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/bruker/example_dia.d");
    let url = crate::Url::from_file_path(path).unwrap();
    let read = |frame_splitting_params| {
        let config = BrukerProcessingConfig {
            ms2: BrukerSpectrumConfig {
                frame_splitting_params,
                ..BrukerSpectrumConfig::default()
            },
            ..BrukerProcessingConfig::default()
        };
        crate::util::read_spectra(&url, 0, None, config, false).unwrap()
    };

    // 470 MS2 frames, each with two 26 m/z windows centered at 413 + 25k.
    let spectra = read(BrukerFrameWindowSplittingConfig::default());
    assert_eq!(spectra.len(), 940);
    for spectrum in &spectra {
        assert_eq!(spectrum.ms_level, 2);
        let precursor = &spectrum.precursors[0];
        let step = (precursor.mz - 413.0) / 25.0;
        assert!((step - step.round()).abs() < 1e-3, "{}", precursor.mz);
        assert_eq!(precursor.isolation_window, Some(Tolerance::Da(-13.0, 13.0)));
        assert_eq!(precursor.charge, None);
        assert!(precursor.inverse_ion_mobility.is_some());
    }

    // The splitting config is honored: two mobility splits per window double the count.
    let split = read(BrukerFrameWindowSplittingConfig::Quadrupole(
        BrukerQuadWindowExpansionStrategy::Even(2),
    ));
    assert_eq!(split.len(), 2 * spectra.len());
}

#[test]
fn non_finite_mz_peaks_are_dropped_instead_of_panicking() {
    let mut buffer = PeakBuffer {
        peaks: vec![
            ImsPeak {
                mz: 101.0,
                intensity: 7.0,
                im: 1.2,
            },
            ImsPeak {
                mz: f32::NAN,
                intensity: 9.0,
                im: 1.0,
            },
            ImsPeak {
                mz: 100.0,
                intensity: 10.0,
                im: 1.0,
            },
            ImsPeak {
                mz: f32::INFINITY,
                intensity: 3.0,
                im: 1.1,
            },
        ],
        order: Vec::new(),
        agg_buff: Vec::new(),
    };

    buffer.sort_and_order();

    // The NaN and the infinity are gone, and the rest is m/z sorted.
    assert_eq!(
        buffer.peaks.iter().map(|peak| peak.mz).collect::<Vec<_>>(),
        vec![100.0, 101.0]
    );
    // `order` is by descending intensity over the surviving peaks.
    assert_eq!(buffer.order, vec![0, 1]);

    let (mz, (intensity, mobility)) = buffer.fastcentroid_frame(5.0, 2.0);
    assert_eq!(mz, vec![100.0, 101.0]);
    assert_eq!(intensity, vec![10.0, 7.0]);
    assert_eq!(mobility, vec![1.0, 1.2]);
}

#[test]
fn a_null_monoisotopic_mz_is_searched_at_the_isolation_centre() {
    // A recorded monoisotopic m/z is used as it always was.
    assert_eq!(dda_precursor_mz(Some(812.4031), 812.9), 812.4031);
    // NULL in the TDF, and the zero or non-finite values upstream also treats
    // as missing, fall back to the quadrupole isolation centre.
    for missing in [
        None,
        Some(0.0),
        Some(f64::NAN),
        Some(f64::INFINITY),
        Some(-1.0),
    ] {
        assert_eq!(dda_precursor_mz(missing, 924.0), 924.0, "{missing:?}");
    }
}

fn recalibrated(directory: &str, scale: BrukerMobilityScale) -> Vec<RawSpectrum> {
    let config = BrukerProcessingConfig {
        ion_mobility_scale: scale,
        ..BrukerProcessingConfig::default()
    };
    TdfReader.parse(directory, 0, config, true).unwrap()
}

fn fixture(name: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/bruker")
        .join(name)
}

fn spectrum<'a>(spectra: &'a [RawSpectrum], level: u8, id: &str) -> &'a RawSpectrum {
    spectra
        .iter()
        .find(|spectrum| spectrum.ms_level == level && spectrum.id == id)
        .unwrap()
}

/// m/z and, for MS1, 1/K0 of the most intense peak.
fn base_peak(spectrum: &RawSpectrum) -> (f32, Option<f32>) {
    let (index, _) = spectrum
        .intensity
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .unwrap();
    let mobility = spectrum.mobility.as_ref().map(|values| values[index]);
    (spectrum.mz[index], mobility)
}

fn ppm(a: f32, b: f64) -> f64 {
    (f64::from(a) / b - 1.0).abs() * 1e6
}

#[test]
fn a_recalibrated_run_reads_the_mz_and_mobility_of_bruker_software() {
    // Expected values: ProteoWizard 3.0.26121 on the same slice, which applies the newest
    // calibration state. Its three states have two mobility rows each (frames 1-2, 3-10).
    let path = fixture("recalibrated_dda.d");
    let spectra = recalibrated(path.to_str().unwrap(), BrukerMobilityScale::Calibrated);

    // Precursors 4 (frames 4 and 6) and 20 (frames 7 and 9). f32 resolves about 0.1 ppm.
    for (id, mz) in [("4", 330.2533993894377), ("20", 391.16909180410397)] {
        let (found, _) = base_peak(spectrum(&spectra, 2, id));
        assert!(ppm(found, mz) < 0.1, "precursor {id}: {found} against {mz}");
    }
    let mobility = spectrum(&spectra, 2, "4").precursors[0]
        .inverse_ion_mobility
        .unwrap();
    assert!(
        (f64::from(mobility) - 1.051065125727).abs() < 1e-6,
        "{mobility}"
    );
    // Precursors are recorded on the calibration of the acquisition. The expected m/z values are
    // interpolated between MS1 peaks of the two frames before, which ProteoWizard wrote with and
    // without the state. The shift runs from +17 ppm at m/z 276 to -89 ppm at m/z 1110.
    let precursor = |id| spectrum(&spectra, 2, id).precursors[0].clone();
    for (id, recorded, mz) in [
        ("3", 413.26142696758245, 413.2660909099438),
        ("4", 801.0751893022648, 801.0509299311115),
        ("12", 276.2296199540177, 276.2343599207653),
        ("19", 868.6192034837115, 868.5832746093934),
        ("38", 1109.7205649843286, 1109.6218666661255),
    ] {
        let found = precursor(id).mz;
        assert!(ppm(found, mz) < 1.0, "precursor {id}: {found} against {mz}");
        assert!(ppm(found, recorded) > 10.0);
    }
    // The isolation window keeps its width to within the recalibration.
    let Some(Tolerance::Da(lower, upper)) = precursor("4").isolation_window else {
        panic!("no isolation window");
    };
    assert_eq!(lower, -upper);
    assert!((upper * 2.0 - 5.661_29).abs() < 5e-3, "{upper}");

    for (id, mz, one_over_k0) in [
        ("1", 279.09688704723237, 0.7808814345535183),
        ("3", 279.0968870157316, 0.7957526314147614),
    ] {
        let peaks = spectrum(&spectra, 1, id);
        let mobility = peaks.mobility.as_ref().unwrap();
        assert!(
            peaks
                .mz
                .iter()
                .zip(mobility)
                .any(|(&found, &im)| ppm(found, mz) < 0.1
                    && (f64::from(im) - one_over_k0).abs() < 1e-6),
            "frame {id} has no peak at {mz}, 1/K0 {one_over_k0}"
        );
    }
}

#[test]
fn without_a_calibration_state_the_linear_mz_scale_is_unchanged() {
    // The same run without calibration.sqlite: spectra as before, on the uncalibrated scale.
    let directory = tempfile::tempdir().unwrap();
    for file in ["analysis.tdf", "analysis.tdf_bin"] {
        std::fs::copy(
            fixture("recalibrated_dda.d").join(file),
            directory.path().join(file),
        )
        .unwrap();
    }
    let path = directory.path().to_str().unwrap();
    let spectra = recalibrated(path, BrukerMobilityScale::Calibrated);
    let reader = rawbridge::bruker::tdf::TdfReader::open(path).unwrap();
    let linear = reader.linear_mz_scale().unwrap();
    for id in ["4", "20"] {
        for &mz in &spectrum(&spectra, 2, id).mz {
            let tof = linear.tof_index(f64::from(mz)).round();
            assert_eq!(linear.mz(tof) as f32, mz);
        }
    }
}

#[test]
fn the_linear_mobility_scale_ignores_a_calibration_state_but_mz_uses_it() {
    let path = fixture("recalibrated_dda.d");
    let path = path.to_str().unwrap();
    let calibrated = recalibrated(path, BrukerMobilityScale::Calibrated);
    let linear = recalibrated(path, BrukerMobilityScale::Linear);
    let scale = LinearMobilityScale::from_path(path).unwrap();
    let (a, b) = (spectrum(&calibrated, 2, "4"), spectrum(&linear, 2, "4"));
    assert_eq!(a.mz, b.mz);
    assert_eq!(
        b.precursors[0].inverse_ion_mobility,
        Some(scale.one_over_k0(307) as f32)
    );
}

#[test]
fn a_recalibrated_diapasef_run_uses_the_model_of_each_frame() {
    // example_dia.d with the calibration state of recalibrated_dda.d, its m/z row shifted by
    // about 4 ppm for every second frame.
    let directory = tempfile::tempdir().unwrap();
    for (source, file) in [
        ("example_dia.d", "analysis.tdf"),
        ("example_dia.d", "analysis.tdf_bin"),
        ("recalibrated_dda.d", "calibration.sqlite"),
    ] {
        std::fs::copy(fixture(source).join(file), directory.path().join(file)).unwrap();
    }
    let acquired = rawbridge::bruker::tdf::TdfReader::open(directory.path()).unwrap();
    assert!(acquired.calibration_state().is_none());
    let database = rusqlite::Connection::open(directory.path().join("calibration.sqlite")).unwrap();
    database
        .execute_batch(
            "PRAGMA journal_mode = DELETE; PRAGMA foreign_keys = OFF;
             DELETE FROM FrameMzCalibrationMapping; DELETE FROM TimsCalibrationMapping;
             INSERT INTO FrameMzCalibration SELECT CalibrationState, 0, ModelType, C0,
             C1 * 1.000004, C2, C3, C4 FROM FrameMzCalibration
             WHERE CalibrationState = 3 AND Id = 163;",
        )
        .unwrap();
    for frame in acquired.frames() {
        let row = if frame.id % 2 == 0 { 0 } else { 163 };
        database
            .execute(
                "INSERT INTO FrameMzCalibrationMapping VALUES (3, ?1, ?2)",
                [frame.id as i64, row],
            )
            .unwrap();
        database
            .execute(
                "INSERT INTO TimsCalibrationMapping VALUES (3, ?1, 2)",
                [frame.id as i64],
            )
            .unwrap();
    }
    drop(database);

    let reader = rawbridge::bruker::tdf::TdfReader::open(directory.path()).unwrap();
    assert_eq!(reader.calibration_state().unwrap().id(), 3);
    let spectra = recalibrated(
        directory.path().to_str().unwrap(),
        BrukerMobilityScale::Calibrated,
    );
    let windows = reader.dia_frame_msms_windows().unwrap();
    let mut parities = [0usize; 2];
    for spectrum in spectra.iter().filter(|spectrum| spectrum.ms_level == 2) {
        let precursor = &spectrum.precursors[0];
        let frame: u64 = precursor.spectrum_ref.as_ref().unwrap().parse().unwrap();
        parities[(frame % 2) as usize] += spectrum.mz.len();
        let model = reader.mz_model(frame).unwrap();
        for &mz in &spectrum.mz {
            let tof = model.tof_index(f64::from(mz)).unwrap().round();
            assert_eq!(model.mz(tof).unwrap() as f32, mz, "frame {frame}");
        }
        // The window is mapped from the acquisition's calibration by both edges.
        let window = windows
            .iter()
            .map(|window| (window.isolation_mz, window.isolation_width / 2.0))
            .map(|(mz, half)| {
                let edge = |mz| reader.recalibrated_mz(frame, mz).unwrap();
                ((edge(mz - half) + edge(mz + half)) / 2.0) as f32
            })
            .any(|center| center == precursor.mz);
        assert!(window, "frame {frame}: no window at {}", precursor.mz);
        let model = reader.mobility_model(frame).unwrap();
        let mobility = precursor.inverse_ion_mobility.unwrap();
        let scan = model.scan_number(f64::from(mobility)).unwrap().round();
        assert_eq!(model.one_over_k0(scan).unwrap() as f32, mobility);
    }
    assert!(parities.iter().all(|&peaks| peaks > 0), "{parities:?}");
}

#[test]
fn mz_scale_is_linear_by_default_and_not_written_when_it_is() {
    let config: BrukerProcessingConfig = serde_json::from_str("{}").unwrap();
    assert_eq!(config.mz_scale, BrukerMzScale::Linear);
    let json = serde_json::to_value(config).unwrap();
    assert!(json.get("mz_scale").is_none());
    let config: BrukerProcessingConfig =
        serde_json::from_str(r#"{"mz_scale": "calibrated"}"#).unwrap();
    assert_eq!(config.mz_scale, BrukerMzScale::Calibrated);
    assert_eq!(
        serde_json::to_value(config).unwrap()["mz_scale"],
        "calibrated"
    );
}

#[test]
fn calibrated_mz_uses_the_acquisition_calibration_of_each_frame() {
    // ProteoWizard 3.0.26121 on recalibrated_dda.d without its calibration.sqlite.
    let directory = tempfile::tempdir().unwrap();
    for file in ["analysis.tdf", "analysis.tdf_bin"] {
        std::fs::copy(
            fixture("recalibrated_dda.d").join(file),
            directory.path().join(file),
        )
        .unwrap();
    }
    let read = |mz_scale| {
        let config = BrukerProcessingConfig {
            mz_scale,
            ..BrukerProcessingConfig::default()
        };
        TdfReader.parse(directory.path(), 0, config, true).unwrap()
    };
    let calibrated = read(BrukerMzScale::Calibrated);
    let linear = read(BrukerMzScale::Linear);
    for (id, mz) in [("4", 330.24834953635064), ("20", 391.1642023853747)] {
        let (found, _) = base_peak(spectrum(&calibrated, 2, id));
        assert!(ppm(found, mz) < 0.1, "precursor {id}: {found} against {mz}");
        assert!(ppm(base_peak(spectrum(&linear, 2, id)).0, mz) > 1.0);
    }
    // Only m/z changes. Precursors stay as recorded.
    for spectrum in linear.iter().filter(|spectrum| spectrum.ms_level == 2) {
        let other = self::spectrum(&calibrated, 2, &spectrum.id);
        assert_eq!(spectrum.intensity, other.intensity);
        assert_eq!(spectrum.precursors[0].mz, other.precursors[0].mz);
        assert_eq!(
            spectrum.precursors[0].isolation_window,
            other.precursors[0].isolation_window
        );
    }
}

#[test]
fn a_linear_scale_far_from_the_files_calibration_is_warned_about() {
    let directory = tempfile::tempdir().unwrap();
    for file in ["analysis.tdf", "analysis.tdf_bin"] {
        std::fs::copy(
            fixture("recalibrated_dda.d").join(file),
            directory.path().join(file),
        )
        .unwrap();
    }
    let check = || {
        let reader = rawbridge::bruker::tdf::TdfReader::open(directory.path()).unwrap();
        let linear = reader.linear_mz_scale().unwrap();
        (
            linear_mz_difference(&reader, &linear).unwrap().0,
            linear_scale_warning(&reader, &linear),
        )
    };
    let (before, warning) = check();
    assert!(before.abs() < LINEAR_MZ_WARNING_PPM, "{before}");
    assert_eq!(warning, None);

    // m/z is proportional to C1: a calibration 30 ppm lower puts the linear scale 30 ppm above it.
    let database = rusqlite::Connection::open(directory.path().join("analysis.tdf")).unwrap();
    database
        .execute("UPDATE MzCalibration SET C1 = C1 * (1 - 30e-6)", [])
        .unwrap();
    let (after, warning) = check();
    assert!(after > 20.0 && after < 40.0, "{after}");
    let warning = warning.unwrap();
    assert!(
        warning.contains(&format!("{after:+.1} ppm")) && warning.contains("bruker_config.mz_scale"),
        "{warning}"
    );

    // A model the reader does not support does not stop a linear read.
    database
        .execute("UPDATE MzCalibration SET ModelType = 9", [])
        .unwrap();
    let reader = rawbridge::bruker::tdf::TdfReader::open(directory.path()).unwrap();
    let linear = reader.linear_mz_scale().unwrap();
    assert_eq!(linear_scale_warning(&reader, &linear), None);
}

#[test]
fn a_run_read_twice_is_warned_about_once() {
    let seen = Mutex::new(BTreeSet::new());
    let warned = ["a.d", "b.d", "a.d"].map(|run| first_time(&seen, Path::new(run)));
    assert_eq!(warned, [true, true, false]);
}

#[test]
#[ignore = "rawbridge's precursor_spectra needs the mobility model of every frame"]
fn a_linear_mobility_scale_needs_no_mobility_calibration() {
    let directory = tempfile::tempdir().unwrap();
    for file in ["analysis.tdf", "analysis.tdf_bin"] {
        std::fs::copy(
            fixture("recalibrated_dda.d").join(file),
            directory.path().join(file),
        )
        .unwrap();
    }
    let read = || {
        let config = BrukerProcessingConfig {
            ion_mobility_scale: BrukerMobilityScale::Linear,
            ..BrukerProcessingConfig::default()
        };
        TdfReader
            .parse_counted(directory.path(), 0, config, false)
            .unwrap()
    };
    let (supported, _) = read();
    assert!(!supported.is_empty());
    let database = rusqlite::Connection::open(directory.path().join("analysis.tdf")).unwrap();
    database
        .execute("UPDATE TimsCalibration SET ModelType = 9", [])
        .unwrap();
    let (spectra, unreadable) = read();
    assert_eq!(unreadable.ms2, 0);
    assert_eq!(spectra.len(), supported.len());
}
