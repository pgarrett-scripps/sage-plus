use super::*;
use crate::database::PeptideIx;

/// `n` precursors of file 0 with one MS1 peak each, `error(i)` ppm off.
fn file(n: usize, error: impl Fn(usize) -> f32) -> (Vec<Feature>, Vec<ProcessedSpectrum>) {
    (0..n)
        .map(|i| {
            let mass = 400.0 + i as f32;
            let feat = Feature {
                peptide_idx: PeptideIx(i as u32),
                label: 1,
                charge: 2,
                calcmass: 2.0 * mass,
                rt: i as f32,
                spectrum_q: 0.0005,
                ..Feature::default()
            };
            let scan = ProcessedSpectrum {
                level: 1,
                scan_start_time: i as f32,
                masses: vec![mass * (1.0 + error(i) * 1e-6)],
                intensities: vec![100.0],
                ..ProcessedSpectrum::default()
            };
            (feat, scan)
        })
        .unzip()
}

fn measure(n: usize, error: impl Fn(usize) -> f32) -> Ms1Error {
    let (features, spectra) = file(n, error);
    ms1_errors(&LfqSettings::default(), &features, &spectra, 1).swap_remove(0)
}

#[test]
fn a_file_whose_ms1_peaks_lie_outside_the_window_is_reported() {
    let far = measure(300, |_| 14.0);
    assert_eq!((far.precursors, far.share_within), (300, 0.0));
    assert!((far.median - 14.0).abs() < 0.2, "{}", far.median);
    assert!(far.outside_window());
    assert!(measure(300, |_| -14.0).outside_window());
    // Just under half of the peaks within 5 ppm, and exactly half.
    assert!(measure(300, |i| if i < 149 { 1.0 } else { 14.0 }).outside_window());
    assert!(!measure(300, |i| if i < 150 { 1.0 } else { 14.0 }).outside_window());
}

#[test]
fn a_file_within_the_window_is_not_reported() {
    let near = measure(300, |i| (i % 5) as f32 - 2.0);
    assert_eq!((near.precursors, near.share_within), (300, 1.0));
    assert!(!near.outside_window());
    // The window is that of the settings.
    let (features, spectra) = file(300, |_| 14.0);
    let wide = LfqSettings {
        ppm_tolerance: 20.0,
        ..LfqSettings::default()
    };
    assert!(!ms1_errors(&wide, &features, &spectra, 1)[0].outside_window());
}

#[test]
fn a_file_with_too_few_precursors_is_not_reported() {
    let few = measure(MIN_PRECURSORS - 1, |_| 14.0);
    assert_eq!(few.share_within, 0.0);
    assert!(!few.outside_window());
    assert!(measure(MIN_PRECURSORS, |_| 14.0).outside_window());
    let none = measure(0, |_| 0.0);
    assert!(none.precursors == 0 && !none.outside_window());
}

#[test]
fn only_confident_targets_of_the_file_count_and_each_precursor_once() {
    let (mut features, mut spectra) = file(300, |_| 14.0);
    features[0].label = -1;
    features[1].spectrum_q = 0.002;
    features.push(features[2].clone());
    // A second file without an error.
    for i in 0..250 {
        let mut feat = features[i + 10].clone();
        feat.file_id = 1;
        features.push(feat);
        let mut scan = spectra[i + 10].clone();
        scan.file_id = 1;
        scan.masses[0] = 410.0 + i as f32;
        spectra.push(scan);
    }
    let errors = ms1_errors(&LfqSettings::default(), &features, &spectra, 3);
    assert_eq!(
        errors.iter().map(|e| e.precursors).collect::<Vec<_>>(),
        [298, 250, 0]
    );
    assert_eq!(
        errors
            .iter()
            .map(Ms1Error::outside_window)
            .collect::<Vec<_>>(),
        [true, false, false]
    );
}

#[test]
fn the_error_is_that_of_the_most_intense_peak_in_the_nearest_scan() {
    let scan = |rt: f32, peaks: &[(f32, f32, f32)]| ProcessedSpectrum {
        level: 1,
        scan_start_time: rt,
        masses: peaks.iter().map(|peak| peak.0).collect(),
        intensities: peaks.iter().map(|peak| peak.1).collect(),
        mobilities: peaks.iter().map(|peak| peak.2).collect(),
        ..ProcessedSpectrum::default()
    };
    let near = scan(
        10.0,
        &[
            (500.0, 10.0, 1.0),
            (500.005, 90.0, 1.0),
            (500.01, 500.0, 1.2),
            (501.0, 900.0, 1.0),
        ],
    );
    let far = scan(12.0, &[(500.0, 10.0, 1.0)]);
    let feat = Feature {
        calcmass: 1000.0,
        charge: 2,
        rt: 10.4,
        ims: 1.0,
        ..Feature::default()
    };
    let scans = [&near, &far];
    let (mass, error) = ms1_error(
        &feat,
        nearest(&scans, feat.rt).unwrap(),
        &LfqSettings::default(),
    )
    .unwrap();
    assert_eq!(mass, 500.0);
    // The peak at mobility 1.2 is more intense but another ion.
    assert!((error - 10.0).abs() < 0.2, "{error}");
    assert!(nearest(&[], 1.0).is_none());
}
