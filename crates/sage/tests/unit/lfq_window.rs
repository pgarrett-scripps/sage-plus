use super::*;
use crate::database::PeptideIx;

fn settings(ppm_window: PpmWindow, ppm_window_line: bool) -> LfqSettings {
    LfqSettings {
        ppm_window,
        ppm_window_line,
        ..LfqSettings::default()
    }
}

/// `n` points between mass 400 and 1000 whose error is `error(mass)` with a
/// spread of up to 2 ppm on both sides.
fn points(n: usize, error: impl Fn(f32) -> f32) -> Vec<(f32, f32)> {
    (0..n)
        .map(|i| {
            let mass = 400.0 + 600.0 * i as f32 / n as f32;
            (mass, error(mass) + ((i * 7) % 5) as f32 - 2.0)
        })
        .collect()
}

#[test]
fn a_centered_window_takes_the_median_error_and_keeps_its_width() {
    let window = FileWindow::fit(
        &mut points(500, |_| 14.0),
        &settings(PpmWindow::Centered, false),
    );
    assert!(window.centered);
    assert_eq!((window.ppm, window.precursors), (5.0, 500));
    assert!((window.center(700.0) - 14.0).abs() < 0.1);
    // A peak 14 ppm too high is moved back to its theoretical mass.
    let corrected = window.correct(700.0 * (1.0 + 14e-6));
    assert!((corrected - 700.0).abs() / 700.0 < 0.3e-6, "{corrected}");
}

#[test]
fn a_line_follows_an_error_that_changes_with_mass_and_is_constant_outside() {
    let error = |mass: f32| -4.0 + 0.012 * (mass - 400.0);
    let line = FileWindow::fit(
        &mut points(2500, error),
        &settings(PpmWindow::Centered, true),
    );
    for mass in [450.0, 700.0, 950.0] {
        assert!((line.center(mass) - error(mass)).abs() < 0.2, "{mass}");
    }
    assert_eq!(line.center(100.0), line.center(400.0));
    assert_eq!(line.center(3000.0), line.center(1000.0));
    let constant = FileWindow::fit(
        &mut points(2500, error),
        &settings(PpmWindow::Centered, false),
    );
    assert!(line.mad < constant.mad);
}

#[test]
fn an_adaptive_width_follows_the_spread_within_its_limits() {
    let adaptive = settings(PpmWindow::Adaptive, false);
    let width = |scale: f32| {
        let mut points = points(500, |_| 0.0);
        points.iter_mut().for_each(|point| point.1 *= scale);
        FileWindow::fit(&mut points, &adaptive).ppm
    };
    assert_eq!(width(0.1), MIN_ADAPTIVE_PPM);
    // MAD 1 ppm: 3 scaled MADs.
    assert!((width(1.0) - 3.0 * 1.4826).abs() < 0.01);
    assert!(width(3.0) > 13.0 && width(3.0) <= MAX_ADAPTIVE_PPM);
}

#[test]
fn few_precursors_or_no_clear_center_keep_the_fixed_window() {
    let centered = settings(PpmWindow::Centered, false);
    let few = FileWindow::fit(&mut points(MIN_PRECURSORS - 1, |_| 14.0), &centered);
    assert!(!few.centered && few.ppm == 5.0 && few.correct(500.0) == 500.0);
    let mut noise = (0..600)
        .map(|i| (400.0 + i as f32, (i * 37 % 60) as f32 - 30.0))
        .collect::<Vec<_>>();
    assert!(!FileWindow::fit(&mut noise, &centered).centered);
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
        peptide_idx: PeptideIx(0),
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
