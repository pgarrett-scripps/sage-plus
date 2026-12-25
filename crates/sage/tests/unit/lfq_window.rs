use super::*;

/// The window of a file with `n` precursors between mass over charge 400 and
/// 1000 whose error is `error(mass)`, spread by up to 2 ppm on both sides.
fn window(ppm_window: PpmWindow, n: usize, error: impl Fn(f32) -> f32) -> FileWindow {
    let points = (0..n)
        .map(|i| {
            let mass = 400.0 + 600.0 * i as f32 / n as f32;
            (mass, error(mass) + ((i * 7) % 5) as f32 - 2.0)
        })
        .collect::<Vec<_>>();
    let error = Ms1Error {
        precursors: n,
        median: f32::NAN,
        share_within: f32::NAN,
        points,
    };
    let settings = LfqSettings {
        ppm_window,
        ..LfqSettings::default()
    };
    FileWindow::new(&settings, &error)
}

#[test]
fn a_centered_window_moves_peaks_by_the_error_of_the_file() {
    let centered = window(PpmWindow::Centered, 500, |_| 14.0);
    assert!(centered.is_centered());
    assert!((centered.center(700.0) - 14.0).abs() < 0.2);
    let corrected = centered.correct(700.0 * (1.0 + 14e-6));
    assert!((corrected - 700.0).abs() / 700.0 < 0.3e-6, "{corrected}");
}

#[test]
fn the_center_follows_an_error_that_changes_with_mz_and_is_constant_outside() {
    let error = |mass: f32| -4.0 + 0.012 * (mass - 400.0);
    let line = window(PpmWindow::Centered, 2500, error);
    for mass in [450.0, 700.0, 950.0] {
        assert!((line.center(mass) - error(mass)).abs() < 0.2, "{mass}");
    }
    assert_eq!(line.center(100.0), line.center(400.0));
    assert_eq!(line.center(3000.0), line.center(1000.0));
}

#[test]
fn a_fixed_window_changes_no_mass() {
    let fixed = window(PpmWindow::Fixed, 500, |_| 14.0);
    assert!(!fixed.is_centered());
    assert_eq!((fixed.center(700.0), fixed.correct(700.1)), (0.0, 700.1));
}

#[test]
fn few_precursors_or_no_clear_center_keep_the_fixed_window() {
    let few = window(PpmWindow::Centered, MIN_PRECURSORS - 1, |_| 14.0);
    assert_eq!(few, FileWindow::default());
    assert!(window(PpmWindow::Centered, MIN_PRECURSORS, |_| 14.0).is_centered());
    let noise = window(PpmWindow::Centered, 600, |mass| (mass * 37.0) % 60.0 - 30.0);
    assert!(!noise.is_centered());
}
