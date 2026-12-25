use super::ms1_error_message;
use sage_core::lfq::{LfqSettings, Ms1Error, PpmWindow};

#[test]
fn the_ms1_error_warning_names_the_numbers_and_the_settings_that_help() {
    let error = Ms1Error {
        precursors: 300,
        median: 14.04,
        share_within: 0.031,
        points: Vec::new(),
    };
    let fixed = LfqSettings::default();
    let centered = LfqSettings {
        ppm_window: PpmWindow::Centered,
        ..fixed
    };
    let message = ms1_error_message("a.d", &error, &fixed, true);
    for part in [
        "a.d: only 3%",
        "(5 ppm)",
        "+14.0 ppm",
        "mz_scale",
        "ppm_window",
    ] {
        assert!(message.contains(part), "{message}");
    }
    // The scale is named for linear TDF only, the window while it is fixed.
    let message = ms1_error_message("a.raw", &error, &fixed, false);
    assert!(message.contains("ppm_window") && !message.contains("mz_scale"));
    assert!(!ms1_error_message("a.raw", &error, &centered, false).contains("ppm_window"));
}
