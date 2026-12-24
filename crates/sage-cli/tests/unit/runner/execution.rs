use super::ms1_error_message;
use sage_core::lfq::Ms1Error;

#[test]
fn the_ms1_error_warning_names_the_numbers_and_the_scale_only_for_linear_tdf() {
    let error = Ms1Error {
        precursors: 300,
        median: 14.04,
        share_within: 0.031,
    };
    let message = ms1_error_message("a.d", &error, 5.0, true);
    for part in ["a.d: only 3%", "(5 ppm)", "+14.0 ppm", "mz_scale"] {
        assert!(message.contains(part), "{message}");
    }
    assert!(!ms1_error_message("a.raw", &error, 5.0, false).contains("mz_scale"));
}
