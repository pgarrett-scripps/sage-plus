use super::*;

#[test]
fn a_recalibrated_run_reads_the_mz_and_mobility_of_bruker_software() {
    // Expected values: ProteoWizard 3.0.26121 on the same slice, frames 4 and 3.
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../sage-cloudpath/tests/data/bruker/recalibrated_dda.d");
    let reader = TdfReader::open(path).unwrap();
    let scales = Scales::new(&reader).unwrap();
    let frame = reader.read_frame(4).unwrap();
    let mz = scales.mz(4, frame.tof_indices.iter().copied()).unwrap();
    let closest = mz
        .iter()
        .map(|&mz| (f64::from(mz) / 330.2533993894377 - 1.0).abs() * 1e6)
        .fold(f64::INFINITY, f64::min);
    assert!(closest < 0.1, "{closest} ppm");
    let mobility = scales.one_over_k0(3, 307).unwrap();
    assert!((f64::from(mobility) - 1.051065125727).abs() < 1e-6);
}

#[test]
fn a_run_without_a_calibration_state_keeps_the_linear_scales() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../sage-cloudpath/tests/data/bruker/example_dia.d");
    let reader = TdfReader::open(path).unwrap();
    let scales = Scales::new(&reader).unwrap();
    let (mz, im) = (
        reader.linear_mz_scale().unwrap(),
        reader.linear_mobility_scale().unwrap(),
    );
    assert_eq!(
        scales.mz(1, [100_000].into_iter()).unwrap(),
        [mz.mz(100_000.0) as f32]
    );
    assert_eq!(
        scales.one_over_k0(1, 400).unwrap(),
        im.one_over_k0(400.0) as f32
    );
}
