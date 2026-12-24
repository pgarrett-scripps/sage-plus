use super::*;

fn transform_normalized(alignment: &Alignment, x: f64) -> f64 {
    alignment.transform((x * alignment.max_rt as f64) as f32) as f64
}

#[test]
fn nonlinear_warp_beats_affine_fit_with_outliers() {
    let points: Vec<_> = (0..160)
        .map(|i| {
            let x = i as f64 / 159.0;
            let expected = 0.04 + 0.9 * x + 0.055 * (std::f64::consts::PI * x).sin();
            let y = if i % 29 == 0 {
                1.0 - expected
            } else {
                expected
            };
            (x, y)
        })
        .collect();
    let alignment = fit_alignment(0, 100.0, points);
    assert!(alignment.knots.len() >= 4);

    let (nonlinear_error, affine_error) = (0..100).fold((0.0, 0.0), |(nl, linear), i| {
        let x = i as f64 / 99.0;
        let expected = 0.04 + 0.9 * x + 0.055 * (std::f64::consts::PI * x).sin();
        (
            nl + (transform_normalized(&alignment, x) - expected).abs(),
            linear + (alignment.slope as f64 * x + alignment.intercept as f64 - expected).abs(),
        )
    });
    assert!(nonlinear_error < affine_error * 0.45);
}

#[test]
fn fitted_warp_is_monotone() {
    let points: Vec<_> = (0..80)
        .map(|i| {
            let x = i as f64 / 79.0;
            let noise = if i % 7 == 0 { -0.04 } else { 0.0 };
            (x, x.powf(1.35) + noise)
        })
        .collect();
    let alignment = fit_alignment(0, 60.0, points);
    let transformed: Vec<_> = (0..200)
        .map(|i| transform_normalized(&alignment, i as f64 / 199.0))
        .collect();
    assert!(transformed.windows(2).all(|pair| pair[0] <= pair[1]));
}

#[test]
fn sparse_landmarks_use_affine_fallback() {
    let points = vec![(0.1, 0.25), (0.4, 0.46), (0.8, 0.74), (0.95, 0.845)];
    let alignment = fit_alignment(2, 80.0, points);
    assert!(alignment.knots.is_empty());
    assert!((transform_normalized(&alignment, 0.6) - 0.6).abs() < 0.01);
}

#[test]
fn robust_fit_handles_large_shift_and_bad_landmarks() {
    let points: Vec<_> = (0..100)
        .map(|i| {
            let x = i as f64 / 99.0;
            let expected = 0.2 + 0.65 * x;
            (
                x,
                if i % 17 == 0 {
                    1.0 - expected
                } else {
                    expected
                },
            )
        })
        .collect();
    let alignment = fit_alignment(0, 120.0, points);
    assert!((transform_normalized(&alignment, 0.5) - 0.525).abs() < 0.01);
}

#[test]
fn alignment_method_defaults_to_nonlinear() {
    assert_eq!(AlignmentMethod::default(), AlignmentMethod::Nonlinear);
}

fn landmark(file_id: usize, peptide: u32, rt: f32) -> Feature {
    Feature {
        file_id,
        peptide_idx: PeptideIx(peptide),
        rt,
        label: 1,
        spectrum_q: 0.001,
        ..Default::default()
    }
}

#[test]
fn single_run_nonlinear_alignment_matches_linear() {
    let mut linear: Vec<_> = (0..200)
        .map(|i| landmark(0, i, 1.0 + i as f32 * 0.5))
        .collect();
    let mut nonlinear = linear.clone();
    global_alignment_with_method(&mut linear, 1, AlignmentMethod::Linear);
    let alignments = global_alignment_with_method(&mut nonlinear, 1, AlignmentMethod::Nonlinear);
    assert!(alignments[0].knots.is_empty());
    for (linear, nonlinear) in linear.iter().zip(&nonlinear) {
        assert!((linear.aligned_rt - nonlinear.aligned_rt).abs() < 1e-4);
    }
}

#[test]
fn few_shared_landmarks_fall_back_to_affine() {
    let mut features: Vec<_> = (0..10)
        .flat_map(|i| {
            let rt = 5.0 + i as f32 * 9.0;
            [landmark(0, i, rt), landmark(1, i, rt * 0.9 + 3.0)]
        })
        .collect();
    let alignments = global_alignment_with_method(&mut features, 2, AlignmentMethod::Nonlinear);
    assert!(alignments
        .iter()
        .all(|alignment| alignment.knots.is_empty()));
    for pair in features.chunks(2) {
        assert!((pair[0].aligned_rt - pair[1].aligned_rt).abs() < 0.02);
    }
}

#[test]
fn reference_alignment_recovers_affine_shift_with_outliers() {
    let points = (0..80)
        .map(|i| {
            let observed = i as f32 + 1.0;
            let reference = if i % 19 == 0 {
                200.0 - observed
            } else {
                observed * 0.85 + 3.0
            };
            (observed, reference)
        })
        .collect::<Vec<_>>();
    let alignment = fit_reference_alignment(&points, 16).unwrap();
    assert!((alignment.slope - 0.85).abs() < 0.01);
    assert!((alignment.intercept - 3.0).abs() < 0.1);
    assert!((alignment.transform(40.0) - 37.0).abs() < 0.1);
    assert!(alignment.inliers < alignment.points);
}

#[test]
fn inverse_undoes_affine_and_knot_transforms() {
    let affine = Alignment {
        file_id: 0,
        max_rt: 120.0,
        slope: 0.9,
        intercept: 0.05,
        knots: Vec::new(),
    };
    let knots = Alignment {
        knots: vec![(0.0, 0.02), (0.4, 0.35), (0.8, 0.85), (1.0, 1.0)],
        ..affine.clone()
    };
    for alignment in [affine, knots] {
        for rt in [3.0f32, 40.0, 77.5, 119.0] {
            let back = alignment.inverse(alignment.transform(rt));
            assert!((back - rt).abs() < 1e-3, "{rt} -> {back}");
        }
    }
}

#[test]
fn landmark_rows_are_in_peptide_order() {
    // 5,000 peptides in two files, seen in a scrambled order.
    let features: Vec<_> = (0..5_000u32)
        .map(|i| i * 2_741 % 5_000)
        .flat_map(|peptide| {
            let rt = 1.0 + peptide as f32 / 100.0;
            [landmark(0, peptide, rt), landmark(1, peptide, rt)]
        })
        .collect();
    let matrix = rt_matrix(&features, &[100.0, 100.0], true);
    assert_eq!(matrix.rows, 5_000);
    let first: Vec<_> = matrix.col(0).collect();
    assert!(first.windows(2).all(|pair| pair[0] < pair[1]));
}
