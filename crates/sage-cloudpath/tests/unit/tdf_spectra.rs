use super::*;

fn dia_frame(frame: u64, window_group: u32) -> DiaFrameMsMsInfo {
    let mut row = DiaFrameMsMsInfo::default();
    row.frame = frame;
    row.window_group = window_group;
    row
}

#[test]
fn group_and_sum_merges_equal_tof_indices() {
    let (tofs, ints) = group_and_sum(vec![5, 3, 5, 1], vec![1, 2, 3, 4]);
    assert_eq!(tofs, vec![1, 3, 5]);
    assert_eq!(ints, vec![4, 2, 4]);
}

#[test]
fn smooth_adds_neighbors_within_window() {
    let smoothed = smooth(&[10, 11, 20], &[1, 2, 4], 1);
    assert_eq!(smoothed, vec![3, 3, 4]);
}

#[test]
fn centroid_keeps_local_maxima() {
    let (tofs, ints) = centroid(&[10, 11, 12, 30], &[1, 5, 2, 7], 1);
    assert_eq!(tofs, vec![11, 30]);
    assert_eq!(ints, vec![5, 7]);
}

#[test]
fn centroid_drops_the_later_point_on_ties() {
    let (tofs, _) = centroid(&[10, 11], &[3, 3], 1);
    assert_eq!(tofs, vec![10]);
}

#[test]
fn isolation_window_round_trips_center_and_width() {
    let window = IsolationWindow::from_center(500.0, 25.0, 30.0);
    assert_eq!(window.center(), 500.0);
    assert_eq!(window.width(), 25.0);
    let bounds = IsolationWindow::from_bounds(400.0, 410.0, 0.0);
    assert_eq!(bounds.center(), 405.0);
}

#[test]
fn an_even_split_keeps_the_trailing_scans() {
    let mobility = LinearMobilityScale::new(0.6, 1.6, 918).unwrap();
    // 101 scans, one split: the whole range, scan 100 included.
    assert_eq!(
        subsplit(0, 101, Expansion::Even(1), &mobility),
        vec![(0, 101)]
    );
    // Two overlapping halves of 0..101 (step 33): the last runs to the end.
    assert_eq!(
        subsplit(0, 101, Expansion::Even(2), &mobility),
        vec![(0, 66), (33, 101)]
    );
    // A divisible range is unchanged.
    assert_eq!(
        subsplit(0, 99, Expansion::Even(2), &mobility),
        vec![(0, 66), (33, 99)]
    );
}

#[test]
fn window_splitting_takes_the_windows_a_piece_overlaps() {
    let mobility = LinearMobilityScale::new(0.6, 1.6, 918).unwrap();
    // One window group: scans 100-200 isolate 400-425, scans 200-300
    // isolate 425-450.
    let group = QuadGroup {
        scan_starts: vec![100, 200],
        scan_ends: vec![200, 300],
        windows: vec![
            IsolationWindow::from_center(412.5, 25.0, 30.0),
            IsolationWindow::from_center(437.5, 25.0, 40.0),
        ],
    };
    let frames = [dia_frame(7, 1)];
    // Unsplit, the piece is the group's whole range and both windows.
    let slices = dia_slices(
        &frames,
        std::slice::from_ref(&group),
        false,
        Expansion::None,
        &mobility,
    )
    .unwrap();
    assert_eq!(slices.len(), 1);
    assert_eq!((slices[0].scan_start, slices[0].scan_end), (100, 300));
    let window = slices[0].window;
    assert!((window.center() - 425.0).abs() < 1e-9, "{window:?}");
    assert!((window.width() - 50.0).abs() < 1e-9, "{window:?}");
    assert!((window.collision_energy - 35.0).abs() < 1e-9, "{window:?}");
    // Halves (step 66): the first piece overlaps only the first window
    // for most of its scans, but both windows it touches count.
    let slices = dia_slices(&frames, &[group], false, Expansion::Even(2), &mobility).unwrap();
    assert!(
        slices
            .iter()
            .all(|slice| slice.window.width().is_finite()
                && slice.window.collision_energy.is_finite()),
        "{slices:?}"
    );
}

#[test]
fn a_window_piece_over_a_gap_between_windows_is_left_out() {
    let mobility = LinearMobilityScale::new(0.6, 1.6, 918).unwrap();
    // Windows on scans 100-150 and 250-300; nothing isolated between.
    let group = QuadGroup {
        scan_starts: vec![100, 250],
        scan_ends: vec![150, 300],
        windows: vec![
            IsolationWindow::from_center(412.5, 25.0, 30.0),
            IsolationWindow::from_center(437.5, 25.0, 40.0),
        ],
    };
    let frames = [dia_frame(7, 1)];
    let pieces = Expansion::UniformScan { span: 50, step: 50 };
    let slices = dia_slices(&frames, &[group], false, pieces, &mobility).unwrap();
    assert!(!slices.is_empty());
    for slice in &slices {
        assert!(slice.scan_start < 150 || slice.scan_end > 250, "{slice:?}");
        assert!(slice.window.collision_energy.is_finite(), "{slice:?}");
    }
}
