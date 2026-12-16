use super::*;

fn ms1(id: &str, scan: Ms1Scan, window: Option<(f32, f32)>) -> RawSpectrum {
    RawSpectrum {
        ms_level: 1,
        id: id.into(),
        ms1_scan: scan,
        scan_window: window,
        ..Default::default()
    }
}

fn ms2(id: &str) -> RawSpectrum {
    RawSpectrum {
        ms_level: 2,
        id: id.into(),
        ..Default::default()
    }
}

fn ids(spectra: &[RawSpectrum]) -> Vec<&str> {
    spectra
        .iter()
        .map(|spectrum| spectrum.id.as_str())
        .collect()
}

#[test]
fn named_sim_and_zoom_scans_are_left_out_and_full_scans_kept() {
    let mut spectra = vec![
        ms1("full", Ms1Scan::Full, Some((350.0, 1650.0))),
        ms1("sim", Ms1Scan::SelectedIonMonitoring, Some((500.0, 510.0))),
        ms2("ms2"),
        ms1("zoom", Ms1Scan::Zoom, Some((447.0, 457.0))),
        // A named SIM scan is left out whatever its window.
        ms1(
            "wide sim",
            Ms1Scan::SelectedIonMonitoring,
            Some((400.0, 1400.0)),
        ),
        ms1("full 2", Ms1Scan::Full, None),
    ];
    let excluded = exclude_narrow_ms1(&mut spectra);
    assert_eq!(ids(&spectra), ["full", "ms2", "full 2"]);
    assert_eq!(
        excluded,
        ExcludedMs1 {
            selected_ion_monitoring: 2,
            zoom: 1,
            narrow_window: 0
        }
    );
    assert_eq!(excluded.total(), 3);
}

#[test]
fn an_unnamed_scan_is_narrow_only_against_the_files_widest_full_scan() {
    // An LTQ Velos run alternates two full scans (1000 and 1700 m/z wide, a
    // ratio of 0.59): both are kept. A 10 m/z window is left out.
    let mut spectra = vec![
        ms1("a", Ms1Scan::Full, Some((400.0, 1400.0))),
        ms1("b", Ms1Scan::Full, Some((300.0, 2000.0))),
        ms1("c", Ms1Scan::Full, Some((447.0, 457.0))),
        // Just at a quarter of the widest (425 of 1700): kept.
        ms1("d", Ms1Scan::Full, Some((400.0, 825.0))),
        // Just under: left out.
        ms1("e", Ms1Scan::Full, Some((400.0, 824.0))),
        ms2("ms2"),
    ];
    let excluded = exclude_narrow_ms1(&mut spectra);
    assert_eq!(ids(&spectra), ["a", "b", "d", "ms2"]);
    assert_eq!(excluded.narrow_window, 2);
}

#[test]
fn a_file_without_narrow_scans_is_untouched() {
    let original = vec![
        ms1("a", Ms1Scan::Full, Some((350.0, 1650.0))),
        ms2("b"),
        ms1("c", Ms1Scan::Full, Some((350.0, 1650.0))),
        ms1("d", Ms1Scan::Full, None),
        ms2("e"),
    ];
    let mut spectra = original.clone();
    assert_eq!(exclude_narrow_ms1(&mut spectra), ExcludedMs1::default());
    assert_eq!(ids(&spectra), ids(&original));
    // Without any window or mode (a timsTOF or an unannotated mzML), nothing.
    let mut bare = vec![ms1("x", Ms1Scan::Full, None), ms1("y", Ms1Scan::Full, None)];
    assert_eq!(exclude_narrow_ms1(&mut bare).total(), 0);
    assert_eq!(bare.len(), 2);
}

#[test]
fn the_run_block_is_absent_without_exclusions_and_sums_files() {
    let file = |name: &str, sim: usize, zoom: usize| ExcludedMs1File {
        file: name.into(),
        counts: ExcludedMs1 {
            selected_ion_monitoring: sim,
            zoom,
            narrow_window: 0,
        },
    };
    assert_eq!(ExcludedMs1Run::from_files(vec![file("a", 0, 0)]), None);
    let run = ExcludedMs1Run::from_files(vec![file("a", 2, 0), file("b", 0, 0), file("c", 1, 3)])
        .unwrap();
    assert_eq!(run.files.len(), 2);
    assert_eq!(run.total.selected_ion_monitoring, 3);
    assert_eq!(run.total.zoom, 3);
    let json = serde_json::to_value(&run).unwrap();
    assert_eq!(json["selected_ion_monitoring"], 3);
    assert_eq!(json["files"][1]["file"], "c");
    assert_eq!(json["files"][1]["zoom"], 3);
}

#[test]
fn a_file_whose_ms1_is_all_sim_keeps_it() {
    // WiSIM-DIA: the MS1 range tiled with SIM scans, no full scan.
    let tiles = [(400.0, 640.0), (640.0, 880.0), (880.0, 1200.0)];
    let mut spectra = Vec::new();
    for cycle in 0..3 {
        for (tile, window) in tiles.iter().enumerate() {
            spectra.push(ms1(
                &format!("sim {cycle}.{tile}"),
                Ms1Scan::SelectedIonMonitoring,
                Some(*window),
            ));
        }
        spectra.push(ms2(&format!("ms2 {cycle}")));
    }
    let original = ids(&spectra)
        .into_iter()
        .map(String::from)
        .collect::<Vec<_>>();
    assert_eq!(exclude_narrow_ms1(&mut spectra), ExcludedMs1::default());
    assert_eq!(ids(&spectra), original);
    // All zoom, likewise.
    let mut zoom = vec![
        ms1("z1", Ms1Scan::Zoom, None),
        ms1("z2", Ms1Scan::Zoom, None),
    ];
    assert_eq!(exclude_narrow_ms1(&mut zoom).total(), 0);
    assert_eq!(zoom.len(), 2);
    // One full scan among them: the SIM scans go.
    let mut mixed = vec![
        ms1("full", Ms1Scan::Full, Some((350.0, 1650.0))),
        ms1("sim", Ms1Scan::SelectedIonMonitoring, Some((400.0, 640.0))),
    ];
    assert_eq!(exclude_narrow_ms1(&mut mixed).selected_ion_monitoring, 1);
    assert_eq!(ids(&mixed), ["full"]);
}
