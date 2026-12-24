use super::*;

use crate::database::Builder;
use crate::database::{IndexedDatabase, PeptideIx};
use crate::mass::{composition, Composition};
use crate::ml::{matrix::Matrix, retention_alignment::Alignment};
use crate::scoring::Feature;
use crate::spectrum::ProcessedSpectrum;
use std::collections::HashMap;

#[test]
fn default_rt_tolerance_preserves_existing_window() {
    let mut settings = LfqSettings::default();

    assert_eq!(settings.rt_pct_tolerance, 0.5);
    assert_eq!(settings.rt_tolerance(), 0.005);

    settings.rt_pct_tolerance = 1.25;
    assert_eq!(settings.rt_tolerance(), 0.0125);
    assert!(settings.mbr);
}

#[test]
fn disabling_mbr_keeps_one_anchor_per_identified_file() {
    let parameters: Builder = serde_json::from_value(serde_json::json!({
        "generate_decoys": false
    }))
    .unwrap();
    let parameters = parameters
        .make_parameters()
        .expect("valid test configuration");
    let peptides = parameters.peptides_from_tsv("sequence\nPEPTIDE\n");
    let db = parameters.build_from_peptides(peptides);
    let features = [0, 1].map(|file_id| Feature {
        peptide_idx: crate::database::PeptideIx(0),
        peptide_q: 0.0,
        label: 1,
        file_id,
        aligned_rt: 0.5,
        charge: 2,
        ..Feature::default()
    });

    let with_mbr = build_feature_map(LfqSettings::default(), (2, 2), &features, &db);
    let without_mbr = build_feature_map(
        LfqSettings {
            mbr: false,
            ..LfqSettings::default()
        },
        (2, 2),
        &features,
        &db,
    );
    assert_eq!(with_mbr.ranges.len(), 6);
    assert_eq!(without_mbr.ranges.len(), 12);
    assert_eq!(
        without_mbr
            .ranges
            .iter()
            .map(|range| range.file_id)
            .collect::<std::collections::HashSet<_>>(),
        std::collections::HashSet::from([0, 1])
    );
}

#[test]
fn one_identified_label_channel_seeds_all_channel_precursors() {
    let builder: Builder = serde_json::from_value(serde_json::json!({
        "generate_decoys": false,
        "static_mods": {
            "Arg10": {
                "mass": 0.0,
                "channel_offsets": {"light": 0.0, "heavy": 10.008269},
                "sites": ["R"]
            }
        }
    }))
    .unwrap();
    let parameters = builder.make_parameters().expect("valid test configuration");
    parameters.validate_channels().unwrap();
    let peptides = parameters.peptides_from_tsv("sequence\nPEPTIDER\n");
    let db = parameters.build_from_peptides(peptides);
    let light = db
        .peptides
        .iter()
        .position(|peptide| peptide.label_channel_str() == Some("light"))
        .unwrap();
    let feature = Feature {
        peptide_idx: crate::database::PeptideIx(light as u32),
        peptide_q: 0.0,
        label: 1,
        aligned_rt: 0.5,
        ims: 1.0,
        calcmass: db.peptides[light].monoisotopic,
        charge: 2,
        ..Feature::default()
    };

    let map = build_feature_map(LfqSettings::default(), (2, 2), &[feature], &db);
    let seeded = map
        .ranges
        .iter()
        .filter(|range| !range.decoy && range.isotope == 0)
        .map(|range| range.peptide)
        .collect::<std::collections::HashSet<_>>();
    assert_eq!(seeded.len(), 2);
}

#[test]
fn shared_light_variable_channel_seeds_every_heavy_site_pattern() {
    let builder: Builder = serde_json::from_value(serde_json::json!({
        "generate_decoys": false,
        "max_variable_mods": 2,
        "variable_mods": {
            "Optional-Lys8": {
                "mass": 0.0,
                "channel_offsets": {"light": 0.0, "heavy": 8.014199},
                "sites": ["K"]
            }
        }
    }))
    .unwrap();
    let parameters = builder.make_parameters().expect("valid test configuration");
    parameters.validate_channels().unwrap();
    let peptides = parameters.peptides_from_tsv("sequence\nPEPTIDEKK\n");
    let db = parameters.build_from_peptides(peptides);
    let light = db
        .peptides
        .iter()
        .position(|peptide| peptide.label_channel_str() == Some("light"))
        .unwrap();
    let feature = Feature {
        peptide_idx: crate::database::PeptideIx(light as u32),
        peptide_q: 0.0,
        label: 1,
        aligned_rt: 0.5,
        ims: 1.0,
        calcmass: db.peptides[light].monoisotopic,
        charge: 2,
        ..Feature::default()
    };

    let map = build_feature_map(LfqSettings::default(), (2, 2), &[feature], &db);
    let seeded = map
        .ranges
        .iter()
        .filter(|range| !range.decoy && range.isotope == 0)
        .map(|range| range.peptide)
        .collect::<std::collections::HashSet<_>>();
    assert_eq!(seeded.len(), 4);
}

#[test]
fn gaussian_kernel_is_symmetric_and_normalized() {
    let kernel = gaussian_kernel(0.5, 11);

    assert!((kernel.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    assert!(kernel
        .iter()
        .zip(kernel.iter().rev())
        .all(|(left, right)| (left - right).abs() < 1e-12));
    assert_eq!(
        kernel.iter().copied().max_by(f64::total_cmp),
        Some(kernel[5])
    );
}

#[test]
fn convolution_matches_same_mode_at_signal_boundaries() {
    let convolved = convolve(&[1.0, 2.0, 3.0], &[0.25, 0.5, 0.25]);

    assert_eq!(convolved, vec![1.0, 2.0, 2.0]);
}

fn precursor(rt: f32, mass_lo: f32, mass_hi: f32, mobility: (f32, f32)) -> PrecursorRange {
    PrecursorRange {
        rt,
        mass_lo,
        mass_hi,
        mobility_lo: mobility.0,
        mobility_hi: mobility.1,
        charge: 2,
        isotope: 0,
        peptide: PeptideIx(0),
        file_id: 0,
        decoy: false,
    }
}

#[test]
fn query_filters_by_mass_retention_time_and_mobility() {
    let ranges = vec![
        precursor(10.0, 499.9, 500.1, (0.9, 1.1)),
        precursor(20.0, 499.9, 500.1, (0.9, 1.1)),
        precursor(10.0, 599.9, 600.1, (0.9, 1.1)),
    ];
    let query = Query {
        ranges: &ranges,
        page_lo: 0,
        page_hi: 1,
        bin_size: ranges.len(),
        min_rt: 9.0,
        max_rt: 11.0,
        mass_search_margin: 0.2,
    };

    assert_eq!(query.mass_lookup(500.0).count(), 1);
    assert_eq!(query.mass_mobility_lookup(500.0, 1.0).count(), 1);
    assert_eq!(query.mass_mobility_lookup(500.0, 0.9).count(), 1);
    assert_eq!(query.mass_mobility_lookup(500.0, 1.1).count(), 1);
    assert_eq!(query.mass_mobility_lookup(500.0, 0.899).count(), 0);
    assert_eq!(query.mass_mobility_lookup(500.0, 1.2).count(), 0);
    assert_eq!(query.mass_lookup(700.0).count(), 0);
}

#[test]
fn query_uses_the_configured_mass_range_instead_of_a_fixed_margin() {
    let ranges = vec![precursor(10.0, 499.75, 500.25, (0.9, 1.1))];
    let query = Query {
        ranges: &ranges,
        page_lo: 0,
        page_hi: 1,
        bin_size: ranges.len(),
        min_rt: 9.0,
        max_rt: 11.0,
        mass_search_margin: 0.5,
    };

    assert_eq!(query.mass_lookup(500.2).count(), 1);
    assert_eq!(query.mass_lookup(500.3).count(), 0);
}

#[test]
fn grid_interpolation_conserves_intensity() {
    let entry = precursor(10.0, 499.9, 500.1, (0.9, 1.1));
    let mut grid = Grid::new(&entry, 1.0, [1.0, 0.0, 0.0], 2, 10);

    grid.add_entry(9.1, 0, 0, 100.0);
    grid.add_entry(10.0, 1, 1, 50.0);

    assert!((grid.matrix.row_slice(0).iter().sum::<f64>() - 100.0).abs() < 1e-6);
    assert!((grid.matrix.row_slice(4).iter().sum::<f64>() - 50.0).abs() < 1e-6);
    assert_eq!(grid.reference_file_id, 0);
}

fn traces() -> Traces {
    Traces {
        dot_product: Matrix::new(
            [
                0.0, 1.0, 6.0, 10.0, 6.0, 1.0, 0.0, 0.0, 1.0, 6.0, 10.0, 6.0, 1.0, 0.0,
            ],
            2,
            7,
        ),
        spectral_angle: Matrix::new(
            [
                0.0, 0.4, 0.9, 1.0, 0.9, 0.4, 0.0, 0.0, 0.4, 0.9, 1.0, 0.9, 0.4, 0.0,
            ],
            2,
            7,
        ),
        reference_file_id: 0,
        geometry: GridGeometry::default(),
    }
}

#[test]
fn time_warp_finds_and_applies_a_shifted_trace() {
    let matrix = Matrix::new([0.0, 1.0, 2.0, 1.0, 0.0, 0.0, 0.0, 1.0, 2.0, 1.0], 2, 5);
    let trace = Traces {
        dot_product: matrix.clone(),
        spectral_angle: matrix,
        reference_file_id: 0,
        geometry: GridGeometry::default(),
    };
    let warps = trace.find_time_warps(&trace.dot_product, 2);

    assert_eq!(warps, vec![0, 1]);
    let mut shifted = trace.dot_product.clone();
    Traces::apply_time_warps(&mut shifted, &warps);
    assert_eq!(shifted.row_slice(1), &[0.0, 1.0, 2.0, 1.0, 0.0]);
}

#[test]
fn every_peak_scoring_strategy_prefers_the_centered_matching_peak() {
    let trace = traces();

    for strategy in [
        PeakScoringStrategy::RetentionTime,
        PeakScoringStrategy::SpectralAngle,
        PeakScoringStrategy::Intensity,
        PeakScoringStrategy::Hybrid,
    ] {
        let (scores, spectral) = trace.scores(strategy);
        assert_eq!(
            scores
                .iter()
                .copied()
                .enumerate()
                .max_by(|left, right| left.1.total_cmp(&right.1))
                .unwrap()
                .0,
            3
        );
        assert!(spectral[3] > spectral[2]);
        assert!(scores.iter().all(|score| score.is_finite()));
    }
}

#[test]
fn integration_supports_sum_and_apex_and_rejects_weak_matches() {
    let mut sum_trace = traces();
    // Intensity scoring, so the bins either side of the apex clear the 50%
    // score threshold and the window is wider than one bin. Under the default
    // hybrid scorer they do not, and Sum and Apex integrate the same single
    // bin -- correct, but it would not test Sum against Apex.
    let mut settings = LfqSettings {
        spectral_angle: 0.5,
        integration: IntegrationStrategy::Sum,
        peak_scoring: PeakScoringStrategy::Intensity,
        ..Default::default()
    };
    let (sum_peak, sum_areas) = sum_trace.integrate(&settings).unwrap();

    let mut apex_trace = traces();
    settings.integration = IntegrationStrategy::Apex;
    let (apex_peak, apex_areas) = apex_trace.integrate(&settings).unwrap();

    assert_eq!(sum_peak.rt, 3);
    assert_eq!(apex_peak.rt, 3);
    assert!(sum_areas[0].unwrap() > apex_areas[0].unwrap());
    assert_eq!(apex_areas, vec![Some(10.0), Some(10.0)]);

    let mut weak = traces();
    settings.spectral_angle = 1.1;
    assert!(weak.integrate(&settings).is_none());
}

#[test]
fn summarized_isotope_traces_reward_theoretical_abundance() {
    let entry = precursor(10.0, 499.9, 500.1, (0.9, 1.1));
    let distribution = [0.8, 0.15, 0.05];
    let mut grid = Grid::new(&entry, 1.0, distribution, 1, 21);
    for (isotope, abundance) in distribution.into_iter().enumerate() {
        grid.add_entry(10.0, isotope, 0, abundance * 1000.0);
    }

    let traces = grid.summarize_traces();
    let center = traces.spectral_angle.cols / 2;

    assert!(traces.dot_product[(0, center)] > 0.0);
    assert!(traces.spectral_angle[(0, center)] > 0.99);
    assert!(traces.spectral_angle[(0, 0)] <= traces.spectral_angle[(0, center)]);
}

#[test]
fn file_evidence_exposes_a_weak_signal_despite_a_strong_shared_peak() {
    let mut trace = traces();
    trace.spectral_angle.row_slice_mut(1).fill(0.1);
    for value in trace.dot_product.row_slice_mut(1) {
        *value *= 0.01;
    }
    let (_, areas, evidence) = trace
        .integrate_with_evidence(&LfqSettings::default())
        .unwrap();
    assert!(areas.iter().all(Option::is_some));
    assert!(evidence[0].as_ref().unwrap().score > 0.9);
    assert!(evidence[1].as_ref().unwrap().score < 0.01);
}

#[test]
fn paired_decoy_evidence_searches_its_own_warp_at_the_target_peak() {
    // File 0 of the decoy is flat noise; file 1 has a clean envelope two bins
    // before the target's apex (bin 3). A null target row would get a warp
    // search towards the reference, so the paired decoy row gets one too.
    let decoy = Traces {
        dot_product: Matrix::new(
            [
                0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 6.0, 10.0, 6.0, 1.0, 0.0, 0.0, 0.0,
            ],
            2,
            7,
        ),
        spectral_angle: Matrix::new(
            [
                0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.2, 0.9, 1.0, 0.9, 0.4, 0.0, 0.0, 0.0,
            ],
            2,
            7,
        ),
        reference_file_id: 0,
        geometry: GridGeometry::default(),
    };
    let settings = LfqSettings {
        spectral_angle: 0.5,
        ..Default::default()
    };

    let mut target = traces();
    let (_, _, _, window) = target.integrate_window(&settings).unwrap();
    assert_eq!(window.rt, 3);
    assert_eq!(window.shifts, vec![0, 0]);
    let paired = decoy.clone().paired_evidence(&window, &settings, None);

    let noise = paired[0].as_ref().unwrap();
    assert!(noise.score < 0.05, "{noise:?}");
    let aligned = paired[1].as_ref().unwrap();
    assert_eq!(aligned.rt_shift_bins, -2);
    assert!(aligned.score > 0.5, "{aligned:?}");
    assert_eq!(aligned.extraction_q_value, None);
}

#[test]
fn paired_decoy_row_whose_climb_fails_keeps_its_warp_search() {
    // File 0 has no isotope-consistent signal, so a seeded climb fails; the
    // decoy row must fall back to its warp search, as a target row does.
    let decoy = Traces {
        dot_product: Matrix::new([0.1; 14], 2, 7),
        spectral_angle: Matrix::new([0.2; 14], 2, 7),
        reference_file_id: 0,
        geometry: GridGeometry::default(),
    };
    let settings = LfqSettings {
        spectral_angle: 0.5,
        ..Default::default()
    };
    let (_, _, _, window) = traces().integrate_window(&settings).unwrap();
    let unseeded = decoy.clone().paired_evidence(&window, &settings, None);
    for seed in [0, 6] {
        let seeded = decoy
            .clone()
            .paired_evidence(&window, &settings, Some(&[Some(seed), None]));
        assert_eq!(
            seeded[0].as_ref().unwrap().rt_shift_bins,
            unseeded[0].as_ref().unwrap().rt_shift_bins
        );
    }
}

#[test]
fn file_evidence_does_not_invent_a_score_for_a_missing_trace() {
    let mut trace = traces();
    trace.dot_product.row_slice_mut(1).fill(0.0);
    let (_, areas, evidence) = trace
        .integrate_with_evidence(&LfqSettings::default())
        .unwrap();
    assert!(areas[1].is_none());
    assert!(evidence[1].is_none());
}

#[test]
fn strict_ms2_evidence_requires_both_psm_and_peptide_acceptance() {
    let builder: Builder =
        serde_json::from_value(serde_json::json!({"generate_decoys": false})).unwrap();
    let parameters = builder.make_parameters().expect("valid test configuration");
    let peptides = parameters.peptides_from_tsv("sequence\nPEPTIDE\n");
    let db = parameters.build_from_peptides(peptides);
    let features = [0.001, 0.5, f32::NAN]
        .into_iter()
        .enumerate()
        .map(|(file_id, spectrum_q)| Feature {
            peptide_idx: PeptideIx(0),
            peptide_q: 0.001,
            spectrum_q,
            label: 1,
            file_id,
            aligned_rt: 0.5,
            charge: 2,
            ..Default::default()
        })
        .collect::<Vec<_>>();
    let map = build_feature_map(LfqSettings::default(), (2, 2), &features, &db);
    let id = PrecursorId::Combined(PeptideIx(0));
    assert!(map.ms2_confirmed.contains(&(id, 1)));
    assert!(map.ms2_confirmed_strict.contains(&(id, 0)));
    assert!(!map.ms2_confirmed_strict.contains(&(id, 1)));
    assert!(!map.ms2_confirmed_strict.contains(&(id, 2)));
}

fn identity_alignment(file_id: usize) -> Alignment {
    Alignment {
        file_id,
        max_rt: 1.0,
        slope: 1.0,
        intercept: 0.0,
        knots: Vec::new(),
    }
}

/// Synthesize MS1 spectra with an identical isotope envelope eluting at the
/// given `(file_id, rt)` apexes.
fn eluting_ms1_spectra(
    map: &FeatureMap,
    db: &IndexedDatabase,
    apexes: &[(usize, f32)],
) -> Vec<ProcessedSpectrum> {
    let composition = db.peptides[0]
        .sequence
        .iter()
        .map(|r| composition(*r))
        .sum::<Composition>();
    let dist = crate::isotopes::peptide_isotopes(composition.carbon, composition.sulfur);
    let mut masses = (0..N_ISOTOPES)
        .map(|isotope| {
            let range = map
                .ranges
                .iter()
                .find(|range| !range.decoy && range.isotope == isotope)
                .unwrap();
            (isotope, (range.mass_lo + range.mass_hi) / 2.0)
        })
        .collect::<Vec<_>>();
    masses.sort_by(|a, b| a.1.total_cmp(&b.1));

    let rt_tol = map.settings.rt_tolerance();
    apexes
        .iter()
        .flat_map(|&(file_id, anchor)| {
            let masses = masses.clone();
            (-40..=40).map(move |step| {
                let rt = anchor + step as f32 * rt_tol / 50.0;
                let apex = (-0.5 * (step as f32 / 10.0).powi(2)).exp() * 1000.0;
                ProcessedSpectrum {
                    level: 1,
                    file_id,
                    scan_start_time: rt,
                    masses: masses.iter().map(|(_, mass)| *mass).collect(),
                    intensities: masses
                        .iter()
                        // Slightly off the theoretical envelope: a perfect
                        // match rounds the spectral similarity above 1.0
                        .map(|(isotope, _)| dist[*isotope] * apex * (1.0 - 0.05 * *isotope as f32))
                        .collect(),
                    ..Default::default()
                }
            })
        })
        .collect()
}

#[test]
fn disabling_mbr_quantifies_each_file_against_its_own_anchor() {
    let builder: Builder =
        serde_json::from_value(serde_json::json!({"generate_decoys": false})).unwrap();
    let parameters = builder.make_parameters().expect("valid test configuration");
    let peptides = parameters.peptides_from_tsv("sequence\nPEPTIDE\n");
    let db = parameters.build_from_peptides(peptides);
    let features = [(0, 0.2), (1, 0.6)].map(|(file_id, aligned_rt)| Feature {
        peptide_idx: PeptideIx(0),
        peptide_q: 0.0,
        spectrum_q: 0.0,
        label: 1,
        file_id,
        aligned_rt,
        charge: 2,
        ..Feature::default()
    });
    let settings = LfqSettings {
        mbr: false,
        ..LfqSettings::default()
    };
    let map = build_feature_map(settings, (2, 2), &features, &db);
    let spectra = eluting_ms1_spectra(&map, &db, &[(0, 0.2), (1, 0.6)]);
    let alignments = [identity_alignment(0), identity_alignment(1)];

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let key = (PrecursorId::Combined(PeptideIx(0)), false);
    let first = pool.install(|| map.quantify(&db, &spectra, &alignments));
    let peak = &first[&key];
    let areas = peak
        .intensities
        .iter()
        .map(|area| area.expect("each identified file has a quantified peak"))
        .collect::<Vec<_>>();
    assert!(
        (areas[0] - areas[1]).abs() <= areas[0] * 1e-4,
        "identical files quantified differently: {areas:?}"
    );
    assert_eq!(peak.ms2_confirmed, vec![true, true]);
    for evidence in &peak.file_evidence {
        let evidence = evidence.as_ref().unwrap();
        assert!(!evidence.transfer_candidate);
        assert_eq!(evidence.rt_shift_bins, 0);
    }

    for _ in 0..20 {
        let repeat = pool.install(|| map.quantify(&db, &spectra, &alignments));
        let repeat = &repeat[&key];
        assert_eq!(repeat.intensities, peak.intensities);
        assert_eq!(repeat.peak.score.to_bits(), peak.peak.score.to_bits());
        assert_eq!(repeat.peak.rt, peak.peak.rt);
    }
}

#[test]
fn mbr_traces_one_anchor_across_files_deterministically() {
    let builder: Builder =
        serde_json::from_value(serde_json::json!({"generate_decoys": false})).unwrap();
    let parameters = builder.make_parameters().expect("valid test configuration");
    let peptides = parameters.peptides_from_tsv("sequence\nPEPTIDE\n");
    let db = parameters.build_from_peptides(peptides);
    let feature = Feature {
        peptide_idx: PeptideIx(0),
        peptide_q: 0.0,
        spectrum_q: 0.0,
        label: 1,
        file_id: 0,
        aligned_rt: 0.4,
        charge: 2,
        ..Feature::default()
    };
    let map = build_feature_map(LfqSettings::default(), (2, 2), &[feature], &db);
    let spectra = eluting_ms1_spectra(&map, &db, &[(0, 0.4), (1, 0.4), (2, 0.4)]);
    let alignments = [0, 1, 2].map(identity_alignment);

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let key = (PrecursorId::Combined(PeptideIx(0)), false);
    let first = pool.install(|| map.quantify(&db, &spectra, &alignments));
    let peak = &first[&key];
    let reference = peak.intensities[0].unwrap();
    assert!(peak
        .intensities
        .iter()
        .all(|area| (area.unwrap() - reference).abs() <= reference * 1e-4));
    assert_eq!(peak.ms2_confirmed, vec![true, false, false]);
    let transfers = peak
        .file_evidence
        .iter()
        .map(|evidence| evidence.as_ref().unwrap().transfer_candidate)
        .collect::<Vec<_>>();
    assert_eq!(transfers, vec![false, true, true]);
    // The paired decoy is evaluated in every file of the target's grid.
    assert_eq!(peak.paired_decoy_evidence.len(), 3);

    let extraction_q = |mut peaks: HashMap<_, QuantifiedPeak, fnv::FnvBuildHasher>| {
        crate::fdr::extraction_q_values(&mut peaks);
        peaks[&key]
            .file_evidence
            .iter()
            .map(|evidence| {
                let q = evidence.as_ref().unwrap().extraction_q_value;
                q.expect("every target row with a signal has a q-value")
                    .to_bits()
            })
            .collect::<Vec<_>>()
    };
    let q_values = extraction_q(first.clone());
    for _ in 0..20 {
        let repeat = pool.install(|| map.quantify(&db, &spectra, &alignments));
        assert_eq!(extraction_q(repeat.clone()), q_values);
        let repeat = &repeat[&key];
        assert_eq!(repeat.intensities, peak.intensities);
        assert_eq!(repeat.peak.score.to_bits(), peak.peak.score.to_bits());
    }
}

#[test]
fn apex_climb_crosses_small_dips_but_not_valleys() {
    // Rising edge, a shallow dip, the true apex, then a valley and a taller
    // neighbouring peak that must not be reached.
    let trace = [0.0, 2.0, 5.0, 4.0, 9.0, 6.0, 1.0, 0.0, 20.0, 5.0];
    assert_eq!(climb_to_apex(&trace, 1), Some(4));
    assert_eq!(climb_to_apex(&trace, 5), Some(4));
    // A seed on empty signal snaps to the nearest non-zero bin (bin 6 here,
    // on the tail of the first peak) and climbs from there.
    assert_eq!(climb_to_apex(&trace, 7), Some(4));
    assert_eq!(climb_to_apex(&[0.0; 30], 15), None);
}

#[test]
fn peak_bounds_stop_at_valleys_and_the_height_fraction() {
    let trace = [3.0, 2.5, 2.2, 6.0, 10.0, 7.0, 4.0, 1.5, 0.5];
    // Left stops before the valley (bin 1 rises again), right at 20% of the
    // apex. Both bounds are inclusive: the last bin named is inside the peak.
    assert_eq!(peak_bounds(&trace, 4, 0.2), (2, 6));
    assert_eq!(peak_bounds(&trace, 4, 0.5), (3, 5));
}

#[test]
fn half_maximum_width_interpolates_crossings() {
    let trace = [0.0, 5.0, 10.0, 5.0, 0.0];
    assert!((half_maximum_width(&trace, 2).unwrap() - 2.0).abs() < 1e-9);
    assert!(half_maximum_width(&[1.0, 2.0, 3.0], 2).is_none());
}

#[test]
fn apex_mode_integrates_around_each_files_own_apex() {
    // File 0 was identified on the rising edge (bin 2) of a peak whose apex
    // is at bin 4; file 1 has the same peak one bin later and no ID.
    let mut trace = Traces {
        dot_product: Matrix::new(
            [
                0.0, 1.0, 4.0, 8.0, 10.0, 8.0, 4.0, 1.0, 0.0, //
                0.0, 0.0, 1.0, 4.0, 8.0, 10.0, 8.0, 4.0, 1.0,
            ],
            2,
            9,
        ),
        spectral_angle: Matrix::new([1.0; 18], 2, 9),
        reference_file_id: 0,
        geometry: GridGeometry {
            rt_min: 0.0,
            rt_step: 1.0,
        },
    };
    let settings = LfqSettings::default();
    let (peak, _, evidence, window) = trace.pick(&settings, Some(&[Some(2), None])).unwrap();
    assert_eq!(peak.rt, 4);
    assert_eq!(window.shifts, vec![0, 1]);
    // `right` is the last bin inside the window, not one past it.
    assert_eq!((window.left, window.right), (3, 5));
    let file0 = evidence[0].as_ref().unwrap();
    assert_eq!(file0.apex_rt, 4.0);
    assert_eq!(evidence[1].as_ref().unwrap().apex_rt, 5.0);
}

// Ported from upstream Sage (63f10e7, 75a5300). Upstream keeps these inline in
// `src/lfq.rs`; sage-plus keeps unit tests out of production source.

fn flat_traces(rows: Vec<Vec<f64>>) -> Traces {
    let n = rows.len();
    let cols = rows[0].len();
    Traces {
        dot_product: Matrix::new(rows.into_iter().flatten().collect::<Vec<_>>(), n, cols),
        spectral_angle: Matrix::new(vec![1.0; n * cols], n, cols),
        reference_file_id: 0,
        geometry: GridGeometry::default(),
    }
}

fn intensity_settings() -> LfqSettings {
    LfqSettings {
        peak_scoring: PeakScoringStrategy::Intensity,
        ..Default::default()
    }
}

#[test]
fn lfq_perfect_isotopes_finite() {
    for carbon in 20..100 {
        let dist = crate::isotopes::peptide_isotopes(carbon, 1);
        let e = PrecursorRange {
            rt: 0.5,
            mass_lo: 0.0,
            mass_hi: 0.0,
            mobility_lo: 0.0,
            mobility_hi: 0.0,
            charge: 2,
            isotope: 0,
            peptide: PeptideIx(0),
            file_id: 0,
            decoy: false,
        };
        let mut grid = Grid::new(&e, 0.005, dist, 1, 100);
        for (i, intensity) in dist.iter().enumerate() {
            grid.add_entry(0.5, i, 0, *intensity * 1000.0);
        }
        let mut trace = grid.summarize_traces();
        assert!(trace.integrate(&LfqSettings::default()).is_some());
        assert!(
            trace
                .spectral_angle
                .row_slice(0)
                .iter()
                .all(|x| x.is_finite()),
            "NaN spectral angle for carbon={carbon}, distribution={dist:?}"
        );
    }
}

#[test]
fn empty_reference_preserves_other_runs() {
    let mut signal = vec![0.0; 100];
    signal[50] = 100.0;
    let mut t = flat_traces(vec![vec![0.0; 100], signal]);
    assert_eq!(t.find_time_warps(&t.dot_product, 75), vec![0, 0]);
    let (_, areas) = t
        .integrate(&intensity_settings())
        .expect("signal in the non-reference run");
    assert_eq!(areas, vec![None, Some(100.0)]);
}

#[test]
fn informative_reference_still_aligns_shifted_peaks() {
    let mut reference = vec![0.0; 100];
    let mut shifted = reference.clone();
    reference[50] = 100.0;
    shifted[60] = 100.0;
    let mut t = flat_traces(vec![reference, shifted, vec![0.0; 100]]);
    assert_eq!(t.find_time_warps(&t.dot_product, 75), vec![0, 10, 0]);
    assert_eq!(
        t.integrate(&intensity_settings()).unwrap().1,
        vec![Some(100.0), Some(100.0), None]
    );
}

#[test]
fn tied_correlations_prefer_smallest_shift() {
    let mut reference = vec![0.0; 100];
    let mut plateau = reference.clone();
    reference[50] = 100.0;
    plateau[48..=52].fill(100.0);
    let t = flat_traces(vec![reference, plateau]);
    assert_eq!(t.find_time_warps(&t.dot_product, 75), vec![0, 0]);
}

#[test]
fn mirrored_peaks_exclude_failing_boundary_bins() {
    for tail in [49, 51] {
        for spectral_failure in [false, true] {
            let mut row = vec![0.0; 100];
            row[50] = 100.0;
            row[tail] = if spectral_failure { 40.0 } else { 10.0 };
            let mut t = flat_traces(vec![row]);
            if spectral_failure {
                t.spectral_angle[(0, tail)] = 0.0;
            }
            assert_eq!(
                t.integrate(&intensity_settings()).unwrap().1,
                vec![Some(100.0)]
            );
        }
    }
}

#[test]
fn integration_includes_passing_bins_at_both_grid_edges() {
    for (apex, neighbor) in [(0, 1), (1, 0), (98, 99), (99, 98)] {
        let mut row = vec![0.0; 100];
        row[apex] = 100.0;
        row[neighbor] = 40.0;
        let mut t = flat_traces(vec![row]);
        assert_eq!(
            t.integrate(&intensity_settings()).unwrap().1,
            vec![Some(140.0)]
        );
    }
}

/// Quantify one PEPTIDE precursor (charge 2, file 0, RT 0.2) of mobility
/// `precursor_ims` against MS1 spectra whose every peak has mobility 1.0.
fn quantified_with_ms1_mobility(precursor_ims: f32) -> bool {
    let builder: Builder =
        serde_json::from_value(serde_json::json!({"generate_decoys": false})).unwrap();
    let parameters = builder.make_parameters().expect("valid test configuration");
    let peptides = parameters.peptides_from_tsv("sequence\nPEPTIDE\n");
    let db = parameters.build_from_peptides(peptides);
    let features = [Feature {
        peptide_idx: PeptideIx(0),
        peptide_q: 0.0,
        spectrum_q: 0.0,
        label: 1,
        file_id: 0,
        aligned_rt: 0.2,
        charge: 2,
        ims: precursor_ims,
        ..Feature::default()
    }];
    let settings = LfqSettings {
        mbr: false,
        ..LfqSettings::default()
    };
    let map = build_feature_map(settings, (2, 2), &features, &db);
    let mut spectra = eluting_ms1_spectra(&map, &db, &[(0, 0.2)]);
    for spectrum in &mut spectra {
        spectrum.mobilities = vec![1.0; spectrum.masses.len()];
    }
    let quantified = map.quantify(&db, &spectra, &[identity_alignment(0)]);
    quantified
        .get(&(PrecursorId::Combined(PeptideIx(0)), false))
        .is_some_and(|peak| peak.intensities[0].is_some_and(|area| area > 0.0))
}

/// msconvert timsTOF mzML: MS1 spectra carry mobility, but a precursor whose
/// mobility was not read is 0. It must be traced by mass alone, not looked
/// for at mobility 0 (which quantified nothing at all on a real file).
#[test]
fn a_precursor_of_unknown_mobility_is_quantified_from_ms1_spectra_with_mobility() {
    assert!(quantified_with_ms1_mobility(0.0));
}

/// A known precursor mobility still selects MS1 peaks by mobility.
#[test]
fn a_known_precursor_mobility_selects_ms1_peaks_by_mobility() {
    assert!(quantified_with_ms1_mobility(1.0));
    assert!(!quantified_with_ms1_mobility(0.5));
}

/// MS1 peaks 14 ppm off are outside the fixed window; a window centered on the
/// file's error quantifies them as if they were on their theoretical mass.
#[test]
fn a_centered_window_finds_peaks_a_fixed_one_misses() {
    let builder: Builder =
        serde_json::from_value(serde_json::json!({"generate_decoys": false})).unwrap();
    let parameters = builder.make_parameters().expect("valid test configuration");
    let peptides = parameters.peptides_from_tsv("sequence\nPEPTIDE\n");
    let db = parameters.build_from_peptides(peptides);
    let feature = Feature {
        peptide_idx: PeptideIx(0),
        label: 1,
        aligned_rt: 0.5,
        charge: 2,
        ..Feature::default()
    };
    let key = (PrecursorId::Combined(PeptideIx(0)), false);
    let alignments = [identity_alignment(0)];
    let area = |ppm_window: PpmWindow, shift: f32| {
        let settings = LfqSettings {
            ppm_window,
            ..LfqSettings::default()
        };
        let map = build_feature_map(settings, (2, 2), std::slice::from_ref(&feature), &db);
        let mut spectra = eluting_ms1_spectra(&map, &db, &[(0, 0.5)]);
        for mass in spectra.iter_mut().flat_map(|s| s.masses.iter_mut()) {
            *mass *= 1.0 + shift * 1e-6;
        }
        let mut errors = (0..300)
            .map(|i| (300.0 + i as f32, 14.0 + (i % 3) as f32 * 0.1 - 0.1))
            .collect::<Vec<_>>();
        let window = match ppm_window {
            PpmWindow::Fixed => FileWindow::fixed(5.0),
            _ => FileWindow::fit(&mut errors, &settings),
        };
        map.quantify_in(&db, &spectra, &alignments, &[window])
            .get(&key)
            .and_then(|quantified| quantified.intensities[0])
    };
    let expected = area(PpmWindow::Fixed, 0.0).unwrap();
    assert_eq!(area(PpmWindow::Fixed, 14.0), None);
    for ppm_window in [PpmWindow::Centered, PpmWindow::Adaptive] {
        let found = area(ppm_window, 14.0).unwrap();
        assert!((found / expected - 1.0).abs() < 1e-3, "{found} {expected}");
        // The windows are built wide for `adaptive`; the file's is 3 ppm here.
        assert_eq!(area(ppm_window, 20.0), None, "{ppm_window:?}");
    }
}
