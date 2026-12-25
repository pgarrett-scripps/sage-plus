use super::{resolve_batch_size, resolve_threads, Input, OutputFilter, PtmLocalizationSettings};
use sage_cloudpath::vendor::VendorConfig;
use sage_core::diagnostic::{default_ions, DiagnosticIonsConfig};
use sage_core::{
    database::EnzymeBuilder,
    enzyme::EnzymeParameters,
    ml::retention_alignment::AlignmentMethod,
    ml::retention_model::{RetentionTimeFeatureSet, RetentionTimeSettings},
    spectral_library::{SpectralLibraryFormat, SpectralLibrarySettings, SpectralLibraryStrategy},
};

#[test]
fn invalid_numeric_settings_fail_logical_validation() {
    let fixture = serde_json::json!({
        "database": {
            "fasta": "missing.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "mzml_paths": ["missing.mzML"],
        "precursor_tol": {"ppm": [-10, 10]},
        "fragment_tol": {"ppm": [-20, 20]}
    });
    for (key, value) in [
        ("precursor_tol", serde_json::json!({"pct": [-1, 1]})),
        ("fragment_tol", serde_json::json!({"ppm": [20, -20]})),
        ("precursor_charge", serde_json::json!([0, 3])),
        ("max_fragment_charge", serde_json::json!(0)),
        ("min_peaks", serde_json::json!(151)),
        ("max_peaks", serde_json::json!(14)),
        ("protein_grouping_peptide_fdr", serde_json::json!(1.1)),
        ("retention_time_model", serde_json::json!({"folds": 1})),
        (
            "ion_mobility_model",
            serde_json::json!({"ptm_regularization": -1}),
        ),
    ] {
        let mut config = fixture.clone();
        config[key] = value;
        let input: Input = serde_json::from_value(config).unwrap();
        assert!(input.validate().is_err(), "accepted invalid {key}");
    }
    let mut input: Input = serde_json::from_value(fixture).unwrap();
    input.precursor_tol = sage_core::mass::Tolerance::Ppm(1.0, 10.0);
    assert!(
        input.validate().is_ok(),
        "valid asymmetric tolerance rejected"
    );
    input.precursor_tol = sage_core::mass::Tolerance::Ppm(f32::NAN, 10.0);
    assert!(input.validate().is_err());
}

#[test]
fn deserialize_enriched_retention_time_settings() -> Result<(), serde_json::Error> {
    let settings: RetentionTimeSettings = serde_json::from_value(serde_json::json!({
        "features": "additive_ptm",
        "folds": 5,
        "seed": 7,
        "ptm_regularization": 12.5
    }))?;

    assert_eq!(settings.features, RetentionTimeFeatureSet::AdditivePtm);
    assert_eq!(settings.folds, 5);
    assert_eq!(settings.seed, 7);
    assert_eq!(settings.ptm_regularization, 12.5);
    Ok(())
}

#[test]
fn deserialize_ptm_localization_settings() -> Result<(), serde_json::Error> {
    let configured: PtmLocalizationSettings = serde_json::from_value(serde_json::json!({
        "enabled": true,
        "psm_q_value": 0.025,
        "localization_q_value": 0.05
    }))?;
    assert!(configured.enabled);
    assert_eq!(configured.psm_q_value, 0.025);
    assert_eq!(configured.localization_q_value, 0.05);

    let partial: PtmLocalizationSettings =
        serde_json::from_value(serde_json::json!({ "enabled": true }))?;
    assert!(partial.enabled);
    assert_eq!(partial.psm_q_value, 0.01);
    assert_eq!(partial.localization_q_value, 0.01);

    let legacy_name: PtmLocalizationSettings =
        serde_json::from_value(serde_json::json!({ "q_value": 0.02 }))?;
    assert_eq!(legacy_name.psm_q_value, 0.02);
    Ok(())
}

#[test]
fn deserialize_spectral_library_settings() -> Result<(), serde_json::Error> {
    let configured: SpectralLibrarySettings = serde_json::from_value(serde_json::json!({
        "enabled": true,
        "strategy": "consensus",
        "max_fragments": 12,
        "min_consensus_psms": 2,
        "min_fragment_frequency": 0.6,
        "formats": ["sage_parquet", "mzspeclib"]
    }))?;
    assert!(configured.enabled);
    assert_eq!(configured.psm_q_value, 0.01);
    assert_eq!(configured.peptide_q_value, 0.01);
    assert_eq!(configured.strategy, SpectralLibraryStrategy::Consensus);
    assert_eq!(configured.max_fragments, 12);
    assert_eq!(configured.min_consensus_psms, 2);
    assert_eq!(configured.min_fragment_frequency, 0.6);
    assert_eq!(
        configured.formats,
        vec![
            SpectralLibraryFormat::SageParquet,
            SpectralLibraryFormat::MzSpecLib
        ]
    );
    Ok(())
}

#[test]
fn spectral_library_settings_are_validated() {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "mzml_paths": ["test.mzML"],
        "spectral_library": { "enabled": true, "max_fragments": 0 }
    }))
    .unwrap();
    let error = input.validate().unwrap_err().to_string();
    assert!(error.contains("spectral_library.max_fragments"));
}

#[test]
fn deisotope_boolean_uses_scored_defaults() {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "mzml_paths": ["test.mzML"],
        "deisotope": true
    }))
    .unwrap();
    let settings = input.deisotope.unwrap().resolve();

    assert!(settings.enabled);
    assert_eq!(settings, sage_core::spectrum::DeisotopeSettings::default());
}

#[test]
fn deisotope_object_uses_scored_defaults_and_overrides() {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "mzml_paths": ["test.mzML"],
        "deisotope": {
            "enabled": true,
            "ppm_tolerance": 7.5,
            "max_envelope_peaks": 3,
            "min_score": 0.6
        }
    }))
    .unwrap();
    let settings = input.deisotope.unwrap().resolve();

    assert_eq!(settings.ppm_tolerance, 7.5);
    assert_eq!(settings.max_envelope_peaks, 3);
    assert_eq!(settings.min_score, 0.6);
}

#[test]
fn deisotope_settings_are_validated() {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "mzml_paths": ["test.mzML"],
        "deisotope": {
            "min_envelope_peaks": 4,
            "max_envelope_peaks": 3
        }
    }))
    .unwrap();

    let error = input.validate().unwrap_err().to_string();
    assert!(error.contains("min_envelope_peaks"));
}

fn base_search_space(mut value: serde_json::Value) -> Input {
    let database = value.as_object_mut().unwrap();
    database
        .entry("static_mods")
        .or_insert(serde_json::json!({}));
    database
        .entry("ion_kinds")
        .or_insert(serde_json::json!(["b", "y"]));
    if database.contains_key("fasta") {
        database.entry("enzyme").or_insert(serde_json::json!({
            "cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false
        }));
    }
    serde_json::from_value(serde_json::json!({
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "mzml_paths": ["test.mzML"],
        "database": value
    }))
    .unwrap()
}

#[test]
fn database_is_required() {
    let database = base_search_space(serde_json::json!({ "fasta": "test.fasta" }));
    assert!(database.validate().is_ok());

    let neither: Input = serde_json::from_value(serde_json::json!({
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "mzml_paths": ["test.mzML"]
    }))
    .unwrap();
    assert!(neither
        .validate()
        .unwrap_err()
        .to_string()
        .contains("database"));
}

#[test]
fn modification_channel_offsets_are_validated_before_search() {
    let valid = base_search_space(serde_json::json!({
        "fasta": "test.fasta",
        "static_mods": {
            "Arg10": {
                "mass": 0.0,
                "channel_offsets": {"light": 0.0, "heavy": 10.008269},
                "sites": ["R"]
            }
        }
    }));
    assert!(valid.validate().is_ok());

    let invalid = base_search_space(serde_json::json!({
        "fasta": "test.fasta",
        "static_mods": {
            "Arg10": {
                "mass": 0.0,
                "channel_offsets": {"light": 0.0, "heavy": 10.008269},
                "sites": ["R"]
            }
        },
        "variable_mods": {
            "Lys": {
                "mass": 0.0,
                "channel_offsets": {"light": 0.0, "medium": 4.025107, "heavy": 8.014199},
                "sites": ["K"]
            }
        }
    }));
    assert!(invalid
        .validate()
        .unwrap_err()
        .to_string()
        .contains("same channel names"));
}

#[test]
fn output_filter_defaults_and_deserializes() -> Result<(), serde_json::Error> {
    let default: OutputFilter = serde_json::from_value(serde_json::json!({}))?;
    assert_eq!(default.psm_q_value, 0.1);

    let configured: OutputFilter =
        serde_json::from_value(serde_json::json!({ "psm_q_value": 0.025 }))?;
    assert_eq!(configured.psm_q_value, 0.025);
    Ok(())
}

#[test]
fn output_filter_q_value_must_be_a_probability() {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "mzml_paths": ["test.mzML"],
        "output_filter": { "psm_q_value": 1.1 }
    }))
    .unwrap();

    let error = input.validate().unwrap_err().to_string();
    assert!(error.contains("output_filter.psm_q_value"));
}

#[test]
fn lfq_numeric_settings_are_validated_before_search() {
    for (setting, value) in [
        ("ppm_tolerance", -1.0),
        ("rt_pct_tolerance", 0.0),
        ("mobility_pct_tolerance", -0.5),
        ("spectral_angle", 1.1),
        ("peptide_q_value", -0.1),
    ] {
        let input: Input = serde_json::from_value(serde_json::json!({
            "database": {
                "fasta": "test.fasta",
                "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
                "static_mods": {},
                "ion_kinds": ["b", "y"]
            },
            "precursor_tol": { "ppm": [-10, 10] },
            "fragment_tol": { "ppm": [-10, 10] },
            "mzml_paths": ["test.mzML"],
            "quant": {
                "lfq": true,
                "lfq_settings": { (setting): value }
            }
        }))
        .unwrap();

        let error = input.validate().unwrap_err().to_string();
        assert!(error.contains(&format!("lfq_settings.{setting}")));
    }
}

#[test]
fn deserialize_enzyme_builder() -> Result<(), serde_json::Error> {
    let a: EnzymeBuilder = serde_json::from_value(serde_json::json!({
        "cleave_at": "KR",
    }))?;
    let b: EnzymeBuilder = serde_json::from_value(serde_json::json!({
        "cleave_at": "KR",
        "restrict": "P",
    }))?;
    let c: EnzymeBuilder = serde_json::from_value(serde_json::json!({
        "cleave_at": "KR",
        "restrict": "",
    }))?;

    let a: EnzymeParameters = a.into();
    let b: EnzymeParameters = b.into();
    let c: EnzymeParameters = c.into();

    assert_eq!(a.enzyme.map(|e| e.skip_suffix), Some([false; 26]));
    {
        let mut expected = [false; 26];
        expected[(b'P' - b'A') as usize] = true;
        assert_eq!(b.enzyme.map(|e| e.skip_suffix), Some(expected));
    }
    assert_eq!(c.enzyme.map(|e| e.skip_suffix), Some([false; 26]));

    Ok(())
}

#[test]
fn deserialize_custom_cleavage_site_path() -> Result<(), serde_json::Error> {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"],
            "fasta": "proteome.fasta",
            "custom_cleavage_sites": "cleavage-sites.tsv"
        },
        "precursor_tol": { "ppm": [-10.0, 10.0] },
        "fragment_tol": { "ppm": [-20.0, 20.0] },
        "mzml_paths": ["input.mzML"]
    }))?;

    assert_eq!(
        input
            .database
            .as_ref()
            .and_then(|database| database.custom_cleavage_sites.as_deref()),
        Some("cleavage-sites.tsv")
    );
    assert!(input.validate().is_ok());
    Ok(())
}

#[test]
fn deserialize_runtime_memory_settings() -> Result<(), serde_json::Error> {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {},
        "precursor_tol": { "ppm": [-10.0, 10.0] },
        "fragment_tol": { "ppm": [-20.0, 20.0] },
        "max_memory_gb": 12.5,
        "min_free_memory_gb": 2.0,
        "batch_size": 1
    }))?;

    assert_eq!(input.max_memory_gb, Some(12.5));
    assert_eq!(input.min_free_memory_gb, Some(2.0));
    assert_eq!(input.batch_size, Some(1));
    assert!(input.memory_limits().unwrap().is_enabled());
    Ok(())
}

#[test]
fn threads_config_parses_and_cli_takes_precedence() -> Result<(), serde_json::Error> {
    let base = serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10.0, 10.0] },
        "fragment_tol": { "ppm": [-20.0, 20.0] },
        "mzml_paths": ["test.mzML"],
    });
    let unset: Input = serde_json::from_value(base.clone())?;
    assert_eq!(unset.threads, None);
    let mut config = base;
    config["threads"] = serde_json::json!(3);
    let input: Input = serde_json::from_value(config)?;
    assert_eq!(input.threads, Some(3));
    assert!(input.validate().is_ok());

    // `--threads` wins; the config applies without it; neither leaves the
    // choice to Rayon (RAYON_NUM_THREADS, then all cores).
    assert_eq!(resolve_threads(Some(8), Some(3)), Some(8));
    assert_eq!(resolve_threads(None, Some(3)), Some(3));
    assert_eq!(resolve_threads(Some(8), None), Some(8));
    assert_eq!(resolve_threads(None, None), None);
    Ok(())
}

#[test]
fn batch_size_must_be_positive() {
    assert!(resolve_batch_size(Some(0)).is_err());
    assert_eq!(resolve_batch_size(Some(3)).unwrap(), 3);
    assert!(resolve_batch_size(None).unwrap() >= 1);
}

#[test]
fn deserialize_nonlinear_retention_time_alignment() -> Result<(), serde_json::Error> {
    let method: AlignmentMethod = serde_json::from_value(serde_json::json!("nonlinear"))?;
    assert_eq!(method, AlignmentMethod::Nonlinear);
    Ok(())
}

#[test]
fn validation_returns_range_errors_instead_of_exiting() {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "isotope_errors": [3, -1],
        "mzml_paths": ["test.mzML"]
    }))
    .unwrap();

    let error = input.validate().unwrap_err().to_string();
    assert!(error.contains("isotope errors"));
}

#[test]
fn predict_rt_default_matches_documentation() {
    let output = std::env::temp_dir().join(format!(
        "sage-cli-predict-rt-default-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let mut input = base_search_space(serde_json::json!({ "fasta": "test.fasta" }));
    input.output_directory = Some(output.to_string_lossy().into_owned());
    input.mzml_paths = Some(vec![concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/LQSRPAAPPAPGPGQLTLR.mzML"
    )
    .into()]);
    let search = input.build().unwrap();
    std::fs::remove_dir_all(output).unwrap();
    assert!(search.predict_rt);

    let docs = include_str!("../../../../../DOCS.md");
    let documented = docs
        .lines()
        .filter(|line| line.contains("predict_rt"))
        .collect::<Vec<_>>();
    assert!(!documented.is_empty());
    for line in documented {
        assert!(!line.contains("default: false"), "{line}");
        assert!(!line.contains("default=false"), "{line}");
    }
}

#[test]
fn bruker_denoise_settings_are_validated() {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "mzml_paths": ["test.d"],
        "bruker_config": { "denoise": { "enabled": true, "halo_peak_fraction": 2.0 } }
    }))
    .unwrap();
    let error = input.validate().unwrap_err().to_string();
    assert!(error.contains("bruker_config.denoise"), "{error}");

    let input: Result<Input, _> = serde_json::from_value(serde_json::json!({
        "bruker_config": { "denoise": { "enabled": true, "halo_fraction": 0.2 } }
    }));
    assert!(input.is_err());
}

fn build_lqsr(dia: Option<serde_json::Value>, name: &str) -> super::Search {
    build_lqsr_with(dia.map(|dia| ("dia", dia)), name)
}

/// The LQSR search, with `extra` set as one more configuration key.
fn build_lqsr_with(extra: Option<(&str, serde_json::Value)>, name: &str) -> super::Search {
    let output = std::env::temp_dir().join(format!(
        "sage-cli-dia-{name}-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let mut config = serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "wide_window": true,
        "chimera": true,
        "output_directory": output.to_string_lossy(),
        "mzml_paths": [concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/LQSRPAAPPAPGPGQLTLR.mzML"
        )]
    });
    if let Some((key, value)) = extra {
        config[key] = value;
    }
    let input: Input = serde_json::from_value(config).unwrap();
    let search = input.build().unwrap();
    std::fs::remove_dir_all(output).unwrap();
    search
}

#[test]
fn dia_defaults_off_and_is_omitted_from_results_json() {
    let search = build_lqsr(None, "off");
    assert!(search.dia.is_off());
    assert!(search.wide_window && search.chimera);
    let json = serde_json::to_value(&search).unwrap();
    assert!(json.get("dia").is_none());
    let explicit = build_lqsr(Some(serde_json::json!({ "mode": "off" })), "off-explicit");
    assert!(serde_json::to_value(&explicit)
        .unwrap()
        .get("dia")
        .is_none());
}

/// `vendor_config` is left out of results.json unless the configuration sets
/// it, so a search that does not use it writes what it wrote before the key.
#[test]
fn vendor_config_is_omitted_unless_set_and_recorded_when_set() {
    let search = build_lqsr_with(None, "vendor-off");
    assert_eq!(search.vendor_config, None);
    assert!(serde_json::to_value(&search)
        .unwrap()
        .get("vendor_config")
        .is_none());
    let explicit = build_lqsr_with(
        Some((
            "vendor_config",
            serde_json::json!({ "peak_picking": false }),
        )),
        "vendor-default",
    );
    assert_eq!(explicit.vendor_config, None);
    let search = build_lqsr_with(
        Some(("vendor_config", serde_json::json!({ "peak_picking": true }))),
        "vendor-on",
    );
    assert_eq!(
        search.vendor_config,
        Some(VendorConfig { peak_picking: true })
    );
    let json = serde_json::to_value(&search).unwrap();
    assert_eq!(json["vendor_config"]["peak_picking"], true);
}

#[test]
fn dia_pseudo_searches_closed_and_is_recorded() {
    let search = build_lqsr(
        Some(serde_json::json!({ "mode": "pseudo", "min_corr": 0.6 })),
        "pseudo",
    );
    assert_eq!(search.dia.mode, sage_dia::DiaMode::Pseudo);
    assert!(!search.wide_window && !search.chimera);
    let json = serde_json::to_value(&search).unwrap();
    assert_eq!(json["dia"]["mode"], "pseudo");
    assert_eq!(json["dia"]["min_corr"], 0.6f32 as f64);
}

#[test]
fn dia_settings_are_validated() {
    let input: Input = serde_json::from_value(serde_json::json!({
        "database": {
            "fasta": "test.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "mzml_paths": ["test.mzML"],
        "dia": { "mode": "pseudo", "min_corr": 1.5 }
    }))
    .unwrap();
    let error = input.validate().unwrap_err().to_string();
    assert!(error.contains("dia.min_corr"));
    assert!(serde_json::from_value::<Input>(serde_json::json!({
        "precursor_tol": { "ppm": [-10, 10] },
        "fragment_tol": { "ppm": [-10, 10] },
        "dia": { "mode": "tiered" }
    }))
    .is_err());
}

#[test]
fn each_logical_constraint_reports_its_own_message() {
    let fixture = serde_json::json!({
        "database": {
            "fasta": "missing.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "mzml_paths": ["missing.mzML"],
        "precursor_tol": {"ppm": [-10, 10]},
        "fragment_tol": {"ppm": [-20, 20]}
    });
    let valid: Input = serde_json::from_value(fixture.clone()).unwrap();
    assert!(valid.validate().is_ok());
    for (key, value, message) in [
        (
            "database",
            serde_json::json!({}),
            "Either `database.fasta` or `database.peptides`",
        ),
        (
            "database",
            serde_json::json!({"peptides": "p.tsv", "custom_cleavage_sites": "c.tsv"}),
            "`database.custom_cleavage_sites` requires `database.fasta`",
        ),
        (
            "mzml_paths",
            serde_json::json!([]),
            "`mzml_paths` must contain at least one",
        ),
        ("isotope_errors", serde_json::json!([3, 1]), "[3, 1]"),
        ("precursor_charge", serde_json::json!([4, 2]), "[4, 2]"),
        ("mass_shift_ppm", serde_json::json!(-1.0), "mass_shift_ppm"),
        (
            "ion_mobility_model",
            serde_json::json!({"min_training_psms": 0}),
            "min_training_psms",
        ),
        (
            "retention_time_model",
            serde_json::json!({"folds": 11}),
            "retention_time_model.folds",
        ),
        ("report_psms", serde_json::json!(0), "report_psms"),
        (
            "ptm_localization",
            serde_json::json!({"psm_q_value": 2.0}),
            "ptm_localization.psm_q_value",
        ),
        (
            "ptm_localization",
            serde_json::json!({"localization_q_value": -0.5}),
            "ptm_localization.localization_q_value",
        ),
        ("max_memory_gb", serde_json::json!(-1.0), ""),
        ("batch_size", serde_json::json!(0), "batch_size"),
        (
            "threads",
            serde_json::json!(0),
            "`threads` must be greater than zero",
        ),
        (
            "precursor_tol",
            serde_json::json!({"pct": [-1, 1]}),
            "percentage precursor tolerances",
        ),
        (
            "fragment_tol",
            serde_json::json!({"da": [0.5, -0.5]}),
            "`fragment_tol` must contain finite ordered bounds",
        ),
    ] {
        let mut config = fixture.clone();
        config[key] = value;
        let input: Input = serde_json::from_value(config).unwrap();
        let error = input
            .validate()
            .expect_err(&format!("accepted invalid {key}"))
            .to_string();
        assert!(error.contains(message), "{key}: {error}");
    }

    // Percentage tolerances remain legal for fragments.
    let mut config = fixture.clone();
    config["fragment_tol"] = serde_json::json!({"pct": [-1, 1]});
    let input: Input = serde_json::from_value(config).unwrap();
    assert!(input.validate().is_ok());

    // A peptide list stands in for a FASTA.
    let mut config = fixture;
    config["database"] = serde_json::json!({
        "peptides": "p.tsv",
        "static_mods": {},
        "ion_kinds": ["b", "y"]
    });
    let input: Input = serde_json::from_value(config).unwrap();
    assert!(input.validate().is_ok());
}

#[test]
fn quant_options_fill_unset_fields_from_defaults() {
    use super::{QuantOptions, QuantSettings, TmtSettings};
    let options: QuantOptions = serde_json::from_value(serde_json::json!({
        "lfq": true,
        "tmt_settings": {"sn": true},
        "lfq_settings": {"ppm_tolerance": 7.5, "mbr": false}
    }))
    .unwrap();
    let settings: QuantSettings = options.into();
    assert!(settings.lfq);
    assert!(settings.tmt.is_none());
    assert_eq!(settings.tmt_settings.level, 3);
    assert!(settings.tmt_settings.sn);
    assert_eq!(settings.lfq_settings.ppm_tolerance, 7.5);
    assert!(!settings.lfq_settings.mbr);
    let lfq_default = sage_core::lfq::LfqSettings::default();
    assert_eq!(
        settings.lfq_settings.rt_pct_tolerance,
        lfq_default.rt_pct_tolerance
    );

    let empty: QuantSettings = QuantOptions::default().into();
    assert!(!empty.lfq);
    let tmt_default = TmtSettings::default();
    assert_eq!(
        (empty.tmt_settings.level, empty.tmt_settings.sn),
        (tmt_default.level, tmt_default.sn)
    );
    assert_eq!((tmt_default.level, tmt_default.sn), (3, false));

    let level_two: TmtSettings =
        serde_json::from_value::<super::TmtOptions>(serde_json::json!({"level": 2}))
            .unwrap()
            .into();
    assert_eq!((level_two.level, level_two.sn), (2, false));
}

#[test]
fn unsupported_enzyme_residues_fail_validation() {
    for (enzyme, expected) in [
        (
            serde_json::json!({"cleave_at": "KRB", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false}),
            "cleave_at",
        ),
        (
            serde_json::json!({"cleave_at": "KR", "restrict": "X", "missed_cleavages": 0, "semi_enzymatic": false}),
            "restrict",
        ),
    ] {
        let input: Input = serde_json::from_value(serde_json::json!({
            "database": {
                "fasta": "test.fasta",
                "enzyme": enzyme,
                "static_mods": {},
                "ion_kinds": ["b", "y"]
            },
            "precursor_tol": { "ppm": [-10, 10] },
            "fragment_tol": { "ppm": [-10, 10] },
            "mzml_paths": ["test.mzML"]
        }))
        .unwrap();
        let error = input.validate().unwrap_err().to_string();
        assert!(error.contains(expected), "{error}");
        assert!(error.contains("unsupported residues"), "{error}");
    }
}

#[test]
fn diagnostic_ions_config() -> anyhow::Result<()> {
    let fixture = serde_json::json!({
        "database": {
            "fasta": "tests/Q99536.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "mzml_paths": ["tests/LQSRPAAPPAPGPGQLTLR.mzML"],
        "precursor_tol": {"ppm": [-10, 10]},
        "fragment_tol": {"ppm": [-20, 20]}
    });
    let parse = |value: Option<serde_json::Value>| {
        let mut config = fixture.clone();
        if let Some(value) = value {
            config["diagnostic_ions"] = value;
        }
        serde_json::from_value::<Input>(config).unwrap()
    };
    assert!(parse(None).diagnostic_ions.is_none());
    assert_eq!(
        parse(Some(serde_json::json!(true)))
            .diagnostic_ions
            .and_then(DiagnosticIonsConfig::resolve),
        Some(default_ions())
    );
    assert_eq!(
        parse(Some(serde_json::json!(false)))
            .diagnostic_ions
            .and_then(DiagnosticIonsConfig::resolve),
        None
    );
    let custom = parse(Some(serde_json::json!([
        {"name": "TMT126", "mz": 126.1277, "tolerance": {"da": [-0.005, 0.005]}},
        {"name": "HexNAc", "mz": 204.0867}
    ])));
    custom.validate()?;
    let ions = custom
        .diagnostic_ions
        .and_then(DiagnosticIonsConfig::resolve)
        .unwrap();
    assert_eq!(ions.len(), 2);
    assert_eq!(
        ions[1].tolerance(),
        sage_core::mass::Tolerance::Ppm(-20.0, 20.0)
    );

    for invalid in [
        serde_json::json!([]),
        serde_json::json!([{"name": "", "mz": 204.0867}]),
        serde_json::json!([{"name": "bad", "mz": -1.0}]),
        serde_json::json!([{"name": "bad", "mz": 204.0, "tolerance": {"ppm": [5, 10]}}]),
    ] {
        assert!(
            parse(Some(invalid.clone())).validate().is_err(),
            "{invalid}"
        );
    }
    let unknown_field = serde_json::json!([{"name": "x", "mz": 1.0, "charge": 2}]);
    let mut config = fixture.clone();
    config["diagnostic_ions"] = unknown_field;
    assert!(serde_json::from_value::<Input>(config).is_err());
    Ok(())
}

#[test]
fn immonium_config() -> anyhow::Result<()> {
    let fixture = serde_json::json!({
        "database": {
            "fasta": "tests/Q99536.fasta",
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
            "static_mods": {},
            "ion_kinds": ["b", "y"]
        },
        "mzml_paths": ["tests/LQSRPAAPPAPGPGQLTLR.mzML"],
        "precursor_tol": {"ppm": [-10, 10]},
        "fragment_tol": {"ppm": [-20, 20]}
    });
    let parse = |value: Option<serde_json::Value>, mods: Option<serde_json::Value>| {
        let mut config = fixture.clone();
        if let Some(value) = value {
            config["immonium"] = value;
        }
        if let Some(mods) = mods {
            config["database"]["variable_mods"] = mods;
        }
        serde_json::from_value::<Input>(config)
    };
    let fragment_tol = sage_core::mass::Tolerance::Ppm(-20.0, 20.0);
    let resolve = |input: Input| {
        input
            .immonium
            .and_then(|config| config.resolve(fragment_tol, Vec::new()))
    };

    assert!(parse(None, None)?.immonium.is_none());
    assert!(resolve(parse(Some(false.into()), None)?).is_none());
    // On means rescore on and the residue ions on; no implicit modified ions.
    let on = resolve(parse(Some(true.into()), None)?).unwrap();
    assert!(on.rescore && on.residue_ions);
    assert!(on.modified.is_empty());
    assert_eq!(on.tolerance, fragment_tol);
    let report_only = resolve(parse(Some(serde_json::json!({"rescore": false})), None)?).unwrap();
    assert!(!report_only.rescore);

    // Modified ions come from the modifications.
    let phospho = serde_json::json!({
        "Phospho": {"mass": 79.966331, "sites": ["S", "T", "Y"], "immonium_ions": {"Y": [216.0420]}}
    });
    parse(Some(true.into()), Some(phospho))?.validate()?;
    let acetyl_list = serde_json::json!({
        "Acetyl": {"mass": 42.010565, "sites": ["K"], "immonium_ions": [126.0913]}
    });
    parse(Some(true.into()), Some(acetyl_list))?.validate()?;

    // A key that is not a declared site is rejected with a clear message.
    let bad_key = serde_json::json!({
        "Phospho": {"mass": 79.966331, "sites": ["S", "T"], "immonium_ions": {"Y": [216.0420]}}
    });
    let error = match parse(Some(true.into()), Some(bad_key)) {
        Ok(_) => panic!("a key that is not a declared site must be rejected"),
        Err(error) => error.to_string(),
    };
    assert!(
        error.contains("`Y`") && error.contains("Phospho"),
        "{error}"
    );

    // No ions at all is an error; so is a tolerance without zero error.
    for invalid in [
        serde_json::json!({"residue_ions": false}),
        serde_json::json!({"tolerance": {"ppm": [5, 10]}}),
    ] {
        assert!(
            parse(Some(invalid.clone()), None)?.validate().is_err(),
            "{invalid}"
        );
    }
    // The old keys and unknown keys are rejected.
    for unknown in [
        serde_json::json!({"residues": true}),
        serde_json::json!({"modified": []}),
        serde_json::json!({"loss": "H2O"}),
    ] {
        assert!(parse(Some(unknown.clone()), None).is_err(), "{unknown}");
    }
    Ok(())
}

#[test]
fn search_space_settings_are_required() {
    let complete = serde_json::json!({
        "fasta": "test.fasta",
        "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 2, "semi_enzymatic": false},
        "static_mods": {},
        "ion_kinds": ["b", "y"]
    });
    let validate = |database: serde_json::Value| {
        let input: Input = serde_json::from_value(serde_json::json!({
            "precursor_tol": { "ppm": [-10, 10] },
            "fragment_tol": { "ppm": [-10, 10] },
            "mzml_paths": ["test.mzML"],
            "database": database
        }))
        .unwrap();
        input.validate().err().map(|error| error.to_string())
    };
    assert_eq!(validate(complete.clone()), None);

    for (key, snippet) in [
        ("static_mods", r#""static_mods": {"C": 57.021464}"#),
        ("ion_kinds", r#""ion_kinds": ["b", "y"]"#),
        (
            "enzyme",
            r#""missed_cleavages": 2, "semi_enzymatic": false}"#,
        ),
    ] {
        let mut database = complete.clone();
        database.as_object_mut().unwrap().remove(key);
        let error = validate(database).unwrap();
        assert!(error.contains(&format!("database.{key}")), "{error}");
        assert!(error.contains(snippet), "{error}");
    }
    for field in [
        "cleave_at",
        "restrict",
        "missed_cleavages",
        "semi_enzymatic",
    ] {
        let mut database = complete.clone();
        database["enzyme"].as_object_mut().unwrap().remove(field);
        let error = validate(database).unwrap();
        assert!(
            error.contains(&format!("database.enzyme.{field}")),
            "{error}"
        );
        assert!(!error.contains("database.static_mods"), "{error}");
    }

    // A peptide list is not digested, so it needs no enzyme.
    let mut peptides = complete;
    let object = peptides.as_object_mut().unwrap();
    object.remove("fasta");
    object.remove("enzyme");
    object.insert("peptides".into(), "p.tsv".into());
    assert_eq!(validate(peptides), None);
}

#[test]
fn startup_log_lists_defaults_only_for_unset_settings() {
    let builder: sage_core::database::Builder = serde_json::from_value(serde_json::json!({
        "fasta": "test.fasta",
        "enzyme": {
            "cleave_at": "KR", "restrict": "P", "missed_cleavages": 2,
            "semi_enzymatic": false, "max_len": 30
        },
        "static_mods": {},
        "ion_kinds": ["b", "y"],
        "generate_decoys": false
    }))
    .unwrap();
    let unset = super::UnsetSearchSpace::from(&builder);
    let described = unset.describe(
        &builder.make_parameters().expect("valid test configuration"),
        [
            ("min_peaks", true, "15".into()),
            ("max_peaks", false, "150".into()),
        ],
    );
    for expected in [
        "min_len=5",
        "peptide_min_mass=500",
        "peptide_max_mass=5000",
        "max_variable_mods=2",
        "decoy_tag=\"rev_\"",
        "clip_n_term_met=true",
        "min_peaks=15",
    ] {
        assert!(
            described.iter().any(|item| item == expected),
            "{described:?}"
        );
    }
    for set in ["max_len", "generate_decoys", "max_peaks"] {
        assert!(
            !described.iter().any(|item| item.starts_with(set)),
            "{described:?}"
        );
    }
}

#[test]
fn a_variant_fasta_needs_a_fasta_and_generated_decoys() {
    let input = |database: serde_json::Value| -> Input {
        serde_json::from_value(serde_json::json!({
            "database": database,
            "mzml_paths": ["missing.mzML"],
            "precursor_tol": {"ppm": [-10, 10]},
            "fragment_tol": {"ppm": [-20, 20]}
        }))
        .unwrap()
    };
    let base = serde_json::json!({
        "fasta": "missing.fasta",
        "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
        "static_mods": {},
        "ion_kinds": ["b", "y"],
        "variant_fasta": "variants.fasta"
    });
    assert!(input(base.clone()).validate().is_ok());
    let mut explicit = base.clone();
    explicit["generate_decoys"] = serde_json::json!(true);
    assert!(input(explicit).validate().is_ok());

    // FASTA decoys would leave the variant peptides without decoys of their
    // own, so the class q-value could not be estimated: refused before any
    // spectrum is read.
    let mut fasta_decoys = base.clone();
    fasta_decoys["generate_decoys"] = serde_json::json!(false);
    let error = input(fasta_decoys).validate().unwrap_err().to_string();
    assert!(
        error.contains("`database.variant_fasta` needs generated decoys"),
        "{error}"
    );

    // A peptide list has no proteins for variant proteins to be compared with.
    let mut peptides_only = base;
    peptides_only.as_object_mut().unwrap().remove("fasta");
    peptides_only["peptides"] = serde_json::json!("p.tsv");
    let error = input(peptides_only).validate().unwrap_err().to_string();
    assert!(
        error.contains("`database.variant_fasta` requires `database.fasta`"),
        "{error}"
    );
}

#[test]
fn a_variant_fasta_refuses_an_empty_fasta_path_and_a_peptide_list() {
    let input = |database: serde_json::Value| -> Input {
        serde_json::from_value(serde_json::json!({
            "database": database,
            "mzml_paths": ["missing.mzML"],
            "precursor_tol": {"ppm": [-10, 10]},
            "fragment_tol": {"ppm": [-20, 20]}
        }))
        .unwrap()
    };
    let base = serde_json::json!({
        "fasta": "missing.fasta",
        "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 0, "semi_enzymatic": false},
        "static_mods": {},
        "ion_kinds": ["b", "y"],
        "variant_fasta": "variants.fasta"
    });
    // An empty path skips FASTA loading, so the variant FASTA would never be
    // read: the run would be searched as if the option were unset.
    let mut empty = base.clone();
    empty["fasta"] = serde_json::json!("");
    empty["peptides"] = serde_json::json!("p.tsv");
    let error = input(empty).validate().unwrap_err().to_string();
    assert!(
        error.contains("`database.variant_fasta` requires `database.fasta`"),
        "{error}"
    );
    // A listed peptide gets proteins outside every class, so a variant
    // peptide it repeats would quietly lose its class.
    let mut listed = base;
    listed["peptides"] = serde_json::json!("p.tsv");
    let error = input(listed).validate().unwrap_err().to_string();
    assert!(
        error.contains("`database.variant_fasta` cannot be combined with `database.peptides`"),
        "{error}"
    );
}

#[test]
fn inputs_with_the_same_file_name_are_rejected() {
    // /conditionA/run.mzML and /conditionB/run.mzML would both be written
    // as run.mzML in every output: one sample's rows mixed with another's.
    let output = std::env::temp_dir().join(format!(
        "sage-cli-same-name-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let mut input = base_search_space(serde_json::json!({ "fasta": "test.fasta" }));
    input.output_directory = Some(output.to_string_lossy().into_owned());
    let mut paths = Vec::new();
    for (condition, name) in [
        ("conditionA", "run.mzML"),
        ("conditionB", "run.mzML"),
        ("conditionB", "other.mzML"),
    ] {
        let directory = output.join(condition);
        std::fs::create_dir_all(&directory).unwrap();
        std::fs::write(directory.join(name), "").unwrap();
        paths.push(directory.join(name).to_string_lossy().into_owned());
    }
    input.mzml_paths = Some(paths);
    let error = input.build().err().expect("same file names are an error");
    let _ = std::fs::remove_dir_all(&output);
    let message = format!("{error:#}");
    assert!(message.contains("run.mzML"), "{message}");
    assert!(
        message.contains("conditionA") && message.contains("conditionB"),
        "{message}"
    );
}

/// `ppm_window` is left out of results.json at its default, so a search that
/// does not use it writes what it wrote before the key.
#[test]
fn the_lfq_ppm_window_is_fixed_unless_set_and_recorded_when_centered() {
    use sage_core::lfq::PpmWindow;
    let search = |lfq_settings: serde_json::Value| {
        build_lqsr_with(
            Some((
                "quant",
                serde_json::json!({ "lfq": true, "lfq_settings": lfq_settings }),
            )),
            "ppm-window",
        )
    };
    for lfq_settings in [
        serde_json::json!({}),
        serde_json::json!({ "ppm_window": "fixed" }),
    ] {
        let search = search(lfq_settings);
        assert_eq!(search.quant.lfq_settings.ppm_window, PpmWindow::Fixed);
        let json = serde_json::to_value(&search).unwrap();
        assert!(json["quant"]["lfq_settings"].get("ppm_window").is_none());
    }
    let centered = search(serde_json::json!({ "ppm_window": "centered" }));
    let json = serde_json::to_value(&centered).unwrap();
    assert_eq!(json["quant"]["lfq_settings"]["ppm_window"], "centered");
}
