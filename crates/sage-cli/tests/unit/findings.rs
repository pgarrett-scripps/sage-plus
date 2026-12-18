use super::*;

/// A run summary with a recorded configuration, enough for every check.
fn summary() -> Value {
    json!({
        "schema_version": 10,
        "warnings": [],
        "psms_at_one_percent_fdr": 16100,
        "peptides_at_one_percent_fdr": 9000,
        "proteins_at_one_percent_fdr": 1500,
        "inputs": {"mzml_files": 2, "thermo_raw_files": 0, "other_files": 0},
        "models": {"ion_mobility_observed": false},
        "recommended_tolerances": {
            "psms": 5000,
            "precursor": {"bias_ppm": 0.5, "sigma_ppm": 2.0, "required_ppm": 7.0, "recommended_ppm": 8.0},
            "fragment": {"bias_ppm": -1.0, "sigma_ppm": 3.5, "required_ppm": 12.0, "recommended_ppm": 15.0}
        },
        "qc": {"digestion": {
            "q_value": 0.01,
            "files": [
                {"file": "a.mzML", "peptides": 5000, "missed_cleavage_pct": 5.0},
                {"file": "b.mzML", "peptides": 5000, "missed_cleavage_pct": 5.5}
            ],
            "total": {"decoy_peptides": 400}
        },
        "acquisition": {"files": [
            {"file": "a.mzML", "ms2_by_analyzer": {"orbitrap": 20000}, "isolation": {
                "ms2_judged": 18000, "median_purity_pct": 92.0,
                "ms2_below_75_pct": 12.0, "ms2_below_50_pct": 4.0
            }},
            {"file": "b.mzML", "ms2_by_analyzer": {"orbitrap": 21000}, "isolation": {
                "ms2_judged": 19000, "median_purity_pct": 91.0,
                "ms2_below_75_pct": 13.0, "ms2_below_50_pct": 4.5
            }}
        ]}},
        "provenance": {"metadata": {"config": {
            "precursor_tol": {"ppm": [-10.0, 10.0]},
            "fragment_tol": {"ppm": [-20.0, 20.0]},
            "mass_recalibration": "off",
            "wide_window": false,
            "database": {
                "generate_decoys": true,
                "static_mods": {"C": 57.021465},
                "variable_mods": {"M": [15.994915]}
            }
        }}}
    })
}

fn sources() -> Sources {
    Sources {
        summary: summary(),
        qc: Some(Table::parse(&qc_tsv(&[
            ("a.mzML", 20000, 5e10, 8000, 40.0),
            ("b.mzML", 21000, 5.2e10, 8100, 38.6),
        ]))),
        gradient: None,
        composition: None,
        decoy_psms: Some(300),
        fasta_has_contaminants: Some(true),
        results_rows: Some(("results.sage.parquet".into(), 16100)),
        bruker_id_files: Some(Vec::new()),
        contaminant_overlap: Some(ContaminantOverlap {
            contaminant_proteins: 380,
            identical: Vec::new(),
        }),
        psms: Some(clean_psms()),
        lfq_features: Some(LfqFeatures {
            features: 5000,
            shared: Vec::new(),
        }),
    }
}

/// A deterministic, roughly normal spread (sd about 0.6) for synthetic
/// mass errors: the mean of four scrambled uniforms in -1..1.
fn jitter(n: usize) -> f64 {
    [7919usize, 104_729, 1_299_709, 15_485_863]
        .iter()
        .map(|prime| (((n + 1) * prime % 997) as f64 / 498.5) - 1.0)
        .sum::<f64>()
        / 2.0
}

/// 400 confident PSMs in each of a.mzML and b.mzML over 60 minutes, with
/// flat mass errors (0.5 +- 1 ppm) and unmodified peptides.
fn clean_psms() -> Vec<Psm> {
    let mut psms = Vec::new();
    for file in ["a.mzML", "b.mzML"] {
        for n in 0..400usize {
            // Every fourth PSM carries an oxidized M, from the same errors.
            let peptide = if n.is_multiple_of(4) {
                format!("PEPM[+15.9949]TIDE{}K", n % 50)
            } else {
                format!("PEPTIDE{}K", n % 50)
            };
            psms.push(Psm {
                file: file.into(),
                peptide,
                stripped: format!("PEPTIDE{}K", n % 50),
                proteins: format!("sp|P{:05}|PROT{}_HUMAN", n % 200, n % 200),
                rt: n as f64 * 60.0 / 400.0,
                precursor_ppm: 0.5 + jitter(n),
                calibrated_ppm: f64::NAN,
                expmass: 1500.0 + n as f64,
                protein_q: 0.001,
                contaminant: false,
                first_site: None,
            });
        }
    }
    psms
}

/// `qc.tsv` with (file, ms2_spectra, ms1_tic, psms, ms2_identified_pct).
fn qc_tsv(files: &[(&str, u32, f64, u32, f64)]) -> String {
    let mut text = "file\tms2_spectra\tms1_tic\tpsms\tms2_identified_pct\n".to_string();
    for (file, ms2, tic, psms, pct) in files {
        text += &format!("{file}\t{ms2}\t{tic}\t{psms}\t{pct}\n");
    }
    text
}

fn codes(findings: &Findings, code: &str) -> Vec<Finding> {
    findings
        .findings
        .iter()
        .filter(|finding| finding.code == code)
        .cloned()
        .collect()
}

fn run(sources: &Sources) -> Findings {
    diagnose(sources, "test")
}

#[test]
fn a_clean_run_has_no_findings_and_runs_every_check_it_can() {
    let mut sources = sources();
    sources.gradient = Some(Table::parse(
        "file\tbin\tms2_acquired\tms1_tic\na.mzML\t0\t0\t1\na.mzML\t1\t50\t100\na.mzML\t2\t60\t110\na.mzML\t3\t0\t1\n",
    ));
    sources.composition = Some(Table::parse(
        "file\tresidue\tobserved\texpected\texpected_fraction\tlog2_ratio\n\
         a.mzML\tC\t900\t1000\t0.05\t-0.15\na.mzML\tM\t900\t1000\t0.05\t-0.2\n\
         a.mzML\tL\t18200\t1000\t0.9\t0.0\n",
    ));
    let findings = run(&sources);
    // SP-ID-009 is a fact about every search (what it did not search for).
    let others = findings
        .findings
        .iter()
        .filter(|finding| finding.code != "SP-ID-009")
        .collect::<Vec<_>>();
    assert!(others.is_empty(), "{others:#?}");
    assert_eq!(findings.checks_skipped, Vec::<SkippedCheck>::new());
    assert_eq!(findings.checks_run.len(), CHECKS.len());
    assert_eq!(findings.schema_version, SCHEMA_VERSION);
}

#[test]
fn the_three_run_warnings_become_findings_with_their_meaning() {
    let mut sources = sources();
    sources.summary["warnings"] = json!([
        {"code": "database_without_decoys", "message": "no decoys"},
        {"code": "polymer_contamination", "message": "PEG 12% of MS1 TIC"},
        {"code": "discriminant_model_fallback", "message": "too few PSMs"},
        {"code": "something_else", "message": "not a finding"}
    ]);
    let findings = run(&sources);
    let id000 = codes(&findings, "SP-ID-000");
    assert_eq!(id000.len(), 1);
    assert_eq!(id000[0].severity, Severity::Error);
    assert_eq!(id000[0].evidence[0].pointer.as_deref(), Some("/warnings/0"));
    assert_eq!(
        codes(&findings, "SP-CON-001")[0].severity,
        Severity::Warning
    );
    assert_eq!(codes(&findings, "SP-ID-003")[0].severity, Severity::Warning);
    // The three, and the search-space fact every run has (SP-ID-009).
    assert_eq!(findings.findings.len(), 4);
    // Most severe first.
    assert_eq!(findings.findings[0].code, "SP-ID-000");
    let summary = findings.summary();
    assert_eq!((summary.error, summary.warning, summary.info), (1, 2, 1));
    assert_eq!(
        summary.codes,
        ["SP-CON-001", "SP-ID-000", "SP-ID-003", "SP-ID-009"]
    );
}

#[test]
fn an_empty_file_is_an_error_and_a_far_lower_one_is_reported() {
    let mut sources = sources();
    sources.qc = Some(Table::parse(&qc_tsv(&[
        ("a.mzML", 20000, 5e10, 8000, 40.0),
        ("b.mzML", 21000, 5.2e10, 8100, 38.6),
        ("c.mzML", 20500, 5.1e10, 8050, 39.3),
        ("d.mzML", 0, 1e6, 0, 0.0),
        ("e.mzML", 19800, 4.9e10, 40, 0.2),
        ("f.mzML", 20200, 5.0e10, 7900, 39.1),
        ("g.mzML", 20100, 5.0e10, 2000, 10.0),
        ("h.mzML", 20300, 5.1e10, 0, 0.0),
    ])));
    let findings = codes(&run(&sources), "SP-IO-001");
    let file = |name: &str| {
        findings
            .iter()
            .find(|f| f.scope.file.as_deref() == Some(name))
            .unwrap_or_else(|| panic!("no finding for {name}: {findings:#?}"))
    };
    let measure = |name: &str| file(name).measured.as_ref().unwrap().name.clone();
    let empty = file("d.mzML");
    assert_eq!(empty.severity, Severity::Error);
    assert_eq!(empty.scope.file_id, Some(3));
    assert_eq!(measure("d.mzML"), "ms2_spectra");
    // MS2 spectra but not one PSM at 1% FDR: judged against the others, not
    // called empty.
    assert_eq!(file("h.mzML").severity, Severity::Info);
    assert_eq!(measure("h.mzML"), "psms_robust_z");
    // Far below the others in robust terms, though above 1% of the median.
    assert_eq!(measure("g.mzML"), "psms_robust_z");
    assert_eq!(file("g.mzML").severity, Severity::Info);
    // Validated on one dataset only: info, with its measured confidence.
    assert_eq!(file("g.mzML").confidence, Some(0.88));
    assert_eq!(file("e.mzML").severity, Severity::Info);
    assert_eq!(findings.len(), 4, "{findings:#?}");
}

#[test]
fn a_dead_bin_inside_the_gradient_is_found_but_not_the_edges() {
    let mut sources = sources();
    sources.gradient = Some(Table::parse(
        "file\tbin\tms2_acquired\tms1_tic\n\
         a.mzML\t0\t0\t5\na.mzML\t1\t100\t100\na.mzML\t2\t0\t90\na.mzML\t3\t10\t3\n\
         a.mzML\t4\t120\t100\na.mzML\t5\t0\t2\n\
         b.mzML\t0\t0\t5\nb.mzML\t1\t0\t5\nb.mzML\t2\t100\t100\nb.mzML\t3\t100\t100\n\
         b.mzML\t4\t100\t100\nb.mzML\t5\t0\t5\nb.mzML\t6\t0\t5\n\
         c.mzML\t0\t1\t5\nc.mzML\t1\t30\t3\nc.mzML\t2\t100\t100\nc.mzML\t3\t100\t100\n\
         c.mzML\t4\t100\t100\nc.mzML\t5\t0\t5\n\
         d.mzML\t0\t50\t5\nd.mzML\t1\t100\t100\nd.mzML\t2\t25\t100\nd.mzML\t3\t100\t100\n\
         d.mzML\t4\t100\t100\nd.mzML\t5\t50\t5\n",
    ));
    let findings = codes(&run(&sources), "SP-IO-002");
    // b.mzML's empty bins are before and after its MS2 range: loading and wash.
    // c.mzML's one stray spectrum in bin 0 does not put its ramp (bin 1,
    // low MS1) inside the range. d.mzML's dip to a third of its typical bin
    // is within what clean files show (0.34).
    assert_eq!(findings.len(), 1, "{findings:#?}");
    // Bins 2 (0 spectra) and 3 (10) against a typical 55 per bin in the range.
    assert_eq!(findings[0].measured.as_ref().unwrap().value, 0.0);
    assert!(
        findings[0].message.contains("(2, 3)"),
        "{}",
        findings[0].message
    );
}

#[test]
fn a_precursor_window_the_errors_reach_is_widened() {
    let mut sources = sources();
    // Needing up to 1.25 x the half-width is within what clean runs show.
    sources.summary["recommended_tolerances"]["precursor"]["required_ppm"] = json!(12.4);
    sources.summary["recommended_tolerances"]["precursor"]["recommended_ppm"] = json!(14.0);
    assert!(codes(&run(&sources), "SP-MASS-001").is_empty());
    sources.summary["recommended_tolerances"]["precursor"]["required_ppm"] = json!(12.6);
    let findings = codes(&run(&sources), "SP-MASS-001");
    assert_eq!(findings.len(), 1);
    assert_eq!(
        findings[0].suggested_change,
        vec![json!({"op": "replace", "path": "/precursor_tol", "value": {"ppm": [-14.0, 14.0]}})]
    );
    // The narrower side of an asymmetric window decides.
    sources.summary["recommended_tolerances"]["precursor"]["required_ppm"] = json!(7.6);
    sources.summary["provenance"]["metadata"]["config"]["precursor_tol"] =
        json!({"ppm": [-6.0, 20.0]});
    assert_eq!(codes(&run(&sources), "SP-MASS-001").len(), 1);
    // An offset window (not around 0) is not judged.
    sources.summary["provenance"]["metadata"]["config"]["precursor_tol"] =
        json!({"ppm": [0.0, 10.0]});
    assert!(run(&sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MASS-001"));
    // Da windows are not judged.
    sources.summary["provenance"]["metadata"]["config"]["precursor_tol"] =
        json!({"da": [-0.5, 0.5]});
    let findings = run(&sources);
    assert!(findings
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MASS-001"));
}

#[test]
fn a_systematic_offset_is_found_and_patched_only_without_recalibration() {
    let mut sources = sources();
    sources.summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(4.5);
    let findings = codes(&run(&sources), "SP-MASS-002");
    assert_eq!(findings.len(), 1);
    assert_eq!(
        findings[0].measured.as_ref().unwrap().name,
        "precursor_bias_ppm"
    );
    assert_eq!(
        findings[0].suggested_change,
        vec![json!({"op": "replace", "path": "/mass_recalibration", "value": "auto"})]
    );
    // Negative offsets too.
    sources.summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(-4.5);
    assert_eq!(codes(&run(&sources), "SP-MASS-002").len(), 1);
    // Above the design's max(2 ppm, sigma / 2) but within 1.5 x of it: not an
    // offset (a clean timsTOF run sits at 0.91 x).
    sources.summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(2.9);
    assert!(codes(&run(&sources), "SP-MASS-002").is_empty());
    // Within max(2 ppm, half the spread): not an offset.
    sources.summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(-1.9);
    assert!(codes(&run(&sources), "SP-MASS-002").is_empty());
    // A wide spread raises the cut.
    sources.summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(4.5);
    sources.summary["recommended_tolerances"]["precursor"]["sigma_ppm"] = json!(10.0);
    assert!(codes(&run(&sources), "SP-MASS-002").is_empty());
    // With recalibration on, reported without a patch.
    sources.summary["recommended_tolerances"]["precursor"]["sigma_ppm"] = json!(2.0);
    sources.summary["provenance"]["metadata"]["config"]["mass_recalibration"] = json!("auto");
    let findings = codes(&run(&sources), "SP-MASS-002");
    assert!(findings[0].suggested_change.is_empty());
    assert!(!findings[0].requires_rerun);
    // Nothing to change: info, though the check itself is validated.
    assert_eq!(findings[0].severity, Severity::Info);
    assert_eq!(findings[0].confidence, Some(0.75));
}

#[test]
fn missed_cleavages_are_judged_absolutely_and_against_the_run() {
    let mut sources = sources();
    // 35% is within what clean runs show (ETD reaches 44.5%).
    sources.summary["qc"]["digestion"]["files"][1]["missed_cleavage_pct"] = json!(35.0);
    assert!(codes(&run(&sources), "SP-DIG-001").is_empty());
    sources.summary["qc"]["digestion"]["files"][1]["missed_cleavage_pct"] = json!(55.0);
    let findings = codes(&run(&sources), "SP-DIG-001");
    assert_eq!(findings.len(), 1);
    assert_eq!(findings[0].scope.file.as_deref(), Some("b.mzML"));
    // Run-relative: one file far above five others.
    let files = [4.0, 4.5, 5.0, 4.2, 4.8, 15.0]
        .iter()
        .enumerate()
        .map(|(i, pct)| json!({"file": format!("{i}.mzML"), "peptides": 5000, "missed_cleavage_pct": pct}))
        .collect::<Vec<_>>();
    sources.summary["qc"]["digestion"]["files"] = json!(files);
    let findings = codes(&run(&sources), "SP-DIG-001");
    assert_eq!(findings.len(), 1);
    assert_eq!(findings[0].scope.file_id, Some(5));
    // Too few peptides to judge.
    sources.summary["qc"]["digestion"]["files"][5]["peptides"] = json!(50);
    assert!(codes(&run(&sources), "SP-DIG-001").is_empty());
}

#[test]
fn few_decoys_are_found_at_the_psm_and_the_peptide_level() {
    let mut sources = sources();
    sources.decoy_psms = Some(12);
    let findings = codes(&run(&sources), "SP-ID-001");
    assert_eq!(findings[0].measured.as_ref().unwrap().name, "decoy_psms");
    sources.decoy_psms = Some(300);
    sources.summary["qc"]["digestion"]["total"]["decoy_peptides"] = json!(30);
    assert_eq!(
        codes(&run(&sources), "SP-ID-001")[0]
            .measured
            .as_ref()
            .unwrap()
            .name,
        "decoy_peptides"
    );
    // Decoys from the FASTA (generate_decoys false) are still judged.
    sources.summary["provenance"]["metadata"]["config"]["database"]["generate_decoys"] =
        json!(false);
    assert_eq!(codes(&run(&sources), "SP-ID-001").len(), 1);
    // Without decoys the question does not arise (SP-ID-000 says so).
    sources.summary["warnings"] =
        json!([{"code": "database_without_decoys", "message": "no decoys"}]);
    let findings = run(&sources);
    assert!(codes(&findings, "SP-ID-001").is_empty());
    assert!(findings
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-ID-001"));
}

#[test]
fn unsearched_contaminants_are_reported_with_a_patch() {
    let mut sources = sources();
    sources.fasta_has_contaminants = Some(false);
    let findings = codes(&run(&sources), "SP-DB-001");
    assert_eq!(findings.len(), 1);
    assert_eq!(
        findings[0].suggested_change[0]["path"],
        "/database/contaminant_fasta"
    );
    sources.summary["provenance"]["metadata"]["config"]["database"]["contaminant_fasta"] =
        json!("cont.fasta");
    assert!(codes(&run(&sources), "SP-DB-001").is_empty());
    // An unreadable FASTA skips the check rather than guessing.
    let mut sources = self::sources();
    sources.fasta_has_contaminants = None;
    assert!(run(&sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-DB-001"));
}

#[test]
fn contaminant_and_keratin_accessions_are_recognised() {
    for accession in [
        "Cont_P02769",
        "CON__P04264",
        "sp|P04264|K2C1_HUMAN",
        "sp|P13645|K1C10_HUMAN",
        "contaminant_TRYP_PIG",
    ] {
        assert!(is_contaminant_entry(accession), "{accession}");
    }
    for accession in [
        "sp|P02768|ALBU_HUMAN",
        "sp|Q99536|VAT1_HUMAN",
        "rev_sp|P12345|ABC_YEAST",
    ] {
        assert!(!is_contaminant_entry(accession), "{accession}");
    }
}

#[test]
fn depleted_cysteine_names_the_searched_modification() {
    let mut sources = sources();
    sources.composition = Some(Table::parse(
        "file\tresidue\tobserved\texpected\texpected_fraction\tlog2_ratio\n\
         a.mzML\tC\t100\t1000000\t0.05\t-2.5\na.mzML\tL\t9900\t1000000\t0.95\t0.1\n\
         b.mzML\tC\t10\t1000000\t0.05\t-3.0\nb.mzML\tL\t290\t1000000\t0.95\t0.1\n\
         total\tC\t110\t1000000\t0.05\t-2.6\ntotal\tL\t10190\t1000000\t0.95\t0.1\n",
    ));
    let findings = codes(&run(&sources), "SP-MOD-001");
    // b.mzML would hold 15 cysteines (5% of 300 residues): too few to judge,
    // however large the database's raw count.
    // The run-level `total` row is not a file.
    assert_eq!(findings.len(), 1);
    assert_eq!(findings[0].scope.file_id, Some(0));
    assert!(
        findings[0].message.contains("+57.0215"),
        "{}",
        findings[0].message
    );
    assert!(findings[0].message.contains("acrylamide"));
    assert!(findings[0].message.contains("incomplete"));
    assert_eq!(findings[0].severity, Severity::Warning);
    assert_eq!(findings[0].confidence, Some(0.98));
}

#[test]
fn a_depleted_residue_suggests_the_unsearched_modification_once() {
    let mut sources = sources();
    sources.composition = Some(Table::parse(
        "file\tresidue\tobserved\texpected\texpected_fraction\tlog2_ratio\n\
         a.mzML\tM\t100\t1000\t0.05\t-1.5\na.mzML\tK\t100\t5000\t0.04\t-1.3\n\
         a.mzML\tW\t100\t600\t0.03\t-0.9\na.mzML\tY\t40\t90000\t0.01\t-1.5\n\
         a.mzML\tL\t19660\t9000\t0.87\t0.1\nb.mzML\tC\t10\t5000\t0.5\t-3.0\n",
    ));
    let findings = codes(&run(&sources), "SP-MOD-002");
    assert_eq!(findings.len(), 2, "{findings:#?}");
    let m = findings
        .iter()
        .find(|f| f.measured.as_ref().unwrap().name == "M_log2_ratio")
        .unwrap();
    // M oxidation is already searched: no patch.
    assert!(m.suggested_change.is_empty());
    let k = findings
        .iter()
        .find(|f| f.measured.as_ref().unwrap().name == "K_log2_ratio")
        .unwrap();
    assert_eq!(
        k.suggested_change,
        vec![json!({"op": "add", "path": "/database/variable_mods/K", "value": [43.005814]})]
    );
    // With M searched at another mass, oxidation is appended.
    sources.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] =
        json!({"M": [147.0354]});
    let findings = codes(&run(&sources), "SP-MOD-002");
    let m = findings
        .iter()
        .find(|f| f.measured.as_ref().unwrap().name == "M_log2_ratio")
        .unwrap();
    assert_eq!(
        m.suggested_change,
        vec![json!({"op": "add", "path": "/database/variable_mods/M/-", "value": 15.994915})]
    );
}

#[test]
fn a_file_with_spectra_but_no_psms_is_a_low_identification_rate() {
    // Not SP-IO-001's error (it has MS2 spectra), but SP-ID-002 must fire.
    let mut sources = sources();
    sources.qc = Some(Table::parse(&qc_tsv(&[
        ("a.mzML", 20000, 5e10, 8000, 40.0),
        ("b.mzML", 21000, 5.2e10, 0, 0.0),
    ])));
    let findings = run(&sources);
    let id002 = codes(&findings, "SP-ID-002");
    assert_eq!(id002.len(), 1, "{id002:#?}");
    assert_eq!(id002[0].scope.file.as_deref(), Some("b.mzML"));
    assert_eq!(id002[0].measured.as_ref().unwrap().value, 0.0);
    assert!(codes(&findings, "SP-IO-001")
        .iter()
        .all(|finding| finding.severity != Severity::Error));
}

#[test]
fn a_low_identification_rate_names_the_causes_other_checks_found() {
    let mut sources = sources();
    sources.qc = Some(Table::parse(&qc_tsv(&[
        ("a.mzML", 20000, 5e10, 800, 4.0),
        ("b.mzML", 21000, 5.2e10, 8100, 38.6),
    ])));
    let findings = codes(&run(&sources), "SP-ID-002");
    assert_eq!(findings.len(), 1);
    assert!(
        findings[0].message.contains("database"),
        "{}",
        findings[0].message
    );
    // With an offset found, the offset is named as the cause.
    sources.summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(8.0);
    let findings = codes(&run(&sources), "SP-ID-002");
    assert!(
        findings[0].message.contains("SP-MASS-002"),
        "{}",
        findings[0].message
    );
    // A wide-window search's low rate is not judged (only none at all).
    sources.summary["provenance"]["metadata"]["config"]["wide_window"] = json!(true);
    assert!(codes(&run(&sources), "SP-ID-002").is_empty());
}

#[test]
fn every_finding_links_its_documentation_and_takes_its_validated_severity() {
    let mut sources = sources();
    sources.decoy_psms = Some(1);
    sources.fasta_has_contaminants = Some(false);
    sources.summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(9.0);
    let findings = run(&sources);
    assert!(findings.findings.len() >= 3);
    for finding in &findings.findings {
        assert!(finding
            .docs
            .ends_with(&format!("#{}", finding.code.to_ascii_lowercase())));
        let expected = match finding.code.as_str() {
            "SP-MASS-002" | "SP-ID-001" => (
                Severity::Warning,
                Some(validated_confidence(&finding.code).unwrap()),
            ),
            // Configuration facts, not thresholds: info, no confidence.
            "SP-DB-001" | "SP-ID-009" => (Severity::Info, None),
            "SP-ID-002" => (Severity::Info, Some(0.94)),
            other => panic!("unexpected {other}"),
        };
        assert_eq!(
            (finding.severity, finding.confidence),
            expected,
            "{}",
            finding.code
        );
    }
    // Most severe first: the warnings lead.
    assert_eq!(findings.findings[0].severity, Severity::Warning);
}

#[test]
fn a_directory_on_disk_gives_the_findings_of_the_same_sources() {
    let directory = TempDir::new("directory-on-disk");
    let mut summary = summary();
    summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(6.0);
    // The run records the FASTA as a URL: a space is percent-encoded.
    std::fs::create_dir_all(directory.path().join("My Data")).unwrap();
    let fasta = directory.path().join("My Data/db.fasta");
    std::fs::write(&fasta, ">sp|P02768|ALBU_HUMAN Albumin GN=ALB\nMKWVTF\n").unwrap();
    let url = url::Url::from_file_path(&fasta).unwrap();
    assert!(url.as_str().contains("My%20Data"));
    summary["provenance"]["metadata"]["fasta"] = json!({"path": url.as_str()});
    let qc = qc_tsv(&[("a.mzML", 20000, 5e10, 80, 0.4)]);
    std::fs::write(
        directory.path().join("run-summary.json"),
        serde_json::to_vec(&summary).unwrap(),
    )
    .unwrap();
    std::fs::write(directory.path().join("qc.tsv"), &qc).unwrap();
    std::fs::write(
        directory.path().join("results.sage.tsv"),
        "rank\tis_decoy\tspectrum_q\tfilename\tscannr\tion_mobility\n\
         1\ttrue\t0.005\ta.mzML\tscan=1\t0\n\
         1\ttrue\t0.5\ta.mzML\tscan=2\t0\n\
         2\ttrue\t0.001\tb.mzML\tmerged=4 frame=12 scanStart=310 scanEnd=334\t0\n\
         1\tfalse\t0.001\tc.mzML\tmerged=9 frame=40 scanStart=100 scanEnd=120\t0.91\n",
    )
    .unwrap();
    let read = read_directory(directory.path()).unwrap();
    assert_eq!(read.decoy_psms, Some(1));
    assert_eq!(read.fasta_has_contaminants, Some(false));
    assert_eq!(read.results_rows, Some(("results.sage.tsv".into(), 4)));
    // b.mzML and c.mzML have Bruker TDF spectrum ids; only b.mzML lost its
    // mobility. Judged per file, so c.mzML's mobility does not hide b.mzML.
    assert_eq!(read.bruker_id_files, Some(vec!["b.mzML".to_string()]));
    let mut observed = summary.clone();
    observed["models"]["ion_mobility_observed"] = json!(true);
    std::fs::write(
        directory.path().join("run-summary.json"),
        serde_json::to_vec(&observed).unwrap(),
    )
    .unwrap();
    assert_eq!(
        read_directory(directory.path()).unwrap().bruker_id_files,
        Some(vec!["b.mzML".to_string()])
    );
    std::fs::write(
        directory.path().join("run-summary.json"),
        serde_json::to_vec(&summary).unwrap(),
    )
    .unwrap();
    // No contaminant proteins anywhere: nothing to compare.
    assert_eq!(read.contaminant_overlap, None);
    let expected = Sources {
        summary,
        qc: Some(Table::parse(&qc)),
        gradient: None,
        composition: None,
        decoy_psms: Some(1),
        fasta_has_contaminants: Some(false),
        ..read.clone()
    };
    assert_eq!(run(&read), run(&expected));
    let findings = run(&read);
    for code in ["SP-MASS-002", "SP-ID-001", "SP-DB-001", "SP-ID-002"] {
        assert_eq!(codes(&findings, code).len(), 1, "{code}");
    }
    // Missing tables skip the checks that need them, with a reason.
    assert!(findings
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-IO-002"));

    // A searched contaminant FASTA: the FASTA is not read at all.
    let mut summary = read.summary.clone();
    summary["provenance"]["metadata"]["config"]["database"]["contaminant_fasta"] =
        json!("cont.fasta");
    let read = sources_from(summary, &|name| {
        let path = directory.path().join(name);
        path.is_file().then(|| path.to_string_lossy().into_owned())
    });
    assert_eq!(read.fasta_has_contaminants, None);
    assert!(codes(&run(&read), "SP-DB-001").is_empty());

    // The recorded contaminant FASTA is compared with the targets. The
    // human FASTA's own keratin is a target (a UniProt proteome has K2C1),
    // so the contaminant keratin matches it; trypsin matches nothing.
    let targets = directory.path().join("human.fasta");
    std::fs::write(
        &targets,
        ">sp|P02768|ALBU_HUMAN Albumin\nMKWVTF\n>sp|P04264|K2C1_HUMAN Keratin\nMSRQFSSRSGYRS\n",
    )
    .unwrap();
    let contaminants = directory.path().join("cont.fasta");
    std::fs::write(
        &contaminants,
        ">Cont_P04264 Keratin\nMSRQF\nssrsgyrs\n>Cont_P00761 Trypsin\nIVGGYTCAANSIPYQVSLNSGSHFCGG\n",
    )
    .unwrap();
    let mut summary = read.summary.clone();
    summary["provenance"]["metadata"]["fasta"]["path"] =
        json!(url::Url::from_file_path(&targets).unwrap().as_str());
    // As provenance records it: the `role`, not the `name`, says which
    // database input this is.
    let input = crate::provenance::InputFile {
        role: Some("contaminant_fasta".into()),
        path: url::Url::from_file_path(&contaminants).unwrap().to_string(),
        ..Default::default()
    };
    summary["provenance"]["metadata"]["database_inputs"] =
        json!([serde_json::to_value(&input).unwrap()]);
    let read = sources_from(summary, &|name| {
        let path = directory.path().join(name);
        path.is_file().then(|| path.to_string_lossy().into_owned())
    });
    assert_eq!(
        read.contaminant_overlap,
        Some(ContaminantOverlap {
            contaminant_proteins: 2,
            identical: vec!["Cont_P04264".into()],
        })
    );
    assert_eq!(codes(&run(&read), "SP-DB-004").len(), 1);

    // Contaminant entries inside the FASTA itself (CON__, no
    // contaminant_fasta) are not classed as contaminants by the search, so
    // there is nothing to compare.
    std::fs::write(
        &targets,
        ">sp|P02768|ALBU_HUMAN Albumin\nMKWVTF\n>CON__P02768 Albumin\nMKWVTF\n",
    )
    .unwrap();
    let mut summary = read.summary.clone();
    summary["provenance"]["metadata"]["database_inputs"] = json!([]);
    let read = sources_from(summary, &|name| {
        let path = directory.path().join(name);
        path.is_file().then(|| path.to_string_lossy().into_owned())
    });
    assert_eq!(read.contaminant_overlap, None);
}

/// A fresh directory under the system temporary directory, removed on drop.
struct TempDir(std::path::PathBuf);

impl TempDir {
    fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!(
            "sage-findings-{name}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        std::fs::create_dir_all(&path).unwrap();
        Self(path)
    }

    fn path(&self) -> &std::path::Path {
        &self.0
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn robust_z_needs_four_values_and_spread() {
    assert_eq!(robust_z(&[1.0, 2.0, 3.0]), vec![None, None, None]);
    // Identical values: the floor (a tenth of the median) gives z 0, not none.
    assert_eq!(robust_z(&[5.0; 6]), vec![Some(0.0); 6]);
    assert_eq!(robust_z(&[0.0; 6]), vec![None; 6]);
    // Tight replicates: 24.4 against 24.8 is no outlier.
    let z = robust_z(&[24.77, 24.78, 24.77, 24.52, 24.36, 24.74]);
    assert!(z.iter().all(|z| z.unwrap().abs() < 1.0), "{z:?}");
    let z = robust_z(&[10.0, 11.0, 9.0, 10.0, 30.0]);
    assert!(z[4].unwrap() > 10.0);
}

#[test]
fn named_modifications_are_read_and_patched_in_their_own_style() {
    let mut sources = sources();
    sources.composition = Some(Table::parse(
        "file\tresidue\tobserved\texpected\texpected_fraction\tlog2_ratio\n\
         a.mzML\tC\t100\t1000\t0.05\t-2.5\na.mzML\tM\t100\t1000\t0.05\t-1.5\n\
         a.mzML\tK\t100\t1000\t0.05\t-1.5\na.mzML\tL\t19700\t1000\t0.85\t0.1\n",
    ));
    let database = &mut sources.summary["provenance"]["metadata"]["config"]["database"];
    database["static_mods"] =
        json!({"Carbamidomethyl": {"name": "Carbamidomethyl", "mass": 57.021464, "sites": ["C"]}});
    database["variable_mods"] =
        json!({"Oxidation": {"name": "Oxidation", "mass": 15.994915, "sites": ["M"]}});
    let findings = run(&sources);
    let cys = codes(&findings, "SP-MOD-001");
    assert!(
        cys[0].message.contains("fixed C at +57.0215"),
        "{}",
        cys[0].message
    );
    let other = codes(&findings, "SP-MOD-002");
    let m = other
        .iter()
        .find(|f| f.measured.as_ref().unwrap().name == "M_log2_ratio")
        .unwrap();
    // Oxidation is searched under its name: no duplicate.
    assert!(m.suggested_change.is_empty(), "{:?}", m.suggested_change);
    let k = other
        .iter()
        .find(|f| f.measured.as_ref().unwrap().name == "K_log2_ratio")
        .unwrap();
    assert_eq!(
        k.suggested_change,
        vec![
            json!({"op": "add", "path": "/database/variable_mods/Carbamyl",
                    "value": {"mass": 43.005814, "sites": ["K"]}})
        ]
    );

    // Site-keyed objects, and no variable modifications at all.
    let database = &mut sources.summary["provenance"]["metadata"]["config"]["database"];
    database["static_mods"] = json!({"C": {"mass": 57.021464}});
    database.as_object_mut().unwrap().remove("variable_mods");
    let findings = run(&sources);
    assert!(codes(&findings, "SP-MOD-001")[0]
        .message
        .contains("fixed C at +57.0215"));
    let other = codes(&findings, "SP-MOD-002");
    let m = other
        .iter()
        .find(|f| f.measured.as_ref().unwrap().name == "M_log2_ratio")
        .unwrap();
    assert_eq!(
        m.suggested_change,
        vec![json!({"op": "add", "path": "/database/variable_mods", "value": {"M": [15.994915]}})]
    );
}

#[test]
fn files_whose_ms1_was_not_read_are_not_low_in_ms1_signal() {
    // .raw files without the polymer check, or .d files without LFQ, write
    // ms1_tic 0 with ms1_read 0: not a failed file.
    let mut sources = sources();
    sources.qc = Some(Table::parse(
        "file\tms2_spectra\tms1_read\tms1_tic\tpsms\tms2_identified_pct\n\
         a.mzML\t20000\t1\t5e10\t8000\t40\nb.mzML\t21000\t1\t5.2e10\t8100\t38\n\
         c.mzML\t20500\t1\t5.1e10\t8050\t39\nd.raw\t20300\t0\t0.0\t8020\t39\n\
         e.raw\t20100\t0\t0.0\t7990\t39\nf.mzML\t20400\t1\t\t8000\t39\n",
    ));
    assert!(codes(&run(&sources), "SP-IO-001").is_empty());
}

#[test]
fn files_without_ms2_are_not_part_of_the_identification_reference() {
    // Three files with no MS2 (SP-IO-001's) would pull the run's median to
    // 20% and hide d.mzML, which is half the identification rate of the rest.
    let mut sources = sources();
    sources.qc = Some(Table::parse(&qc_tsv(&[
        ("a.mzML", 20000, 5e10, 8000, 40.0),
        ("b.mzML", 21000, 5.2e10, 8100, 40.0),
        ("c.mzML", 20500, 5.1e10, 8050, 40.0),
        ("d.mzML", 20300, 5.0e10, 4000, 20.0),
        ("e.mzML", 0, 1e6, 0, 0.0),
        ("f.mzML", 0, 1e6, 0, 0.0),
        ("g.mzML", 0, 1e6, 0, 0.0),
    ])));
    let findings = codes(&run(&sources), "SP-ID-002");
    assert_eq!(findings.len(), 1, "{findings:#?}");
    assert_eq!(findings[0].scope.file.as_deref(), Some("d.mzML"));
}

#[test]
fn excluded_narrow_ms1_scans_are_reported_per_file() {
    let mut sources = sources();
    let findings = run(&sources);
    assert!(codes(&findings, "SP-IO-005").is_empty());
    assert!(findings.checks_run.iter().any(|code| code == "SP-IO-005"));
    sources.summary["excluded_ms1_scans"] = json!({
        "selected_ion_monitoring": 12, "zoom": 0, "narrow_window": 0,
        "files": [{"file": "b.mzML", "selected_ion_monitoring": 12, "zoom": 0, "narrow_window": 0}]
    });
    let findings = codes(&run(&sources), "SP-IO-005");
    assert_eq!(findings.len(), 1);
    assert_eq!(findings[0].scope.file_id, Some(1));
    assert_eq!(findings[0].severity, Severity::Info);
    assert!(findings[0].confidence.is_none());
    assert_eq!(findings[0].measured.as_ref().unwrap().value, 12.0);
    assert_eq!(
        findings[0].evidence[0].pointer.as_deref(),
        Some("/excluded_ms1_scans/files/0")
    );
}

#[test]
fn a_results_table_with_more_rows_than_confident_psms_says_so() {
    let mut sources = sources();
    // Rows equal to the PSMs at 1%: nothing to say.
    assert!(codes(&run(&sources), "SP-ID-008").is_empty());
    sources.results_rows = Some(("results.sage.parquet".into(), 52_000));
    let found = codes(&run(&sources), "SP-ID-008");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, Severity::Info);
    assert_eq!(found[0].measured.as_ref().unwrap().value, 52_000.0);
    assert!(
        found[0].message.contains("16100 PSMs"),
        "{}",
        found[0].message
    );
    assert!(found[0].message.contains("1500 proteins"));
    assert_eq!(found[0].evidence[0].path, "results.sage.parquet");
    sources.results_rows = None;
    assert!(run(&sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-ID-008"));
}

#[test]
fn the_search_space_lists_common_modifications_not_searched() {
    let mut sources = sources();
    sources.summary["provenance"]["metadata"]["config"]["database"]["enzyme"] = json!({
        "cleave_at": "KR", "restrict": "P", "c_terminal": null, "semi_enzymatic": false,
        "missed_cleavages": 2, "min_len": 7, "max_len": 50
    });
    let found = codes(&run(&sources), "SP-ID-009");
    assert_eq!(found.len(), 1);
    let message = &found[0].message;
    assert_eq!(found[0].severity, Severity::Info);
    assert!(found[0].measured.is_none());
    // C and M are searched (site-keyed style); the others are not.
    assert!(!message.contains("Oxidation"), "{message}");
    assert!(!message.contains("Carbamidomethyl"), "{message}");
    for name in [
        "Phospho (S, T, Y)",
        "Acetyl (protein N-term)",
        "Deamidated (N, Q)",
        "GlyGly (K)",
    ] {
        assert!(message.contains(name), "{name}: {message}");
    }
    assert!(message.contains("up to 2 missed cleavages"), "{message}");
    assert!(message.contains("fully specific"), "{message}");
    // No digestion, a non-specific digest, unlimited limits.
    for (cleave_at, said) in [("$", "no digestion"), ("", "non-specific")] {
        sources.summary["provenance"]["metadata"]["config"]["database"]["enzyme"] = json!({
            "cleave_at": cleave_at, "missed_cleavages": "unlimited", "min_len": 7,
            "max_len": "unlimited"
        });
        let message = codes(&run(&sources), "SP-ID-009")[0].message.clone();
        assert!(message.contains(said), "{cleave_at:?}: {message}");
        assert!(message.contains("unlimited missed cleavages"), "{message}");
        assert!(message.contains("7 residues or more"), "{message}");
    }
    // Named style: Phospho searched, so it is no longer listed.
    sources.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] = json!({
        "Phospho": {"mass": 79.966331, "sites": ["S", "T", "Y"]},
        "Acetyl": {"mass": 42.010565, "sites": ["["]}
    });
    let message = codes(&run(&sources), "SP-ID-009")[0].message.clone();
    assert!(!message.contains("Phospho"), "{message}");
    assert!(!message.contains("Acetyl"), "{message}");
    assert!(message.contains("Oxidation (M)"), "{message}");
}

#[test]
fn timstof_spectra_read_without_mobility_are_reported() {
    let mut sources = sources();
    sources.bruker_id_files = Some(vec!["b.mzML".into()]);
    let found = codes(&run(&sources), "SP-IO-006");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].scope.file.as_deref(), Some("b.mzML"));
    assert_eq!(found[0].scope.file_id, Some(1));
    assert!(found[0].requires_rerun);
    // Judged per file from the results, whatever the run-wide flag says.
    sources.summary["models"]["ion_mobility_observed"] = json!(true);
    assert_eq!(codes(&run(&sources), "SP-IO-006").len(), 1);
    // No mzML input (a .d is read with mobility): nothing to report.
    sources.summary["inputs"]["mzml_files"] = json!(0);
    assert!(codes(&run(&sources), "SP-IO-006").is_empty());
}

#[test]
fn contaminants_identical_to_target_proteins_are_reported() {
    let mut sources = sources();
    assert!(codes(&run(&sources), "SP-DB-004").is_empty());
    sources.contaminant_overlap = Some(ContaminantOverlap {
        contaminant_proteins: 380,
        identical: vec!["CON__P02768".into(), "CON__P04264".into()],
    });
    let found = codes(&run(&sources), "SP-DB-004");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].measured.as_ref().unwrap().value, 2.0);
    assert!(
        found[0].message.contains("CON__P02768"),
        "{}",
        found[0].message
    );
    assert!(found[0].message.contains("of 380"), "{}", found[0].message);
    sources.contaminant_overlap = None;
    assert!(run(&sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-DB-004"));
}

#[test]
fn a_tmt_search_is_told_reporter_impurities_are_not_corrected() {
    let mut sources = sources();
    assert!(codes(&run(&sources), "SP-QNT-006").is_empty());
    sources.summary["provenance"]["metadata"]["config"]["quant"] =
        json!({"tmt": "Tmt16", "lfq": false});
    let found = codes(&run(&sources), "SP-QNT-006");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, Severity::Info);
    assert!(found[0].message.contains("Tmt16"), "{}", found[0].message);
}

#[test]
fn a_fragment_tolerance_that_does_not_fit_the_analyzer_is_reported() {
    let mut sources = sources();
    // Orbitrap MS2 at +-20 ppm: fits.
    assert!(codes(&run(&sources), "SP-MASS-005").is_empty());
    // Ion-trap MS2 in one file searched at +-20 ppm.
    sources.summary["qc"]["acquisition"]["files"][1]["ms2_by_analyzer"] =
        json!({"ion_trap": 15000, "unknown": 2});
    let found = codes(&run(&sources), "SP-MASS-005");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].scope.kind, ScopeKind::Run);
    assert_eq!(found[0].measured.as_ref().unwrap().value, 20.0);
    assert!(
        found[0].message.contains("15000 ion-trap"),
        "{}",
        found[0].message
    );
    assert!(found[0].message.contains("b.mzML"), "{}", found[0].message);
    assert!(!found[0].message.contains("a.mzML"), "{}", found[0].message);
    // The run also has Orbitrap MS2, so one window cannot suit both: no patch.
    assert!(found[0].suggested_change.is_empty());
    // An all-ion-trap run: one finding for both files, with the Da window once.
    sources.summary["qc"]["acquisition"]["files"][0]["ms2_by_analyzer"] = json!({"ion_trap": 9000});
    let found = codes(&run(&sources), "SP-MASS-005");
    assert_eq!(found.len(), 1);
    assert!(
        found[0].message.contains("24000 ion-trap"),
        "{}",
        found[0].message
    );
    assert_eq!(
        found[0].suggested_change,
        vec![json!({"op": "replace", "path": "/fragment_tol", "value": {"da": [-0.5, 0.5]}})]
    );
    // An accurate analyzer searched with a wide Da window; an `other`
    // analyzer is not an ion trap, so the run is not mixed and keeps its patch.
    sources.summary["qc"]["acquisition"]["files"] = json!([
        {"file": "a.mzML", "ms2_by_analyzer": {"astral": 30000}},
        {"file": "b.mzML", "ms2_by_analyzer": {"other": 500}}
    ]);
    sources.summary["provenance"]["metadata"]["config"]["fragment_tol"] =
        json!({"da": [-0.5, 0.5]});
    let found = codes(&run(&sources), "SP-MASS-005");
    assert_eq!(found.len(), 1);
    assert_eq!(
        found[0].suggested_change,
        vec![json!({"op": "replace", "path": "/fragment_tol", "value": {"ppm": [-20.0, 20.0]}})]
    );
    // A summary written before the block existed: skipped.
    sources.summary["qc"]
        .as_object_mut()
        .unwrap()
        .remove("acquisition");
    assert!(run(&sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MASS-005"));
}

#[test]
fn a_modification_searched_on_some_sites_lists_the_others() {
    let mut sources = sources();
    sources.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] = json!({
        "Phospho": {"mass": 79.966331, "sites": ["S"]},
        "M": [15.994915]
    });
    let message = codes(&run(&sources), "SP-ID-009")[0].message.clone();
    assert!(message.contains("Phospho (T, Y)"), "{message}");
    assert!(!message.contains("Phospho (S"), "{message}");
    // Deamidation on N only: Q is left.
    sources.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] =
        json!({"N": [0.984016], "M": [15.994915]});
    let message = codes(&run(&sources), "SP-ID-009")[0].message.clone();
    assert!(message.contains("Deamidated (Q)"), "{message}");
}

/// A `results.sage.parquet` with the columns the findings read, one row per
/// (filename, scannr, ion_mobility, is_decoy, rank, spectrum_q).
fn write_results_parquet(path: &std::path::Path, rows: &[(&str, &str, f32, bool, i32, f32)]) {
    use parquet::data_type::{BoolType, ByteArray, ByteArrayType, FloatType, Int32Type};
    use parquet::file::{properties::WriterProperties, writer::SerializedFileWriter};
    use std::sync::Arc;
    let schema = Arc::new(
        parquet::schema::parser::parse_message_type(
            "message results { required binary filename (UTF8); required binary scannr (UTF8); \
             required float ion_mobility; required boolean is_decoy; required int32 rank; \
             required float spectrum_q; required binary peptide (UTF8); required float rt; \
             required float precursor_ppm; }",
        )
        .unwrap(),
    );
    let file = std::fs::File::create(path).unwrap();
    let mut writer =
        SerializedFileWriter::new(file, schema, Arc::new(WriterProperties::builder().build()))
            .unwrap();
    let mut group = writer.next_row_group().unwrap();
    let names = rows
        .iter()
        .map(|row| ByteArray::from(row.0))
        .collect::<Vec<_>>();
    let scans = rows
        .iter()
        .map(|row| ByteArray::from(row.1))
        .collect::<Vec<_>>();
    for values in [names, scans] {
        let mut column = group.next_column().unwrap().unwrap();
        column
            .typed::<ByteArrayType>()
            .write_batch(&values, None, None)
            .unwrap();
        column.close().unwrap();
    }
    let mut column = group.next_column().unwrap().unwrap();
    let mobility = rows.iter().map(|row| row.2).collect::<Vec<_>>();
    column
        .typed::<FloatType>()
        .write_batch(&mobility, None, None)
        .unwrap();
    column.close().unwrap();
    let mut column = group.next_column().unwrap().unwrap();
    let decoy = rows.iter().map(|row| row.3).collect::<Vec<_>>();
    column
        .typed::<BoolType>()
        .write_batch(&decoy, None, None)
        .unwrap();
    column.close().unwrap();
    let mut column = group.next_column().unwrap().unwrap();
    let rank = rows.iter().map(|row| row.4).collect::<Vec<_>>();
    column
        .typed::<Int32Type>()
        .write_batch(&rank, None, None)
        .unwrap();
    column.close().unwrap();
    let mut column = group.next_column().unwrap().unwrap();
    let q = rows.iter().map(|row| row.5).collect::<Vec<_>>();
    column
        .typed::<FloatType>()
        .write_batch(&q, None, None)
        .unwrap();
    column.close().unwrap();
    // peptide, rt and precursor_ppm, for the confident PSMs.
    let mut column = group.next_column().unwrap().unwrap();
    let peptides = rows
        .iter()
        .map(|row| ByteArray::from(format!("PEP{}K", row.1.len()).as_str()))
        .collect::<Vec<_>>();
    column
        .typed::<ByteArrayType>()
        .write_batch(&peptides, None, None)
        .unwrap();
    column.close().unwrap();
    for value in [12.5f32, -1.5] {
        let mut column = group.next_column().unwrap().unwrap();
        let values = vec![value; rows.len()];
        column
            .typed::<FloatType>()
            .write_batch(&values, None, None)
            .unwrap();
        column.close().unwrap();
    }
    group.close().unwrap();
    writer.close().unwrap();
}

#[test]
fn every_psm_of_a_file_decides_whether_it_lost_its_mobility() {
    let directory = TempDir::new("mobility-parquet");
    let summary = summary();
    std::fs::write(
        directory.path().join("run-summary.json"),
        serde_json::to_vec(&summary).unwrap(),
    )
    .unwrap();
    let mut rows = vec![
        ("a.mzML", "scan=1", 0.0, true, 1, 0.005),
        // A rank-2 decoy and a decoy above 1%: neither counts.
        ("a.mzML", "scan=2", 0.0, true, 2, 0.5),
        ("a.mzML", "scan=3", 0.0, true, 1, 0.5),
    ];
    // b.mzML: Bruker ids, no mobility anywhere. c.mzML: Bruker ids, its
    // mobility only after the first 20 PSMs: it kept its mobility.
    for n in 0..25 {
        rows.push((
            "b.mzML",
            "merged=1 frame=7 scanStart=1 scanEnd=9",
            0.0,
            false,
            1,
            0.001,
        ));
        let mobility = if n < 22 { 0.0 } else { 0.93 };
        rows.push((
            "c.mzML",
            "merged=2 frame=9 scanStart=3 scanEnd=8",
            mobility,
            false,
            1,
            0.001,
        ));
    }
    write_results_parquet(&directory.path().join("results.sage.parquet"), &rows);
    let read = read_directory(directory.path()).unwrap();
    assert_eq!(read.bruker_id_files, Some(vec!["b.mzML".to_string()]));
    // The same pass counts the decoys: one rank-1 decoy at q <= 0.01.
    assert_eq!(read.decoy_psms, Some(1));
    assert_eq!(read.results_rows, Some(("results.sage.parquet".into(), 53)));
    // The confident PSMs: the 50 rank-1 targets at q <= 0.01 of b and c.
    let psms = read.psms.unwrap();
    assert_eq!(psms.len(), 50);
    assert!(psms
        .iter()
        .all(|psm| psm.rt == 12.5 && psm.precursor_ppm == -1.5));
    assert_eq!(psms.iter().filter(|psm| psm.file == "b.mzML").count(), 25);
}

#[test]
fn decoys_are_neither_targets_nor_contaminants_wherever_the_tag_sits() {
    let directory = TempDir::new("decoy-tag");
    let targets = directory.path().join("targets.fasta");
    // A decoy with the tag inside the accession, as the search finds it.
    std::fs::write(
        &targets,
        ">sp|P02768|ALBU_HUMAN Albumin\nMKWVTF\n>sp|rev_P04264|K2C1 Decoy\nSRYGSRSSFQRSM\n",
    )
    .unwrap();
    let contaminants = directory.path().join("cont.fasta");
    std::fs::write(
        &contaminants,
        ">Cont_P04264 Reversed keratin\nSRYGSRSSFQRSM\n>Cont_P02768 Albumin\nMKWVTF\n>rev_Cont_P00761 Decoy\nKCYHAASVVWQSNILSGGCFHSG\n",
    )
    .unwrap();
    let mut summary = summary();
    summary["provenance"]["metadata"]["config"]["database"]["decoy_tag"] = json!("rev_");
    summary["provenance"]["metadata"]["fasta"] =
        json!({"path": url::Url::from_file_path(&targets).unwrap().as_str()});
    let input = crate::provenance::InputFile {
        role: Some("contaminant_fasta".into()),
        path: url::Url::from_file_path(&contaminants).unwrap().to_string(),
        ..Default::default()
    };
    summary["provenance"]["metadata"]["database_inputs"] =
        json!([serde_json::to_value(&input).unwrap()]);
    let read = sources_from(summary, &|_| None);
    assert_eq!(
        read.contaminant_overlap,
        Some(ContaminantOverlap {
            // The tagged decoy is not a contaminant protein.
            contaminant_proteins: 2,
            // Cont_P04264 matches only the decoy sp|rev_P04264, not a target.
            identical: vec!["Cont_P02768".into()],
        })
    );
}

#[test]
fn a_precursor_mass_error_that_drifts_within_a_file_is_reported() {
    let mut sources = sources();
    assert!(codes(&run(&sources), "SP-MASS-006").is_empty());
    // b.mzML drifts from -3 to +5 ppm over its gradient.
    for psm in sources.psms.as_mut().unwrap() {
        if psm.file == "b.mzML" {
            psm.precursor_ppm += -3.0 + 8.0 * psm.rt / 60.0;
        }
    }
    let found = codes(&run(&sources), "SP-MASS-006");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].scope.file.as_deref(), Some("b.mzML"));
    assert_eq!(found[0].severity, Severity::Info);
    let range = found[0].measured.as_ref().unwrap().value;
    assert!((6.0..8.5).contains(&range), "{range}");
    // mass_recalibration is off: the patch turns on linear recalibration.
    assert_eq!(
        found[0].suggested_change,
        vec![json!({"op": "replace", "path": "/mass_recalibration", "value": "linear"})]
    );
    // Too few PSMs to judge: skipped for that file, no finding.
    sources
        .psms
        .as_mut()
        .unwrap()
        .retain(|psm| psm.file != "b.mzML" || psm.rt < 6.0);
    // 40 PSMs left, drifting 10 ppm: still not judged.
    for psm in sources.psms.as_mut().unwrap() {
        if psm.file == "b.mzML" {
            psm.precursor_ppm = -5.0 + 10.0 * psm.rt / 6.0;
        }
    }
    assert!(codes(&run(&sources), "SP-MASS-006").is_empty());
    sources.psms = None;
    assert!(run(&sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MASS-006"));
}

#[test]
fn a_modification_whose_mass_errors_shift_or_split_is_reported() {
    let mut sources = self::sources();
    assert!(codes(&run(&sources), "SP-MOD-009").is_empty());
    // Oxidized M shifted by +2.5 ppm against the unmodified PSMs (spread
    // floored at 1 ppm).
    for psm in sources.psms.as_mut().unwrap() {
        if psm.peptide.contains("[+15.9949]") {
            psm.precursor_ppm += 2.5;
        }
    }
    let found = codes(&run(&sources), "SP-MOD-009");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, Severity::Info);
    assert!(
        found[0].message.contains("M[+15.9949]"),
        "{}",
        found[0].message
    );
    assert!(found[0].message.contains("shifted"), "{}", found[0].message);
    let shift = found[0].measured.as_ref().unwrap().value;
    assert!((2.0..3.0).contains(&shift), "{shift}");

    // Deamidated N: half its PSMs sit 0.0193 Da high (observed minus
    // calculated), as when the 13C peak of the unmodified peptide (+1.00335)
    // is called deamidated (+0.98402). Those PSMs have their own, larger
    // masses: the offset in Da comes from them, not the group's median.
    let mut sources = self::sources();
    let mut n = 0usize;
    for psm in sources.psms.as_mut().unwrap() {
        if !psm.peptide.contains('[') && psm.file == "a.mzML" && n < 160 {
            psm.peptide = format!("PEPN[+0.9840]TIDE{n}K");
            if n.is_multiple_of(2) {
                psm.expmass += 1500.0;
                psm.precursor_ppm += 0.019335 / psm.expmass * 1e6;
            }
            n += 1;
        }
    }
    let found = codes(&run(&sources), "SP-MOD-009");
    assert_eq!(found.len(), 1, "{found:#?}");
    let message = &found[0].message;
    assert!(message.contains("N[+0.9840]"), "{message}");
    assert!(message.contains("two populations"), "{message}");
    assert!(message.contains("consistent with"), "{message}");
    assert!(message.contains("called deamidated"), "{message}");
    assert!(!message.contains("sulfation"), "{message}");

    // The same offset with the opposite sign (observed lighter than
    // calculated) is not that confusion.
    let mut sources = self::sources();
    let mut n = 0usize;
    for psm in sources.psms.as_mut().unwrap() {
        if !psm.peptide.contains('[') && psm.file == "a.mzML" && n < 160 {
            psm.peptide = format!("PEPN[+0.9840]TIDE{n}K");
            if n.is_multiple_of(2) {
                psm.expmass += 1500.0;
                psm.precursor_ppm -= 0.019335 / psm.expmass * 1e6;
            }
            n += 1;
        }
    }
    let found = codes(&run(&sources), "SP-MOD-009");
    assert_eq!(found.len(), 1, "{found:#?}");
    let message = &found[0].message;
    assert!(message.contains("two populations"), "{message}");
    assert!(message.contains("matching no known"), "{message}");

    // Fewer than 50 PSMs of a modification: not judged.
    let mut sources = self::sources();
    let mut n = 0;
    for psm in sources.psms.as_mut().unwrap() {
        if !psm.peptide.contains('[') && n < 40 {
            psm.peptide = format!("PEPK[+114.0429]TIDE{n}K");
            psm.precursor_ppm += 9.0;
            n += 1;
        }
    }
    assert!(codes(&run(&sources), "SP-MOD-009").is_empty());
    sources.psms = None;
    assert!(run(&sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MOD-009"));
}

#[test]
fn modifications_are_read_from_the_peptide_as_written() {
    assert_eq!(
        peptide_modifications("[+42.0106]-M[Oxidation]PEPC[+57.0215]K-[-0.9840]"),
        [
            ("N-term".to_string(), "+42.0106".to_string()),
            ("M".to_string(), "Oxidation".to_string()),
            ("C".to_string(), "+57.0215".to_string()),
            ("C-term".to_string(), "-0.9840".to_string()),
        ]
    );
    assert!(peptide_modifications("PEPTIDEK").is_empty());
}

#[test]
fn files_with_different_offsets_do_not_look_like_two_populations() {
    let mut sources = sources();
    // b.mzML sits 8 ppm above a.mzML, modified and unmodified alike.
    for psm in sources.psms.as_mut().unwrap() {
        if psm.file == "b.mzML" {
            psm.precursor_ppm += 8.0;
        }
    }
    assert!(codes(&run(&sources), "SP-MOD-009").is_empty());
}

#[test]
fn a_second_population_is_reported_only_when_it_is_separate() {
    // A modification whose PSMs are a narrow core with wide tails at the
    // same centre: one population, not two.
    let mut sources = sources();
    for psm in sources.psms.as_mut().unwrap() {
        if psm.peptide.contains("[+15.9949]") && (psm.expmass as usize).is_multiple_of(3) {
            psm.precursor_ppm = 0.5 + 6.0 * jitter(psm.expmass as usize);
        }
    }
    assert!(codes(&run(&sources), "SP-MOD-009").is_empty());
    // A third of them 4 ppm low: separate, and matching no known confusion.
    let mut sources = self::sources();
    for psm in sources.psms.as_mut().unwrap() {
        if psm.peptide.contains("[+15.9949]") && (psm.expmass as usize).is_multiple_of(3) {
            psm.precursor_ppm -= 4.0;
        }
    }
    let found = codes(&run(&sources), "SP-MOD-009");
    assert_eq!(found.len(), 1, "{found:#?}");
    assert!(
        found[0].message.contains("matching no known"),
        "{}",
        found[0].message
    );
}

#[test]
fn gly_gly_sites_on_n_terminal_lysines_are_reported_as_possible_over_alkylation() {
    // 60 Gly-Gly K PSMs, 40 of them on the peptide's first residue.
    let with_gg = |first: usize, internal: usize| {
        let mut sources = sources();
        sources.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] =
            json!({"M": [15.994915], "K": [114.042927]});
        let psms = sources.psms.as_mut().unwrap();
        for (n, psm) in psms
            .iter_mut()
            .filter(|psm| !psm.peptide.contains('['))
            .enumerate()
        {
            if n < first {
                psm.peptide = format!("K[+114.0429]PEPTIDE{n}R");
                psm.stripped = format!("KPEPTIDE{n}R");
            } else if n < first + internal {
                psm.peptide = format!("PEPK[+114.0429]TIDE{n}R");
                psm.stripped = format!("PEPKTIDE{n}R");
            }
        }
        sources
    };
    let found = codes(&run(&with_gg(40, 20)), "SP-MOD-007");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, Severity::Info);
    let share = found[0].measured.as_ref().unwrap().value;
    assert!((66.0..67.0).contains(&share), "{share}");
    assert!(
        found[0].message.contains("consistent with"),
        "{}",
        found[0].message
    );
    // Mostly internal: what Gly-Gly does (it blocks the cleavage at its K).
    assert!(codes(&run(&with_gg(10, 50)), "SP-MOD-007").is_empty());
    // Too few to judge.
    assert!(codes(&run(&with_gg(20, 5)), "SP-MOD-007").is_empty());
    // Gly-Gly not searched (a heavy-K label is): nothing to judge.
    assert!(codes(&run(&sources()), "SP-MOD-007").is_empty());
    let mut unsearched = with_gg(40, 20);
    unsearched.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] =
        json!({"K": [8.014199]});
    assert!(codes(&run(&unsearched), "SP-MOD-007").is_empty());
    // A named Gly-Gly modification is recognized by its recorded mass.
    let mut named = with_gg(40, 20);
    named.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] =
        json!({"GlyGly": {"mass": 114.042927, "sites": ["K"]}});
    for psm in named.psms.as_mut().unwrap() {
        psm.peptide = psm.peptide.replace("[+114.0429]", "[GlyGly]");
    }
    assert_eq!(codes(&run(&named), "SP-MOD-007").len(), 1);
}

/// Confident PSMs for `proteins` proteins of a species, each with
/// `peptides` peptides.
fn species_psms(species: &str, proteins: usize, peptides: usize, q: f64) -> Vec<Psm> {
    let mut psms = Vec::new();
    for protein in 0..proteins {
        for peptide in 0..peptides {
            psms.push(Psm {
                file: "a.mzML".into(),
                peptide: format!("{species}PEP{protein}X{peptide}K"),
                stripped: format!("{species}PEP{protein}X{peptide}K"),
                proteins: format!("sp|Q{protein:05}|P{protein}_{species}"),
                rt: 10.0,
                precursor_ppm: 0.5,
                calibrated_ppm: f64::NAN,
                expmass: 1500.0,
                protein_q: q,
                contaminant: false,
                first_site: None,
            });
        }
    }
    psms
}

#[test]
fn a_minor_species_resting_on_single_peptides_is_reported() {
    let mut sources = sources();
    // 400 human proteins with 3 peptides each; 30 E. coli proteins, 24 of
    // them on one peptide.
    let mut psms = species_psms("HUMAN", 400, 3, 0.001);
    psms.extend(species_psms("ECOLI", 24, 1, 0.008));
    psms.extend(
        species_psms("ECOLI", 6, 2, 0.002)
            .into_iter()
            .map(|mut psm| {
                psm.proteins = psm.proteins.replace("|Q", "|R");
                psm.peptide += "R";
                psm.stripped += "R";
                psm
            }),
    );
    sources.psms = Some(psms.clone());
    let found = codes(&run(&sources), "SP-DB-005");
    assert_eq!(found.len(), 1, "{found:#?}");
    assert_eq!(found[0].severity, Severity::Info);
    assert_eq!(found[0].measured.as_ref().unwrap().value, 80.0);
    assert!(found[0].message.contains("ECOLI"), "{}", found[0].message);
    assert!(
        found[0].message.contains("30 proteins"),
        "{}",
        found[0].message
    );
    // Contaminant PSMs and proteins above 1% protein FDR do not count.
    let mut contaminated = psms.clone();
    for psm in contaminated
        .iter_mut()
        .filter(|psm| psm.proteins.ends_with("_ECOLI"))
    {
        psm.contaminant = true;
    }
    sources.psms = Some(contaminated);
    assert!(codes(&run(&sources), "SP-DB-005").is_empty());
    let mut above_fdr = psms.clone();
    for psm in above_fdr.iter_mut().filter(|psm| psm.protein_q == 0.008) {
        psm.protein_q = 0.05;
    }
    sources.psms = Some(above_fdr);
    assert!(codes(&run(&sources), "SP-DB-005").is_empty());
    // The same species well supported: no finding.
    let mut supported = species_psms("HUMAN", 400, 3, 0.001);
    supported.extend(species_psms("ECOLI", 30, 3, 0.001));
    sources.psms = Some(supported);
    assert!(codes(&run(&sources), "SP-DB-005").is_empty());
    // Weak everywhere: the largest species is 70% single-peptide too, so
    // the minor one's 80% is not singled out.
    let mut everywhere = species_psms("HUMAN", 280, 1, 0.001);
    everywhere.extend(
        species_psms("HUMAN", 120, 3, 0.001)
            .into_iter()
            .map(|mut psm| {
                psm.proteins = psm.proteins.replace("|Q", "|S");
                psm.peptide += "S";
                psm.stripped += "S";
                psm
            }),
    );
    everywhere.extend(
        psms.iter()
            .filter(|psm| psm.proteins.ends_with("_ECOLI"))
            .cloned(),
    );
    sources.psms = Some(everywhere);
    assert!(codes(&run(&sources), "SP-DB-005").is_empty());
    // A species with too few proteins to judge.
    let mut few = species_psms("HUMAN", 400, 3, 0.001);
    few.extend(species_psms("ECOLI", 9, 1, 0.008));
    sources.psms = Some(few);
    assert!(codes(&run(&sources), "SP-DB-005").is_empty());
}

/// An `lfq.parquet` with (peptide, filename, apex_rt, intensity, is_decoy).
fn write_lfq_parquet(path: &std::path::Path, rows: &[(&str, &str, f32, f64, bool)]) {
    use parquet::data_type::{BoolType, ByteArray, ByteArrayType, DoubleType, FloatType};
    use parquet::file::{properties::WriterProperties, writer::SerializedFileWriter};
    use std::sync::Arc;
    let schema = Arc::new(
        parquet::schema::parser::parse_message_type(
            "message lfq { required binary peptide (UTF8); required binary filename (UTF8); \
             required float apex_rt; required double intensity; required boolean is_decoy; }",
        )
        .unwrap(),
    );
    let file = std::fs::File::create(path).unwrap();
    let mut writer =
        SerializedFileWriter::new(file, schema, Arc::new(WriterProperties::builder().build()))
            .unwrap();
    let mut group = writer.next_row_group().unwrap();
    for text in [
        rows.iter()
            .map(|row| ByteArray::from(row.0))
            .collect::<Vec<_>>(),
        rows.iter()
            .map(|row| ByteArray::from(row.1))
            .collect::<Vec<_>>(),
    ] {
        let mut column = group.next_column().unwrap().unwrap();
        column
            .typed::<ByteArrayType>()
            .write_batch(&text, None, None)
            .unwrap();
        column.close().unwrap();
    }
    let mut column = group.next_column().unwrap().unwrap();
    let apex = rows.iter().map(|row| row.2).collect::<Vec<_>>();
    column
        .typed::<FloatType>()
        .write_batch(&apex, None, None)
        .unwrap();
    column.close().unwrap();
    let mut column = group.next_column().unwrap().unwrap();
    let intensity = rows.iter().map(|row| row.3).collect::<Vec<_>>();
    column
        .typed::<DoubleType>()
        .write_batch(&intensity, None, None)
        .unwrap();
    column.close().unwrap();
    let mut column = group.next_column().unwrap().unwrap();
    let decoy = rows.iter().map(|row| row.4).collect::<Vec<_>>();
    column
        .typed::<BoolType>()
        .write_batch(&decoy, None, None)
        .unwrap();
    column.close().unwrap();
    group.close().unwrap();
    writer.close().unwrap();
}

#[test]
fn one_lfq_feature_credited_to_two_peptides_is_reported() {
    let directory = TempDir::new("lfq-shared");
    std::fs::write(
        directory.path().join("run-summary.json"),
        serde_json::to_vec(&summary()).unwrap(),
    )
    .unwrap();
    let mut rows = Vec::new();
    let names = (0..40).map(|n| format!("PEPTIDE{n}K")).collect::<Vec<_>>();
    let others = (0..40).map(|n| format!("OTHER{n}R")).collect::<Vec<_>>();
    for n in 0..40 {
        rows.push((
            names[n].as_str(),
            "a.mzML",
            n as f32,
            1000.0 + n as f64,
            false,
        ));
        // The first 12 have a second peptide on the same trace.
        if n < 12 {
            rows.push((
                others[n].as_str(),
                "a.mzML",
                n as f32,
                1000.0 + n as f64,
                false,
            ));
        }
        // Same trace in another file is another feature; a decoy, or an
        // unquantified row (intensity 0), shares nothing.
        rows.push((
            others[n].as_str(),
            "b.mzML",
            n as f32,
            1000.0 + n as f64,
            false,
        ));
        rows.push(("DECOY", "a.mzML", 39.0, 1039.0, true));
        rows.push(("ZERO", "a.mzML", 38.0, 0.0, false));
        rows.push(("ZERO2", "a.mzML", 38.0, 0.0, false));
    }
    write_lfq_parquet(&directory.path().join("lfq.parquet"), &rows);
    let read = read_directory(directory.path()).unwrap();
    let lfq = read.lfq_features.clone().unwrap();
    assert_eq!(lfq.shared.len(), 12);
    assert_eq!(lfq.shared[0].0, "a.mzML");
    assert!(lfq.shared.iter().all(|(_, peptides)| peptides.len() == 2));
    let found = codes(&run(&read), "SP-QNT-004");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, Severity::Info);
    assert_eq!(found[0].measured.as_ref().unwrap().value, 12.0);
    assert!(found[0].message.contains("OTHER0R"), "{}", found[0].message);
    // Fewer than 10 shared features: not reported.
    let mut sources = sources();
    sources.lfq_features = Some(LfqFeatures {
        features: 5000,
        shared: lfq.shared[..9].to_vec(),
    });
    assert!(codes(&run(&sources), "SP-QNT-004").is_empty());
}

/// Isolation purity for b.mzML in the summary's `qc.acquisition`.
fn with_isolation(sources: &mut Sources, judged: u64, below_75: f64, below_50: f64) {
    sources.summary["qc"]["acquisition"]["files"][1]["isolation"] = json!({
        "ms2_judged": judged, "median_purity_pct": 70.0,
        "ms2_below_75_pct": below_75, "ms2_below_50_pct": below_50
    });
}

#[test]
fn co_isolated_precursors_left_unsearched_are_reported() {
    let mut sources = sources();
    assert!(codes(&run(&sources), "SP-ID-007").is_empty());
    with_isolation(&mut sources, 20000, 55.0, 30.0);
    let found = codes(&run(&sources), "SP-ID-007");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].scope.file.as_deref(), Some("b.mzML"));
    assert_eq!(found[0].severity, Severity::Info);
    assert_eq!(found[0].measured.as_ref().unwrap().value, 55.0);
    assert_eq!(
        found[0].suggested_change,
        vec![json!({"op": "replace", "path": "/chimera", "value": true})]
    );
    // Searched for a second peptide already: nothing to suggest.
    sources.summary["provenance"]["metadata"]["config"]["chimera"] = json!(true);
    assert!(codes(&run(&sources), "SP-ID-007").is_empty());
    sources.summary["provenance"]["metadata"]["config"]["chimera"] = json!(false);
    // Below the share, or too few spectra judged: no finding.
    with_isolation(&mut sources, 20000, 25.0, 10.0);
    assert!(codes(&run(&sources), "SP-ID-007").is_empty());
    with_isolation(&mut sources, 400, 55.0, 30.0);
    assert!(codes(&run(&sources), "SP-ID-007").is_empty());
}

#[test]
fn tmt_reporters_from_impure_ms2_isolation_are_reported() {
    let mut sources = sources();
    with_isolation(&mut sources, 20000, 55.0, 30.0);
    // Not a TMT search: nothing to say.
    assert!(codes(&run(&sources), "SP-QNT-007").is_empty());
    sources.summary["provenance"]["metadata"]["config"]["quant"] =
        json!({"tmt": "Tmt16", "tmt_settings": {"level": 2, "sn": false}});
    let found = codes(&run(&sources), "SP-QNT-007");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].scope.file.as_deref(), Some("b.mzML"));
    assert_eq!(found[0].measured.as_ref().unwrap().value, 30.0);
    assert!(
        found[0].message.contains("compress"),
        "{}",
        found[0].message
    );
    // Reporters read at MS3 (SPS): co-isolation at MS2 does not reach them.
    sources.summary["provenance"]["metadata"]["config"]["quant"]["tmt_settings"]["level"] =
        json!(3);
    assert!(codes(&run(&sources), "SP-QNT-007").is_empty());
    sources.summary["provenance"]["metadata"]["config"]["quant"]["tmt_settings"]["level"] =
        json!(2);
    with_isolation(&mut sources, 20000, 30.0, 10.0);
    assert!(codes(&run(&sources), "SP-QNT-007").is_empty());
    with_isolation(&mut sources, 300, 55.0, 30.0);
    assert!(codes(&run(&sources), "SP-QNT-007").is_empty());
}

#[test]
fn mass_error_noise_without_drift_is_not_reported() {
    // 200 PSMs (20 per bin) with a 5 ppm spread and no drift: the medians
    // of ten bins span 3-5 ppm by chance alone.
    let mut sources = sources();
    let psms = sources.psms.as_mut().unwrap();
    psms.retain(|psm| psm.file == "a.mzML");
    psms.truncate(200);
    for (n, psm) in psms.iter_mut().enumerate() {
        psm.rt = n as f64 * 0.3;
        psm.precursor_ppm = 1.0 + 9.0 * jitter(n * 31 + 5);
    }
    assert!(codes(&run(&sources), "SP-MASS-006").is_empty());
}

#[test]
fn a_drift_that_is_not_a_trend_gets_no_linear_patch() {
    // A U-shaped error: +4 ppm at both ends of the gradient, 0 in the middle.
    let mut sources = sources();
    for psm in sources.psms.as_mut().unwrap() {
        if psm.file == "b.mzML" {
            psm.precursor_ppm += 4.0 * ((psm.rt - 30.0) / 30.0).powi(2) * 2.0;
        }
    }
    let found = codes(&run(&sources), "SP-MASS-006");
    assert_eq!(found.len(), 1);
    assert!(
        found[0].suggested_change.is_empty(),
        "{:?}",
        found[0].suggested_change
    );
    assert!(
        found[0].message.contains("not a linear trend"),
        "{}",
        found[0].message
    );
}

#[test]
fn a_drift_already_corrected_by_recalibration_is_not_reported() {
    let mut sources = sources();
    for psm in sources.psms.as_mut().unwrap() {
        if psm.file == "b.mzML" {
            // Raw errors drift; the recalibrated ones are flat.
            psm.calibrated_ppm = psm.precursor_ppm;
            psm.precursor_ppm += -3.0 + 8.0 * psm.rt / 60.0;
        }
    }
    sources.summary["provenance"]["metadata"]["config"]["mass_recalibration"] = json!("linear");
    assert!(codes(&run(&sources), "SP-MASS-006").is_empty());
    // Static recalibration corrects an offset, not a drift: reported, and
    // the patch moves it to linear.
    for psm in sources.psms.as_mut().unwrap() {
        if psm.file == "b.mzML" {
            psm.calibrated_ppm = psm.precursor_ppm - 1.0;
        }
    }
    sources.summary["provenance"]["metadata"]["config"]["mass_recalibration"] = json!("static");
    let found = codes(&run(&sources), "SP-MASS-006");
    assert_eq!(found.len(), 1);
    assert_eq!(
        found[0].suggested_change,
        vec![json!({"op": "replace", "path": "/mass_recalibration", "value": "linear"})]
    );
}

#[test]
fn static_modifications_belong_to_the_reference() {
    // A TMT run: every peptide carries the static label on its N-terminus
    // and lysines, written into the peptide. They are the reference, not a
    // modification; oxidized M is still compared with them.
    let mut sources = sources();
    sources.summary["provenance"]["metadata"]["config"]["database"]["static_mods"] =
        json!({"C": 57.021465, "^": 229.162932, "K": 229.162932});
    for psm in sources.psms.as_mut().unwrap() {
        psm.peptide = format!(
            "[+229.1629]-{}",
            psm.peptide.replacen("K", "K[+229.1629]", 1)
        );
        if psm.peptide.contains("[+15.9949]") {
            psm.precursor_ppm += 2.5;
        }
    }
    let findings = run(&sources);
    assert!(!findings
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MOD-009"));
    let found = codes(&findings, "SP-MOD-009");
    assert_eq!(found.len(), 1, "{found:#?}");
    assert!(
        found[0].message.contains("M[+15.9949]"),
        "{}",
        found[0].message
    );
}

#[test]
fn a_file_with_too_few_reference_psms_is_left_out() {
    // c.mzML has 5 unmodified PSMs at +20 ppm and 60 oxidized ones at 0:
    // its 5 cannot set its baseline.
    let mut sources = sources();
    let psms = sources.psms.as_mut().unwrap();
    for n in 0..65usize {
        let oxidized = n >= 5;
        psms.push(Psm {
            file: "c.mzML".into(),
            peptide: if oxidized {
                format!("PEPM[+15.9949]C{n}K")
            } else {
                format!("PEPC{n}K")
            },
            stripped: format!("PEPC{n}K"),
            proteins: "sp|P00001|PROT1_HUMAN".into(),
            rt: n as f64,
            precursor_ppm: if oxidized {
                0.5 + jitter(n)
            } else {
                20.0 + jitter(n)
            },
            calibrated_ppm: f64::NAN,
            expmass: 1500.0,
            protein_q: 0.001,
            contaminant: false,
            first_site: None,
        });
    }
    assert!(codes(&run(&sources), "SP-MOD-009").is_empty());
}

#[test]
fn two_populations_shared_with_the_reference_are_not_reported() {
    // Every PSM of the run, modified or not, has two populations (a lock
    // mass lost for a third of the run): nothing specific to oxidation.
    let mut sources = sources();
    for psm in sources.psms.as_mut().unwrap() {
        if (psm.expmass as usize).is_multiple_of(3) {
            psm.precursor_ppm += 6.0;
        }
    }
    assert!(codes(&run(&sources), "SP-MOD-009").is_empty());
}

#[test]
fn co_isolation_is_not_judged_in_a_dia_run() {
    let mut sources = sources();
    with_isolation(&mut sources, 20000, 55.0, 30.0);
    assert_eq!(codes(&run(&sources), "SP-ID-007").len(), 1);
    sources.summary["provenance"]["metadata"]["config"]["wide_window"] = json!(true);
    let findings = run(&sources);
    assert!(codes(&findings, "SP-ID-007").is_empty());
    assert!(findings
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-ID-007"));
    sources.summary["provenance"]["metadata"]["config"]["wide_window"] = json!(false);
    sources.summary["provenance"]["metadata"]["config"]["dia"] = json!({"mode": "pseudo"});
    assert!(codes(&run(&sources), "SP-ID-007").is_empty());
}

#[test]
fn gly_gly_is_judged_on_distinct_sites_not_psms() {
    // 60 PSMs of 3 first-residue Gly-Gly peptides and 20 internal ones: by
    // PSMs 75% are first-residue, by distinct sites 3 of 23, too few to judge.
    let mut sources = sources();
    sources.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] =
        json!({"M": [15.994915], "K": [114.042927]});
    for (n, psm) in sources
        .psms
        .as_mut()
        .unwrap()
        .iter_mut()
        .filter(|psm| !psm.peptide.contains('['))
        .enumerate()
    {
        if n < 60 {
            psm.peptide = format!("K[+114.0429]PEPTIDE{}R", n % 3);
            psm.stripped = format!("KPEPTIDE{}R", n % 3);
            psm.proteins = format!("sp|Q{:05}|P{}_HUMAN", n % 3, n % 3);
        } else if n < 80 {
            psm.peptide = format!("PEPK[+114.0429]TIDE{n}R");
            psm.stripped = format!("PEPKTIDE{n}R");
            psm.proteins = format!("sp|R{n:05}|P{n}_HUMAN");
        }
    }
    assert!(codes(&run(&sources), "SP-MOD-007").is_empty());
}

#[test]
fn contaminant_entries_merged_into_the_fasta_are_not_a_species() {
    // No contaminant_fasta: the contaminants sit in the main FASTA as
    // Cont_ entries (serum albumin and friends, _BOVIN), most on one peptide.
    let mut sources = sources();
    let mut psms = species_psms("HUMAN", 400, 3, 0.001);
    psms.extend(
        species_psms("BOVIN", 30, 1, 0.005)
            .into_iter()
            .map(|mut psm| {
                psm.proteins = psm.proteins.replace("sp|", "Cont_");
                psm
            }),
    );
    sources.psms = Some(psms);
    assert!(codes(&run(&sources), "SP-DB-005").is_empty());
}

#[test]
fn a_thinned_sample_keeps_both_alternating_populations() {
    // 10,000 errors alternating between 0 and 8 ppm: an even stride of 2
    // would keep only one of them.
    let values = (0..10_000)
        .map(|n| if n % 2 == 0 { 0.0 } else { 8.0 })
        .collect::<Vec<_>>();
    let sample = thinned(&values, 5000);
    assert_eq!(sample.len(), 5000);
    let high = sample.iter().filter(|&&v| v > 4.0).count();
    assert!((2250..2750).contains(&high), "{high}");
    // Seeded: the same input gives the same sample.
    assert_eq!(sample, thinned(&values, 5000));
    // A short input is kept whole, in order.
    assert_eq!(thinned(&values[..10], 5000), values[..10].to_vec());
}

#[test]
fn gly_gly_is_judged_on_sites_not_peptide_strings() {
    // 20 first-residue sites, each seen as two peptidoforms (oxidized M, or
    // a missed cleavage running on past the site's context), and 5 internal
    // sites: 45 peptides but 25 sites, fewer than the 30 needed.
    let mut sources = sources();
    sources.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] =
        json!({"M": [15.994915], "K": [114.042927]});
    for (n, psm) in sources
        .psms
        .as_mut()
        .unwrap()
        .iter_mut()
        .filter(|psm| !psm.peptide.contains('['))
        .enumerate()
    {
        let site = n / 2;
        if n < 40 {
            psm.stripped = format!("KPEMTIDE{site}R");
            psm.proteins = format!("sp|Q{site:05}|P{site}_HUMAN");
            if n % 4 == 1 {
                psm.peptide = format!("K[+114.0429]PEM[+15.9949]TIDE{site}R");
            } else if n % 4 == 3 {
                psm.stripped = format!("KPEMTIDE{site}RAAK");
                psm.peptide = format!("K[+114.0429]PEMTIDE{site}RAAK");
            } else {
                psm.peptide = format!("K[+114.0429]PEMTIDE{site}R");
            }
        } else if n < 45 {
            psm.stripped = format!("PEPKTIDE{n}R");
            psm.proteins = format!("sp|R{n:05}|P{n}_HUMAN");
            psm.peptide = format!("PEPK[+114.0429]TIDE{n}R");
        }
    }
    assert!(codes(&run(&sources), "SP-MOD-007").is_empty());
}

#[test]
fn lfq_features_read_in_several_passes_match_one() {
    let directory = TempDir::new("lfq-passes");
    let names = (0..40).map(|n| format!("PEPTIDE{n}K")).collect::<Vec<_>>();
    let others = (0..40).map(|n| format!("OTHER{n}R")).collect::<Vec<_>>();
    let mut rows = Vec::new();
    for n in 0..40 {
        rows.push((
            names[n].as_str(),
            "a.mzML",
            n as f32,
            1000.0 + n as f64,
            false,
        ));
        if n < 12 {
            rows.push((
                others[n].as_str(),
                "a.mzML",
                n as f32,
                1000.0 + n as f64,
                false,
            ));
        }
    }
    let path = directory.path().join("lfq.parquet");
    write_lfq_parquet(&path, &rows);
    let reader =
        parquet::file::reader::SerializedFileReader::new(std::fs::File::open(&path).unwrap())
            .unwrap();
    let one = lfq_features_in_passes(&reader, usize::MAX).unwrap();
    // One row per pass bound: the 52 rows are split over many passes.
    let many = lfq_features_in_passes(&reader, 1).unwrap();
    assert_eq!(one.features, 40);
    assert_eq!(one.shared.len(), 12);
    assert_eq!(many.features, one.features);
    assert_eq!(many.shared, one.shared);
}

#[test]
fn residue_modifications_are_placed_on_the_unmodified_sequence() {
    let found = residue_modifications("[+42.0106]-K[+114.0429]PEM[+15.9949]K-[-0.9840]");
    assert_eq!(
        found,
        vec![
            (0, 'K', "+114.0429".to_string()),
            (3, 'M', "+15.9949".to_string()),
        ]
    );
    assert!(residue_modifications("PEPTIDEK").is_empty());
}

#[test]
fn a_wide_window_search_is_not_told_to_widen_its_precursor_window() {
    // Sweep t20, T04, T10, T22: a wide-window precursor error is the
    // distance from the window centre (tens of thousands of ppm).
    let mut sources = sources();
    sources.summary["recommended_tolerances"]["precursor"]["required_ppm"] = json!(48259.7);
    sources.summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(900.0);
    assert_eq!(codes(&run(&sources), "SP-MASS-001").len(), 1);
    sources.summary["provenance"]["metadata"]["config"]["wide_window"] = json!(true);
    let findings = run(&sources);
    assert!(codes(&findings, "SP-MASS-001").is_empty());
    assert!(findings
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MASS-001" && skip.reason.contains("wide-window")));
    // Nor told its precursor masses are offset.
    assert!(codes(&findings, "SP-MASS-002").is_empty(), "{findings:#?}");
}

#[test]
fn a_dia_acquisition_searched_as_dda_is_named_and_not_patched() {
    // Sweep T11: 74,557 MS2 spectra cycling through a few hundred windows,
    // searched without wide_window. SP-MASS-001 patched the precursor
    // window to +-50 ppm, which fixes nothing. A single-file run.
    let mut sources = sources();
    sources.qc = Some(Table::parse(&qc_tsv(&[("a.mzML", 74557, 5e10, 683, 0.9)])));
    sources.summary["recommended_tolerances"]["precursor"]["required_ppm"] = json!(23.3);
    sources.summary["qc"]["acquisition"]["files"] = json!([
        {"file": "a.mzML", "ms2_by_analyzer": {"astral": 74557}, "ms2_precursors": 300, "ms2_with_charge": 0}
    ]);
    let findings = run(&sources);
    assert!(codes(&findings, "SP-MASS-001").is_empty(), "{findings:#?}");
    assert!(findings
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MASS-001" && skip.reason.contains("DIA")));
    let id002 = codes(&findings, "SP-ID-002");
    assert_eq!(id002.len(), 1, "{id002:#?}");
    assert!(
        id002[0].message.contains("300 isolation windows")
            && id002[0].message.contains("wide_window"),
        "{}",
        id002[0].message
    );
    // A DDA file (one spectrum per precursor) is not one.
    sources.summary["qc"]["acquisition"]["files"][0]["ms2_precursors"] = json!(74000);
    assert_eq!(codes(&run(&sources), "SP-MASS-001").len(), 1);
}

#[test]
fn the_gradient_ramp_and_the_wash_are_not_a_dead_stretch() {
    let mut sources = sources();
    let table = |rows: &[(&str, &[(u32, u32)])]| {
        let mut text = "file\tbin\tms2_acquired\tms2_identified\tms1_tic\n".to_string();
        for (file, bins) in rows {
            for (bin, (acquired, identified)) in bins.iter().enumerate() {
                text += &format!("{file}\t{bin}\t{acquired}\t{identified}\t100\n");
            }
        }
        Table::parse(&text)
    };
    sources.gradient = Some(table(&[
        // Sweep t16: bin 1 is the ramp-up; bin 0 below it holds fewer.
        (
            "ramp.d",
            &[
                (1776, 1),
                (2979, 1123),
                (11474, 5776),
                (15845, 8167),
                (17681, 8709),
                (19041, 8986),
                (19925, 9708),
                (19498, 10080),
                (17869, 9543),
                (12970, 6410),
            ],
        ),
        // Sweep t03: elution ends at bin 5; bins 7-9 are the wash, where
        // PASEF picks noise again with nothing identified.
        (
            "wash.d",
            &[
                (2136, 0),
                (2125, 14),
                (2329, 287),
                (3981, 1390),
                (2558, 843),
                (410, 12),
                (182, 0),
                (1336, 0),
                (1431, 0),
                (1327, 0),
            ],
        ),
        // A spray failure mid-run: bins 4-5 lose their MS2 spectra.
        (
            "outage.d",
            &[
                (500, 10),
                (9000, 3000),
                (10000, 4000),
                (10000, 4000),
                (300, 20),
                (200, 10),
                (10000, 4000),
                (10000, 4000),
                (9000, 3000),
                (800, 5),
            ],
        ),
    ]));
    let findings = codes(&run(&sources), "SP-IO-002");
    assert_eq!(findings.len(), 1, "{findings:#?}");
    assert_eq!(findings[0].scope.file.as_deref(), Some("outage.d"));
    assert!(
        findings[0].message.contains("(4, 5)"),
        "{}",
        findings[0].message
    );
}

#[test]
fn repeated_precursors_are_judged_against_distinct_precursors() {
    // Sweep t26: msconvert wrote 112,891 MS2 spectra for 42,324 PASEF
    // precursors; 11,063 identified is 9.8% of spectra but 26% of
    // precursors, as the same acquisition read from the .d (24.7%).
    let mut sources = sources();
    sources.qc = Some(Table::parse(
        "file\tms2_spectra\tms1_tic\tpsms\tms2_identified\tms2_identified_pct\n\
         a.mzML\t112891\t5e10\t11093\t11063\t9.8\n\
         b.mzML\t21000\t5.2e10\t8100\t8100\t38.6\n",
    ));
    sources.summary["qc"]["acquisition"]["files"][0]["ms2_by_analyzer"] = json!({"tof": 112891});
    sources.summary["qc"]["acquisition"]["files"][0]["ms2_precursors"] = json!(42324);
    sources.summary["qc"]["acquisition"]["files"][1]["ms2_precursors"] = json!(20950);
    // Confident PSMs of `n` distinct precursors (observed masses) in a.mzML.
    let psms = |n: usize| {
        let template = clean_psms()[0].clone();
        (0..n)
            .map(|i| Psm {
                expmass: 800.0 + i as f64 * 0.01,
                ..template.clone()
            })
            .collect::<Vec<_>>()
    };
    sources.psms = Some(psms(11000));
    assert!(codes(&run(&sources), "SP-ID-002").is_empty());
    // A low rate is still found, against the precursors, and says so.
    sources.qc = Some(Table::parse(
        "file\tms2_spectra\tms1_tic\tpsms\tms2_identified\tms2_identified_pct\n\
         a.mzML\t112891\t5e10\t2000\t2000\t1.8\n\
         b.mzML\t21000\t5.2e10\t8100\t8100\t38.6\n",
    ));
    sources.psms = Some(psms(2000));
    let found = codes(&run(&sources), "SP-ID-002");
    assert_eq!(found.len(), 1);
    let measure = found[0].measured.as_ref().unwrap();
    assert_eq!(measure.name, "ms2_identified_per_precursor_pct");
    assert!((measure.value - 100.0 * 2000.0 / 42324.0).abs() < 1e-9);
    assert!(
        found[0].message.contains("2.7 spectra each"),
        "{}",
        found[0].message
    );
    // Without a precursor count (an older summary), spectra decide.
    for file in [0, 1] {
        sources.summary["qc"]["acquisition"]["files"][file]
            .as_object_mut()
            .unwrap()
            .remove("ms2_precursors");
    }
    let found = codes(&run(&sources), "SP-ID-002");
    assert_eq!(
        found[0].measured.as_ref().unwrap().name,
        "ms2_identified_pct"
    );
}

#[test]
fn a_fragment_window_the_errors_reach_well_past_is_reported() {
    let mut sources = sources();
    // Sweep t08: a clean timsTOF run needs 33.8 ppm at +-20 ppm (1.69 x).
    sources.summary["recommended_tolerances"]["fragment"]["required_ppm"] = json!(33.8);
    sources.summary["recommended_tolerances"]["fragment"]["recommended_ppm"] = json!(50.0);
    assert!(codes(&run(&sources), "SP-MASS-007").is_empty());
    // Sweep t37: the same file at +-8 ppm needs 18.4 ppm (2.3 x).
    sources.summary["provenance"]["metadata"]["config"]["fragment_tol"] =
        json!({"ppm": [-8.0, 8.0]});
    sources.summary["recommended_tolerances"]["fragment"]["required_ppm"] = json!(18.4);
    sources.summary["recommended_tolerances"]["fragment"]["recommended_ppm"] = json!(20.0);
    let found = codes(&run(&sources), "SP-MASS-007");
    assert_eq!(found.len(), 1, "{found:#?}");
    assert_eq!(found[0].severity, Severity::Info);
    assert_eq!(found[0].confidence, None);
    assert_eq!(
        found[0].suggested_change,
        vec![json!({"op": "replace", "path": "/fragment_tol", "value": {"ppm": [-20.0, 20.0]}})]
    );
    // Just under twice the half-width is not reported.
    sources.summary["recommended_tolerances"]["fragment"]["required_ppm"] = json!(15.9);
    assert!(codes(&run(&sources), "SP-MASS-007").is_empty());
    // Too few confident PSMs to judge.
    sources.summary["recommended_tolerances"]["fragment"]["required_ppm"] = json!(18.4);
    sources.summary["recommended_tolerances"]["psms"] = json!(400);
    assert!(run(&sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MASS-007"));
    // Da windows are not judged.
    sources.summary["recommended_tolerances"]["psms"] = json!(5000);
    sources.summary["provenance"]["metadata"]["config"]["fragment_tol"] =
        json!({"da": [-0.02, 0.02]});
    assert!(run(&sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == "SP-MASS-007"));
}

#[test]
fn no_identification_at_all_is_a_warning_and_an_empty_run_an_error() {
    // Sweep T08, T09, T16, T21: single-file runs with 0 identified were
    // only `info`, with 0 errors and 0 warnings in the summary.
    let mut sources = sources();
    sources.qc = Some(Table::parse(&qc_tsv(&[
        ("a.mzML", 20000, 5e10, 8000, 40.0),
        ("b.mzML", 21000, 5.2e10, 0, 0.0),
    ])));
    let found = codes(&run(&sources), "SP-ID-002");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, Severity::Warning);
    assert!(
        found[0].message.contains("contributes nothing"),
        "{}",
        found[0].message
    );
    sources.qc = Some(Table::parse(&qc_tsv(&[
        ("a.mzML", 20000, 5e10, 0, 0.0),
        ("b.mzML", 21000, 5.2e10, 0, 0.0),
    ])));
    let found = codes(&run(&sources), "SP-ID-002");
    assert_eq!(found.len(), 2);
    assert!(found
        .iter()
        .all(|finding| finding.severity == Severity::Error));
    // A low rate above zero stays a validated `info`.
    sources.qc = Some(Table::parse(&qc_tsv(&[
        ("a.mzML", 20000, 5e10, 800, 4.0),
        ("b.mzML", 21000, 5.2e10, 8100, 38.6),
    ])));
    let found = codes(&run(&sources), "SP-ID-002");
    assert_eq!(
        (found[0].severity, found[0].confidence),
        (Severity::Info, Some(0.94))
    );
}

#[test]
fn a_fragment_tolerance_misfit_is_named_as_the_cause_of_few_identifications() {
    // Sweep T16: ion-trap MS2 at +-20 ppm, 0 PSMs; SP-MASS-005 named the
    // cause, SP-ID-002 said no other check did.
    let mut sources = sources();
    sources.qc = Some(Table::parse(&qc_tsv(&[
        ("a.mzML", 20000, 5e10, 8000, 40.0),
        ("b.mzML", 21000, 5.2e10, 0, 0.0),
    ])));
    sources.summary["qc"]["acquisition"]["files"][1]["ms2_by_analyzer"] =
        json!({"ion_trap": 21000});
    let findings = run(&sources);
    assert_eq!(codes(&findings, "SP-MASS-005").len(), 1);
    let id002 = codes(&findings, "SP-ID-002");
    assert!(
        id002[0].message.contains("SP-MASS-005"),
        "{}",
        id002[0].message
    );
}

#[test]
fn spectra_the_reader_left_out_are_a_warning() {
    // Sweep t08: 88 timsTOF MS1 frames failed to decode, logged one line
    // each and dropped, exit 0, no finding.
    let mut sources = sources();
    assert!(codes(&run(&sources), "SP-IO-007").is_empty());
    sources.summary["qc"]["acquisition"]["files"][1]["unreadable_spectra"] =
        json!({"ms1": 88, "ms2": 0});
    let found = codes(&run(&sources), "SP-IO-007");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, Severity::Warning);
    assert_eq!(found[0].scope.file.as_deref(), Some("b.mzML"));
    assert_eq!(found[0].scope.file_id, Some(1));
    assert_eq!(found[0].measured.as_ref().unwrap().value, 88.0);
    assert_eq!(
        found[0].evidence[0].pointer.as_deref(),
        Some("/qc/acquisition/files/1/unreadable_spectra")
    );
}

#[test]
fn without_identifications_a_low_bin_at_the_ramp_is_an_edge_not_a_dip() {
    // A gradient table without `ms2_identified` bounds the range by
    // acquired MS2. Sweep t16's ramp-up: bin 0 (1776) is in the range,
    // bin 1 (2979) is under a quarter of the typical bin, but nothing
    // above the cut precedes it.
    let mut sources = sources();
    let mut text = "file\tbin\tms2_acquired\tms1_tic\n".to_string();
    for (bin, acquired) in [
        1776, 2979, 11474, 15845, 17681, 19041, 19925, 19498, 17869, 12970,
    ]
    .iter()
    .enumerate()
    {
        text += &format!("ramp.d\t{bin}\t{acquired}\t100\n");
    }
    sources.gradient = Some(Table::parse(&text));
    let findings = codes(&run(&sources), "SP-IO-002");
    assert!(findings.is_empty(), "{findings:#?}");
}

#[test]
fn one_identification_in_a_million_spectra_is_not_an_empty_run() {
    // `ms2_identified_pct` is written to three decimals: 1 of 1,000,000
    // reads 0.000. The count decides whether anything was identified.
    let mut sources = sources();
    sources.qc = Some(Table::parse(
        "file\tms2_spectra\tms1_tic\tpsms\tms2_identified\tms2_identified_pct\n\
         a.mzML\t1000000\t5e10\t1\t1\t0.000\n",
    ));
    let found = codes(&run(&sources), "SP-ID-002");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, Severity::Info, "{found:#?}");
}

#[test]
fn a_wide_window_run_with_no_identification_is_still_reported() {
    let mut sources = sources();
    sources.summary["provenance"]["metadata"]["config"]["wide_window"] = json!(true);
    sources.qc = Some(Table::parse(&qc_tsv(&[("a.mzML", 10000, 5e10, 0, 0.0)])));
    let found = codes(&run(&sources), "SP-ID-002");
    assert_eq!(found.len(), 1, "{found:#?}");
    assert_eq!(found[0].severity, Severity::Error);
    // A low rate above zero is still not judged in a wide-window search.
    sources.qc = Some(Table::parse(&qc_tsv(&[("a.mzML", 10000, 5e10, 100, 1.0)])));
    assert!(codes(&run(&sources), "SP-ID-002").is_empty());
}

#[test]
fn a_dia_file_does_not_hide_a_clipped_window_in_the_dda_files() {
    let mut sources = sources();
    sources.summary["recommended_tolerances"]["precursor"]["required_ppm"] = json!(25.0);
    sources.summary["qc"]["acquisition"]["files"][0]["ms2_by_analyzer"] = json!({"astral": 100000});
    sources.summary["qc"]["acquisition"]["files"][0]["ms2_precursors"] = json!(100);
    sources.summary["qc"]["acquisition"]["files"][0]["ms2_with_charge"] = json!(0);
    sources.summary["qc"]["acquisition"]["files"][1]["ms2_precursors"] = json!(20900);
    let found = codes(&run(&sources), "SP-MASS-001");
    assert_eq!(found.len(), 1, "{found:#?}");
    // The run's estimate mixes in window distances: named, and no patch.
    assert!(found[0].message.contains("a.mzML"), "{}", found[0].message);
    assert!(found[0].suggested_change.is_empty());
    // Every file DIA: skipped.
    sources.summary["qc"]["acquisition"]["files"][1]["ms2_precursors"] = json!(100);
    sources.summary["qc"]["acquisition"]["files"][1]["ms2_with_charge"] = json!(0);
    assert!(codes(&run(&sources), "SP-MASS-001").is_empty());
}

#[test]
fn repeated_scans_count_identified_precursors_not_spectra() {
    // 100 precursors scanned 10 times each; all 10 scans of 5 precursors
    // identified: 50 spectra, 5% of the precursors.
    let mut sources = sources();
    sources.qc = Some(Table::parse(
        "file\tms2_spectra\tms1_tic\tpsms\tms2_identified\tms2_identified_pct\n\
         a.mzML\t1000\t5e10\t50\t50\t5.0\n",
    ));
    sources.summary["qc"]["acquisition"]["files"] = json!([
        {"file": "a.mzML", "ms2_by_analyzer": {"orbitrap": 1000}, "ms2_precursors": 100, "ms2_with_charge": 1000}
    ]);
    let mut psms = clean_psms();
    psms.retain(|psm| psm.file == "a.mzML");
    psms.truncate(50);
    for (n, psm) in psms.iter_mut().enumerate() {
        psm.expmass = 1500.0 + (n / 10) as f64;
    }
    sources.psms = Some(psms);
    let found = codes(&run(&sources), "SP-ID-002");
    assert_eq!(found.len(), 1, "{found:#?}");
    let measure = found[0].measured.as_ref().unwrap();
    assert_eq!(measure.name, "ms2_identified_per_precursor_pct");
    assert!((measure.value - 5.0).abs() < 1e-9, "{measure:?}");
}

#[test]
fn repeated_targeted_scans_with_a_charge_are_not_dia() {
    // PRM: each target fragmented 30 times, each scan with its charge.
    let mut sources = sources();
    sources.summary["recommended_tolerances"]["precursor"]["required_ppm"] = json!(25.0);
    sources.summary["qc"]["acquisition"]["files"][0]["ms2_precursors"] = json!(600);
    sources.summary["qc"]["acquisition"]["files"][0]["ms2_with_charge"] = json!(20000);
    let found = codes(&run(&sources), "SP-MASS-001");
    assert_eq!(found.len(), 1, "{found:#?}");
    assert!(!found[0].suggested_change.is_empty());
}

#[test]
fn a_gly_gly_site_is_its_protein_position_however_the_peptides_end() {
    // 10 first-residue sites, each seen as K[GG]AAAAR and as the longer
    // K[GG]AAAARPEPTIDER (a missed cleavage past the 7-residue context),
    // and 20 internal sites: 10 of 30 sites on the first residue. Keyed by
    // context the 10 sites count twice (20 of 40, 50%) and fire.
    let mut sources = sources();
    sources.summary["provenance"]["metadata"]["config"]["database"]["variable_mods"] =
        json!({"M": [15.994915], "K": [114.042927]});
    let template = clean_psms()[0].clone();
    let mut psms = Vec::new();
    for site in 0..10i64 {
        let protein = format!("sp|Q{site:05}|P{site}_HUMAN");
        for stripped in ["KAAAAR", "KAAAARPEPTIDER"] {
            psms.push(Psm {
                peptide: format!("K[+114.0429]{}", &stripped[1..]),
                stripped: stripped.into(),
                proteins: protein.clone(),
                first_site: Some((protein.clone(), 100)),
                ..template.clone()
            });
        }
    }
    for site in 0..20i64 {
        let protein = format!("sp|R{site:05}|P{site}_HUMAN");
        psms.push(Psm {
            peptide: "PEPK[+114.0429]TIDER".into(),
            stripped: "PEPKTIDER".into(),
            proteins: protein.clone(),
            first_site: Some((protein, 40)),
            ..template.clone()
        });
    }
    sources.psms = Some(psms);
    assert!(codes(&run(&sources), "SP-MOD-007").is_empty());
}
