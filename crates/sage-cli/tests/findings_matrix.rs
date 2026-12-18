//! Every finding code against real written outputs: for each code, a run where it fires and one
//! where it must not. The runs are the trimmed output directories of two real searches in
//! `tests/data/findings` (a Thermo Lumos `.raw` run and a Bruker timsTOF `.d` run; see the
//! README there). A firing case changes the one value its rule reads, in the written file
//! where it can (`run-summary.json`, a QC table) and in the read sources otherwise; the rest
//! of the run stays as the search wrote it. docs/findings.md lists these tests per code.

use sage_cli::findings::{
    diagnose, read_directory, ContaminantOverlap, Finding, Findings, Sources,
};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

const LUMOS: &str = "lumos";
const TIMS: &str = "tims";
const LUMOS_FILE: &str = "B191108_09_Lumos_AB_DE_165_Ec_dualHCD_ETD_1.raw";

/// A temporary copy of a fixture run, removed when dropped.
struct Run {
    dir: PathBuf,
}

impl Run {
    fn copy(name: &str) -> Run {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let source = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data/findings")
            .join(name);
        let dir = std::env::temp_dir().join(format!(
            "sage-findings-matrix-{}-{}-{name}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        std::fs::create_dir_all(&dir).unwrap();
        for entry in std::fs::read_dir(&source).unwrap() {
            let entry = entry.unwrap();
            std::fs::copy(entry.path(), dir.join(entry.file_name())).unwrap();
        }
        Run { dir }
    }

    /// Edit `run-summary.json`.
    fn summary(&self, edit: impl FnOnce(&mut Value)) -> &Self {
        let path = self.dir.join("run-summary.json");
        let mut value: Value = serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        edit(&mut value);
        std::fs::write(&path, serde_json::to_vec(&value).unwrap()).unwrap();
        self
    }

    /// Set `column` to `value` in the rows of a TSV table that `keep` selects.
    fn tsv(
        &self,
        table: &str,
        keep: impl Fn(&[&str], &[String]) -> bool,
        column: &str,
        value: &str,
    ) -> &Self {
        let path = self.dir.join(table);
        let text = std::fs::read_to_string(&path).unwrap();
        let mut lines = text.lines();
        let header = lines.next().unwrap().split('\t').collect::<Vec<_>>();
        let index = header.iter().position(|name| *name == column).unwrap();
        let mut out = header.join("\t") + "\n";
        let mut changed = 0;
        for line in lines {
            let mut cells = line.split('\t').map(str::to_string).collect::<Vec<_>>();
            if keep(&header, &cells) {
                cells[index] = value.to_string();
                changed += 1;
            }
            out += &(cells.join("\t") + "\n");
        }
        assert!(changed > 0, "no row of {table} selected");
        std::fs::write(&path, out).unwrap();
        self
    }

    /// Add `copies` replicate files to the run's per-file tables and
    /// summary: the real file's rows under the names `rep1.raw`, ... The
    /// cross-file checks compare a file with the others of its run.
    fn replicate(&self, copies: usize) -> &Self {
        for table in [
            "qc.tsv",
            "qc.gradient.tsv",
            "qc.composition.tsv",
            "digestion.tsv",
        ] {
            let path = self.dir.join(table);
            let text = std::fs::read_to_string(&path).unwrap();
            let mut out = String::new();
            let mut extra = String::new();
            for (n, line) in text.lines().enumerate() {
                out += &(line.to_string() + "\n");
                let (file, rest) = line.split_once('\t').unwrap();
                if n > 0 && file != "total" {
                    for copy in 1..=copies {
                        extra += &format!("rep{copy}.raw\t{rest}\n");
                    }
                }
            }
            std::fs::write(&path, out + &extra).unwrap();
        }
        self.summary(|summary| {
            for pointer in ["/qc/digestion/files", "/qc/acquisition/files"] {
                if let Some(files) = summary.pointer_mut(pointer).and_then(Value::as_array_mut) {
                    let first = files[0].clone();
                    for copy in 1..=copies {
                        let mut entry = first.clone();
                        entry["file"] = json!(format!("rep{copy}.raw"));
                        // The results table holds no PSMs of a replicate, so
                        // its identified precursors cannot be counted: judge
                        // it on spectra, as a summary without the count is.
                        if let Some(entry) = entry.as_object_mut() {
                            entry.remove("ms2_precursors");
                        }
                        files.push(entry);
                    }
                }
            }
        })
    }

    fn sources(&self) -> Sources {
        read_directory(&self.dir).unwrap()
    }
}

impl Drop for Run {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

fn config(summary: &mut Value) -> &mut Value {
    summary.pointer_mut("/provenance/metadata/config").unwrap()
}

/// The findings of `code`, after checking that it was judged (run, not
/// skipped) unless `may_skip`.
fn fired(sources: &Sources, code: &str) -> Vec<Finding> {
    let findings = run(sources);
    assert!(
        findings.checks_run.iter().any(|c| c == code),
        "{code} was not run: {:?}",
        findings
            .checks_skipped
            .iter()
            .find(|skip| skip.code == code)
    );
    findings
        .findings
        .into_iter()
        .filter(|f| f.code == code)
        .collect()
}

fn run(sources: &Sources) -> Findings {
    diagnose(sources, "test")
}

fn skipped(sources: &Sources, code: &str) -> bool {
    run(sources)
        .checks_skipped
        .iter()
        .any(|skip| skip.code == code)
}

fn file_is(name: &'static str) -> impl Fn(&[&str], &[String]) -> bool {
    move |_, cells| cells[0] == name
}

fn residue_is(residue: &'static str) -> impl Fn(&[&str], &[String]) -> bool {
    move |header, cells| {
        let index = header.iter().position(|name| *name == "residue").unwrap();
        cells[0] != "total" && cells[index] == residue
    }
}

fn bin_is(bin: &'static str) -> impl Fn(&[&str], &[String]) -> bool {
    move |_, cells| cells[1] == bin
}

// --- Run warnings ------------------------------------------------------------------------

fn with_warning(code: &str) -> Run {
    let run = Run::copy(LUMOS);
    run.summary(|summary| {
        summary["warnings"] = json!([{"code": code, "message": "from the run"}]);
    });
    run
}

#[test]
fn sp_id_000_fires_on_a_run_without_decoys() {
    assert_eq!(
        fired(
            &with_warning("database_without_decoys").sources(),
            "SP-ID-000"
        )
        .len(),
        1
    );
}

#[test]
fn sp_id_000_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-ID-000").is_empty());
}

#[test]
fn sp_id_003_fires_on_a_model_fallback() {
    assert_eq!(
        fired(
            &with_warning("discriminant_model_fallback").sources(),
            "SP-ID-003"
        )
        .len(),
        1
    );
}

#[test]
fn sp_id_003_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-ID-003").is_empty());
}

#[test]
fn sp_con_001_fires_on_polymer_contamination() {
    assert_eq!(
        fired(
            &with_warning("polymer_contamination").sources(),
            "SP-CON-001"
        )
        .len(),
        1
    );
}

#[test]
fn sp_con_001_does_not_fire_on_the_lumos_run() {
    // Its top polymer is 0.28% of the MS1 total ion current.
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-CON-001").is_empty());
}

// --- Inputs ------------------------------------------------------------------------------

#[test]
fn sp_io_001_fires_on_an_empty_replicate() {
    let run = Run::copy(LUMOS);
    run.replicate(4)
        .tsv("qc.tsv", file_is("rep2.raw"), "ms2_spectra", "0");
    let found = fired(&run.sources(), "SP-IO-001");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].scope.file.as_deref(), Some("rep2.raw"));
}

#[test]
fn sp_io_001_does_not_fire_on_lumos_replicates() {
    let run = Run::copy(LUMOS);
    run.replicate(4);
    assert!(fired(&run.sources(), "SP-IO-001").is_empty());
}

#[test]
fn sp_io_002_fires_on_a_gradient_outage() {
    let run = Run::copy(LUMOS);
    run.tsv("qc.gradient.tsv", bin_is("4"), "ms2_acquired", "20");
    assert_eq!(fired(&run.sources(), "SP-IO-002").len(), 1);
}

#[test]
fn sp_io_002_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-IO-002").is_empty());
}

#[test]
fn sp_io_007_fires_on_spectra_the_reader_left_out() {
    // Sweep t08: 88 timsTOF MS1 frames failed to decode.
    let run = Run::copy(TIMS);
    run.summary(|summary| {
        summary["qc"]["acquisition"]["files"][0]["unreadable_spectra"] =
            json!({"ms1": 88, "ms2": 0})
    });
    let found = fired(&run.sources(), "SP-IO-007");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, sage_cli::findings::Severity::Warning);
}

#[test]
fn sp_io_007_does_not_fire_on_the_timstof_run() {
    assert!(fired(&Run::copy(TIMS).sources(), "SP-IO-007").is_empty());
}

#[test]
fn sp_io_005_fires_on_excluded_sim_scans() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| {
        summary["excluded_ms1_scans"] = json!({
            "selected_ion_monitoring": 300, "zoom": 0, "narrow_window": 0,
            "files": [{"file": "B191108_09_Lumos_AB_DE_165_Ec_dualHCD_ETD_1.raw",
                       "selected_ion_monitoring": 300, "zoom": 0, "narrow_window": 0}]
        });
    });
    assert_eq!(fired(&run.sources(), "SP-IO-005").len(), 1);
}

#[test]
fn sp_io_005_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-IO-005").is_empty());
}

#[test]
fn sp_io_006_fires_on_timstof_ids_without_mobility() {
    // An mzML conversion of the timsTOF run that dropped the mobility
    // arrays: what the results pass reports for it.
    let run = Run::copy(TIMS);
    run.summary(|summary| {
        summary["inputs"] = json!({"mzml_files": 1, "thermo_raw_files": 0, "other_files": 0})
    });
    let mut sources = run.sources();
    sources.bruker_id_files = Some(vec![
        "LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP1.mzML".into()
    ]);
    assert_eq!(fired(&sources, "SP-IO-006").len(), 1);
}

#[test]
fn sp_io_006_does_not_fire_on_the_timstof_run() {
    // Read from the .d itself: its PSMs carry ion mobility.
    let sources = Run::copy(TIMS).sources();
    assert!(run(&sources).findings.iter().all(|f| f.code != "SP-IO-006"));
}

// --- Mass accuracy -----------------------------------------------------------------------

#[test]
fn sp_mass_001_fires_on_a_window_narrower_than_the_errors() {
    // The Lumos PSMs need 2.6 ppm; a +-2 ppm window clips them.
    let run = Run::copy(LUMOS);
    run.summary(|summary| config(summary)["precursor_tol"] = json!({"ppm": [-2.0, 2.0]}));
    assert_eq!(fired(&run.sources(), "SP-MASS-001").len(), 1);
}

#[test]
fn sp_mass_001_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-MASS-001").is_empty());
}

#[test]
fn sp_mass_002_fires_on_an_offset_precursor_error() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| summary["recommended_tolerances"]["precursor"]["bias_ppm"] = json!(6.0));
    assert_eq!(fired(&run.sources(), "SP-MASS-002").len(), 1);
}

#[test]
fn sp_mass_002_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-MASS-002").is_empty());
}

#[test]
fn sp_mass_005_fires_on_a_da_window_for_orbitrap_fragments() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| config(summary)["fragment_tol"] = json!({"da": [-0.5, 0.5]}));
    assert_eq!(fired(&run.sources(), "SP-MASS-005").len(), 1);
}

#[test]
fn sp_mass_005_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-MASS-005").is_empty());
}

#[test]
fn sp_mass_007_fires_on_a_fragment_window_narrower_than_the_errors() {
    // The Lumos PSMs need 7.1 ppm fragment errors; +-3 ppm clips them.
    let run = Run::copy(LUMOS);
    run.summary(|summary| config(summary)["fragment_tol"] = json!({"ppm": [-3.0, 3.0]}));
    assert_eq!(fired(&run.sources(), "SP-MASS-007").len(), 1);
}

#[test]
fn sp_mass_007_does_not_fire_on_the_lumos_or_timstof_run() {
    // timsTOF needs 21.3 ppm at +-20 ppm (1.07 x), within what clean runs show.
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-MASS-007").is_empty());
    assert!(fired(&Run::copy(TIMS).sources(), "SP-MASS-007").is_empty());
}

#[test]
fn sp_mass_006_fires_on_the_timstof_run() {
    // As searched: its median error moves 7.8 ppm over the 5-minute gradient.
    let found = fired(&Run::copy(TIMS).sources(), "SP-MASS-006");
    assert_eq!(found.len(), 1);
    assert!(
        found[0].message.contains("linear trend"),
        "{}",
        found[0].message
    );
}

#[test]
fn sp_mass_006_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-MASS-006").is_empty());
}

// --- Digestion, decoys, database ---------------------------------------------------------

#[test]
fn sp_dig_001_fires_on_most_peptides_missing_a_cleavage() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| {
        summary["qc"]["digestion"]["files"][0]["missed_cleavage_pct"] = json!(62.0)
    });
    assert_eq!(fired(&run.sources(), "SP-DIG-001").len(), 1);
}

#[test]
fn sp_dig_001_does_not_fire_on_the_lumos_run() {
    // 44.5% of its peptides have a missed cleavage (ETD and HCD).
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-DIG-001").is_empty());
}

#[test]
fn sp_id_001_fires_on_few_decoy_peptides() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| summary["qc"]["digestion"]["total"]["decoy_peptides"] = json!(30));
    assert_eq!(fired(&run.sources(), "SP-ID-001").len(), 1);
}

#[test]
fn sp_id_001_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-ID-001").is_empty());
}

#[test]
fn sp_db_001_fires_when_no_contaminants_were_searched() {
    // No contaminant_fasta, and its FASTA (not committed) has none.
    let mut sources = Run::copy(LUMOS).sources();
    sources.fasta_has_contaminants = Some(false);
    assert_eq!(fired(&sources, "SP-DB-001").len(), 1);
}

#[test]
fn sp_db_001_does_not_fire_when_the_fasta_holds_contaminants() {
    let mut sources = Run::copy(LUMOS).sources();
    sources.fasta_has_contaminants = Some(true);
    assert!(fired(&sources, "SP-DB-001").is_empty());
}

#[test]
fn sp_db_004_fires_on_contaminants_identical_to_targets() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| {
        config(summary)["database"]["contaminant_fasta"] = json!("/data/contaminants.fasta")
    });
    let mut sources = run.sources();
    sources.contaminant_overlap = Some(ContaminantOverlap {
        contaminant_proteins: 245,
        identical: vec!["Cont_P02768".into()],
    });
    assert_eq!(fired(&sources, "SP-DB-004").len(), 1);
}

#[test]
fn sp_db_004_does_not_fire_on_distinct_contaminants() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| {
        config(summary)["database"]["contaminant_fasta"] = json!("/data/contaminants.fasta")
    });
    let mut sources = run.sources();
    sources.contaminant_overlap = Some(ContaminantOverlap {
        contaminant_proteins: 245,
        identical: Vec::new(),
    });
    assert!(fired(&sources, "SP-DB-004").is_empty());
}

#[test]
fn sp_db_005_fires_on_the_timstof_run() {
    // HYE: 43 E. coli proteins, 60% on a single peptide against 42% human.
    let found = fired(&Run::copy(TIMS).sources(), "SP-DB-005");
    assert_eq!(found.len(), 1);
    assert!(
        found[0].message.starts_with("ECOLI"),
        "{}",
        found[0].message
    );
}

#[test]
fn sp_db_005_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-DB-005").is_empty());
}

// --- Modifications -----------------------------------------------------------------------

#[test]
fn sp_mod_001_fires_on_depleted_cysteine() {
    let run = Run::copy(LUMOS);
    run.tsv(
        "qc.composition.tsv",
        residue_is("C"),
        "log2_ratio",
        "-1.6000",
    );
    assert_eq!(fired(&run.sources(), "SP-MOD-001").len(), 1);
}

#[test]
fn sp_mod_001_does_not_fire_on_the_lumos_run() {
    // C at log2 -0.33.
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-MOD-001").is_empty());
}

#[test]
fn sp_mod_002_fires_on_depleted_methionine() {
    let run = Run::copy(LUMOS);
    run.tsv(
        "qc.composition.tsv",
        residue_is("M"),
        "log2_ratio",
        "-1.8000",
    );
    let found = fired(&run.sources(), "SP-MOD-002");
    assert_eq!(found.len(), 1);
}

#[test]
fn sp_mod_002_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-MOD-002").is_empty());
}

#[test]
fn sp_mod_007_fires_on_gly_gly_on_first_lysines() {
    // Gly-Gly searched, and found on the first K of the run's peptides
    // that start with K.
    let run = Run::copy(LUMOS);
    run.summary(|summary| {
        config(summary)["database"]["variable_mods"]["GlyGly"] =
            json!({"mass": 114.042927, "sites": ["K"]})
    });
    let mut sources = run.sources();
    // Sites are keyed by protein position, read from `protein_sites`.
    assert!(sources
        .psms
        .as_ref()
        .unwrap()
        .iter()
        .all(|psm| psm.first_site.is_some()));
    let mut changed = 0;
    for psm in sources.psms.as_mut().unwrap() {
        if psm.peptide.starts_with('K') && !psm.peptide.starts_with("K[") {
            psm.peptide = format!("K[GlyGly]{}", &psm.peptide[1..]);
            changed += 1;
        }
    }
    assert!(changed >= 30, "{changed}");
    assert_eq!(fired(&sources, "SP-MOD-007").len(), 1);
}

#[test]
fn sp_mod_007_does_not_fire_when_gly_gly_sits_inside_the_peptides() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| {
        config(summary)["database"]["variable_mods"]["GlyGly"] =
            json!({"mass": 114.042927, "sites": ["K"]})
    });
    let mut sources = run.sources();
    for psm in sources.psms.as_mut().unwrap() {
        // The first internal K of each peptide with one.
        if let Some(index) = psm
            .peptide
            .char_indices()
            .skip(1)
            .find(|&(_, c)| c == 'K')
            .map(|(i, _)| i)
        {
            if index + 1 < psm.peptide.len() && !psm.peptide[index + 1..].starts_with('[') {
                psm.peptide.insert_str(index + 1, "[GlyGly]");
            }
        }
    }
    assert!(fired(&sources, "SP-MOD-007").is_empty());
}

#[test]
fn sp_mod_009_fires_on_a_shifted_modification() {
    // The run's oxidized-M PSMs read 3 ppm high.
    let mut sources = Run::copy(LUMOS).sources();
    for psm in sources.psms.as_mut().unwrap() {
        if psm.peptide.contains("M[Oxidation]") {
            psm.precursor_ppm += 3.0;
        }
    }
    let found = fired(&sources, "SP-MOD-009");
    assert_eq!(found.len(), 1, "{found:#?}");
    assert!(
        found[0].message.starts_with("M[Oxidation]"),
        "{}",
        found[0].message
    );
}

#[test]
fn sp_mod_009_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-MOD-009").is_empty());
}

#[test]
fn sp_mod_009_does_not_judge_a_named_static_modification() {
    // Lumos names its static modification ("Carbamidomethyl" on C): its
    // peptides are reference PSMs, not a group. Shifting every C peptide
    // moves part of the reference, never a C[Carbamidomethyl] group of its own.
    let mut sources = Run::copy(LUMOS).sources();
    for psm in sources.psms.as_mut().unwrap() {
        if psm.peptide.contains("C[Carbamidomethyl]") {
            psm.precursor_ppm += 4.0;
        }
    }
    let findings = run(&sources);
    assert!(
        findings
            .findings
            .iter()
            .all(|f| !(f.code == "SP-MOD-009" && f.message.starts_with("C["))),
        "{:#?}",
        findings.findings
    );
}

// --- Identification ----------------------------------------------------------------------

#[test]
fn sp_id_002_fires_on_a_replicate_with_few_identifications() {
    let run = Run::copy(LUMOS);
    run.replicate(4)
        .tsv("qc.tsv", file_is("rep3.raw"), "ms2_identified_pct", "6.000");
    let found = fired(&run.sources(), "SP-ID-002");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].scope.file.as_deref(), Some("rep3.raw"));
}

#[test]
fn sp_id_002_is_an_error_when_the_run_identified_nothing() {
    let run = Run::copy(LUMOS);
    run.tsv("qc.tsv", file_is(LUMOS_FILE), "ms2_identified", "0")
        .tsv("qc.tsv", file_is(LUMOS_FILE), "ms2_identified_pct", "0.000");
    let found = fired(&run.sources(), "SP-ID-002");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].severity, sage_cli::findings::Severity::Error);
}

#[test]
fn sp_id_002_is_a_warning_when_one_replicate_identified_nothing() {
    let run = Run::copy(LUMOS);
    run.replicate(4)
        .tsv("qc.tsv", file_is("rep3.raw"), "ms2_identified", "0")
        .tsv("qc.tsv", file_is("rep3.raw"), "ms2_identified_pct", "0.000");
    let found = fired(&run.sources(), "SP-ID-002");
    assert_eq!(found.len(), 1);
    assert_eq!(found[0].scope.file.as_deref(), Some("rep3.raw"));
    assert_eq!(found[0].severity, sage_cli::findings::Severity::Warning);
}

#[test]
fn sp_id_002_does_not_fire_on_the_lumos_or_timstof_run() {
    // Lumos acquires HCD and ETD of each precursor (1.98 spectra each), so
    // it is judged per precursor; neither run is low.
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-ID-002").is_empty());
    assert!(fired(&Run::copy(TIMS).sources(), "SP-ID-002").is_empty());
}

#[test]
fn sp_id_002_does_not_fire_on_lumos_replicates() {
    let run = Run::copy(LUMOS);
    run.replicate(4);
    assert!(fired(&run.sources(), "SP-ID-002").is_empty());
}

#[test]
fn sp_id_007_fires_on_co_isolated_spectra_left_unsearched() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| {
        summary["qc"]["acquisition"]["files"][0]["isolation"]["ms2_below_75_pct"] = json!(41.0)
    });
    assert_eq!(fired(&run.sources(), "SP-ID-007").len(), 1);
}

#[test]
fn sp_id_007_does_not_fire_on_the_lumos_run() {
    // 11.6% of its MS2 spectra below 75% purity.
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-ID-007").is_empty());
}

#[test]
fn sp_id_008_fires_on_the_lumos_run() {
    // Its results table holds every rank and decoy: 17,998 rows for 14,676 PSMs.
    assert_eq!(fired(&Run::copy(LUMOS).sources(), "SP-ID-008").len(), 1);
}

#[test]
fn sp_id_008_does_not_fire_when_the_rows_are_the_identifications() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| summary["psms_at_one_percent_fdr"] = json!(17998));
    assert!(fired(&run.sources(), "SP-ID-008").is_empty());
}

#[test]
fn sp_id_009_fires_on_the_lumos_run() {
    assert_eq!(fired(&Run::copy(LUMOS).sources(), "SP-ID-009").len(), 1);
}

#[test]
fn sp_id_009_does_not_fire_without_a_recorded_configuration() {
    let run = Run::copy(LUMOS);
    run.summary(|summary| summary["provenance"]["metadata"] = json!({}));
    let sources = run.sources();
    assert!(skipped(&sources, "SP-ID-009"));
    assert!(run_codes(&sources, "SP-ID-009").is_empty());
}

fn run_codes(sources: &Sources, code: &str) -> Vec<Finding> {
    run(sources)
        .findings
        .into_iter()
        .filter(|f| f.code == code)
        .collect()
}

// --- Quantification ----------------------------------------------------------------------

fn with_tmt(level: u64) -> Run {
    let run = Run::copy(LUMOS);
    run.summary(|summary| {
        config(summary)["quant"]["tmt"] = json!("Tmt16");
        config(summary)["quant"]["tmt_settings"]["level"] = json!(level);
    });
    run
}

#[test]
fn sp_qnt_006_fires_on_a_tmt_search() {
    assert_eq!(fired(&with_tmt(3).sources(), "SP-QNT-006").len(), 1);
}

#[test]
fn sp_qnt_006_does_not_fire_on_the_lumos_run() {
    assert!(fired(&Run::copy(LUMOS).sources(), "SP-QNT-006").is_empty());
}

#[test]
fn sp_qnt_004_fires_on_features_credited_to_two_peptides() {
    let mut sources = Run::copy(LUMOS).sources();
    let lfq = sources.lfq_features.as_mut().unwrap();
    let peptides = sources
        .psms
        .as_ref()
        .unwrap()
        .iter()
        .map(|psm| psm.peptide.clone())
        .collect::<Vec<_>>();
    lfq.shared = (0..12)
        .map(|n| {
            (
                "B191108_09_Lumos_AB_DE_165_Ec_dualHCD_ETD_1.raw".to_string(),
                vec![peptides[2 * n].clone(), peptides[2 * n + 1].clone()],
            )
        })
        .collect();
    assert_eq!(fired(&sources, "SP-QNT-004").len(), 1);
}

#[test]
fn sp_qnt_004_does_not_fire_on_the_lumos_run() {
    // Its lfq.parquet, read as written: no feature has two peptides.
    let sources = Run::copy(LUMOS).sources();
    assert!(sources.lfq_features.as_ref().unwrap().features > 1000);
    assert!(fired(&sources, "SP-QNT-004").is_empty());
}

#[test]
fn sp_qnt_007_fires_on_ms2_reporters_from_impure_windows() {
    let run = with_tmt(2);
    run.summary(|summary| {
        summary["qc"]["acquisition"]["files"][0]["isolation"]["ms2_below_50_pct"] = json!(26.0)
    });
    assert_eq!(fired(&run.sources(), "SP-QNT-007").len(), 1);
}

#[test]
fn sp_qnt_007_does_not_fire_on_the_lumos_isolation() {
    // TMT read at MS2 with the run's own purity: 2.6% below 50%.
    assert!(fired(&with_tmt(2).sources(), "SP-QNT-007").is_empty());
}

#[test]
fn every_finding_code_has_a_test_here() {
    let source = include_str!("findings_matrix.rs");
    let findings = run(&Run::copy(LUMOS).sources());
    let codes = findings
        .checks_run
        .iter()
        .chain(findings.checks_skipped.iter().map(|skip| &skip.code))
        .collect::<Vec<_>>();
    assert!(codes.len() >= 27, "{codes:?}");
    for code in codes {
        let name = code.to_ascii_lowercase().replace('-', "_");
        let fires = format!("fn {name}_fires");
        let not = format!("fn {name}_does_not_fire");
        assert!(source.contains(&fires), "no firing test for {code}");
        assert!(source.contains(&not), "no must-not-fire test for {code}");
    }
}
