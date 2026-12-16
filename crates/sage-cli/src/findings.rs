//! `findings.json`: judgements about a finished run, read from what the run
//! wrote. Checks never change a search; they only add this file and a count
//! block in `run-summary.json`.
//!
//! One implementation serves both entry points: the run itself (after every
//! other output is written) and `sage diagnose <outdir>` (on any existing
//! output directory). Both build the same [`Sources`] from the same files, so
//! a run's own findings and a later diagnosis of its directory agree.
//!
//! Codes, titles, severities and messages are a compatibility surface,
//! documented one per row in `docs/findings.md`. A code never changes
//! meaning; it is retired and replaced.

use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::BTreeMap;

/// `findings.json` schema version. Additive changes only.
pub const SCHEMA_VERSION: u32 = 1;
/// File name, next to `run-summary.json`.
pub const FINDINGS_FILE: &str = "findings.json";
/// One anchor per code.
pub const DOCS_URL: &str =
    "https://github.com/pgarrett-scripps/sage-plus/blob/main/docs/findings.md";

/// Three levels. An agent's rule: stop on `error`, act on `warning`, log
/// `info`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Severity {
    Info,
    Warning,
    Error,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Findings {
    pub schema_version: u32,
    pub sage_version: String,
    pub run_summary: String,
    /// Codes whose check ran. A missing finding means something only if its
    /// code is here.
    pub checks_run: Vec<String>,
    pub checks_skipped: Vec<SkippedCheck>,
    pub findings: Vec<Finding>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SkippedCheck {
    pub code: String,
    pub reason: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Finding {
    pub code: String,
    pub title: String,
    pub severity: Severity,
    /// What was found, in one or two sentences, with the numbers.
    pub message: String,
    pub scope: Scope,
    /// The number the check judged; `null` for a finding that is a fact
    /// rather than a measurement (a configuration, a run warning).
    pub measured: Option<Measured>,
    pub threshold: Option<Threshold>,
    /// Measured precision of this check at this threshold; `null` until the
    /// check is validated, and an unvalidated check reports `info` only.
    pub confidence: Option<f64>,
    pub evidence: Vec<Evidence>,
    /// RFC 6902 JSON Patch against the run's own configuration
    /// (`run-summary.json` `/provenance/metadata/config`). Empty when the fix
    /// is not a configuration change.
    pub suggested_change: Vec<Value>,
    pub requires_rerun: bool,
    pub docs: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Scope {
    pub kind: ScopeKind,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub file: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub file_id: Option<usize>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ScopeKind {
    Run,
    File,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Measured {
    pub name: String,
    pub value: f64,
    pub unit: String,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Threshold {
    pub op: String,
    pub value: f64,
    /// Where the cut came from, so a reader can judge it.
    pub basis: String,
}

/// A place in the output directory; never a copy of the data.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Evidence {
    pub path: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pointer: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub row: Option<BTreeMap<String, String>>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub columns: Vec<String>,
}

/// The `findings` block of `run-summary.json`: counts and codes, so the
/// summary says to look at `findings.json`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct FindingsSummary {
    pub path: String,
    pub error: usize,
    pub warning: usize,
    pub info: usize,
    pub codes: Vec<String>,
}

impl Findings {
    pub fn summary(&self) -> FindingsSummary {
        let count = |severity| {
            self.findings
                .iter()
                .filter(|finding| finding.severity == severity)
                .count()
        };
        let mut codes = self
            .findings
            .iter()
            .map(|finding| finding.code.clone())
            .collect::<Vec<_>>();
        codes.sort();
        codes.dedup();
        FindingsSummary {
            path: FINDINGS_FILE.into(),
            error: count(Severity::Error),
            warning: count(Severity::Warning),
            info: count(Severity::Info),
            codes,
        }
    }
}

/// A tab-separated table with one header row, as Sage writes its QC tables.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Table {
    header: Vec<String>,
    rows: Vec<Vec<String>>,
}

impl Table {
    pub fn parse(text: &str) -> Self {
        let mut lines = text.lines().filter(|line| !line.is_empty());
        let header = lines
            .next()
            .map(|line| line.split('\t').map(str::to_owned).collect())
            .unwrap_or_default();
        let rows = lines
            .map(|line| line.split('\t').map(str::to_owned).collect())
            .collect();
        Self { header, rows }
    }

    fn column(&self, name: &str) -> Option<usize> {
        self.header.iter().position(|column| column == name)
    }

    /// Rows as (row index, row), for a row-wise reader.
    fn rows(&self) -> impl Iterator<Item = Row<'_>> {
        self.rows
            .iter()
            .map(move |cells| Row { table: self, cells })
    }
}

#[derive(Clone, Copy)]
struct Row<'a> {
    table: &'a Table,
    cells: &'a [String],
}

impl Row<'_> {
    fn text(&self, column: &str) -> Option<&str> {
        let index = self.table.column(column)?;
        self.cells.get(index).map(String::as_str)
    }

    /// A finite number; `None` for a missing column or an empty cell.
    fn number(&self, column: &str) -> Option<f64> {
        self.text(column)?
            .trim()
            .parse::<f64>()
            .ok()
            .filter(|value| value.is_finite())
    }
}

/// Everything the checks read. Built from the output directory's files, or
/// in a run from the same bytes it wrote.
#[derive(Debug, Clone, Default)]
pub struct Sources {
    /// `run-summary.json` as written (without its `findings` block).
    pub summary: Value,
    /// `qc.tsv`
    pub qc: Option<Table>,
    /// `qc.gradient.tsv`
    pub gradient: Option<Table>,
    /// `qc.composition.tsv`
    pub composition: Option<Table>,
    /// Rank-1 decoy PSMs at spectrum q-value <= 0.01, from the results table;
    /// `None` when the results table could not be read.
    pub decoy_psms: Option<usize>,
    /// Whether the searched FASTA holds contaminant or keratin entries;
    /// `None` when it could not be read.
    pub fasta_has_contaminants: Option<bool>,
}

/// The checks, in the order they run. A check is validated (its threshold
/// cut from clean nulls and its precision measured) only after the
/// validation harness has run it; until then its threshold findings are
/// `info` with `confidence: null`, whatever severity it will report once
/// validated. Findings that are facts (a file with no PSMs, a run warning)
/// keep their own severity.
const CHECKS: &[&str] = &[
    "SP-ID-000",
    "SP-ID-003",
    "SP-CON-001",
    "SP-IO-001",
    "SP-IO-002",
    "SP-MASS-001",
    "SP-MASS-002",
    "SP-DIG-001",
    "SP-ID-001",
    "SP-DB-001",
    "SP-MOD-001",
    "SP-MOD-002",
    "SP-ID-002",
];

/// Run-relative robust z-scores need this many files.
const MIN_FILES_FOR_RELATIVE: usize = 4;
/// Severity and confidence of each validated check's threshold findings,
/// from the phase 2 validation (docs/findings.md#validation): `warning`
/// when it caught at least 80% of planted problems in at least two datasets
/// with no false alarm on the clean runs, `info` otherwise. Confidence is
/// the rule-of-succession estimate of precision, (TP + 1) / (TP + FP + 2),
/// so a few clean separations do not claim certainty. Checks without
/// a detection (SP-DIG-001, SP-MOD-002) are absent: `info`, confidence null.
const VALIDATION: &[(&str, Severity, f64)] = &[
    ("SP-IO-001", Severity::Info, 0.88),
    ("SP-IO-002", Severity::Info, 0.75),
    ("SP-MASS-001", Severity::Warning, 0.8),
    ("SP-MASS-002", Severity::Warning, 0.75),
    ("SP-ID-001", Severity::Warning, 0.83),
    ("SP-MOD-001", Severity::Warning, 0.98),
    ("SP-ID-002", Severity::Info, 0.94),
];

fn validated_confidence(code: &str) -> Option<f64> {
    VALIDATION
        .iter()
        .find(|(known, _, _)| *known == code)
        .map(|(_, _, confidence)| *confidence)
}

/// SP-IO-002: a bin inside the MS2 range holding less than this fraction of
/// the file's median MS2 spectra per bin.
const IO002_MS2_FRACTION: f64 = 0.25;
/// SP-DIG-001's absolute cut on the share of peptides with a missed cleavage.
const DIG001_ABSOLUTE_PCT: f64 = 50.0;
/// SP-MOD-002's cut on a non-cysteine residue's log2 ratio.
const MOD002_LOG2: f64 = -1.2;
/// SP-MASS-001 fires when the required precursor error reaches this multiple
/// of the window's narrower half-width.
const MASS001_RATIO: f64 = 1.25;
/// SP-MASS-002 fires when the bias exceeds this multiple of max(2 ppm, sigma / 2).
const MASS002_RATIO: f64 = 1.5;

struct Checker<'a> {
    sources: &'a Sources,
    run: Vec<String>,
    skipped: Vec<SkippedCheck>,
    findings: Vec<Finding>,
}

/// Run every check on `sources`.
pub fn diagnose(sources: &Sources, sage_version: &str) -> Findings {
    let mut checker = Checker {
        sources,
        run: Vec::new(),
        skipped: Vec::new(),
        findings: Vec::new(),
    };
    for &code in CHECKS {
        let result = match code {
            "SP-ID-000" | "SP-ID-003" | "SP-CON-001" => checker.run_warning(code),
            "SP-IO-001" => checker.empty_file(),
            "SP-IO-002" => checker.dead_gradient(),
            "SP-MASS-001" => checker.precursor_window(),
            "SP-MASS-002" => checker.mass_offset(),
            "SP-DIG-001" => checker.missed_cleavages(),
            "SP-ID-001" => checker.few_decoys(),
            "SP-DB-001" => checker.contaminants_not_searched(),
            "SP-MOD-001" => checker.cysteine_depleted(),
            "SP-MOD-002" => checker.residue_depleted(),
            "SP-ID-002" => checker.low_identification(),
            _ => unreachable!("every code in CHECKS has a check"),
        };
        match result {
            Ok(()) => checker.run.push(code.into()),
            Err(reason) => checker.skipped.push(SkippedCheck {
                code: code.into(),
                reason,
            }),
        }
    }
    let mut findings = checker.findings;
    // Most severe first; then by code and file, so the order is stable.
    findings.sort_by(|a, b| {
        b.severity
            .cmp(&a.severity)
            .then_with(|| a.code.cmp(&b.code))
            .then_with(|| a.scope.file_id.cmp(&b.scope.file_id))
            .then_with(|| a.message.cmp(&b.message))
    });
    Findings {
        schema_version: SCHEMA_VERSION,
        sage_version: sage_version.into(),
        run_summary: "run-summary.json".into(),
        checks_run: checker.run,
        checks_skipped: checker.skipped,
        findings,
    }
}

/// A check's outcome: ran, or skipped with a reason.
type Outcome = Result<(), String>;

fn docs(code: &str) -> String {
    format!("{DOCS_URL}#{}", code.to_ascii_lowercase())
}

fn file_scope(file: &str, file_id: usize) -> Scope {
    Scope {
        kind: ScopeKind::File,
        file: Some(file.into()),
        file_id: Some(file_id),
    }
}

fn run_scope() -> Scope {
    Scope {
        kind: ScopeKind::Run,
        file: None,
        file_id: None,
    }
}

fn row_evidence(path: &str, file: &str, columns: &[&str]) -> Evidence {
    Evidence {
        path: path.into(),
        pointer: None,
        row: Some(BTreeMap::from([("file".to_string(), file.to_string())])),
        columns: columns.iter().map(|column| column.to_string()).collect(),
    }
}

fn pointer_evidence(pointer: &str) -> Evidence {
    Evidence {
        path: "run-summary.json".into(),
        pointer: Some(pointer.into()),
        row: None,
        columns: Vec::new(),
    }
}

fn measured(name: &str, value: f64, unit: &str) -> Option<Measured> {
    Some(Measured {
        name: name.into(),
        value,
        unit: unit.into(),
    })
}

fn threshold(op: &str, value: f64, basis: &str) -> Option<Threshold> {
    Some(Threshold {
        op: op.into(),
        value,
        basis: basis.into(),
    })
}

/// Median of `values` (sorted copy); `None` when empty.
fn median(values: &[f64]) -> Option<f64> {
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let n = sorted.len();
    match n {
        0 => None,
        _ if n % 2 == 1 => Some(sorted[n / 2]),
        _ => Some((sorted[n / 2 - 1] + sorted[n / 2]) / 2.0),
    }
}

/// Robust z-score of each value against the others' median and scaled
/// median absolute deviation. `None` for every value when there are fewer
/// than [`MIN_FILES_FOR_RELATIVE`] values, or when both the median and the
/// MAD are 0.
/// The smallest spread a run-relative score uses, as a fraction of the
/// run's median: a file must differ from the run by at least
/// `z * RELATIVE_SCALE_FLOOR` of the median to score `z`.
const RELATIVE_SCALE_FLOOR: f64 = 0.1;

fn robust_z(values: &[f64]) -> Vec<Option<f64>> {
    let none = vec![None; values.len()];
    if values.len() < MIN_FILES_FOR_RELATIVE {
        return none;
    }
    let Some(center) = median(values) else {
        return none;
    };
    let deviations = values
        .iter()
        .map(|value| (value - center).abs())
        .collect::<Vec<_>>();
    // The spread is at least a tenth of the median: replicates can agree so
    // closely that a trivial difference scores a large z (two timsTOF files
    // at 24.4% and 24.5% identified against four at 24.8% scored -11).
    let scale =
        (median(&deviations).unwrap_or(0.0) * 1.4826).max(RELATIVE_SCALE_FLOOR * center.abs());
    if scale <= 0.0 {
        return none;
    }
    values
        .iter()
        .map(|value| Some((value - center) / scale))
        .collect()
}

/// The `/provenance/metadata/config` object of the run summary.
fn config(summary: &Value) -> Option<&Value> {
    summary.pointer("/provenance/metadata/config")
}

/// Half-widths (lower, upper) of a `{"ppm": [lo, hi]}` tolerance, as
/// positive numbers; `None` for Da or pct tolerances.
fn ppm_half_widths(tolerance: &Value) -> Option<(f64, f64)> {
    let window = tolerance.get("ppm")?.as_array()?;
    let lo = window.first()?.as_f64()?;
    let hi = window.get(1)?.as_f64()?;
    Some((-lo, hi))
}

impl Checker<'_> {
    /// Record a finding. A threshold finding (built as `info` with no
    /// confidence) takes its check's validated severity and confidence;
    /// facts and findings that set their own are left as built.
    fn push(&mut self, mut finding: Finding) {
        if finding.severity == Severity::Info && finding.confidence.is_none() {
            if let Some((_, severity, confidence)) =
                VALIDATION.iter().find(|(code, _, _)| *code == finding.code)
            {
                finding.severity = *severity;
                finding.confidence = Some(*confidence);
            }
        }
        self.findings.push(finding);
    }

    fn qc(&self) -> Result<&Table, String> {
        self.sources
            .qc
            .as_ref()
            .ok_or_else(|| "qc.tsv was not written or could not be read".to_string())
    }

    /// The three run warnings `run-summary.json` already carries, as
    /// findings with unchanged meaning and severity.
    fn run_warning(&mut self, code: &str) -> Outcome {
        let (warning, severity, title) = match code {
            "SP-ID-000" => (
                "database_without_decoys",
                Severity::Error,
                "The database has no decoys, so no FDR was estimated",
            ),
            "SP-ID-003" => (
                "discriminant_model_fallback",
                Severity::Warning,
                "The rescoring model fell back to a simpler score",
            ),
            _ => (
                "polymer_contamination",
                Severity::Warning,
                "Polymer ions take a large share of the MS1 signal",
            ),
        };
        let warnings = self
            .sources
            .summary
            .get("warnings")
            .and_then(Value::as_array)
            .ok_or_else(|| "run-summary.json has no warnings list".to_string())?;
        for (index, entry) in warnings.iter().enumerate() {
            if entry.get("code").and_then(Value::as_str) != Some(warning) {
                continue;
            }
            let message = entry
                .get("message")
                .and_then(Value::as_str)
                .unwrap_or_default();
            self.push(Finding {
                code: code.into(),
                title: title.into(),
                severity,
                message: format!("run warning `{warning}`: {message}"),
                scope: run_scope(),
                measured: None,
                threshold: None,
                confidence: None,
                evidence: vec![pointer_evidence(&format!("/warnings/{index}"))],
                suggested_change: match code {
                    "SP-ID-000" => vec![json!({
                        "op": "replace", "path": "/database/generate_decoys", "value": true
                    })],
                    _ => Vec::new(),
                },
                requires_rerun: code == "SP-ID-000",
                docs: docs(code),
            });
        }
        Ok(())
    }

    /// SP-IO-001: a file with no MS2 spectra or no PSMs (error, a fact), or
    /// far below the run's other files (run-relative).
    fn empty_file(&mut self) -> Outcome {
        let qc = self.qc()?.clone();
        let rows = qc.rows().collect::<Vec<_>>();
        let column = |name: &str| {
            rows.iter()
                .map(|row| row.number(name).unwrap_or(0.0))
                .collect::<Vec<_>>()
        };
        let ms2 = column("ms2_spectra");
        let tic = column("ms1_tic");
        let psms = column("psms");
        // Empty files are judged on their own; they are not part of the
        // reference the others are compared with.
        let present = (0..rows.len())
            .filter(|&file| ms2[file] > 0.0)
            .collect::<Vec<_>>();
        let relative = |values: &[f64]| {
            let subset = present.iter().map(|&file| values[file]).collect::<Vec<_>>();
            let mut z = vec![None; values.len()];
            for (&file, score) in present.iter().zip(robust_z(&subset)) {
                z[file] = score;
            }
            z
        };
        let z_ms2 = relative(&ms2);
        let z_tic = relative(&tic);
        let z_psms = relative(&psms);
        let present_psms = present.iter().map(|&file| psms[file]).collect::<Vec<_>>();
        let median_psms = (present.len() >= 2)
            .then(|| median(&present_psms))
            .flatten();
        for (file_id, row) in rows.iter().enumerate() {
            let file = row.text("file").unwrap_or_default().to_string();
            let evidence = vec![row_evidence(
                "qc.tsv",
                &file,
                &["ms2_spectra", "ms1_tic", "psms"],
            )];
            // No MS2 spectra at all is a fact. No PSMs at 1% FDR is not: a
            // file that was read but identified nothing is SP-ID-002's, and
            // is judged here only against the run's other files.
            if ms2[file_id] == 0.0 {
                self.push(Finding {
                    code: "SP-IO-001".into(),
                    title: "A file is empty or failed".into(),
                    severity: Severity::Error,
                    message: format!(
                        "{file} has no MS2 spectra; it contributes nothing to the results"
                    ),
                    scope: file_scope(&file, file_id),
                    measured: measured("ms2_spectra", 0.0, "spectra"),
                    threshold: threshold("==", 0.0, "fact: none at all"),
                    confidence: None,
                    evidence,
                    suggested_change: Vec::new(),
                    requires_rerun: false,
                    docs: docs("SP-IO-001"),
                });
                continue;
            }
            let relative = [
                ("ms2_spectra", z_ms2[file_id], "spectra"),
                ("ms1_tic", z_tic[file_id], "intensity"),
                ("psms", z_psms[file_id], "PSMs"),
            ]
            .into_iter()
            .find_map(|(name, z, _)| z.filter(|&z| z < -4.0).map(|z| (name, z)));
            let low_psms = median_psms
                .filter(|&median| median > 0.0 && psms[file_id] < 0.01 * median)
                .map(|median| psms[file_id] / median * 100.0);
            let (message, measured_value, cut) = match (relative, low_psms) {
                (Some((name, z)), _) => (
                    format!("{file}: {name} is {z:.1} robust standard deviations below the run's other files"),
                    measured(&format!("{name}_robust_z"), z, "robust z"),
                    threshold(
                        "<",
                        -4.0,
                        "clean files reach -1.26; each planted failed file -7.2 or lower on its lowest measure (docs/findings.md#validation)",
                    ),
                ),
                (None, Some(percent)) => (
                    format!("{file} has {} PSMs, {percent:.2}% of the run median", psms[file_id]),
                    measured("psms_pct_of_run_median", percent, "percent"),
                    threshold(
                        "<",
                        1.0,
                        "clean files reach 97.8% of the median; files truncated 7 minutes in, 0.9% and 1.4% (docs/findings.md#validation)",
                    ),
                ),
                (None, None) => continue,
            };
            self.push(Finding {
                code: "SP-IO-001".into(),
                title: "A file is empty or failed".into(),
                severity: Severity::Info,
                message,
                scope: file_scope(&file, file_id),
                measured: measured_value,
                threshold: cut,
                confidence: None,
                evidence,
                suggested_change: Vec::new(),
                requires_rerun: false,
                docs: docs("SP-IO-001"),
            });
        }
        Ok(())
    }

    /// SP-IO-002: a retention-time bin inside a file's MS2 range with no MS2
    /// acquired, or with MS1 signal below 10% of the file's median bin.
    fn dead_gradient(&mut self) -> Outcome {
        let gradient = self
            .sources
            .gradient
            .as_ref()
            .ok_or_else(|| "qc.gradient.tsv was not written or could not be read".to_string())?
            .clone();
        let mut files: Vec<(String, Vec<Row<'_>>)> = Vec::new();
        for row in gradient.rows() {
            let file = row.text("file").unwrap_or_default().to_string();
            match files.iter_mut().find(|(name, _)| *name == file) {
                Some((_, rows)) => rows.push(row),
                None => files.push((file, vec![row])),
            }
        }
        for (file, mut rows) in files {
            let file_id = self.file_id(&file, &gradient);
            rows.sort_by(|a, b| {
                a.number("bin")
                    .unwrap_or(0.0)
                    .total_cmp(&b.number("bin").unwrap_or(0.0))
            });
            // The MS2 range runs from the first to the last bin with real MS2
            // acquisition (at least 10% of the file's median bin), so a few
            // stray spectra during loading or wash do not stretch it over the
            // gradient's ramp.
            let ms2 = rows
                .iter()
                .filter_map(|row| row.number("ms2_acquired"))
                .filter(|&count| count > 0.0)
                .collect::<Vec<_>>();
            let Some(median_ms2) = median(&ms2) else {
                continue;
            };
            let in_range =
                |row: &Row<'_>| row.number("ms2_acquired").unwrap_or(0.0) >= 0.1 * median_ms2;
            let (Some(first), Some(last)) = (
                rows.iter().position(in_range),
                rows.iter().rposition(in_range),
            ) else {
                continue;
            };
            let count = |index: usize| rows[index].number("ms2_acquired").unwrap_or(0.0);
            let Some(typical) = median(&(first..=last).map(count).collect::<Vec<_>>())
                .filter(|&typical| typical > 0.0)
            else {
                continue;
            };
            // Interior bins only: never the file's first or last bin (wash
            // and loading), never outside the MS2 range. Validated: clean
            // files keep at least 0.34 of their typical MS2 count in every
            // such bin; an outage spanning most of a bin leaves 0.07.
            let dead = (first + 1..last)
                .filter(|&index| index > 0 && index + 1 < rows.len())
                .filter(|&index| count(index) < IO002_MS2_FRACTION * typical)
                .collect::<Vec<_>>();
            let Some(lowest) = dead
                .iter()
                .map(|&index| count(index) / typical)
                .min_by(f64::total_cmp)
            else {
                continue;
            };
            let dead = dead
                .iter()
                .map(|&index| rows[index].text("bin").unwrap_or_default().to_string())
                .collect::<Vec<_>>();
            self.push(Finding {
                code: "SP-IO-002".into(),
                title: "A stretch of the gradient lost its MS2 spectra".into(),
                severity: Severity::Info,
                message: format!(
                    "{file}: {} retention-time bin(s) inside the MS2 range ({}) hold under a quarter of the file's typical MS2 spectra per bin (lowest {:.0}%); the spray or the LC failed there",
                    dead.len(),
                    dead.join(", "),
                    100.0 * lowest
                ),
                scope: file_scope(&file, file_id),
                measured: measured("lowest_bin_ms2_fraction", lowest, "fraction"),
                threshold: threshold(
                    "<",
                    IO002_MS2_FRACTION,
                    "of the median MS2 spectra per bin in the MS2 range; validated (docs/findings.md#validation)",
                ),
                confidence: None,
                evidence: vec![row_evidence(
                    "qc.gradient.tsv",
                    &file,
                    &["bin", "ms2_acquired", "ms1_tic"],
                )],
                suggested_change: Vec::new(),
                requires_rerun: false,
                docs: docs("SP-IO-002"),
            });
        }
        Ok(())
    }

    /// SP-MASS-001: the precursor errors the confident PSMs need reach the
    /// configured window, so real matches are probably cut off.
    fn precursor_window(&mut self) -> Outcome {
        let summary = &self.sources.summary;
        let estimate = summary
            .pointer("/recommended_tolerances/precursor")
            .filter(|value| !value.is_null())
            .ok_or_else(|| {
                "no precursor tolerance estimate (too few confident PSMs)".to_string()
            })?;
        let tolerance = config(summary)
            .and_then(|config| config.get("precursor_tol"))
            .ok_or_else(|| "the run's configuration was not recorded".to_string())?;
        let (lo, hi) =
            ppm_half_widths(tolerance).ok_or_else(|| "precursor_tol is not in ppm".to_string())?;
        let required = estimate
            .get("required_ppm")
            .and_then(Value::as_f64)
            .ok_or_else(|| "no required_ppm in the precursor estimate".to_string())?;
        let recommended = estimate
            .get("recommended_ppm")
            .and_then(Value::as_f64)
            .unwrap_or(required);
        let half = lo.min(hi);
        // Validated: clean runs need at most 1.14 x their half-width (timsTOF
        // at +-20 ppm), planted narrow windows at least 1.47 x.
        if required < MASS001_RATIO * half {
            return Ok(());
        }
        let widened = recommended.max(required).max(half).ceil();
        self.push(Finding {
            code: "SP-MASS-001".into(),
            title: "The precursor window clips real mass errors".into(),
            severity: Severity::Info,
            message: format!(
                "confident PSMs need {required:.1} ppm, and precursor_tol allows {half:.1} ppm on its narrower side; matches beyond it are lost"
            ),
            scope: run_scope(),
            measured: measured("precursor_required_ppm", required, "ppm"),
            threshold: threshold(
                ">=",
                MASS001_RATIO * half,
                "1.25 x the configured precursor_tol half-width; validated (docs/findings.md#validation)",
            ),
            confidence: None,
            evidence: vec![
                pointer_evidence("/recommended_tolerances/precursor"),
                pointer_evidence("/provenance/metadata/config/precursor_tol"),
            ],
            suggested_change: vec![json!({
                "op": "replace", "path": "/precursor_tol", "value": {"ppm": [-widened, widened]}
            })],
            requires_rerun: true,
            docs: docs("SP-MASS-001"),
        });
        Ok(())
    }

    /// SP-MASS-002: a systematic precursor or fragment mass offset.
    fn mass_offset(&mut self) -> Outcome {
        let summary = &self.sources.summary;
        let recalibration = config(summary)
            .and_then(|config| config.get("mass_recalibration"))
            .and_then(Value::as_str)
            .unwrap_or("off")
            .to_string();
        let mut estimated = false;
        for kind in ["precursor", "fragment"] {
            let Some(estimate) = summary
                .pointer(&format!("/recommended_tolerances/{kind}"))
                .filter(|value| !value.is_null())
            else {
                continue;
            };
            let (Some(bias), Some(sigma)) = (
                estimate.get("bias_ppm").and_then(Value::as_f64),
                estimate.get("sigma_ppm").and_then(Value::as_f64),
            ) else {
                continue;
            };
            estimated = true;
            // Validated: clean runs reach 0.91 x max(2 ppm, sigma / 2), planted
            // offsets of 8 and 10 ppm 3.5 x and 5.0 x.
            let cut = MASS002_RATIO * (0.5 * sigma).max(2.0);
            if bias.abs() <= cut {
                continue;
            }
            let on = recalibration != "off";
            self.push(Finding {
                code: "SP-MASS-002".into(),
                title: "Masses are systematically offset".into(),
                severity: Severity::Info,
                message: format!(
                    "{kind} errors of the confident PSMs are centred at {bias:+.2} ppm (spread {sigma:.2} ppm){}",
                    if on {
                        "; mass_recalibration is on and corrects it during the search"
                    } else {
                        "; mass_recalibration would correct it"
                    }
                ),
                scope: run_scope(),
                measured: measured(&format!("{kind}_bias_ppm"), bias, "ppm"),
                threshold: threshold(
                    "abs >",
                    cut,
                    "1.5 x max(2 ppm, 0.5 x sigma); validated (docs/findings.md#validation)",
                ),
                // With recalibration on, worth knowing but nothing to change.
                confidence: on.then(|| validated_confidence("SP-MASS-002")).flatten(),
                evidence: vec![pointer_evidence(&format!(
                    "/recommended_tolerances/{kind}"
                ))],
                suggested_change: if on {
                    Vec::new()
                } else {
                    vec![json!({"op": "replace", "path": "/mass_recalibration", "value": "auto"})]
                },
                requires_rerun: !on,
                docs: docs("SP-MASS-002"),
            });
        }
        match estimated {
            true => Ok(()),
            false => Err("no mass error estimate (too few confident PSMs)".into()),
        }
    }

    /// SP-DIG-001: many missed cleavages, absolutely or against the run's
    /// other files.
    fn missed_cleavages(&mut self) -> Outcome {
        let files = self
            .sources
            .summary
            .pointer("/qc/digestion/files")
            .and_then(Value::as_array)
            .ok_or_else(|| "run-summary.json has no digestion block".to_string())?
            .clone();
        let pct = files
            .iter()
            .map(|file| {
                file.get("missed_cleavage_pct")
                    .and_then(Value::as_f64)
                    .unwrap_or(0.0)
            })
            .collect::<Vec<_>>();
        let z = robust_z(&pct);
        for (file_id, entry) in files.iter().enumerate() {
            let peptides = entry.get("peptides").and_then(Value::as_f64).unwrap_or(0.0);
            if peptides < 100.0 {
                continue;
            }
            let file = entry
                .get("file")
                .and_then(Value::as_str)
                .unwrap_or_default();
            let (measure, cut, message) = if pct[file_id] > DIG001_ABSOLUTE_PCT {
                (
                    measured("missed_cleavage_pct", pct[file_id], "percent"),
                    threshold(
                        ">",
                        DIG001_ABSOLUTE_PCT,
                        "clean runs reach 44.5% (ETD on a Lumos); no planted problem (docs/findings.md#validation)",
                    ),
                    format!(
                        "{file}: {:.1}% of confident peptides have a missed cleavage",
                        pct[file_id]
                    ),
                )
            } else if let Some(z) = z[file_id].filter(|&z| z > 3.0) {
                (
                    measured("missed_cleavage_pct_robust_z", z, "robust z"),
                    threshold(
                        ">",
                        3.0,
                        "clean files reach 0.46; no planted problem (docs/findings.md#validation)",
                    ),
                    format!(
                        "{file}: {:.1}% of confident peptides have a missed cleavage, {z:.1} robust standard deviations above the run's other files",
                        pct[file_id]
                    ),
                )
            } else {
                continue;
            };
            self.push(Finding {
                code: "SP-DIG-001".into(),
                title: "Digestion looks incomplete".into(),
                severity: Severity::Info,
                message,
                scope: file_scope(file, file_id),
                measured: measure,
                threshold: cut,
                confidence: None,
                evidence: vec![
                    row_evidence("digestion.tsv", file, &["missed_cleavage_pct"]),
                    pointer_evidence(&format!("/qc/digestion/files/{file_id}")),
                ],
                suggested_change: Vec::new(),
                requires_rerun: false,
                docs: docs("SP-DIG-001"),
            });
        }
        Ok(())
    }

    /// SP-ID-001: the FDR estimate rests on few decoys.
    fn few_decoys(&mut self) -> Outcome {
        let summary = &self.sources.summary;
        let generates = config(summary)
            .and_then(|config| config.pointer("/database/generate_decoys"))
            .and_then(Value::as_bool)
            .unwrap_or(true);
        if !generates {
            return Err("no decoys were generated (see SP-ID-000)".into());
        }
        let peptides = summary
            .pointer("/qc/digestion/total/decoy_peptides")
            .and_then(Value::as_f64);
        let psms = self.sources.decoy_psms.map(|count| count as f64);
        if peptides.is_none() && psms.is_none() {
            return Err("neither the results table nor the digestion block could be read".into());
        }
        let (measure, cut, what) = match (psms, peptides) {
            (Some(psms), _) if psms < 20.0 => (
                measured("decoy_psms", psms, "PSMs"),
                threshold(
                    "<",
                    20.0,
                    "convention: q-values from fewer decoys move in coarse steps; not cut from data",
                ),
                format!("{psms} decoy PSMs pass 1% FDR"),
            ),
            (_, Some(peptides)) if peptides < 50.0 => (
                measured("decoy_peptides", peptides, "peptides"),
                threshold(
                    "<",
                    50.0,
                    "convention: q-values from fewer decoys move in coarse steps; not cut from data",
                ),
                format!("{peptides} decoy peptides pass 1% FDR"),
            ),
            _ => return Ok(()),
        };
        self.push(Finding {
            code: "SP-ID-001".into(),
            title: "The FDR estimate rests on few decoys".into(),
            severity: Severity::Info,
            message: format!(
                "{what}; q-values from so few decoys are coarse, so the true error rate at 1% is uncertain"
            ),
            scope: run_scope(),
            measured: measure,
            threshold: cut,
            confidence: None,
            evidence: vec![
                Evidence {
                    path: "results.sage.parquet".into(),
                    pointer: None,
                    row: None,
                    columns: vec!["is_decoy".into(), "rank".into(), "spectrum_q".into()],
                },
                pointer_evidence("/qc/digestion/total"),
            ],
            suggested_change: Vec::new(),
            requires_rerun: false,
            docs: docs("SP-ID-001"),
        });
        Ok(())
    }

    /// SP-DB-001: no contaminant proteins were searched.
    fn contaminants_not_searched(&mut self) -> Outcome {
        let database = config(&self.sources.summary)
            .and_then(|config| config.get("database"))
            .ok_or_else(|| "the run's configuration was not recorded".to_string())?;
        let searched = database
            .get("contaminant_fasta")
            .is_some_and(|value| !value.is_null());
        if searched {
            return Ok(());
        }
        let in_fasta = self
            .sources
            .fasta_has_contaminants
            .ok_or_else(|| "the searched FASTA could not be read".to_string())?;
        if in_fasta {
            return Ok(());
        }
        self.push(Finding {
            code: "SP-DB-001".into(),
            title: "No contaminant proteins were searched".into(),
            severity: Severity::Info,
            message: "no contaminant_fasta was set and the FASTA has no contaminant or keratin entries, so keratin, trypsin and serum proteins in the sample are matched to the sample's own proteins or left unexplained".into(),
            scope: run_scope(),
            measured: None,
            threshold: None,
            confidence: None,
            evidence: vec![pointer_evidence("/provenance/metadata/config/database")],
            suggested_change: vec![json!({
                "op": "add",
                "path": "/database/contaminant_fasta",
                "value": "assets/contaminants/universal-contaminants.fasta"
            })],
            requires_rerun: true,
            docs: docs("SP-DB-001"),
        });
        Ok(())
    }

    fn composition(&self) -> Result<Table, String> {
        self.sources
            .composition
            .clone()
            .ok_or_else(|| "qc.composition.tsv was not written or could not be read".to_string())
    }

    /// File ids in the order files appear in `qc.tsv` (or the composition
    /// table when `qc.tsv` is missing).
    fn file_id(&self, file: &str, fallback: &Table) -> usize {
        let order = self.sources.qc.as_ref().unwrap_or(fallback);
        let mut seen: Vec<String> = Vec::new();
        for row in order.rows() {
            let name = row.text("file").unwrap_or_default();
            if !seen.iter().any(|known| known == name) {
                seen.push(name.to_string());
            }
        }
        seen.iter().position(|name| name == file).unwrap_or(0)
    }

    /// SP-MOD-001: confident peptides hold far fewer cysteines than the
    /// identified proteins do; cysteine alkylation was probably not what the
    /// search assumed.
    fn cysteine_depleted(&mut self) -> Outcome {
        let composition = self.composition()?;
        let totals = observed_totals(&composition);
        let static_c = config(&self.sources.summary)
            .and_then(|config| config.pointer("/database/static_mods/C"))
            .and_then(Value::as_f64);
        for row in file_rows(&composition) {
            if row.text("residue") != Some("C") {
                continue;
            }
            let (Some(ratio), Some(expected)) = (
                row.number("log2_ratio"),
                expected_among_observed(&totals, &row),
            ) else {
                continue;
            };
            if ratio >= -1.0 || expected < 200.0 {
                continue;
            }
            let file = row.text("file").unwrap_or_default().to_string();
            let searched = match static_c {
                Some(mass) => format!("the search fixed C at {mass:+.4} Da"),
                None => "the search had no fixed cysteine modification".into(),
            };
            self.push(Finding {
                code: "SP-MOD-001".into(),
                title: "Cysteine-containing peptides are depleted".into(),
                severity: Severity::Info,
                message: format!(
                    "{file}: cysteine is {:.1}-fold under-represented in confident peptides (log2 ratio {ratio:.2}, {expected:.0} expected residues); {searched}. Either alkylation was incomplete (search C +57.021 as a variable modification to see the share) or the reagent was another: acrylamide (+71.037), N-ethylmaleimide (+125.048), MMTS (+45.988), iodoacetic acid (+58.005), or none",
                    2f64.powf(-ratio)
                ),
                scope: file_scope(&file, self.file_id(&file, &composition)),
                measured: measured("c_log2_ratio", ratio, "log2"),
                threshold: threshold(
                    "<",
                    -1.0,
                    "correctly alkylated files reach -0.36; C searched at the wrong mass -5.9 or lower (docs/findings.md#validation)",
                ),
                confidence: None,
                evidence: vec![row_evidence(
                    "qc.composition.tsv",
                    &file,
                    &["residue", "observed", "expected", "log2_ratio"],
                )],
                suggested_change: Vec::new(),
                requires_rerun: true,
                docs: docs("SP-MOD-001"),
            });
        }
        Ok(())
    }

    /// SP-MOD-002: a residue other than C is depleted; a modification that
    /// changes it was probably not searched.
    fn residue_depleted(&mut self) -> Outcome {
        let composition = self.composition()?;
        let totals = observed_totals(&composition);
        let variable = config(&self.sources.summary)
            .and_then(|config| config.pointer("/database/variable_mods"))
            .cloned()
            .unwrap_or(Value::Null);
        for row in file_rows(&composition) {
            let Some(residue) = row.text("residue").filter(|residue| *residue != "C") else {
                continue;
            };
            let (Some(ratio), Some(expected)) = (
                row.number("log2_ratio"),
                expected_among_observed(&totals, &row),
            ) else {
                continue;
            };
            if ratio >= MOD002_LOG2 || expected < 500.0 {
                continue;
            }
            let (cause, patch): (&str, Option<(&str, f64)>) = match residue {
                "M" => (
                    "oxidation, or alkylation with an iodine reagent",
                    Some(("M", 15.994915)),
                ),
                "K" => ("carbamylation (urea) or a label", Some(("K", 43.005814))),
                "N" => ("deamidation", Some(("N", 0.984016))),
                "Q" => ("deamidation", Some(("Q", 0.984016))),
                "S" | "T" | "Y" => ("phosphorylation", None),
                _ => ("an unsearched modification", None),
            };
            // A patch only when that mass is not already searched there.
            let suggested_change = patch
                .filter(|(site, mass)| {
                    !variable
                        .get(*site)
                        .and_then(Value::as_array)
                        .is_some_and(|masses| {
                            masses
                                .iter()
                                .filter_map(Value::as_f64)
                                .any(|searched| (searched - mass).abs() < 0.01)
                        })
                })
                .map(|(site, mass)| match variable.get(site) {
                    Some(_) => vec![json!({
                        "op": "add", "path": format!("/database/variable_mods/{site}/-"), "value": mass
                    })],
                    None => vec![json!({
                        "op": "add", "path": format!("/database/variable_mods/{site}"), "value": [mass]
                    })],
                })
                .unwrap_or_default();
            let file = row.text("file").unwrap_or_default().to_string();
            self.push(Finding {
                code: "SP-MOD-002".into(),
                title: "A residue is depleted; a modification is probably not searched".into(),
                severity: Severity::Info,
                message: format!(
                    "{file}: {residue} is {:.1}-fold under-represented in confident peptides (log2 ratio {ratio:.2}, {expected:.0} expected residues); a likely cause is {cause}",
                    2f64.powf(-ratio)
                ),
                scope: file_scope(&file, self.file_id(&file, &composition)),
                measured: measured(&format!("{residue}_log2_ratio"), ratio, "log2"),
                threshold: threshold(
                    "<",
                    MOD002_LOG2,
                    "clean files reach -0.78 (W); a dropped M oxidation moves M only from -0.50 to -0.55, so it is not detected (docs/findings.md#validation)",
                ),
                confidence: None,
                evidence: vec![row_evidence(
                    "qc.composition.tsv",
                    &file,
                    &["residue", "observed", "expected", "log2_ratio"],
                )],
                requires_rerun: !suggested_change.is_empty(),
                suggested_change,
                docs: docs("SP-MOD-002"),
            });
        }
        Ok(())
    }

    /// SP-ID-002: few MS2 spectra identified, with the likely cause taken
    /// from the other findings of the run.
    fn low_identification(&mut self) -> Outcome {
        let summary = &self.sources.summary;
        let wide = config(summary)
            .and_then(|config| config.get("wide_window"))
            .and_then(Value::as_bool)
            .unwrap_or(false);
        if wide {
            return Err("wide-window (DIA) search: identified share is not comparable".into());
        }
        let qc = self.qc()?.clone();
        let rows = qc.rows().collect::<Vec<_>>();
        let pct = rows
            .iter()
            .map(|row| row.number("ms2_identified_pct").unwrap_or(0.0))
            .collect::<Vec<_>>();
        let z = robust_z(&pct);
        let causes = |file: &str, findings: &[Finding]| {
            let mut codes = findings
                .iter()
                .filter(|finding| {
                    matches!(
                        finding.code.as_str(),
                        "SP-MASS-001" | "SP-MASS-002" | "SP-MOD-001" | "SP-MOD-002" | "SP-IO-002"
                    ) && finding
                        .scope
                        .file
                        .as_deref()
                        .is_none_or(|name| name == file)
                })
                .map(|finding| finding.code.clone())
                .collect::<Vec<_>>();
            codes.sort();
            codes.dedup();
            codes
        };
        for (file_id, row) in rows.iter().enumerate() {
            let file = row.text("file").unwrap_or_default().to_string();
            // Files with no MS2 at all are SP-IO-001's.
            if row.number("ms2_spectra").unwrap_or(0.0) == 0.0 {
                continue;
            }
            let (measure, cut) = if pct[file_id] < 10.0 {
                (
                    measured("ms2_identified_pct", pct[file_id], "percent"),
                    threshold(
                        "<",
                        10.0,
                        "clean files reach 16.7%; the wrong species 0.3% (docs/findings.md#validation)",
                    ),
                )
            } else if let Some(z) = z[file_id].filter(|&z| z < -3.0) {
                (
                    measured("ms2_identified_pct_robust_z", z, "robust z"),
                    threshold(
                        "<",
                        -3.0,
                        "clean files reach -0.18 (docs/findings.md#validation)",
                    ),
                )
            } else {
                continue;
            };
            let found = causes(&file, &self.findings);
            let cause = match found.is_empty() {
                true => "no other check names a cause: check the database (species), the enzyme and the instrument settings".to_string(),
                false => format!("likely causes, from other findings: {}", found.join(", ")),
            };
            self.push(Finding {
                code: "SP-ID-002".into(),
                title: "Few MS2 spectra were identified".into(),
                severity: Severity::Info,
                message: format!(
                    "{file}: {:.1}% of MS2 spectra identified at 1% FDR; {cause}",
                    pct[file_id]
                ),
                scope: file_scope(&file, file_id),
                measured: measure,
                threshold: cut,
                confidence: None,
                evidence: vec![row_evidence(
                    "qc.tsv",
                    &file,
                    &["ms2_spectra", "ms2_identified", "ms2_identified_pct"],
                )],
                suggested_change: Vec::new(),
                requires_rerun: false,
                docs: docs("SP-ID-002"),
            });
        }
        Ok(())
    }
}

/// Whether a FASTA accession names a contaminant or keratin entry: a
/// contaminant prefix (`Cont_`, `CON__`, `contam`) or a UniProt keratin
/// mnemonic (`K1C*`, `K2C*`).
pub fn is_contaminant_entry(accession: &str) -> bool {
    let lower = accession.to_ascii_lowercase();
    ["cont_", "con__", "contam", "|k1c", "|k2c"]
        .iter()
        .any(|marker| lower.contains(marker))
}

/// Read an output directory into [`Sources`]. Missing files leave their
/// source empty, so the checks that need them are skipped with a reason.
pub fn read_directory(directory: &std::path::Path) -> anyhow::Result<Sources> {
    let summary_path = directory.join("run-summary.json");
    let summary: Value =
        serde_json::from_slice(&std::fs::read(&summary_path).map_err(|error| {
            anyhow::anyhow!("cannot read {}: {error}", summary_path.display())
        })?)?;
    let table = |name: &str| {
        std::fs::read_to_string(directory.join(name))
            .ok()
            .map(|text| Table::parse(&text))
    };
    let decoy_psms = decoy_psms_from_results(directory);
    let fasta_has_contaminants = summary
        .pointer("/provenance/metadata/fasta/path")
        .and_then(Value::as_str)
        .and_then(|path| {
            let path = path.strip_prefix("file://").unwrap_or(path);
            let text = std::fs::read_to_string(path).ok()?;
            // The accession only (the header's first word), as a run sees it.
            Some(
                text.lines()
                    .filter_map(|line| line.strip_prefix('>'))
                    .filter_map(|header| header.split_whitespace().next())
                    .any(is_contaminant_entry),
            )
        });
    Ok(Sources {
        qc: table("qc.tsv"),
        gradient: table("qc.gradient.tsv"),
        composition: table("qc.composition.tsv"),
        summary,
        decoy_psms,
        fasta_has_contaminants,
    })
}

/// Rank-1 decoy PSMs at spectrum q-value <= 0.01 in `results.sage.parquet`
/// (or `results.sage.tsv`).
fn decoy_psms_from_results(directory: &std::path::Path) -> Option<usize> {
    let passes = |decoy: bool, rank: f64, q: f64| decoy && rank == 1.0 && q <= 0.01;
    let parquet = directory.join("results.sage.parquet");
    if let Ok(file) = std::fs::File::open(&parquet) {
        use parquet::file::reader::{FileReader, SerializedFileReader};
        use parquet::record::Field;
        let reader = SerializedFileReader::new(file).ok()?;
        let mut count = 0;
        for row in reader.get_row_iter(None).ok()? {
            let row = row.ok()?;
            let (mut decoy, mut rank, mut q) = (false, 0.0, f64::INFINITY);
            for (name, value) in row.get_column_iter() {
                let number = match value {
                    Field::Int(v) => *v as f64,
                    Field::Long(v) => *v as f64,
                    Field::Float(v) => *v as f64,
                    Field::Double(v) => *v,
                    Field::Bool(v) => f64::from(u8::from(*v)),
                    _ => continue,
                };
                match name.as_str() {
                    "is_decoy" => decoy = number != 0.0,
                    "rank" => rank = number,
                    "spectrum_q" => q = number,
                    _ => {}
                }
            }
            count += usize::from(passes(decoy, rank, q));
        }
        return Some(count);
    }
    let text = std::fs::read_to_string(directory.join("results.sage.tsv")).ok()?;
    let table = Table::parse(&text);
    Some(
        table
            .rows()
            .filter(|row| {
                let decoy = matches!(row.text("is_decoy"), Some("true") | Some("1"))
                    || row.number("label") == Some(-1.0);
                passes(
                    decoy,
                    row.number("rank").unwrap_or(0.0),
                    row.number("spectrum_q").unwrap_or(f64::INFINITY),
                )
            })
            .count(),
    )
}

/// The per-file rows of `qc.composition.tsv`, without its run-level `total`
/// rows (which count each sequence once across the run and are not a file).
fn file_rows<'t>(composition: &'t Table) -> impl Iterator<Item = Row<'t>> {
    composition
        .rows()
        .filter(|row| row.text("file") != Some(COMPOSITION_TOTAL))
}

const COMPOSITION_TOTAL: &str = "total";

/// Interior residues observed per file in `qc.composition.tsv`.
fn observed_totals(composition: &Table) -> Vec<(String, f64)> {
    let mut totals: Vec<(String, f64)> = Vec::new();
    for row in composition.rows() {
        let file = row.text("file").unwrap_or_default();
        let observed = row.number("observed").unwrap_or(0.0);
        match totals.iter_mut().find(|(name, _)| name == file) {
            Some((_, total)) => *total += observed,
            None => totals.push((file.to_string(), observed)),
        }
    }
    totals
}

/// How many residues of this row's kind the file would hold if it matched
/// the database: its expected fraction times the residues observed. The
/// `expected` column is the database's raw count, not on this scale.
fn expected_among_observed(totals: &[(String, f64)], row: &Row<'_>) -> Option<f64> {
    let file = row.text("file")?;
    let total = totals.iter().find(|(name, _)| name == file)?.1;
    Some(row.number("expected_fraction")? * total)
}

#[cfg(test)]
#[path = "../tests/unit/findings.rs"]
mod tests;
