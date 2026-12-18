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
    /// The check's precision on its validation searches, (TP + 1) /
    /// (TP + FP + 2). In-sample: the thresholds were cut on the same
    /// searches. `null` for facts and for checks with no detection.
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
    /// The results table's name and its row count (every reported PSM: all
    /// ranks, targets and decoys, any q-value); `None` when it could not be
    /// read.
    pub results_rows: Option<(String, usize)>,
    /// Files whose PSM spectrum ids are Bruker TDF native ids (`frame=`).
    /// Read only for a run of mzML input in which no ion mobility was
    /// observed; `None` otherwise or when the results table could not be
    /// read.
    pub bruker_id_files: Option<Vec<String>>,
    /// Contaminant proteins whose sequence equals a target protein's; `None`
    /// when no contaminant proteins were searched or a FASTA could not be
    /// read.
    pub contaminant_overlap: Option<ContaminantOverlap>,
    /// The confident PSMs of the results table (rank 1, target, spectrum
    /// q-value <= 0.01), for the checks that judge identifications; `None`
    /// when the results table could not be read.
    pub psms: Option<Vec<Psm>>,
    /// `lfq.parquet`'s features and those credited to more than one
    /// peptide; `None` when there is no LFQ table.
    pub lfq_features: Option<LfqFeatures>,
}

/// LFQ features: (file, apex retention time, intensity) of quantified
/// target rows. One credited to two or more peptides is shared.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LfqFeatures {
    /// Distinct quantified target features.
    pub features: usize,
    /// Shared features, as (file, peptides), sorted.
    pub shared: Vec<(String, Vec<String>)>,
}

/// A confident PSM: rank 1, target, spectrum q-value <= 0.01, with the
/// columns the checks read.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Psm {
    pub file: String,
    /// The modified peptide as written (`PEPM[+15.9949]K`, `[+42.0106]-PEP`).
    pub peptide: String,
    pub stripped: String,
    /// Protein accessions, `;`-separated.
    pub proteins: String,
    /// Retention time, minutes.
    pub rt: f64,
    /// Observed precursor mass error, ppm (after the isotope error).
    pub precursor_ppm: f64,
    /// The error after the run's mass correction
    /// (`calibrated_precursor_ppm`); NaN when absent.
    pub calibrated_ppm: f64,
    /// Observed precursor neutral mass, Da.
    pub expmass: f64,
    /// Protein q-value; infinite when absent.
    pub protein_q: f64,
    pub contaminant: bool,
    /// The first protein the peptide maps to and the peptide's start in it
    /// (`protein_sites`); `None` when the results table does not have it.
    pub first_site: Option<(String, i64)>,
}

/// Contaminant proteins with the same sequence as a target protein: their
/// peptides are all flagged `is_contaminant`, the sample's own included.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct ContaminantOverlap {
    /// Contaminant proteins searched (from `contaminant_fasta` and the
    /// contaminant entries of the FASTA).
    pub contaminant_proteins: usize,
    /// Accessions of those identical to a target protein, in file order.
    pub identical: Vec<String>,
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
    "SP-IO-005",
    "SP-IO-007",
    "SP-MASS-001",
    "SP-MASS-002",
    "SP-MASS-007",
    "SP-DIG-001",
    "SP-ID-001",
    "SP-DB-001",
    "SP-MOD-001",
    "SP-MOD-002",
    "SP-MOD-009",
    "SP-MOD-007",
    "SP-MASS-005",
    "SP-ID-002",
    "SP-MASS-006",
    "SP-ID-007",
    "SP-ID-008",
    "SP-ID-009",
    "SP-IO-006",
    "SP-DB-004",
    "SP-DB-005",
    "SP-QNT-006",
    "SP-QNT-004",
    "SP-QNT-007",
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
/// SP-MASS-007 fires when the required fragment error reaches this multiple
/// of the fragment window's narrower half-width.
const MASS007_RATIO: f64 = 2.0;
/// SP-MASS-007: confident PSMs the fragment estimate needs before it is
/// judged.
const MASS007_MIN_PSMS: f64 = 500.0;
/// MS2 spectra per distinct precursor at which a file's spectra repeat their
/// precursors (a conversion that keeps every repeat, several activations of
/// one precursor): SP-ID-002 then judges identified spectra against distinct
/// precursors.
const REPEATED_PRECURSOR_RATIO: f64 = 1.5;
/// MS2 spectra per distinct precursor at which a file cycles through a few
/// isolation windows: a DIA acquisition. DDA files hold about one.
const DIA_SPECTRA_PER_PRECURSOR: f64 = 20.0;
/// SP-MASS-002 fires when the bias exceeds this multiple of max(2 ppm, sigma / 2).
const MASS002_RATIO: f64 = 1.5;
/// SP-ID-007 and SP-QNT-007: judged MS2 spectra a file needs.
const ISOLATION_MIN_MS2: u64 = 500;
/// SP-ID-007: the share of MS2 spectra below 75% purity reported.
const ID007_SHARE_PCT: f64 = 30.0;
/// SP-QNT-007: the share of MS2 spectra below 50% purity reported.
const QNT007_SHARE_PCT: f64 = 20.0;
/// SP-QNT-004: shared LFQ features needed before they are reported.
const QNT004_MIN_SHARED: usize = 10;
/// SP-DB-005: proteins a species needs before it is judged.
const DB005_MIN_PROTEINS: usize = 10;
/// SP-DB-005: a species with at most this share of the run's proteins is
/// minor.
const DB005_MINOR_PCT: f64 = 10.0;
/// SP-DB-005: a single-peptide share this high or higher is reported.
const DB005_ONE_PEPTIDE_PCT: f64 = 50.0;
/// Gly-Gly remnant on K (Unimod 121), and two carbamidomethyl groups.
const GLY_GLY: f64 = 114.042927;
/// SP-MOD-007: distinct Gly-Gly lysine peptides needed before the pattern
/// is judged.
const MOD007_MIN_SITES: usize = 30;
/// SP-MOD-007: a Gly-Gly site is its K and up to this many residues
/// (itself included) from there.
const MOD007_SITE_CONTEXT: usize = 7;
/// SP-MOD-007: a share of Gly-Gly on the first residue this high or higher
/// is reported.
const MOD007_FIRST_PCT: f64 = 50.0;

/// The mass of a modification label as written in a peptide: a signed
/// number (`+114.0429`), or the name of a recorded named modification.
fn label_mass(label: &str, database: &Value) -> Option<f64> {
    label.parse::<f64>().ok().or_else(|| {
        ["static_mods", "variable_mods"].iter().find_map(|section| {
            let entry = database.get(*section)?.get(label)?;
            entry
                .as_f64()
                .or_else(|| entry.get("mass").and_then(Value::as_f64))
        })
    })
}

/// SP-MOD-009: PSMs a modification, and the unmodified reference, need.
const MOD009_MIN_PSMS: usize = 50;
/// SP-MOD-009: the reference spread is at least this, so a very tight run
/// does not report a trivial shift.
const MOD009_SPREAD_FLOOR_PPM: f64 = 1.0;
/// SP-MOD-009: the smallest Da tolerance for matching an explanation.
const MOD009_MIN_DA_TOLERANCE: f64 = 0.002;
/// SP-MOD-009: unmodified PSMs a file needs before its median sets its
/// baseline; a file with fewer is left out.
const MOD009_MIN_FILE_REFERENCE: usize = 20;
/// SP-MOD-009: errors the mixture is fitted to at most; larger sets are
/// thinned evenly.
const MOD009_MAX_FIT: usize = 5000;
/// SP-MOD-009: signed mass differences (observed minus calculated, Da) a
/// second population is checked against: what was called the modification
/// against what it may have been. Isotope errors are already removed from
/// `precursor_ppm` in a closed search, so a whole 13C is not listed.
const NEAR_ISOBARIC: &[(&str, f64)] = &[
    (
        "the unmodified peptide's 13C peak called deamidated (1.00335 vs 0.98402 Da)",
        0.019335,
    ),
    ("trimethylation called acetylation, or K called Q", 0.036385),
    (
        "acetylation called trimethylation, or Q called K",
        -0.036385,
    ),
    ("phosphorylation called sulfation", 0.009509),
    ("sulfation called phosphorylation", -0.009509),
];

/// The residue modifications written in a peptide, as (index in the
/// unmodified sequence, residue, label); terminal ones are left out.
fn residue_modifications(peptide: &str) -> Vec<(usize, char, String)> {
    let mut found = Vec::new();
    let mut residues = 0usize;
    let mut last = None;
    let mut previous = None;
    let mut chars = peptide.chars();
    while let Some(c) = chars.next() {
        if c == '[' {
            let label = chars.by_ref().take_while(|&c| c != ']').collect::<String>();
            // `PEP-[mod]` is the C-terminus; `[mod]-PEP`, the N-terminus,
            // has no residue before it.
            let terminal = previous == Some('-');
            if let (Some((index, residue)), false) = (last, terminal) {
                found.push((index, residue, label));
            }
            previous = Some(']');
        } else {
            if c.is_ascii_uppercase() {
                last = Some((residues, c));
                residues += 1;
            }
            previous = Some(c);
        }
    }
    found
}

/// The modifications written in a peptide (`PEPM[+15.9949]K`,
/// `[+42.0106]-PEP`, `M[Oxidation]`), as (site, label): the residue, or
/// `N-term`/`C-term`.
fn peptide_modifications(peptide: &str) -> Vec<(String, String)> {
    let mut found = Vec::new();
    let mut residue = None;
    let mut rest = peptide;
    while let Some(open) = rest.find('[') {
        let before = &rest[..open];
        if let Some(last) = before.chars().rev().find(|c| c.is_ascii_uppercase()) {
            residue = Some(last);
        }
        let Some(close) = rest[open..].find(']') else {
            break;
        };
        let label = &rest[open + 1..open + close];
        let after = &rest[open + close + 1..];
        // `[mod]-PEP` has no residue before it: the N-terminus.
        let site = if before.ends_with('-') && after.is_empty() {
            "C-term".to_string()
        } else {
            residue.map(String::from).unwrap_or_else(|| "N-term".into())
        };
        found.push((site, label.to_string()));
        rest = after;
    }
    found
}

/// Robust standard deviation: 1.4826 times the median absolute deviation.
fn robust_sd(values: &[f64]) -> f64 {
    let Some(centre) = median(values) else {
        return 0.0;
    };
    median(
        &values
            .iter()
            .map(|v| (v - centre).abs())
            .collect::<Vec<_>>(),
    )
    .unwrap_or(0.0)
        * 1.4826
}

/// A two-component Gaussian mixture: `weight` is the first component's.
#[derive(Debug, Clone, Copy)]
struct Mixture {
    weight: f64,
    mean1: f64,
    sd1: f64,
    mean2: f64,
    sd2: f64,
}

impl Mixture {
    /// Whether `x` more likely belongs to the first component.
    fn in_first(&self, x: f64) -> bool {
        let density = |mean: f64, sd: f64| (-(x - mean).powi(2) / (2.0 * sd * sd)).exp() / sd;
        self.weight * density(self.mean1, self.sd1)
            >= (1.0 - self.weight) * density(self.mean2, self.sd2)
    }
}

/// At most `limit` values: a random sample without replacement, from a
/// fixed seed so a run's findings are reproducible.
/// Random, not an even stride, so an input whose order alternates between
/// populations keeps them all.
fn thinned(values: &[f64], limit: usize) -> Vec<f64> {
    if values.len() <= limit {
        return values.to_vec();
    }
    // SplitMix64.
    let mut state: u64 = 0x5eed_5a9e_f1d1_9600;
    let mut next = || {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    };
    // Reservoir sampling (Algorithm R): `limit` values chosen uniformly,
    // holding only the reservoir, never an index per input value.
    let mut reservoir = values[..limit].to_vec();
    for (n, &value) in values.iter().enumerate().skip(limit) {
        let pick = (next() % (n as u64 + 1)) as usize;
        if pick < limit {
            reservoir[pick] = value;
        }
    }
    reservoir
}

/// The mixture fit stops after this many EM passes at most.
const MIXTURE_MAX_ITERATIONS: usize = 200;
/// The mixture fit stops when the log-likelihood gains less than this per
/// value in a pass.
const MIXTURE_TOLERANCE: f64 = 1e-7;

/// Two populations, when a two-component Gaussian mixture fits `values`
/// better than one by BIC 10, the smaller component holds at least 10%,
/// and the components are separated (Ashman's D above 2).
fn two_populations(values: &[f64]) -> Option<Mixture> {
    let n = values.len() as f64;
    let normal = |x: f64, mean: f64, sd: f64| {
        (-(x - mean).powi(2) / (2.0 * sd * sd)).exp() / (sd * (2.0 * std::f64::consts::PI).sqrt())
    };
    let mean = values.iter().sum::<f64>() / n;
    let sd = (values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n)
        .sqrt()
        .max(1e-3);
    let one = values
        .iter()
        .map(|&x| normal(x, mean, sd).max(1e-300).ln())
        .sum::<f64>();
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    let mut m = Mixture {
        weight: 0.5,
        mean1: sorted[sorted.len() / 4],
        sd1: sd,
        mean2: sorted[sorted.len() * 3 / 4],
        sd2: sd,
    };
    let mut previous = f64::NEG_INFINITY;
    for _ in 0..MIXTURE_MAX_ITERATIONS {
        let resp = values
            .iter()
            .map(|&x| {
                let a = m.weight * normal(x, m.mean1, m.sd1);
                let b = (1.0 - m.weight) * normal(x, m.mean2, m.sd2);
                if a + b > 0.0 {
                    a / (a + b)
                } else {
                    0.5
                }
            })
            .collect::<Vec<_>>();
        let w1 = resp.iter().sum::<f64>();
        let w2 = n - w1;
        if w1 < 1.0 || w2 < 1.0 {
            return None;
        }
        let mean1 = values.iter().zip(&resp).map(|(x, r)| x * r).sum::<f64>() / w1;
        let mean2 = values
            .iter()
            .zip(&resp)
            .map(|(x, r)| x * (1.0 - r))
            .sum::<f64>()
            / w2;
        let var1 = values
            .iter()
            .zip(&resp)
            .map(|(x, r)| r * (x - mean1).powi(2))
            .sum::<f64>()
            / w1;
        let var2 = values
            .iter()
            .zip(&resp)
            .map(|(x, r)| (1.0 - r) * (x - mean2).powi(2))
            .sum::<f64>()
            / w2;
        m = Mixture {
            weight: w1 / n,
            mean1,
            sd1: var1.sqrt().max(1e-3),
            mean2,
            sd2: var2.sqrt().max(1e-3),
        };
        let likelihood = values
            .iter()
            .map(|&x| {
                (m.weight * normal(x, m.mean1, m.sd1)
                    + (1.0 - m.weight) * normal(x, m.mean2, m.sd2))
                .max(1e-300)
                .ln()
            })
            .sum::<f64>();
        if (likelihood - previous).abs() <= MIXTURE_TOLERANCE * n {
            break;
        }
        previous = likelihood;
    }
    let two = values
        .iter()
        .map(|&x| {
            (m.weight * normal(x, m.mean1, m.sd1) + (1.0 - m.weight) * normal(x, m.mean2, m.sd2))
                .max(1e-300)
                .ln()
        })
        .sum::<f64>();
    let bic1 = -2.0 * one + 2.0 * n.ln();
    let bic2 = -2.0 * two + 5.0 * n.ln();
    let ashman = std::f64::consts::SQRT_2 * (m.mean1 - m.mean2).abs()
        / (m.sd1.powi(2) + m.sd2.powi(2)).sqrt();
    (bic2 + 10.0 < bic1 && m.weight.min(1.0 - m.weight) >= 0.1 && ashman > 2.0).then_some(m)
}

/// SP-MASS-006: retention-time bins of equal PSM count per file.
const MASS006_BINS: usize = 10;
/// SP-MASS-006: confident PSMs a file needs before its drift is judged (20
/// per bin).
const MASS006_MIN_PSMS: usize = 200;
/// SP-MASS-006: a span of the bin medians this wide or wider is reported.
const MASS006_RANGE_PPM: f64 = 3.0;
/// SP-MASS-006: the span must also reach this many standard errors of a bin
/// median; ten bins of pure noise span about 3 standard errors.
const MASS006_SE_MULTIPLE: f64 = 6.0;
/// SP-MASS-006: bin medians whose least-squares line explains this share of
/// their variation are a linear trend.
const MASS006_TREND_R2: f64 = 0.5;
/// SP-MASS-005: an ion trap's fragment window below this many ppm (ion-trap
/// fragment errors are tenths of a Da: 300 ppm at m/z 1000 is 0.3 Da).
const MASS005_ION_TRAP_PPM: f64 = 100.0;
/// SP-MASS-005: an accurate analyzer's fragment window of this many Da or
/// more (100 ppm at m/z 1000; such analyzers need about 20 ppm).
const MASS005_ACCURATE_DA: f64 = 0.1;

struct Checker<'a> {
    sources: &'a Sources,
    run: Vec<String>,
    skipped: Vec<SkippedCheck>,
    findings: Vec<Finding>,
}

/// One file's MS2 spectra, distinct precursors (selected m/z and charge)
/// and spectra with a charged precursor, from `qc.acquisition`.
#[derive(Debug, Clone)]
struct Acquired {
    file: String,
    spectra: u64,
    precursors: u64,
    charged: Option<u64>,
}

impl Acquired {
    fn per_precursor(&self) -> f64 {
        self.spectra as f64 / self.precursors as f64
    }

    /// A DIA acquisition: many spectra per isolation window, and most
    /// without a charge. Repeated targeted scans (PRM) state their charge.
    /// A summary without the charge count is judged on the ratio alone.
    fn is_dia(&self) -> bool {
        self.per_precursor() >= DIA_SPECTRA_PER_PRECURSOR
            && self
                .charged
                .is_none_or(|charged| (charged as f64) < 0.5 * self.spectra as f64)
    }

    /// Spectra repeat their precursors (a conversion that keeps every
    /// repeat, several activations, repeated targeted scans).
    fn repeats(&self) -> bool {
        self.per_precursor() >= REPEATED_PRECURSOR_RATIO && !self.is_dia()
    }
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
            "SP-IO-005" => checker.narrow_ms1_excluded(),
            "SP-IO-007" => checker.unreadable_spectra(),
            "SP-MASS-001" => checker.precursor_window(),
            "SP-MASS-002" => checker.mass_offset(),
            "SP-MASS-007" => checker.fragment_window(),
            "SP-DIG-001" => checker.missed_cleavages(),
            "SP-ID-001" => checker.few_decoys(),
            "SP-DB-001" => checker.contaminants_not_searched(),
            "SP-MOD-001" => checker.cysteine_depleted(),
            "SP-MOD-002" => checker.residue_depleted(),
            "SP-MOD-009" => checker.modification_mass_populations(),
            "SP-MOD-007" => checker.over_alkylation(),
            "SP-ID-002" => checker.low_identification(),
            "SP-MASS-005" => checker.fragment_tolerance_fits_analyzer(),
            "SP-MASS-006" => checker.mass_drift(),
            "SP-ID-007" => checker.chimeras_not_searched(),
            "SP-ID-008" => checker.rows_are_not_identifications(),
            "SP-ID-009" => checker.search_space(),
            "SP-IO-006" => checker.mobility_not_used(),
            "SP-DB-004" => checker.contaminants_overlap_targets(),
            "SP-DB-005" => checker.minor_species(),
            "SP-QNT-006" => checker.tmt_impurities(),
            "SP-QNT-004" => checker.shared_lfq_features(),
            "SP-QNT-007" => checker.tmt_ratio_compression(),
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

/// A file's scope; `file_id` is its position in `qc.tsv`, absent when the
/// file is not found there.
fn file_scope(file: &str, file_id: impl Into<Option<usize>>) -> Scope {
    Scope {
        kind: ScopeKind::File,
        file: Some(file.into()),
        file_id: file_id.into(),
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
/// [`robust_z`] over the values that are known; a missing value is neither
/// scored nor part of the others' reference.
fn robust_z_known(values: &[Option<f64>]) -> Vec<Option<f64>> {
    let known = values
        .iter()
        .enumerate()
        .filter_map(|(index, value)| value.map(|value| (index, value)))
        .collect::<Vec<_>>();
    let scores = robust_z(&known.iter().map(|(_, value)| *value).collect::<Vec<_>>());
    let mut z = vec![None; values.len()];
    for ((index, _), score) in known.iter().zip(scores) {
        z[*index] = score;
    }
    z
}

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

    /// Whether the run searched with `wide_window` (DIA).
    fn wide_window(&self) -> bool {
        config(&self.sources.summary)
            .and_then(|config| config.get("wide_window"))
            .and_then(Value::as_bool)
            .unwrap_or(false)
    }

    /// Each file's MS2 spectra, distinct precursors and spectra with a
    /// charged precursor, from `qc.acquisition`, when the precursors were
    /// counted.
    fn spectra_per_precursor(&self) -> Vec<Acquired> {
        let Some(files) = self
            .sources
            .summary
            .pointer("/qc/acquisition/files")
            .and_then(Value::as_array)
        else {
            return Vec::new();
        };
        files
            .iter()
            .filter_map(|entry| {
                let file = entry.get("file")?.as_str()?.to_string();
                let precursors = entry.get("ms2_precursors")?.as_u64()?;
                let spectra = entry
                    .get("ms2_by_analyzer")?
                    .as_object()?
                    .values()
                    .filter_map(Value::as_u64)
                    .sum::<u64>();
                let charged = entry.get("ms2_with_charge").and_then(Value::as_u64);
                (precursors > 0).then_some(Acquired {
                    file,
                    spectra,
                    precursors,
                    charged,
                })
            })
            .collect()
    }

    /// The files whose MS2 spectra cycle through a few isolation windows
    /// without a charge, and whether every file of the run does.
    fn dia_acquired(&self) -> (Vec<Acquired>, bool) {
        let files = self.spectra_per_precursor();
        let dia = files
            .iter()
            .filter(|acquired| acquired.is_dia())
            .cloned()
            .collect::<Vec<_>>();
        let all = !dia.is_empty()
            && dia.len() == files.len()
            && self
                .sources
                .qc
                .as_ref()
                .is_none_or(|qc| qc.rows().count() <= files.len());
        (dia, all)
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
                evidence: std::iter::once(pointer_evidence(&format!("/warnings/{index}")))
                    .chain((code == "SP-CON-001").then(|| pointer_evidence("/qc/polymers")))
                    .collect(),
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
        // An empty or unreadable cell is missing, not 0.
        let column = |name: &str| rows.iter().map(|row| row.number(name)).collect::<Vec<_>>();
        let ms2 = column("ms2_spectra");
        let psms = column("psms");
        // `ms1_tic` is 0 for a file whose MS1 spectra were not read (a .raw
        // file without the polymer check, a .d file without LFQ): missing.
        let tic = rows
            .iter()
            .map(|row| {
                let read = row.number("ms1_read").is_none_or(|read| read > 0.0);
                row.number("ms1_tic").filter(|_| read)
            })
            .collect::<Vec<_>>();
        // Empty files are judged on their own; they are not part of the
        // reference the others are compared with.
        let present = (0..rows.len())
            .filter(|&file| ms2[file].is_some_and(|count| count > 0.0))
            .collect::<Vec<_>>();
        let relative = |values: &[Option<f64>]| {
            let in_reference = (0..values.len())
                .map(|file| values[file].filter(|_| present.contains(&file)))
                .collect::<Vec<_>>();
            robust_z_known(&in_reference)
        };
        let z_ms2 = relative(&ms2);
        let z_tic = relative(&tic);
        let z_psms = relative(&psms);
        let present_psms = present
            .iter()
            .filter_map(|&file| psms[file])
            .collect::<Vec<_>>();
        let median_psms = (present_psms.len() >= 2)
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
            if ms2[file_id] == Some(0.0) {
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
                .zip(psms[file_id])
                .filter(|&(median, count)| median > 0.0 && count < 0.01 * median)
                .map(|(median, count)| (count, count / median * 100.0));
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
                (None, Some((count, percent))) => (
                    format!("{file} has {count} PSMs, {percent:.2}% of the run median"),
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

    /// SP-IO-005: narrow MS1 scans (selected ion monitoring, zoom) that the
    /// run left out of quantification, MS1 QC and DIA. A fact: `info`.
    fn narrow_ms1_excluded(&mut self) -> Outcome {
        let Some(files) = self
            .sources
            .summary
            .pointer("/excluded_ms1_scans/files")
            .and_then(Value::as_array)
            .cloned()
        else {
            return Ok(());
        };
        let qc = self.sources.qc.clone();
        for (index, entry) in files.iter().enumerate() {
            let count = |key: &str| entry.get(key).and_then(Value::as_u64).unwrap_or(0);
            let (sim, zoom, window) = (
                count("selected_ion_monitoring"),
                count("zoom"),
                count("narrow_window"),
            );
            let total = sim + zoom + window;
            if total == 0 {
                continue;
            }
            let file = entry
                .get("file")
                .and_then(Value::as_str)
                .unwrap_or_default()
                .to_string();
            let file_id = qc.as_ref().and_then(|qc| self.file_id(&file, qc));
            self.push(Finding {
                code: "SP-IO-005".into(),
                title: "Narrow MS1 scans were left out".into(),
                severity: Severity::Info,
                message: format!(
                    "{file}: {total} narrow MS1 scans ({sim} selected ion monitoring, {zoom} zoom, {window} by scan window) were left out of quantification, MS1 quality control and DIA; their peaks are not comparable with full scans"
                ),
                scope: file_scope(&file, file_id),
                measured: measured("excluded_ms1_scans", total as f64, "spectra"),
                threshold: threshold(">", 0.0, "fact: any narrow MS1 scan"),
                confidence: None,
                evidence: vec![pointer_evidence(&format!(
                    "/excluded_ms1_scans/files/{index}"
                ))],
                suggested_change: Vec::new(),
                requires_rerun: false,
                docs: docs("SP-IO-005"),
            });
        }
        Ok(())
    }

    /// SP-IO-007: spectra the reader could not decode and left out of a
    /// file. A fact: `warning`.
    fn unreadable_spectra(&mut self) -> Outcome {
        let files = self
            .sources
            .summary
            .pointer("/qc/acquisition/files")
            .and_then(Value::as_array)
            .cloned()
            .ok_or_else(|| {
                "run-summary.json does not record what each file acquired".to_string()
            })?;
        let qc = self.sources.qc.clone();
        for (index, entry) in files.iter().enumerate() {
            let count = |level: &str| {
                entry
                    .pointer(&format!("/unreadable_spectra/{level}"))
                    .and_then(Value::as_u64)
                    .unwrap_or(0)
            };
            let (ms1, ms2) = (count("ms1"), count("ms2"));
            if ms1 + ms2 == 0 {
                continue;
            }
            let file = entry
                .get("file")
                .and_then(Value::as_str)
                .unwrap_or_default()
                .to_string();
            let file_id = qc.as_ref().and_then(|qc| self.file_id(&file, qc));
            self.push(Finding {
                code: "SP-IO-007".into(),
                title: "Spectra could not be read and were left out".into(),
                severity: Severity::Warning,
                message: format!(
                    "{file}: {ms1} MS1 and {ms2} MS2 spectra could not be decoded and were left out of the search, quantification and quality control; the log names the first reason. A timsTOF frame that holds no peaks fails this way too (sage-plus-tdf 0.3.0), and then nothing is lost"
                ),
                scope: file_scope(&file, file_id),
                measured: measured("unreadable_spectra", (ms1 + ms2) as f64, "spectra"),
                threshold: threshold(">", 0.0, "fact: any spectrum left out"),
                confidence: None,
                evidence: vec![pointer_evidence(&format!(
                    "/qc/acquisition/files/{index}/unreadable_spectra"
                ))],
                suggested_change: Vec::new(),
                requires_rerun: false,
                docs: docs("SP-IO-007"),
            });
        }
        Ok(())
    }

    /// SP-IO-002: a retention-time bin inside a file's MS2 range holding
    /// under a quarter of the file's typical MS2 spectra per bin.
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
            // The MS2 range runs from the first to the last bin with real
            // peptide elution: at least 10% of the file's median bin of
            // identified MS2 spectra, or of acquired ones in a table without
            // identifications. Acquired spectra alone stretch it over the
            // ramp and the wash, where the instrument picks noise.
            let identified = rows
                .iter()
                .any(|row| row.number("ms2_identified").is_some());
            let elution = if identified {
                "ms2_identified"
            } else {
                "ms2_acquired"
            };
            let ms2 = rows
                .iter()
                .filter_map(|row| row.number(elution))
                .filter(|&count| count > 0.0)
                .collect::<Vec<_>>();
            let Some(median_ms2) = median(&ms2) else {
                continue;
            };
            let in_range = |row: &Row<'_>| row.number(elution).unwrap_or(0.0) >= 0.1 * median_ms2;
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
            let low = |index: usize| count(index) < IO002_MS2_FRACTION * typical;
            // A dip, not an edge: a bin above the cut on both sides of it
            // within the range, so a slow ramp-up or ramp-down is not one.
            let dead = (first + 1..last)
                .filter(|&index| index > 0 && index + 1 < rows.len())
                .filter(|&index| low(index))
                .filter(|&index| {
                    (first..index).any(|before| !low(before))
                        && (index + 1..=last).any(|after| !low(after))
                })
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
                    &["bin", "ms2_acquired"],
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
        if self.wide_window() {
            return Err("wide-window (DIA) search: a precursor error is the distance from the isolation window's centre, not a mass error".into());
        }
        let (dia, all_dia) = self.dia_acquired();
        if all_dia {
            let first = &dia[0];
            return Err(format!(
                "every file is a DIA acquisition searched as DDA ({}: {} MS2 spectra cycle through {} isolation windows), so its precursor errors are not mass errors (see SP-ID-002)",
                first.file, first.spectra, first.precursors
            ));
        }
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
        if lo <= 0.0 || hi <= 0.0 {
            return Err("precursor_tol does not straddle 0 ppm (an offset window)".into());
        }
        let half = lo.min(hi);
        // Validated: clean runs need at most 1.14 x their half-width (timsTOF
        // at +-20 ppm), planted narrow windows at least 1.47 x.
        if required < MASS001_RATIO * half {
            return Ok(());
        }
        let widened = recommended.max(required).max(half).ceil();
        // DIA files searched as DDA put window distances into the run's
        // estimate: the DDA files may still be clipped, but the width it
        // asks for is not theirs, so no patch.
        let mixed = match dia.is_empty() {
            true => String::new(),
            false => format!(
                "; the estimate includes DIA acquisitions searched as DDA ({}), whose precursor errors are distances from the window centre, so the width needed is uncertain: search those files apart",
                dia.iter().map(|acquired| acquired.file.as_str()).collect::<Vec<_>>().join(", ")
            ),
        };
        self.push(Finding {
            code: "SP-MASS-001".into(),
            title: "The precursor window clips real mass errors".into(),
            severity: Severity::Info,
            message: format!(
                "confident PSMs need {required:.1} ppm, and precursor_tol allows {half:.1} ppm on its narrower side; matches beyond it are lost{mixed}"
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
            suggested_change: match dia.is_empty() {
                true => vec![json!({
                    "op": "replace", "path": "/precursor_tol", "value": {"ppm": [-widened, widened]}
                })],
                false => Vec::new(),
            },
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
        // A wide-window or DIA-as-DDA precursor error is the distance from
        // the isolation window's centre, not a mass error.
        let windows = self.wide_window() || self.dia_acquired().1;
        for kind in ["precursor", "fragment"] {
            if kind == "precursor" && windows {
                continue;
            }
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

    /// SP-MASS-007: the fragment errors the confident PSMs need reach well
    /// past the configured fragment window, so real fragment matches are cut
    /// off. The fragment twin of SP-MASS-001, at twice the half-width: clean
    /// timsTOF runs need up to 1.69 x a +-20 ppm window.
    fn fragment_window(&mut self) -> Outcome {
        let summary = &self.sources.summary;
        let estimate = summary
            .pointer("/recommended_tolerances/fragment")
            .filter(|value| !value.is_null())
            .ok_or_else(|| "no fragment tolerance estimate (too few confident PSMs)".to_string())?;
        let psms = summary
            .pointer("/recommended_tolerances/psms")
            .and_then(Value::as_f64)
            .unwrap_or(0.0);
        if psms < MASS007_MIN_PSMS {
            return Err(format!(
                "{psms} confident PSMs; the fragment estimate needs {MASS007_MIN_PSMS}"
            ));
        }
        let tolerance = config(summary)
            .and_then(|config| config.get("fragment_tol"))
            .ok_or_else(|| "the run's configuration was not recorded".to_string())?;
        let (lo, hi) =
            ppm_half_widths(tolerance).ok_or_else(|| "fragment_tol is not in ppm".to_string())?;
        if lo <= 0.0 || hi <= 0.0 {
            return Err("fragment_tol does not straddle 0 ppm (an offset window)".into());
        }
        let required = estimate
            .get("required_ppm")
            .and_then(Value::as_f64)
            .ok_or_else(|| "no required_ppm in the fragment estimate".to_string())?;
        let recommended = estimate
            .get("recommended_ppm")
            .and_then(Value::as_f64)
            .unwrap_or(required);
        let half = lo.min(hi);
        if required < MASS007_RATIO * half {
            return Ok(());
        }
        let widened = recommended.max(required).max(half).ceil();
        self.push(Finding {
            code: "SP-MASS-007".into(),
            title: "The fragment window clips real mass errors".into(),
            severity: Severity::Info,
            message: format!(
                "confident PSMs need {required:.1} ppm fragment errors, and fragment_tol allows {half:.1} ppm on its narrower side; fragment matches beyond it are lost, and with them PSMs"
            ),
            scope: run_scope(),
            measured: measured("fragment_required_ppm", required, "ppm"),
            threshold: threshold(
                ">=",
                MASS007_RATIO * half,
                "2 x the configured fragment_tol half-width; clean runs reach 1.69 x (timsTOF at +-20 ppm), a timsTOF run searched at +-8 ppm 2.31 x; not validated",
            ),
            confidence: None,
            evidence: vec![
                pointer_evidence("/recommended_tolerances/fragment"),
                pointer_evidence("/provenance/metadata/config/fragment_tol"),
            ],
            suggested_change: vec![json!({
                "op": "replace", "path": "/fragment_tol", "value": {"ppm": [-widened, widened]}
            })],
            requires_rerun: true,
            docs: docs("SP-MASS-007"),
        });
        Ok(())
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
            .map(|file| file.get("missed_cleavage_pct").and_then(Value::as_f64))
            .collect::<Vec<_>>();
        let z = robust_z_known(&pct);
        for (file_id, entry) in files.iter().enumerate() {
            let peptides = entry.get("peptides").and_then(Value::as_f64).unwrap_or(0.0);
            if peptides < 100.0 {
                continue;
            }
            let Some(share) = pct[file_id] else {
                continue;
            };
            let file = entry
                .get("file")
                .and_then(Value::as_str)
                .unwrap_or_default();
            let (measure, cut, message) = if share > DIG001_ABSOLUTE_PCT {
                (
                    measured("missed_cleavage_pct", share, "percent"),
                    threshold(
                        ">",
                        DIG001_ABSOLUTE_PCT,
                        "clean runs reach 44.5% (ETD on a Lumos); no planted problem (docs/findings.md#validation)",
                    ),
                    format!(
                        "{file}: {:.1}% of confident peptides have a missed cleavage",
                        share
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
                        share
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
        // Skipped only when the database had no decoys at all (the run's
        // `database_without_decoys` warning, SP-ID-000); decoys may come from
        // the FASTA itself with `generate_decoys: false`.
        let without_decoys = summary
            .get("warnings")
            .and_then(Value::as_array)
            .is_some_and(|warnings| {
                warnings.iter().any(|warning| {
                    warning.get("code").and_then(Value::as_str) == Some("database_without_decoys")
                })
            });
        if without_decoys {
            return Err("the database has no decoys (see SP-ID-000)".into());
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

    /// SP-MASS-005: the fragment tolerance does not fit the analyzer that
    /// recorded a file's MS2 spectra: an ion trap searched with a ppm window
    /// under [`MASS005_ION_TRAP_PPM`], or an Orbitrap, Astral or TOF with a
    /// Da window of [`MASS005_ACCURATE_DA`] or more.
    fn fragment_tolerance_fits_analyzer(&mut self) -> Outcome {
        let summary = &self.sources.summary;
        let files = summary
            .pointer("/qc/acquisition/files")
            .and_then(Value::as_array)
            .cloned()
            .ok_or_else(|| {
                "run-summary.json does not record MS2 spectra by analyzer".to_string()
            })?;
        let tolerance = config(summary)
            .and_then(|config| config.get("fragment_tol"))
            .ok_or_else(|| "the run's configuration was not recorded".to_string())?;
        let half_width = |unit: &str| {
            let window = tolerance.get(unit)?.as_array()?;
            Some(
                window
                    .first()?
                    .as_f64()?
                    .abs()
                    .max(window.get(1)?.as_f64()?.abs()),
            )
        };
        let (ppm, da) = (half_width("ppm"), half_width("da"));
        let counts = |entry: &Value| -> Vec<(String, u64)> {
            entry
                .get("ms2_by_analyzer")
                .and_then(Value::as_object)
                .map(|counts| {
                    counts
                        .iter()
                        .filter_map(|(analyzer, n)| Some((analyzer.clone(), n.as_u64()?)))
                        .filter(|(_, n)| *n > 0)
                        .collect()
                })
                .unwrap_or_default()
        };
        let accurate = |analyzer: &str| matches!(analyzer, "orbitrap" | "astral" | "tof");
        // A patch only when the run's MS2 is all ion trap or all accurate:
        // one fragment window cannot suit both. `other` and `unknown`
        // analyzers are neither, and are not judged.
        let kinds = files
            .iter()
            .flat_map(&counts)
            .filter_map(|(analyzer, _)| {
                (analyzer == "ion_trap" || accurate(&analyzer)).then(|| accurate(&analyzer))
            })
            .collect::<std::collections::BTreeSet<_>>();
        // The spectra the window does not fit, and their files, in file order.
        let (mut spectra, mut affected) = (0, Vec::new());
        for entry in &files {
            let file = entry
                .get("file")
                .and_then(Value::as_str)
                .unwrap_or_default();
            let misfit = counts(entry)
                .into_iter()
                .filter(|(analyzer, _)| match (ppm, da) {
                    (Some(ppm), _) => analyzer == "ion_trap" && ppm < MASS005_ION_TRAP_PPM,
                    (_, Some(da)) => accurate(analyzer) && da >= MASS005_ACCURATE_DA,
                    _ => false,
                })
                .map(|(_, n)| n)
                .sum::<u64>();
            if misfit > 0 {
                spectra += misfit;
                affected.push(file.to_string());
            }
        }
        if affected.is_empty() {
            return Ok(());
        }
        let (measure, cut, problem, window) = match (ppm, da) {
            (Some(ppm), _) => (
                measured("fragment_tol_half_width", ppm, "ppm"),
                threshold("<", MASS005_ION_TRAP_PPM, "convention: ion-trap fragment m/z errors are tenths of a Da, hundreds of ppm; not cut from data"),
                format!("{spectra} ion-trap MS2 spectra were searched with a +-{ppm} ppm fragment window; ion-trap fragment m/z errors are tenths of a Da, so most true fragment matches fall outside it"),
                json!({"da": [-0.5, 0.5]}),
            ),
            (_, da) => {
                let da = da.unwrap_or_default();
                (
                    measured("fragment_tol_half_width", da, "Da"),
                    threshold(">=", MASS005_ACCURATE_DA, "convention: Orbitrap, Astral and TOF fragments are accurate to about 20 ppm (0.02 Da at m/z 1000); not cut from data"),
                    format!("{spectra} Orbitrap, Astral or TOF MS2 spectra were searched with a +-{da} Da fragment window; these analyzers measure fragments to about 20 ppm, so the wide window lets random peaks match and weakens scores"),
                    json!({"ppm": [-20.0, 20.0]}),
                )
            }
        };
        let mixed = kinds.len() > 1;
        self.push(Finding {
            code: "SP-MASS-005".into(),
            title: "The fragment tolerance does not fit the mass analyzer".into(),
            severity: Severity::Info,
            message: format!(
                "{problem} (files: {}){}",
                affected.join(", "),
                if mixed {
                    "; the run mixes ion-trap and accurate-analyzer MS2, which one fragment window cannot suit, so search them separately"
                } else {
                    ""
                }
            ),
            scope: run_scope(),
            measured: measure,
            threshold: cut,
            confidence: None,
            evidence: vec![
                pointer_evidence("/qc/acquisition/files"),
                pointer_evidence("/provenance/metadata/config/fragment_tol"),
            ],
            suggested_change: if mixed {
                Vec::new()
            } else {
                vec![json!({"op": "replace", "path": "/fragment_tol", "value": window})]
            },
            requires_rerun: true,
            docs: docs("SP-MASS-005"),
        });
        Ok(())
    }

    /// SP-MASS-006: the precursor mass error drifts within a file. Its
    /// confident PSMs are split into [`MASS006_BINS`] equal-count
    /// retention-time bins; the span of the bin medians is reported when it
    /// reaches both [`MASS006_RANGE_PPM`] and [`MASS006_SE_MULTIPLE`]
    /// standard errors of a bin median (from the spread within bins), so
    /// noise alone does not fire it. A linear-recalibration patch is given
    /// only when the medians follow a linear trend (R^2 of at least
    /// [`MASS006_TREND_R2`]). With mass recalibration on, the corrected
    /// error (`calibrated_precursor_ppm`) is judged: a drift the search
    /// already removed is not reported. Needs [`MASS006_MIN_PSMS`] PSMs.
    fn mass_drift(&mut self) -> Outcome {
        let psms = self
            .sources
            .psms
            .as_ref()
            .ok_or_else(|| "the results table could not be read".to_string())?;
        let recalibration = config(&self.sources.summary)
            .and_then(|config| config.get("mass_recalibration"))
            .and_then(Value::as_str)
            .unwrap_or("off")
            .to_string();
        let corrected = recalibration != "off";
        let mut by_file: BTreeMap<&str, Vec<(f64, f64)>> = BTreeMap::new();
        for psm in psms {
            let error = if corrected && psm.calibrated_ppm.is_finite() {
                psm.calibrated_ppm
            } else {
                psm.precursor_ppm
            };
            if psm.rt.is_finite() && error.is_finite() {
                by_file
                    .entry(psm.file.as_str())
                    .or_default()
                    .push((psm.rt, error));
            }
        }
        let mut found = Vec::new();
        for (file, mut points) in by_file {
            if points.len() < MASS006_MIN_PSMS {
                continue;
            }
            points.sort_by(|a, b| a.0.total_cmp(&b.0));
            let size = points.len() / MASS006_BINS;
            let slices = (0..MASS006_BINS)
                .map(|bin| {
                    let end = if bin + 1 == MASS006_BINS {
                        points.len()
                    } else {
                        (bin + 1) * size
                    };
                    &points[bin * size..end]
                })
                .collect::<Vec<_>>();
            let bins = slices
                .iter()
                .map(|slice| {
                    let rt = median(&slice.iter().map(|p| p.0).collect::<Vec<_>>()).unwrap_or(0.0);
                    let ppm = median(&slice.iter().map(|p| p.1).collect::<Vec<_>>()).unwrap_or(0.0);
                    (rt, ppm)
                })
                .collect::<Vec<_>>();
            // The spread within bins, so a drift does not inflate the noise.
            let residuals = slices
                .iter()
                .zip(&bins)
                .flat_map(|(slice, bin)| slice.iter().map(move |p| p.1 - bin.1))
                .collect::<Vec<_>>();
            let standard_error = 1.2533 * robust_sd(&residuals) / (size.max(1) as f64).sqrt();
            let cut = MASS006_RANGE_PPM.max(MASS006_SE_MULTIPLE * standard_error);
            let (low, high) = bins
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), b| {
                    (lo.min(b.1), hi.max(b.1))
                });
            let range = high - low;
            if range < cut {
                continue;
            }
            // Least-squares line through the bin medians, and how much of
            // their variation it explains.
            let n = bins.len() as f64;
            let mean_rt = bins.iter().map(|b| b.0).sum::<f64>() / n;
            let mean_ppm = bins.iter().map(|b| b.1).sum::<f64>() / n;
            let spread = bins.iter().map(|b| (b.0 - mean_rt).powi(2)).sum::<f64>();
            let slope = if spread > 0.0 {
                bins.iter()
                    .map(|b| (b.0 - mean_rt) * (b.1 - mean_ppm))
                    .sum::<f64>()
                    / spread
            } else {
                0.0
            };
            let total = bins.iter().map(|b| (b.1 - mean_ppm).powi(2)).sum::<f64>();
            let unexplained = bins
                .iter()
                .map(|b| (b.1 - (mean_ppm + slope * (b.0 - mean_rt))).powi(2))
                .sum::<f64>();
            let r2 = if total > 0.0 {
                1.0 - unexplained / total
            } else {
                0.0
            };
            found.push((
                file.to_string(),
                points.len(),
                range,
                low,
                high,
                slope,
                r2 >= MASS006_TREND_R2,
                cut,
            ));
        }
        let patchable = matches!(recalibration.as_str(), "off" | "static");
        for (file, n, range, low, high, slope, trend, cut) in found {
            let file_id = self
                .sources
                .qc
                .as_ref()
                .and_then(|qc| self.file_id(&file, qc));
            let patch = trend && patchable;
            let shape = if trend {
                format!("a linear trend of {slope:+.3} ppm/min")
            } else {
                "not a linear trend (steps or a curve), which linear recalibration does not fit"
                    .to_string()
            };
            self.push(Finding {
                code: "SP-MASS-006".into(),
                title: "The precursor mass error drifts within a file".into(),
                severity: Severity::Info,
                message: format!(
                    "{file}: the median {}precursor mass error of its {n} confident PSMs moves from {low:.1} to {high:.1} ppm across {MASS006_BINS} retention-time bins ({range:.1} ppm, beyond the {cut:.1} ppm noise allows), {shape}; one offset does not correct a drift, so PSMs near the window edges at one end of the gradient are lost or weakened{}",
                    if corrected { "corrected " } else { "" },
                    if patch { "; mass_recalibration \"linear\" corrects it over retention time" } else { "" }
                ),
                scope: file_scope(&file, file_id),
                measured: measured("precursor_ppm_drift_range", range, "ppm"),
                threshold: threshold(
                    ">=",
                    cut,
                    "the larger of 3 ppm and 6 standard errors of a bin median (1.2533 x the within-bin robust SD / sqrt(PSMs per bin)); conventions, not cut from data",
                ),
                confidence: None,
                evidence: vec![Evidence {
                    path: self.results_table(),
                    pointer: None,
                    row: Some(BTreeMap::from([("filename".to_string(), file.clone())])),
                    columns: vec![
                        "rt".into(),
                        if corrected { "calibrated_precursor_ppm" } else { "precursor_ppm" }.into(),
                    ],
                }],
                suggested_change: if patch {
                    vec![json!({"op": "replace", "path": "/mass_recalibration", "value": "linear"})]
                } else {
                    Vec::new()
                },
                requires_rerun: patch,
                docs: docs("SP-MASS-006"),
            });
        }
        Ok(())
    }

    /// SP-MOD-009: a variable modification's PSMs show a shifted or second
    /// precursor mass population against the PSMs without variable
    /// modifications (static ones belong to the reference): the median
    /// shifted beyond the reference spread, or two populations (a
    /// two-component Gaussian mixture beating one by BIC, well separated)
    /// that the reference does not share. A second population's signed
    /// offset is put in Da from its own PSMs' masses and matched against
    /// known near-isobaric confusions, as "consistent with". Each file's
    /// errors are centred on its own reference PSMs first; a file with fewer
    /// than [`MOD009_MIN_FILE_REFERENCE`] is left out. Needs
    /// [`MOD009_MIN_PSMS`] PSMs for the modification and the reference.
    fn modification_mass_populations(&mut self) -> Outcome {
        let psms = self
            .sources
            .psms
            .as_ref()
            .ok_or_else(|| "the results table could not be read".to_string())?;
        // Static modifications are written into every peptide they apply to:
        // they belong to the reference, not to a group of their own. Their
        // entries may be by site (`"C": 57.02`) or named (`"Carbamidomethyl":
        // {"mass", "sites"}`), and peptides may carry a mass or the name.
        let database = config(&self.sources.summary)
            .and_then(|config| config.get("database"))
            .cloned()
            .unwrap_or(Value::Null);
        let statics = modification_entries(database.get("static_mods").unwrap_or(&Value::Null))
            .into_iter()
            .map(|(site, mass)| {
                let site = match site.chars().next() {
                    Some('^' | '[') => "N-term".to_string(),
                    Some('$' | ']') => "C-term".to_string(),
                    _ => site,
                };
                (site, mass)
            })
            .collect::<Vec<_>>();
        let variable = |peptide: &str| {
            peptide_modifications(peptide)
                .into_iter()
                .filter(|(site, label)| {
                    let mass = label_mass(label, &database);
                    !statics.iter().any(|(static_site, static_mass)| {
                        static_site == site && mass.is_some_and(|m| (m - static_mass).abs() < 0.005)
                    })
                })
                .collect::<Vec<_>>()
        };
        let usable = psms
            .iter()
            .filter(|psm| psm.precursor_ppm.is_finite())
            .map(|psm| (psm, variable(&psm.peptide)))
            .collect::<Vec<_>>();
        // Each file's median over PSMs without variable modifications, so
        // files with different offsets pool without looking like two
        // populations; a file with too few of them cannot be centred.
        let mut unmodified: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
        for (psm, mods) in &usable {
            if mods.is_empty() {
                unmodified
                    .entry(psm.file.as_str())
                    .or_default()
                    .push(psm.precursor_ppm);
            }
        }
        let centre = unmodified
            .iter()
            .filter(|(_, errors)| errors.len() >= MOD009_MIN_FILE_REFERENCE)
            .filter_map(|(file, errors)| Some((*file, median(errors)?)))
            .collect::<BTreeMap<_, _>>();
        let mut reference = Vec::new();
        let mut groups: BTreeMap<String, Vec<(f64, f64)>> = BTreeMap::new();
        for (psm, mods) in &usable {
            let Some(centre) = centre.get(psm.file.as_str()) else {
                continue;
            };
            let error = psm.precursor_ppm - centre;
            if mods.is_empty() {
                reference.push(error);
            }
            let mut seen = std::collections::BTreeSet::new();
            for (site, label) in mods {
                let key = format!("{site}[{label}]");
                if seen.insert(key.clone()) {
                    groups.entry(key).or_default().push((error, psm.expmass));
                }
            }
        }
        if reference.len() < MOD009_MIN_PSMS {
            return Err(format!(
                "{} confident PSMs without variable modifications in files with at least {MOD009_MIN_FILE_REFERENCE}, fewer than the {MOD009_MIN_PSMS} needed as the reference",
                reference.len()
            ));
        }
        let judged = groups
            .values()
            .filter(|group| group.len() >= MOD009_MIN_PSMS)
            .count();
        if judged == 0 {
            return Err(format!(
                "no variable modification has {MOD009_MIN_PSMS} confident PSMs"
            ));
        }
        let reference_centre = median(&reference).unwrap_or(0.0);
        let reference_spread = robust_sd(&reference).max(MOD009_SPREAD_FLOOR_PPM);
        // Two populations the reference has too (a lock mass lost for part
        // of the run, a step in the calibration) are not the modification's.
        let reference_split = two_populations(&thinned(&reference, MOD009_MAX_FIT));
        let in_reference = |mean: f64| {
            reference_split.is_some_and(|split| {
                (mean - split.mean1).abs() <= 2.0 * split.sd1
                    || (mean - split.mean2).abs() <= 2.0 * split.sd2
            })
        };
        for (key, group) in groups {
            if group.len() < MOD009_MIN_PSMS {
                continue;
            }
            let errors = group.iter().map(|g| g.0).collect::<Vec<_>>();
            let shift = median(&errors).unwrap_or(0.0) - reference_centre;
            let mut parts = Vec::new();
            if shift.abs() > reference_spread {
                parts.push(format!(
                    "its median precursor error is shifted by {shift:+.1} ppm against the {} PSMs without variable modifications (their spread {reference_spread:.1} ppm)",
                    reference.len()
                ));
            }
            let mut measure = measured("median_shift", shift, "ppm");
            let split = two_populations(&thinned(&errors, MOD009_MAX_FIT));
            if let Some(split) =
                split.filter(|split| !(in_reference(split.mean1) && in_reference(split.mean2)))
            {
                // The population farther from the reference is the second.
                let first_far =
                    (split.mean1 - reference_centre).abs() > (split.mean2 - reference_centre).abs();
                let (near, far) = if first_far {
                    (
                        (1.0 - split.weight, split.mean2),
                        (split.weight, split.mean1, split.sd1),
                    )
                } else {
                    (
                        (split.weight, split.mean1),
                        (1.0 - split.weight, split.mean2, split.sd2),
                    )
                };
                let offset_ppm = far.1 - reference_centre;
                // In Da from the second population's own PSMs and masses.
                let members = group
                    .iter()
                    .filter(|(error, mass)| mass.is_finite() && split.in_first(*error) == first_far)
                    .collect::<Vec<_>>();
                let offset_da = median(
                    &members
                        .iter()
                        .map(|(error, mass)| (error - reference_centre) * mass * 1e-6)
                        .collect::<Vec<_>>(),
                )
                .unwrap_or(f64::NAN);
                let mass =
                    median(&members.iter().map(|m| m.1).collect::<Vec<_>>()).unwrap_or(f64::NAN);
                let tolerance = (2.0 * far.2 * mass * 1e-6).max(MOD009_MIN_DA_TOLERANCE);
                let explanations = NEAR_ISOBARIC
                    .iter()
                    .filter(|(_, delta)| (offset_da - delta).abs() <= tolerance)
                    .map(|(what, delta)| format!("{what} ({delta:+.4} Da)"))
                    .collect::<Vec<_>>();
                parts.push(format!(
                    "its errors form two populations: {:.0}% at {:+.1} ppm and {:.0}% at {offset_ppm:+.1} ppm ({offset_da:+.4} Da at that population's median precursor mass of {mass:.0} Da){}",
                    near.0 * 100.0,
                    near.1 - reference_centre,
                    far.0 * 100.0,
                    if explanations.is_empty() {
                        ", matching no known near-isobaric confusion".to_string()
                    } else {
                        format!(", consistent with {}", explanations.join(" or "))
                    }
                ));
                measure = measured("second_population_share", far.0 * 100.0, "%");
            }
            if parts.is_empty() {
                continue;
            }
            self.push(Finding {
                code: "SP-MOD-009".into(),
                title: "A modification's PSMs show a shifted or second mass population".into(),
                severity: Severity::Info,
                message: format!("{key} ({} confident PSMs): {}", group.len(), parts.join("; ")),
                scope: run_scope(),
                measured: measure,
                threshold: threshold(
                    ">",
                    reference_spread,
                    "median shift beyond the robust spread of PSMs without variable modifications, or a two-component mixture better by BIC 10 with a share of at least 10% and Ashman's D above 2, not shared by those PSMs; conventions, not cut from data",
                ),
                confidence: None,
                evidence: vec![Evidence {
                    path: self.results_table(),
                    pointer: None,
                    row: None,
                    columns: vec!["peptide".into(), "precursor_ppm".into(), "expmass".into()],
                }],
                suggested_change: Vec::new(),
                requires_rerun: false,
                docs: docs("SP-MOD-009"),
            });
        }
        Ok(())
    }

    /// SP-MOD-007: Gly-Gly on K concentrated on the peptide's first
    /// residue. Two carbamidomethyl groups on a peptide's N-terminal amine
    /// (+114.0429, C4H6N2O2) are isobaric with Gly-Gly, so over-alkylation
    /// is read as Gly-Gly on an N-terminal K; genuine Gly-Gly blocks the
    /// cleavage at its K and sits inside the peptide. Judged by the site
    /// pattern only, when Gly-Gly on K is searched; needs
    /// [`MOD007_MIN_SITES`] distinct Gly-Gly peptides.
    fn over_alkylation(&mut self) -> Outcome {
        let database = config(&self.sources.summary)
            .and_then(|config| config.get("database"))
            .ok_or_else(|| "the run's configuration was not recorded".to_string())?
            .clone();
        let searched = ["static_mods", "variable_mods"].iter().any(|section| {
            modification_entries(database.get(*section).unwrap_or(&Value::Null))
                .iter()
                .any(|(site, mass)| site == "K" && (mass - GLY_GLY).abs() < 0.01)
        });
        if !searched {
            return Ok(());
        }
        let psms = self
            .sources
            .psms
            .as_ref()
            .ok_or_else(|| "the results table could not be read".to_string())?;
        let is_gg = |label: &str| {
            label_mass(label, &database).is_some_and(|mass| (mass - GLY_GLY).abs() < 0.01)
        };
        // Gly-Gly sites, each counted once however many PSMs and
        // peptidoforms show it. A site is its K's position in the first
        // protein (`protein_sites`); a results table without it keys the K
        // in context instead: the protein and the K with up to six residues
        // after it. A site is on the first residue when every peptide that
        // shows it has it there.
        let mut sites: BTreeMap<(&str, String), bool> = BTreeMap::new();
        for psm in psms {
            let stripped = psm.stripped.as_bytes();
            for (index, residue, label) in residue_modifications(&psm.peptide) {
                if residue != 'K' || !is_gg(&label) || index >= stripped.len() {
                    continue;
                }
                let key = match &psm.first_site {
                    Some((protein, start)) => {
                        (protein.as_str(), format!("@{}", start + index as i64))
                    }
                    None => {
                        let end = (index + MOD007_SITE_CONTEXT).min(stripped.len());
                        (
                            psm.proteins.split(';').next().unwrap_or_default(),
                            String::from_utf8_lossy(&stripped[index..end]).into_owned(),
                        )
                    }
                };
                let on_first = sites.entry(key).or_insert(true);
                *on_first &= index == 0;
            }
        }
        let total = sites.len();
        let first = sites.values().filter(|&&on_first| on_first).count();
        if total < MOD007_MIN_SITES {
            return Ok(());
        }
        let share = 100.0 * first as f64 / total as f64;
        if share < MOD007_FIRST_PCT {
            return Ok(());
        }
        self.push(Finding {
            code: "SP-MOD-007".into(),
            title: "Gly-Gly sites look like over-alkylation".into(),
            severity: Severity::Info,
            message: format!(
                "{first} of {total} distinct Gly-Gly (+114.0429) lysine peptides ({share:.0}%) have it on the peptide's first residue; genuine Gly-Gly blocks cleavage at its K, so it mostly sits inside the peptide (a first-residue K needs a cleavage just before it), and this share is consistent with over-alkylation: two carbamidomethyl groups on the N-terminal amine have the same mass (C4H6N2O2) and cannot be told apart by mass"
            ),
            scope: run_scope(),
            measured: measured("gly_gly_peptides_on_first_residue", share, "%"),
            threshold: threshold(
                ">=",
                MOD007_FIRST_PCT,
                "convention: Gly-Gly lysines are mostly internal (they are missed cleavages); not cut from data",
            ),
            confidence: None,
            evidence: vec![Evidence {
                path: self.results_table(),
                pointer: None,
                row: None,
                columns: vec!["peptide".into()],
            }],
            suggested_change: Vec::new(),
            requires_rerun: false,
            docs: docs("SP-MOD-007"),
        });
        Ok(())
    }

    /// SP-DB-005: in a multi-species database, a minor species whose
    /// identified proteins rest mostly on a single peptide. Proteins are
    /// those of confident, non-contaminant PSMs at protein q-value <= 0.01,
    /// grouped by the species of the UniProt entry name (`P12345_ECOLI`).
    /// A species is judged with [`DB005_MIN_PROTEINS`] proteins or more,
    /// and reported when it holds at most [`DB005_MINOR_PCT`] of the
    /// proteins, at least [`DB005_ONE_PEPTIDE_PCT`] of them rest on one
    /// peptide, and that share is 1.25 times the largest species'.
    fn minor_species(&mut self) -> Outcome {
        let psms = self
            .sources
            .psms
            .as_ref()
            .ok_or_else(|| "the results table could not be read".to_string())?;
        // species -> protein -> (peptides, protein q-value)
        let mut species: BTreeMap<
            String,
            BTreeMap<String, (std::collections::BTreeSet<&str>, f64)>,
        > = BTreeMap::new();
        for psm in psms
            .iter()
            .filter(|psm| !psm.contaminant && psm.protein_q <= 0.01)
        {
            // Contaminant entries merged into the main FASTA (no
            // contaminant_fasta, so not flagged) are not a species.
            for protein in psm
                .proteins
                .split(';')
                .filter(|protein| !is_contaminant_entry(protein))
            {
                let Some(name) = protein
                    .rsplit('|')
                    .next()
                    .and_then(|entry| entry.rsplit_once('_'))
                else {
                    continue;
                };
                let entry = species
                    .entry(name.1.to_string())
                    .or_default()
                    .entry(protein.to_string())
                    .or_insert_with(|| (Default::default(), psm.protein_q));
                entry.0.insert(psm.stripped.as_str());
                entry.1 = entry.1.min(psm.protein_q);
            }
        }
        if species.len() < 2 {
            return Ok(());
        }
        let total = species.values().map(BTreeMap::len).sum::<usize>() as f64;
        let one_peptide = |proteins: &BTreeMap<String, (std::collections::BTreeSet<&str>, f64)>| {
            100.0
                * proteins
                    .values()
                    .filter(|(peptides, _)| peptides.len() == 1)
                    .count() as f64
                / proteins.len() as f64
        };
        let largest = species
            .values()
            .max_by_key(|proteins| proteins.len())
            .map(&one_peptide)
            .unwrap_or(0.0);
        let mut found = Vec::new();
        for (name, proteins) in &species {
            let share_of_run = 100.0 * proteins.len() as f64 / total;
            let share = one_peptide(proteins);
            if proteins.len() < DB005_MIN_PROTEINS
                || share_of_run > DB005_MINOR_PCT
                || share < DB005_ONE_PEPTIDE_PCT
                || share < 1.25 * largest
            {
                continue;
            }
            let q = median(&proteins.values().map(|(_, q)| *q).collect::<Vec<_>>()).unwrap_or(0.0);
            found.push((name.clone(), proteins.len(), share_of_run, share, q));
        }
        for (name, proteins, share_of_run, share, q) in found {
            self.push(Finding {
                code: "SP-DB-005".into(),
                title: "A minor species rests on weak evidence".into(),
                severity: Severity::Info,
                message: format!(
                    "{name}: {proteins} proteins ({share_of_run:.1}% of the run's), {share:.0}% of them on a single peptide against {largest:.0}% for the largest species, median protein q-value {q:.4}; such a species may be in the sample at a low level, or its proteins may be false matches that a shared or homologous sequence lets through"
                ),
                scope: run_scope(),
                measured: measured("one_peptide_proteins", share, "%"),
                threshold: threshold(
                    ">=",
                    DB005_ONE_PEPTIDE_PCT,
                    "convention: at most 10% of the run's proteins, at least 10 of them, and 1.25 times the largest species' single-peptide share; not cut from data",
                ),
                confidence: None,
                evidence: vec![Evidence {
                    path: self.results_table(),
                    pointer: None,
                    row: None,
                    columns: vec!["proteins".into(), "stripped_peptide".into(), "protein_q".into()],
                }],
                suggested_change: Vec::new(),
                requires_rerun: false,
                docs: docs("SP-DB-005"),
            });
        }
        Ok(())
    }

    /// SP-QNT-004: one LFQ feature (the same file, apex retention time and
    /// intensity) credited to two or more peptides: their precursors fall in
    /// one extraction window, so each is given the other's signal. Reported
    /// from [`QNT004_MIN_SHARED`] shared features.
    fn shared_lfq_features(&mut self) -> Outcome {
        let Some(lfq) = self.sources.lfq_features.clone() else {
            return Ok(());
        };
        if lfq.shared.len() < QNT004_MIN_SHARED {
            return Ok(());
        }
        let examples = lfq
            .shared
            .iter()
            .take(3)
            .map(|(file, peptides)| format!("{} in {file}", peptides.join(" and ")))
            .collect::<Vec<_>>();
        let share = 100.0 * lfq.shared.len() as f64 / lfq.features.max(1) as f64;
        self.push(Finding {
            code: "SP-QNT-004".into(),
            title: "One LFQ feature is credited to more than one peptide".into(),
            severity: Severity::Info,
            message: format!(
                "{} of {} quantified features ({share:.2}%) carry the same intensity and apex for two or more peptides, e.g. {}; their precursors fall in one extraction window, so each is quantified from the same signal and their ratios are not independent",
                lfq.shared.len(),
                lfq.features,
                examples.join("; ")
            ),
            scope: run_scope(),
            measured: measured("shared_features", lfq.shared.len() as f64, "features"),
            threshold: threshold(">=", QNT004_MIN_SHARED as f64, "convention: a handful of coincidences is noise; not cut from data"),
            confidence: None,
            evidence: vec![Evidence {
                path: "lfq.parquet".into(),
                pointer: None,
                row: None,
                columns: vec!["peptide".into(), "filename".into(), "apex_rt".into(), "intensity".into()],
            }],
            suggested_change: Vec::new(),
            requires_rerun: false,
            docs: docs("SP-QNT-004"),
        });
        Ok(())
    }

    /// The files' isolation purity from `qc.acquisition`, as (file, MS2
    /// judged, below 75%, below 50%); an error when none was recorded.
    fn isolation(&self) -> Result<Vec<(String, u64, f64, f64)>, String> {
        let files = self
            .sources
            .summary
            .pointer("/qc/acquisition/files")
            .and_then(Value::as_array)
            .ok_or_else(|| "run-summary.json does not record the acquisition".to_string())?;
        let judged = files
            .iter()
            .filter_map(|entry| {
                let isolation = entry.get("isolation")?;
                Some((
                    entry.get("file")?.as_str()?.to_string(),
                    isolation.get("ms2_judged")?.as_u64()?,
                    isolation.get("ms2_below_75_pct")?.as_f64()?,
                    isolation.get("ms2_below_50_pct")?.as_f64()?,
                ))
            })
            .collect::<Vec<_>>();
        if judged.is_empty() {
            return Err("no file's isolation purity was measured (no decoded MS1 from an accurate analyzer without ion mobility)".into());
        }
        Ok(judged)
    }

    /// SP-ID-007: co-isolated precursors left unsearched. With `chimera`
    /// off, a file where [`ID007_SHARE_PCT`] or more of its judged MS2
    /// spectra have an isolation purity below 75% (another ion carries a
    /// quarter of the window) is reported, with a patch to search a second
    /// peptide. Needs [`ISOLATION_MIN_MS2`] judged spectra.
    fn chimeras_not_searched(&mut self) -> Outcome {
        let config = config(&self.sources.summary);
        let wide = config
            .and_then(|config| config.get("wide_window"))
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let pseudo = config
            .and_then(|config| config.pointer("/dia/mode"))
            .and_then(Value::as_str)
            .is_some_and(|mode| mode != "off");
        if wide || pseudo {
            return Err("a DIA search: its windows hold many precursors by design".into());
        }
        let chimera = config
            .and_then(|config| config.get("chimera"))
            .and_then(Value::as_bool)
            .unwrap_or(false);
        let files = self.isolation()?;
        if chimera {
            return Ok(());
        }
        for (file, judged, below_75, _) in files {
            if judged < ISOLATION_MIN_MS2 || below_75 < ID007_SHARE_PCT {
                continue;
            }
            let file_id = self
                .sources
                .qc
                .as_ref()
                .and_then(|qc| self.file_id(&file, qc));
            self.push(Finding {
                code: "SP-ID-007".into(),
                title: "Co-isolated precursors were not searched".into(),
                severity: Severity::Info,
                message: format!(
                    "{file}: in {below_75:.0}% of its {judged} judged MS2 spectra another ion carries at least a quarter of the isolation window's MS1 intensity, so many spectra hold fragments of two peptides; with chimera off only one is searched per spectrum"
                ),
                scope: file_scope(&file, file_id),
                measured: measured("ms2_below_75_pct_purity", below_75, "%"),
                threshold: threshold(">=", ID007_SHARE_PCT, "convention: a third of the spectra co-isolated; not cut from data"),
                confidence: None,
                evidence: vec![pointer_evidence("/qc/acquisition/files")],
                suggested_change: vec![json!({"op": "replace", "path": "/chimera", "value": true})],
                requires_rerun: true,
                docs: docs("SP-ID-007"),
            });
        }
        Ok(())
    }

    /// SP-QNT-007: TMT reporter ions read at MS2 from impure isolation
    /// windows: the co-isolated ions' reporters add to the precursor's, which
    /// compresses ratios toward 1:1. A file is reported when
    /// [`QNT007_SHARE_PCT`] or more of its judged MS2 spectra have a purity
    /// below 50%. Only for TMT read at MS2 (`tmt_settings.level` 2); needs
    /// [`ISOLATION_MIN_MS2`] judged spectra.
    fn tmt_ratio_compression(&mut self) -> Outcome {
        let quant = config(&self.sources.summary).and_then(|config| config.get("quant"));
        let Some(tmt) = quant
            .and_then(|quant| quant.get("tmt"))
            .filter(|tmt| !tmt.is_null())
        else {
            return Ok(());
        };
        let level = quant
            .and_then(|quant| quant.pointer("/tmt_settings/level"))
            .and_then(Value::as_u64)
            .unwrap_or(3);
        if level != 2 {
            return Ok(());
        }
        let label = tmt
            .as_str()
            .map(str::to_owned)
            .unwrap_or_else(|| tmt.to_string());
        for (file, judged, _, below_50) in self.isolation()? {
            if judged < ISOLATION_MIN_MS2 || below_50 < QNT007_SHARE_PCT {
                continue;
            }
            let file_id = self
                .sources
                .qc
                .as_ref()
                .and_then(|qc| self.file_id(&file, qc));
            self.push(Finding {
                code: "SP-QNT-007".into(),
                title: "TMT ratios are at risk of compression".into(),
                severity: Severity::Info,
                message: format!(
                    "{file}: {label} reporter ions are read at MS2, and in {below_50:.0}% of its {judged} judged MS2 spectra other ions carry more than half of the isolation window's MS1 intensity; their reporters add to the precursor's and compress its ratios toward 1:1"
                ),
                scope: file_scope(&file, file_id),
                measured: measured("ms2_below_50_pct_purity", below_50, "%"),
                threshold: threshold(">=", QNT007_SHARE_PCT, "convention: a fifth of the spectra mostly other ions; not cut from data"),
                confidence: None,
                evidence: vec![
                    pointer_evidence("/qc/acquisition/files"),
                    pointer_evidence("/provenance/metadata/config/quant"),
                ],
                suggested_change: Vec::new(),
                requires_rerun: false,
                docs: docs("SP-QNT-007"),
            });
        }
        Ok(())
    }

    /// The results table's name, as the run wrote it.
    fn results_table(&self) -> String {
        self.sources
            .results_rows
            .as_ref()
            .map(|(name, _)| name.clone())
            .unwrap_or_else(|| "results.sage.parquet".into())
    }

    /// SP-ID-008: the results table holds more rows than identifications:
    /// every reported PSM, all ranks, targets and decoys, at any q-value.
    /// A fact: `info`.
    fn rows_are_not_identifications(&mut self) -> Outcome {
        let (table, rows) = self
            .sources
            .results_rows
            .clone()
            .ok_or_else(|| "the results table could not be read".to_string())?;
        let summary = &self.sources.summary;
        let count = |key: &str| summary.get(key).and_then(Value::as_u64);
        let psms = count("psms_at_one_percent_fdr")
            .ok_or_else(|| "run-summary.json has no psms_at_one_percent_fdr".to_string())?;
        if rows as u64 <= psms {
            return Ok(());
        }
        let level = |key: &str, what: &str| {
            count(key)
                .map(|n| format!(", {n} {what}"))
                .unwrap_or_default()
        };
        self.push(Finding {
            code: "SP-ID-008".into(),
            title: "Rows of the results table are not identifications".into(),
            severity: Severity::Info,
            message: format!(
                "{table} holds {rows} rows (every reported PSM: all ranks, targets and decoys, any q-value); {psms} PSMs{}{} pass 1% FDR. Count identifications with rank = 1, is_decoy = false and spectrum_q <= 0.01 (peptide_q, protein_q for peptides and proteins)",
                level("peptides_at_one_percent_fdr", "peptides"),
                level("proteins_at_one_percent_fdr", "proteins"),
            ),
            scope: run_scope(),
            measured: measured("results_rows", rows as f64, "rows"),
            threshold: threshold(">", psms as f64, "fact: rows beyond the PSMs at 1% FDR"),
            confidence: None,
            evidence: vec![
                Evidence {
                    path: table,
                    pointer: None,
                    row: None,
                    columns: ["rank", "is_decoy", "spectrum_q", "peptide_q", "protein_q"]
                        .map(String::from)
                        .to_vec(),
                },
                pointer_evidence("/psms_at_one_percent_fdr"),
            ],
            suggested_change: Vec::new(),
            requires_rerun: false,
            docs: docs("SP-ID-008"),
        });
        Ok(())
    }

    /// SP-ID-009: what the search space leaves out, so its absence from the
    /// results is untested: common modifications not searched, the enzyme's
    /// specificity and missed cleavages, the proteins searched. A fact on
    /// every search: `info`.
    fn search_space(&mut self) -> Outcome {
        let database = config(&self.sources.summary)
            .and_then(|config| config.get("database"))
            .ok_or_else(|| "the run's configuration was not recorded".to_string())?;
        let mut parts = Vec::new();
        // Per modification, the sites it was not searched on: Phospho
        // searched on S only still leaves T and Y untested.
        let missing = COMMON_MODIFICATIONS
            .iter()
            .filter_map(|(name, mass, sites)| {
                let unsearched = sites
                    .iter()
                    .filter(|wanted| {
                        !["static_mods", "variable_mods"].iter().any(|section| {
                            modification_entries(database.get(*section).unwrap_or(&Value::Null))
                                .iter()
                                .any(|(site, searched)| {
                                    (searched - mass).abs() < 0.01 && site_matches(site, wanted)
                                })
                        })
                    })
                    .map(|site| if *site == "[" { "protein N-term" } else { site })
                    .collect::<Vec<_>>();
                (!unsearched.is_empty()).then(|| format!("{name} ({})", unsearched.join(", ")))
            })
            .collect::<Vec<_>>();
        if !missing.is_empty() {
            parts.push(format!(
                "modifications not searched: {}",
                missing.join(", ")
            ));
        }
        if let Some(enzyme) = database.get("enzyme") {
            let text = |key: &str| enzyme.get(key).and_then(Value::as_str).unwrap_or("");
            let number = |key: &str| enzyme.get(key).and_then(Value::as_u64);
            let mut described = match text("cleave_at") {
                "$" => "no digestion (FASTA entries searched as they are)".to_string(),
                "" => "non-specific (cleavage after any residue)".to_string(),
                sites => {
                    let side = match enzyme.get("c_terminal").and_then(Value::as_bool) {
                        Some(false) => "before",
                        _ => "after",
                    };
                    let mut rule = format!("cleavage {side} {sites}");
                    if !text("restrict").is_empty() {
                        rule += &format!(", not next to {}", text("restrict"));
                    }
                    let specific =
                        if enzyme.get("semi_enzymatic").and_then(Value::as_bool) == Some(true) {
                            "semi-specific"
                        } else {
                            "fully specific"
                        };
                    format!("{rule}, {specific}")
                }
            };
            let unlimited = |key: &str| text(key) == "unlimited";
            if let Some(missed) = number("missed_cleavages") {
                described += &format!(", up to {missed} missed cleavages");
            } else if unlimited("missed_cleavages") {
                described += ", unlimited missed cleavages";
            }
            match (number("min_len"), number("max_len")) {
                (Some(min), Some(max)) => described += &format!(", {min}-{max} residues"),
                (Some(min), None) if unlimited("max_len") => {
                    described += &format!(", {min} residues or more")
                }
                _ => {}
            }
            parts.push(format!("digestion: {described}"));
        }
        let fasta = self.sources.summary.pointer("/provenance/metadata/fasta");
        if let Some(proteins) = fasta
            .and_then(|fasta| fasta.get("target_proteins"))
            .and_then(Value::as_u64)
        {
            let organisms = fasta
                .and_then(|fasta| fasta.pointer("/uniprot/organisms"))
                .and_then(Value::as_array)
                .map(|organisms| {
                    organisms
                        .iter()
                        .filter_map(|organism| organism.get("name").and_then(Value::as_str))
                        .collect::<Vec<_>>()
                        .join(", ")
                })
                .filter(|names| !names.is_empty());
            parts.push(match organisms {
                Some(names) => {
                    format!("proteins: the {proteins} target proteins of the FASTA ({names})")
                }
                None => format!("proteins: the {proteins} target proteins of the FASTA"),
            });
        }
        self.push(Finding {
            code: "SP-ID-009".into(),
            title: "What the search did not look for".into(),
            severity: Severity::Info,
            message: format!(
                "an absence outside the search space is untested, not shown: {}",
                parts.join("; ")
            ),
            scope: run_scope(),
            measured: None,
            threshold: None,
            confidence: None,
            evidence: vec![
                pointer_evidence("/provenance/metadata/config/database"),
                pointer_evidence("/provenance/metadata/fasta"),
            ],
            suggested_change: Vec::new(),
            requires_rerun: false,
            docs: docs("SP-ID-009"),
        });
        Ok(())
    }

    /// SP-IO-006: timsTOF spectra searched without their ion mobility: an
    /// mzML file of Bruker TDF data (`frame=` spectrum ids) whose PSMs carry
    /// no mobility, judged per file. A fact: `info`.
    fn mobility_not_used(&mut self) -> Outcome {
        let summary = &self.sources.summary;
        let mzml = summary
            .pointer("/inputs/mzml_files")
            .and_then(Value::as_u64)
            .ok_or_else(|| "run-summary.json does not record its inputs".to_string())?;
        // Judged per file from the results: a run-wide flag would let one
        // mobility-bearing file hide a stripped one.
        if mzml == 0 {
            return Ok(());
        }
        let files = self
            .sources
            .bruker_id_files
            .clone()
            .ok_or_else(|| "the results table could not be read".to_string())?;
        for file in files {
            let file_id = self
                .sources
                .qc
                .as_ref()
                .and_then(|qc| self.file_id(&file, qc));
            self.push(Finding {
                code: "SP-IO-006".into(),
                title: "timsTOF spectra were searched without ion mobility".into(),
                severity: Severity::Info,
                message: format!(
                    "{file}: its spectrum ids are Bruker TDF ids (frame=), but its PSMs carry no ion mobility, so mobility was not used to separate precursors, score or quantify; search the .d directly, or convert keeping the mobility arrays"
                ),
                scope: file_scope(&file, file_id),
                measured: None,
                threshold: None,
                confidence: None,
                evidence: vec![
                    Evidence {
                        path: "results.sage.parquet".into(),
                        pointer: None,
                        row: Some(BTreeMap::from([("filename".to_string(), file.clone())])),
                        columns: vec!["scannr".into(), "ion_mobility".into()],
                    },
                ],
                suggested_change: Vec::new(),
                requires_rerun: true,
                docs: docs("SP-IO-006"),
            });
        }
        Ok(())
    }

    /// SP-DB-004: contaminant proteins identical to target proteins. Their
    /// peptides are flagged `is_contaminant`, the sample's own included, so
    /// filtering contaminants removes real proteins. A fact: `info`.
    fn contaminants_overlap_targets(&mut self) -> Outcome {
        let overlap = self.sources.contaminant_overlap.clone().ok_or_else(|| {
            "no contaminant proteins were searched, or a FASTA could not be read".to_string()
        })?;
        if overlap.identical.is_empty() {
            return Ok(());
        }
        let shown = overlap
            .identical
            .iter()
            .take(5)
            .cloned()
            .collect::<Vec<_>>();
        let more = overlap.identical.len() - shown.len();
        self.push(Finding {
            code: "SP-DB-004".into(),
            title: "Contaminant proteins are identical to target proteins".into(),
            severity: Severity::Info,
            message: format!(
                "{} of {} contaminant proteins have the same sequence as a target protein ({}{}); every peptide of those proteins is flagged is_contaminant, so filtering contaminants removes the sample's own proteins",
                overlap.identical.len(),
                overlap.contaminant_proteins,
                shown.join(", "),
                if more > 0 { format!(" and {more} more") } else { String::new() },
            ),
            scope: run_scope(),
            measured: measured("identical_contaminant_proteins", overlap.identical.len() as f64, "proteins"),
            threshold: threshold(">", 0.0, "fact: any contaminant identical to a target"),
            confidence: None,
            evidence: vec![
                pointer_evidence("/provenance/metadata/database_inputs"),
                pointer_evidence("/provenance/metadata/fasta"),
            ],
            suggested_change: Vec::new(),
            requires_rerun: true,
            docs: docs("SP-DB-004"),
        });
        Ok(())
    }

    /// SP-QNT-006: TMT reporter intensities are not corrected for isotope
    /// impurities; Sage Plus has no correction. A fact on every TMT search:
    /// `info`.
    fn tmt_impurities(&mut self) -> Outcome {
        let config = config(&self.sources.summary)
            .ok_or_else(|| "the run's configuration was not recorded".to_string())?;
        let Some(tmt) = config.pointer("/quant/tmt").filter(|tmt| !tmt.is_null()) else {
            return Ok(());
        };
        let label = tmt
            .as_str()
            .map(str::to_owned)
            .unwrap_or_else(|| tmt.to_string());
        self.push(Finding {
            code: "SP-QNT-006".into(),
            title: "TMT reporter intensities are not corrected for isotope impurities".into(),
            severity: Severity::Info,
            message: format!(
                "{label} reporter ion intensities are reported as measured: Sage Plus does not correct them for the reagent lot's isotope impurities, so each channel carries a few percent of its neighbours'; correct them downstream with the lot's impurity table"
            ),
            scope: run_scope(),
            measured: None,
            threshold: None,
            confidence: None,
            evidence: vec![pointer_evidence("/provenance/metadata/config/quant/tmt")],
            suggested_change: Vec::new(),
            requires_rerun: false,
            docs: docs("SP-QNT-006"),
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
    fn file_id(&self, file: &str, fallback: &Table) -> Option<usize> {
        let order = self.sources.qc.as_ref().unwrap_or(fallback);
        let mut seen: Vec<String> = Vec::new();
        for row in order.rows() {
            let name = row.text("file").unwrap_or_default();
            if !seen.iter().any(|known| known == name) {
                seen.push(name.to_string());
            }
        }
        seen.iter().position(|name| name == file)
    }

    /// SP-MOD-001: confident peptides hold far fewer cysteines than the
    /// identified proteins do; cysteine alkylation was probably not what the
    /// search assumed.
    fn cysteine_depleted(&mut self) -> Outcome {
        let composition = self.composition()?;
        let totals = observed_totals(&composition);
        let static_c = config(&self.sources.summary)
            .and_then(|config| config.pointer("/database/static_mods"))
            .and_then(|mods| searched_masses(mods, "C").first().copied());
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
            // A patch only when that mass is not already searched there, in
            // the style the configuration was recorded in.
            let suggested_change = patch
                .filter(|(site, mass)| {
                    !searched_masses(&variable, site)
                        .iter()
                        .any(|searched| (searched - mass).abs() < 0.01)
                })
                .map(|(site, mass)| add_variable_mod(&variable, site, mass))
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
    /// from the other findings of the run. A file whose spectra repeat their
    /// precursors is judged against its distinct precursors; a file with no
    /// identification at all is a `warning`, and an `error` when no file of
    /// the run has one.
    fn low_identification(&mut self) -> Outcome {
        // A wide-window search's identified share is not comparable, but a
        // file that identified nothing is still reported.
        let wide = self.wide_window();
        let qc = self.qc()?.clone();
        let rows = qc.rows().collect::<Vec<_>>();
        let acquired = self.spectra_per_precursor();
        let acquired_of = |file: &str| acquired.iter().find(|entry| entry.file == file);
        // Distinct identified precursors of each file: confident PSMs with
        // the same observed mass are repeats of one precursor (one m/z and
        // charge give one mass).
        let identified_precursors = |file: &str| {
            self.sources.psms.as_ref().map(|psms| {
                psms.iter()
                    .filter(|psm| psm.file == file)
                    .map(|psm| psm.expmass.to_bits())
                    .collect::<std::collections::HashSet<_>>()
                    .len()
            })
        };
        // (identified percent, spectra per precursor when it decided the
        // denominator, whether anything was identified) of each file.
        // Files with no MS2 at all are SP-IO-001's, and not in the
        // reference.
        let rates = rows
            .iter()
            .map(|row| {
                row.number("ms2_spectra").filter(|&count| count > 0.0)?;
                let pct = row.number("ms2_identified_pct")?;
                // The count, not the percent written to three decimals,
                // says whether anything was identified.
                let any = match row.number("ms2_identified") {
                    Some(count) => count > 0.0,
                    None => pct > 0.0,
                };
                let file = row.text("file").unwrap_or_default();
                let repeated = acquired_of(file)
                    .filter(|entry| entry.repeats())
                    .zip(identified_precursors(file));
                Some(match repeated {
                    Some((entry, identified)) => (
                        (100.0 * identified as f64 / entry.precursors as f64).min(100.0),
                        Some(entry.per_precursor()),
                        any,
                    ),
                    None => (pct, None, any),
                })
            })
            .collect::<Vec<_>>();
        let pct = rates
            .iter()
            .map(|rate| rate.map(|(pct, _, _)| pct))
            .collect::<Vec<_>>();
        let z = robust_z_known(&pct);
        // Every judged file identified nothing: the results are empty.
        let none_identified =
            rates.iter().flatten().count() > 0 && rates.iter().flatten().all(|&(_, _, any)| !any);
        let causes = |file: &str, findings: &[Finding]| {
            let mut codes = findings
                .iter()
                .filter(|finding| {
                    matches!(
                        finding.code.as_str(),
                        "SP-MASS-001"
                            | "SP-MASS-002"
                            | "SP-MASS-005"
                            | "SP-MASS-007"
                            | "SP-MOD-001"
                            | "SP-MOD-002"
                            | "SP-IO-002"
                            | "SP-IO-007"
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
            let Some((rate, repeats, any)) = rates[file_id] else {
                continue;
            };
            if wide && any {
                continue;
            }
            let (measure, cut) = if rate < 10.0 || !any {
                (
                    measured(
                        match repeats {
                            Some(_) => "ms2_identified_per_precursor_pct",
                            None => "ms2_identified_pct",
                        },
                        rate,
                        "percent",
                    ),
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
            let mut named = Vec::new();
            if let Some(entry) = acquired_of(&file).filter(|entry| entry.is_dia() && !wide) {
                named.push(format!(
                    "its {} MS2 spectra cycle through {} isolation windows without a precursor charge, a DIA acquisition searched as DDA: search it with wide_window or the DIA mode",
                    entry.spectra, entry.precursors
                ));
            }
            let found = causes(&file, &self.findings);
            if !found.is_empty() {
                named.push(format!(
                    "likely causes, from other findings: {}",
                    found.join(", ")
                ));
            }
            let cause = match named.is_empty() {
                true => "no other check names a cause: check the database (species), the enzyme and the instrument settings".to_string(),
                false => named.join("; "),
            };
            let share = match repeats {
                Some(ratio) => format!(
                    "{rate:.1}% of its distinct precursors identified at 1% FDR (its MS2 spectra repeat their precursors, {ratio:.1} spectra each, so distinct identified precursors are counted against distinct precursors)"
                ),
                None => format!("{rate:.1}% of MS2 spectra identified at 1% FDR"),
            };
            // No identification at all is a fact about the results, not a
            // threshold: they are empty for the file, or for the whole run.
            let (severity, message) = match !any {
                true if none_identified => (
                    Severity::Error,
                    format!("{file}: no MS2 spectrum identified at 1% FDR, and no file of the run has an identification, so the results are empty; {cause}"),
                ),
                true => (
                    Severity::Warning,
                    format!("{file}: no MS2 spectrum identified at 1% FDR, so the file contributes nothing to the results; {cause}"),
                ),
                false => (Severity::Info, format!("{file}: {share}; {cause}")),
            };
            self.push(Finding {
                code: "SP-ID-002".into(),
                title: "Few MS2 spectra were identified".into(),
                severity,
                message,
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
    Ok(sources_from(summary, &|name| {
        let path = directory.join(name);
        path.is_file().then(|| path.to_string_lossy().into_owned())
    }))
}

/// The checks' inputs from what a run wrote: its summary, and the files of
/// its output directory, which `locate` gives by name as a path or URL (or
/// `None` when the run did not write that file). The run itself and `sage
/// diagnose` both build their inputs here, from the same written files, so
/// they reach the same findings. A file that cannot be read is missing, and
/// the checks that need it are skipped with that reason.
pub fn sources_from(summary: Value, locate: &dyn Fn(&str) -> Option<String>) -> Sources {
    let text = |name: &str| {
        let path = locate(name)?;
        let bytes = sage_cloudpath::util::read_bytes(&path).ok()?;
        Some(String::from_utf8_lossy(&bytes).into_owned())
    };
    let table = |name: &str| text(name).map(|text| Table::parse(&text));
    // The results table is opened once (an object-store table is fetched
    // once); the TSV is read only when there is no Parquet table.
    let parquet_path = locate("results.sage.parquet");
    let parquet = parquet_path.as_deref().and_then(open_parquet);
    let tsv = parquet_path
        .is_none()
        .then(|| text("results.sage.tsv").map(|text| Table::parse(&text)))
        .flatten();
    // Only SP-IO-006 reads the spectrum ids and mobility, and only for a
    // run with mzML input (a .d is read with its mobility). They are read
    // in the same pass over the table as the decoy count.
    let mzml_input = summary
        .pointer("/inputs/mzml_files")
        .and_then(Value::as_u64)
        .is_some_and(|files| files > 0);
    let scan = parquet
        .as_deref()
        .and_then(|reader| scan_results_parquet(reader, mzml_input));
    let decoy_psms = scan
        .as_ref()
        .map(|scan| scan.decoys)
        .or_else(|| tsv.as_ref().map(decoy_psms_in_tsv));
    let psms = match (&scan, &tsv) {
        (Some(scan), _) => scan.psms.clone(),
        (None, Some(table)) => psms_in_tsv(table),
        (None, None) => None,
    };
    let results_rows = match (&parquet, &tsv) {
        // From the footer: no row is read.
        (Some(reader), _) => Some((
            "results.sage.parquet".to_string(),
            reader.metadata().file_metadata().num_rows() as usize,
        )),
        (None, Some(table)) => Some(("results.sage.tsv".to_string(), table.rows.len())),
        (None, None) => None,
    };
    let bruker_id_files = match (&scan, &tsv) {
        (Some(scan), _) => scan.stripped_mobility.clone(),
        (None, Some(table)) if mzml_input => Some(bruker_id_files_in_tsv(table)),
        _ => None,
    };
    let contaminant_overlap = contaminant_overlap(&summary);
    // SP-DB-001 reads the FASTA only when no contaminant FASTA was searched;
    // it is streamed from the URL the run recorded.
    let contaminants_searched = summary
        .pointer("/provenance/metadata/config/database/contaminant_fasta")
        .is_some_and(|value| !value.is_null());
    let fasta_has_contaminants = (!contaminants_searched)
        .then(|| summary.pointer("/provenance/metadata/fasta/path"))
        .flatten()
        .and_then(Value::as_str)
        .and_then(fasta_has_contaminant_entry);
    Sources {
        qc: table("qc.tsv"),
        gradient: table("qc.gradient.tsv"),
        composition: table("qc.composition.tsv"),
        summary,
        decoy_psms,
        fasta_has_contaminants,
        results_rows,
        bruker_id_files,
        contaminant_overlap,
        psms,
        lfq_features: locate("lfq.parquet")
            .as_deref()
            .and_then(open_parquet)
            .and_then(|reader| lfq_features(reader.as_ref())),
    }
}

/// SP-QNT-004's input from `lfq.parquet`: quantified target features, keyed
/// by (file, apex retention time, intensity), and those credited to more
/// than one peptide. `None` without the columns.
fn lfq_features(reader: &dyn parquet::file::reader::FileReader) -> Option<LfqFeatures> {
    lfq_features_in_passes(reader, LFQ_ROWS_PER_PASS)
}

/// SP-QNT-004: `lfq.parquet` rows hashed per pass at most, so the hashes
/// held at once stay near 16 bytes times this (128 MB) however large the
/// table.
const LFQ_ROWS_PER_PASS: usize = 8_000_000;

/// [`lfq_features`], hashing at most about `rows_per_pass` rows per pass:
/// pass `p` of `n` keeps only the features whose key hash is `p` modulo
/// `n`, so each pass holds about a 1/n share.
fn lfq_features_in_passes(
    reader: &dyn parquet::file::reader::FileReader,
    rows_per_pass: usize,
) -> Option<LfqFeatures> {
    use std::hash::{Hash, Hasher};
    let hash = |value: &dyn Fn(&mut std::hash::DefaultHasher)| {
        let mut hasher = std::hash::DefaultHasher::new();
        value(&mut hasher);
        hasher.finish()
    };
    let key_hash = |file: &str, apex: f64, intensity: f64| {
        hash(&|h| (file, apex.to_bits(), intensity.to_bits()).hash(h))
    };
    // Hashing passes: 16 bytes per quantified target feature (its key's hash and
    // its peptide's), never the text, so a large multi-file LFQ table does
    // not have to fit in memory.
    let rows = usize::try_from(reader.metadata().file_metadata().num_rows()).unwrap_or(0);
    let passes = rows.div_ceil(rows_per_pass.max(1)).max(1) as u64;
    let mut features = 0;
    let mut colliding = std::collections::HashSet::new();
    for pass in 0..passes {
        // Deduplicated as they are read, so rows repeating one feature and
        // peptide hold one entry, not one per row.
        let mut seen = std::collections::HashSet::new();
        each_lfq_feature(reader, &mut |peptide, file, apex, intensity| {
            let key = key_hash(file, apex, intensity);
            if key % passes == pass {
                seen.insert((key, hash(&|h| peptide.hash(h))));
            }
        })?;
        let mut pairs = seen.into_iter().collect::<Vec<_>>();
        pairs.sort_unstable();
        for run in pairs.chunk_by(|a, b| a.0 == b.0) {
            features += 1;
            if run.len() > 1 {
                colliding.insert(run[0].0);
            }
        }
    }
    // Second pass: the text of the shared features only.
    let mut shared: BTreeMap<(String, u64, u64), std::collections::BTreeSet<String>> =
        BTreeMap::new();
    if !colliding.is_empty() {
        each_lfq_feature(reader, &mut |peptide, file, apex, intensity| {
            if colliding.contains(&key_hash(file, apex, intensity)) {
                shared
                    .entry((file.to_string(), apex.to_bits(), intensity.to_bits()))
                    .or_default()
                    .insert(peptide.to_string());
            }
        })?;
    }
    Some(LfqFeatures {
        features,
        shared: shared
            .into_iter()
            .filter(|(_, peptides)| peptides.len() > 1)
            .map(|((file, _, _), peptides)| (file, peptides.into_iter().collect()))
            .collect(),
    })
}

/// Calls `visit` with (peptide, file, apex_rt, intensity) for each
/// quantified target row of `lfq.parquet`; `None` when it lacks a column.
fn each_lfq_feature(
    reader: &dyn parquet::file::reader::FileReader,
    visit: &mut dyn FnMut(&str, &str, f64, f64),
) -> Option<()> {
    use parquet::record::Field;
    const COLUMNS: [&str; 5] = ["peptide", "filename", "apex_rt", "intensity", "is_decoy"];
    let schema = reader.metadata().file_metadata().schema();
    let fields = schema
        .get_fields()
        .iter()
        .filter(|field| COLUMNS.contains(&field.name()))
        .cloned()
        .collect::<Vec<_>>();
    if fields.len() != COLUMNS.len() {
        return None;
    }
    let projection = parquet::schema::types::Type::group_type_builder(schema.name())
        .with_fields(fields)
        .build()
        .ok()?;
    for row in reader.get_row_iter(Some(projection)).ok()? {
        let row = row.ok()?;
        let (mut peptide, mut file, mut apex, mut intensity, mut decoy) =
            (None, None, f64::NAN, 0.0, false);
        for (name, value) in row.get_column_iter() {
            let number = match value {
                Field::Float(v) => Some(f64::from(*v)),
                Field::Double(v) => Some(*v),
                Field::Bool(v) => Some(f64::from(u8::from(*v))),
                _ => None,
            };
            match (name.as_str(), value) {
                ("peptide", Field::Str(text)) => peptide = Some(text),
                ("filename", Field::Str(text)) => file = Some(text),
                ("apex_rt", _) => apex = number.unwrap_or(f64::NAN),
                ("intensity", _) => intensity = number.unwrap_or(0.0),
                ("is_decoy", _) => decoy = number.is_some_and(|n| n != 0.0),
                _ => {}
            }
        }
        let (Some(peptide), Some(file)) = (peptide, file) else {
            continue;
        };
        if decoy || intensity.is_nan() || intensity <= 0.0 || !apex.is_finite() {
            continue;
        }
        visit(peptide, file, apex, intensity);
    }
    Some(())
}

/// Whether a spectrum id is a Bruker TDF native id (`frame=...`), as
/// ProteoWizard writes timsTOF spectra to mzML.
fn is_bruker_tdf_id(id: &str) -> bool {
    id.split_whitespace()
        .any(|token| token.starts_with("frame="))
}

/// What SP-IO-006 learns of one file from its PSMs: whether its spectrum
/// ids are Bruker TDF ids, and whether any PSM carries ion mobility.
#[derive(Default)]
struct MobilitySample {
    bruker: bool,
    mobility: bool,
}

impl MobilitySample {
    fn add(&mut self, scannr: &str, mobility: f64) {
        self.bruker |= is_bruker_tdf_id(scannr);
        self.mobility |= mobility.is_finite() && mobility > 0.0;
    }
}

/// Files, sorted, whose spectrum ids are Bruker TDF ids but none of whose
/// PSMs carries ion mobility.
fn stripped_mobility_files(
    samples: std::collections::BTreeMap<String, MobilitySample>,
) -> Vec<String> {
    samples
        .into_iter()
        .filter(|(_, sample)| sample.bruker && !sample.mobility)
        .map(|(file, _)| file)
        .collect()
}

/// What one pass over the results table gives the checks.
struct ResultsScan {
    /// Rank-1 decoy PSMs at spectrum q-value <= 0.01.
    decoys: usize,
    /// SP-IO-006's files, when asked for and the columns exist.
    stripped_mobility: Option<Vec<String>>,
    /// The confident PSMs, when the columns exist.
    psms: Option<Vec<Psm>>,
}

/// The columns a confident [`Psm`] needs; the others are optional.
const PSM_COLUMNS: &[&str] = &["filename", "peptide", "rt", "precursor_ppm"];

/// The protein and start of one `protein_sites` element.
fn protein_site(site: &parquet::record::Field) -> Option<(String, i64)> {
    use parquet::record::Field;
    let Field::Group(site) = site else {
        return None;
    };
    let (mut protein, mut start) = (None, None);
    for (name, value) in site.get_column_iter() {
        match (name.as_str(), value) {
            ("protein", Field::Str(text)) => protein = Some(text.clone()),
            ("start", Field::Int(value)) => start = Some(i64::from(*value)),
            ("start", Field::Long(value)) => start = Some(*value),
            _ => {}
        }
    }
    protein.zip(start)
}

/// One pass over `results.sage.parquet`: the decoy count, SP-IO-006's
/// files judged from every PSM (when `mobility` is asked for), and the
/// confident PSMs. `None` when the decoy columns cannot be read.
fn scan_results_parquet(
    reader: &dyn parquet::file::reader::FileReader,
    mobility: bool,
) -> Option<ResultsScan> {
    use parquet::record::Field;
    let schema = reader.metadata().file_metadata().schema();
    let has = |name: &str| schema.get_fields().iter().any(|field| field.name() == name);
    if !["is_decoy", "rank", "spectrum_q"]
        .iter()
        .all(|name| has(name))
    {
        return None;
    }
    let mobility = mobility
        && ["filename", "scannr", "ion_mobility"]
            .iter()
            .all(|name| has(name));
    let psms_readable = PSM_COLUMNS.iter().all(|name| has(name));
    let fields = schema
        .get_fields()
        .iter()
        .filter(|field| match field.name() {
            "is_decoy" | "rank" | "spectrum_q" => true,
            "filename" => mobility || psms_readable,
            "scannr" | "ion_mobility" => mobility,
            "peptide"
            | "stripped_peptide"
            | "proteins"
            | "rt"
            | "precursor_ppm"
            | "calibrated_precursor_ppm"
            | "expmass"
            | "protein_q"
            | "is_contaminant"
            | "protein_sites" => psms_readable,
            _ => false,
        })
        .cloned()
        .collect::<Vec<_>>();
    let projection = parquet::schema::types::Type::group_type_builder(schema.name())
        .with_fields(fields)
        .build()
        .ok()?;
    let mut decoys = 0;
    let mut samples: std::collections::BTreeMap<String, MobilitySample> = Default::default();
    let mut psms = Vec::new();
    for row in reader.get_row_iter(Some(projection)).ok()? {
        let row = row.ok()?;
        let (mut decoy, mut rank, mut q) = (false, 0.0, f64::INFINITY);
        let (mut scannr, mut ion_mobility) = (None, 0.0);
        // Text is borrowed from the row and copied only for a confident PSM.
        let (mut file, mut peptide, mut stripped, mut proteins) = (None, None, None, None);
        let (mut rt, mut ppm, mut calibrated, mut expmass) =
            (f64::NAN, f64::NAN, f64::NAN, f64::NAN);
        let (mut protein_q, mut contaminant) = (f64::INFINITY, false);
        let mut first_site = None;
        for (name, value) in row.get_column_iter() {
            let number = match value {
                Field::Int(v) => Some(*v as f64),
                Field::Long(v) => Some(*v as f64),
                Field::Float(v) => Some(*v as f64),
                Field::Double(v) => Some(*v),
                Field::Bool(v) => Some(f64::from(u8::from(*v))),
                _ => None,
            };
            match (name.as_str(), value) {
                ("filename", Field::Str(text)) => file = Some(text),
                ("scannr", Field::Str(text)) => scannr = Some(text),
                ("peptide", Field::Str(text)) => peptide = Some(text),
                ("stripped_peptide", Field::Str(text)) => stripped = Some(text),
                ("proteins", Field::Str(text)) => proteins = Some(text),
                ("is_decoy", _) => decoy = number.is_some_and(|n| n != 0.0),
                ("rank", _) => rank = number.unwrap_or(0.0),
                ("spectrum_q", _) => q = number.unwrap_or(f64::INFINITY),
                ("ion_mobility", _) => ion_mobility = number.unwrap_or(0.0),
                ("rt", _) => rt = number.unwrap_or(f64::NAN),
                ("precursor_ppm", _) => ppm = number.unwrap_or(f64::NAN),
                ("calibrated_precursor_ppm", _) => calibrated = number.unwrap_or(f64::NAN),
                ("expmass", _) => expmass = number.unwrap_or(f64::NAN),
                ("protein_q", _) => protein_q = number.unwrap_or(f64::INFINITY),
                ("is_contaminant", _) => contaminant = number.is_some_and(|n| n != 0.0),
                ("protein_sites", Field::ListInternal(sites)) => {
                    first_site = sites.elements().first().and_then(protein_site)
                }
                _ => {}
            }
        }
        decoys += usize::from(decoy && rank == 1.0 && q <= 0.01);
        if let (Some(scannr), Some(file)) = (scannr, file) {
            if !samples.contains_key(file) {
                samples.insert(file.clone(), MobilitySample::default());
            }
            samples
                .get_mut(file)
                .expect("inserted above")
                .add(scannr, ion_mobility);
        }
        if psms_readable && !decoy && rank == 1.0 && q <= 0.01 {
            let text = |value: Option<&String>| value.cloned().unwrap_or_default();
            psms.push(Psm {
                file: text(file),
                peptide: text(peptide),
                stripped: text(stripped),
                proteins: text(proteins),
                rt,
                precursor_ppm: ppm,
                calibrated_ppm: calibrated,
                expmass,
                protein_q,
                contaminant,
                first_site: first_site.take(),
            });
        }
    }
    Some(ResultsScan {
        decoys,
        stripped_mobility: mobility.then(|| stripped_mobility_files(samples)),
        psms: psms_readable.then_some(psms),
    })
}

/// The confident PSMs of `results.sage.tsv`; `None` without the columns.
fn psms_in_tsv(table: &Table) -> Option<Vec<Psm>> {
    if !PSM_COLUMNS.iter().all(|name| table.column(name).is_some()) {
        return None;
    }
    let flag = |row: &Row<'_>, name: &str| matches!(row.text(name), Some("true") | Some("1"));
    Some(
        table
            .rows()
            .filter(|row| {
                !flag(row, "is_decoy")
                    && row.number("label") != Some(-1.0)
                    && row.number("rank") == Some(1.0)
                    && row.number("spectrum_q").is_some_and(|q| q <= 0.01)
            })
            .map(|row| Psm {
                file: row.text("filename").unwrap_or_default().to_string(),
                peptide: row.text("peptide").unwrap_or_default().to_string(),
                stripped: row.text("stripped_peptide").unwrap_or_default().to_string(),
                proteins: row.text("proteins").unwrap_or_default().to_string(),
                rt: row.number("rt").unwrap_or(f64::NAN),
                precursor_ppm: row.number("precursor_ppm").unwrap_or(f64::NAN),
                calibrated_ppm: row.number("calibrated_precursor_ppm").unwrap_or(f64::NAN),
                expmass: row.number("expmass").unwrap_or(f64::NAN),
                protein_q: row.number("protein_q").unwrap_or(f64::INFINITY),
                contaminant: flag(&row, "is_contaminant"),
                first_site: None,
            })
            .collect(),
    )
}

/// The same from `results.sage.tsv`.
fn bruker_id_files_in_tsv(table: &Table) -> Vec<String> {
    let mut samples: std::collections::BTreeMap<String, MobilitySample> = Default::default();
    for row in table.rows() {
        let (Some(file), Some(scannr)) = (row.text("filename"), row.text("scannr")) else {
            continue;
        };
        samples
            .entry(file.to_string())
            .or_default()
            .add(scannr, row.number("ion_mobility").unwrap_or(0.0));
    }
    stripped_mobility_files(samples)
}

/// Visit a FASTA's entries as (accession, hash of the sequence), streamed
/// from a path or URL; `None` when it cannot be read.
fn for_each_fasta_entry(path: &str, mut visit: impl FnMut(String, u64)) -> Option<()> {
    use std::hash::{Hash, Hasher};
    let mut finish = |accession: &mut Option<String>, sequence: &mut String| {
        if let Some(accession) = accession.take() {
            let mut hasher = std::collections::hash_map::DefaultHasher::new();
            sequence.trim_end_matches('*').hash(&mut hasher);
            visit(accession, hasher.finish());
        }
        sequence.clear();
    };
    let (mut accession, mut sequence) = (None, String::new());
    sage_cloudpath::hash::for_each_line(path, |line| {
        if let Some(header) = line.strip_prefix('>') {
            finish(&mut accession, &mut sequence);
            accession = Some(header.split_whitespace().next().unwrap_or("").to_string());
        } else {
            sequence.extend(
                line.chars()
                    .filter(|c| !c.is_whitespace())
                    .map(|c| c.to_ascii_uppercase()),
            );
        }
    })
    .ok()?;
    finish(&mut accession, &mut sequence);
    Some(())
}

/// SP-DB-004's input: proteins of the searched `contaminant_fasta` (the
/// only proteins the search classes as contaminants) whose sequence equals
/// a protein of the FASTA. Every non-decoy entry of the FASTA is a target,
/// its own keratins included. `None` when no contaminant FASTA was searched
/// or a FASTA cannot be read.
fn contaminant_overlap(summary: &Value) -> Option<ContaminantOverlap> {
    // Provenance names a database input by its `role`.
    let contaminant_path = summary
        .pointer("/provenance/metadata/database_inputs")
        .and_then(Value::as_array)?
        .iter()
        .find(|input| input.get("role").and_then(Value::as_str) == Some("contaminant_fasta"))?
        .get("path")
        .and_then(Value::as_str)?;
    let target_path = summary
        .pointer("/provenance/metadata/fasta/path")
        .and_then(Value::as_str)?;
    let decoy_tag = summary
        .pointer("/provenance/metadata/config/database/decoy_tag")
        .and_then(Value::as_str)
        .filter(|tag| !tag.is_empty());
    // The search drops an accession holding the decoy tag anywhere in it.
    let decoy = |accession: &str| decoy_tag.is_some_and(|tag| accession.contains(tag));
    let mut contaminants = Vec::new();
    for_each_fasta_entry(contaminant_path, |accession, hash| {
        if !decoy(&accession) {
            contaminants.push((accession, hash))
        }
    })?;
    if contaminants.is_empty() {
        return None;
    }
    // Only the hashes of the targets are kept.
    let mut targets = std::collections::HashSet::new();
    for_each_fasta_entry(target_path, |accession, hash| {
        if !decoy(&accession) {
            targets.insert(hash);
        }
    })?;
    Some(ContaminantOverlap {
        contaminant_proteins: contaminants.len(),
        identical: contaminants
            .into_iter()
            .filter(|(_, hash)| targets.contains(hash))
            .map(|(accession, _)| accession)
            .collect(),
    })
}

/// A Parquet file at a local path or an object-store URL.
fn open_parquet(path: &str) -> Option<Box<dyn parquet::file::reader::FileReader>> {
    use parquet::file::reader::SerializedFileReader;
    let local = std::path::Path::new(path);
    if local.is_file() {
        Some(Box::new(
            SerializedFileReader::new(std::fs::File::open(local).ok()?).ok()?,
        ))
    } else {
        let bytes = sage_cloudpath::util::read_bytes(path).ok()?;
        Some(Box::new(
            SerializedFileReader::new(bytes::Bytes::from(bytes)).ok()?,
        ))
    }
}

/// Whether a FASTA holds a contaminant or keratin entry, by the accession
/// (the header's first word). Streamed; `None` when it cannot be read.
fn fasta_has_contaminant_entry(path: &str) -> Option<bool> {
    let mut found = false;
    sage_cloudpath::hash::for_each_line(path, |line| {
        if !found {
            found = line
                .strip_prefix('>')
                .and_then(|header| header.split_whitespace().next())
                .is_some_and(is_contaminant_entry);
        }
    })
    .ok()?;
    Some(found)
}

/// The same count from `results.sage.tsv`.
fn decoy_psms_in_tsv(table: &Table) -> usize {
    table
        .rows()
        .filter(|row| {
            (matches!(row.text("is_decoy"), Some("true") | Some("1"))
                || row.number("label") == Some(-1.0))
                && row.number("rank") == Some(1.0)
                && row.number("spectrum_q").is_some_and(|q| q <= 0.01)
        })
        .count()
}

/// Common modifications SP-ID-009 names when they were not searched:
/// (name, monoisotopic mass, sites). `[` is the protein N-terminus.
const COMMON_MODIFICATIONS: &[(&str, f64, &[&str])] = &[
    ("Carbamidomethyl", 57.021464, &["C"]),
    ("Oxidation", 15.994915, &["M"]),
    ("Phospho", 79.966331, &["S", "T", "Y"]),
    ("Acetyl", 42.010565, &["["]),
    ("Deamidated", 0.984016, &["N", "Q"]),
    ("GlyGly", 114.042927, &["K"]),
];

/// Every (site, mass) a recorded modification section holds, in either
/// recording style (see [`searched_masses`]).
fn modification_entries(section: &Value) -> Vec<(String, f64)> {
    let mass_of = |value: &Value| {
        value
            .as_f64()
            .or_else(|| value.get("mass").and_then(Value::as_f64))
    };
    let Some(entries) = section.as_object() else {
        return Vec::new();
    };
    let mut found = Vec::new();
    for (key, value) in entries {
        if let Some(sites) = value.get("sites").and_then(Value::as_array) {
            if let Some(mass) = mass_of(value) {
                found.extend(
                    sites
                        .iter()
                        .filter_map(Value::as_str)
                        .map(|site| (site.to_string(), mass)),
                );
            }
        } else {
            match value.as_array() {
                Some(list) => {
                    found.extend(list.iter().filter_map(mass_of).map(|m| (key.clone(), m)))
                }
                None => found.extend(mass_of(value).map(|m| (key.clone(), m))),
            }
        }
    }
    found
}

/// Whether a recorded site covers a wanted one: the residue itself, or for
/// the protein N-terminus `[`, any N-terminal site (`[`, `[X`, `^`, `^X`).
fn site_matches(site: &str, wanted: &str) -> bool {
    if wanted == "[" {
        site.starts_with('[') || site.starts_with('^')
    } else {
        site == wanted
    }
}

/// Masses a recorded `static_mods` or `variable_mods` section puts on a
/// residue, in either recording style: keyed by site (`{"C": 57.02}`,
/// `{"M": [15.99]}`, or objects with `mass`), or, when every modification is
/// named, keyed by name (`{"Oxidation": {"mass": 15.99, "sites": ["M"]}}`).
fn searched_masses(section: &Value, residue: &str) -> Vec<f64> {
    fn mass_of(value: &Value) -> Option<f64> {
        value
            .as_f64()
            .or_else(|| value.get("mass").and_then(Value::as_f64))
    }
    let Some(entries) = section.as_object() else {
        return Vec::new();
    };
    let mut masses = Vec::new();
    for (key, value) in entries {
        let named_here = value
            .get("sites")
            .and_then(Value::as_array)
            .is_some_and(|sites| sites.iter().any(|site| site.as_str() == Some(residue)));
        if named_here {
            masses.extend(mass_of(value));
        } else if key == residue {
            match value.as_array() {
                Some(list) => masses.extend(list.iter().filter_map(mass_of)),
                None => masses.extend(mass_of(value)),
            }
        }
    }
    masses
}

/// A JSON Patch adding a variable modification, in the section's style: a
/// named entry when its modifications are named, else a mass on the site.
fn add_variable_mod(section: &Value, site: &str, mass: f64) -> Vec<Value> {
    if section.is_null() {
        // No variable modifications recorded: the parent must be added too.
        return vec![json!({
            "op": "add", "path": "/database/variable_mods", "value": {site: [mass]}
        })];
    }
    let entries = section.as_object();
    let named = entries.is_some_and(|entries| {
        !entries.is_empty() && entries.values().all(|value| value.get("sites").is_some())
    });
    if named {
        let name = match site {
            "M" => "Oxidation".to_string(),
            "K" => "Carbamyl".to_string(),
            _ => format!("Deamidated ({site})"),
        };
        return vec![json!({
            "op": "add", "path": format!("/database/variable_mods/{name}"),
            "value": {"mass": mass, "sites": [site]}
        })];
    }
    match entries.and_then(|entries| entries.get(site)) {
        Some(Value::Array(_)) => vec![json!({
            "op": "add", "path": format!("/database/variable_mods/{site}/-"), "value": mass
        })],
        // A single entry on the site: replace it with both.
        Some(existing) => vec![json!({
            "op": "replace", "path": format!("/database/variable_mods/{site}"),
            "value": [existing, mass]
        })],
        None => vec![json!({
            "op": "add", "path": format!("/database/variable_mods/{site}"), "value": [mass]
        })],
    }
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
