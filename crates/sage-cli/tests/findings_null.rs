//! Null simulations for the statistical findings: seeded synthetic data with no effect, over many
//! draws, through the checks as a run would call them. Each test states the false-positive rate it
//! allows and asserts the measured rate stays below it. The run around the synthetic data is the
//! real Lumos fixture of `tests/data/findings` (its configuration and QC tables); only the part
//! each check reads is replaced.

use sage_cli::findings::{diagnose, read_directory, Psm, Sources};
use sage_cli::runner::qc::isolation_purity;
use sage_core::mass::Tolerance;
use sage_core::spectrum::{AcquisitionGroup, MassAnalyzer, Precursor, RawSpectrum};
use serde_json::json;
use std::path::Path;

/// SplitMix64, with normal and Student-t draws.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn normal(&mut self) -> f64 {
        let (u, v) = (self.uniform().max(1e-300), self.uniform());
        (-2.0 * u.ln()).sqrt() * (2.0 * std::f64::consts::PI * v).cos()
    }

    /// Student's t with `df` degrees of freedom: heavier tails than a
    /// normal, as real mass errors have.
    fn student(&mut self, df: usize) -> f64 {
        let chi = (0..df).map(|_| self.normal().powi(2)).sum::<f64>();
        self.normal() / (chi / df as f64).sqrt()
    }

    fn poisson(&mut self, mean: f64) -> usize {
        let (limit, mut product, mut count) = ((-mean).exp(), self.uniform(), 0);
        while product > limit {
            product *= self.uniform();
            count += 1;
        }
        count
    }
}

const FILE: &str = "B191108_09_Lumos_AB_DE_165_Ec_dualHCD_ETD_1.raw";

fn lumos() -> Sources {
    read_directory(&Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/findings/lumos"))
        .unwrap()
}

fn psm(peptide: String, stripped: String, proteins: String, rt: f64, ppm: f64, mass: f64) -> Psm {
    Psm {
        file: FILE.into(),
        peptide,
        stripped,
        proteins,
        rt,
        precursor_ppm: ppm,
        calibrated_ppm: f64::NAN,
        expmass: mass,
        protein_q: 0.001,
        contaminant: false,
    }
}

/// Whether `code` fired; it must have been judged, not skipped, or the
/// draw would be no test of it.
fn fires(sources: &Sources, code: &str) -> bool {
    let findings = diagnose(sources, "null");
    assert!(
        findings.checks_run.iter().any(|c| c == code),
        "{code} not judged: {:?}",
        findings
            .checks_skipped
            .iter()
            .find(|skip| skip.code == code)
    );
    findings.findings.iter().any(|f| f.code == code)
}

/// The share of `draws` in which `code` fired, after asserting it stays at
/// or below `bound`. The draws that fired are printed by number.
fn rate(
    code: &str,
    draws: usize,
    bound: f64,
    mut draw: impl FnMut(&mut Rng, usize) -> Sources,
) -> f64 {
    let mut rng = Rng(0x5eed_0000 ^ code.len() as u64);
    let fired = (0..draws)
        .filter(|&n| fires(&draw(&mut rng, n), code))
        .collect::<Vec<_>>();
    let rate = fired.len() as f64 / draws as f64;
    eprintln!(
        "{code}: fired in {} of {draws} null draws ({:.2}%), bound {:.2}%; draws {fired:?}",
        fired.len(),
        rate * 100.0,
        bound * 100.0
    );
    assert!(
        rate <= bound,
        "{code} false-positive rate {rate} above {bound}"
    );
    rate
}

#[test]
fn sp_mass_006_null_no_drift() {
    // A flat error over the gradient: normal or heavy-tailed (t, 3 df),
    // spread 1-6 ppm, 200-8,000 PSMs, any offset.
    let base = lumos();
    rate("SP-MASS-006", 400, 0.01, |rng, n| {
        let count = [200, 500, 2000, 8000][n % 4];
        let spread = [1.0, 3.0, 6.0][n / 4 % 3];
        let heavy = n % 2 == 1;
        let bias = rng.normal() * 3.0;
        let mut sources = base.clone();
        sources.psms = Some(
            (0..count)
                .map(|k| {
                    let noise = if heavy { rng.student(3) } else { rng.normal() };
                    psm(
                        format!("PEPTIDE{k}K"),
                        format!("PEPTIDE{k}K"),
                        format!("sp|P{k:05}|P{k}_ECOLI"),
                        rng.uniform() * 150.0,
                        bias + spread * noise,
                        1500.0,
                    )
                })
                .collect(),
        );
        sources
    });
}

#[test]
fn sp_mod_009_null_no_modification_effect() {
    // Oxidized M PSMs with the same errors as the rest: normal, heavy-tailed,
    // or a run-wide second population (a lock mass lost for part of the
    // run) that every PSM shares.
    let base = lumos();
    rate("SP-MOD-009", 300, 0.01, |rng, n| {
        let modified = [60, 200, 1000][n % 3];
        let reference = [300, 2000, 6000][n / 3 % 3];
        let spread = [0.5, 2.0, 5.0][n / 9 % 3];
        let shape = n % 3;
        let mut sources = base.clone();
        let mut error = |rng: &mut Rng| match shape {
            0 => spread * rng.normal(),
            1 => spread * rng.student(3),
            _ => spread * rng.normal() + if rng.uniform() < 0.3 { 6.0 } else { 0.0 },
        };
        let mut psms = Vec::new();
        for k in 0..reference + modified {
            let (peptide, stripped) = if k < modified {
                (format!("PEPM[Oxidation]TIDE{k}K"), format!("PEPMTIDE{k}K"))
            } else {
                (format!("PEPTIDE{k}K"), format!("PEPTIDE{k}K"))
            };
            let mass = 800.0 + rng.uniform() * 3000.0;
            psms.push(psm(
                peptide,
                stripped,
                "sp|P00001|P1_ECOLI".into(),
                rng.uniform() * 150.0,
                error(rng),
                mass,
            ));
        }
        sources.psms = Some(psms);
        sources
    });
}

#[test]
fn sp_db_005_null_a_minor_species_like_the_major() {
    // Two species whose proteins carry peptides from the same distribution
    // (Poisson, mean 1.5-4, at least one): the minor one is simply less
    // abundant, 10-80 proteins against 800.
    let base = lumos();
    rate("SP-DB-005", 400, 0.05, |rng, n| {
        let mean = [1.5, 2.5, 4.0][n % 3];
        let minor = [10, 20, 40, 80][n / 3 % 4];
        let mut sources = base.clone();
        let mut psms = Vec::new();
        for (species, proteins) in [("HUMAN", 800), ("ECOLI", minor)] {
            for protein in 0..proteins {
                let peptides = 1 + rng.poisson(mean - 1.0);
                for peptide in 0..peptides {
                    let sequence = format!("{species}{protein}X{peptide}K");
                    psms.push(psm(
                        sequence.clone(),
                        sequence,
                        format!("sp|Q{protein:05}|P{protein}_{species}"),
                        10.0,
                        0.0,
                        1500.0,
                    ));
                }
            }
        }
        sources.psms = Some(psms);
        sources
    });
}

/// One clean DDA cycle: an Orbitrap MS1 of `precursors` lone 2+
/// precursors with their isotopes, background peaks at a few percent of
/// their intensity, and one MS2 per precursor with a +-0.7 window.
fn clean_cycle(rng: &mut Rng, precursors: usize, background: f64) -> Vec<RawSpectrum> {
    let mut peaks = Vec::new();
    let mut ms2 = Vec::new();
    for k in 0..precursors {
        let mz = 400.0 + k as f64 * 8.0 + rng.uniform() * 2.0;
        let intensity = 1e6 * (0.2 + rng.uniform());
        for (isotope, share) in [1.0, 0.6, 0.25].iter().enumerate() {
            peaks.push((mz + isotope as f64 * 1.003355 / 2.0, intensity * share));
        }
        ms2.push(RawSpectrum {
            ms_level: 2,
            precursors: vec![Precursor {
                mz: mz as f32,
                charge: Some(2),
                isolation_window: Some(Tolerance::Da(-0.7, 0.7)),
                ..Default::default()
            }],
            ..Default::default()
        });
    }
    // Background: chemical noise across the range, a few percent of a
    // precursor's intensity.
    for _ in 0..precursors * 20 {
        peaks.push((
            400.0 + rng.uniform() * precursors as f64 * 8.0,
            1e6 * background * rng.uniform(),
        ));
    }
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    let ms1 = RawSpectrum {
        ms_level: 1,
        acquisition: AcquisitionGroup {
            analyzer: MassAnalyzer::Orbitrap,
            ..Default::default()
        },
        mz: peaks.iter().map(|p| p.0 as f32).collect(),
        intensity: peaks.iter().map(|p| p.1 as f32).collect(),
        ..Default::default()
    };
    std::iter::once(ms1).chain(ms2).collect()
}

#[test]
fn sp_qnt_007_null_clean_isolation() {
    // TMT read at MS2 from clean windows: purity measured from simulated
    // spectra by the census the run uses, with background up to 5% of a
    // precursor's intensity.
    let mut base = lumos();
    base.summary["provenance"]["metadata"]["config"]["quant"]["tmt"] = json!("Tmt16");
    base.summary["provenance"]["metadata"]["config"]["quant"]["tmt_settings"]["level"] = json!(2);
    rate("SP-QNT-007", 200, 0.0, |rng, n| {
        let background = [0.005, 0.02, 0.05][n % 3];
        let spectra = (0..60)
            .flat_map(|_| clean_cycle(rng, 12, background))
            .collect::<Vec<_>>();
        let stats = isolation_purity(&spectra).unwrap();
        assert!(stats.ms2_judged >= 500, "{stats:?}");
        if n < 3 {
            eprintln!("background {background}: {stats:?}");
        }
        let mut sources = base.clone();
        sources.summary["qc"]["acquisition"]["files"][0]["isolation"] =
            serde_json::to_value(&stats).unwrap();
        sources
    });
}
