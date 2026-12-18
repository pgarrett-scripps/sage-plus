use super::*;
use crate::enzyme::Digest;

fn trypsin() -> Enzyme {
    Enzyme::new("KR", "P", true, false).unwrap()
}

fn occurrence(prev_aa: Option<u8>, next_aa: Option<u8>) -> ProteinOccurrence {
    ProteinOccurrence {
        protein: "P1".into(),
        start: Some(if prev_aa.is_some() { 5 } else { 0 }),
        prev_aa,
        next_aa,
        source: None,
        met_clipped: false,
    }
}

fn peptide(sequence: &str, decoy: bool, sites: Vec<ProteinOccurrence>) -> Peptide {
    let mut peptide = Peptide::try_from(Digest {
        sequence: sequence.into(),
        ..Default::default()
    })
    .unwrap();
    peptide.decoy = decoy;
    peptide.protein_sites = sites.into();
    peptide
}

#[test]
fn cleaves_between_follows_the_digest_rule() {
    let enzyme = trypsin();
    assert!(enzyme.cleaves_between(b'K', b'A'));
    assert!(enzyme.cleaves_between(b'R', b'G'));
    assert!(!enzyme.cleaves_between(b'K', b'P'));
    assert!(!enzyme.cleaves_between(b'A', b'K'));

    // Asp-N cuts before D.
    let asp_n = Enzyme::new("D", "", false, false).unwrap();
    assert!(asp_n.cleaves_between(b'A', b'D'));
    assert!(!asp_n.cleaves_between(b'D', b'A'));

    let none = Enzyme::new("$", "", true, false).unwrap();
    assert!(!none.cleaves_between(b'K', b'A'));
}

#[test]
fn termini_and_missed_cleavages_are_classified() {
    let enzyme = trypsin();
    let sequence = b"AKPEPTIDEK";
    // K before P is not a site, so this has no missed cleavage.
    assert_eq!(missed_cleavages(&enzyme, sequence), 0);
    assert_eq!(missed_cleavages(&enzyme, b"AKEPTIDERK"), 2);

    let class = |prev, next| classify_occurrence(&enzyme, sequence, &occurrence(prev, next), true);
    assert_eq!(class(Some(b'K'), Some(b'A')), TerminusClass::Enzymatic);
    assert_eq!(class(None, Some(b'A')), TerminusClass::Enzymatic);
    assert_eq!(class(Some(b'A'), Some(b'A')), TerminusClass::SemiN);
    assert_eq!(class(Some(b'R'), Some(b'P')), TerminusClass::SemiC);
    assert_eq!(class(Some(b'A'), Some(b'P')), TerminusClass::NonEnzymatic);
    // Protein C-terminus counts as enzymatic whatever the last residue.
    assert_eq!(
        classify_occurrence(&enzyme, b"SEPTIDE", &occurrence(Some(b'K'), None), true),
        TerminusClass::Enzymatic
    );
}

#[test]
fn most_enzymatic_occurrence_wins() {
    let enzyme = trypsin();
    let shared = peptide(
        "SEPTIDEK",
        false,
        vec![
            occurrence(Some(b'A'), Some(b'A')),
            occurrence(Some(b'K'), Some(b'A')),
        ],
    );
    assert_eq!(
        classify_peptide(&enzyme, &shared, true),
        Some(TerminusClass::Enzymatic)
    );
    assert_eq!(
        classify_peptide(&enzyme, &peptide("SEPTIDEK", false, vec![]), true),
        None
    );
}

#[test]
fn summary_counts_distinct_sequences_and_subtracts_decoys() {
    let enzyme = trypsin();
    let tryptic = || occurrence(Some(b'K'), Some(b'A'));
    let peptides = [
        peptide("SEPTIDEK", false, vec![tryptic()]),
        // Same sequence again (e.g. another PSM or modified form).
        peptide("SEPTIDEK", false, vec![tryptic()]),
        peptide("SEPKTIDEK", false, vec![tryptic()]),
        peptide("SEPKTIDRK", false, vec![tryptic()]),
        peptide("PEPTIDAK", false, vec![occurrence(Some(b'A'), Some(b'A'))]),
        peptide("SEMIK", false, vec![occurrence(Some(b'A'), Some(b'A'))]),
        peptide("DECOYK", true, vec![occurrence(Some(b'A'), Some(b'A'))]),
    ];
    let summary = summarize(Some(&enzyme), true, &peptides);
    assert_eq!(summary.target_peptides, 5);
    assert_eq!(summary.decoy_peptides, 1);
    assert_eq!(summary.peptides, 4);
    assert_eq!(summary.missed_cleavages_1, 1);
    assert_eq!(summary.missed_cleavages_2_plus, 1);
    // Two semi-N targets minus one semi-N decoy.
    assert_eq!(summary.semi_n, 1);
    assert_eq!(summary.semi_c, 0);
    assert_eq!(summary.missed_cleavages_0, 2);
    assert!((summary.semi_n_pct - 25.0).abs() < 1e-9);
    assert!((summary.missed_cleavage_pct - 50.0).abs() < 1e-9);

    let unspecific = summarize(None, true, &peptides);
    assert_eq!(unspecific.semi_n, 0);
    assert_eq!(unspecific.missed_cleavages_0, 4);
}

#[test]
fn clipped_initiator_methionine_peptides_start_the_protein() {
    let enzyme = trypsin();
    let clipped = ProteinOccurrence {
        start: Some(1),
        ..occurrence(Some(b'M'), Some(b'G'))
    };
    // ASPEPTIDEK after the initiator Met of MASPEPTIDEKG.
    assert_eq!(
        classify_occurrence(&enzyme, b"ASPEPTIDEK", &clipped, true),
        TerminusClass::Enzymatic
    );
    assert_eq!(
        classify_occurrence(&enzyme, b"ASPEPTIDEK", &clipped, false),
        TerminusClass::SemiN
    );
    // MetAP does not remove the Met before a large residue.
    assert_eq!(
        classify_occurrence(&enzyme, b"KSPEPTIDEK", &clipped, true),
        TerminusClass::SemiN
    );
    // Residue 2 after an internal-looking M elsewhere is not the protein start.
    let internal = ProteinOccurrence {
        start: Some(7),
        ..occurrence(Some(b'M'), Some(b'G'))
    };
    assert_eq!(
        classify_occurrence(&enzyme, b"ASPEPTIDEK", &internal, true),
        TerminusClass::SemiN
    );
}

#[test]
fn expanded_ambiguous_peptides_are_classified_as_written() {
    let enzyme = trypsin();
    let at = |protein: &str, start: usize, len: usize| ProteinOccurrence {
        protein: "P1".into(),
        start: Some(start as u32),
        prev_aa: start.checked_sub(1).map(|index| protein.as_bytes()[index]),
        next_aa: protein.as_bytes().get(start + len).copied(),
        source: Some(protein.into()),
        met_clipped: false,
    };
    // DEPXIDEK searched as DEPKIDEK: the X was never a cleavage site.
    let written_x = "AAKDEPXIDEKGG";
    let as_k = peptide("DEPKIDEK", false, vec![at(written_x, 3, 8)]);
    // XEPTIDEK after a K searched as PEPTIDEK: the K-X bond was cleaved.
    let leading_x = "AAKXEPTIDEKGG";
    let as_p = peptide("PEPTIDEK", false, vec![at(leading_x, 3, 8)]);
    assert_eq!(
        classify_peptide(&enzyme, &as_p, true),
        Some(TerminusClass::Enzymatic)
    );
    let summary = summarize(Some(&enzyme), true, [&as_k, &as_p]);
    assert_eq!(summary.missed_cleavages_0, 2);
    assert_eq!(summary.semi_n, 0);

    // A generated decoy carries its target's occurrence and is judged on
    // the reversed written span.
    let decoy = peptide("DEDIKPEK", true, vec![at(written_x, 3, 8)]);
    let summary = summarize(Some(&enzyme), true, [&decoy]);
    assert_eq!(summary.decoy_peptides, 1);
    assert_eq!(summary.semi_n + summary.semi_c + summary.non_enzymatic, 0);
}

#[test]
fn custom_cleavage_termini_are_enzymatic() {
    use crate::cleavage::CustomCleavageLibrary;
    use crate::fasta::Fasta;
    let enzyme = trypsin();
    // A processing site between SIGNAL and PEPTIDEK.
    let protein = "MAAKSIGNALPEPTIDEKGG";
    let fasta = Fasta::parse(format!(">P1\n{protein}\n"), "rev_", true).unwrap();
    let library = CustomCleavageLibrary::from_tsv("protein\tposition\tcontext\nP1\t9\t\n")
        .unwrap()
        .validate(&fasta)
        .unwrap();
    assert_eq!(library.boundaries_for("P1"), &[10]);
    let at = |start: usize, len: usize| ProteinOccurrence {
        protein: "P1".into(),
        start: Some(start as u32),
        prev_aa: Some(protein.as_bytes()[start - 1]),
        next_aa: protein.as_bytes().get(start + len).copied(),
        source: Some(protein.into()),
        met_clipped: false,
    };
    let mature = peptide("PEPTIDEK", false, vec![at(10, 8)]);
    let signal = peptide("SIGNAL", false, vec![at(4, 6)]);

    let plain = summarize(Some(&enzyme), true, [&mature, &signal]);
    assert_eq!((plain.semi_n, plain.semi_c), (1, 1));
    let custom =
        summarize_with_custom_cleavages(Some(&enzyme), true, Some(&library), [&mature, &signal]);
    assert_eq!(
        (custom.semi_n, custom.semi_c, custom.non_enzymatic),
        (0, 0, 0)
    );
}

#[test]
fn a_blocked_site_is_not_a_missed_cleavage() {
    // Sweep T17: a diGly (K-GG) enrichment searched with GlyGly showed
    // 69.4% missed cleavages; trypsin does not cut after a K-GG.
    let enzyme = trypsin();
    let sites = || vec![occurrence(Some(b'K'), Some(b'A'))];
    let modified = peptide("PEPKTIDEK", false, sites());
    let other = peptide("AAKAAKR", false, sites());
    let blocked_at_3 =
        |peptide: &Peptide, index: usize| peptide.sequence.as_bytes() == b"PEPKTIDEK" && index == 3;
    let plain = summarize(Some(&enzyme), true, [&modified, &other]);
    assert_eq!(plain.missed_cleavages_1 + plain.missed_cleavages_2_plus, 2);
    let blocked =
        summarize_with_blocked_sites(Some(&enzyme), true, None, blocked_at_3, [&modified, &other]);
    // PEPK(GG)TIDEK has no missed cleavage left; AAKAAKR keeps its two.
    assert_eq!(blocked.missed_cleavages_0, 1);
    assert_eq!(blocked.missed_cleavages_2_plus, 1);
    // A sequence seen unblocked and blocked counts its fewest.
    let never = |_: &Peptide, _: usize| false;
    let unblocked =
        summarize_with_blocked_sites(Some(&enzyme), true, None, never, [&modified, &other]);
    assert_eq!(unblocked.missed_cleavages_0, plain.missed_cleavages_0);
    let both = summarize_with_blocked_sites(
        Some(&enzyme),
        true,
        None,
        |peptide: &Peptide, index| std::ptr::eq(peptide, &modified) && index == 3,
        [&peptide("PEPKTIDEK", false, sites()), &modified],
    );
    assert_eq!(both.missed_cleavages_0, 1);
}
