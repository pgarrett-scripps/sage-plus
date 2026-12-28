use super::*;
use sage_core::database::{canonical_sequence_hashes, DigestExpander};
use sage_core::enzyme::{
    group_protein_digests, Digest, DigestGroup, EnzymeParameters, ProteinOccurrence,
};
use sage_core::spectrum_index::{SpectrumIndex, SpectrumIndexBuilder, SpectrumIndexSettings};

/// Spectrum index size, as a fraction of `max_memory_gb`, at which a batch of
/// spectra is searched before more files are read.
const INDEX_MEMORY_FRACTION: f64 = 0.25;
const DEFAULT_INDEX_BUDGET_GIB: f64 = 8.0;

impl Runner {
    /// Retain every peptide that can contribute a preliminary fragment match
    /// to any spectrum. Spectra are indexed, then proteins are streamed in
    /// parallel: each protein is digested, modified, and checked against the
    /// spectrum index on its own, and only its survivors are kept. When the
    /// spectra exceed the index budget, they are indexed in batches and the
    /// proteins are streamed once per batch.
    ///
    /// Processed spectra are also returned for the search, from the first
    /// file batch until they would exceed the index budget.
    pub(crate) fn prefilter_peptides(
        self,
        parallel: usize,
        fasta: Fasta,
        custom_cleavages: Option<ValidatedCustomCleavageLibrary>,
    ) -> anyhow::Result<(Vec<Peptide>, RetainedSpectra)> {
        let db_params = self.database_parameters.clone();
        let started = Instant::now();
        let enzyme = db_params.enzyme_parameters();
        let shared = SharedSequences::scan(
            &fasta,
            &enzyme,
            custom_cleavages.as_ref(),
            db_params.generate_decoys,
            db_params.merge_isoleucine_leucine,
        );
        let scanned = started.elapsed();
        let early_test = early_test_is_exact(&db_params);
        if !early_test {
            info!(
                "prefilter: a motif modification rule is configured, so shared sequences are filtered as whole units (more memory on large databases)"
            );
        }

        let budget = PrefilterBudgets::for_search(&self.parameters).index_bytes;
        let mut stream = ProteinStream {
            db_params: &db_params,
            fasta: &fasta,
            enzyme: &enzyme,
            custom_cleavages: custom_cleavages.as_ref(),
            shared,
            keeps: (0..fasta.targets.len())
                .map(|_| AtomicBitSet::new(0))
                .collect(),
            units: None,
            early_test,
            unit_slots: AtomicBitSet::new(0),
            peptides: Vec::new(),
            checked: 0,
            deferred_digests: 0,
            live_keys: 0,
        };
        stream.unit_slots = AtomicBitSet::new(stream.shared.slots());
        let mut builder = self.spectrum_index_builder(&db_params);
        let batches = self
            .parameters
            .mzml_paths
            .chunks(parallel.max(1))
            .collect::<Vec<_>>();
        let mut retained = RetainedSpectra {
            batch_size: parallel.max(1),
            batches: Vec::with_capacity(batches.len()),
        };
        let mut retained_bytes = 0u64;
        let mut retaining = true;
        let mut spectrum_batches = 0usize;
        for (batch_idx, batch) in batches.iter().enumerate() {
            // The search reports per-file progress when it takes these spectra
            // or reads them again.
            let spectra = self.read_processed_spectra_with_ms1(
                batch,
                batch_idx,
                parallel.max(1),
                self.requires_ms1(),
                false,
            )?;
            builder.add(&spectra.1);
            let bytes = spectra
                .0
                .iter()
                .chain(&spectra.1)
                .map(spectrum_bytes)
                .fold(0u64, u64::saturating_add);
            retaining &= retained_bytes.saturating_add(bytes) <= budget;
            if retaining {
                retained_bytes += bytes;
                retained.batches.push(Some(spectra));
            } else {
                retained.batches.push(None);
                drop(spectra);
            }
            let last = batch_idx + 1 == batches.len();
            if !last && (builder.allocated_bytes() as u64) < budget {
                continue;
            }
            let index = Self::finish_spectrum_index(builder);
            stream.run(&index, last);
            spectrum_batches += 1;
            builder = self.spectrum_index_builder(&db_params);
        }

        let (checked, deferred_digests) = (stream.checked, stream.deferred_digests);
        // With the early test, "peptides checked" leaves out the peptides of
        // shared keys no copy could match, and "shared sequences handled
        // together" counts only the digests of the units that were built.
        if stream.early_test {
            info!(
                "prefilter: {} shared keys could match a spectrum batch; {} shared digests were filtered as units",
                stream.live_keys, deferred_digests
            );
        }
        let mut all_peptides = stream.peptides;
        db_params.reorder_peptides_with_labels(&mut all_peptides);
        info!(
            "- prefilter search:  {:8} ms ({} proteins streamed{}, {} peptides checked, {} kept; {} shared sequences handled together; sharing scan {}ms)",
            started.elapsed().as_millis(),
            fasta.targets.len(),
            match spectrum_batches {
                1 => String::new(),
                n => format!(" {n} times"),
            },
            checked,
            all_peptides.len(),
            deferred_digests,
            scanned.as_millis(),
        );
        let kept = retained.batches.iter().flatten().count();
        if kept > 0 {
            info!(
                "retained {} of {} file batches ({:.1} MiB of processed spectra) for the search",
                kept,
                batches.len(),
                retained_bytes as f64 / (1024.0 * 1024.0)
            );
        }
        Ok((all_peptides, retained))
    }

    /// Whole-digest prefilter the streamed one must reproduce: every
    /// spectrum in one index, the whole database digested and expanded at
    /// once, then filtered and closed.
    #[cfg(test)]
    pub(crate) fn prefilter_whole_digest(
        &self,
        parallel: usize,
        fasta: &Fasta,
        custom_cleavages: Option<&ValidatedCustomCleavageLibrary>,
    ) -> anyhow::Result<Vec<Peptide>> {
        let db_params = &self.database_parameters;
        let mut builder = self.spectrum_index_builder(db_params);
        for (batch_idx, batch) in self.parameters.mzml_paths.chunks(parallel).enumerate() {
            let spectra = self.read_processed_spectra_with_ms1(
                batch,
                batch_idx,
                parallel,
                self.requires_ms1(),
                false,
            )?;
            builder.add(&spectra.1);
        }
        let index = Self::finish_spectrum_index(builder);
        let groups = db_params.digest_unmodified_with_custom_cleavages(fasta, custom_cleavages);
        let db = db_params
            .clone()
            .build_peptide_table(db_params.modify_digests(groups));
        let keep = AtomicBitSet::new(db.peptides.len());
        index.filter(db_params, &db.peptides, &keep);
        LabelGroupIndex::new(&db.peptides).close(&keep);
        close_prefilter_pairs(&db, &keep);
        Ok(db
            .peptides
            .into_iter()
            .enumerate()
            .filter_map(|(ix, peptide)| keep.contains(ix).then_some(peptide))
            .collect())
    }

    fn spectrum_index_builder(&self, db_params: &Parameters) -> SpectrumIndexBuilder {
        let settings = SpectrumIndexSettings {
            // Precursors are corrected only under ppm tolerances.
            precursor_tol: if self.mass_recalibration_enabled()
                && matches!(self.parameters.precursor_tol, Tolerance::Ppm(_, _))
            {
                super::search::widen_for_recalibration(self.parameters.precursor_tol)
            } else {
                self.parameters.precursor_tol
            },
            fragment_tol: if self.mass_recalibration_enabled() {
                super::search::widen_for_recalibration(self.parameters.fragment_tol)
            } else {
                self.parameters.fragment_tol
            },
            min_isotope_err: self.parameters.isotope_errors.0,
            max_isotope_err: self.parameters.isotope_errors.1,
            min_precursor_charge: self.parameters.precursor_charge.0,
            max_precursor_charge: self.parameters.precursor_charge.1,
            override_precursor_charge: self.parameters.override_precursor_charge,
            max_fragment_charge: self.parameters.max_fragment_charge,
            wide_window: self.parameters.wide_window,
            min_peaks: self.parameters.min_peaks,
            // Never stricter than the search itself.
            min_matched_peaks: db_params
                .prefilter_min_matched_peaks
                .min(self.parameters.min_matched_peaks.max(1)),
            max_peaks: db_params.prefilter_max_peaks,
        };
        SpectrumIndexBuilder::new(settings, &db_params.mass_offset_modifications())
    }

    fn finish_spectrum_index(builder: SpectrumIndexBuilder) -> SpectrumIndex {
        let start = Instant::now();
        let index = builder.finish();
        info!(
            "indexed {} spectra: {} peak sets, {} peaks, {:.1} MiB, window depth {:.1}{} in {}ms",
            index.spectra(),
            index.probes(),
            index.peaks(),
            index.allocated_bytes() as f64 / (1024.0 * 1024.0),
            index.depth(),
            if index.uses_global_index() {
                ", global peak index"
            } else {
                ""
            },
            start.elapsed().as_millis(),
        );
        index
    }
}

/// Approximate heap and inline size of a processed spectrum.
pub(super) fn spectrum_bytes(spectrum: &ProcessedSpectrum) -> u64 {
    (std::mem::size_of::<ProcessedSpectrum>()
        + spectrum.id.capacity()
        + spectrum.precursors.capacity() * std::mem::size_of::<sage_core::spectrum::Precursor>()
        + spectrum.masses.capacity() * std::mem::size_of::<f32>()
        + spectrum.intensities.capacity() * std::mem::size_of::<f32>()
        + spectrum.charges.capacity()
        + spectrum.charge_is_known.capacity()
        + spectrum.mobilities.capacity() * std::mem::size_of::<f32>()) as u64
}

/// Byte budget the prefilter works within, derived from `max_memory_gb`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct PrefilterBudgets {
    /// Spectrum index built from one batch of files.
    pub index_bytes: u64,
}

impl PrefilterBudgets {
    pub(crate) fn from_max_memory(max_memory_gb: Option<f64>) -> Self {
        let limit = max_memory_gb.filter(|gib| *gib > 0.0);
        let gib = limit.map_or(DEFAULT_INDEX_BUDGET_GIB, |gib| gib * INDEX_MEMORY_FRACTION);
        Self {
            index_bytes: ((gib * 1024.0 * 1024.0 * 1024.0) as u64).max(1),
        }
    }

    /// Budget for `parameters`, honoring a test override.
    pub(crate) fn for_search(parameters: &Search) -> Self {
        parameters
            .prefilter_budgets
            .unwrap_or_else(|| Self::from_max_memory(parameters.max_memory_gb))
    }
}

/// Canonical keys of digest sequences that occur more than once in the
/// database, counting each generated decoy's sequence as an occurrence too.
///
/// A digest's key is the smaller hash of its sequence and, with generated
/// decoys, of its decoy sequence (`reversed_internal` is an involution). A
/// sequence, its decoy, and any target equal to that decoy share a key.
/// With `merge_isoleucine_leucine`, I, L and J hash as one residue, so
/// equality here is up to I/L/J.
///
/// A digest whose key is unique yields peptides that no other digest shares:
/// no other protein merges into them, no decoy collides with them, and their
/// decoy and label partners come from the same digest. Such digests are
/// expanded and filtered one protein at a time. The rest are grouped by key;
/// each key is an independent small database, filtered exactly as the whole
/// database digest would filter it. A hash collision only moves a digest to
/// the shared set or merges two keys.
struct SharedSequences {
    keys: Vec<u64>,
    generate_decoys: bool,
    /// Hash I, L and J as one residue, so I/L/J twins, which merge into
    /// one peptide, share a key.
    merge_isoleucine_leucine: bool,
}

impl SharedSequences {
    fn scan(
        fasta: &Fasta,
        enzyme: &EnzymeParameters,
        custom_cleavages: Option<&ValidatedCustomCleavageLibrary>,
        generate_decoys: bool,
        merge_isoleucine_leucine: bool,
    ) -> Self {
        let mut keys = (0..fasta.targets.len())
            .into_par_iter()
            .flat_map_iter(|index| {
                fasta
                    .digest_protein(index, enzyme, custom_cleavages)
                    .into_iter()
                    .map(|digest| {
                        let (forward, reversed) = canonical_sequence_hashes(
                            digest.sequence.as_bytes(),
                            merge_isoleucine_leucine,
                        );
                        match generate_decoys {
                            // A palindrome's decoy collides with itself.
                            true if forward == reversed => PALINDROME,
                            true => forward.min(reversed),
                            false => forward,
                        }
                    })
            })
            .collect::<Vec<_>>();
        keys.par_sort_unstable();
        let mut shared = keys
            .windows(2)
            .filter(|pair| pair[0] == pair[1])
            .map(|pair| pair[0])
            .collect::<Vec<_>>();
        drop(keys);
        shared.dedup();
        Self {
            keys: shared,
            generate_decoys,
            merge_isoleucine_leucine,
        }
    }

    /// Canonical key of `digest`, when it is shared, with its slot: its
    /// index in `keys`, or [`Self::slots`]` - 1` for a palindrome whose key
    /// the scan did not record (a single palindrome is still shared, with
    /// its own decoy).
    fn shared_slot(&self, digest: &Digest) -> Option<(u64, usize)> {
        let (forward, reversed) =
            canonical_sequence_hashes(digest.sequence.as_bytes(), self.merge_isoleucine_leucine);
        let palindrome = self.generate_decoys && forward == reversed;
        let key = match self.generate_decoys {
            true if palindrome => PALINDROME,
            true => forward.min(reversed),
            false => forward,
        };
        match self.keys.binary_search(&key) {
            Ok(slot) => Some((key, slot)),
            Err(_) if palindrome => Some((key, self.keys.len())),
            Err(_) => None,
        }
    }

    /// Number of key slots: every recorded key, and one for palindromes.
    fn slots(&self) -> usize {
        self.keys.len() + 1
    }
}

/// Key under which palindromic digests are always shared.
const PALINDROME: u64 = u64::MAX;

/// Digests sharing one canonical key, with the peptides they kept so far.
struct SharedUnit {
    groups: Vec<DigestGroup>,
    keep: AtomicBitSet,
}

/// Survivor state shared by every spectrum batch.
struct ProteinStream<'a> {
    db_params: &'a Parameters,
    fasta: &'a Fasta,
    enzyme: &'a EnzymeParameters,
    custom_cleavages: Option<&'a ValidatedCustomCleavageLibrary>,
    shared: SharedSequences,
    /// Survivors of each protein's own peptides. Expansion is deterministic,
    /// so peptide positions agree between spectrum batches.
    keeps: Vec<AtomicBitSet>,
    /// Shared digests by key: with the early test, only the units some copy
    /// could match, added batch by batch; without it, every shared key,
    /// collected while streaming the first batch.
    units: Option<Vec<SharedUnit>>,
    /// Test each shared copy as it is streamed, and keep only the units some
    /// copy could match (see [`ProteinStream::run`]). Off when a motif rule is
    /// configured.
    early_test: bool,
    /// Key slots that already have a unit, which filters them exactly.
    unit_slots: AtomicBitSet,
    peptides: Vec<Peptide>,
    checked: usize,
    deferred_digests: usize,
    /// Live shared keys and the shared digests in their units, summed over
    /// spectrum batches.
    live_keys: usize,
}

/// Whether the early test of shared copies is exact for this search. A motif
/// rule decides a shared peptide's sites from the union over all its
/// occurrences (`ModificationSpecificity::sites_for_occurrences`), so a unit
/// can carry a combination of sites no single copy produces; such searches
/// keep the whole-unit path.
pub(super) fn early_test_is_exact(db_params: &Parameters) -> bool {
    !db_params
        .static_mods
        .keys()
        .chain(db_params.variable_mods.keys())
        .any(|specificity| specificity.is_motif())
}

/// The early test of one shared copy: expanded on its own, with every
/// modification form, label channel and decoy and without collision pruning
/// (a superset of what its unit yields for it), does any peptide match
/// `index`?
pub(super) fn copy_could_match(
    expander: &DigestExpander,
    index: &SpectrumIndex,
    scratch: &mut sage_core::spectrum_index::Scratch,
    digest: Digest,
) -> bool {
    let origins = vec![ProteinOccurrence::of_protein_digest(&digest)];
    expander
        .expand(DigestGroup::of(digest, origins), None)
        .iter()
        .any(|copy| index.matches(expander.parameters(), copy, scratch))
}

/// A copy that one spectrum batch found to match nothing, packed into one
/// word: protein (28 bits), start (20), length (12), position (2), decoy (1)
/// and a set bit. Copies that do not fit are not remembered.
fn dead_copy(protein: usize, digest: &Digest) -> Option<u64> {
    let start = digest.protein_start? as u64;
    let (protein, len) = (protein as u64, digest.sequence.len() as u64);
    if protein >= 1 << 28 || start >= 1 << 20 || len >= 1 << 12 {
        return None;
    }
    let position = match digest.position {
        sage_core::enzyme::Position::Nterm => 0,
        sage_core::enzyme::Position::Cterm => 1,
        sage_core::enzyme::Position::Full => 2,
        sage_core::enzyme::Position::Internal => 3,
    };
    Some(1 << 63 | protein << 35 | start << 15 | len << 3 | position << 1 | digest.decoy as u64)
}

/// Whether `digest` is the same copy as the remembered `dead` one: the same
/// sequence, checked residue by residue so that no hash decides it, the same
/// protein position class and decoy flag.
fn same_as_dead(fasta: &Fasta, dead: u64, digest: &Digest) -> bool {
    let protein = (dead >> 35 & ((1 << 28) - 1)) as usize;
    let start = (dead >> 15 & ((1 << 20) - 1)) as usize;
    let len = (dead >> 3 & ((1 << 12) - 1)) as usize;
    let position = match dead >> 1 & 3 {
        0 => sage_core::enzyme::Position::Nterm,
        1 => sage_core::enzyme::Position::Cterm,
        2 => sage_core::enzyme::Position::Full,
        _ => sage_core::enzyme::Position::Internal,
    };
    digest.position == position
        && digest.decoy == (dead & 1 == 1)
        && fasta.targets[protein]
            .1
            .as_bytes()
            .get(start..start + len)
            .is_some_and(|span| span == digest.sequence.as_bytes())
}

impl ProteinStream<'_> {
    /// Stream every protein through `index`. The final batch also closes
    /// label and decoy partners and collects the survivors.
    ///
    /// With the early test, a shared copy is expanded on its own (every
    /// modification form and decoy, without collision pruning: a superset of
    /// what its unit yields for it) and tested against `index`. A unit keeps
    /// a peptide only if it matches `index` or is the label or decoy partner
    /// of one that does, so a unit none of whose copies could match keeps
    /// nothing and is never built. The units of the keys some copy could
    /// match are collected in one more digestion pass and filtered exactly as
    /// before. Each batch adds the units of its own live keys; a new unit
    /// starts with no survivors, which is right, as no earlier batch could
    /// match any of its copies.
    fn run(&mut self, index: &SpectrumIndex, last: bool) {
        let collect_shared = self.units.is_none();
        let early_test = self.early_test;
        let (fasta, enzyme, custom_cleavages, shared) =
            (self.fasta, self.enzyme, self.custom_cleavages, &self.shared);
        let generate_decoys = self.db_params.generate_decoys;
        // Per batch: keys some copy could match, and per key one copy found
        // to match nothing, so identical copies are not tested again. With a
        // PTM library a copy's expansion depends on its own protein position,
        // and a copy with expanded ambiguous residues is not a protein span,
        // so neither is remembered.
        let live = AtomicBitSet::new(if early_test { shared.slots() } else { 0 });
        let remember = early_test && self.db_params.loaded_ptm_library.is_none();
        let dead = (0..if remember { shared.slots() } else { 0 })
            .map(|_| std::sync::atomic::AtomicU64::new(0))
            .collect::<Vec<_>>();
        let unit_slots = &self.unit_slots;
        let results = self.db_params.with_digest_expander(|expander| {
            self.keeps
                .par_iter_mut()
                .enumerate()
                .map_init(
                    || index.scratch(),
                    |scratch, (protein, keep)| {
                        let mut deferred = Vec::new();
                        let mut peptides = Vec::new();
                        let first = keep.is_empty();
                        for digest in fasta.digest_protein(protein, enzyme, custom_cleavages) {
                            if let Some((key, slot)) = shared.shared_slot(&digest) {
                                if !early_test {
                                    if collect_shared {
                                        deferred.push((key, digest));
                                    }
                                    continue;
                                }
                                // A unit filters its key exactly; a key already
                                // live needs no second copy.
                                if unit_slots.contains(slot) || live.contains(slot) {
                                    continue;
                                }
                                let memo = (remember && digest.expanded_from.is_none())
                                    .then(|| dead_copy(protein, &digest))
                                    .flatten();
                                let known = dead
                                    .get(slot)
                                    .map(|cell| cell.load(std::sync::atomic::Ordering::Relaxed))
                                    .unwrap_or(0);
                                if memo.is_some()
                                    && known != 0
                                    && same_as_dead(fasta, known, &digest)
                                {
                                    continue;
                                }
                                if copy_could_match(expander, index, scratch, digest) {
                                    live.insert(slot);
                                } else if let Some(memo) = memo {
                                    // The first dead copy of a key is remembered;
                                    // a later one with another sequence is tested.
                                    let _ = dead[slot].compare_exchange(
                                        0,
                                        memo,
                                        std::sync::atomic::Ordering::Relaxed,
                                        std::sync::atomic::Ordering::Relaxed,
                                    );
                                }
                                continue;
                            }
                            let origins = vec![ProteinOccurrence::of_protein_digest(&digest)];
                            let group = DigestGroup::of(digest, origins);
                            peptides.extend(expander.expand(group, None));
                        }
                        let checked = filter_unit(
                            expander,
                            index,
                            scratch,
                            &mut peptides,
                            keep,
                            last,
                            generate_decoys,
                        );
                        (peptides, deferred, if first { checked } else { 0 })
                    },
                )
                .collect::<Vec<_>>()
        });

        let mut deferred = Vec::new();
        for (peptides, protein_deferred, checked) in results {
            self.peptides.extend(peptides);
            deferred.extend(protein_deferred);
            self.checked += checked;
        }
        if early_test {
            drop(dead);
            // One more digestion pass collects every digest of the keys this
            // batch made live, for the units it adds.
            let slots = (0..shared.slots())
                .filter(|&slot| live.contains(slot))
                .collect::<Vec<_>>();
            let digests = match slots.is_empty() {
                true => Vec::new(),
                false => (0..fasta.targets.len())
                    .into_par_iter()
                    .flat_map_iter(|protein| {
                        fasta
                            .digest_protein(protein, enzyme, custom_cleavages)
                            .into_iter()
                            .filter_map(|digest| {
                                let (key, slot) = shared.shared_slot(&digest)?;
                                live.contains(slot).then_some((key, digest))
                            })
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>(),
            };
            for &slot in &slots {
                self.unit_slots.insert(slot);
            }
            log::info!(
                "prefilter: {} of {} shared keys (one slot holds every palindrome) could match this spectrum batch; {} shared digests filtered as units",
                slots.len(),
                shared.slots(),
                digests.len()
            );
            self.live_keys += slots.len();
            self.deferred_digests += digests.len();
            self.units
                .get_or_insert_with(Vec::new)
                .extend(shared_units(digests));
        } else if collect_shared {
            self.deferred_digests = deferred.len();
            self.units = Some(shared_units(deferred));
        }
        self.run_shared(index, last);
    }

    /// Filter each shared key's digests as their own small database, as the
    /// whole-database digest would.
    fn run_shared(&mut self, index: &SpectrumIndex, last: bool) {
        let generate_decoys = self.db_params.generate_decoys;
        let units = self.units.as_mut().expect("shared digests are collected");
        let results = self.db_params.with_digest_expander(|expander| {
            units
                .par_iter_mut()
                .map_init(
                    || index.scratch(),
                    |scratch, unit| {
                        let first = unit.keep.is_empty();
                        let targets = unit
                            .groups
                            .iter()
                            .filter(|group| !group.reference.decoy)
                            .map(|group| {
                                expander
                                    .parameters()
                                    .decoy_collision_key(&group.reference.sequence)
                            })
                            .collect::<HashSet<_>>();
                        let groups = match last {
                            true => std::mem::take(&mut unit.groups),
                            false => unit.groups.clone(),
                        };
                        let mut peptides = groups
                            .into_iter()
                            .flat_map(|group| expander.expand(group, Some(&targets)))
                            .collect::<Vec<_>>();
                        let checked = filter_unit(
                            expander,
                            index,
                            scratch,
                            &mut peptides,
                            &mut unit.keep,
                            last,
                            generate_decoys,
                        );
                        (peptides, if first { checked } else { 0 })
                    },
                )
                .collect::<Vec<_>>()
        });
        for (peptides, checked) in results {
            self.peptides.extend(peptides);
            self.checked += checked;
        }
        if last {
            self.units = Some(Vec::new());
        }
    }
}

/// Group shared digests into one unit per canonical key.
fn shared_units(mut deferred: Vec<(u64, Digest)>) -> Vec<SharedUnit> {
    deferred.par_sort_unstable_by_key(|(key, _)| *key);
    let mut units = Vec::new();
    let mut digests = deferred.into_iter().peekable();
    while let Some((key, digest)) = digests.next() {
        let mut unit = vec![digest];
        while let Some((_, digest)) = digests.next_if(|(next, _)| *next == key) {
            unit.push(digest);
        }
        units.push(unit);
    }
    units
        .into_par_iter()
        .map(|digests| SharedUnit {
            groups: group_protein_digests(digests),
            keep: AtomicBitSet::new(0),
        })
        .collect()
}

/// Mark the peptides of one protein or shared unit that match `index`,
/// adding to `keep` from earlier batches. On the last batch, close label
/// groups and decoy pairs and leave only the survivors in `peptides`;
/// otherwise leave it empty. Returns the number of peptides checked.
fn filter_unit(
    expander: &DigestExpander,
    index: &SpectrumIndex,
    scratch: &mut sage_core::spectrum_index::Scratch,
    peptides: &mut Vec<Peptide>,
    keep: &mut AtomicBitSet,
    last: bool,
    generate_decoys: bool,
) -> usize {
    expander.reorder(peptides);
    let checked = peptides.len();
    if keep.is_empty() {
        *keep = AtomicBitSet::new(peptides.len());
    }
    assert_eq!(
        keep.len(),
        peptides.len(),
        "prefilter expansion changed between spectrum batches"
    );
    for (ix, peptide) in peptides.iter().enumerate() {
        if !keep.contains(ix) && index.matches(expander.parameters(), peptide, scratch) {
            keep.insert(ix);
        }
    }
    if !last {
        // Drop the buffer too; only the keep bits outlive this batch.
        *peptides = Vec::new();
        return checked;
    }
    LabelGroupIndex::new(peptides).close(keep);
    if generate_decoys {
        // A partner's partner is the peptide itself, so one pass closes pairs.
        let partners = (0..peptides.len())
            .filter(|&ix| keep.contains(ix))
            .filter_map(|ix| sorted_pair(peptides, ix))
            .collect::<Vec<_>>();
        for ix in partners {
            keep.insert(ix);
        }
    }
    let mut ix = 0;
    peptides.retain(|_| {
        ix += 1;
        keep.contains(ix - 1)
    });
    // Survivors are held until the whole database is streamed.
    peptides.shrink_to_fit();
    // Release the survivor set; it is not needed after the last batch.
    *keep = AtomicBitSet::new(0);
    checked
}

/// Index of the generated target or decoy partner of `peptides[index]` in
/// mass-sorted `peptides`, as [`IndexedDatabase::paired_peptide_index`] finds
/// it.
fn sorted_pair(peptides: &[Peptide], index: usize) -> Option<usize> {
    let peptide = &peptides[index];
    let paired = peptide.reverse();
    let found = peptides
        .binary_search_by(|candidate| {
            candidate
                .monoisotopic
                .total_cmp(&paired.monoisotopic)
                .then_with(|| candidate.initial_sort(&paired))
        })
        .ok()?;
    (peptides[found].decoy != peptide.decoy).then_some(found)
}

#[cfg(test)]
#[path = "../../tests/unit/runner/prefilter.rs"]
mod test;
