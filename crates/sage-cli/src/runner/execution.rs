use super::*;
use sage_core::lfq::{FileWindow, LfqSettings, PpmWindow};

/// Spectrum and peptide q-value a PSM must pass to count in the contaminant
/// share, the cutoff the run reports at.
const CONTAMINANT_Q_VALUE: f32 = 0.01;

impl Runner {
    pub fn batch_files(&self, scorer: &Scorer, batch_size: usize) -> anyhow::Result<SageResults> {
        let results = self
            .parameters
            .mzml_paths
            .chunks(batch_size)
            .enumerate()
            .map(|(chunk_idx, chunk)| {
                let results = self.process_chunk(scorer, chunk, chunk_idx, batch_size);
                self.events.emit(EventKind::SearchProgress {
                    files_completed: (chunk_idx * batch_size + chunk.len())
                        .min(self.parameters.mzml_paths.len()),
                    files_total: self.parameters.mzml_paths.len(),
                });
                results
            })
            .collect::<anyhow::Result<Vec<_>>>()?;
        Ok(results.into_iter().collect())
    }

    /// The 1/K0 scale applied to the Bruker inputs, or `mixed` when some
    /// inputs have no calibration table and fall back to the linear scale.
    fn bruker_mobility_scale(&self) -> Option<String> {
        let configured = self.parameters.bruker_config.ion_mobility_scale;
        let mut scales = self
            .parameters
            .mzml_paths
            .iter()
            .filter(|path| matches!(FileFormat::detect(path), FileFormat::TDF))
            .map(|path| match path.to_file_path() {
                Ok(path) => configured.effective_for(path).as_str(),
                Err(()) => configured.as_str(),
            })
            .collect::<Vec<_>>();
        scales.sort_unstable();
        scales.dedup();
        match scales.as_slice() {
            [] => None,
            [scale] => Some(scale.to_string()),
            _ => Some("mixed".to_string()),
        }
    }

    /// Explain where `bruker_config.denoise` has no effect: it denoises MS1
    /// frames of TDF inputs, which are read only for LFQ.
    pub(super) fn denoise_warnings(&self) -> Vec<String> {
        if !self.parameters.bruker_config.denoise.enabled {
            return Vec::new();
        }
        let mut warnings = Vec::new();
        let others = self
            .parameters
            .mzml_paths
            .iter()
            .filter(|path| !matches!(FileFormat::detect(path), FileFormat::TDF))
            .count();
        if others > 0 {
            warnings.push(format!(
                "bruker_config.denoise only applies to Bruker TDF input; ignoring it for {others} other input file(s)"
            ));
        }
        if !self.requires_ms1() {
            warnings.push(
                "bruker_config.denoise denoises MS1 frames, which are only read for LFQ; it has no effect without `quant.lfq`".into(),
            );
        }
        warnings
    }

    /// The m/z window of LFQ in each file, with a warning for each file whose
    /// MS1 peaks lie mostly outside it. The warning changes no result.
    fn lfq_windows(
        &self,
        features: &[Feature],
        ms1: &[ProcessedSpectrum],
        filenames: &[String],
    ) -> Vec<FileWindow> {
        let settings = &self.parameters.quant.lfq_settings;
        let centered = settings.ppm_window == PpmWindow::Centered;
        let errors = sage_core::lfq::ms1_errors(settings, features, ms1, filenames.len());
        let windows = errors
            .iter()
            .map(|error| FileWindow::new(settings, error))
            .collect::<Vec<_>>();
        for (((error, window), name), path) in errors
            .iter()
            .zip(&windows)
            .zip(filenames)
            .zip(&self.parameters.mzml_paths)
        {
            log::debug!(
                "- {name}: MS1 error of {} precursors: median {:+.2} ppm, {:.4} within {} ppm",
                error.precursors,
                error.median,
                error.share_within,
                settings.ppm_tolerance
            );
            if window.is_centered() {
                log::info!(
                    "- {name}: LFQ m/z window centered {:+.1} ppm from the theoretical m/z at m/z 400 \
                     and {:+.1} ppm at 1000 (MS1 error of {} precursors)",
                    window.center(400.0),
                    window.center(1000.0),
                    error.precursors
                );
                continue;
            }
            if centered {
                log::info!(
                    "- {name}: LFQ m/z window not centered, its MS1 error is not clear ({} precursors, \
                     at least 200 needed)",
                    error.precursors
                );
            }
            if error.outside_window() {
                let linear_tdf = matches!(FileFormat::detect(path), FileFormat::TDF)
                    && self.parameters.bruker_config.mz_scale
                        == sage_cloudpath::tdf::BrukerMzScale::Linear;
                let message = ms1_error_message(name, error, settings, linear_tdf);
                log::warn!("{message}");
                self.events.emit(EventKind::Warning {
                    code: "lfq_ms1_error_outside_window".into(),
                    message,
                });
            }
        }
        windows
    }

    pub(super) fn scorer(&self) -> Scorer<'_> {
        Scorer {
            db: &self.database,
            precursor_tol: self.parameters.precursor_tol,
            fragment_tol: self.parameters.fragment_tol,
            min_matched_peaks: self.parameters.min_matched_peaks,
            min_isotope_err: self.parameters.isotope_errors.0,
            max_isotope_err: self.parameters.isotope_errors.1,
            min_precursor_charge: self.parameters.precursor_charge.0,
            max_precursor_charge: self.parameters.precursor_charge.1,
            override_precursor_charge: self.parameters.override_precursor_charge,
            max_fragment_charge: self.parameters.max_fragment_charge,
            chimera: self.parameters.chimera,
            report_psms: self.parameters.report_psms,
            wide_window: self.parameters.wide_window,
            annotate_matches: false,
            mass_shift_ppm: self.parameters.mass_shift_ppm,
            score_type: self.parameters.score_type,
            mass_recalibration: self.mass_recalibration_models(),
        }
    }

    pub fn run(self, parallel: usize) -> anyhow::Result<RunSummary> {
        self.run_with_summary(parallel)
    }

    pub fn run_with_summary(mut self, parallel: usize) -> anyhow::Result<RunSummary> {
        anyhow::ensure!(parallel > 0, "batch size must be greater than zero");
        // A null-control harness build checks its shift before the search, so
        // a bad value cannot cost a finished search.
        if self
            .parameters
            .in_source
            .is_some_and(|settings| settings.rescue())
        {
            super::in_source_rescue::null_shift()?;
        }
        for warning in self.denoise_warnings() {
            log::warn!("{warning}");
        }
        self.cancellation.check()?;
        self.events.check()?;
        //Collect all results into a single container
        let mut outputs = self.batch_files(&self.scorer(), parallel)?;
        self.cancellation.check()?;
        self.events.check()?;

        // Offset placements become ordinary peptide identities before any
        // FDR, quantification, localization, or output step reads them.
        let offset_psms = outputs
            .features
            .iter()
            .filter(|feature| feature.mass_offset.is_some())
            .count();
        let offset_peptidoforms = self
            .database
            .materialize_mass_offsets(&mut outputs.features);
        if !self.database.mass_offsets.is_empty() {
            info!(
                "mass offsets: {} candidate PSMs placed, {} distinct offset peptidoforms",
                offset_psms, offset_peptidoforms
            );
        }
        let scorer = self.scorer();

        // Establish provisional q-values from the search-only Poisson feature,
        // then use confident PSMs for mass-error alignment and property-model
        // training before final FDR fitting.
        outputs.features.par_sort_unstable_by(|left, right| {
            left.poisson
                .total_cmp(&right.poisson)
                .then_with(|| feature_identity_cmp(left, right))
        });
        // Carry repeated-spectrum occurrences over from search-time to final
        // PSM ids so the post-FDR pass can tell same-ID spectra apart.
        let mut spectrum_occurrences = if outputs.repeated_spectrum_psms.is_empty() {
            HashMap::new()
        } else {
            outputs
                .features
                .iter()
                .enumerate()
                .filter_map(|(index, feature)| {
                    outputs
                        .repeated_spectrum_psms
                        .get(&feature.psm_id)
                        .map(|&occurrence| (index + 1, occurrence))
                })
                .collect::<HashMap<_, _>>()
        };
        assign_psm_ids(&mut outputs.features);
        sage_core::ml::qvalue::spectrum_q_value_by(&mut outputs.features, |feature| {
            feature.poisson
        });
        let mass_alignment_files = self.align_mass_errors(&mut outputs.features);
        self.events.emit(EventKind::MassAlignmentCompleted {
            files: self.parameters.mzml_paths.len(),
        });

        let has_ion_mobility = outputs
            .features
            .iter()
            .any(|feature| feature.ims.is_finite() && feature.ims > 0.0);

        let needs_alignment = self.parameters.predict_rt
            || self.parameters.quant.lfq
            || self.parameters.retention_time_alignment.is_some();
        // Unspecified alignment resolves to nonlinear; "linear" restores the pre-Beta 9 fit.
        let alignment_method = self.parameters.retention_time_alignment.unwrap_or_default();
        let alignments = if needs_alignment {
            // Alignment landmarks are observed target PSMs passing 1% spectrum FDR.
            let alignments = sage_core::ml::retention_alignment::global_alignment_with_method(
                &mut outputs.features,
                self.parameters.mzml_paths.len(),
                alignment_method,
            );
            self.events.emit(EventKind::RetentionAlignmentCompleted {
                method: format!("{alignment_method:?}").to_lowercase(),
                files: self.parameters.mzml_paths.len(),
            });
            Some(alignments)
        } else {
            None
        };

        let retention_time_model_fitted = if self.parameters.predict_rt {
            if sage_core::ml::retention_model::predict(
                &self.database,
                &mut outputs.features,
                &self.parameters.retention_time_model,
            )
            .is_some()
            {
                self.events.emit(EventKind::RtModelFitted);
                true
            } else {
                self.events.emit(EventKind::RtModelSkipped {
                    reason: "insufficient high-confidence observations or poor model fit".into(),
                });
                false
            }
        } else {
            self.events.emit(EventKind::RtModelSkipped {
                reason: "retention-time prediction disabled".into(),
            });
            false
        };
        let ion_mobility_model_fitted =
            if has_ion_mobility && self.parameters.ion_mobility_model.enabled {
                if sage_core::ml::mobility_model::predict(
                    &self.database,
                    &mut outputs.features,
                    &self.parameters.ion_mobility_model,
                )
                .is_some()
                {
                    self.events.emit(EventKind::MobilityModelFitted);
                    true
                } else {
                    self.events.emit(EventKind::MobilityModelSkipped {
                        reason: "ion mobility unavailable or model fitting failed".into(),
                    });
                    false
                }
            } else if !self.parameters.ion_mobility_model.enabled {
                self.events.emit(EventKind::MobilityModelSkipped {
                    reason: "ion-mobility prediction disabled".into(),
                });
                false
            } else {
                self.events.emit(EventKind::MobilityModelSkipped {
                    reason: "no ion-mobility observations present".into(),
                });
                false
            };

        let q_spectrum = self.spectrum_fdr(&mut outputs.features);
        self.events.emit(EventKind::LdaScoringCompleted);
        let q_peptide = sage_core::fdr::picked_peptide(&self.database, &mut outputs.features);
        // Variant peptides (`database.variant_fasta`): a class-specific q-value
        // beside the global ones, and no part in protein inference.
        let variant_classes = self
            .database_parameters
            .variant_fasta
            .as_ref()
            .and(self.protein_classes.as_ref());
        let variants = variant_classes.map(|classes| {
            sage_core::variant::variant_q_values(&self.database, &outputs.features, classes)
        });
        let infer_proteins = |features: &mut [sage_core::scoring::Feature]| {
            // Protein FDR is based exclusively on proteotypic (unique, non-shared) peptides. Shared peptides
            // are reported with protein FDR = 1.0
            let q_protein = sage_core::fdr::picked_protein(&self.database, features);
            // Conducts "IDPicker-based protein grouping at 1% peptide FDR"
            sage_core::protein_grouping::generate_protein_groups(
                &self.database,
                features,
                self.parameters.protein_grouping,
                Some(self.parameters.protein_grouping_peptide_fdr),
            );
            // Uses the "Picked Group FDR" approach to compute protein group FDR for the IDPicker groups,
            // including rescued subset grouping (rsG). Shared peptides (between different groups)
            // are reported with protein group FDR = 1.0
            let q_protein_group = sage_core::fdr::picked_protein_group(&self.database, features);
            (q_protein, q_protein_group)
        };
        let (q_protein, q_protein_group) = match variant_classes {
            Some(classes) => sage_core::variant::infer_proteins_without_variants(
                &self.database,
                classes,
                &mut outputs.features,
                infer_proteins,
            ),
            None => infer_proteins(&mut outputs.features),
        };
        // Test hook: confident PSMs a whole-run test needs and a one-spectrum
        // fixture cannot reach by FDR. Compiled into test builds only.
        #[cfg(test)]
        outputs.features.extend(
            super::in_source_rescue::INJECT_PSMS
                .with(|cell| cell.take())
                .into_iter()
                .map(|mut feature| {
                    if let Some(alignments) = &alignments {
                        feature.aligned_rt = alignments[feature.file_id].transform(feature.rt);
                    }
                    feature
                }),
        );
        self.events.emit(EventKind::FdrCompleted {
            psms: q_spectrum,
            peptides: q_peptide,
            proteins: q_protein,
            protein_groups: q_protein_group,
        });
        self.cancellation.check()?;

        let postprocess = self.postprocess_features(
            &scorer,
            &mut outputs.features,
            &spectrum_occurrences,
            parallel,
        )?;
        self.cancellation.check()?;
        self.events.check()?;
        if self.parameters.annotate_matches {
            self.events.emit(EventKind::FragmentAnnotationCompleted {
                psms: postprocess.annotated_psms,
                fragments: postprocess.annotated_fragments,
            });
        }
        let localized_psms = if self.parameters.ptm_localization.enabled {
            self.events.emit(EventKind::PtmLocalizationCompleted {
                psms: postprocess.localized_psms,
            });
            postprocess.localized_psms
        } else {
            0
        };

        let filenames = self
            .parameters
            .mzml_paths
            .iter()
            .map(|url| {
                sage_cloudpath::filename(url)
                    .unwrap_or_else(|| url.as_str())
                    .to_string()
            })
            .collect::<Vec<_>>();

        let library_entries = spectral_library::build_entries(
            &outputs.features,
            &self.database,
            &filenames,
            &postprocess.library_selections,
            &self.parameters.spectral_library,
        )
        .map_err(anyhow::Error::msg)?;
        let library_transitions = library_entries
            .iter()
            .map(|entry| entry.fragments.len())
            .sum::<usize>();

        // The in-source rescue pass writes its rows on the aligned scale too.
        let rescue_alignments = self
            .parameters
            .in_source
            .is_some_and(|settings| settings.rescue())
            .then(|| alignments.clone())
            .flatten();
        let areas = alignments.and_then(|alignments| {
            if self.parameters.quant.lfq {
                log::trace!("performing LFQ");
                let windows = self.lfq_windows(&outputs.features, &outputs.ms1, &filenames);
                let mut areas = sage_core::lfq::build_feature_map(
                    self.parameters.quant.lfq_settings,
                    self.parameters.precursor_charge,
                    &outputs.features,
                    &self.database,
                )
                .quantify_in(&self.database, &outputs.ms1, &alignments, &windows);

                let q_precursor = sage_core::fdr::picked_precursor(&mut areas);
                self.events.emit(EventKind::QuantificationCompleted {
                    kind: "lfq".into(),
                    features: areas.len(),
                });

                log::info!("discovered {} target MS1 peaks at 5% FDR", q_precursor);
                let q_extraction = sage_core::fdr::extraction_q_values(&mut areas);
                log::info!(
                    "{} target LFQ precursor/file rows pass 1% extraction FDR",
                    q_extraction
                );
                Some(areas)
            } else {
                None
            }
        });

        // Contaminants: how much of the confident output came from the
        // contaminant FASTA, for the run and per acquisition file. Counts
        // only confident target PSMs, so decoys are never split by class.
        let contaminants = self.contaminant_stats(&outputs.features, &filenames);
        if let Some(stats) = &contaminants {
            log::info!(
                "contaminants: {} of {} confident PSMs ({:.2}%) from {} proteins",
                stats.contaminant_psms,
                stats.confident_psms,
                stats.contaminant_psm_pct,
                stats.proteins
            );
        }

        // Entrapment: the discoveries of a proteome that cannot be in the
        // sample are all false, so they estimate the false discovery
        // proportion of this run.
        let entrapment = self.entrapment_stats(&outputs.features);
        if let Some(stats) = &entrapment {
            log::info!(
                "entrapment: {} of {} confident peptides are entrapment, estimated FDP {} ({})",
                stats.peptides.entrapment_discoveries,
                stats.peptides.entrapment_discoveries + stats.peptides.target_discoveries,
                stats
                    .peptides
                    .estimated_fdp
                    .map(|fdp| format!("{:.3}%", 100.0 * fdp))
                    .unwrap_or_else(|| "undefined".into()),
                stats.method
            );
        }

        // In-source fragmentation and neutral-loss annotation: a side table
        // keyed by PSM, read by the writers. It needs the q-values and, where
        // quantification ran, the peaks: a product and its parent are judged
        // on their apexes wherever both were quantified in the file, and on
        // PSM retention times otherwise. It changes no feature.
        let mut in_source = self.parameters.in_source.as_ref().map(|settings| {
            let apexes = areas
                .as_ref()
                .map(sage_core::in_source::PeakApexes::from_areas);
            let annotations = sage_core::in_source::annotate(
                &outputs.features,
                &self.database,
                settings,
                apexes,
            );
            log::info!(
                "flagged {} PSMs as in-source products",
                annotations.flagged_psms()
            );
            for mode in annotations.run_modes() {
                log::info!(
                    "  {} mode ({}): {} of {} candidate pairs co-elute, {:.1} expected by chance, {} PSMs flagged",
                    mode.mode,
                    mode.unit,
                    mode.totals.coeluting_pairs,
                    mode.totals.candidate_pairs,
                    mode.totals.expected_by_chance,
                    mode.totals.flagged_psms
                );
                for placement in &mode.placements {
                    log::info!(
                        "    {}: {} of {} co-elute, {:.1} expected by chance, {} PSMs flagged",
                        placement.placement,
                        placement.coeluting_pairs,
                        placement.candidate_pairs,
                        placement.expected_by_chance,
                        placement.flagged_psms
                    );
                }
            }
            annotations
        });

        // Quantification is the last reader of the retained MS1 spectra, so
        // free them here instead of at the end of the run. They are the
        // largest thing a search still holds once the peaks have been
        // integrated, and they were held across serialization and upload of
        // every output. The peak does not move, because it is inside
        // quantification itself; what changes is that the write phase starts
        // with that memory gone. On five PXD028735 files, resident memory at
        // the start of the write phase falls from 4.76 to 4.22 GiB.
        outputs.ms1 = Vec::new();

        if !outputs.quant.is_empty() {
            self.events.emit(EventKind::QuantificationCompleted {
                kind: "tmt".into(),
                features: outputs.quant.len(),
            });
        }
        let lfq_features = areas.as_ref().map(|areas| areas.len()).unwrap_or_default();
        let tmt_features = outputs.quant.len();
        let tmt_channels = match &self.parameters.quant.tmt {
            Some(isobaric) if !outputs.quant.is_empty() => {
                sage_core::tmt::summarize_channels(&outputs.quant, &isobaric.headers())
            }
            _ => Vec::new(),
        };
        self.cancellation.check()?;
        self.events.check()?;

        log::info!(
            "discovered {} target peptide-spectrum matches at 1% FDR",
            q_spectrum
        );
        log::info!("discovered {} target peptides at 1% FDR", q_peptide);
        log::info!(
            "discovered {} target proteins (supported by proteotypic peptides only) at 1% FDR",
            q_protein
        );
        log::info!(
            "discovered {} target protein groups (supported by proteotypic peptides only) at 1% FDR",
            q_protein_group
        );
        let recommended_tolerances = ToleranceRecommendation::from_features(&outputs.features);
        log::info!("{}", recommended_tolerances.log_line());
        log::trace!("writing outputs");

        // The in-source rescue pass runs after every calculation its PSMs must
        // stay out of: spectrum, peptide and protein FDR, protein inference
        // and quantification. Its rows are written to `results.sage.parquet`
        // only, after the search's own.
        let rescue_settings = self
            .parameters
            .in_source
            .filter(|settings| settings.rescue());
        // All or nothing: when the pass fails on any file, the main results are
        // written exactly as a run without it writes them, the failure is
        // recorded in run-summary.json, and the run then exits with an error.
        let (rescued_features, in_source_rescue, rescue_error) =
            match (rescue_settings, in_source.as_mut()) {
                (Some(settings), Some(annotations)) => {
                    let outcome = self.in_source_rescue(
                        &outputs.features,
                        &settings,
                        annotations,
                        rescue_alignments.as_deref(),
                        &spectrum_occurrences,
                    )?;
                    spectrum_occurrences.extend(outcome.occurrences);
                    let stats = outcome.error.is_none().then_some(outcome.stats);
                    (outcome.features, stats, outcome.error)
                }
                _ => (Vec::new(), None, None),
            };
        let rescue_written = in_source_rescue.is_some();

        let output_psm_q_value = self.parameters.output_filter.psm_q_value;
        let output_features = outputs
            .features
            .iter()
            .chain(rescued_features.iter())
            .filter(|feature| passes_output_filter(feature, output_psm_q_value))
            .collect::<Vec<_>>();
        log::info!(
            "writing {} of {} PSMs at spectrum q-value <= {}",
            output_features.len(),
            outputs.features.len() + rescued_features.len(),
            output_psm_q_value
        );

        let provenance = crate::provenance::Provenance::collect(
            &self.parameters,
            &self.database_parameters,
            &self.database,
        );
        self.parquet_provenance = provenance.parquet_metadata();

        let bytes = sage_cloudpath::parquet::serialize_features_with_variants(
            &output_features,
            &outputs.quant,
            &spectrum_occurrences,
            &filenames,
            &self.database,
            output_psm_q_value,
            &self.parquet_provenance,
            self.parameters.immonium.as_ref(),
            self.parameters
                .ptm_localization
                .enabled
                .then_some(self.parameters.ptm_localization.localization_q_value),
            in_source.as_ref(),
            self.protein_classes.as_ref(),
            rescue_written,
            variants.as_ref().map(|(q_values, _, _)| q_values),
        )?;

        let path = self.make_path("results.sage.parquet");
        sage_cloudpath::write_bytes_sync(&path, bytes)?;
        self.parameters.output_paths.push(path);

        let digestion = self.digestion_stats(&outputs.features, &filenames);
        let composition = self.composition_stats(&outputs.features, &filenames);
        let chromatography =
            self.chromatography_stats(&outputs.features, &filenames, areas.as_ref());
        let polymers = self.polymer_stats(&filenames);
        let diagnostic_ions = self.diagnostic_ion_stats(&filenames);
        if let Some(path) = self.write_diagnostic_ions(&filenames)? {
            self.parameters.output_paths.push(path);
        }
        let path = self.write_digestion(&digestion)?;
        self.parameters.output_paths.push(path);
        let path = self.write_composition(&composition)?;
        self.parameters.output_paths.push(path);
        let path = self.write_chromatography(&chromatography)?;
        self.parameters.output_paths.push(path);
        let modifications = self.modification_occupancy_stats(&outputs.features, &filenames);
        if let Some(path) = self.write_modification_occupancy(modifications.as_ref())? {
            self.parameters.output_paths.push(path);
        }
        // Last, so it can repeat the headline number of every QC pass above.
        let identification = self.identification_stats(&outputs.features, &filenames);
        for path in self.write_qc_tables(&qc::QcSources {
            identification: &identification,
            digestion: &digestion,
            polymers: &polymers,
            composition: &composition,
            chromatography: &chromatography,
            modifications: modifications.as_ref(),
            contaminants: contaminants.as_ref(),
            in_source: in_source.as_ref(),
        })? {
            self.parameters.output_paths.push(path);
        }

        if self.parameters.annotate_matches {
            let bytes = sage_cloudpath::parquet::serialize_matched_fragments(
                &output_features,
                output_psm_q_value,
                &self.parquet_provenance,
            )?;
            let path = self.make_path("matched_fragments.sage.parquet");
            sage_cloudpath::write_bytes_sync(&path, bytes)?;
            self.parameters.output_paths.push(path);
        }

        if self
            .parameters
            .spectral_library
            .writes(SpectralLibraryFormat::SageParquet)
        {
            let bytes = sage_cloudpath::parquet::serialize_spectral_library(
                &library_entries,
                &self.parameters.spectral_library,
                &self.parquet_provenance,
            )?;
            let path = self.make_path("spectral_library.sage.parquet");
            sage_cloudpath::write_bytes_sync(&path, bytes)?;
            self.parameters.output_paths.push(path);
        }
        if self
            .parameters
            .spectral_library
            .writes(SpectralLibraryFormat::MzSpecLib)
        {
            let bytes = spectral_library::serialize_mzspeclib(
                &library_entries,
                self.parameters.version.as_str(),
                self.parameters.spectral_library.strategy,
            );
            let path = self.make_path("spectral_library.mzspeclib.txt");
            sage_cloudpath::write_bytes_sync(&path, bytes)?;
            self.parameters.output_paths.push(path);
        }
        if self.parameters.spectral_library.enabled {
            self.events.emit(EventKind::SpectralLibraryCompleted {
                entries: library_entries.len(),
                transitions: library_transitions,
                formats: self.parameters.spectral_library.formats.len(),
            });
        }

        if let Some(areas) = &areas {
            let bytes = sage_cloudpath::parquet::serialize_lfq(
                areas,
                &filenames,
                &self.database,
                &self.parquet_provenance,
                if self.parameters.quant.lfq_settings.recenter_on_apex {
                    "elution_apex"
                } else {
                    "identification_rt"
                },
                in_source.as_ref(),
            )?;

            let path = self.make_path("lfq.parquet");
            sage_cloudpath::write_bytes_sync(&path, bytes)?;
            self.parameters.output_paths.push(path);
        }

        // PTM site reports follow the selected main output format. Site-level
        // FDR is estimated once, on the final site set, after every PSM and
        // localization filter has been applied to targets and decoys alike.
        let localization_declines = self.localization_declines(&outputs.features);
        if localization_declines != artifacts::LocalizationDeclines::default() {
            // Neither number is visible in any site report: the rows are simply
            // absent, so a user counting sites per PSM sees the shortfall with
            // no reason given.
            log::info!(
                "- localizations not in the site reports: {} where an impossible-site decoy arrangement won, {} above localization_q_value",
                localization_declines.decoy_arrangement_wins,
                localization_declines.below_localization_q_value
            );
        }
        let mut site_stats = SiteFdrRunStats::default();
        if self.parameters.ptm_localization.enabled {
            let site_rows = self.collect_site_rows(&outputs.features, &filenames);
            let protein_sites = artifacts::aggregate_protein_sites(&site_rows);
            site_stats = SiteFdrRunStats::from_sites(&protein_sites);
            log::info!(
                "discovered {} target protein sites at 1% site FDR ({} target and {} decoy sites competed)",
                site_stats.protein_sites_at_one_percent_fdr,
                site_stats.target_protein_sites,
                site_stats.decoy_protein_sites,
            );
            self.parameters
                .output_paths
                .push(self.write_ptm_sites(&site_rows, &protein_sites)?);
            self.parameters
                .output_paths
                .push(self.write_protein_sites(&protein_sites)?);
            self.parameters
                .output_paths
                .extend(self.write_ptm_library(&site_rows)?);
        }

        // Write percolator input file if requested
        if self.parameters.write_pin {
            self.parameters
                .output_paths
                .push(self.write_pin(&outputs.features, &filenames)?);
        }

        // Write an html report if requested
        if self.parameters.write_report {
            self.parameters.output_paths.push(self.write_report(
                &outputs.features,
                areas,
                &filenames,
            )?);
        }

        let path = self.make_path("results.json");
        if !self.events.is_enabled() {
            println!("{}", serde_json::to_string_pretty(&self.parameters)?);
        }

        let bytes = serde_json::to_vec_pretty(&self.parameters)?;
        sage_cloudpath::write_bytes_sync(&path, bytes)?;
        self.parameters.output_paths.push(path);

        let run_time = (Instant::now() - self.start).as_secs();
        info!("finished in {}s", run_time);
        let peak_rss_bytes = crate::memory::peak_rss_bytes();
        match peak_rss_bytes {
            Some(bytes) => info!(
                "peak memory (RSS): {:.2} GiB",
                bytes as f64 / (1024.0 * 1024.0 * 1024.0)
            ),
            None => info!("peak memory (RSS): unavailable on this platform"),
        }
        info!("cite: \"Sage: An Open-Source Tool for Fast Proteomics Searching and Quantification at Scale\" https://doi.org/10.1021/acs.jproteome.3c00486");

        let summary_path = self.make_path("run-summary.json");
        let mut output_paths = self
            .parameters
            .output_paths
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>();
        output_paths.push(summary_path.to_string());
        let mut input_stats = InputRunStats::default();
        for path in &self.parameters.mzml_paths {
            let path = path.path().trim_end_matches('/').to_ascii_lowercase();
            if path.ends_with(".raw") {
                input_stats.thermo_raw_files += 1;
            } else if path.ends_with(".mzml") || path.ends_with(".mzml.gz") {
                input_stats.mzml_files += 1;
            } else {
                input_stats.other_files += 1;
            }
        }
        let mut input_identities = self
            .parameters
            .mzml_paths
            .iter()
            .map(InputIdentity::from_url)
            .collect::<Vec<_>>();
        for path in std::iter::once(self.database_parameters.fasta.as_str())
            .filter(|path| !path.is_empty())
            .chain(self.database_parameters.peptides.as_deref())
            .chain(self.database_parameters.custom_cleavage_sites.as_deref())
            .chain(
                self.database_parameters
                    .ptm_library
                    .as_ref()
                    .map(|settings| settings.path.as_str()),
            )
        {
            input_identities.push(InputIdentity::from_url(&sage_cloudpath::to_url(path)?));
        }
        let mut summary = RunSummary {
            // 10 adds the `findings` block; without findings the summary is
            // the version 9 summary it always was.
            schema_version: if self.parameters.findings { 10 } else { 9 },
            recommended_tolerances,
            warnings: self.events.warnings(),
            provenance: RunProvenance {
                software_version: self.parameters.version.clone(),
                mzmlb_enabled: cfg!(feature = "mzmlb"),
                input_identity_mode: "path_size_mtime".into(),
                inputs: input_identities,
                metadata: Some(provenance),
            },
            runtime_secs: run_time,
            files: self.parameters.mzml_paths.len(),
            peptides_in_database: self.database.peptides.len(),
            fragments_in_database: self.database.fragments.len(),
            psms_at_one_percent_fdr: q_spectrum,
            peptides_at_one_percent_fdr: q_peptide,
            proteins_at_one_percent_fdr: q_protein,
            protein_groups_at_one_percent_fdr: q_protein_group,
            ptm_localization: PtmLocalizationRunStats {
                enabled: self.parameters.ptm_localization.enabled,
                localized_psms,
                psm_q_value: self.parameters.ptm_localization.psm_q_value,
                localization_q_value: self.parameters.ptm_localization.localization_q_value,
                min_separating_margin: self.parameters.ptm_localization.min_separating_margin,
                target_protein_sites: site_stats.target_protein_sites,
                decoy_protein_sites: site_stats.decoy_protein_sites,
                protein_sites_at_one_percent_fdr: site_stats.protein_sites_at_one_percent_fdr,
                decoy_arrangement_wins: localization_declines.decoy_arrangement_wins,
                below_localization_q_value: localization_declines.below_localization_q_value,
            },
            models: ModelRunStats {
                mass_alignment_applied: mass_alignment_files
                    .iter()
                    .any(|file| file.precursor.is_some() || file.fragment.is_some()),
                mass_alignment_files,
                mass_recalibration: self.mass_recalibration_enabled().then(|| {
                    MassRecalibrationRunStats {
                        mode: self.parameters.mass_recalibration.as_str().into(),
                        files: self.mass_recalibration_stats(),
                    }
                }),
                retention_time_prediction_enabled: self.parameters.predict_rt,
                retention_time_model_fitted,
                retention_time_features: format!(
                    "{:?}",
                    self.parameters.retention_time_model.features
                )
                .to_lowercase(),
                retention_time_alignment: needs_alignment
                    .then(|| format!("{alignment_method:?}").to_lowercase()),
                ion_mobility_observed: has_ion_mobility,
                ion_mobility_model_enabled: self.parameters.ion_mobility_model.enabled,
                ion_mobility_model_fitted,
                ion_mobility_features: format!("{:?}", self.parameters.ion_mobility_model.features)
                    .to_lowercase(),
                ion_mobility_scale: self.bruker_mobility_scale(),
            },
            quantification: QuantificationRunStats {
                lfq_enabled: self.parameters.quant.lfq,
                lfq_features,
                tmt: self
                    .parameters
                    .quant
                    .tmt
                    .as_ref()
                    .map(|tmt| format!("{tmt:?}").to_lowercase()),
                tmt_features,
                tmt_channels,
                ms1_label_channels: self.database.label_channels.len(),
                ms1_label_reference: self.database.label_reference.as_deref().map(str::to_owned),
            },
            execution: ExecutionRunStats {
                batch_size: self.parameters.batch_size,
                parallelism: parallel,
                rayon_threads: rayon::current_num_threads(),
                max_memory_gb: self.parameters.max_memory_gb,
            },
            inputs: input_stats,
            contaminants,
            entrapment,
            variants: self.variant_stats(variants.as_ref()),
            in_source: in_source.as_ref().map(|annotations| InSourceRunStats {
                rt_tolerance: self
                    .parameters
                    .in_source
                    .as_ref()
                    .and_then(|settings| settings.rt_tolerance),
                flagged_psms: annotations.flagged_psms(),
                modes: annotations.run_modes(),
                files: annotations.files().to_vec(),
                rescue: in_source_rescue.clone(),
                rescue_error: rescue_error.clone(),
            }),
            modifications: ModificationRunStats {
                static_definitions: self.database_parameters.static_mods.len(),
                variable_definitions: self
                    .database_parameters
                    .variable_mods
                    .values()
                    .map(Vec::len)
                    .sum(),
                max_variable_mods: self.database_parameters.max_variable_mods,
                max_total_variable_mods: self.database_parameters.max_total_variable_mods,
                max_combinations: self.database_parameters.max_combinations,
                ptm_library_sites: self
                    .database_parameters
                    .loaded_ptm_library
                    .as_deref()
                    .map_or(0, |library| library.len()),
                mass_offset_definitions: self.database.mass_offsets.len(),
                mass_offset_psms: offset_psms,
                mass_offset_peptidoforms: offset_peptidoforms,
                label_channels: self.database.label_channels.len(),
                labeled_peptides: self
                    .database
                    .peptides
                    .iter()
                    .filter(|peptide| !peptide.decoy && peptide.label_channel().is_some())
                    .count(),
            },
            spectral_library: SpectralLibraryRunStats {
                enabled: self.parameters.spectral_library.enabled,
                entries: library_entries.len(),
                transitions: library_transitions,
                strategy: match self.parameters.spectral_library.strategy {
                    SpectralLibraryStrategy::BestPsm => "best_psm".into(),
                    SpectralLibraryStrategy::Consensus => "consensus".into(),
                },
                psm_q_value: self.parameters.spectral_library.psm_q_value,
                peptide_q_value: self.parameters.spectral_library.peptide_q_value,
                formats: self
                    .parameters
                    .spectral_library
                    .formats
                    .iter()
                    .map(|format| match format {
                        SpectralLibraryFormat::SageParquet => "sage_parquet".into(),
                        SpectralLibraryFormat::MzSpecLib => "mzspeclib".into(),
                    })
                    .collect(),
            },
            qc: super::qc::QcRunStats {
                digestion,
                polymers,
                diagnostic_ions,
                composition: composition.run_stats(),
                chromatography,
                modifications,
                acquisition: self.acquisition_stats(&filenames),
            },
            output_paths,
            peak_rss_bytes,
            findings: None,
            excluded_ms1_scans: self.excluded_ms1_stats(&filenames),
        };
        if self.parameters.findings {
            self.cancellation.check()?;
            // The search is done and its outputs are written: a failure to
            // judge it is logged, and the run writes the version 9 summary
            // as with findings off, rather than failing.
            match self.write_findings(&summary) {
                Ok((path, block)) => {
                    // Listed before run-summary.json, which stays last.
                    let last = summary.output_paths.len().saturating_sub(1);
                    summary.output_paths.insert(last, path.to_string());
                    summary.findings = Some(block);
                    self.parameters.output_paths.push(path);
                }
                Err(error) => {
                    log::warn!("findings were not written: {error:#}");
                    summary.schema_version = 9;
                }
            }
        }
        self.cancellation.check()?;
        self.events.check()?;
        sage_cloudpath::write_bytes_sync(&summary_path, serde_json::to_vec_pretty(&summary)?)?;
        self.parameters.output_paths.push(summary_path);

        for path in &self.parameters.output_paths {
            self.events.emit(EventKind::OutputWritten {
                path: path.to_string(),
            });
        }

        // A failed rescue pass fails the job: the caller reports JobFailed,
        // so JobCompleted is never sent first.
        if let Some(error) = rescue_error {
            anyhow::bail!(
                "{error}. The main results were written in full without rescue rows; run-summary.json records the failure"
            );
        }
        self.events.emit(EventKind::JobCompleted {
            runtime_secs: run_time,
            outputs: summary.output_paths.len(),
        });
        self.events.check()?;
        Ok(summary)
    }

    /// Judge the finished run and write `findings.json`. The checks read the
    /// summary as it will be written and the files this run wrote, through
    /// the same reader as `sage diagnose`, so both reach the same findings.
    fn write_findings(
        &self,
        summary: &RunSummary,
    ) -> anyhow::Result<(url::Url, crate::findings::FindingsSummary)> {
        let written = serde_json::from_slice(&serde_json::to_vec(summary)?)?;
        let sources = crate::findings::sources_from(written, &|name| {
            let path = self.make_path(name);
            if !self.parameters.output_paths.contains(&path) {
                return None;
            }
            // A local file by its path, so large tables are streamed.
            match path.to_file_path() {
                Ok(local) if path.scheme() == "file" => Some(local.to_string_lossy().into_owned()),
                _ => Some(path.to_string()),
            }
        });
        let findings = crate::findings::diagnose(&sources, &self.parameters.version);
        let block = findings.summary();
        info!(
            "findings: {} error, {} warning, {} info (findings.json)",
            block.error, block.warning, block.info
        );
        let path = self.make_path(crate::findings::FINDINGS_FILE);
        sage_cloudpath::write_bytes_sync(&path, serde_json::to_vec_pretty(&findings)?)?;
        Ok((path, block))
    }

    /// What the entrapment proteins say about this run's false discovery
    /// rate. `None` when no entrapment FASTA was searched. Counts are the
    /// run's confident target discoveries at each level; decoys take no part,
    /// as they are not split by class.
    fn entrapment_stats(
        &self,
        features: &[sage_core::scoring::Feature],
    ) -> Option<super::summary::EntrapmentRunStats> {
        use sage_core::entrapment::{database_ratio, EntrapmentEstimate, METHOD};
        let path = self.database_parameters.entrapment_fasta.clone()?;
        let classes = self.protein_classes.as_ref()?;

        // Database sizes, which give the ratio `r`. A peptide a sample
        // protein also explains is an original target, which is how the
        // method's own foreign-proteome databases are built.
        let mut entrapment_peptides = 0usize;
        let mut target_peptides = 0usize;
        let mut shared_peptides = 0usize;
        for peptide in self.database.peptides.iter().filter(|p| !p.decoy) {
            let entrapment_proteins = peptide
                .proteins
                .iter()
                .filter(|protein| classes.is_entrapment_protein(protein))
                .count();
            if entrapment_proteins == peptide.proteins.len() && entrapment_proteins > 0 {
                entrapment_peptides += 1;
            } else {
                target_peptides += 1;
                shared_peptides += usize::from(entrapment_proteins > 0);
            }
        }
        let peptide_ratio = database_ratio(target_peptides, entrapment_peptides);
        // Variant peptides are original targets at the peptide level; at the
        // protein level only `fasta` proteins are, since variant PSMs take no
        // part in protein inference and a variant protein is never reported.
        let protein_ratio =
            database_ratio(classes.sample_proteins(), classes.entrapment_proteins());

        // Confident discoveries of each level, split by class.
        let mut psms = (0usize, 0usize);
        let mut peptides: std::collections::HashSet<(sage_core::database::PeptideIx, bool)> =
            std::collections::HashSet::default();
        let mut proteins: std::collections::HashSet<(std::sync::Arc<str>, bool)> =
            std::collections::HashSet::default();
        for feature in features {
            if feature.label != 1 {
                continue;
            }
            let peptide = &self.database[feature.peptide_idx];
            let entrapment = classes.is_entrapment(peptide.proteins.iter());
            if feature.spectrum_q <= CONTAMINANT_Q_VALUE && feature.peptide_q <= CONTAMINANT_Q_VALUE
            {
                match entrapment {
                    true => psms.1 += 1,
                    false => psms.0 += 1,
                }
            }
            if feature.peptide_q <= CONTAMINANT_Q_VALUE {
                peptides.insert((feature.peptide_idx, entrapment));
            }
            if feature.protein_q <= CONTAMINANT_Q_VALUE {
                for protein in peptide.proteins.iter() {
                    proteins.insert((protein.clone(), classes.is_entrapment_protein(protein)));
                }
            }
        }
        fn split<K: std::hash::Hash + Eq>(
            set: &std::collections::HashSet<(K, bool)>,
        ) -> (usize, usize) {
            set.iter().fold(
                (0usize, 0usize),
                |(target, entrapment), (_, is_entrapment)| match is_entrapment {
                    true => (target, entrapment + 1),
                    false => (target + 1, entrapment),
                },
            )
        }
        let peptide_counts = split(&peptides);
        let protein_counts = split(&proteins);

        Some(super::summary::EntrapmentRunStats {
            path,
            entrapment_proteins: classes.entrapment_proteins(),
            target_proteins: classes.sample_proteins(),
            entrapment_peptides,
            target_peptides,
            shared_peptides,
            method: METHOD.into(),
            psms: EntrapmentEstimate::combined(psms.0, psms.1, peptide_ratio),
            peptides: EntrapmentEstimate::combined(
                peptide_counts.0,
                peptide_counts.1,
                peptide_ratio,
            ),
            proteins: EntrapmentEstimate::combined(
                protein_counts.0,
                protein_counts.1,
                protein_ratio,
            ),
        })
    }

    /// The variant proteins of this run and the class counts of their
    /// peptides. `None` when no variant FASTA was searched.
    fn variant_stats(
        &self,
        variants: Option<&(
            sage_core::variant::VariantQValues,
            sage_core::variant::VariantClassCounts,
            sage_core::variant::VariantClassCounts,
        )>,
    ) -> Option<super::summary::VariantRunStats> {
        let path = self.database_parameters.variant_fasta.clone()?;
        let classes = self.protein_classes.as_ref()?;
        let (_, psms, peptides) = variants?;
        let variant_peptides = self
            .database
            .peptides
            .iter()
            .filter(|peptide| !peptide.decoy && classes.is_variant(peptide.proteins.iter()))
            .count();
        let shared_peptides = classes.variant_shared_peptides();
        Some(super::summary::VariantRunStats {
            path,
            variant_proteins: classes.variant_proteins(),
            variant_peptides,
            shared_peptides,
            unpaired_peptides: sage_core::variant::unpaired_variant_peptides(
                &self.database,
                classes,
            ),
            psms: *psms,
            peptides: *peptides,
        })
    }

    /// How much of the confident output came from the contaminant FASTA.
    /// `None` when none was searched. A PSM counts where it passes the same
    /// cutoffs the run reports at, and only targets are counted: a decoy is a
    /// decoy whatever file its protein came from.
    fn contaminant_stats(
        &self,
        features: &[sage_core::scoring::Feature],
        filenames: &[String],
    ) -> Option<super::summary::ContaminantRunStats> {
        let path = self.database_parameters.contaminant_fasta.clone()?;
        let classes = self.protein_classes.as_ref()?;
        let pct = |contaminants: usize, confident: usize| match confident {
            0 => 0.0,
            total => 100.0 * contaminants as f32 / total as f32,
        };
        let mut per_file = filenames
            .iter()
            .enumerate()
            .map(|(file_id, filename)| super::summary::ContaminantFileStats {
                file_id,
                filename: filename.clone(),
                ..Default::default()
            })
            .collect::<Vec<_>>();
        let mut confident_psms = 0usize;
        let mut contaminant_psms = 0usize;
        for feature in features {
            if feature.label != 1
                || feature.spectrum_q > CONTAMINANT_Q_VALUE
                || feature.peptide_q > CONTAMINANT_Q_VALUE
            {
                continue;
            }
            let peptide = &self.database[feature.peptide_idx];
            let contaminant = classes.is_contaminant(peptide.proteins.iter());
            confident_psms += 1;
            contaminant_psms += usize::from(contaminant);
            if let Some(file) = per_file.get_mut(feature.file_id) {
                file.confident_psms += 1;
                file.contaminant_psms += usize::from(contaminant);
            }
        }
        for file in &mut per_file {
            file.contaminant_psm_pct = pct(file.contaminant_psms, file.confident_psms);
        }
        Some(super::summary::ContaminantRunStats {
            path,
            proteins: classes.contaminant_proteins(),
            peptides: self
                .database
                .peptides
                .iter()
                .filter(|peptide| !peptide.decoy && classes.is_contaminant(peptide.proteins.iter()))
                .count(),
            confident_psms,
            contaminant_psms,
            contaminant_psm_pct: pct(contaminant_psms, confident_psms),
            files: per_file,
        })
    }
}

/// What to tell the user of a file whose MS1 peaks LFQ mostly misses.
fn ms1_error_message(
    name: &str,
    error: &sage_core::lfq::Ms1Error,
    settings: &LfqSettings,
    linear_tdf: bool,
) -> String {
    let mut fix = String::new();
    if linear_tdf {
        fix += "try `bruker_config.mz_scale` \"calibrated\", or ";
    }
    if settings.ppm_window == PpmWindow::Fixed {
        fix += "try `lfq_settings.ppm_window` \"centered\", or ";
    }
    fix += "check the calibration of the file";
    let ppm_tolerance = settings.ppm_tolerance;
    format!(
        "{name}: only {:.0}% of the MS1 peaks of its identified precursors are within \
         `lfq_settings.ppm_tolerance` ({ppm_tolerance} ppm) of the theoretical m/z (median error \
         {:+.1} ppm), so LFQ intensities will be missing or taken from other peaks; {fix}",
        error.share_within * 100.0,
        error.median
    )
}

#[cfg(test)]
#[path = "../../tests/unit/runner/execution.rs"]
mod test;

#[cfg(test)]
#[path = "../../tests/unit/runner/variant.rs"]
mod variant_test;
