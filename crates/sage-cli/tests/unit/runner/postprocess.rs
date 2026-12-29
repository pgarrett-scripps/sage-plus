use super::*;

/// The post-FDR pass annotates on the spectra the search kept, without the
/// files, exactly as it does after reading them again, also for spectra that
/// share an ID within a file.
#[test]
fn kept_spectra_annotate_as_a_second_read_does() -> anyhow::Result<()> {
    let workspace = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let root = std::env::temp_dir().join(format!("sage-post-fdr-{}", std::process::id()));
    std::fs::create_dir_all(&root)?;
    let mzml = std::fs::read_to_string(workspace.join("tests/LQSRPAAPPAPGPGQLTLR.mzML"))?;
    // The first file holds its spectrum twice under one ID, so only the
    // occurrence tells the two apart.
    let start = mzml.find("<spectrum ").expect("a spectrum");
    let end = mzml.find("</spectrum>").expect("its end") + "</spectrum>".len();
    let twice = format!("{}{}{}", &mzml[..end], &mzml[start..end], &mzml[end..]);
    let files = [root.join("twice.mzML"), root.join("once.mzML")];
    std::fs::write(&files[0], twice)?;
    std::fs::write(&files[1], &mzml)?;

    let mut config: serde_json::Value =
        serde_json::from_slice(&std::fs::read(workspace.join("tests/config.json"))?)?;
    config["database"]["fasta"] = workspace
        .join("tests/Q99536.fasta")
        .display()
        .to_string()
        .into();
    config["mzml_paths"] = serde_json::json!(files);
    config["output_directory"] = root.display().to_string().into();
    let input: crate::input::Input = serde_json::from_value(config)?;
    let runner = Runner::new(input.build()?, 1)?;
    let scorer = runner.scorer();

    let annotate = |keep: bool| -> anyhow::Result<Vec<_>> {
        let mut results = runner.batch_files(&scorer, 1)?;
        assert_eq!(runner.post_fdr_spectra.lock().unwrap().batches.len(), 2);
        assert!(runner.post_fdr_spectra.lock().unwrap().bytes > 0);
        if keep {
            for file in &files {
                std::fs::remove_file(file)?;
            }
        } else {
            *runner.post_fdr_spectra.lock().unwrap() = Default::default();
        }
        assert_eq!(results.repeated_spectrum_psms.len(), 1);
        let occurrences = results.repeated_spectrum_psms.clone();
        let stats = runner.postprocess_features(&scorer, &mut results.features, &occurrences, 1)?;
        assert_eq!(stats.annotated_psms, 3);
        // Nothing is held once the pass is over.
        assert!(runner.post_fdr_spectra.lock().unwrap().batches.is_empty());
        let mut fragments = results
            .features
            .iter()
            .map(|feature| {
                let fragments = feature.fragments.as_ref().expect("annotated");
                (
                    feature.file_id,
                    occurrences.get(&feature.psm_id).copied().unwrap_or(0),
                    fragments.fragment_ordinals.clone(),
                    fragments.mz_experimental.clone(),
                    fragments.intensities.clone(),
                )
            })
            .collect::<Vec<_>>();
        fragments.sort_by_key(|row| (row.0, row.1));
        Ok(fragments)
    };
    let read_again = annotate(false)?;
    assert!(read_again.iter().all(|row| !row.2.is_empty()));
    assert_eq!(annotate(true)?, read_again);
    std::fs::remove_dir_all(root)?;
    Ok(())
}
