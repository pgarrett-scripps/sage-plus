# Findings test fixtures

Trimmed output directories of two real Sage Plus searches (main at 2a4b1b6), used
by `tests/findings_matrix.rs` to test every finding code on outputs a search actually wrote.

- `lumos/`: `B191108_09_Lumos_AB_DE_165_Ec_dualHCD_ETD_1.raw`, an Orbitrap Fusion Lumos dual
  HCD/ETD run of E. coli (PRIDE PXD018176), read directly from `.raw`.
- `tims/`: `LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP1.d`, a timsTOF Ultra 2 DDA-PASEF run of
  the human, yeast and E. coli (HYE) mixture, 5-minute gradient, read directly from `.d`.

`build.py` made them from the full output directories: `run-summary.json`, `results.json`, the QC
and digestion tables as written, and `results.sage.parquet` and `lfq.parquet` cut to the columns
the checks read (every row kept). Local paths were replaced by `/data/`, so the FASTA a run
recorded is not readable here (SP-DB-001 and SP-DB-004 are given what the FASTA would say). A
full output directory and its trimmed copy give the same findings apart from those two checks.
Rebuild them, after a change to what the search writes, with `build.py SOURCE DEST`.

`run-summary.json`, `results.json` and the parquet files match the repository's `.gitignore`
patterns for search outputs; an exception there keeps these committed.
