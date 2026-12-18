"""Build the findings test fixtures from real Sage Plus output directories.

build.py SOURCE_DIR DEST_DIR: copies run-summary.json, results.json, the qc*.tsv and
digestion.tsv tables, and results.sage.parquet / lfq.parquet cut to the columns the findings
checks read (every row kept), zstd-compressed. Home-directory paths are replaced by /data so no
local path is committed. Run with: uv run --no-project --with pyarrow python -I build.py SRC DEST
"""
import os, re, shutil, sys
import pyarrow.parquet as pq

RESULTS = ["filename", "scannr", "peptide", "stripped_peptide", "proteins", "rank", "is_decoy",
           "expmass", "missed_cleavages", "semi_enzymatic", "precursor_ppm",
           "calibrated_precursor_ppm", "rt", "ion_mobility", "spectrum_q", "peptide_q",
           "protein_q", "is_contaminant", "protein_sites"]
LFQ = ["peptide", "stripped_peptide", "proteins", "is_decoy", "filename", "intensity", "apex_rt"]

src, dest = sys.argv[1:3]
os.makedirs(dest, exist_ok=True)
home = re.compile(r"/home/[^/\"]+/")
for name in sorted(os.listdir(src)):
    path = os.path.join(src, name)
    if name in ("run-summary.json", "results.json") or name.endswith(".tsv"):
        text = home.sub("/data/", open(path).read())
        open(os.path.join(dest, name), "w").write(text)
    elif name in ("results.sage.parquet", "lfq.parquet"):
        columns = RESULTS if name.startswith("results") else LFQ
        table = pq.read_table(path, columns=[c for c in columns if c in pq.read_schema(path).names])
        # The provenance metadata records input paths too.
        metadata = {key: home.sub("/data/", value.decode()).encode()
                    for key, value in (table.schema.metadata or {}).items()}
        table = table.replace_schema_metadata(metadata)
        pq.write_table(table, os.path.join(dest, name), compression="zstd", compression_level=19)
