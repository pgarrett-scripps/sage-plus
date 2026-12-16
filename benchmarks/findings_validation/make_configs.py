"""Write cfg/<name>.json for every validation search and plants.tsv (which plants which run holds).

Nulls are each dataset's correct configuration (quantification off: no check reads it). Plants
change one thing. usage: make_configs.py [--id001]   (--id001 needs the null results: top-100 FASTAs)
"""
import copy, json, os, sys

H = os.path.expanduser("~")
W = f"{H}/Data/scratch/findings_val_2026_12"
os.makedirs(f"{W}/cfg", exist_ok=True)
SHEN = sorted(f"{H}/Data/PXD003881/mzml/{f}" for f in os.listdir(f"{H}/Data/PXD003881/mzml") if f.endswith(".mzML.gz"))
TIMS = f"{H}/Data/dnoise/data/dda_5min/raw"
tims = lambda c: [f"{TIMS}/LFQ_Ultra2_PASEF_5min_50ng_Condition_{c}_REP{i}.d" for i in range(1, 7)]
ARATH = f"{H}/Data/fasta/arabidopsis_UP000006548_reviewed.fasta"
HUMAN = f"{H}/Data/fasta/uniprotkb_proteome_UP000005640_AND_revi_2025_10_30.fasta"
CONTAM = f"{H}/Repos/sage-plus/assets/contaminants/universal-contaminants.fasta"


def base(path):
    c = json.load(open(path))
    c.pop("output_directory", None)
    c.setdefault("quant", {})
    c["quant"]["lfq"] = False
    c["quant"]["tmt"] = None
    return c


shen = base(f"{H}/Data/PXD003881/configs/sage.json")
shen["database"]["fasta"] = f"{H}/Data/PXD003881/fasta/human_ecoli.fasta"
for key in ("fragment_min_mz", "fragment_max_mz"):  # upstream keys Sage Plus does not take
    shen["database"].pop(key, None)
tims_cfg = base(f"{H}/Data/scratch/findings_2026_12/cfg/tims.json")
orbi = base(f"{H}/Data/scratch/findings_2026_12/cfg/orbitrap.json")
etd = base(f"{H}/Data/etd_benchmark/configs/c2-etd-z.json")
etd["annotate_matches"] = False

configs, plants = {}, []


def add(name, cfg, files, plant="none", check="", unit="run", planted_files=()):
    c = copy.deepcopy(cfg)
    c["mzml_paths"] = files
    configs[name] = c
    plants.append((name, plant, check, unit, ",".join(planted_files)))


# Clean nulls.
add("n-shenA", shen, SHEN[:10]); add("n-shenB", shen, SHEN[10:])
for cond in "ABC":
    add(f"n-tims{cond}", tims_cfg, tims(cond))
add("n-orbi", orbi, orbi["mzml_paths"])
add("n-etd", etd, etd["mzml_paths"], plant="no contaminants searched", check="SP-DB-001")
e = copy.deepcopy(etd); e["database"]["contaminant_fasta"] = CONTAM
add("n-etd-cont", e, etd["mzml_paths"])
argc = copy.deepcopy(shen)
argc["database"]["fasta"] = HUMAN
argc["database"]["enzyme"].update({"cleave_at": "R", "restrict": ""})
add("n-argc", argc, [f"{H}/Data/20250806_ArgC_DDA_HCD-FT_01.mzML"])

# IO plants: five of ten files in each half of the Shen set (planted by plant.py).
# Acquisition starts at 18 min: trunc25 keeps 7 minutes, trunc50 the first 32.
IO = [("trunc25", "--truncate-after 25", "SP-IO-001"), ("trunc50", "--truncate-after 50", "SP-IO-001"),
      ("scale", "--scale 0.001", "SP-IO-001"), ("dead40", "--dead 40 56", "SP-IO-002"),
      ("dead90", "--dead 90 106", "SP-IO-002")]
jobs = []  # (input, output, args)
for half, files in (("A", SHEN[:10]), ("B", SHEN[10:])):
    paths = list(files)
    for i, (tag, args, check) in enumerate(IO):
        out = f"{W}/mzml/io{half}_{tag}_{os.path.basename(files[i])}"
        jobs.append((files[i], out, args)); paths[i] = out
        plants.append((f"p-io{half}", tag, check, "file", os.path.basename(out)))
    add(f"p-io{half}", shen, paths, plant="see file rows", check="")

# Mass plants.
for name, cfg, tol in (("shenA", shen, 3.0), ("timsA", tims_cfg, 5.0), ("orbi", orbi, 3.0)):
    c = copy.deepcopy(cfg); c["precursor_tol"] = {"ppm": [-tol, tol]}
    files = {"shenA": SHEN[:10], "timsA": tims("A"), "orbi": orbi["mzml_paths"]}[name]
    add(f"p-m1-{name}", c, files, plant=f"precursor_tol +-{tol} ppm", check="SP-MASS-001")
shifted = []
for f in SHEN[:10]:
    out = f"{W}/mzml/m2_p10_{os.path.basename(f)}"; jobs.append((f, out, "--precursor-ppm 10")); shifted.append(out)
add("p-m2-shenA", shen, shifted, plant="precursor m/z +10 ppm", check="SP-MASS-002")
shifted = []
for f in orbi["mzml_paths"]:
    out = f"{W}/mzml/m2_m8_{os.path.basename(f)}.gz"; jobs.append((f, out, "--precursor-ppm -8")); shifted.append(out)
add("p-m2-orbi", orbi, shifted, plant="precursor m/z -8 ppm", check="SP-MASS-002")

# Modification plants.
sets = {"shenA": (shen, SHEN[:10]), "timsA": (tims_cfg, tims("A")), "orbi": (orbi, orbi["mzml_paths"])}
for name, (cfg, files) in sets.items():
    c = copy.deepcopy(cfg); c["database"]["static_mods"]["C"] = 71.03711
    add(f"p-mod1-{name}", c, files, plant="C searched as +71.037 (acrylamide)", check="SP-MOD-001", unit="file")
    c = copy.deepcopy(cfg); c["database"]["variable_mods"].pop("M", None)
    add(f"p-mod2-{name}", c, files, plant="M oxidation not searched", check="SP-MOD-002", unit="file")

# Identification-rate routing plants.
for name in ("shenA", "timsA"):
    cfg, files = sets[name]
    c = copy.deepcopy(cfg); c["database"]["fasta"] = ARATH
    add(f"p-id2-{name}-arath", c, files, plant="searched against Arabidopsis", check="SP-ID-002", unit="file")
c = copy.deepcopy(shen); c["database"]["enzyme"].update({"cleave_at": "R", "restrict": "P"})
add("p-id2-shenA-argc", c, SHEN[:10], plant="tryptic data searched as Arg-C", check="SP-ID-002", unit="file")
c = copy.deepcopy(argc); c["database"]["enzyme"].update({"cleave_at": "KR", "restrict": "P"})
add("p-id2-argc-tryp", c, configs["n-argc"]["mzml_paths"], plant="Arg-C data searched as trypsin", check="SP-ID-002", unit="file")

# Few-decoy plants: FASTA cut to the 100 proteins with most PSMs in the null.
if "--id001" in sys.argv:
    for name, null in (("shenA", "n-shenA"), ("timsA", "n-timsA"), ("orbi", "n-orbi")):
        cfg, files = sets[name]
        c = copy.deepcopy(cfg); c["database"]["fasta"] = f"{W}/fasta/top100_{null}.fasta"
        add(f"p-id1-{name}", c, files, plant="FASTA cut to the 100 most-identified proteins", check="SP-ID-001")

for name, c in configs.items():
    json.dump(c, open(f"{W}/cfg/{name}.json", "w"), indent=1)
with open(f"{W}/plants.tsv", "w") as f:
    f.write("run\tplant\tcheck\tunit\tplanted_files\n")
    for row in plants:
        f.write("\t".join(row) + "\n")
with open(f"{W}/plant_jobs.tsv", "w") as f:
    for row in jobs:
        f.write("\t".join(row) + "\n")
print(len(configs), "configs;", len(jobs), "planted mzML")
