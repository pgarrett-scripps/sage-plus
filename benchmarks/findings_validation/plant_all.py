"""Write every planted mzML in plant_jobs.tsv, AJS_CPU at a time; skip existing outputs."""
import os, shlex, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
W = os.path.dirname(os.path.abspath(__file__))
jobs = [l.rstrip("\n").split("\t") for l in open(f"{W}/plant_jobs.tsv")]
def one(job):
    src, out, args = job
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return f"{os.path.basename(out)} exists"
    r = subprocess.run([sys.executable, "-I", f"{W}/plant.py", src, out + ".tmp.gz", *shlex.split(args)], capture_output=True, text=True)
    if r.returncode:
        return f"FAIL {os.path.basename(out)}: {r.stderr[-300:]}"
    os.replace(out + ".tmp.gz", out)
    return f"{os.path.basename(out)}: {r.stdout.strip()}"
with ThreadPoolExecutor(int(os.environ.get("AJS_CPU", "4"))) as pool:
    results = list(pool.map(one, jobs))
print("\n".join(results)); sys.exit(any(r.startswith("FAIL") for r in results))
