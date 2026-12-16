"""top100.py NULL: write fasta/top100_NULL.fasta, the 100 target proteins with most confident PSMs."""
import collections, json, sys, os
import pyarrow.parquet as pq
W = os.path.dirname(os.path.abspath(__file__)); null = sys.argv[1]
t = pq.read_table(f"{W}/out/{null}/results.sage.parquet", columns=["proteins", "rank", "is_decoy", "spectrum_q"]).to_pydict()
count = collections.Counter()
for prot, rk, d, q in zip(t["proteins"], t["rank"], t["is_decoy"], t["spectrum_q"]):
    if rk == 1 and not d and q <= 0.01:
        for p in prot.split(";"):
            count[p] += 1
top = {p for p, _ in count.most_common(100)}
fasta = json.load(open(f"{W}/cfg/{null}.json"))["database"]["fasta"]
out, keep, n = open(f"{W}/fasta/top100_{null}.fasta", "w"), False, 0
for line in open(fasta):
    if line.startswith(">"):
        keep = line[1:].split()[0] in top; n += keep
    if keep:
        out.write(line)
print(null, "proteins written", n, "of", len(top))
