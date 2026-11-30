# snp subsets of one set's beagle for the pca robustness checks
# rand10_r1-3: random 10% of snp records, fixed seeds (ang, meeting)
# gbs18k_r1-3: 18,000 random snps with maf >= 0.05, croft et al. 2024 gbs scale
# norep: snps outside the soft-masked repeats of the assembly
# usage: python f04_subsets.py <set> <ref>
import gzip
import os
import sys

import numpy as np
import pandas as pd

tag, ref = sys.argv[1:3]
out = "pca/%s" % tag
os.makedirs(out, exist_ok=True)
seeds = {"rand10_r1": 11, "rand10_r2": 22, "rand10_r3": 33, "gbs18k_r1": 41, "gbs18k_r2": 42, "gbs18k_r3": 43}

maf = pd.read_csv("gl/%s/%s.mafs.gz" % (tag, tag), sep="\t", usecols=["chromo", "position", "knownEM"])
n = len(maf)
f = maf.knownEM.values
ok = np.flatnonzero((f >= 0.05) & (f <= 0.95))

# soft-masked bases
rep = {}
name, seq = None, []
with open("ref/%s.fa" % ref, "rb") as fh:
    for line in fh:
        if line.startswith(b">"):
            if name:
                rep[name] = np.frombuffer(b"".join(seq), dtype=np.uint8) >= 97
            name, seq = line[1:].split()[0].decode(), []
        else:
            seq.append(line.rstrip())
    rep[name] = np.frombuffer(b"".join(seq), dtype=np.uint8) >= 97
isrep = np.zeros(n, dtype=bool)
for c, idx in maf.groupby("chromo").indices.items():
    isrep[idx] = rep[c][maf.position.values[idx] - 1]

keep = {}
for v, s in seeds.items():
    rng = np.random.default_rng(s)
    pool = np.arange(n) if v.startswith("rand10") else ok
    k = int(round(0.1 * n)) if v.startswith("rand10") else 18000
    keep[v] = np.sort(rng.choice(pool, size=k, replace=False))
keep["norep"] = np.flatnonzero(~isrep)

flags = {v: np.zeros(n, dtype=bool) for v in keep}
for v in keep:
    flags[v][keep[v]] = True
fhs = {v: gzip.open("%s/%s.beagle.gz" % (out, v), "wt", compresslevel=1) for v in keep}
with gzip.open("gl/%s/%s.beagle.gz" % (tag, tag), "rt") as fh:
    head = fh.readline()
    for h in fhs.values():
        h.write(head)
    for i, line in enumerate(fh):
        for v, h in fhs.items():
            if flags[v][i]:
                h.write(line)
for h in fhs.values():
    h.close()
if not os.path.exists("%s/full.beagle.gz" % out):
    os.symlink(os.path.abspath("gl/%s/%s.beagle.gz" % (tag, tag)), "%s/full.beagle.gz" % out)

rows = [(tag, "full", "", n, n, int(len(ok)))]
for v in keep:
    rows.append((tag, v, seeds.get(v, ""), n, len(keep[v]), int(np.isin(keep[v], ok).sum())))
log = pd.DataFrame(rows, columns=["set", "subset", "seed", "snps_in", "snps_kept", "kept_maf05"])
log.to_csv("%s/subsets.tsv" % out, sep="\t", index=False)
print("%s: %.1f%% of snps in soft-masked repeats" % (tag, 100 * isrep.mean()))
print(log.to_string(index=False))
