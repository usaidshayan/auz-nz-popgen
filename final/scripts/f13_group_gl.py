# gls of one group pulled from its set's beagle, snps variable in the group only (em allele freq, maf >= 0.05)
# writes ngs/<group>.gl.gz (3 cols per fly, no header) + .pos for ngsld, and .glf (log, binary doubles) for ngsf
# usage: python f13_group_gl.py <group> <set> <group list> <set list>
import gzip
import sys

import numpy as np

group, tag, glist, slist = sys.argv[1:5]
sset = [l.strip() for l in open(slist) if l.strip()]
gset = [l.strip() for l in open(glist) if l.strip()]
idx = [sset.index(s) for s in gset]
cols = np.array([[3 + 3 * i, 4 + 3 * i, 5 + 3 * i] for i in idx]).ravel()


def em_freq(gl, it=20):
    f = np.full(gl.shape[0], 0.25)
    for _ in range(it):
        w = gl * np.stack([(1 - f) ** 2, 2 * f * (1 - f), f ** 2], axis=1)[:, None, :]
        w /= w.sum(axis=2, keepdims=True)
        f = (w[:, :, 1] + 2 * w[:, :, 2]).mean(axis=1) / 2
    return f


n_in = n_out = 0
with gzip.open("gl/%s/%s.beagle.gz" % (tag, tag), "rt") as fh, gzip.open("ngs/%s.gl.gz" % group, "wt", compresslevel=1) as g, \
        open("ngs/%s.pos" % group, "w") as p, open("ngs/%s.glf" % group, "wb") as b:
    fh.readline()
    while True:
        lines = [fh.readline() for _ in range(200000)]
        lines = [l for l in lines if l]
        if not lines:
            break
        n_in += len(lines)
        mk = [l.split("\t", 1)[0] for l in lines]
        x = np.array([l.rstrip("\n").split("\t") for l in lines])[:, cols].astype(float)
        gl = x.reshape(len(lines), len(gset), 3)
        gl = np.where(gl.sum(axis=2, keepdims=True) > 0, gl, 1 / 3)
        f = em_freq(gl)
        keep = np.flatnonzero((f >= 0.05) & (f <= 0.95))
        n_out += len(keep)
        for i in keep:
            g.write("\t".join("%.6f" % v for v in gl[i].ravel()) + "\n")
            c, q = mk[i].rsplit("_", 1)
            p.write("%s\t%s\n" % (c, q))
        np.log(np.clip(gl[keep], 1e-300, None)).astype(np.float64).tofile(b)
print("%s: %d of %d snps variable in the group (%d flies)" % (group, n_out, n_in, len(gset)))
open("ngs/%s.nsites" % group, "w").write("%d\n" % n_out)
