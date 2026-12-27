"""METABRIC (cBioPortal, brca_metabric): gene-level expression of the 4000 most variable genes.
Rows with missing values are removed; rows with the same gene symbol are averaged.
Usage: python3 extract_expression.py <brca_metabric folder> <output folder>"""
import sys, os, numpy as np
src, out = sys.argv[1:3]
syms, rows, bad, tot = [], [], 0, 0
with open(os.path.join(src, "data_mrna_illumina_microarray.txt")) as fh:
    samp = fh.readline().rstrip("\n").split("\t")[2:]
    for line in fh:
        tot += 1
        a = line.rstrip("\n").split("\t", 2)
        try:
            v = np.array(a[2].split("\t"), dtype=np.float32)
        except ValueError:
            bad += 1; continue
        if v.size != len(samp) or not np.isfinite(v).all():
            bad += 1; continue
        syms.append(a[0]); rows.append(v)
E = np.vstack(rows); del rows
u, inv, c = np.unique(np.array(syms), return_inverse=True, return_counts=True)
G = np.zeros((len(u), E.shape[1])); np.add.at(G, inv, E); G /= c[:, None]
o = np.argsort(-G.var(axis=1, ddof=1))[:4000]
print("rows", tot, "removed", bad, "genes", len(u), "duplicated symbols", int((c > 1).sum()), "profiles", len(samp))
with open(os.path.join(out, "expr_top4000.csv"), "w") as f:
    f.write("gene," + ",".join(samp) + "\n")
    for i in o:
        f.write('"%s",' % u[i] + ",".join("%.6g" % x for x in G[i]) + "\n")
