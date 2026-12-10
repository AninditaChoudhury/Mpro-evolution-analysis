# Step 8: an honest, leakage-controlled benchmark: what predicts the experimental effect of Mpro mutations, and does it TRANSFER across clades?
# Predictors: (a) ESM-2 35M masked score (step 1) and ESM-2 3B (step 1c, if present), PSSM and DCA scores from step 7b (if present), (b) BLOSUM62, (c) alignment column frequency of the mutant amino acid (site-independent model),
# (d) the same frequency computed WITHOUT Betacoronaviruses (leave-clade-out: does Alpha/Gamma/Delta evolution predict SARS-CoV-2 tolerance?),
# (e) a gradient-boosting model combining them, evaluated with CV in which contiguous 20-residue blocks are held out (no positional leakage).
# Needs: pip install numpy pandas scipy scikit-learn biopython ; step1_per_variant.csv (step 1) ; step1b_clusters.csv (step 1b) ; your alignment + genus table
# Usage: py step8_leave_clade_out_benchmark.py ALIGNMENT.clustal GENUS.csv
import sys, re, collections, numpy as np, pandas as pd
def load_clustal(aln_file, gcsv):
    seqs = collections.OrderedDict()
    for l in open(aln_file):
        l = l.rstrip("\n")
        if not l.strip() or l.startswith("CLUSTAL") or l[0] == " ": continue
        m = re.match(r"(\S+)\s+([A-Za-z\-]+)(\s+\d+)?$", l)
        if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
    names = list(seqs)
    ref = ([k for k in names if k.startswith("6M2Q")] or [k for k in names if "P0DTD1" in k])[0]
    cols = [i for i, c in enumerate(seqs[ref]) if c != "-"]; end = cols[-1] if len(cols) <= 320 else cols[305]
    A = np.array([list(seqs[k])[:end + 1] for k in names])
    acc = [k.split("|")[1] if k[:3] in ("tr|", "sp|") else k for k in names]
    g = pd.read_csv(gcsv); gm = dict(zip(g.UniProt_ID, g.Genus)); tm = dict(zip(g.UniProt_ID, g.Taxonomy_ID))
    genus = np.array([gm.get(a, "ref") for a in acc]); keep = genus != "ref"
    refrow = np.array(list(seqs[ref]))[:end + 1]
    pos2col = {i + 1: c for i, c in enumerate([c for c in cols if c <= end])}   # Mpro residue number -> alignment column (0-based)
    return A[keep], genus[keep], np.array(acc)[keep], np.array([tm.get(a) for a in acc])[keep], pos2col

from scipy.stats import spearmanr
from sklearn.ensemble import GradientBoostingRegressor
from Bio.Align import substitution_matrices
A, genus, acc, tax, pos2col = load_clustal(sys.argv[1], sys.argv[2])
cl = pd.read_csv("step1b_clusters.csv"); cmap = dict(zip(cl.acc, cl.cluster95)); lab = np.array([cmap.get(a, -1) for a in acc])
w = 1.0 / np.array([ (lab == k).sum() for k in lab ], float)
AA = "ACDEFGHIKLMNPQRSTVWY"
def freqs(mask):
    F = np.zeros((A.shape[1], 20)) + 0.5
    for j, a in enumerate(AA): F += ((A[mask] == a) * w[mask, None]).sum(0)[:, None] * (np.arange(20) == j)
    return F / F.sum(1, keepdims=True)
F_all = freqs(np.ones(len(A), bool)); F_nb = freqs(genus != "Betacoronavirus") if (genus != "Betacoronavirus").sum() > 5 else F_all
v = pd.read_csv("step1_per_variant.csv"); B = substitution_matrices.load("BLOSUM62")
v = v[v.aa.isin(list(AA))].copy()
v["blosum"] = [B[w_][a] for w_, a in zip(v.wt, v.aa)]
v["f_all"] = [np.log(F_all[pos2col[p], AA.index(a)]) for p, a in zip(v.pos, v.aa)]
v["f_nobeta"] = [np.log(F_nb[pos2col[p], AA.index(a)]) for p, a in zip(v.pos, v.aa)]
v["f_wt_all"] = [np.log(F_all[pos2col[p], AA.index(w_)]) for p, w_ in zip(v.pos, v.wt)]
import os
if os.path.exists("step7b_variant_scores.csv"): v = v.merge(pd.read_csv("step7b_variant_scores.csv")[["pos", "aa", "pssm", "dca"]], on=["pos", "aa"], how="left")
if os.path.exists("step1c_lm_scores.csv"): v = v.merge(pd.read_csv("step1c_lm_scores.csv")[["pos", "aa", "esm2_t36_3B_UR50D"]].rename(columns={"esm2_t36_3B_UR50D": "esm3b"}), on=["pos", "aa"], how="left")
print("variants:", len(v))
print("--- single predictors: Spearman with experimental score (higher score = more tolerated) ---")
for c in [c for c in ["esm", "esm3b", "blosum", "f_all", "f_nobeta", "pssm", "dca"] if c in v.columns]: print("%-9s rho=%.3f" % (c, spearmanr(v[c], v.dms)[0]))
feats = [c for c in ["esm", "esm3b", "blosum", "f_all", "f_nobeta", "f_wt_all", "pssm", "dca"] if c in v.columns]
blk = (v.pos.values - 1) // 20; pred = np.zeros(len(v))
for b in np.unique(blk):
    tr, te = blk != b, blk == b
    m = GradientBoostingRegressor(n_estimators=200, max_depth=3, learning_rate=0.05, subsample=0.8, random_state=0).fit(v.loc[tr, feats], v.dms[tr]); pred[te] = m.predict(v.loc[te, feats])
print("GBM, block-held-out CV: rho=%.3f" % spearmanr(pred, v.dms)[0])
m2 = [f for f in feats if not f.startswith("esm")]; pred2 = np.zeros(len(v))
for b in np.unique(blk):
    tr, te = blk != b, blk == b
    pred2[te] = GradientBoostingRegressor(n_estimators=200, max_depth=3, learning_rate=0.05, subsample=0.8, random_state=0).fit(v.loc[tr, m2], v.dms[tr]).predict(v.loc[te, m2])
print("GBM WITHOUT any ESM feature, same CV: rho=%.3f  (difference = what the language models add)" % spearmanr(pred2, v.dms)[0])
v["pred"] = pred; v.to_csv("step8_variant_predictions.csv", index=False)
print("Report these numbers as they are, whatever they are.")
