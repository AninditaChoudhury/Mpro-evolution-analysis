# Step 7b: classical (non-AI) evolutionary measures vs the experimental Mpro scan: which one predicts tolerance best?
# Position level (306 positions, vs mean experimental tolerance): identity, Shannon entropy, Jensen-Shannon divergence (Capra & Singh 2007 style, BLOSUM62 background),
#   IQ-TREE phylogeny-corrected site rate (step 7), mean-field DCA coupling strength.
# Variant level (5,747 substitutions, vs experimental score): PSSM log-odds (weighted profile; this is a site-independent model, close in spirit to a profile HMM match state),
#   mean-field DCA energy change (couples positions), ESM-2 3B and BLOSUM62 for reference.
# A hidden Markov model program (HMMER) is NOT used: it is hard to install on Windows; the weighted PSSM is the stand-in. State this wherever the PSSM is reported.
# Needs: pip install numpy pandas scipy biopython ; steps 1, 1b, 1c, 7 done. DCA step inverts a 6120 x 6120 matrix: about 1-3 minutes, 4 GB RAM.
# Usage: py step7b_conservation_methods_comparison.py ALIGNMENT.clustal GENUS.csv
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
from Bio.Align import substitution_matrices
WT = "SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ"; AA = "ACDEFGHIKLMNPQRSTVWY"
A, genus, acc, tax, pos2col = load_clustal(sys.argv[1], sys.argv[2])
cols = [pos2col[p] for p in range(1, 307)]; X = np.array([[ (AA.index(c) if c in AA else 20) for c in r[cols]] for r in A]); n, L = X.shape
cl = pd.read_csv("step1b_clusters.csv"); cmap = dict(zip(cl.acc, cl.cluster95)); lab = np.array([cmap.get(a, -1) for a in acc]); w = 1.0 / np.array([(lab == k).sum() for k in lab], float); w /= w.sum()
print("sequences:", n, "positions:", L, "effective sequences (95% clusters):", round(1 / (w ** 2).sum(), 1))
F = np.zeros((L, 21)); 
for a in range(21): F[:, a] = ((X == a) * w[:, None]).sum(0)
B = substitution_matrices.load("BLOSUM62"); 
bg = np.array([0.074, 0.025, 0.054, 0.054, 0.047, 0.074, 0.026, 0.068, 0.058, 0.099, 0.025, 0.045, 0.039, 0.034, 0.052, 0.057, 0.051, 0.073, 0.013, 0.032]); bg /= bg.sum()   # BLOSUM62 background frequencies (Robinson-Robinson-like), re-normalised
Fa = F[:, :20]; gapf = F[:, 20]; Pn = (Fa + 0.0) / np.maximum(Fa.sum(1, keepdims=True), 1e-9); Pp = (Fa + 1e-3 * bg) / (Fa.sum(1, keepdims=True) + 1e-3)
ent = -(Pp * np.log2(Pp)).sum(1); ent_c = ent * 1.0; cons_ent = (np.log2(20) - ent) * (1 - gapf)          # higher = more conserved
M = 0.5 * Pp + 0.5 * bg; jsd = (0.5 * (Pp * np.log2(Pp / M)).sum(1) + 0.5 * (bg * np.log2(bg / M)).sum(1)) * (1 - gapf)
ident = Pp.max(1) * (1 - gapf)
d = pd.read_csv("step1_per_position.csv").set_index("pos"); y = d.dms_mean.reindex(range(1, 307)).values
res = []
def pos_rho(name, score, higher_means_conserved=True):
    ok = ~np.isnan(score) & ~np.isnan(y); r = spearmanr(score[ok], y[ok])[0]; res.append((name, "position", round(r if not higher_means_conserved else -r, 3), int(ok.sum())))
pos_rho("identity (weighted, gap-penalised)", ident); pos_rho("Shannon entropy conservation (gap-penalised)", cons_ent); pos_rho("Jensen-Shannon divergence (gap-penalised)", jsd)
try:
    r7 = pd.read_csv("step7_rate_vs_dms.csv").set_index("pos").site_rate.reindex(range(1, 307)).values; pos_rho("IQ-TREE site rate (conserved = LOW rate)", -r7)
except Exception as e: print("no step7_rate_vs_dms.csv:", e)
# ---- variant level ----
v = pd.read_csv("step1_per_variant.csv"); v = v[v.aa.isin(list(AA))].copy()
pssm = np.log(Pp)                                   # weighted profile with a tiny pseudocount
v["pssm"] = [pssm[p - 1, AA.index(a)] - pssm[p - 1, AA.index(wt)] for p, a, wt in zip(v.pos, v.aa, v.wt)]
v["blosum"] = [B[wt][a] for wt, a in zip(v.wt, v.aa)]
# ---- mean-field DCA (Morcos et al. 2011): W = effective weights from 80% identity clusters ----
w80 = 1.0 / np.array([(cl.set_index("acc").cluster80.reindex(acc).values == k).sum() for k in cl.set_index("acc").cluster80.reindex(acc).values], float); w80 /= w80.sum()
print("Neff at 80% identity clusters:", round(1 / (w80 ** 2).sum(), 1), "(DCA needs hundreds; with this few sequences it is unreliable: read the DCA numbers as exploratory)")
q = 21; lam = 0.5; Xo = np.zeros((n, L * q), np.float32)
for i in range(L): Xo[np.arange(n), i * q + X[:, i]] = 1
fi = (Xo * w80[:, None]).sum(0).reshape(L, q); fi = (1 - lam) * fi + lam / q
Xd = np.delete(Xo.reshape(n, L, q), q - 1, axis=2).reshape(n, L * (q - 1))                       # drop the last state (gap) as reference
fij = ((Xd * w80[:, None].astype(np.float32)).T @ Xd).astype(np.float32); fid = np.delete(fi, q - 1, axis=1).reshape(-1)
fij = ((1 - lam) * fij + lam / q ** 2).astype(np.float32)
for i in range(L):                                                                                     # diagonal blocks: single-site frequencies
    s = slice(i * (q - 1), (i + 1) * (q - 1)); fij[s, s] = np.diag(fid[s])
fij -= np.outer(fid, fid); J = -np.linalg.inv(fij); del fij, Xd, Xo; print("inverted", J.shape)          # float32 keeps memory near 1 GB
Jb = J.reshape(L, q - 1, L, q - 1)
S = np.array([np.sqrt((Jb[i] ** 2).sum((0, 2))) for i in range(L)]); np.fill_diagonal(S, 0); apc = S.mean(1)[:, None] * S.mean(0)[None, :] / S.mean(); Sa = S - apc; np.fill_diagonal(Sa, 0)
dca_pos = np.sort(Sa, axis=1)[:, -10:].sum(1)                                                          # strongest 10 couplings of each position
pos_rho("DCA coupling strength (top 10, APC)", dca_pos)
wt_idx = np.array([AA.index(c) for c in WT]); h = np.log(fi[:, :20] / fi[:, [20]])
for i in range(L):
    h[i] -= (Jb[i, :, :, :] * fid.reshape(1, L, q - 1)[0][None, :, :]).sum((1, 2))[:20] if False else np.einsum("ajb,jb->a", Jb[i][:, :, :], fid.reshape(L, q - 1))[:20]
def score(i, a): return h[i, a] + sum(Jb[i, a, j, wt_idx[j]] for j in range(L) if j != i and wt_idx[j] < 20)
v["dca"] = [score(p - 1, AA.index(a)) - score(p - 1, AA.index(wt)) for p, a, wt in zip(v.pos, v.aa, v.wt)]
for nm, col in [("PSSM log-odds (weighted profile)", "pssm"), ("mean-field DCA energy change", "dca"), ("BLOSUM62 (reference)", "blosum")]:
    res.append((nm, "variant", round(spearmanr(v[col], v.dms)[0], 3), len(v)))
try:
    e = pd.read_csv("step1c_lm_scores.csv"); mm = v.merge(e[["pos", "aa", "esm2_t36_3B_UR50D"]], on=["pos", "aa"]); res.append(("ESM-2 3B (step 1c, reference)", "variant", round(spearmanr(mm.esm2_t36_3B_UR50D, mm.dms)[0], 3), len(mm)))
except Exception as ex: print("no step1c_lm_scores.csv:", ex)
t = pd.DataFrame(res, columns=["measure", "level", "spearman_with_experiment (positive = good)", "n"]); print(t.to_string(index=False)); t.to_csv("step7b_conservation_methods.csv", index=False)
v.to_csv("step7b_variant_scores.csv", index=False)
print("Position-level and variant-level numbers are not comparable with each other. For position level, the sign is flipped so that positive means 'conservation predicts low tolerance'.")
