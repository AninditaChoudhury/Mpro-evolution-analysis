# Step 1b: redundancy-aware conservation of your alignment vs the experimental Mpro mutational scan (Flynn et al. 2022).
# Needs: pip install numpy pandas scipy matplotlib   (run step 1 first: it creates dms_cache.csv and step1_per_position.csv)
# Usage: py step1b_conservation_vs_dms.py ALIGNMENT.clustal GENUS.csv
#   Alignment: your Clustal Omega file. Mpro is taken as the columns up to the last column of the 6M2Q row (or SARS-CoV-2 row P0DTD1 if no 6M2Q row).
#   GENUS.csv: columns UniProt_ID, Genus (as in your Mpro_genus_table.csv). Alignment headers like tr|ACC|NAME/1-990 are matched on ACC.
import sys, re, collections, numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
aln_file, gcsv = sys.argv[1], sys.argv[2]
seqs = collections.OrderedDict()
for l in open(aln_file):
    l = l.rstrip("\n")
    if not l.strip() or l.startswith("CLUSTAL") or l[0] == " ": continue
    m = re.match(r"(\S+)\s+([A-Za-z\-]+)(\s+\d+)?$", l)
    if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
names = list(seqs)
ref = [k for k in names if k.startswith("6M2Q")] or [k for k in names if "P0DTD1" in k]; ref = ref[0]
cols = [i for i, c in enumerate(seqs[ref]) if c != "-"]; end = cols[-1] if len(cols) <= 320 else cols[305]
print("reference row:", ref, "| Mpro columns: 1 to", end + 1, "| Cys117 column:", cols[116] + 1)
A = np.array([list(seqs[k])[:end + 1] for k in names])
acc = [k.split("|")[1] if k[:3] in ("tr|", "sp|") else k for k in names]
g = pd.read_csv(gcsv); gm = dict(zip(g.UniProt_ID, g.Genus)); genus = np.array([gm.get(a, "ref") for a in acc])
keep = genus != "ref"; A, genus, acc = A[keep], genus[keep], np.array(acc)[keep]
WT = "".join(np.array(list(seqs[ref]))[cols][:306]); n = len(A); print("sequences:", n, collections.Counter(genus))
# ---- redundancy: greedy clustering at 95% and 80% identity over aligned positions ----
code = {c: i for i, c in enumerate("ACDEFGHIKLMNPQRSTVWY")}
M = np.array([[code.get(c, -1) for c in r] for r in A])
def identity_to(i):
    both = (M[i] >= 0) & (M >= 0); same = (M == M[i]) & both
    return same.sum(1) / np.maximum(both.sum(1), 1)
def cluster(th):
    lab = -np.ones(n, int); k = 0
    for i in range(n):
        if lab[i] >= 0: continue
        idn = identity_to(i); mem = (idn >= th) & (lab < 0); lab[mem] = k; k += 1
    return lab
lab95, lab80 = cluster(0.95), cluster(0.80)
print("clusters at 95% identity:", lab95.max() + 1, " at 80%:", lab80.max() + 1)
w95 = 1.0 / np.bincount(lab95)[lab95]; w80 = 1.0 / np.bincount(lab80)[lab80]
pd.DataFrame(dict(acc=acc, genus=genus, cluster95=lab95, cluster80=lab80)).to_csv("step1b_clusters.csv", index=False)
# ---- per-column conservation ----
def stats(wts, mask=None):
    out = []
    for c in cols[:306]:
        col = A[:, c]; ok = (col != "-") & (col != "X") & (mask if mask is not None else True)
        if wts[ok].sum() == 0: out.append((np.nan, np.nan)); continue
        w = wts[ok]; wt = WT[len(out)]
        ident = w[col[ok] == wt].sum() / w.sum()
        aas, inv = np.unique(col[ok], return_inverse=True); fr = np.bincount(inv, weights=w) / w.sum()
        out.append((ident, float(-(fr[fr > 0] * np.log2(fr[fr > 0])).sum())))
    return np.array(out)
res = pd.DataFrame(index=range(1, 307)); res["wt"] = list(WT)
for lab, wts in [("raw", np.ones(n)), ("w95", w95), ("w80", w80)]:
    s = stats(wts); res[f"identity_{lab}"] = s[:, 0]; res[f"entropy_{lab}"] = s[:, 1]
for gname in ["Alphacoronavirus", "Betacoronavirus", "Gammacoronavirus", "Deltacoronavirus"]:
    s = stats(w95, genus == gname); res[f"identity_{gname[:5]}_w95"] = s[:, 0]
dms = pd.read_csv("dms_cache.csv").groupby(["pos", "aa"]).score.mean().reset_index()
res["dms_mean"] = dms.groupby("pos").score.mean()
res.to_csv("step1b_per_position.csv")
print("\nSpearman (per position, 303-306 positions) of conservation vs experimental tolerance (DMS mean):")
for c in ["identity_raw", "identity_w95", "identity_w80", "entropy_raw", "entropy_w95", "entropy_w80"]:
    m = res[c].notna() & res.dms_mean.notna(); print(f"  {c:14s} rho = {spearmanr(res[c][m], res.dms_mean[m])[0]:+.3f}  (n={int(m.sum())})")
m = res.dms_mean.notna() & res.identity_w80.notna()
y = (res.dms_mean[m] < 0.3).astype(int); s = res.identity_w80[m]
from scipy.stats import rankdata
rk = rankdata(s); P, N = (y == 1).sum(), (y == 0).sum(); auc = (rk[y.values == 1].sum() - P * (P + 1) / 2) / (P * N)
print(f"AUC: does higher conservation (w80 identity) flag DMS-intolerant sites?  (DMS<0.3): {auc:.3f}")
print("\nKey residues (identity, w80 weighted; DMS mean):")
print(res.loc[[41, 117, 145, 163, 166], ["wt", "identity_raw", "identity_w95", "identity_w80", "entropy_w80", "dms_mean"]].round(3).to_string())
print("\nCys117 identity (C) by genus, 95%-weighted:", {c: round(float(res.loc[117, f"identity_{c[:5]}_w95"]), 3) for c in ["Alphacoronavirus", "Betacoronavirus", "Gammacoronavirus", "Deltacoronavirus"]})
# per genus raw counts and cluster counts for Cys117
c117 = cols[116]; rows = []
for gname in ["Alphacoronavirus", "Betacoronavirus", "Gammacoronavirus", "Deltacoronavirus"]:
    mk = genus == gname; isC = A[mk, c117] == "C"
    rows.append(dict(genus=gname, sequences=int(mk.sum()), Cys117_pct_raw=round(100 * isC.mean(), 1),
        clusters95=int(len(set(lab95[mk]))), Cys117_pct_clusters95=round(100 * np.mean([ (A[(lab95 == k) & mk, c117] == "C").mean() for k in set(lab95[mk]) ]), 1),
        clusters80=int(len(set(lab80[mk]))), Cys117_pct_clusters80=round(100 * np.mean([ (A[(lab80 == k) & mk, c117] == "C").mean() for k in set(lab80[mk]) ]), 1),
        residues_at_117=dict(collections.Counter(A[mk, c117]).most_common(4))))
T = pd.DataFrame(rows); T.to_csv("step1b_cys117_by_genus.csv", index=False); print("\n", T.to_string(index=False))
# ---- figure ----
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].scatter(res.identity_w80, res.dms_mean, s=10, c="#888")
for p, lab, col in [(41, "His41", "#c0392b"), (117, "Cys117", "#2471a3"), (145, "Cys145", "#c0392b"), (163, "His163", "#7d3c98"), (166, "Glu166", "#7d3c98")]:
    ax[0].scatter(res.identity_w80[p], res.dms_mean[p], s=45, c=col); ax[0].annotate(lab, (res.identity_w80[p], res.dms_mean[p]), xytext={"His41": (-34, 8), "Cys145": (-10, -14), "His163": (-36, 12), "Cys117": (6, 4), "Glu166": (-40, 4)}[lab], textcoords="offset points", fontsize=8)
ax[0].set_xlabel("Conservation (identity to SARS-CoV-2, 80%-cluster weighted)"); ax[0].set_ylabel("Experimental tolerance (mean DMS score)")
ax[0].set_ylim(-0.1, 1.07); ax[0].set_title("Conservation vs mutational scan (per position)", fontsize=10)
_g = T.genus.str.replace("coronavirus", "", regex=False)
ax[1].bar(_g, T.Cys117_pct_raw, width=0.38, label="all sequences", color="#aab7b8")
ax[1].bar(np.arange(4) + 0.4, T.Cys117_pct_clusters80, width=0.38, label="80% clusters", color="#2471a3"); ax[1].set_xticks(np.arange(4) + 0.2); ax[1].set_xticklabels(_g)
[ax[1].text(i + 0.2, 1.5, "0%", ha="center", fontsize=9) for i, (r, c) in enumerate(zip(T.Cys117_pct_raw, T.Cys117_pct_clusters80)) if r == 0 and c == 0]; ax[1].set_ylabel("% with Cys at position 117"); ax[1].legend(fontsize=8); ax[1].set_title("Cys117 by genus, before/after redundancy correction", fontsize=10)
plt.tight_layout(); plt.savefig("step1b_conservation_vs_dms.png", dpi=200)
print("saved step1b_conservation_vs_dms.png")
