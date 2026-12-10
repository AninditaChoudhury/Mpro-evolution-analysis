# Step 1: compare ESM-2 and (optionally) your alignment conservation with the experimental Mpro
# deep mutational scan of Flynn et al., eLife 2022 (https://doi.org/10.7554/eLife.77433; data from cdn.elifesciences.org).
# Needs: pip install numpy pandas scipy openpyxl requests torch transformers
# Usage:  py step1_dms_vs_esm_conservation.py [ESM model: 8M | 35M | 150M | 650M]  [alignment.clustal (optional)]
# Examples: py step1_dms_vs_esm_conservation.py 35M
#           py step1_dms_vs_esm_conservation.py 35M Mpro_ClustalOmega_trimmed_cols1-314.clustal
import sys, os, re, requests, numpy as np, pandas as pd
from scipy.stats import spearmanr
MODEL = {"8M": "esm2_t6_8M_UR50D", "35M": "esm2_t12_35M_UR50D", "150M": "esm2_t30_150M_UR50D", "650M": "esm2_t33_650M_UR50D"}[sys.argv[1] if len(sys.argv) > 1 else "35M"]
ALN = sys.argv[2] if len(sys.argv) > 2 else None
WT = ("SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ")
assert len(WT) == 306
AAS = "ACDEFGHIKLMNPQRSTVWY"
f = "elife_fig2-data1.xlsx"
if not os.path.exists(f):
    open(f, "wb").write(requests.get("https://cdn.elifesciences.org/articles/77433/elife-77433-fig2-data1-v2.xlsx", timeout=120).content)
# ---- 1. experimental scores (normalized functional score; 1 = WT-like, 0 = null) ----
frames = []
if os.path.exists('dms_cache.csv'):
    dms = pd.read_csv('dms_cache.csv')
else:
  for sh in ["FRET scores rep 1", "FRET scores rep 2", "TF scores rep 1", "TF scores rep 2", "Growth scores rep 1", "Growth scores rep 2"]:
      d = pd.read_excel(f, sheet_name=sh).iloc[:, :6]
      d.columns = ["pos", "aa", "c1", "c2", "raw", "score"]
      d = d[(d.pos != "WT") & (d.aa != "*") & d.aa.isin(list(AAS))].copy()
      d["pos"] = d.pos.astype(int); d["assay"] = sh
      frames.append(d[["pos", "aa", "assay", "score"]])
  dms = pd.concat(frames); dms.to_csv('dms_cache.csv', index=False)
var = dms.groupby(["pos", "aa"]).score.mean().rename("dms").reset_index()          # mean over assays/replicates
posdms = var.groupby("pos").dms.agg(["mean", "median", "count"]).rename(columns={"mean": "dms_mean", "median": "dms_median"})
# ---- 2. ESM-2 masked-marginal scores on SARS-CoV-2 Mpro ----
import torch
from transformers import AutoTokenizer, EsmForMaskedLM
import time, json
T0 = time.time(); BUDGET = float(os.environ.get("BUDGET_S", "1e9"))   # set BUDGET_S=100 to run in resumable pieces
CACHE = f"esm_{MODEL}.csv"
if os.path.exists(CACHE):
    rows = pd.read_csv(CACHE).to_dict("records")
else:
    rows = []
donepos = {r["pos"] for r in rows}
if len(donepos) < len(WT):
    tok = AutoTokenizer.from_pretrained("facebook/" + MODEL); mdl = EsmForMaskedLM.from_pretrained("facebook/" + MODEL).eval()
    ids = tok(WT, return_tensors="pt")["input_ids"]
    aid = {a: tok.convert_tokens_to_ids(a) for a in AAS}
    with torch.no_grad():
        for i in range(len(WT)):
            if i + 1 in donepos: continue
            if time.time() - T0 > BUDGET:
                pd.DataFrame(rows).to_csv(CACHE, index=False); print("partial:", len({r['pos'] for r in rows}), "of", len(WT), "positions - run again"); sys.exit(0)
            x = ids.clone(); x[0, i + 1] = tok.mask_token_id
            lp = torch.log_softmax(mdl(input_ids=x).logits[0, i + 1], -1)
            for a in AAS:
                rows.append(dict(pos=i + 1, wt=WT[i], aa=a, esm=float(lp[aid[a]] - lp[aid[WT[i]]])))
    pd.DataFrame(rows).to_csv(CACHE, index=False)
esm = pd.DataFrame(rows)
df = var.merge(esm, on=["pos", "aa"])
posesm = esm.groupby("pos").esm.mean().rename("esm_mean")
P = posdms.join(posesm); P["wt"] = [WT[i - 1] for i in P.index]
# ---- 3. optional alignment conservation (percent identity at the SARS-CoV-2 column, mapped to 6M2Q numbering) ----
if ALN:
    seqs, name = {}, None
    for line in open(ALN):
        line = line.rstrip()
        if not line or line.startswith(("CLUSTAL", " ", "\t")) or set(line) <= set("*:. "): continue
        m = re.match(r"(\S+)\s+([A-Za-z\-]+)", line)
        if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
    # reference row = sequence whose ungapped form contains the largest part of WT
    def score(s):
        u = s.replace("-", ""); return sum(1 for a, b in zip(u, WT) if a == b)
    ref = max(seqs, key=lambda k: score(seqs[k])); print("reference row:", ref, "identity to WT over first residues:", score(seqs[ref]))
    arr = np.array([list(s) for s in seqs.values()]); L = arr.shape[1]
    cols, k = {}, 0
    for c in range(L):
        if seqs[ref][c] != "-": k += 1; cols[k] = c
    cons, ent = {}, {}
    for pos, c in cols.items():
        if pos > 306: break
        col = arr[:, c]; col = col[col != "-"]
        if len(col) == 0: continue
        vals, cnt = np.unique(col, return_counts=True); fr = cnt / cnt.sum()
        cons[pos] = float((col == WT[pos - 1]).mean()); ent[pos] = float(-(fr * np.log2(fr)).sum())
    P["aln_identity"] = pd.Series(cons); P["aln_entropy"] = pd.Series(ent)
    print("alignment rows:", len(seqs), "(no sequence weighting; run dedup first if you want redundancy-corrected values)")
P.to_csv("step1_per_position.csv"); df.to_csv("step1_per_variant.csv", index=False)
# ---- 4. report ----
def rho(a, b):
    m = a.notna() & b.notna(); return spearmanr(a[m], b[m])[0], int(m.sum())
print(f"\nModel {MODEL}")
r, n = rho(df.dms, df.esm); print(f"per-variant Spearman  ESM vs DMS: {r:.3f}  (n={n})")
r, n = rho(P.dms_mean, P.esm_mean); print(f"per-position Spearman ESM(mean) vs DMS(mean): {r:.3f}  (n={n})")
if ALN:
    for c, lab in [("aln_identity", "alignment identity"), ("aln_entropy", "alignment entropy (expect negative)")]:
        r, n = rho(P.dms_mean, P[c]); print(f"per-position Spearman {lab} vs DMS(mean): {r:.3f}  (n={n})")
    r, n = rho(P.esm_mean, P.aln_identity); print(f"per-position Spearman ESM(mean) vs alignment identity: {r:.3f}  (n={n})")
print("\nKey residues (mean DMS score across substitutions; 1 = tolerant, 0 = intolerant):")
cols_show = [c for c in ["wt", "dms_mean", "esm_mean", "aln_identity"] if c in P.columns]
print(P.loc[[41, 117, 145, 163, 166], cols_show].round(3).to_string())
print("\nCys117 substitutions (mean DMS score per amino acid):")
print(var[var.pos == 117].set_index("aa").dms.round(2).sort_values().to_string())
print("\nIntolerant-site classification (DMS mean < 0.3) vs ESM: AUC")
y = (P.dms_mean < 0.3).astype(int); s = -P.esm_mean
from scipy.stats import rankdata
m = y.notna() & s.notna(); yy, ss = y[m].values, s[m].values
rk = rankdata(ss); auc = (rk[yy == 1].sum() - (yy == 1).sum() * ((yy == 1).sum() + 1) / 2) / ((yy == 1).sum() * (yy == 0).sum())
print(f"ESM AUC for intolerant sites: {auc:.3f}  (positives={int(yy.sum())} of {len(yy)})")
