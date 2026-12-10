# Step 7d: PUBLISHED per-variant scores of EVE, PoET, GEMME, EVmutation, ESM-2 15B etc. for the Mpro scan, taken from ProteinGym (no GPU, no model run, 11 MB download).
# Run: py step7d_proteingym_published_per_variant.py     (needs internet; pip install pandas scipy numpy requests remotezip)
# Source: https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/zero_shot_substitutions_scores.zip (4.4 GB in total; only the one file R1AB_SARS2_Flynn_2022.csv is read, using HTTP range requests).
#   If the certificate check fails on your PC, the script retries once without certificate verification (public read-only data) and prints a warning.
#   Manual alternative: download that zip in a browser from the ProteinGym site (https://proteingym.org/download), open it and extract only R1AB_SARS2_Flynn_2022.csv into the folder.
# Outputs: R1AB_SARS2_Flynn_2022.csv, step7d_published_vs_dms.csv, step7d_combinations.csv
# Check: 5,725 variants; ESM2_3B about 0.50, PoET about 0.67, EVE_ensemble about 0.60. These are the authors' numbers, not a run of the models by us.
import os, sys, numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
f = "R1AB_SARS2_Flynn_2022.csv"
if not os.path.exists(f):
    from remotezip import RemoteZip
    u = "https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/zero_shot_substitutions_scores.zip"
    try: z = RemoteZip(u)
    except Exception as e:
        print("WARNING: certificate check failed (", str(e)[:80], "); retrying without verification for this public file."); import urllib3; urllib3.disable_warnings(); z = RemoteZip(u, verify=False)
    z.extract(f, "."); z.close()
d = pd.read_csv(f); print("variants:", len(d))
models = [c for c in d.columns if c not in ("mutant", "mutated_sequence", "DMS_score", "DMS_score_bin")]
rows = [(m, spearmanr(d[m], d.DMS_score, nan_policy="omit")[0], int(d[m].notna().sum())) for m in models]
r = pd.DataFrame(rows, columns=["model", "spearman_vs_DMS", "n"]).sort_values("spearman_vs_DMS", ascending=False); r.to_csv("step7d_published_vs_dms.csv", index=False)
print("Top 15 published models on the Mpro scan (per-variant Spearman):"); print(r.head(15).round(3).to_string(index=False))
print("\nModels discussed in this project:"); print(r[r.model.isin(["Site_Independent", "EVmutation", "EVE_ensemble", "GEMME", "PoET", "ESM2_8M", "ESM2_650M", "ESM2_3B", "ESM2_15B", "ESM1v_ensemble", "TranceptEVE_L", "SaProt_650M_AF2"])].round(3).to_string(index=False))
# unsupervised combinations (rank average; nothing is fitted to the DMS)
def rk(c): return rankdata(d[c]) / len(d)
combos = {"PoET+EVE_ensemble+GEMME": ["PoET", "EVE_ensemble", "GEMME"], "PoET+ESM2_15B": ["PoET", "ESM2_15B"], "ESM2_3B+EVE_ensemble": ["ESM2_3B", "EVE_ensemble"], "ESM2_3B+Site_Independent": ["ESM2_3B", "Site_Independent"]}
out = [(k, spearmanr(np.mean([rk(c) for c in v], axis=0), d.DMS_score)[0]) for k, v in combos.items()]
o = pd.DataFrame(out, columns=["rank_average_of", "spearman_vs_DMS"]); o.to_csv("step7d_combinations.csv", index=False); print("\nRank averages (exploratory, not fitted):"); print(o.round(3).to_string(index=False))
if os.path.exists("step1_per_variant.csv"):
    v = pd.read_csv("step1_per_variant.csv"); d["pos"] = d.mutant.str[1:-1].astype(int); d["aa"] = d.mutant.str[-1]
    m = d.merge(v[["pos", "aa", "dms"]], on=["pos", "aa"]); print("\nCross-check: variants shared with your step 1 table:", len(m), "; correlation of the two DMS columns:", round(spearmanr(m.DMS_score, m.dms)[0], 3))
