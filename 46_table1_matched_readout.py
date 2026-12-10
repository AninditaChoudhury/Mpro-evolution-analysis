# Program 46: Table 1 on a matched phenotype and variant set, and all pre-specified rank averages.
# Run:  py.exe -3.12 46_table1_matched_readout.py        (about 20 seconds)
# Needs in the same folder: step7b_variant_scores.csv, step1c_lm_scores.csv, esm_esm2_t6_8M_UR50D.csv, esm_esm2_t12_35M_UR50D.csv, elife_fig2-data1.xlsx,
#   R1AB_SARS2_Flynn_2022.csv (ProteinGym v1.3 zero-shot score file for this assay; the same file program step7d downloads)
# Outputs: table1_matched_readout.csv, rank_averages_all.csv (printed too)
# Check: PSSM against the mean of six readouts over 5,747 variants = 0.499; rank average PoET+EVE+GEMME = 0.663; ESM2_3B+EVE = 0.623.
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
a = pd.read_csv("step7b_variant_scores.csv"); lm = pd.read_csv("step1c_lm_scores.csv")
m8 = pd.read_csv("esm_esm2_t6_8M_UR50D.csv")[["pos", "aa", "esm"]].rename(columns={"esm": "ESM-2 8M"}); m35 = pd.read_csv("esm_esm2_t12_35M_UR50D.csv")[["pos", "aa", "esm"]].rename(columns={"esm": "ESM-2 35M"})
d = a[["pos", "aa", "dms", "pssm", "dca", "blosum"]].merge(lm[["pos", "aa", "esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D", "esm1v_ensemble"]], on=["pos", "aa"]).merge(m8, on=["pos", "aa"]).merge(m35, on=["pos", "aa"])
d = d.rename(columns={"pssm": "PSSM log-odds", "dca": "Mean-field DCA energy", "blosum": "BLOSUM62", "esm2_t33_650M_UR50D": "ESM-2 650M", "esm2_t36_3B_UR50D": "ESM-2 3B", "esm1v_ensemble": "ESM-1v ensemble"})
def load(sheet):
    x = pd.read_excel("elife_fig2-data1.xlsx", sheet_name=sheet); x.columns = ["pos", "aa"] + list(x.columns[2:])
    x = x[pd.to_numeric(x.pos, errors="coerce").notna()]; x["aa"] = x.aa.astype(str).str.strip(); x = x[(x.aa.str.len() == 1) & (x.aa != "*")]; x["pos"] = x.pos.astype(int)
    return x.set_index(["pos", "aa"])["functional score (normalized)"].astype(float)
growth = pd.concat([load("Growth scores rep 1"), load("Growth scores rep 2")], axis=1).mean(axis=1).rename("growth")
pg = pd.read_csv("R1AB_SARS2_Flynn_2022.csv"); pg["pos"] = pg.mutant.str[1:-1].astype(int); pg["aa"] = pg.mutant.str[-1]
dd = d.set_index(["pos", "aa"]).join(growth); shared = dd.index.isin(list(zip(pg.pos, pg.aa))); print("our variants:", len(dd), " shared with ProteinGym:", int(shared.sum()))
scores = ["ESM-2 8M", "ESM-2 35M", "ESM-2 650M", "ESM-2 3B", "ESM-1v ensemble", "BLOSUM62", "PSSM log-odds", "Mean-field DCA energy"]; rows = []
for s in scores:
    r_mean = spearmanr(dd[s], dd.dms)[0]; j = dd[shared].dropna(subset=["growth"]); r_gr = spearmanr(j[s], j.growth)[0]
    rows.append((s, r_mean, len(dd), r_gr, len(j)))
T = pd.DataFrame(rows, columns=["score", "rho_vs_mean_of_six_5747", "n1", "rho_vs_growth_shared", "n2"]); T.to_csv("table1_matched_readout.csv", index=False); print(T.round(3).to_string(index=False))
p = pg.set_index(["pos", "aa"]); j = dd[shared].join(p[["DMS_score"]]); print("growth readout vs ProteinGym DMS_score (shared):", round(spearmanr(j.growth, j.DMS_score, nan_policy="omit")[0], 4))
def rk(c): return rankdata(pg[c]) / len(pg)
combos = {"PoET + EVE_ensemble + GEMME": ["PoET", "EVE_ensemble", "GEMME"], "PoET + ESM2_15B": ["PoET", "ESM2_15B"], "ESM2_3B + EVE_ensemble": ["ESM2_3B", "EVE_ensemble"], "ESM2_3B + Site_Independent": ["ESM2_3B", "Site_Independent"]}
out = [(k, spearmanr(np.mean([rk(c) for c in v], axis=0), pg.DMS_score)[0], len(pg)) for k, v in combos.items()]
R = pd.DataFrame(out, columns=["equal-weight rank average of", "spearman_vs_ProteinGym_DMS_score", "n"]); R.to_csv("rank_averages_all.csv", index=False); print(R.round(3).to_string(index=False))
