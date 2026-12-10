# Program 52: Table 1 rows for BOTH ESM-2 scoring modes (wild-type and masked marginal) on the mean-of-six and the matched growth readout.
# Run:  py.exe -3.12 52_table1_both_modes.py        (about 20 seconds)
# Needs in the same folder: the Program 46 inputs plus step14a_uniform_wt_marginal.csv, step14c_masked_8M.csv, step14c_masked_35M.csv, step14c_masked_650M.csv, step14d_masked_3B_bf16.csv
#   R1AB_SARS2_Flynn_2022.csv (ProteinGym v1.3 zero-shot score file for this assay; the same file program step7d downloads)
# Outputs: table1_both_modes.csv (printed too)
# Check (growth readout, wild-type / masked): 8M -0.013/-0.009, 35M -0.032/-0.026, 650M 0.118/0.105, 3B 0.486/0.497, 150M 0.077 (wild-type only).
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
a = pd.read_csv("step7b_variant_scores.csv"); lm = pd.read_csv("step1c_lm_scores.csv")
A14 = pd.read_csv("step14a_uniform_wt_marginal.csv")
A14 = A14[["pos", "aa", "8M_wtmarg", "35M_wtmarg"]+[c for c in A14.columns if c.startswith("150M")][:1]]
A14.columns = ["pos", "aa", "ESM-2 8M", "ESM-2 35M"] + (["ESM-2 150M"] if A14.shape[1] == 5 else [])
mk = None
for sz in ["8M", "35M", "650M"]:
    t = pd.read_csv("step14c_masked_%s.csv" % sz)[["pos", "aa", "esm_masked"]].rename(columns={"esm_masked": "ESM-2 %s masked" % sz}); mk = t if mk is None else mk.merge(t, on=["pos", "aa"])
mk = mk.merge(pd.read_csv("step14d_masked_3B_bf16.csv")[["pos", "aa", "esm_masked"]].rename(columns={"esm_masked": "ESM-2 3B masked"}), on=["pos", "aa"])
d = a[["pos", "aa", "dms", "pssm", "dca", "blosum"]].merge(lm[["pos", "aa", "esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D", "esm1v_ensemble"]], on=["pos", "aa"]).merge(A14, on=["pos", "aa"]).merge(mk, on=["pos", "aa"])
d = d.rename(columns={"pssm": "PSSM log-odds", "dca": "Mean-field DCA energy", "blosum": "BLOSUM62", "esm2_t33_650M_UR50D": "ESM-2 650M", "esm2_t36_3B_UR50D": "ESM-2 3B", "esm1v_ensemble": "ESM-1v ensemble"})
def load(sheet):
    x = pd.read_excel("elife_fig2-data1.xlsx", sheet_name=sheet); x.columns = ["pos", "aa"] + list(x.columns[2:])
    x = x[pd.to_numeric(x.pos, errors="coerce").notna()]; x["aa"] = x.aa.astype(str).str.strip(); x = x[(x.aa.str.len() == 1) & (x.aa != "*")]; x["pos"] = x.pos.astype(int)
    return x.set_index(["pos", "aa"])["functional score (normalized)"].astype(float)
growth = pd.concat([load("Growth scores rep 1"), load("Growth scores rep 2")], axis=1).mean(axis=1).rename("growth")
pg = pd.read_csv("R1AB_SARS2_Flynn_2022.csv"); pg["pos"] = pg.mutant.str[1:-1].astype(int); pg["aa"] = pg.mutant.str[-1]
dd = d.set_index(["pos", "aa"]).join(growth); shared = dd.index.isin(list(zip(pg.pos, pg.aa))); print("our variants:", len(dd), " shared with ProteinGym:", int(shared.sum()))
scores = ["ESM-2 8M", "ESM-2 8M masked", "ESM-2 35M", "ESM-2 35M masked", "ESM-2 150M", "ESM-2 650M", "ESM-2 650M masked", "ESM-2 3B", "ESM-2 3B masked", "ESM-1v ensemble", "BLOSUM62", "PSSM log-odds", "Mean-field DCA energy"]
scores = [c for c in scores if c in dd.columns]; rows = []
j = dd[shared].dropna(subset=["growth"])
for c in scores: rows.append((c, spearmanr(dd[c], dd.dms)[0], len(dd), spearmanr(j[c], j.growth)[0], len(j)))
T = pd.DataFrame(rows, columns=["score", "rho_vs_mean_of_six", "n1", "rho_vs_growth_shared", "n2"]); T.to_csv("table1_both_modes.csv", index=False); print(T.round(3).to_string(index=False))
