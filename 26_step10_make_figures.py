# Step 10: make the presentation figures 1-5 from the CSV files produced by steps 1, 1b, 1c, 2, 2b, 7b, 8, 9.
# Needs: pip install numpy pandas scipy matplotlib. Run in the folder that has those CSV files.
# Usage: py step10_make_figures.py
# Every number in a panel is computed from a CSV. The ESM 8M and 150M bars appear only if program 02 was run for those sizes and its esm_esm2_*.csv file is in this folder or a subfolder; otherwise they are left out.
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
v = pd.read_csv("step8_variant_predictions.csv"); P = pd.read_csv("step1_per_position.csv"); Q = pd.read_csv("step1b_per_position.csv").rename(columns={"Unnamed: 0": "pos"})
rho = lambda a, b: spearmanr(a, b)[0]
# ---- Figure 1: language model vs evolution vs experiment ----
fig, ax = plt.subplots(1, 3, figsize=(14, 4.2))
lm = pd.read_csv("step1c_lm_scores.csv")
import os
import glob
def _find(fn):
    for pat in (fn, "*/" + fn, "../" + fn, "../*/" + fn, "../../*/" + fn):
        h = glob.glob(pat)
        if h: return h[0]
    return None
def _own(fn):
    p = _find(fn)
    if p is None: return None
    try:
        e = pd.read_csv(p)[["pos", "aa", "esm"]].rename(columns={"esm": "e2"}); mm = v[["pos", "aa", "dms"]].merge(e, on=["pos", "aa"]); return rho(mm.e2, mm.dms)
    except Exception as ex:
        print("skipping", fn, ex); return None
bars = [("ESM-2 8M", _own("esm_esm2_t6_8M_UR50D.csv")), ("ESM-2 35M", rho(v.esm, v.dms)), ("ESM-2 150M", _own("esm_esm2_t30_150M_UR50D.csv")), ("ESM-2 650M", rho(lm.esm2_t33_650M_UR50D, lm.dms)), ("ESM-1v ensemble", rho(lm.esm1v_ensemble, lm.dms)), ("ESM-2 3B", rho(v.esm3b, v.dms)),
        ("BLOSUM62", rho(v.blosum, v.dms)), ("PSSM log-odds\n(alignment)", rho(v.pssm, v.dms)), ("Mean-field DCA\n(alignment)", rho(v.dca, v.dms))]
for b in bars:
    if b[1] is None: print("note: no", b[0], "file found, bar left out (run program 02 with", b[0].split()[-1], "in this folder to add it)")
bars = [b for b in bars if b[1] is not None]
col = ["#999" if "ESM-2 3B" != b[0] and not b[0].startswith(("BLOSUM", "PSSM", "Mean")) else "#e83" if b[0] == "ESM-2 3B" else "#c9a" if b[0].startswith("BLOSUM") else "#27a" for b in bars]
ax[0].bar(range(len(bars)), [b[1] for b in bars], color=col); ax[0].set_xticks(range(len(bars))); ax[0].set_xticklabels([b[0] for b in bars], rotation=60, ha="right", fontsize=8)
ax[0].set_ylabel("Spearman rho vs experiment\n(5,747 single mutants)"); ax[0].set_title("A  Per-variant prediction"); ax[0].axhline(0, c="k", lw=.5)
m = Q.merge(P[["pos", "esm_mean"]], on="pos"); lab = {41: "His41", 145: "Cys145", 117: "Cys117"}
for a, x, t, letter in [(ax[1], "identity_w95", "Conservation (weighted identity, 95% clusters)", "B"), (ax[2], "esm_mean", "ESM-2 35M mean masked score", "C")]:
    a.scatter(m[x], m.dms_mean, s=8, c="#555", alpha=.6)
    for p, n in lab.items():
        r = m[m.pos == p].iloc[0]; a.scatter(r[x], r.dms_mean, s=40, c="r"); a.annotate(n, (r[x], r.dms_mean), xytext=((-38, 12) if p == 41 else (5, 8) if p == 145 else (6, 4)), textcoords="offset points", fontsize=8)
    a.set_xlabel(t); a.set_ylabel("Mean experimental tolerance"); a.set_title(f"{letter}  Per-position, rho = {rho(m[x], m.dms_mean):.2f}")
plt.tight_layout(); plt.savefig("Fig1_ESM_vs_conservation.png", dpi=200); plt.close()
# ---- Figure 2: Cys117 and Cys116 by subgenus ----
s = pd.read_csv("step9_116_117_by_subgenus.csv"); s = s[s.subgenus.notna()]; s = s[~s.subgenus.astype(str).str.contains("nan|unassigned", na=False)]; s = s[s.n >= 1]
s = s.sort_values(["genus", "subgenus"]).reset_index(drop=True); x = np.arange(len(s))
fig, ax = plt.subplots(figsize=(12, 4.5)); ax.bar(x - .2, s.pct_C117, .4, label="Cys at residue 117", color="#27a"); ax.bar(x + .2, s.pct_C116, .4, label="Cys at residue 116", color="#e83")
ax.set_xticks(x); ax.set_xticklabels([f"{a} (n={n})" for a, n in zip(s.subgenus, s.n)], rotation=75, ha="right", fontsize=8)
for g in s.genus.unique():
    i = s.index[s.genus == g]; ax.axvspan(float(i.min()) - .5, float(i.max()) + .5, color=["#eef", "#efe", "#fee", "#ffe"][list(s.genus.unique()).index(g) % 4], zorder=0); ax.text(float(np.mean(i)), 108, g.replace("coronavirus", ""), ha="center", fontsize=9)
ax.set_ylabel("% of sequences"); ax.set_ylim(0, 125); ax.set_yticks([0, 20, 40, 60, 80, 100]); ax.legend(loc="upper center", ncol=2, fontsize=8, frameon=False); ax.set_title("Cys117 is lineage-restricted; Gamma and Delta carry Cys one position earlier (sequence counts, not species-weighted)")
plt.tight_layout(); plt.savefig("Fig2_Cys117_Cys116_by_subgenus.png", dpi=200); plt.close()
# ---- Figure 3: structure of residue 117 across the PDB ----
a = pd.read_csv("step2_pdb_wide_cys.csv"); b = pd.read_csv("step2b_altloc_check.csv")
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
ax[0].hist(b.d_min.dropna(), bins=40, color="#27a"); ax[0].axvline(2.05, c="r", ls="--"); ax[0].set_xlabel("Cys117 SG to Cys145 SG distance (A), closest conformer"); ax[0].set_ylabel("chains"); ax[0].set_title("A  %d chains; red = S-S bond (2.05 A)" % b.d_min.notna().sum(), fontsize=10)
sa = a.sasa_SG117.dropna(); ax[1].hist(sa, bins=40, color="#e83"); ax[1].set_xlabel("Solvent-accessible area of Cys117 SG (A^2)"); ax[1].set_title("B  %d of %d chains < 1 A^2 exposed" % ((sa < 1).sum(), len(sa)), fontsize=10)
f = v[v.pos == 117].sort_values("dms"); ax[2].barh(f.aa, f.dms, color="#555"); ax[2].set_xlabel("Experimental score, 1 = wild-type-like"); ax[2].set_title("C  Substitutions at residue 117", fontsize=10)
plt.tight_layout(); plt.savefig("Fig3_Cys117_structure_and_tolerance.png", dpi=200); plt.close()
# ---- Figure 4: what each predictor adds (block-held-out model) ----
rows = [("ESM-2 35M only", rho(v.esm, v.dms)), ("BLOSUM62 only", rho(v.blosum, v.dms)), ("ESM-2 3B only", rho(v.esm3b, v.dms)), ("PSSM only", rho(v.pssm, v.dms)), ("Gradient boosting, all features\n(20-residue blocks held out)", rho(v.pred, v.dms))]
fig, ax = plt.subplots(figsize=(6.5, 3.8)); ax.barh([r[0] for r in rows], [r[1] for r in rows], color=["#999", "#c9a", "#e83", "#27a", "#161"]); [ax.text(r[1] + (0.005 if r[1] >= 0 else -0.005), i, f"{r[1]:.2f}", va="center", ha="left" if r[1] >= 0 else "right", fontsize=8) for i, r in enumerate(rows)]; ax.set_xlim(-0.08, 0.62); ax.set_xlabel("Spearman rho (boosting: supervised; others: zero-shot)"); ax.set_title("Combined model vs single predictors", fontsize=10)
plt.tight_layout(); plt.savefig("Fig4_combined_model.png", dpi=200); plt.close()
# ---- Figure 5: classical conservation measures (step 7b) ----
t = pd.read_csv("step7b_conservation_methods.csv"); t = t[~t.measure.str.contains("DCA coupling")]; t["measure"] = t.measure.str.replace("(step 1c, reference)", "(program 03)", regex=False).str.replace(" (reference)", "", regex=False); t = t.sort_values(["level", t.columns[2]]); fig, ax = plt.subplots(figsize=(8, 4)); ax.barh(t.measure + " [" + t.level + "]", t.iloc[:, 2], color=["#27a" if l == "position" else "#e83" for l in t.level])
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color="#27a", label="per position (306 positions)"), Patch(color="#e83", label="per variant (5,747 variants)")], loc="upper right", fontsize=8, title="Level (not directly comparable)", title_fontsize=8)
ax.set_xlim(-0.02, 1.2); ax.set_xlabel("Spearman rho with experiment (positive = good)"); ax.set_title("Classical measures vs the experimental scan", fontsize=10); plt.tight_layout(); plt.savefig("Fig5_conservation_methods.png", dpi=200); plt.close()
print("wrote Fig1-Fig5 PNG files. Look at each one before using it.")
