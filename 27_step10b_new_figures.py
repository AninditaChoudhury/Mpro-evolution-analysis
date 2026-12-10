# Step 10b: figures 6-8 for the new analyses (programs 22, 24, 25).
# Run: py step10b_new_figures.py       (needs step13_viral_assays.csv, step12_subgenus_summary.csv, step11b_multi_models.csv in the folder; pip install pandas numpy matplotlib)
# Outputs: Fig6_proteingym_viral_models.png, Fig7_dNdS_by_subgenus.png, Fig8_sulfur_distance_models.png
# Check: open each PNG; Fig 8 shows one dot per ESMFold model (4 species per subgenus).
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
v = pd.read_csv("step13_viral_assays.csv"); cols = [c for c in v.columns[5:]]
m = v[cols].mean().sort_values()
fig, ax = plt.subplots(figsize=(7, 4.5)); ax.barh(m.index, m.values, color=["#c0504d" if "ESM" in c else "#4f81bd" for c in m.index])
[ax.text(x + 0.005, i, f"{x:.2f}", va="center", fontsize=8) for i, x in enumerate(m.values)]; ax.set_xlabel("mean Spearman over 31 viral ProteinGym assays (published values)"); ax.set_title("Evolutionary models (blue) vs ESM models (red), viral assays"); plt.tight_layout(); plt.savefig("Fig6_proteingym_viral_models.png", dpi=200); plt.close()
s = pd.read_csv("step12_subgenus_summary.csv").sort_values("dN_dS_global")
fig, ax = plt.subplots(figsize=(7, 4.5)); ax.barh(s.subgenus, s.dN_dS_global, color="#4f81bd"); ax.axvline(1, color="k", ls="--"); ax.text(0.99, len(s) - 0.4, "neutral (dN/dS = 1)", ha="right", fontsize=8); ax.set_xlabel("global dN/dS within subgenus (1 = neutral)")
for i, (a, b) in enumerate(zip(s.dN_dS_global, s.sequences)): ax.text(a + 0.005, i, f"n={b}", va="center", fontsize=8)
ax.set_title("dN/dS below 1 in every subgenus (counting method)"); plt.tight_layout(); plt.savefig("Fig7_dNdS_by_subgenus.png", dpi=200); plt.close()
t = pd.read_csv("step11b_multi_models.csv"); fig, ax = plt.subplots(figsize=(7, 4.5)); order = list(t.subgenus.unique())
for i, sg in enumerate(order):
    d = t[t.subgenus == sg]; ax.scatter([i - 0.1] * len(d), d.SG117_to_refSG117_A, c="#4f81bd", label="Cys at 117" if i == 0 else None); ax.scatter([i + 0.1] * len(d), d.SG116_to_refSG117_A, c="#c0504d", label="Cys at 116" if i == 0 else None)
ax.set_xticks(range(len(order))); ax.set_xticklabels(order, rotation=30, ha="right"); ax.set_ylabel("distance of Cys sulfur to SARS-CoV-2 Cys117 sulfur (A)")
ax.axhline(2, color="grey", ls=":"); ax.text(len(order) - 0.5, 2.1, "2 A: same sulfur position", ha="right", fontsize=8, color="grey")
for i, sg in enumerate(order):
    if t[t.subgenus == sg][["SG117_to_refSG117_A", "SG116_to_refSG117_A"]].isna().all().all(): ax.text(i - 0.15, 4, "no Cys at 116\nor 117", ha="right", fontsize=8)
ax.legend(); ax.set_title("ESMFold models, 4 species per subgenus (predicted, not experimental)"); plt.tight_layout(); plt.savefig("Fig8_sulfur_distance_models.png", dpi=200); plt.close()
print("wrote Fig6, Fig7, Fig8")
