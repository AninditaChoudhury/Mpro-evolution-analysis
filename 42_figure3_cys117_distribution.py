# Program 42: Figure 3, Cys117 across coronaviruses and in the scan (panels A to E).
# Run:  py.exe -3.12 42_figure3_cys117_distribution.py       (about 20 seconds)
# Needs in the same folder: 39_fig_common.py, step9_116_117_by_subgenus.csv, step4_cys117_by_subgenus.csv, step1b_cys117_by_genus.csv, elife_fig2-data1.xlsx, step8_variant_predictions.csv
# Subgenera with fewer than 5 sequences (panel A) or organisms (panel B) are drawn light and hatched. Clustering thresholds: 95% and 80% identity (Section 2.2 of the manuscript).
# Outputs: Figure3.png (600 dpi), Figure3.pdf, Figure3_preview.png, figure3_numbers.csv, and FigureS2.png / FigureS2.pdf /
#   FigureS2_preview.png (the redundancy-sensitivity panel, Supplementary Figure S2)
# Check (printed): residue counts at position 117 must be C 934, A 217, S 193, T 6, X 2 (total 1,352); Ser 0.96, Thr 0.94, Ala 0.92, Val 0.46 in panel D.
import importlib, re, numpy as np, pandas as pd
C = importlib.import_module("39_fig_common"); globals().update({k: v for k, v in vars(C).items() if not k.startswith("_")})
from matplotlib.patches import Patch
GEN = {"Alpha": OI["sky"], "Beta": OI["verm"], "Gamma": OI["green"], "Delta": OI["purple"]}
fig = plt.figure(figsize=(W2, 170 * MM)); gs = fig.add_gridspec(3, 6, height_ratios=[0.9, 1, 1], hspace=0.95, wspace=2.0, left=0.07, right=0.995, top=0.965, bottom=0.06)
A = fig.add_subplot(gs[0, :]); B = fig.add_subplot(gs[1:, 0:2]); Cc = fig.add_subplot(gs[1:, 2:4]); D = fig.add_subplot(gs[1:, 4:6])
figS2 = plt.figure(figsize=(W1 * 1.35, 75 * MM)); E = figS2.add_subplot(111); figS2.subplots_adjust(left=0.15, right=0.98, top=0.88, bottom=0.27)   # clustering sensitivity goes to Supplementary Figure S2
# ---- A
s = pd.read_csv("step9_116_117_by_subgenus.csv"); s = s[s.subgenus.notna() & ~s.subgenus.astype(str).str.contains("nan|unassigned", na=False)]
s = s.sort_values(["genus", "subgenus"]).reset_index(drop=True); x = np.arange(len(s)); print("sequences in panel A:", int(s.n.sum()))
small = (s.n < 5).values   # subgenera with fewer than 5 sequences are drawn lighter and hatched
for xi, c117, c116, sm in zip(x, s.pct_C117, s.pct_C116, small):
    A.bar(xi - 0.2, c117, 0.4, color=OI["blue"], alpha=0.4 if sm else 1, hatch="//" if sm else None, edgecolor="white" if sm else "none", lw=0, zorder=2); A.bar(xi + 0.2, c116, 0.4, color=OI["orange"], alpha=0.4 if sm else 1, hatch="//" if sm else None, edgecolor="white" if sm else "none", lw=0, zorder=2)
A.bar(0, 0, color=OI["blue"], label="Cys at residue 117"); A.bar(0, 0, color=OI["orange"], label="Cys at residue 116"); A.bar(0, 0, color="#bbbbbb", hatch="//", edgecolor="white", lw=0, label="fewer than 5 sequences (light, hatched)")
A.set_xticks(x); A.set_xticklabels(["%s (n=%d)" % (q, n) for q, n in zip(s.subgenus, s.n)], rotation=70, ha="right", fontsize=5.8)
tint = {"Alphacoronavirus": "#EAF4FB", "Betacoronavirus": "#FBEDE6", "Gammacoronavirus": "#E7F5EF", "Deltacoronavirus": "#F6ECF2"}
for g in s.genus.unique():
    i = s.index[s.genus == g]; A.axvspan(i.min() - 0.5, i.max() + 0.5, color=tint.get(g, "#eee"), zorder=0); A.text(np.mean(i), 106, g.replace("coronavirus", ""), ha="center", fontsize=7)
A.set_ylabel("% of sequences"); A.set_ylim(0, 122); A.set_yticks([0, 20, 40, 60, 80, 100]); A.set_xlim(-0.7, len(s) - 0.3); A.legend(loc="lower center", ncol=3, bbox_to_anchor=(0.5, 1.02)); letter(A, "A", dx=-0.05)
# ---- B
T = pd.read_csv("step4_cys117_by_subgenus.csv").reset_index(drop=True); y = np.arange(len(T))
for yi, v_, g_, n_ in zip(y, T.pct_species_with_Cys117, T.genus, T.species_n): B.barh(yi, v_, color=GEN[g_], alpha=0.4 if n_ < 5 else 1, hatch="//" if n_ < 5 else None, edgecolor="white", lw=0, zorder=2)
B.set_yticks(y); B.set_yticklabels(["%s (n=%d)" % (q, n) for q, n in zip(T.subgenus, T.species_n)], fontsize=5.5); B.invert_yaxis()
B.set_xlabel("%% of organisms with Cys117\n(one vote per organism name; %d\norganisms with assigned subgenus;\nlight = fewer than 5 organisms)" % T.species_n.sum(), fontsize=6.5); B.set_xlim(0, 105)
B.legend(handles=[Patch(color=c, label=g) for g, c in GEN.items()], loc="lower right", fontsize=6, title="Genus", title_fontsize=6, handlelength=1); letter(B, "B", dx=-0.62)
print("species total:", int(T.species_n.sum()), " Betacoronavirus species with Cys117:", int(round((T[T.genus == "Beta"].pct_species_with_Cys117 / 100 * T[T.genus == "Beta"].species_n).sum())), "of", int(T[T.genus == "Beta"].species_n.sum()))
# ---- C
G = pd.read_csv("step1b_cys117_by_genus.csv"); comp = {}
for r in G.itertuples(): comp[r.genus.replace("coronavirus", "")] = {k: int(n_) for k, n_ in re.findall(r"'(\w)'\): (\d+)", r.residues_at_117)}
tot = {}; [tot.update({k: tot.get(k, 0) + n_}) for d_ in comp.values() for k, n_ in d_.items()]; comp["All"] = tot; print("residues at position 117, all sequences:", dict(sorted(tot.items())), "total", sum(tot.values()))
rcol = {"C": OI["blue"], "A": "#6b6b6b", "S": OI["yellow"], "T": "#000000", "X": OI["lgrey"]}; names = ["Alpha", "Beta", "Gamma", "Delta", "All"]; left = np.zeros(len(names))
for aa in ["C", "A", "S", "T", "X"]:
    f = np.array([comp[g_].get(aa, 0) / sum(comp[g_].values()) * 100 for g_ in names]); Cc.barh(range(len(names)), f, left=left, color=rcol[aa], label={"X": "unknown (X)"}.get(aa, aa), zorder=2, height=0.7)
    for yi_, (f_, l_) in enumerate(zip(f, left)):
        if f_ >= 8: Cc.text(l_ + f_ / 2, yi_, aa, ha="center", va="center", fontsize=6, fontweight="bold", color="black" if aa in ("S", "X") else "white", zorder=4)
    left += f
for i_, g_ in enumerate(names): Cc.text(101, i_, "n=%d" % sum(comp[g_].values()), va="center", fontsize=5.8)
Cc.set_yticks(range(len(names))); Cc.set_yticklabels(names); Cc.invert_yaxis(); Cc.set_xlim(0, 118); Cc.set_xticks([0, 25, 50, 75, 100]); Cc.set_xlabel("percent of sequences, residue at position 117", fontsize=6.5)
Cc.legend(ncol=5, fontsize=5.8, loc="lower center", bbox_to_anchor=(0.45, 1.0), columnspacing=0.8, handlelength=0.9)
Cc.text(0.5, -0.14, "Thr: %d of %d sequences" % (tot.get("T", 0), sum(tot.values())), transform=Cc.transAxes, fontsize=5.8, ha="center", color="#444"); letter(Cc, "C", dx=-0.3)
# ---- D (scan score at 117 with spread across the six readouts)
sh = ["FRET scores rep 1", "FRET scores rep 2", "TF scores rep 1", "TF scores rep 2", "Growth scores rep 1", "Growth scores rep 2"]
def load(sheet):
    x_ = pd.read_excel("elife_fig2-data1.xlsx", sheet_name=sheet); x_.columns = ["pos", "aa"] + list(x_.columns[2:]); x_ = x_[pd.to_numeric(x_.pos, errors="coerce").notna()]
    x_["aa"] = x_.aa.astype(str).str.strip(); x_ = x_[(x_.aa.str.len() == 1)]; x_["pos"] = x_.pos.astype(int); return x_[x_.pos == 117].set_index("aa")["functional score (normalized)"].astype(float)
S6 = pd.concat([load(h) for h in sh], axis=1); S6 = S6[S6.index != "*"]; mean6 = S6.mean(axis=1).sort_values(); stop = load(sh[0]).get("*", np.nan)
nature = {"A", "S", "T"}; cols_ = ["#333333" if a in nature else OI["lgrey"] for a in mean6.index]
D.barh(range(len(mean6)), mean6.values, color=cols_, zorder=2, height=0.75); D.scatter(S6.loc[mean6.index].values.ravel(), np.repeat(np.arange(len(mean6)), 6) + np.tile(np.linspace(-0.27, 0.27, 6), len(mean6)), s=3.5, color=OI["verm"], zorder=3, lw=0)   # dots spread vertically so that readouts with similar values stay visible
D.set_yticks(range(len(mean6))); D.set_yticklabels(mean6.index, fontsize=6); D.set_xlabel("Scan score at position 117\n(bars: mean; dots: six readouts;\n1 = wild-type-like, 0 = null)", fontsize=6.5); D.axvline(1, color="k", ls=":", lw=0.6)
D.legend(handles=[Patch(color="#333333", label="found in other\ncoronaviruses"), Patch(color=OI["lgrey"], label="not found")], loc="lower right", fontsize=6, handlelength=1); letter(D, "D", dx=-0.3)
print("scan at 117:", {a: round(mean6[a], 2) for a in ["S", "T", "A", "V"]}, " (dots = six readouts)")
# ---- E
x0 = np.arange(4); w = 0.26
for k, (colname, lab_, cl) in enumerate([("Cys117_pct_raw", "all sequences", OI["lgrey"]), ("Cys117_pct_clusters95", "95% clusters", OI["sky"]), ("Cys117_pct_clusters80", "80% clusters", OI["blue"])]):
    E.bar(x0 + (k - 1) * w, G[colname], w, color=cl, label=lab_, zorder=2)
[E.text(i_, 2, "0%", ha="center", fontsize=6) for i_, r in enumerate(G.itertuples()) if r.Cys117_pct_raw == 0 and r.Cys117_pct_clusters80 == 0]
E.set_xticks(x0); E.set_xticklabels(["Alpha\n(%d/%d/%d)" % (r.sequences, r.clusters95, r.clusters80) if i_ == 0 else "%s\n(%d/%d/%d)" % (r.genus.replace("coronavirus", ""), r.sequences, r.clusters95, r.clusters80) for i_, r in enumerate(G.itertuples())], fontsize=5.5)
E.set_ylabel("% with Cys at 117"); E.set_ylim(0, 112); E.legend(fontsize=5.8, ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0), columnspacing=0.8, handlelength=0.9)
E.text(0.5, -0.3, "In brackets: sequences / 95% clusters / 80% clusters", transform=E.transAxes, fontsize=5.5, ha="center", color="#444"); letter(E, "A", dx=-0.2)
save(fig, "Figure3"); save(figS2, "FigureS2")
pd.concat([s.assign(panel="A"), T.assign(panel="B"), G.assign(panel="E")]).to_csv("figure3_numbers.csv", index=False); mean6.rename("scan_mean6").to_csv("figure3_panelD_scores.csv")
