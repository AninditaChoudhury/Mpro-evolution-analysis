# Program 49: Figure 1 with BOTH ESM-2 scoring modes in panel A (replaces program 40; panels B to D unchanged). Also rewrites FigureS3.
# Run:  py.exe -3.12 49_figure1_both_modes.py        (about 1 to 2 minutes)
# Needs in the same folder: 39_fig_common.py, step7b_variant_scores.csv, step1c_lm_scores.csv, step8_variant_predictions.csv,
#   step14a_uniform_wt_marginal.csv, step14c_masked_8M.csv, step14c_masked_35M.csv, step14c_masked_650M.csv, step14d_masked_3B_bf16.csv (steps 14a, 14c, 14d), step13_viral_assays.csv, elife_fig2-data1.xlsx,
#   table1_matched_readout.csv (written by program 46; run 46 first, or copy the file)
# Bootstrap: 1,000 resamples of positions in panels A, D and E. Hatches (PSSM backslash, DCA cross, 3B slash) keep bars distinct in greyscale.
# Also writes FigureS3 (readout sensitivity: former panel C of Figure 1, plus our scores against the mean of six vs the growth readout; needs table1_matched_readout.csv from program 46).
# Outputs: Figure1.png (600 dpi), Figure1.pdf, Figure1_preview.png, figure1_numbers.csv (every plotted number)
# Check (printed first): wild-type 8M 0.003, 35M -0.016, 650M 0.125, 3B 0.475; masked 8M 0.007, 35M -0.008, 650M 0.113, 3B 0.487; PSSM 0.499, DCA 0.447, BLOSUM62 0.218, ESM-1v -0.026. Stop if they differ.
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import importlib; C = importlib.import_module("39_fig_common"); globals().update({k: v for k, v in vars(C).items() if not k.startswith("_")})
a = pd.read_csv("step7b_variant_scores.csv"); lm = pd.read_csv("step1c_lm_scores.csv"); sp = pd.read_csv("step8_variant_predictions.csv")
A14 = pd.read_csv("step14a_uniform_wt_marginal.csv")[["pos", "aa", "8M_wtmarg", "35M_wtmarg"]].rename(columns={"8M_wtmarg": "ESM-2 8M", "35M_wtmarg": "ESM-2 35M"})   # wild-type marginal
mk = None
for sz, nm in [("8M", "ESM-2 8M masked"), ("35M", "ESM-2 35M masked"), ("650M", "ESM-2 650M masked")]:
    t = pd.read_csv("step14c_masked_%s.csv" % sz)[["pos", "aa", "esm_masked"]].rename(columns={"esm_masked": nm}); mk = t if mk is None else mk.merge(t, on=["pos", "aa"])
mk = mk.merge(pd.read_csv("step14d_masked_3B_bf16.csv")[["pos", "aa", "esm_masked"]].rename(columns={"esm_masked": "ESM-2 3B masked"}), on=["pos", "aa"])
d = a[["pos", "aa", "dms", "pssm", "dca", "blosum"]].merge(lm[["pos", "aa", "esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D", "esm1v_ensemble"]], on=["pos", "aa"]).merge(A14, on=["pos", "aa"]).merge(mk, on=["pos", "aa"])
d = d.rename(columns={"pssm": "PSSM", "dca": "Mean-field DCA", "blosum": "BLOSUM62", "esm2_t33_650M_UR50D": "ESM-2 650M", "esm2_t36_3B_UR50D": "ESM-2 3B", "esm1v_esm1v_ensemble": "ESM-1v ensemble", "esm1v_ensemble": "ESM-1v ensemble"})
d = d.dropna(); print("variants:", len(d), "positions:", d.pos.nunique())
order = ["ESM-2 8M", "ESM-2 8M masked", "ESM-2 35M", "ESM-2 35M masked", "ESM-2 650M", "ESM-2 650M masked", "ESM-2 3B", "ESM-2 3B masked", "ESM-1v ensemble", "BLOSUM62", "Mean-field DCA", "PSSM"]
est = {c: rho(d[c], d.dms) for c in order}; print({k: round(v, 3) for k, v in est.items()})
boot = pos_bootstrap(d, order); lo_hi = {c: ci(boot[c]) for c in order}
diff = boot["PSSM"] - boot["ESM-2 3B"]; dci = ci(diff); dest = est["PSSM"] - est["ESM-2 3B"]; print("PSSM minus 3B (wild-type marginal): %.3f (%.3f to %.3f)" % (dest, *dci))
# published ProteinGym values for the same assay (Mpro row of step13_viral_assays.csv)
V = pd.read_csv("step13_viral_assays.csv"); mp = V[V.DMS_id.str.contains("R1AB")].iloc[0]
pub = {"ESM-2 8M": mp["ESM2 (8M)"], "ESM-2 650M": mp["ESM2 (650M)"], "ESM-1v ensemble": mp["ESM-1v (ensemble)"], "ESM-2 3B": mp["ESM2 (3B)"]}
col = {c: OI["grey"] for c in order}; col["ESM-2 3B"] = OI["orange"]; col["ESM-2 3B masked"] = OI["orange"]; col["BLOSUM62"] = OI["purple"]; col["Mean-field DCA"] = OI["blue"]; col["PSSM"] = OI["blue"]
fig = plt.figure(figsize=(W2, 128 * MM)); gs = fig.add_gridspec(2, 6, hspace=0.7, wspace=1.9, left=0.07, right=0.995, top=0.93, bottom=0.09)
A = fig.add_subplot(gs[0, 0:4]); B = fig.add_subplot(gs[0, 4:6]); D = fig.add_subplot(gs[1, 0:3]); E = fig.add_subplot(gs[1, 3:6])
figS3 = plt.figure(figsize=(W2, 75 * MM)); Cc = figS3.add_subplot(1, 2, 1); Cb = figS3.add_subplot(1, 2, 2); figS3.subplots_adjust(left=0.08, right=0.99, top=0.9, bottom=0.28, wspace=0.3)   # readout sensitivity goes to Supplementary Figure S3
# ---- A: ESM-2 sizes in two scoring modes (filled = wild-type marginal, open = masked marginal), then the other scores
grp = [("ESM-2 8M", "ESM-2 8M masked"), ("ESM-2 35M", "ESM-2 35M masked"), ("ESM-2 650M", "ESM-2 650M masked"), ("ESM-2 3B", "ESM-2 3B masked")]
xpos = {}; labels = []; ticks = []
for g, (w_, m_) in enumerate(grp): xpos[w_] = g - 0.2; xpos[m_] = g + 0.2; ticks.append(g); labels.append(w_)
for k, c in enumerate(["ESM-1v ensemble", "BLOSUM62", "Mean-field DCA", "PSSM"]): xpos[c] = len(grp) + 0.4 + k; ticks.append(xpos[c]); labels.append(c)
HT = {"ESM-2 3B": "/", "BLOSUM62": ".", "Mean-field DCA": "x", "PSSM": "\\"}   # hatches so that bars differ in greyscale (filled bars only)
for c in order:
    xi = xpos[c]; wd = 0.36 if "ESM-2" in c else 0.7
    if c.endswith("masked"): A.bar(xi, est[c], width=wd, facecolor="white", edgecolor=col[c], linewidth=1.2, zorder=2)
    else:
        A.bar(xi, est[c], width=wd, color=col[c], zorder=2, edgecolor="white", linewidth=0)
        if c in HT: A.bar(xi, est[c], width=wd, color="none", hatch=HT[c], edgecolor=(1, 1, 1, 0.55), linewidth=0, zorder=2.5)
A.errorbar([xpos[c] for c in order], [est[c] for c in order], yerr=[[est[c] - lo_hi[c][0] for c in order], [lo_hi[c][1] - est[c] for c in order]], fmt="none", ecolor="k", elinewidth=0.7, capsize=1.6, zorder=3)
for c, v in pub.items(): A.scatter(xpos[c + " masked"] if (c + " masked") in xpos else xpos[c], v, marker="D", s=14, facecolor="white", edgecolor="k", linewidth=0.7, zorder=4, label="published value, same assay (ProteinGym)" if c == "ESM-2 8M" else None)
from matplotlib.patches import Patch
hh, ll = A.get_legend_handles_labels(); hh += [Patch(facecolor=OI["grey"], edgecolor="none"), Patch(facecolor="white", edgecolor=OI["grey"], linewidth=1.2)]; ll += ["wild-type marginal (filled)", "masked marginal (open; 3B in bfloat16)"]
A.axhline(0, color="k", lw=0.5); A.set_xticks(ticks); A.set_xticklabels(labels, rotation=40, ha="right"); A.set_ylabel("Spearman \u03c1 with experiment\n(5,747 variants)"); A.set_ylim(-0.1, 0.80)
A.legend(hh, ll, loc="upper left", handlelength=1.2, bbox_to_anchor=(0.0, 1.04), fontsize=6)
A.text(0.99, 0.93, "PSSM \u2212 ESM-2 3B (wild-type) = %.3f\n95%% interval %.3f to %.3f" % (dest, *dci), transform=A.transAxes, ha="right", va="top", fontsize=6.5)
letter(A, "A", dx=-0.075)
# ---- B
vm = V.drop(columns=["DMS_id", "molecule_name", "source_organism", "seq_len", "MSA_N_eff"]); vm = vm.apply(pd.to_numeric, errors="coerce")
mean31 = vm.mean(); nn = vm.notna().sum(); mpro = vm[V.DMS_id.str.contains("R1AB")].iloc[0]
o2 = mean31.sort_values().index.tolist(); yy = np.arange(len(o2))
B.barh(yy, [mean31[k] for k in o2], color=OI["lgrey"], height=0.7, label="mean of %d viral assays" % len(V))
B.scatter([mpro[k] for k in o2], yy, marker="o", s=14, color=OI["verm"], zorder=3, label="Mpro (this assay)")
B.set_yticks(yy); B.set_yticklabels(o2, fontsize=6); B.set_xlabel("Published Spearman \u03c1"); B.axvline(0, color="k", lw=0.5); B.legend(loc="upper center", fontsize=6, handlelength=1, frameon=False, ncol=2, bbox_to_anchor=(0.4, -0.2))
letter(B, "B", dx=-0.28)
# ---- C readouts
import os
def load(sheet):
    x = pd.read_excel("elife_fig2-data1.xlsx", sheet_name=sheet); x.columns = ["pos", "aa"] + list(x.columns[2:])
    x = x[pd.to_numeric(x.pos, errors="coerce").notna()]; x["aa"] = x.aa.astype(str).str.strip(); x = x[(x.aa.str.len() == 1) & (x.aa != "*")]; x["pos"] = x.pos.astype(int)
    return x.set_index(["pos", "aa"])["functional score (normalized)"].astype(float)
rd = {"FRET": ["FRET scores rep 1", "FRET scores rep 2"], "TF": ["TF scores rep 1", "TF scores rep 2"], "Growth": ["Growth scores rep 1", "Growth scores rep 2"]}
S = {k: pd.concat([load(s) for s in v], axis=1).mean(axis=1) for k, v in rd.items()}; S["Mean of six\n(paper)"] = pd.concat([load(s) for v in rd.values() for s in v], axis=1).mean(axis=1)
dd = d.set_index(["pos", "aa"]); rows = []
for k, s in S.items():
    j = dd.join(s.rename("t")).dropna(subset=["t"])
    for c in ["PSSM", "Mean-field DCA", "ESM-2 3B"]: rows.append((k.replace("\n", " "), c, len(j), spearmanr(j[c], j.t)[0]))
R = pd.DataFrame(rows, columns=["readout", "score", "n", "rho"]); print(R.round(3).to_string())
ks = list(S); w = 0.26
for i, (c, cl) in enumerate([("PSSM", OI["blue"]), ("Mean-field DCA", OI["sky"]), ("ESM-2 3B", OI["orange"])]):
    Cc.bar(np.arange(len(ks)) + (i - 1) * w, [R[(R.readout == k.replace("\n", " ")) & (R.score == c)].rho.iloc[0] for k in ks], w, color=cl, label=c, zorder=2, hatch=["\\", "x", "/"][i], edgecolor=(1, 1, 1, 0.55), linewidth=0)
Cc.set_xticks(np.arange(len(ks))); Cc.set_xticklabels(ks, fontsize=6); Cc.set_ylabel("Spearman \u03c1 with readout"); Cc.set_ylim(0, 0.62); Cc.legend(loc="upper center", ncol=3, fontsize=5.5, columnspacing=0.8, handlelength=1, bbox_to_anchor=(0.5, 1.12))
letter(Cc, "A", dx=-0.18)
# Supplementary panel B: our scores against the mean of six (5,747 variants) and against the growth readout alone on the 5,725 shared variants (program 46 output)
T1 = pd.read_csv("table1_matched_readout.csv"); xb = np.arange(len(T1))
Cb.bar(xb - 0.2, T1.rho_vs_mean_of_six_5747, 0.4, color=OI["blue"], label="mean of six readouts (5,747 variants)"); Cb.bar(xb + 0.2, T1.rho_vs_growth_shared, 0.4, color=OI["orange"], hatch="/", edgecolor=(1, 1, 1, 0.55), linewidth=0, label="growth readout (5,725 shared variants)")
Cb.axhline(0, color="k", lw=0.5); Cb.set_xticks(xb); Cb.set_xticklabels(T1.score, rotation=40, ha="right", fontsize=6); Cb.set_ylabel("Spearman \u03c1"); Cb.set_ylim(-0.08, 0.64); Cb.legend(fontsize=5.8, loc="upper left", ncol=2, columnspacing=0.8); letter(Cb, "B", dx=-0.18)
# ---- D, E mutant classes
cls = {**{k: "Hydrophobic" for k in "AVILMFWC"}, **{k: "Polar" for k in "STNQYH"}, **{k: "Charged" for k in "DEKR"}, "G": "Gly", "P": "Pro"}
d["mc"] = d.aa.map(cls); oc = ["Hydrophobic", "Polar", "Charged", "Gly", "Pro"]
pr = ["PSSM", "ESM-2 3B"]; cc = {"PSSM": OI["blue"], "ESM-2 3B": OI["orange"]}
sub = {c: d[d.mc == c].reset_index(drop=True) for c in oc}; res = {}
for c in oc:
    bt = pos_bootstrap(sub[c], pr, B=1000, seed=2)
    for p in pr: res[(c, p)] = (rho(sub[c][p], sub[c].dms), *ci(bt[p]))
for i, p in enumerate(pr):
    xs = np.arange(len(oc)) + (i - 0.5) * 0.36; v = [res[(c, p)][0] for c in oc]
    D.bar(xs, v, 0.36, color=cc[p], label=p, zorder=2, hatch={"PSSM": "\\", "ESM-2 3B": "/"}[p], edgecolor=(1, 1, 1, 0.55), linewidth=0); D.errorbar(xs, v, yerr=[[res[(c, p)][0] - res[(c, p)][1] for c in oc], [res[(c, p)][2] - res[(c, p)][0] for c in oc]], fmt="none", ecolor="k", elinewidth=0.6, capsize=1.5)
D.set_xticks(np.arange(len(oc))); D.set_xticklabels(["%s (n=%d)" % (c, len(sub[c])) for c in oc], fontsize=5.8, rotation=35, ha="right"); D.set_ylabel("Spearman \u03c1 within\nmutant class"); D.set_ylim(0, 0.75); D.legend(loc="upper left", fontsize=5.5, handlelength=1)
letter(D, "C", dx=-0.17)
for p in pr: d["b_" + p] = d[p].rank(pct=True) - d.dms.rank(pct=True)
rngE = np.random.default_rng(3)
def boot_mean(g, col):
    t = g.groupby("pos")[col].agg(["sum", "count"]); sm, ct = t["sum"].values, t["count"].values; n = len(sm)
    bs = [sm[i].sum() / ct[i].sum() for i in (rngE.integers(0, n, n) for _ in range(1000))]; return np.mean(g[col]), *np.percentile(bs, [2.5, 97.5])
biasres = {}
for i, p in enumerate(pr):
    xs = np.arange(len(oc)) + (i - 0.5) * 0.36; r_ = [boot_mean(d[d.mc == c], "b_" + p) for c in oc]
    for c, q in zip(oc, r_): biasres[(c, p)] = q
    E.bar(xs, [q[0] for q in r_], 0.36, color=cc[p], zorder=2, hatch={"PSSM": "\\", "ESM-2 3B": "/"}[p], edgecolor=(1, 1, 1, 0.55), linewidth=0); E.errorbar(xs, [q[0] for q in r_], yerr=[[q[0] - q[1] for q in r_], [q[2] - q[0] for q in r_]], fmt="none", ecolor="k", elinewidth=0.6, capsize=1.5)
E.axhline(0, color="k", lw=0.5); E.set_xticks(np.arange(len(oc))); E.set_xticklabels(oc, fontsize=5.8, rotation=30, ha="right"); E.set_ylabel("Mean rank difference\n(prediction \u2212 scan)"); E.text(0.02, 0.98, "above 0: predicted more\ntolerant than observed", transform=E.transAxes, fontsize=5.8, va="top", color="#444")
letter(E, "D", dx=-0.17)
save(fig, "Figure1"); save(figS3, "FigureS3")
pd.concat([pd.DataFrame({"panel": "A", "name": order, "rho": [est[c] for c in order], "lo": [lo_hi[c][0] for c in order], "hi": [lo_hi[c][1] for c in order]}), R.assign(panel="C"),
           pd.DataFrame([(c, p, *res[(c, p)]) for c in oc for p in pr], columns=["name", "score", "rho", "lo", "hi"]).assign(panel="D"), pd.DataFrame([(c, p, *biasres[(c, p)]) for c in oc for p in pr], columns=["name", "score", "rho", "lo", "hi"]).assign(panel="E_bias_in_rho_column")]).to_csv("figure1_numbers.csv", index=False)
