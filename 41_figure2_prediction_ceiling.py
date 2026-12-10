# Program 41: Figure 2, Ceiling of prediction and where it fails (panels A to E).
# Run:  py.exe -3.12 41_figure2_prediction_ceiling.py       (about 4 to 8 minutes: refits the gradient-boosting model for 3 block sizes x seeds x 2 feature sets)
# Needs in the same folder: 39_fig_common.py, step7b_conservation_methods.csv, step1b_per_position.csv, step8_variant_predictions.csv, step7b_variant_scores.csv, step1c_lm_scores.csv, 6M2Q.pdb
# Needs packages: pandas numpy scipy matplotlib scikit-learn
# Bootstrap: 1,000 resamples of positions in panels A and D. Panel C is truncated at 0.49 and says so on the figure.
# Outputs: Figure2.png (600 dpi), Figure2.pdf, Figure2_preview.png, figure2_numbers.csv, figure2_supervised_runs.csv
# Check (printed): seed 0, 20-residue blocks must give 0.532 with all features and 0.519 without ESM; the seed ranges reported in Section 3.4 of the manuscript are printed next to the recomputed ranges.
# 4 Dec 2026, label pass 2: panel E y-limit extended (-0.66 to -0.80) so the 33/34 labels sit clear of the x-axis tick labels; no computed output changes.
# 4 Dec 2026, label pass: only the panel E label offsets changed (labels 33/34, 295/298 and any pair closer than 14 positions now sit wider apart). All computed outputs (figure2_numbers.csv, figure2_supervised_runs.csv, figure2_position_residuals.csv, all printed values) are unchanged.
import importlib, numpy as np, pandas as pd, sys
C = importlib.import_module("39_fig_common"); globals().update({k: v for k, v in vars(C).items() if not k.startswith("_")})
from scipy.spatial import cKDTree
from sklearn.ensemble import GradientBoostingRegressor
v = pd.read_csv("step8_variant_predictions.csv"); v = v.dropna(subset=["dms", "pssm", "esm3b"]).reset_index(drop=True)
print("variants:", len(v))
# ---------------- supervised runs (panel C) ----------------
ESM = [c for c in ["esm", "esm3b"] if c in v.columns]; ALL = ["esm", "esm3b", "blosum", "f_all", "f_nobeta", "f_wt_all", "pssm", "dca"]; NOESM = [c for c in ALL if c not in ESM]
def gbm(feats, bs, seed):
    blk = (v.pos.values - 1) // bs; pred = np.zeros(len(v))
    for b in np.unique(blk):
        tr, te = blk != b, blk == b
        pred[te] = GradientBoostingRegressor(n_estimators=200, max_depth=3, learning_rate=0.05, subsample=0.8, random_state=seed).fit(v.loc[tr, feats], v.dms[tr]).predict(v.loc[te, feats])
    return rho(pred, v.dms), pred
plan = {10: 5, 20: 5, 40: 3}; runs = []
import os, time, pickle
T0 = time.time(); LIMIT = float(os.environ.get("FIG2_MAX_SECONDS", "1e9"))     # optional time limit; results are cached, just run again
cache = pickle.load(open("figure2_cache.pkl", "rb")) if os.path.exists("figure2_cache.pkl") else {}
for bs, ns in plan.items():
    for sd in range(ns):
        for fs, feats in (("all", ALL), ("noesm", NOESM)):
            if (bs, sd, fs) not in cache:
                if time.time() - T0 > LIMIT: pickle.dump(cache, open("figure2_cache.pkl", "wb")); print("time limit reached, %d of %d runs cached; run again" % (len(cache), 26)); sys.exit(0)
                cache[(bs, sd, fs)] = gbm(feats, bs, sd); pickle.dump(cache, open("figure2_cache.pkl", "wb"))
        runs.append((bs, sd, cache[(bs, sd, "all")][0], cache[(bs, sd, "noesm")][0])); print("block %d seed %d: with ESM %.3f, without %.3f" % (bs, sd, runs[-1][2], runs[-1][3])); sys.stdout.flush()
pickle.dump(cache, open("figure2_cache.pkl", "wb")); pred20 = cache[(20, 0, "all")][1]
R = pd.DataFrame(runs, columns=["block", "seed", "with_ESM", "without_ESM"]); R.to_csv("figure2_supervised_runs.csv", index=False)
ms = {10: ((0.546, 0.550), (0.521, 0.526)), 20: ((0.527, 0.532), (0.516, 0.519)), 40: ((0.535, 0.540), (0.520, 0.522))}
for bs in plan:
    g = R[R.block == bs]; print("block %d recomputed with %.3f-%.3f / without %.3f-%.3f ; manuscript Section 3.4 %s" % (bs, g.with_ESM.min(), g.with_ESM.max(), g.without_ESM.min(), g.without_ESM.max(), ms[bs]))
v["sup"] = pred20
# ---------------- structure classes (panel D, E) ----------------
three = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
maxasa = {'A':129,'R':274,'N':195,'D':193,'C':167,'Q':225,'E':223,'G':104,'H':224,'I':197,'L':201,'K':236,'M':224,'F':240,'P':159,'S':155,'T':172,'W':285,'Y':263,'V':174}
rad = {'C':1.70,'N':1.55,'O':1.52,'S':1.80}; atoms = []
for l in open("6M2Q.pdb"):
    if l.startswith("ATOM") and l[16] in " A":
        el = (l[76:78].strip() or l[12:14].strip()[0])
        if el != "H": atoms.append((int(l[22:26]), l[17:20], l[12:16].strip(), float(l[30:38]), float(l[38:46]), float(l[46:54]), el))
xyz = np.array([a[3:6] for a in atoms]); rr = np.array([rad.get(a[6], 1.7) for a in atoms]) + 1.4
n = 400; i = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i; sph = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
tree = cKDTree(xyz); sasa = np.zeros(len(atoms))
for k in range(len(atoms)):
    pts = xyz[k] + sph * rr[k]; nb = [j for j in tree.query_ball_point(xyz[k], rr[k] + rr.max()) if j != k]; free = np.ones(n, bool)
    for j in nb: free &= np.linalg.norm(pts - xyz[j], axis=1) >= rr[j]
    sasa[k] = free.mean() * 4 * np.pi * rr[k] ** 2
res = pd.DataFrame(atoms, columns=["pos", "rn", "an", "x", "y", "z", "el"]); res["sasa"] = sasa; g = res.groupby("pos")
rsa = (g.sasa.sum() / g.rn.first().map(lambda t: maxasa[three[t]])).clip(upper=1.0)
sg = res[(res.pos == 145) & (res.an == "SG")][["x", "y", "z"]].values[0]; dsg = res.assign(d=np.linalg.norm(res[["x", "y", "z"]].values - sg, axis=1)).groupby("pos").d.min()
M = []; cur = []
for l in open("6M2Q.pdb"):
    if l.startswith("REMARK 350   BIOMT"):
        p = l.split(); cur.append([float(t) for t in p[4:8]])
        if len(cur) == 3: M.append(np.array(cur)); cur = []
mate = xyz @ M[1][:, :3].T + M[1][:, 3]; iface = set(atoms[k][0] for k, h in enumerate(cKDTree(mate).query_ball_point(xyz, 4.0)) if h)
pos = pd.DataFrame({"rsa": rsa, "d_sg": dsg}).reset_index()
pos["cls"] = np.where(pos.pos.isin([41, 145]), "Catalytic dyad", np.where(pos.pos.isin(iface), "Dimer interface", np.where(pos.d_sg <= 8, "Active-site vicinity", np.where(pos.rsa < 0.2, "Other buried", "Other surface"))))
v = v.merge(pos[["pos", "rsa", "cls"]], on="pos", how="left"); print("variants without structure position:", int(v.cls.isna().sum())); vs = v.dropna(subset=["cls"]).reset_index(drop=True)
# ---------------- figure ----------------
fig = plt.figure(figsize=(W2, 156 * MM)); gs = fig.add_gridspec(3, 6, hspace=1.05, wspace=1.8, left=0.085, right=0.995, top=0.96, bottom=0.10)
A = fig.add_subplot(gs[0, 0:4]); B = fig.add_subplot(gs[0, 4:6]); Cc = fig.add_subplot(gs[1, 0:3]); D = fig.add_subplot(gs[1, 3:6]); E = fig.add_subplot(gs[2, 0:6])
# A
cm = pd.read_csv("step7b_conservation_methods.csv"); cm.columns = ["measure", "level", "rho", "n"]
lab = {"identity (weighted, gap-penalised)": "Identity", "Shannon entropy conservation (gap-penalised)": "Entropy", "Jensen-Shannon divergence (gap-penalised)": "JS divergence", "IQ-TREE site rate (conserved = LOW rate)": "IQ-TREE rate", "DCA coupling strength (top 10, APC)": "DCA coupling\nstrength", "PSSM log-odds (weighted profile)": "PSSM", "mean-field DCA energy change": "DCA energy", "BLOSUM62 (reference)": "BLOSUM62", "ESM-2 3B (step 1c, reference)": "ESM-2 3B"}
cm["name"] = cm.measure.map(lab); pp = cm[cm.level == "position"].reset_index(drop=True); pv = cm[cm.level == "variant"].reset_index(drop=True)
def fz(r, nn): z = np.arctanh(r); s = 1.06 / np.sqrt(nn - 3); return np.tanh(z - 1.96 * s), np.tanh(z + 1.96 * s)   # approximate Fisher-z interval, positions treated as independent
d3 = vs[["pos", "dms", "pssm", "dca", "blosum", "esm3b"]].copy(); bt = pos_bootstrap(d3, ["pssm", "dca", "blosum", "esm3b"], B=1000, seed=4); mapv = {"PSSM": "pssm", "DCA energy": "dca", "BLOSUM62": "blosum", "ESM-2 3B": "esm3b"}
xs1 = np.arange(len(pp)); lo1 = [fz(r, nn) for r, nn in zip(pp.rho, pp.n)]
A.bar(xs1, pp.rho, color=OI["sky"], width=0.7, zorder=2); A.errorbar(xs1, pp.rho, yerr=[[r - l[0] for r, l in zip(pp.rho, lo1)], [l[1] - r for r, l in zip(pp.rho, lo1)]], fmt="none", ecolor="k", elinewidth=0.6, capsize=1.5)
xs2 = np.arange(len(pv)) + len(pp) + 0.8; lo2 = [ci(bt[mapv[nm]]) for nm in pv.name]
A.bar(xs2, pv.rho, color=OI["orange"], width=0.7, zorder=2); A.errorbar(xs2, pv.rho, yerr=[[r - l[0] for r, l in zip(pv.rho, lo2)], [l[1] - r for r, l in zip(pv.rho, lo2)]], fmt="none", ecolor="k", elinewidth=0.6, capsize=1.5)
A.set_xticks(list(xs1) + list(xs2)); A.set_xticklabels(list(pp.name) + list(pv.name), rotation=40, ha="right", fontsize=6); A.axhline(0, color="k", lw=0.5); A.set_ylabel("Spearman \u03c1 with experiment\n(positive = agrees)")
A.annotate("plotted as %.2f\n(rho is %+.2f)" % (pp.rho.iloc[4], -pp.rho.iloc[4]), (4, pp.rho.iloc[4]), xytext=(4, pp.rho.iloc[4] - 0.17), ha="center", va="top", fontsize=5.8, color="k", arrowprops=None); A.set_ylim(-0.92, 0.85); A.text(np.mean(xs1), 0.80, "Per position (n = 303)", ha="center", fontsize=6.5, color=OI["blue"]); A.text(np.mean(xs2), 0.80, "Per variant (n = 5,747)", ha="center", fontsize=6.5, color=OI["verm"])
A.text(0.0, -0.62, "Whiskers: approximate 95% Fisher-z interval (per position); 95% bootstrap (1,000 resamples) over positions (per variant). The two levels are not directly comparable.", transform=A.transAxes, fontsize=5.5, color="#444", va="top")
letter(A, "A", dx=-0.08)
# B
Q = pd.read_csv("step1b_per_position.csv").rename(columns={"Unnamed: 0": "pos"}); Q = Q.dropna(subset=["identity_w95", "dms_mean"]); r_b = rho(Q.identity_w95, Q.dms_mean)
B.scatter(Q.identity_w95, Q.dms_mean, s=4, color=OI["grey"], alpha=0.7, lw=0, zorder=1)
for p, nm, dx, dy in [(41, "His41", -22, 6), (145, "Cys145", 4, 6), (117, "Cys117", 5, 3)]:
    q = Q[Q.pos == p].iloc[0]; B.scatter(q.identity_w95, q.dms_mean, s=16, color=OI["verm"], zorder=3); B.annotate(nm, (q.identity_w95, q.dms_mean), xytext=(dx, dy), textcoords="offset points", fontsize=6)
B.set_xlabel("Conservation (weighted identity,\n95%% clusters)\n\u03c1 = %.2f, n = %d positions" % (r_b, len(Q)), fontsize=6.5); B.set_ylabel("Mean tolerance per position"); letter(B, "B", dx=-0.38)
# C
ref = {"PSSM": rho(v.pssm, v.dms), "ESM-2 3B": rho(v.esm3b, v.dms)}
for j, bs in enumerate(plan):
    g_ = R[R.block == bs]
    for k, (colm, cl, off) in enumerate([("without_ESM", OI["sky"], -0.17), ("with_ESM", OI["blue"], 0.17)]):
        Cc.bar(j + off, (g_[colm].min() + g_[colm].max()) / 2 - 0.0, 0.3, color="none")  # spacer, no fill
        Cc.vlines(j + off, g_[colm].min(), g_[colm].max(), color=cl, lw=5, zorder=2); Cc.scatter([j + off] * len(g_), g_[colm], s=7, color="k", zorder=3, lw=0)
Cc.axhline(ref["PSSM"], color=OI["verm"], ls="--", lw=0.8); Cc.text(2.45, ref["PSSM"] + 0.002, "PSSM alone %.3f" % ref["PSSM"], ha="right", va="bottom", fontsize=6, color=OI["verm"])
Cc.set_xticks(range(3)); Cc.set_xticklabels(["%d-residue blocks\n(%d seeds)" % (bs, n_) for bs, n_ in plan.items()]); Cc.set_ylabel("Spearman \u03c1, held-out blocks"); Cc.set_ylim(0.49, 0.57); Cc.set_xlim(-0.5, 2.5); Cc.text(0.0, -0.30, "y axis starts at 0.49 (truncated): differences are about 0.01 to 0.05", transform=Cc.transAxes, fontsize=5.5, color="#444", va="top"); Cc.plot([-0.015, 0.015], [-0.01, 0.01], transform=Cc.transAxes, color="k", lw=0.8, clip_on=False); Cc.plot([-0.015, 0.015], [0.01, 0.03], transform=Cc.transAxes, color="k", lw=0.8, clip_on=False)
Cc.plot([], [], color=OI["blue"], lw=5, label="all features"); Cc.plot([], [], color=OI["sky"], lw=5, label="without ESM features"); Cc.legend(loc="upper right", fontsize=6, bbox_to_anchor=(1.0, 1.02), handlelength=1.2)
letter(Cc, "C", dx=-0.2)
# D
classes = ["Active-site vicinity", "Dimer interface", "Other buried", "Other surface"]; sub = {c: vs[vs.cls == c].reset_index(drop=True) for c in classes}
pr = [("PSSM", "pssm", OI["blue"]), ("ESM-2 3B", "esm3b", OI["orange"]), ("Supervised", "sup", OI["green"])]; Dn = {}
for c in classes:
    bt = pos_bootstrap(sub[c].assign(sup=sub[c].sup), [p[1] for p in pr], B=1000, seed=5)
    for nm, col_, _ in pr: Dn[(c, nm)] = (rho(sub[c][col_], sub[c].dms), *ci(bt[col_]))
for k, (nm, col_, cl) in enumerate(pr):
    xs = np.arange(len(classes)) + (k - 1) * 0.27; val = [Dn[(c, nm)][0] for c in classes]
    D.bar(xs, val, 0.27, color=cl, label=nm, zorder=2); D.errorbar(xs, val, yerr=[[Dn[(c, nm)][0] - Dn[(c, nm)][1] for c in classes], [Dn[(c, nm)][2] - Dn[(c, nm)][0] for c in classes]], fmt="none", ecolor="k", elinewidth=0.6, capsize=1.2)
D.set_xticks(range(len(classes))); D.set_xticklabels(["%s\n%d pos., SD %.2f" % (c, sub[c].pos.nunique(), sub[c].dms.std()) for c in classes], fontsize=5.3); D.set_ylabel("Spearman \u03c1 within class"); D.axhline(0, color="k", lw=0.5); D.legend(loc="upper left", fontsize=5.5, ncol=3, columnspacing=0.6, handlelength=1, bbox_to_anchor=(0, 1.1)); D.set_ylim(-0.1, 0.8)
letter(D, "D", dx=-0.2)
# E
for p_, c_ in [("pssm", "r_p"), ("esm3b", "r_e"), ("sup", "r_s")]: vs[c_] = vs[p_].rank(pct=True) - vs.dms.rank(pct=True)
pp2 = vs.groupby("pos").agg(dms=("dms", "mean"), rsa=("rsa", "first"), cls=("cls", "first"), r=("r_p", "mean"), r2=("r_e", "mean"), r3=("r_s", "mean")).reset_index(); pp2["res"] = pp2[["r", "r2", "r3"]].mean(axis=1)
ccol = {"Catalytic dyad": OI["verm"], "Active-site vicinity": OI["purple"], "Dimer interface": OI["green"], "Other buried": OI["blue"], "Other surface": OI["orange"]}
mk_ = {"Catalytic dyad": "*", "Active-site vicinity": "D", "Dimer interface": "s", "Other buried": "o", "Other surface": "^"}   # marker shapes as well as colours (colour-blind and greyscale safe)
for c, g_ in pp2.groupby("cls"): E.scatter(g_.pos, g_.res, s=24 if c == "Catalytic dyad" else 13, marker=mk_[c], color=ccol[c], label="%s (%d)" % (c, len(g_)), lw=0, zorder=2)
E.axhline(0, color="k", lw=0.5); top = pp2.reindex(pp2.res.abs().sort_values(ascending=False).index).head(10)
OFF = {33: (-20, -16), 34: (18, -16), 197: (18, 10), 200: (-16, 12), 295: (-22, 13), 298: (20, 13), 111: (-11, 10), 12: (10, 9), 173: (-3, 17), 129: (12, 10)}
prev = None
for _, r_ in top.sort_values("pos").iterrows():
    px = int(r_.pos); o = OFF.get(px, (9, 9) if r_.res >= 0 else (9, -12))
    if prev is not None and px - prev[0] < 14 and (o[0] > 0) == (prev[1][0] > 0):
        o = (-o[0], o[1] + (5 if o[1] > 0 else -5))
    E.annotate(str(px), (r_.pos, r_.res), xytext=o, textcoords="offset points", fontsize=5.5, ha="center", arrowprops=dict(arrowstyle="-", lw=0.3, color="#666"))
    prev = (px, o)
E.set_xlabel("Residue number in Mpro"); E.set_ylabel("Rank difference\n(prediction \u2212 scan)", fontsize=6.5); E.legend(loc="upper center", ncol=5, fontsize=5.8, columnspacing=0.8, handlelength=0.8, bbox_to_anchor=(0.5, 1.2)); E.set_xlim(1, 306); E.set_ylim(-0.80, 0.84)
rs = spearmanr(pp2.rsa, pp2.res); ra = spearmanr(pp2.rsa, pp2.res.abs()); print("residual vs RSA: rho %.3f p %.3g ; |residual| vs RSA: rho %.3f p %.3g" % (rs[0], rs[1], ra[0], ra[1]))
E.text(0.0, -0.36, "Rank difference is the mean of PSSM, ESM-2 3B, supervised. signed residual vs relative SASA: \u03c1 = %.2f; absolute residual vs SASA: \u03c1 = %.2f (n = %d positions)" % (rs[0], ra[0], len(pp2)), transform=E.transAxes, ha="left", va="top", fontsize=5.8, color="#444")
letter(E, "E", dx=-0.09, dy=1.12)
save(fig, "Figure2")
out = [("A", r.name, r.level, r.rho) for r in cm.itertuples()] + [("D", c, nm, *Dn[(c, nm)]) for c in classes for nm, _, _ in pr]
pd.DataFrame(out, columns=["panel", "measure", "item", "rho", "lo", "hi"]).to_csv("figure2_numbers.csv", index=False); pp2.to_csv("figure2_position_residuals.csv", index=False)
print(pd.DataFrame([(c, nm, *np.round(Dn[(c, nm)], 3)) for c in classes for nm, _, _ in pr], columns=["class", "score", "rho", "lo", "hi"]).to_string())
print("top residual positions:", top[["pos", "cls", "res"]].round(2).to_dict("records"))
