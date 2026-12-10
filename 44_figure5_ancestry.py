# Program 44: Figure 5, Ancestry of residue 117 and selection (panels A to D).
# Run:  py.exe -3.12 44_figure5_ancestry.py        (a few seconds)
# Needs: 39_fig_common.py, step6b_ancestral_summary.csv, step6b_window_agreement.csv, step12_subgenus_summary.csv
# Needed for panel C: step6d_robustness_summary.csv from program 47.
# Optional (panel A): step6_iq.treefile and step6_rooted.fasta from your step 6 run. If they are missing, panel A prints a clear "waiting for files" note instead of a tree.
# Without step6d_robustness_summary.csv panel C prints a clear note instead of bars (program 47 writes it; copy the file if you do not run 47).
# Outputs: Figure5.png (600 dpi), Figure5.pdf, Figure5_preview.png, figure5_numbers.csv
# Check: panel B reproduces step6b_ancestral_summary.csv; panel D values 0.042 (Sarbecovirus) to 0.286 (Setracovirus).
import importlib, ast, os, numpy as np, pandas as pd
C = importlib.import_module("39_fig_common"); globals().update({k: v for k, v in vars(C).items() if not k.startswith("_")})
fig = plt.figure(figsize=(W2, 190 * MM)); gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.35], hspace=0.5, wspace=0.62, left=0.075, right=0.99, top=0.96, bottom=0.08)
A, B, Cx, D = [fig.add_subplot(gs[i, j]) for i, j in ((0, 0), (0, 1), (1, 0), (1, 1))]
# ---- A: tree (needs step6 files)
def parse_newick(s):
    s = s.strip().rstrip(";"); pos = 0
    def node():
        nonlocal pos
        ch = []
        if s[pos] == "(":
            pos += 1
            while True:
                ch.append(node())
                if s[pos] == ",": pos += 1; continue
                if s[pos] == ")": pos += 1; break
        j = pos
        while pos < len(s) and s[pos] not in ",():": pos += 1
        name = s[j:pos]; bl = 0.0
        if pos < len(s) and s[pos] == ":":
            pos += 1; j = pos
            while pos < len(s) and s[pos] not in ",()": pos += 1
            bl = float(s[j:pos])
        return {"name": name, "bl": bl, "ch": ch}
    return node()
if os.path.exists("step6_iq.treefile") and os.path.exists("step6_rooted.fasta"):
    seqs = {}; nm = None
    for l in open("step6_rooted.fasta"):
        l = l.strip()
        if l.startswith(">"): nm = l[1:].split()[0]; seqs[nm] = ""
        elif nm: seqs[nm] += l
    col = int(os.environ.get("CYS117_COL0", "122"))  # 0-based alignment column of Cys117 in the 990-column alignment; check it matches your step6 alignment
    tree = parse_newick(open("step6_iq.treefile").read()); ys = []
    def lay(n, x):
        n["x"] = x + n["bl"]
        if not n["ch"]: n["y"] = len(ys); ys.append(n["y"]); return
        for c in n["ch"]: lay(c, n["x"])
        n["y"] = np.mean([c["y"] for c in n["ch"]])
    lay(tree, 0.0); cmap = {"C": OI["verm"], "S": OI["green"], "A": OI["blue"]}
    def draw(n):
        for c in n["ch"]:
            A.plot([n["x"], n["x"], c["x"]], [n["y"], c["y"], c["y"]], color=OI["grey"], lw=0.3); draw(c)
        if not n["ch"]:
            r = seqs.get(n["name"], "-" * (col + 1))[col]; mk = {"Alpha": "o", "Beta": "s", "Gamma": "^", "Delta": "D"}.get(n["name"].split("_")[-1].replace("coronavirus", ""), "*"); A.plot(n["x"], n["y"], mk, ms=(3.2 if mk == "*" else 2.2), color=cmap.get(r, "#bbbbbb"), mew=0)
    draw(tree); A.set_yticks([]); A.set_xlabel("Substitutions per site"); [A.spines[s].set_visible(False) for s in ("left", "right", "top")]
    for r, c_ in cmap.items(): A.plot([], [], "o", ms=3.5, color=c_, label=r)
    A.plot([], [], "o", ms=3.5, color="#bbbbbb", label="other/gap")
    for mk_, lb_ in (("o", "Alpha"), ("s", "Beta"), ("^", "Gamma"), ("D", "Delta"), ("*", "outgroup")): A.plot([], [], mk_, color="#555555", ms=3.5, label=lb_)
    A.legend(fontsize=5.5, title="Residue 117 (colour) and genus (shape)", title_fontsize=5.8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=5, columnspacing=0.8, handletextpad=0.2)
    A.text(0.0, -0.42, "%d tips: %d coronavirus sequences (95%% identity representatives) and %d outgroups" % (len(ys), sum(1 for k_ in seqs if not k_.startswith("OUT_")), sum(1 for k_ in seqs if k_.startswith("OUT_"))), transform=A.transAxes, fontsize=5.5, color="#444")
    print("Panel A drawn from your step6 files (tip colour = residue at alignment column index %d)." % col)
else:
    A.axis("off"); A.text(0.5, 0.5, "Tree of all sequences,\ntips coloured by residue 117\n\nNOT DRAWN: waiting for\nstep6_iq.treefile and step6_rooted.fasta", ha="center", va="center", fontsize=7, transform=A.transAxes, bbox=dict(boxstyle="round", fc="#f2f2f2", ec=OI["grey"]))
    print("Panel A: placeholder (step6 files not found).")
letter(A, "A", dx=-0.02, dy=1.0)
# ---- B: root posteriors
s = pd.read_csv("step6b_ancestral_summary.csv"); s["post"] = s.posterior.apply(ast.literal_eval)
nodes = ["all coronaviruses", "Alpha+Gamma+Delta", "Gamma+Delta"]; variants = list(dict.fromkeys(s.alignment)); resc = {"C": OI["verm"], "S": OI["green"], "A": OI["blue"], "R": OI["orange"]}
w = 0.2
for vi, v in enumerate(variants):
    for ni, nd in enumerate(nodes):
        p = s[(s.alignment == v) & (s.ancestor == nd)].post.iloc[0]; bot = 0; x = ni * 1.6 + (vi - (len(variants) - 1) / 2) * (w + 0.03)
        for r, pr in sorted(p.items(), key=lambda kv: -kv[1]):
            if pr <= 0: continue
            B.bar(x, pr, w, bottom=bot, color=resc.get(r, OI["grey"]), edgecolor="white", lw=0.3); 
            if pr >= 0.12: B.text(x, bot + pr / 2, r, ha="center", va="center", fontsize=8, color="white", fontweight="bold")
            bot += pr
        B.text(x, -0.05, str(vi + 1), ha="center", va="top", fontsize=5, color="#555", clip_on=False)
B.set_xticks([0, 1.6, 3.2]); B.set_xticklabels(["All\ncoronaviruses", "Alpha + Gamma\n+ Delta", "Gamma + Delta"], fontsize=6.5); B.set_ylabel("Posterior of the residue at 117"); B.set_ylim(0, 1.0); B.tick_params(axis="x", pad=13)
dec = lambda v: {"Gamma": "Gamma", "Embeco": "Embecovirus", "SARS2": "SARS-CoV-2"}[v.split("_")[0]] + " alignment, gap penalties " + {"10_0p5": "-10/-0.5", "6_1p0": "-6/-1.0"}[v.split("_", 1)[1]]
B.text(0.0, -0.2, "Six bars per node, left to right (reference used to align the outgroups, gap open/extend):\n" + "\n".join("%d. %s" % (i + 1, dec(v)) for i, v in enumerate(variants)), transform=B.transAxes, fontsize=5.3, va="top")
for r in ("C", "S", "A"): B.bar(0, 0, color=resc[r], label=r)
B.legend(title="Residue at 117", title_fontsize=6, fontsize=6, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0), frameon=False); letter(B, "B", dx=-0.14, dy=1.0)
# ---- C: robustness of the call at residue 117 to the tree (step 6d, script 47)
if os.path.exists("step6d_robustness_summary.csv"):
    rb = pd.read_csv("step6d_robustness_summary.csv"); rb = rb[~rb.tree.str.startswith("k_")]
    order = ["supplied tree LG+G4", "r2_ufb LG+G4", "r3_LG_I_G4 LG+I+G4", "r3_WAG_G4 WAG+G4", "r5_fast LG+G4"]; rb = rb.set_index("tree")
    bars = [rb.loc[o] for o in order] + [rb[rb.index.str.startswith("bootstrap")].iloc[0]]
    w = 0.12
    for ni, nd in enumerate(["AGD", "GD"]):
        for bi, r in enumerate(bars):
            pc, pa = float(r[nd + "_pCys"]), float(r[nd + "_pAla"]); x = ni * 1.0 + (bi - 2.5) * (w + 0.015); bot = 0
            for lab, pr, col in (("C", pc, OI["verm"]), ("A", pa, OI["blue"]), ("", max(0, 1 - pc - pa), OI["grey"])):
                if pr <= 0.005: continue
                Cx.bar(x, pr, w, bottom=bot, color=col, edgecolor="white", lw=0.3, hatch=("//" if bi == 5 else None))
                if pr >= 0.12 and lab: Cx.text(x, bot + pr / 2, lab, ha="center", va="center", fontsize=6, color="white", fontweight="bold")
                bot += pr
            Cx.text(x, -0.055, str(bi + 1), ha="center", va="top", fontsize=4.5, color="#555", clip_on=False)
    Cx.set_xticks([0, 1.0]); Cx.set_xticklabels(["Alpha + Gamma\n+ Delta", "Gamma + Delta"], fontsize=6.5); Cx.set_ylim(0, 1.0); Cx.set_xlim(-0.55, 1.55); Cx.set_ylabel("Posterior of Cys (orange) or Ala (blue)"); Cx.tick_params(axis="x", pad=13)
    import re as _re
    _b = rb[rb.index.str.startswith("bootstrap")].iloc[0]; _p = lambda t: _re.search(r"(\d+)/(\d+) present", str(t)).groups()
    _a = _p(_b["AGD_state"]); _g = _p(_b["GD_state"])
    Cx.text(0.0, -0.17, "Six bars per node, left to right: 1 supplied tree; 2 re-searched ML tree (LG+G4);\n3 LG+I+G4; 4 WAG+G4; 5 fast search; 6 mean over %s bootstrap trees (hatched).\nNode present in %s of %s bootstrap trees (Alpha+Gamma+Delta) and %s of %s (Gamma+Delta)." % (_a[1], _a[0], _a[1], _g[0], _g[1]), transform=Cx.transAxes, fontsize=5.3, va="top")
else:
    Cx.axis("off"); Cx.text(0.5, 0.5, "NOT DRAWN: step6d_robustness_summary.csv missing", ha="center", va="center", fontsize=7, transform=Cx.transAxes)
letter(Cx, "C", dx=-0.2, dy=1.03)
# ---- D: dN/dS
d = pd.read_csv("step12_subgenus_summary.csv").sort_values("dN_dS_global"); y = np.arange(len(d))
D.barh(y, d.dN_dS_global, color=[OI["blue"] if g == "Sarbecovirus" else OI["grey"] for g in d.subgenus], height=0.7, zorder=2); 
D.set_yticks(y); D.set_yticklabels(["%s (n=%d)" % (g, n) for g, n in zip(d.subgenus, d.sequences)], fontsize=6); D.set_xlabel("Global dN/dS of nsp5 within subgenus"); D.set_xlim(0, 0.36)
for yi, v in zip(y, d.dN_dS_global): D.text(v + 0.01, yi, "%.3f" % v, va="center", fontsize=5.5)
D.text(0.98, 0.04, "Blue: Sarbecovirus (subgenus of SARS-CoV-2).\nExploratory: no confidence intervals.\nAll values far below 1 (confirmed with\nHyPhy SLAC and MG94; Section 2.7).", transform=D.transAxes, ha="right", fontsize=5.5, va="bottom"); D.set_xlabel("Global dN/dS of nsp5 within subgenus"); letter(D, "D", dx=-0.44, dy=1.0)
save(fig, "Figure5"); d.to_csv("figure5_numbers.csv", index=False)
