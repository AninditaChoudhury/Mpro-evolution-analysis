# Program 43: Figure 4, Structure and sequence context of Cys117 (panels A to E).
# Run:  py.exe -3.12 43_figure4_cys117_structure.py        (about 1 minute)
# Needs in the same folder: 39_fig_common.py, mpro_cartoon.png and mpro_cartoon_markers.png (from program 35), step2_pdb_wide_cys.csv, step2b_altloc_check.csv,
#   step5_cysteine_panel_species_pct.csv, step1_per_position.csv, step1b_clusters.csv, 6M2Q.pdb, and the alignment saved as aln.clustal (a copy of ALIGNMENT.clustal is included in this package)
# Outputs: Figure4.png (600 dpi), Figure4.pdf, Figure4_preview.png, figure4_numbers.csv
# Check (printed): 2,737 of 2,740 chains below 1 A^2; 2,574 chains with a distance, median 11.83 A; 6M2Q SG-SG 11.91 A; Cys117 at alignment column 123.
import importlib, re, collections, numpy as np, pandas as pd
C = importlib.import_module("39_fig_common"); globals().update({k: v for k, v in vars(C).items() if not k.startswith("_")})
from matplotlib.textpath import TextPath
from matplotlib.patches import PathPatch
from matplotlib.transforms import Affine2D
import matplotlib.image as mpimg
fig = plt.figure(figsize=(W2, 175 * MM)); gs = fig.add_gridspec(2, 6, height_ratios=[1.05, 1], hspace=0.38, wspace=2.2, left=0.075, right=0.995, top=0.965, bottom=0.07)
A = fig.add_subplot(gs[0, 0:3]); sub = gs[0, 3:6].subgridspec(2, 1, hspace=0.85); B = fig.add_subplot(sub[0]); Cc = fig.add_subplot(sub[1])
Dg = gs[1, 0:3].subgridspec(1, 3, wspace=0.15); Dax = [fig.add_subplot(Dg[0, k]) for k in range(3)]; E = gs[1, 3:6]
# ---- A: cartoon image (program 35) with labels placed from the marker image
img = mpimg.imread("mpro_cartoon.png"); mk = mpimg.imread("mpro_cartoon_markers.png")[..., :3]; h, w_ = mk.shape[:2]
def centre(rgb):
    m = (np.abs(mk - np.array(rgb)).sum(-1) < 0.15); yy, xx = np.nonzero(m); return xx.mean(), yy.mean()
P = {"His41": centre([1, 0, 0]), "Cys145": centre([0, 1, 0]), "Cys117": centre([0, 0, 1])}
A.imshow(img); A.axis("off"); A.set_xlim(150, w_ - 150); A.set_ylim(h - 150, 150)
for nm, (x_, y_), dx, dy, cl in [("His41", P["His41"], 70, -45, OI["verm"]), ("Cys145", P["Cys145"], -260, -70, OI["verm"]), ("Cys117", P["Cys117"], -270, 70, OI["blue"])]:
    A.annotate(nm, (x_, y_), xytext=(x_ + dx, y_ + dy), fontsize=7.5, color=cl, fontweight="bold", arrowprops=dict(arrowstyle="-", color=cl, lw=0.6))
pdb_d = None
sg = {}
for l in open("6M2Q.pdb"):
    if l.startswith("ATOM") and l[12:16].strip() == "SG" and l[21] == "A" and l[16] in " A" and int(l[22:26]) in (117, 145): sg[int(l[22:26])] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
d6 = float(np.linalg.norm(sg[117] - sg[145])); print("6M2Q SG117-SG145: %.2f A" % d6)
A.text(0.02, 0.02, "SARS-CoV-2 Mpro, PDB 6M2Q chain A\nCys117 S\u03b3 to Cys145 S\u03b3 = %.2f \u00c5 (black line)" % d6, transform=A.transAxes, fontsize=6.5, va="bottom"); letter(A, "A", dx=0.0, dy=0.98)
# ---- B: SASA
a2 = pd.read_csv("step2_pdb_wide_cys.csv"); sa = a2.sasa_SG117.dropna(); nb = int((sa < 1).sum()); print("chains with Cys117 sulfur area:", len(sa), " below 1 A^2:", nb)
bins = np.linspace(0, max(sa.max(), 1) * 1.02, 41); B.hist(sa, bins=bins, color=OI["orange"], zorder=2); B.set_yscale("log"); B.axvline(1, color="k", ls="--", lw=0.7); B.set_yticks([1, 10, 100, 1000])
B.set_xlabel("Solvent-accessible area of the Cys117 S\u03b3 (\u00c5\u00b2)"); B.set_ylabel("Chains (log scale)"); B.text(0.12, 0.9, "%d of %d chains\n< 1 \u00c5\u00b2" % (nb, len(sa)), transform=B.transAxes, ha="left", va="top", fontsize=6.5); letter(B, "B", dx=-0.18)
# ---- C: SG-SG distance
b2 = pd.read_csv("step2b_altloc_check.csv"); dm = b2.d_min.dropna(); print("chains with distance:", len(dm), "median %.2f, 5-95%%: %.2f-%.2f, min %.3f" % (dm.median(), *dm.quantile([.05, .95]), dm.min()))
Cc.hist(dm, bins=np.arange(0, 14.01, 0.25), color=OI["blue"], zorder=2); Cc.set_yscale("log"); Cc.axvline(2.2, color=OI["verm"], ls="--", lw=0.8)
short = b2[b2.d_min < 2.2].sort_values("d_min"); yv = [1.6, 1.6, 1.6, 1.6, 1.6]
Cc.scatter(short.d_min, [1.0] * len(short), marker="v", s=14, color=OI["verm"], zorder=3, clip_on=False)
txt = "; ".join("%s %s %.3f" % (r.pdb, r.chain, r.d_min) for r in short.itertuples()); Cc.text(2.8, 1.0, "chains below 2.2 \u00c5:\n" + "\n".join("%s %s  %.3f \u00c5" % (r.pdb, r.chain, r.d_min) for r in short.itertuples()), fontsize=5.5, va="bottom")
Cc.set_xlabel("Cys117 S\u03b3 to Cys145 S\u03b3 distance (\u00c5), closest conformer"); Cc.set_ylabel("Chains (log scale)"); Cc.set_xlim(0, 14); Cc.set_ylim(0.7, 3e5); Cc.text(0.03, 0.97, "n = %d chains, median %.2f \u00c5\ndashed line: 2.2 \u00c5 cut-off\nfor listing short distances" % (len(dm), dm.median()), transform=Cc.transAxes, ha="left", va="top", fontsize=5.8); letter(Cc, "C", dx=-0.18)
# ---- D: the 12 cysteines
cy = pd.read_csv("step5_cysteine_panel_species_pct.csv"); pp = pd.read_csv("step1_per_position.csv").set_index("pos"); rsa = rsa_from_pdb("6M2Q.pdb")
cy["tol"] = cy.pos.map(pp.dms_mean); cy["rsa"] = cy.pos.map(rsa); cy = cy.sort_values("pos").reset_index(drop=True); y = np.arange(len(cy))[::-1]
GEN = {"Alpha": OI["sky"], "Beta": OI["verm"], "Gamma": OI["green"], "Delta": OI["purple"]}
for k, ((g_, c_), m_) in enumerate(zip(GEN.items(), ["o", "s", "^", "D"])): Dax[0].scatter(cy[g_], y + (k - 1.5) * 0.12, s=9, marker=m_, color=c_, label=g_, zorder=3, lw=0)
Dax[0].set_xlim(-5, 105); Dax[0].set_xlabel("% of organisms\nwith Cys", fontsize=6.2); Dax[0].set_yticks(y); Dax[0].set_yticklabels(["Cys%d" % p for p in cy.pos], fontsize=6); Dax[0].legend(fontsize=5.3, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, handlelength=0.6, columnspacing=0.6)
Dax[1].barh(y, cy.tol, color=[OI["blue"] if p == 117 else OI["grey"] for p in cy.pos], height=0.7); Dax[1].set_xlabel("Mean scan tolerance\nof the position", fontsize=6.2); Dax[1].set_yticks(y); Dax[1].set_yticklabels([]); Dax[1].set_xlim(0, 1.05)
for yi_, t_ in zip(y, cy.tol):
    if t_ < 0.01: Dax[1].text(0.02, yi_, "0.00", va="center", fontsize=5.3, color="#444")
Dax[2].barh(y, cy.rsa, color=[OI["blue"] if p == 117 else OI["grey"] for p in cy.pos], height=0.7); Dax[2].set_xlabel("Relative solvent\naccessibility (6M2Q)", fontsize=6.2); Dax[2].set_yticks(y); Dax[2].set_yticklabels([]); Dax[2].set_xlim(0, 1)
for a_ in Dax: a_.axhline(y[list(cy.pos).index(117)], color=OI["blue"], lw=6, alpha=0.10, zorder=0)
letter(Dax[0], "D", dx=-0.55); print(cy.round(2).to_string())
# ---- E: sequence logos per genus around residue 117 (alignment columns of Mpro residues 111-123)
seqs = collections.OrderedDict()
for l in open("aln.clustal"):
    l = l.rstrip("\n")
    if not l.strip() or l.startswith("CLUSTAL") or l[0] == " ": continue
    m = re.match(r"(\S+)\s+([A-Za-z\-]+)(\s+\d+)?$", l)
    if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
ref = [k for k in seqs if k.startswith("6M2Q")][0]; cols = [i for i, c in enumerate(seqs[ref]) if c != "-"]; print("Cys117 alignment column (1-based):", cols[116] + 1, seqs[ref][cols[116]])
cl = pd.read_csv("step1b_clusters.csv"); acc2 = {r.acc: (r.genus, r.cluster95) for r in cl.itertuples()}
names = [k for k in seqs if k != ref]; accs = [k.split("|")[1] if k[:3] in ("tr|", "sp|") else k for k in names]; keep = [i for i, a in enumerate(accs) if a in acc2]
gen = np.array([acc2[accs[i]][0] for i in keep]); clu = np.array([acc2[accs[i]][1] for i in keep]); S = np.array([list(seqs[names[i]]) for i in keep])
WREF = TextPath((0, 0), "W", size=1, prop=fm.FontProperties(family=FONT, weight="bold")).get_extents().width
lo, hi = 111, 123; win = [cols[p - 1] for p in range(lo, hi + 1)]; AAS = "ACDEFGHIKLMNPQRSTVWY"
lc = {**{a: OI["black"] for a in "AVLIMFW"}, **{a: OI["green"] for a in "GSTYQN"}, **{a: OI["blue"] for a in "KRH"}, **{a: OI["purple"] for a in "DE"}, "C": OI["verm"], "P": OI["orange"]}
Eg = E.subgridspec(4, 1, hspace=0.75); logos = {}
for gi, g_ in enumerate(["Alphacoronavirus", "Betacoronavirus", "Gammacoronavirus", "Deltacoronavirus"]):
    ax = fig.add_subplot(Eg[gi]); mask = gen == g_; ww = np.zeros(mask.sum()); cc_ = clu[mask]
    for c_ in np.unique(cc_): ww[cc_ == c_] = 1.0 / (cc_ == c_).sum()
    neff = ww.sum(); bits = []
    for j, col in enumerate(win):
        f = np.array([ww[S[mask][:, col] == a].sum() for a in AAS]); gapf = ww[S[mask][:, col] == "-"].sum(); f = f / max(f.sum(), 1e-9); H = -(f[f > 0] * np.log2(f[f > 0])).sum(); R = np.log2(20) - (H + (19 / (2 * np.log(2) * max(neff, 1))))
        R = max(R, 0) * (1 - gapf / max(neff, 1e-9)); bits.append((f, R))
    for j, (f, R) in enumerate(bits):
        base = 0
        for a_i in np.argsort(f):
            hgt = f[a_i] * R
            if hgt < 0.02: continue
            tp = TextPath((0, 0), AAS[a_i], size=1, prop=fm.FontProperties(family=FONT, weight="bold")); bb = tp.get_extents()
            tr = Affine2D().translate(-bb.x0, -bb.y0).scale(0.85 * max(0.6, min(1.0, bb.width / WREF)), hgt / bb.height).translate(j + 0.07 + 0.425 * (1 - max(0.6, min(1.0, bb.width / WREF))), base); ax.add_patch(PathPatch(tp.transformed(tr), color=lc[AAS[a_i]], lw=0)); base += hgt
    ax.set_xlim(0, len(win)); ax.set_ylim(0, 4.4); ax.set_xticks(np.arange(len(win)) + 0.5); ax.set_xticklabels([str(p) for p in range(lo, hi + 1)], fontsize=5.5); ax.set_yticks([0, 2, 4]); ax.tick_params(axis="y", labelsize=5.5)
    ax.set_ylabel("bits", fontsize=6); ax.text(-0.02, 1.0, g_.replace("coronavirus", "") + " (effective n = %.0f)" % neff, transform=ax.transAxes, fontsize=6.2, va="bottom"); ax.axvspan(117 - lo, 117 - lo + 1, color=OI["blue"], alpha=0.12, zorder=0)
    logos[g_] = neff
    if gi < 3: ax.set_xticklabels([])
ax.set_xlabel("Mpro residue number (SARS-CoV-2 numbering; shaded: 117)", fontsize=6.2); fig.text(0.50, 0.485, "E", fontsize=10, fontweight="bold"); 
save(fig, "Figure4"); cy.to_csv("figure4_numbers.csv", index=False); print("effective sequences per genus:", logos)
