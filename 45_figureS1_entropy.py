# Program 45: Supplementary Figure S1, Shannon entropy along Mpro and the lineage component at Cys117 (panels A and B).
# Run:  py.exe -3.12 45_figureS1_entropy.py        (about 10 seconds)
# Needs: 39_fig_common.py, aln.clustal (your clustal alignment, renamed), step1b_clusters.csv, step1_per_position.csv
# Outputs: FigureS1.png (600 dpi), FigureS1.pdf, FigureS1_preview.png, figureS1_numbers.csv
# Check (printed): Cys117 total entropy 1.65 bits, within-genus 0.62, between-genus 1.03 (rank 96 of 306); His41 and Cys145 near 0.
import importlib, re, collections, numpy as np, pandas as pd
from scipy.stats import spearmanr
C = importlib.import_module("39_fig_common"); globals().update({k: v for k, v in vars(C).items() if not k.startswith("_")})
seqs = collections.OrderedDict()
for l in open("aln.clustal"):
    l = l.rstrip("\n")
    if not l.strip() or l.startswith("CLUSTAL") or l[0] == " ": continue
    m = re.match(r"(\S+)\s+([A-Za-z\-]+)(\s+\d+)?$", l)
    if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
ref = [k for k in seqs if k.startswith("6M2Q")][0]; cols = [i for i, c in enumerate(seqs[ref]) if c != "-"][:306]
cl = pd.read_csv("step1b_clusters.csv"); acc2 = {r.acc: (r.genus, r.cluster95) for r in cl.itertuples()}
rows = [(k, acc2[k.split("|")[1]]) for k in seqs if k != ref and k.split("|")[1] in acc2]
S = np.array([list(seqs[k]) for k, _ in rows]); gen = np.array([g for _, (g, c) in rows]); key = np.array(["%s_%s" % (g, c) for _, (g, c) in rows]); w = np.zeros(len(rows))
for k in np.unique(key): w[key == k] = 1.0 / (key == k).sum()          # one unit of weight per 95% cluster
AAS = "ACDEFGHIKLMNPQRSTVWY"
def H(wv, col):
    f = np.array([wv[col == a].sum() for a in AAS])
    if f.sum() == 0: return 0.0
    f = f / f.sum(); f = f[f > 0]; return float(-(f * np.log2(f)).sum())
tot, within = [], []
for c in cols:
    x = S[:, c]; tot.append(H(w, x)); hw = 0.0
    for g in np.unique(gen):
        mk = gen == g; hw += w[mk].sum() * H(w[mk], x[mk])
    within.append(hw / w.sum())
tot = np.array(tot); within = np.array(within); between = tot - within; pos = np.arange(1, len(cols) + 1)
tol = pd.read_csv("step1_per_position.csv").set_index("pos").dms_mean.reindex(pos).values; ok = ~np.isnan(tol)
print("sequences:", len(rows), " clusters:", len(np.unique(key)))
for p in (41, 116, 117, 145): print("pos %d: total %.2f, within-genus %.2f, between-genus %.2f, rank by between-genus %d of %d" % (p, tot[p-1], within[p-1], between[p-1], (between > between[p-1]).sum() + 1, len(pos)))
r1 = spearmanr(tot[ok], tol[ok]); r2 = spearmanr(within[ok], tol[ok]); r3 = spearmanr(between[ok], tol[ok]); print("Spearman with tolerance: total %.3f, within-genus %.3f, between-genus %.3f" % (r1[0], r2[0], r3[0]))
hi = ok & (between >= 1.0); print("positions with between-genus >= 1 bit:", int(hi.sum()), "; of these with tolerance < 0.3:", int((hi & (tol < 0.3)).sum()), [int(p) for p in pos[hi & (tol < 0.3)]])
fig, ax = plt.subplots(2, 1, figsize=(W2, 120 * MM), gridspec_kw=dict(height_ratios=[1, 1.15], hspace=0.5)); fig.subplots_adjust(left=0.075, right=0.985, top=0.96, bottom=0.1)
A, B = ax; A.fill_between(pos, tot, color=OI["grey"], alpha=0.35, lw=0, label="Total entropy"); A.plot(pos, within, color=OI["blue"], lw=1.3, ls="-", label="Mean within-genus entropy")
for p, nm in ((41, "His41"), (145, "Cys145"), (117, "Cys117")): A.scatter([p], [tot[p-1]], color=OI["verm"], s=14, zorder=3); A.annotate(nm, (p, tot[p-1]), xytext=((14, 14) if p == 145 else (0, 6)), textcoords="offset points", ha="center", fontsize=6.5, arrowprops=(dict(arrowstyle="-", lw=0.3, color="#666") if p == 145 else None))
A.set_xlim(1, 306); A.set_xlabel("Residue number in Mpro"); A.set_ylabel("Shannon entropy (bits)"); A.legend(fontsize=6, frameon=False, loc="upper right"); letter(A, "A", dx=-0.06)
sc = B.scatter(between[ok], tol[ok], s=8, c=OI["grey"], marker="o", lw=0, alpha=0.7)
for p, nm, off in ((41, "His41", (10, 12)), (145, "Cys145", (14, 2)), (117, "Cys117", (4, 4)), (116, "Ala116", (6, -2))): B.scatter([between[p-1]], [tol[p-1]], color=OI["verm"], s=18, zorder=3); B.annotate(nm, (between[p-1], tol[p-1]), xytext=off, textcoords="offset points", fontsize=6.5)
B.set_xlim(-0.08, 1.88); B.set_ylim(-0.05, 1.05); B.set_xlabel("Between-genus component of entropy (bits): total minus mean within-genus"); B.set_ylabel("Mean tolerance per position"); B.text(0.99, 0.03, "Spearman with tolerance: total %.2f, within-genus %.2f, between-genus %.2f (n = %d)" % (r1[0], r2[0], r3[0], ok.sum()), transform=B.transAxes, ha="right", va="bottom", fontsize=6); letter(B, "B", dx=-0.06)
save(fig, "FigureS1"); pd.DataFrame({"pos": pos, "total_entropy": tot, "within_genus": within, "between_genus": between, "tolerance": tol}).to_csv("figureS1_numbers.csv", index=False)
