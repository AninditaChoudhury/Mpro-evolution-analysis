# Program 31: graphical abstract for the Mpro Cys117 study.
# Needs mpro_cartoon.png and mpro_cartoon_markers.png from program 35 (PyMOL).
# Uses only numbers already established in the pipeline outputs (step*.csv) and 6M2Q.pdb.
# Usage:  py.exe -3.12 31_graphical_abstract.py     (run in the folder with the step*.csv files and 6M2Q.pdb)
# Outputs: GraphicalAbstract.png (600 dpi) and GraphicalAbstract.pdf
# Check: the PNG is 600 dpi and shows the Mpro cartoon with His41 and Cys145 (red) and Cys117 (blue) marked, the
#   Cys117 percentage per subgenus, and the ESM-2 3B and PSSM correlations (0.475 and 0.499, Table 1).
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Patch, FancyBboxPatch
from matplotlib.lines import Line2D
names = {f.name for f in fm.fontManager.ttflist}
FONT = next((n for n in ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans") if n in names), "DejaVu Sans")
plt.rcParams.update({"font.family": FONT, "font.size": 7, "axes.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42})
MM = 1 / 25.4
BLUE, ORANGE, GREY, RED, DBLUE = "#2a76ad", "#ee8a2e", "#8c8c8c", "#c0504d", "#4f81bd"

# ---- data (same CSVs as the main figures) ----
v = pd.read_csv("step8_variant_predictions.csv")
f117 = v[v.pos == 117].sort_values("dms", ascending=False)
tol = {r.aa: r.dms for r in f117.itertuples()}
a2 = pd.read_csv("step2_pdb_wide_cys.csv"); b2 = pd.read_csv("step2b_altloc_check.csv")
n_sasa = a2.sasa_SG117.dropna(); buried = int((n_sasa < 1).sum()); n_buried = len(n_sasa)
d = b2.d_min.dropna(); far = float(d.quantile(0.95))
t = pd.read_csv("step7b_conservation_methods.csv")

# ---- 6M2Q 3D cartoon: rendered by program 35 (PyMOL) -> mpro_cartoon.png; cropped to its content here ----
from PIL import Image
_im = Image.open("mpro_cartoon.png").convert("RGBA"); _bb = _im.getchannel("A").point(lambda a: 255 if a > 8 else 0).getbbox(); _im = _im.crop(_bb)
_mk = np.array(Image.open("mpro_cartoon_markers.png").convert("RGBA")).astype(int); _ok = _mk[..., 3] > 200
def _centre(c):     # centroid of the marker ball of one colour channel (red=His41, green=Cys145, blue=Cys117)
    m = _ok & (_mk[..., c] > 180) & (_mk[..., (c + 1) % 3] < 90) & (_mk[..., (c + 2) % 3] < 90); ys, xs = np.nonzero(m); return xs.mean() - _bb[0], ys.mean() - _bb[1]
_P = {41: _centre(0), 145: _centre(1), 117: _centre(2)}
fig = plt.figure(figsize=(180 * MM, 82 * MM))
gs = fig.add_gridspec(1, 4, width_ratios=[1.45, 0.9, 1.1, 1.0], wspace=0.42,
                      left=0.015, right=0.985, top=0.88, bottom=0.14)

# ---- zone A: structure ----
A = fig.add_subplot(gs[0])
A.imshow(_im, interpolation="lanczos")
for r, c, lab, ha, dx in [(41, RED, "His41", "left", 60), (145, RED, "Cys145", "right", -60), (117, BLUE, "Cys117", "right", -60)]:
    A.text(_P[r][0] + dx, _P[r][1], lab, fontsize=7.5, fontweight="bold", color=c, ha=ha, va="center",
           bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75))
A.text((_P[117][0] + _P[145][0]) / 2 + 50, (_P[117][1] + _P[145][1]) / 2, "11.9 \u00c5", fontsize=6.3, color="#222222", ha="left", va="center",
       bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.75))
A.axis("off")
A.set_title("SARS-CoV-2 Mpro (6M2Q, chain A)", fontsize=8, pad=1)
A.text(0.5, -0.04, "catalytic dyad His41/Cys145:\nconserved in all genera", transform=A.transAxes,
       ha="center", va="top", fontsize=6.5, color=RED)

# ---- zone B: who has Cys117 / Cys116 ----
B = fig.add_subplot(gs[1]); B.axis("off"); B.set_xlim(0, 1); B.set_ylim(0, 1)
B.set_title("Residue at position 117 / 116", fontsize=8, pad=1)
rows = [("Alphacoronavirus", "117"), ("Betacoronavirus", "117"), ("   Embecovirus", "none"),
        ("Gammacoronavirus", "116"), ("Deltacoronavirus", "116")]
y = 0.86
for name, kind in rows:
    B.text(0.56, y, name, fontsize=7, va="center", ha="right", style="italic" if name.strip() == "Embecovirus" else "normal")
    if kind == "117": B.scatter(0.64, y, s=80, c=BLUE, edgecolor="white", lw=0.7); B.text(0.72, y, "Cys117", fontsize=7, va="center", color=BLUE, fontweight="bold")
    elif kind == "116": B.scatter(0.64, y, s=80, c=ORANGE, edgecolor="white", lw=0.7); B.text(0.72, y, "Cys116", fontsize=7, va="center", color=ORANGE, fontweight="bold")
    else: B.text(0.635, y, "\u00d7", fontsize=10, va="center", color=GREY); B.text(0.72, y, "none", fontsize=7, va="center", color=GREY)
    y -= 0.155
B.text(0.02, y - 0.01, "Embecovirus has no Cys at 116 or 117.\norigin of Cys117 (gain vs loss): undecided", fontsize=6.3, va="top", color="#333333")

# ---- zone C: structure facts ----
C = fig.add_subplot(gs[2]); C.axis("off"); C.set_xlim(0, 1); C.set_ylim(0, 1)
C.set_title("Cys117 in 2,740 PDB chains", fontsize=8, pad=1)
chips = [(f"buried: < 1 \u00c5\u00b2 exposed in\n{buried:,} of {n_buried:,} chains", BLUE),
         (f"no disulfide to catalytic Cys145\n(95% of chains > {far:.0f} \u00c5 apart)", BLUE),
         ("At 117: Ser, Thr, Ala near wild type\n(Val partial);\nnature uses Ser/Thr/Ala", "#555555")]
y = 0.9
for txt, c in chips:
    C.add_patch(FancyBboxPatch((0.02, y - 0.21), 0.96, 0.24, boxstyle="round,pad=0.02",
                               fc="#f2f6fa" if c == BLUE else "#f5f5f5", ec=c, lw=0.9))
    C.text(0.5, y - 0.09, txt, fontsize=5.6, ha="center", va="center", color="#222222")
    y -= 0.30

# ---- zone D: benchmark mini-bars ----
D = fig.add_subplot(gs[3])
from scipy.stats import spearmanr as _sr
lm = pd.read_csv("step1c_lm_scores.csv")
_ent = float(t.loc[t.measure.str.contains("entropy", case=False), t.columns[2]].iloc[0])
_ide = float(t.loc[t.measure.str.contains("identity", case=False), t.columns[2]].iloc[0])
bars = [("PSSM", float(_sr(v.pssm, v.dms)[0]), DBLUE), ("ESM-2 3B", float(_sr(v.esm3b, v.dms)[0]), RED),
        ("BLOSUM62", float(_sr(v.blosum, v.dms)[0]), DBLUE), ("ESM-2 35M", float(_sr(v.esm, v.dms)[0]), RED),
        ("ESM-1v", float(_sr(lm.esm1v_ensemble, lm.dms)[0]), RED)]
D.bar(range(len(bars)), [b[1] for b in bars], color=[b[2] for b in bars], width=0.62)
D.set_xticks(range(len(bars))); D.set_xticklabels([b[0] for b in bars], fontsize=6, rotation=38, ha="right")
D.set_ylim(-0.08, 0.62); D.axhline(0, c="k", lw=0.5)
D.legend(handles=[Patch(color=DBLUE, label="classical / alignment"), Patch(color=RED, label="ESM models")], loc="upper right", frameon=False, fontsize=5.8)
D.set_ylabel("Spearman \u03c1", fontsize=6.5); D.tick_params(labelsize=6)
D.set_title("PSSM and ESM-2 3B: similar\ncorrelations (difference\nnot significant)", fontsize=8, pad=1)
for s in ("top", "right"): D.spines[s].set_visible(False)

fig.savefig("GraphicalAbstract.png", dpi=600, bbox_inches="tight", pad_inches=0.03)
fig.savefig("GraphicalAbstract.pdf", bbox_inches="tight", pad_inches=0.03)
print("wrote GraphicalAbstract.png / .pdf")
