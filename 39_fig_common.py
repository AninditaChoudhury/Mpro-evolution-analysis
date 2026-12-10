# Shared style and helpers for figure programs 41 to 45 and 49 to 51. Keep this file in the same folder as the figure programs.
# Palette: Okabe-Ito (colour-blind safe). Fonts: Arial if present, else Liberation Sans, else DejaVu Sans. Width 180 mm (double column) or 88 mm (single).
import numpy as np, pandas as pd
from scipy.stats import spearmanr
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
OI = dict(black="#000000", orange="#E69F00", sky="#56B4E9", green="#009E73", yellow="#F0E442", blue="#0072B2", verm="#D55E00", purple="#CC79A7", grey="#8A8A8A", lgrey="#D0D0D0")
_names = {f.name for f in fm.fontManager.ttflist}
FONT = next((n for n in ("Arial", "Helvetica", "Liberation Sans", "DejaVu Sans") if n in _names), "DejaVu Sans")
plt.rcParams.update({"font.family": FONT, "font.size": 7, "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "legend.fontsize": 6.5,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "ps.fonttype": 42, "legend.frameon": False, "figure.dpi": 100})
MM = 1 / 25.4; W2 = 180 * MM; W1 = 88 * MM
def letter(ax, t, dx=-0.12, dy=1.05):
    ax.text(dx, dy, t, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")
def save(fig, name):
    fig.savefig(name + ".png", dpi=600, bbox_inches="tight", pad_inches=0.04); fig.savefig(name + ".pdf", bbox_inches="tight", pad_inches=0.04)
    fig.savefig(name + "_preview.png", dpi=150, bbox_inches="tight", pad_inches=0.04); plt.close(fig); print("wrote", name + ".png (600 dpi), .pdf, _preview.png")
def rho(a, b): return spearmanr(a, b)[0]
def pos_bootstrap(d, cols, B=1000, seed=1, ycol="dms"):
    """Bootstrap over POSITIONS (variants at one position are not independent). Returns dict col -> array of B rho values."""
    rng = np.random.default_rng(seed); idx = {p: np.where(d.pos.values == p)[0] for p in d.pos.unique()}; P = np.array(list(idx))
    y = d[ycol].values; X = {c: d[c].values for c in cols}; out = {c: np.empty(B) for c in cols}
    for b in range(B):
        ii = np.concatenate([idx[p] for p in rng.choice(P, len(P))])
        for c in cols: out[c][b] = spearmanr(X[c][ii], y[ii])[0]
    return out
def ci(a): return np.percentile(a, [2.5, 97.5])

def rsa_from_pdb(path="6M2Q.pdb", chain_alt=" A"):
    """Relative solvent accessibility per residue (Shrake-Rupley, probe 1.4 A, 400 points, Tien 2013 maximum areas). Returns a pandas Series indexed by residue number."""
    from scipy.spatial import cKDTree
    three = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
    mx = {'A':129,'R':274,'N':195,'D':193,'C':167,'Q':225,'E':223,'G':104,'H':224,'I':197,'L':201,'K':236,'M':224,'F':240,'P':159,'S':155,'T':172,'W':285,'Y':263,'V':174}
    rad = {'C':1.70,'N':1.55,'O':1.52,'S':1.80}; at = []
    for l in open(path):
        if l.startswith("ATOM") and l[16] in chain_alt:
            el = (l[76:78].strip() or l[12:14].strip()[0])
            if el != "H": at.append((int(l[22:26]), l[17:20], float(l[30:38]), float(l[38:46]), float(l[46:54]), el))
    xyz = np.array([a[2:5] for a in at]); rr = np.array([rad.get(a[5], 1.7) for a in at]) + 1.4
    n = 400; i = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i; sph = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    tree = cKDTree(xyz); sasa = np.zeros(len(at))
    for k in range(len(at)):
        pts = xyz[k] + sph * rr[k]; free = np.ones(n, bool)
        for j in tree.query_ball_point(xyz[k], rr[k] + rr.max()):
            if j != k: free &= np.linalg.norm(pts - xyz[j], axis=1) >= rr[j]
        sasa[k] = free.mean() * 4 * np.pi * rr[k] ** 2
    df = pd.DataFrame({"pos": [a[0] for a in at], "rn": [a[1] for a in at], "sasa": sasa}); g = df.groupby("pos")
    return (g.sasa.sum() / g.rn.first().map(lambda t: mx[three[t]])).clip(upper=1.0)
