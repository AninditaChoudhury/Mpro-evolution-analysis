# Program 50: Supplementary Figure S4, supervised gain from ESM features, per seed, with block-bootstrap intervals.
# Run:  py.exe -3.12 50_figureS4_gain_forest.py      (a few seconds)
# Inputs (same folder): step14b_block_bootstrap.csv, 39_fig_common.py
# Outputs: FigureS4.png (600 dpi), FigureS4.pdf, FigureS4_preview.png
# Check: 5 rows, gains +0.013, +0.008, +0.012, +0.015, +0.012; every interval crosses zero.
import importlib.util, sys
sys.path.insert(0, "."); exec(open("39_fig_common.py").read())
t = pd.read_csv("step14b_block_bootstrap.csv"); print(t[["seed", "gain", "ci_low", "ci_high", "boot_p_two_sided"]].round(3).to_string(index=False))
fig, ax = plt.subplots(figsize=(W1 * 1.15, 55 * MM)); y = np.arange(len(t))[::-1]
ax.axvline(0, color="k", lw=0.6, ls="--", zorder=1)
ax.errorbar(t.gain, y, xerr=[t.gain - t.ci_low, t.ci_high - t.gain], fmt="o", color=OI["blue"], ecolor=OI["blue"], elinewidth=1.1, capsize=2.5, ms=4, zorder=3)
for yi, r in zip(y, t.itertuples()): ax.text(0.068, yi, "p = %.2f" % r.boot_p_two_sided, va="center", fontsize=6.5)
ax.set_yticks(y); ax.set_yticklabels(["seed %d" % s for s in t.seed]); ax.set_xlim(-0.06, 0.09); ax.set_xlabel("Gain in Spearman \u03c1 from adding language-model features\n(95% block-bootstrap interval, 16 blocks of 20 residues)")
fig.tight_layout(); save(fig, "FigureS4")
