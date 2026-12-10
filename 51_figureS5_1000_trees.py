# Program 51: Supplementary Figure S5, ancestral state of residue 117 over 1,000 ultrafast-bootstrap trees.
# Run:  py.exe -3.12 51_figureS5_1000_trees.py      (a few seconds)
# Inputs (same folder): step14e_per_tree.csv, 39_fig_common.py
# Outputs: FigureS5.png (600 dpi), FigureS5.pdf, FigureS5_preview.png
# Check: Gamma+Delta clade 1000; state A 997, S 3; Alpha+Gamma+Delta clade 871; all-coronavirus node Cys in 1000 (997 strict).
exec(open("39_fig_common.py").read())
t = pd.read_csv("step14e_per_tree.csv"); n = len(t)
gd_clade = int(t.GD_isclade.sum()); gd_A = int((t.GD_state == "A").sum()); gd_S = int((t.GD_state == "S").sum())
agd = t[t.AGD_isclade]; strict = int(((t.ALLCoV_state == "C") & (t.ALLCoV_ntips == t.ALLCoV_ntips.min())).sum())
out_ntip = t.ALLCoV_ntips.max(); outl = t[t.ALLCoV_ntips > t.ALLCoV_ntips.min()]
print("trees", n, "GD clade", gd_clade, "A", gd_A, "S", gd_S, "| AGD clade", len(agd), "Cys", int((agd.AGD_state == "C").sum()), "median", round(agd.AGD_Cys.median(), 3), "min", round(agd.AGD_Cys.min(), 3),
      "| ALLCoV Cys", int((t.ALLCoV_state == "C").sum()), "strict", strict, "outgroup-block trees", list(outl.tree))
fig, (A, B) = plt.subplots(1, 2, figsize=(W2, 62 * MM), gridspec_kw=dict(width_ratios=[1, 1.25]))
lab = ["Gamma+Delta\nis a clade", "Gamma+Delta\nstate A (Ala)", "Gamma+Delta\nstate S (Ser)", "Alpha+Gamma+Delta\nis a clade", "Alpha+Gamma+Delta\nstate Cys", "All coronaviruses\nstate Cys (strict)"]
val = [gd_clade, gd_A, gd_S, len(agd), int((agd.AGD_state == "C").sum()), strict]; cl = [OI["grey"], OI["blue"], OI["verm"], OI["grey"], OI["orange"], OI["green"]]
A.barh(range(6)[::-1], val, color=cl); A.set_yticks(range(6)[::-1]); A.set_yticklabels(lab); A.set_xlim(0, 1150); A.set_xlabel("Trees (of %d)" % n)
for i, v in zip(range(6)[::-1], val): A.text(v + 15, i, str(v), va="center", fontsize=6.5)
letter(A, "A", dx=-0.5)
bins = np.linspace(0, 1, 41); gA = t[(t.GD_state == "A")]
B.hist(gA.GD_post, bins=bins, color=OI["blue"], label="Gamma+Delta, Ala (n = %d)" % len(gA))
B.hist(agd.AGD_Cys, bins=bins, color=OI["orange"], alpha=0.85, label="Alpha+Gamma+Delta, P(Cys) (n = %d)" % len(agd))
gS = t[t.GD_state == "S"]
B.scatter(gS.GD_post, [3] * len(gS), marker="v", color=OI["verm"], s=22, zorder=4, label="Gamma+Delta, Ser (3 trees: %s)" % ", ".join(map(str, gS.tree)))
B.set_xlabel("Posterior probability of the reported state"); B.set_ylabel("Trees"); B.legend(loc="upper center", fontsize=6, bbox_to_anchor=(0.5, 1.28)); letter(B, "B", dx=-0.16, dy=1.28 if False else 1.05)
B.text(0.02, 0.97 - 0.0, "", transform=B.transAxes)
fig.tight_layout(); save(fig, "FigureS5")
