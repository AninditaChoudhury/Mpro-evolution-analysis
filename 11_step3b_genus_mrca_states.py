# Step 3b: state of residue 117 at the common ancestor (MRCA) of each genus and of genus pairs, from the step 3 IQ-TREE output.
# Usage: py step3b_genus_mrca_states.py        (run after step 3, same folder)
import re, collections, pandas as pd
from Bio import Phylo
tree = Phylo.read("step3_iq.treefile", "newick")
st = pd.read_csv("step3_iq.state", sep=r"\s+", comment="#"); pc = [c for c in st.columns if c.startswith("p_")]
aln = {}
for l in open("step3_clean.fasta"):
    if l[0] == ">": n = l[1:].strip(); aln[n] = ""
    else: aln[n] += l.strip()
ref = [n for n in aln if "P0DTD1" in n][0]; cols = [i for i, c in enumerate(aln[ref]) if c != "-"]; site = cols[116] + 1
sub = st[st.Site == site].set_index("Node")
g = {n: re.search(r"(Alpha|Beta|Gamma|Delta)", n).group(1) for n in aln}
def info(tips):
    a = tree.common_ancestor(tips); under = [t.name for t in a.get_terminals()]
    mono = len(under) == len(tips)
    if a.is_terminal(): return "tip", 1.0, mono, len(under)
    r = sub.loc[a.name.split("/")[0]]; p = r[pc].astype(float); top = p.sort_values(ascending=False)
    lab = {k[2:]: round(v, 2) for k, v in top.items() if v >= 0.05}
    return lab, float(top.iloc[0]), mono, len(under)
rows = []
for name, members in [("Alpha", ["Alpha"]), ("Beta", ["Beta"]), ("Gamma", ["Gamma"]), ("Delta", ["Delta"]), ("Alpha+Beta", ["Alpha", "Beta"]), ("Gamma+Delta", ["Gamma", "Delta"]), ("All", ["Alpha", "Beta", "Gamma", "Delta"])]:
    tips = [n for n in aln if g[n] in members]
    lab, pp, mono, nun = info(tips)
    rows.append(dict(clade=name, tips=len(tips), tips_under_MRCA=nun, monophyletic=mono, residue117_posterior=lab))
    print(f"{name:12s} tips {len(tips):3d} | tips under MRCA {nun:3d} | monophyletic: {mono} | residue 117 posterior: {lab}")
pd.DataFrame(rows).to_csv("step3b_genus_mrca_states.csv", index=False)
print("\nNote: IQ-TREE trees are unrooted. 'All' uses an arbitrary root, so judge direction (gain vs loss) only from clades that are monophyletic and from an outgroup-rooted tree.")
