# Step 3: ancestral-state reconstruction of residue 117 (and 41, 145) on a maximum-likelihood tree (IQ-TREE 2).
# Question answered: how many independent times was Cys117 gained or lost, and on which branches?
# Needs: pip install biopython pandas ; IQ-TREE 2 binary (https://iqtree.github.io/ , Windows: download zip, note path to iqtree2.exe)
# Input alignment: FASTA or Clustal, Mpro only, ideally DEDUPLICATED (e.g. one sequence per species/strain cluster, <=95% identity)
# (Bootstrap support is not needed for the state table; add "-B", "1000" to cmd below for UFBoot if you want it, it is slow.)
# Usage: py step3_ancestral_cys117.py ALIGNMENT [IQTREE_EXE] [REFERENCE_NAME_SUBSTRING] [GENUS_CSV]
#   REFERENCE_NAME_SUBSTRING = text in the header of the SARS-CoV-2 sequence (default P0DTD1); sets numbering (6M2Q numbering, Cys117 = 117th residue)
#   GENUS_CSV (optional) = two columns: name,genus   (name must equal the alignment header); otherwise genus is read from header text Alpha/Beta/Gamma/Delta
import sys, os, re, subprocess, collections, io
import pandas as pd
from Bio import AlignIO, Phylo
aln_file = sys.argv[1]; IQ = sys.argv[2] if len(sys.argv) > 2 else "iqtree2"
REFKEY = sys.argv[3] if len(sys.argv) > 3 else "P0DTD1"; GCSV = sys.argv[4] if len(sys.argv) > 4 else None
fmt = "clustal" if open(aln_file).readline().startswith("CLUSTAL") else "fasta"
aln = AlignIO.read(aln_file, fmt)
names = [r.id for r in aln]; seq = {r.id: str(r.seq).upper() for r in aln}
ref = [n for n in names if REFKEY in n]
assert ref, f"no sequence name contains {REFKEY}"; ref = ref[0]; print("reference:", ref)
cols = {}; k = 0
for c, ch in enumerate(seq[ref]):
    if ch != "-": k += 1; cols[k] = c
SITES = {41: "His41", 117: "Cys117", 145: "Cys145"}
print({SITES[p]: seq[ref][cols[p]] for p in SITES}, "(should be H, C, C)")
# ---- run IQ-TREE: tree + ancestral states ----
prefix = "step3_iq"
# IQ-TREE stops if a sequence is duplicated/ names contain odd characters; we write a clean copy
clean = {n: re.sub(r"[^A-Za-z0-9_.\-]", "_", n) for n in names}
with open("step3_clean.fasta", "w") as f:
    for n in names: f.write(f">{clean[n]}\n{seq[n]}\n")
if not os.path.exists(prefix + ".state"):
    cmd = [IQ, "-s", "step3_clean.fasta", "-m", "LG+G4", "--ancestral", "-T", "1", "--prefix", prefix, "-quiet"]
    print(" ".join(cmd)); subprocess.run(cmd, check=True)
tree = Phylo.read(prefix + ".treefile", "newick")
state = pd.read_csv(prefix + ".state", sep=r"\s+", comment="#")
pcols = [c for c in state.columns if c.startswith("p_")]
inv = {v: k for k, v in clean.items()}
# genus labels
genus = {}
if GCSV:
    g = pd.read_csv(GCSV); genus = {clean.get(a, a): b for a, b in zip(g.iloc[:, 0], g.iloc[:, 1])}
for n in names:
    m = re.search(r"(Alpha|Beta|Gamma|Delta)", n); genus.setdefault(clean[n], m.group(1) if m else "?")
rows = []
for pos, lab in SITES.items():
    site = cols[pos] + 1                                  # IQ-TREE sites are 1-based alignment columns
    sub = state[state.Site == site].set_index("Node")
    # tips
    tipstate = {clean[n]: seq[n][cols[pos]] for n in names}
    # internal nodes
    node_state = {}
    for nd, r in sub.iterrows():
        pp = r[pcols].astype(float); node_state[nd] = (r["State"], float(pp.max()))
    def st(cl):
        if cl.is_terminal(): return tipstate[cl.name], 1.0
        return node_state.get(cl.name.split("/")[0], (None, 0))
    events = []
    def walk(parent):
        ps, pp = st(parent)
        for ch in parent.clades:
            cs, cp = st(ch)
            tips = [t.name for t in ch.get_terminals()]
            if ps and cs and ps != cs and pp >= 0.8 and cp >= 0.8:
                gc = collections.Counter(genus.get(t, "?") for t in tips)
                events.append(dict(site=lab, parent_state=ps, child_state=cs, pp_parent=round(pp, 3), pp_child=round(cp, 3), n_tips=len(tips), genus_of_tips=dict(gc), example_tips=";".join(inv.get(t, t) for t in tips[:3])))
            walk(ch)
    walk(tree.root)
    rows += events
    tc = collections.Counter(tipstate.values())
    rs = st(tree.root)
    print(f"\n{lab}: tip states {dict(tc)} ; root state {rs[0]} (pp {rs[1]:.2f}) ; confident state changes (pp>=0.8 on both ends): {len(events)}")
    for e in events: print("  ", e["parent_state"], "->", e["child_state"], "| tips:", e["n_tips"], e["genus_of_tips"], "| pp", e["pp_parent"], e["pp_child"])
pd.DataFrame(rows).to_csv("step3_state_changes.csv", index=False)
print("\nwrote step3_state_changes.csv ; tree: step3_iq.treefile ; node states: step3_iq.state")
print("Interpretation guide: root state with pp<0.8 = ancestral state uncertain; report probabilities, never just letters.")
