# Step 6: ROOT the tree with outgroup Mpro sequences (Tobaniviridae/Roniviridae/Mesoniviridae etc.) and re-ask: was Cys117 GAINED in Alpha/Beta or LOST in Gamma/Delta/Embeco?
# This is the single most important analysis: without a root, "gain vs loss" is undecided (step 3 was unrooted).
# Needs: pip install biopython pandas requests ; IQ-TREE 2 (iqtree2.exe) ; internet.
# Input: step3_clean.fasta (made by step 3; 106 cluster representatives), plus the SARS-CoV-2 reference name text.
# Usage: py step6_outgroup_rooted_ancestry.py step3_clean.fasta C:\path\iqtree2.exe
# What it does: (1) downloads outgroup nsp5 sequences from UniProt (Torovirinae/Tobaniviridae, Roniviridae, Mesoniviridae, Medioniviridae, Euroniviridae),
# (2) aligns each to SARS-CoV-2 Mpro (pairwise) and slots it into your alignment columns, (3) runs IQ-TREE with the outgroups as root, (4) prints the ancestral state of residue 117 at key ancestors.
# CAUTION: outgroup Mpro is only ~25-35% identical, so alignment near residue 117 may be uncertain. Read the printed alignment window and the posterior probabilities; if they are <0.7 say "undecided".
import sys, re, subprocess, os, requests, pandas as pd
from Bio import AlignIO, Phylo, pairwise2
from Bio.Align import substitution_matrices
aln_file, IQ = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "iqtree2")
aln = AlignIO.read(aln_file, "fasta"); seq = {r.id: str(r.seq).upper() for r in aln}
ref = [n for n in seq if "P0DTD1" in n][0]; L = len(next(iter(seq.values())))
refcols = [i for i, c in enumerate(seq[ref]) if c != "-"]; refseq = seq[ref].replace("-", "")
# ---- 1. outgroups ----
fa = "step6_outgroups.fasta"
if not os.path.exists(fa):
    q = '(taxonomy_id:11118 OR taxonomy_id:76804 OR taxonomy_id:1203539 OR taxonomy_id:2501931 OR taxonomy_id:1980413) NOT taxonomy_id:11118'
    # Simple, transparent query: nidovirus families outside Coronaviridae. We take any entry that has a chain called 3C-like / 3CL / main protease / nsp5.
    fam = ["Tobaniviridae", "Roniviridae", "Mesoniviridae", "Medioviridae", "Euroniviridae", "Abnidovirineae", "Torovirinae", "Okanivirinae"]
    out = []
    for f in fam:
        r = requests.get("https://rest.uniprot.org/uniprotkb/search", params=dict(query=f'(taxonomy_name:{f}) AND (ft_chain:"3C-like" OR ft_chain:"3CL" OR ft_chain:"main protease" OR ft_chain:nsp5)', format="json", size=50), timeout=60)
        for e in r.json().get("results", []):
            for ft in e.get("features", []):
                d = ft.get("description", "")
                if ft["type"] == "Chain" and re.search(r"3C|main protease|nsp5|3CL", d, re.I):
                    s = e["sequence"]["value"][ft["location"]["start"]["value"] - 1: ft["location"]["end"]["value"]]
                    if 250 <= len(s) <= 360: out.append((f"OUT_{f}_{e['primaryAccession']}", s))
    seen = set(); out = [(n, s) for n, s in out if not (s in seen or seen.add(s))][:12]
    open(fa, "w").write("".join(f">{n}\n{s}\n" for n, s in out)); print("outgroups found:", len(out))
outs = [(l[1:].strip(), None) for l in open(fa) if l.startswith(">")]
og = {}; cur = None
for l in open(fa):
    l = l.strip()
    if l.startswith(">"): cur = l[1:]; og[cur] = ""
    elif cur: og[cur] += l
assert og, "no outgroup sequences found: check the internet connection and the UniProt query in this program"
# ---- 2. pairwise-align each outgroup to the reference and map onto your columns ----
B = substitution_matrices.load("BLOSUM62")
rooted = dict(seq)
for n, s in og.items():
    a = pairwise2.align.globalds(refseq, s, B, -10, -0.5, one_alignment_only=True)[0]
    row = ["-"] * L; k = 0
    for x, y in zip(a.seqA, a.seqB):
        if x != "-":
            if y != "-": row[refcols[k]] = y
            k += 1
    ident = sum(1 for x, y in zip(a.seqA, a.seqB) if x == y) / len(refseq)
    r = "".join(row); print(n, "identity to SARS-CoV-2 Mpro: %.0f%%" % (100 * ident), "| window 110-125:", r[refcols[109]:refcols[124]])
    rooted[re.sub(r"[^A-Za-z0-9_.\-]", "_", n)] = r
with open("step6_rooted.fasta", "w") as f:
    for n, s in rooted.items(): f.write(f">{n}\n{s}\n")
# ---- 3. IQ-TREE rooted on outgroups ----
prefix = "step6_iq"; ogn = ",".join(re.sub(r"[^A-Za-z0-9_.\-]", "_", n) for n in og)
if not os.path.exists(prefix + ".state"):
    subprocess.run([IQ, "-s", "step6_rooted.fasta", "-m", "LG+G4", "-fast", "--ancestral", "-o", ogn, "-T", "1", "--prefix", prefix, "-quiet"], check=True)
tree = Phylo.read(prefix + ".treefile", "newick")
state = pd.read_csv(prefix + ".state", sep=r"\s+", comment="#")
pc = [c for c in state.columns if c.startswith("p_")]
site = refcols[116] + 1; sub = state[state.Site == site].set_index("Node")
def tip(n): return rooted[n][refcols[116]]
def at(cl):
    if cl.is_terminal(): return tip(cl.name), 1.0
    nm = cl.name.split("/")[0] if cl.name else None
    if nm in sub.index: r = sub.loc[nm]; p = r[pc].astype(float); return r["State"], float(p.max())
    return "?", 0
def post(cl):
    if cl.is_terminal(): return {tip(cl.name): 1.0}
    nm = cl.name.split("/")[0] if cl.name else None
    if nm in sub.index:
        r = sub.loc[nm]; d = {c[2:]: float(r[c]) for c in pc}; return {k: round(v, 2) for k, v in sorted(d.items(), key=lambda kv: -kv[1])[:3]}
    return {}
G = {}
for t in tree.get_terminals():
    m = re.search(r"(Alpha|Beta|Gamma|Delta)", t.name)
    if m: G.setdefault(m.group(1), []).append(t)
print("\nOutgroup-rooted tree (IQ-TREE -fast search, so topology is approximate) written to", prefix + ".treefile")
print("Ancestral residue 117 (top 3 states with posterior probability):")
def show(label, tips):
    if not tips: return
    c = tree.common_ancestor(tips); print("  %-22s tips under node = %3d  %s" % (label, c.count_terminals(), post(c)))
for g, t in G.items(): show("MRCA " + g, t)
show("MRCA Gamma+Delta", G.get("Gamma", []) + G.get("Delta", []))
show("MRCA Alpha+Gamma+Delta", G.get("Alpha", []) + G.get("Gamma", []) + G.get("Delta", []))
ing = [t for t in tree.get_terminals() if not t.name.startswith("OUT_")]
show("MRCA all coronaviruses", ing)
print("  tip states of outgroups at residue 117 (from the pairwise alignment, uncertain):", {t.name[:34]: tip(t.name) for t in tree.get_terminals() if t.name.startswith("OUT_")})
print("READ THIS: if the 'MRCA all coronaviruses' posterior for one state is below 0.7, the direction of change (gain vs loss) is undecided. Keep step6_iq.state, step6_iq.treefile and this printout as the record of the run.")
