# Step 5: (a) all 12 cysteines of SARS-CoV-2 Mpro across the alignment, (b) residues in contact with Cys117 and whether they change together with Cys117 (lineages with vs without Cys).
# Needs: pip install numpy pandas scipy gemmi requests ; run in the folder with taxid_subgenus.csv (step 4) and pdb_cache/6M2Q.pdb (step 2) - or let it download 6M2Q.
# Usage: py step5_cys_panel_and_117_neighbours.py ALIGNMENT.clustal GENUS.csv
import sys, re, os, collections, numpy as np, pandas as pd, gemmi, requests
from scipy.stats import fisher_exact
aln_file, gcsv = sys.argv[1], sys.argv[2]
g = pd.read_csv(gcsv); seqs = collections.OrderedDict()
for l in open(aln_file):
    l = l.rstrip("\n")
    if not l.strip() or l.startswith("CLUSTAL") or l[0] == " ": continue
    m = re.match(r"(\S+)\s+([A-Za-z\-]+)(\s+\d+)?$", l)
    if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
ref = [k for k in seqs if k.startswith("6M2Q")][0]; cols = [i for i, c in enumerate(seqs[ref]) if c != "-"]
acc = {k.split("|")[1]: k for k in seqs if k[:3] in ("tr|", "sp|")}
sg = pd.read_csv("taxid_subgenus.csv").set_index("Taxonomy_ID").subgenus.to_dict()
recs = [(r.UniProt_ID, r.Genus.replace("coronavirus", ""), sg.get(r.Taxonomy_ID) or "unassigned", r.Organism_Name, seqs[acc[r.UniProt_ID]]) for _, r in g.iterrows() if r.UniProt_ID in acc]
# one vote per species: take the most common residue per species per position later
WT = "".join(seqs[ref][c] for c in cols)
grp = lambda gn, sgn: "Cys117 present" if (gn in ("Alpha", "Beta") and sgn != "Embecovirus") else "Cys117 absent"
# lineages by 117 state directly (what the data say)
def aa(rec, pos): return rec[4][cols[pos - 1]]
spec = collections.defaultdict(list)
for r in recs: spec[(r[1], r[2], r[3])].append(r)
def species_call(rs, pos): return collections.Counter(aa(r, pos) for r in rs).most_common(1)[0][0]
# ---- (a) cysteine panel ----
cys = [i + 1 for i, c in enumerate(WT) if c == "C"]; print("Cys positions in 6M2Q numbering:", cys)
rows = []
for p in cys:
    for gn in ["Alpha", "Beta", "Gamma", "Delta"]:
        sp = [species_call(v, p) for k, v in spec.items() if k[0] == gn]
        rows.append(dict(pos=p, genus=gn, species=len(sp), pct_Cys=round(100 * np.mean([x == "C" for x in sp]), 1)))
P = pd.DataFrame(rows).pivot(index="pos", columns="genus", values="pct_Cys"); P.to_csv("step5_cysteine_panel_species_pct.csv"); print(P.to_string())
# ---- (b) neighbours of Cys117 ----
if not os.path.exists("6M2Q.pdb"):
    open("6M2Q.pdb", "wb").write(requests.get("https://files.rcsb.org/download/6M2Q.pdb", timeout=60).content)
st = gemmi.read_structure("6M2Q.pdb"); st.setup_entities(); ns = gemmi.NeighborSearch(st[0], st.cell, 6).populate()
c = st[0]["A"]; sg117 = [a for a in c[str(117)][0] if a.name == "SG"][0] if False else [a for r in c if r.seqid.num == 117 for a in r if a.name == "SG"][0]
near = set()
for m in ns.find_atoms(sg117.pos, "\0", radius=6.0):
    cra = m.to_cra(st[0])
    if cra.residue.seqid.num != 117: near.add((cra.chain.name, cra.residue.seqid.num, cra.residue.name))
near = sorted({(n, nm) for ch, n, nm in near if ch == "A" and n <= 306 and nm != "HOH"}); print("\nresidues within 6 A of Cys117 SG (chain A):", near)
has = {k: species_call(v, 117) == "C" for k, v in spec.items()}; rows = []
for n, nm in near:
    calls = {k: species_call(v, n) for k, v in spec.items()}
    wtres = WT[n - 1]; a = sum(1 for k in spec if has[k] and calls[k] == wtres); b = sum(1 for k in spec if has[k] and calls[k] != wtres)
    cc = sum(1 for k in spec if not has[k] and calls[k] == wtres); d = sum(1 for k in spec if not has[k] and calls[k] != wtres)
    odds, pv = fisher_exact([[a, b], [cc, d]])
    top_nc = collections.Counter(calls[k] for k in spec if not has[k]).most_common(2)
    rows.append(dict(pos=n, wt=nm, pct_same_as_SARS2_in_Cys117_species=round(100 * a / max(a + b, 1), 1), pct_same_in_noCys117_species=round(100 * cc / max(cc + d, 1), 1), top_residues_noCys117=str(top_nc), fisher_p=pv))
N = pd.DataFrame(rows).sort_values("fisher_p"); N["fisher_p_bonferroni"] = (N.fisher_p * len(N)).clip(upper=1); N.to_csv("step5_cys117_neighbours.csv", index=False)
print(f"species with Cys117: {sum(has.values())}, without: {len(has) - sum(has.values())}"); print(N.round(4).to_string(index=False))
print("\nNote: species (and lineages) are not independent; Fisher p-values are descriptive only, not phylogeny-corrected.")
