# Step 4: Cys117 (and 41/145) by subgenus. Genus hides the pattern: Cys117 is absent from Embecovirus (Beta) but present in Sarbeco-/Merbecovirus.
# Needs: pip install numpy pandas requests matplotlib ; run in the folder with step1b_clusters.csv (from step 1b)
# Usage: py step4_cys117_by_subgenus.py ALIGNMENT.clustal GENUS.csv
#   (looks up the subgenus of each Taxonomy_ID once from UniProt's taxonomy service and caches it in taxid_subgenus.csv)
import sys, re, os, collections, numpy as np, pandas as pd, requests
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
aln_file, gcsv = sys.argv[1], sys.argv[2]
g = pd.read_csv(gcsv)
if not os.path.exists("taxid_subgenus.csv"):
    out = []
    for t in sorted(g.Taxonomy_ID.unique()):
        r = requests.get(f"https://rest.uniprot.org/taxonomy/{t}", timeout=30).json()
        sg = [x["scientificName"] for x in r.get("lineage", []) if x["rank"] == "subgenus"]; out.append((t, sg[0] if sg else None))
    pd.DataFrame(out, columns=["Taxonomy_ID", "subgenus"]).to_csv("taxid_subgenus.csv", index=False)
sgm = pd.read_csv("taxid_subgenus.csv").set_index("Taxonomy_ID").subgenus.to_dict()
seqs = collections.OrderedDict()
for l in open(aln_file):
    l = l.rstrip("\n")
    if not l.strip() or l.startswith("CLUSTAL") or l[0] == " ": continue
    m = re.match(r"(\S+)\s+([A-Za-z\-]+)(\s+\d+)?$", l)
    if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
ref = [k for k in seqs if k.startswith("6M2Q")][0]; cols = [i for i, c in enumerate(seqs[ref]) if c != "-"]
acc = {k.split("|")[1]: k for k in seqs if k[:3] in ("tr|", "sp|")}
rows = []
for _, r in g.iterrows():
    k = acc.get(r.UniProt_ID)
    if not k: continue
    s = seqs[k]; rows.append(dict(genus=r.Genus.replace("coronavirus", ""), subgenus=sgm.get(r.Taxonomy_ID) or "unassigned", org=r.Organism_Name,
        a41=s[cols[40]], a117=s[cols[116]], a145=s[cols[144]]))
d = pd.DataFrame(rows)
def agg(x):
    return pd.Series(dict(sequences=len(x), species=x.org.nunique(), pct_Cys117=round(100 * (x.a117 == "C").mean(), 1), residues117=dict(collections.Counter(x.a117).most_common(3)),
        pct_His41=round(100 * (x.a41 == "H").mean(), 1), pct_Cys145=round(100 * (x.a145 == "C").mean(), 1)))
T = d.groupby(["genus", "subgenus"]).apply(agg).reset_index()
# species-level (one vote per species) Cys117 call to remove redundancy
sp = d.groupby(["genus", "subgenus", "org"]).a117.agg(lambda s: (s == "C").mean()).reset_index()
T2 = sp.groupby(["genus", "subgenus"]).a117.agg(species_n="count", pct_species_with_Cys117=lambda s: round(100 * (s >= 0.5).mean(), 1)).reset_index()
T = T.merge(T2, on=["genus", "subgenus"]).sort_values(["genus", "pct_Cys117"], ascending=[True, False])
T.to_csv("step4_cys117_by_subgenus.csv", index=False); print(T.to_string(index=False))
fig, ax = plt.subplots(figsize=(8, 5)); T = T.reset_index(drop=True)
colr = {"Alpha": "#2e86c1", "Beta": "#c0392b", "Gamma": "#7d6608", "Delta": "#1e8449"}
ax.barh(range(len(T)), T.pct_species_with_Cys117, color=[colr[x] for x in T.genus])
ax.set_yticks(range(len(T))); ax.set_yticklabels([f"{s} (n={n})" for s, n in zip(T.subgenus, T.species_n)], fontsize=7); ax.invert_yaxis()
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=c, label=g + "coronavirus") for g, c in colr.items()], loc="lower right", fontsize=8, title="Genus")
ax.set_xlabel("% of species with Cys at position 117 (one vote per species)"); ax.set_title("Cys117 by subgenus (colour = genus)", fontsize=10)
plt.tight_layout(); plt.savefig("step4_cys117_by_subgenus.png", dpi=200); print("saved step4_cys117_by_subgenus.png")
