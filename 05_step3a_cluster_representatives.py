# Step 3a: make the de-duplicated alignment (one sequence per 95%-identity cluster) that steps 3, 6 and 7 need.
# Needs: pip install numpy pandas ; run step 1b first (makes step1b_clusters.csv).
# Usage: py step3a_cluster_representatives.py ALIGNMENT.clustal GENUS.csv        -> writes rep95_aln.fasta (headers ACCESSION|Genus)
import sys, re, collections, pandas as pd
seqs = collections.OrderedDict()
for l in open(sys.argv[1]):
    l = l.rstrip("\n")
    if not l.strip() or l.startswith("CLUSTAL") or l[0] == " ": continue
    m = re.match(r"(\S+)\s+([A-Za-z\-]+)(\s+\d+)?$", l)
    if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
names = list(seqs); ref = ([k for k in names if k.startswith("6M2Q")] or [k for k in names if "P0DTD1" in k])[0]
cols = [i for i, c in enumerate(seqs[ref]) if c != "-"]; end = cols[-1] if len(cols) <= 320 else cols[305]
cl = pd.read_csv("step1b_clusters.csv"); g = pd.read_csv(sys.argv[2]); gm = dict(zip(g.UniProt_ID, g.Genus)); first = {}
acc_of = {k: (k.split("|")[1] if k[:3] in ("tr|", "sp|") else k) for k in names}
for k in names:
    a = acc_of[k]
    if a in gm and a not in first: first[a] = k
reps = {}
for a, c in zip(cl.acc, cl.cluster95):
    if a in first and c not in reps: reps[c] = a
reps = dict(reps); sars = "P0DTD1"
if sars in first and sars not in reps.values():                       # force-include the SARS-CoV-2 reference so step 3 can number residues
    own = [c for c, a in zip(cl.cluster95, cl.acc) if a == sars]
    if own: reps[own[0]] = sars
with open("rep95_aln.fasta", "w") as f:
    for c, a in reps.items(): f.write(f">{a}|{gm[a]}\n{seqs[first[a]][:end + 1]}\n")
print("clusters:", len(reps), "| SARS-CoV-2 P0DTD1 included:", sars in reps.values(), "| written rep95_aln.fasta")
