# Step 9: (a) residue 116 and 117 states per SUBGENUS (Gamma/Delta have Cys at 116, not 117: is the site "absent" or "shifted"?)
#         (b) which other columns covary with column 117 (mutual information, weighted so each 95% identity cluster counts once, ranked by MI minus the column mean): candidate compensating residues, hypotheses only.
#         This is an exploratory candidate finder. The coupling strength reported in the paper comes from program 16 (mean-field DCA, 80% clusters, average product correction, top ten couplings per position).
# Needs: numpy pandas ; your alignment + genus table ; step1b_clusters.csv ; taxid_subgenus.csv
# Usage: py step9_116_117_and_coupling.py ALIGNMENT.clustal GENUS.csv
import sys, re, collections, numpy as np, pandas as pd
def load_clustal(aln_file, gcsv):
    seqs = collections.OrderedDict()
    for l in open(aln_file):
        l = l.rstrip("\n")
        if not l.strip() or l.startswith("CLUSTAL") or l[0] == " ": continue
        m = re.match(r"(\S+)\s+([A-Za-z\-]+)(\s+\d+)?$", l)
        if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
    names = list(seqs)
    ref = ([k for k in names if k.startswith("6M2Q")] or [k for k in names if "P0DTD1" in k])[0]
    cols = [i for i, c in enumerate(seqs[ref]) if c != "-"]; end = cols[-1] if len(cols) <= 320 else cols[305]
    A = np.array([list(seqs[k])[:end + 1] for k in names])
    acc = [k.split("|")[1] if k[:3] in ("tr|", "sp|") else k for k in names]
    g = pd.read_csv(gcsv); gm = dict(zip(g.UniProt_ID, g.Genus)); tm = dict(zip(g.UniProt_ID, g.Taxonomy_ID))
    genus = np.array([gm.get(a, "ref") for a in acc]); keep = genus != "ref"
    refrow = np.array(list(seqs[ref]))[:end + 1]
    pos2col = {i + 1: c for i, c in enumerate([c for c in cols if c <= end])}   # Mpro residue number -> alignment column (0-based)
    return A[keep], genus[keep], np.array(acc)[keep], np.array([tm.get(a) for a in acc])[keep], pos2col

A, genus, acc, tax, pos2col = load_clustal(sys.argv[1], sys.argv[2])
sg = pd.read_csv("taxid_subgenus.csv"); sm = dict(zip(sg.Taxonomy_ID, sg.subgenus)); sub = np.array([sm.get(t, genus[i] + "_unassigned") for i, t in enumerate(tax)])
c116, c117 = A[:, pos2col[116]], A[:, pos2col[117]]
df = pd.DataFrame(dict(genus=genus, subgenus=sub, r116=c116, r117=c117))
t = df.groupby(["genus", "subgenus"]).agg(n=("r117", "size"), pct_C117=("r117", lambda s: 100 * (s == "C").mean()), pct_C116=("r116", lambda s: 100 * (s == "C").mean()),
    common117=("r117", lambda s: s.value_counts().index[0]), common116=("r116", lambda s: s.value_counts().index[0])).round(1)
print(t.to_string()); t.to_csv("step9_116_117_by_subgenus.csv")
print("\nIf Gamma/Delta have C116 but not C117, say 'the Cys position shifted by one residue', NOT 'the site is absent', until structure confirms the sulfur location (step 10).")
cl = pd.read_csv("step1b_clusters.csv"); cmap = dict(zip(cl.acc, cl.cluster95)); lab = np.array([cmap.get(a, -1) for a in acc]); w = 1.0 / np.array([(lab == k).sum() for k in lab], float); w /= w.sum()
AA = "ACDEFGHIKLMNPQRSTVWY"; idx = {a: i for i, a in enumerate(AA)}
X = np.array([[idx.get(c, 20) for c in r] for r in A]); L = X.shape[1]
def onehot(col): 
    o = np.zeros((len(X), 21)); o[np.arange(len(X)), X[:, col]] = 1; return o
c = pos2col[117]; O = onehot(c); p_i = (O * w[:, None]).sum(0)
mi = np.zeros(L)
for j in range(L):
    Oj = onehot(j); pj = (Oj * w[:, None]).sum(0); J = (O * w[:, None]).T @ Oj
    nz = J > 0; mi[j] = (J[nz] * np.log(J[nz] / np.outer(p_i, pj)[nz])).sum()
mi_mean_j = mi.mean(); mic = mi - mi_mean_j   # rank by mutual information minus the column mean
inv = {col: p for p, col in pos2col.items()}
top = [(inv.get(j), round(float(mic[j]), 3)) for j in np.argsort(-mic)[:15] if j != c and inv.get(j)]
print("Top columns covarying with residue 117 (Mpro numbering, MI minus column-mean):", top)
print("These are candidates only. High MI here is confounded by phylogeny (Gamma/Delta vs rest). Use as hypotheses for the structure check, not as a result.")
