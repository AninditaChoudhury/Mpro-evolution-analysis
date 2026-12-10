# Step 7: phylogeny-corrected evolutionary rate per site (IQ-TREE, gamma-rate categories) vs experimental tolerance (Flynn 2022).
# Why: raw conservation (step 1b) counts related sequences as independent. A tree-based rate does not. This is the honest version of the "conservation predicts tolerance" claim.
# Needs: IQ-TREE 2 ; pandas scipy ; step1_per_position.csv (step 1) ; step3_clean.fasta (step 3)
# Usage: py step7_site_rates_vs_dms.py step3_clean.fasta C:\path\iqtree2.exe
import sys, os, subprocess, pandas as pd, numpy as np
from scipy.stats import spearmanr
fa, IQ = sys.argv[1], (sys.argv[2] if len(sys.argv) > 2 else "iqtree2")
if not os.path.exists("step7_iq.rate"): subprocess.run([IQ, "-s", fa, "-m", "LG+G4"] + (["-te", "step3_iq.treefile"] if os.path.exists("step3_iq.treefile") else []) + ["--rate", "-T", "1", "--prefix", "step7_iq", "-quiet"], check=True)   # reuses the step 3 tree (fast, seconds); without it IQ-TREE also searches a tree (slow)
r = pd.read_csv("step7_iq.rate", sep="\t", comment="#")
names = [l[1:].strip() for l in open(fa) if l.startswith(">")]; seqs = {}; cur = None
for l in open(fa):
    l = l.strip()
    if l.startswith(">"): cur = l[1:]; seqs[cur] = ""
    elif cur: seqs[cur] += l
ref = [n for n in seqs if "P0DTD1" in n][0]; rcols = [i for i, c in enumerate(seqs[ref]) if c != "-"]
import difflib   # the P0DTD1 row of the alignment can miss a residue (D248 in my data): map Mpro numbering by matching to the true sequence
WT = "SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ"
rs = "".join(seqs[ref][c] for c in rcols).upper(); cols = {}
for a, b, n in difflib.SequenceMatcher(None, WT, rs, autojunk=False).get_matching_blocks():
    for k in range(n): cols[a + k] = rcols[b + k]
print("Mpro residues mapped to alignment columns:", len(cols), "of", len(WT))
rate = r.set_index("Site")["Rate"] if "Rate" in r.columns else r.set_index("Site").iloc[:, 0]
d = pd.read_csv("step1_per_position.csv")
pos = d.pos.values; x = np.array([rate.get(cols[p - 1] + 1, np.nan) if (p - 1) in cols else np.nan for p in pos]); y = d.dms_mean.values
ok = ~np.isnan(x); rho, p = spearmanr(x[ok], y[ok])
print("Spearman rho (site rate vs mean DMS tolerance), n=%d: %.3f (p=%.1e)" % (ok.sum(), rho, p))
print("Expectation: NEGATIVE (fast-evolving sites tolerate more).  Compare: step 1b raw identity rho=-0.61.")
d["site_rate"] = x; d.to_csv("step7_rate_vs_dms.csv", index=False)
for p_, lab in [(41, "His41"), (117, "Cys117"), (145, "Cys145")]:
    print(lab, "rate=%.3f" % x[list(pos).index(p_)], "DMS tolerance=%.3f" % y[list(pos).index(p_)])
