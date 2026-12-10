# Step 6c: structure-guided check of the outgroup alignment at residues 116/117 (what sits at the Cys117 position in Nidovirales outside Coronaviridae?).
# Run: py step6c_structure_guided_outgroup_check.py      (needs step6b_outgroups.fasta from program 13, 6M2Q.pdb (downloaded if absent), internet; pip install biopython numpy pandas requests)
# Method: each outgroup nsp5 is predicted with ESMFold (https://api.esmatlas.com, free), superimposed on SARS-CoV-2 Mpro (6M2Q) by iterative CA matching on domains I+II (reference residues 1-184;
#   the first guess comes from a sequence alignment, then mutual-nearest CA pairs within 4 A are re-matched 6 times, so the final pairing is decided by the 3D structures), and the outgroup residue
#   closest to the CA of reference residues 41, 116, 117 and 145 is listed. Control: residues 41 and 145 should come out as His and Cys (catalytic dyad) if the superposition is meaningful.
# Outputs: step6c_models/*.pdb, step6c_structure_guided_residues.csv
# Caution: predicted structures with modest confidence; domain I+II fold is conserved in Nidovirales 3C-like proteases but loops near 116-117 can differ. A hint, not proof.
import os, re, sys, numpy as np, pandas as pd, requests, warnings; warnings.filterwarnings("ignore")
from Bio.PDB import PDBParser, Superimposer
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.Data.IUPACData import protein_letters_3to1 as t31
og = {}; cur = None
for l in open("step6b_outgroups.fasta"):
    l = l.strip()
    if l.startswith(">"): cur = l[1:]; og[cur] = ""
    else: og[cur] += l
seen = set(); pick = {}
for n, s in og.items():                       # one model per distinct protein, at most 8
    if s in seen or len(pick) >= 8 or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+", s): continue
    seen.add(s); pick[n] = s
os.makedirs("step6c_models", exist_ok=True)
if not os.path.exists("6M2Q.pdb"):
    if os.path.exists("pdb_cache/6M2Q.pdb"): open("6M2Q.pdb", "w").write(open("pdb_cache/6M2Q.pdb").read())
    else: open("6M2Q.pdb", "w").write(requests.get("https://files.rcsb.org/download/6M2Q.pdb", timeout=60).text)
P = PDBParser(QUIET=True); R = P.get_structure("r", "6M2Q.pdb")[0]; rc = max(R, key=lambda c: len([r for r in c if r.id[0] == " "]))
ref = {r.id[1]: r for r in rc if r.id[0] == " " and "CA" in r}; refnum = sorted(ref)
refseq = "".join(t31.get(ref[i].get_resname().capitalize(), "X") for i in refnum)
al = Align.PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -10; al.extend_gap_score = -0.5; al.mode = "global"
rows = []
for n, s in pick.items():
    f = f"step6c_models/{n}.pdb"
    if not os.path.exists(f):
        r = requests.post("https://api.esmatlas.com/foldSequence/v1/pdb/", data=s, timeout=180)
        if r.status_code != 200: print("ESMFold failed for", n, r.status_code); continue
        open(f, "w").write(r.text)
    M = P.get_structure("m", f)[0]["A"]; mres = [r for r in M if "CA" in r]; mca = np.array([r["CA"].coord for r in mres])
    plddt = 100 * np.mean([r["CA"].get_bfactor() for r in mres])
    a = al.align(refseq, s)[0]; pairs = [(i, j) for (s1, e1), (s2, e2) in zip(*a.aligned) for i, j in zip(range(s1, e1), range(s2, e2))]
    dom = [k for k, num in enumerate(refnum) if num <= 184]
    pairs = [(i, j) for i, j in pairs if i in dom]
    for it in range(7):
        fa = [ref[refnum[i]]["CA"] for i, j in pairs]; fb = [mres[j]["CA"] for i, j in pairs]
        sup = Superimposer(); sup.set_atoms(fa, fb); rot, tr = sup.rotran
        mca2 = mca @ rot + tr                                     # note: Biopython applies coord @ rot + tran
        rca = np.array([ref[refnum[i]]["CA"].coord for i in dom])
        D = np.linalg.norm(rca[:, None, :] - mca2[None, :, :], axis=2)
        nn_r = D.argmin(1); nn_m = D.argmin(0)
        pairs = [(dom[a_], int(nn_r[a_])) for a_ in range(len(dom)) if nn_m[nn_r[a_]] == a_ and D[a_, nn_r[a_]] < 4.0]
    rmsd = float(np.sqrt(np.mean([D[dom.index(i), j] ** 2 for i, j in pairs])))
    pm = dict(pairs); row = dict(outgroup=n, length=len(s), mean_pLDDT=round(plddt, 1), matched_CA=len(pairs), rmsd_matched=round(rmsd, 2))
    for site in (41, 116, 117, 145):
        i = refnum.index(site)
        if i in pm: j = pm[i]; row[f"res_at_{site}"] = mres[j].get_resname() + str(mres[j].id[1]); row[f"d_{site}"] = round(float(D[dom.index(i), j]), 2)
        else:
            j = int(D[dom.index(i)].argmin()); row[f"res_at_{site}"] = "(no match <4A: nearest " + mres[j].get_resname() + str(mres[j].id[1]) + ")"; row[f"d_{site}"] = round(float(D[dom.index(i), j]), 2)
    rows.append(row)
t = pd.DataFrame(rows); t.to_csv("step6c_structure_guided_residues.csv", index=False); pd.set_option("display.width", 250); print(t.to_string(index=False))
print("\nControl result: outgroups with His at the 41 position:", int(t.res_at_41.str.startswith("HIS").sum()), "of", len(t), "; with Cys at the 145 position:", int(t.res_at_145.str.startswith("CYS").sum()), "of", len(t))
print("\nRead: if residues at 41 are His and at 145 are Cys in most outgroups, the superposition found the active site and the residue listed at 117 is the structural counterpart. Compare with the residue the sequence alignments of program 13 gave (they disagreed).")
