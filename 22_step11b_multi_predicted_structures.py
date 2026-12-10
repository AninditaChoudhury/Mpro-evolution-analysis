# Step 11b (extension of step 11): up to 4 DIFFERENT species per subgenus instead of one, to test whether the 116/117 sulfur geometry is consistent across models.
# Resumable: models already saved in step11_models are reused. Run the same command again if it is interrupted.
# Output: step11b_multi_models.csv and step11b_consistency.csv.
# (original step 11 header follows)
# Step 11: predict the structure of Mpro from Gamma, Delta, Embeco- (and, as controls, Alpha and Sarbecovirus) representatives with the ESMFold web service,
# superpose each on SARS-CoV-2 Mpro (PDB 6M2Q) and ask: where is the sulfur of the Cys at residue 116 (Gamma/Delta) relative to the Cys117 sulfur of SARS-CoV-2?
# Needs: pip install biopython numpy pandas requests ; internet (https://api.esmatlas.com , free, no key) ; the 6M2Q structure (from step 7: pdb_cache\6M2Q.pdb, or it is downloaded)
# Usage: py step11b_multi_predicted_structures.py ALIGNMENT.clustal GENUS.csv
# CAUTION: these are PREDICTED models, not experiments. Report pLDDT (confidence). The result is a hypothesis about geometry, not evidence of function.
import os, sys, re, collections, numpy as np, pandas as pd, requests
import warnings; warnings.filterwarnings("ignore")
from Bio.PDB import PDBParser, Superimposer
seqs = collections.OrderedDict()
for l in open(sys.argv[1]):
    l = l.rstrip("\n")
    if not l.strip() or l.startswith("CLUSTAL") or l[0] == " ": continue
    m = re.match(r"(\S+)\s+([A-Za-z\-]+)(\s+\d+)?$", l)
    if m: seqs[m.group(1)] = seqs.get(m.group(1), "") + m.group(2)
names = list(seqs); ref = [k for k in names if k.startswith("6M2Q")][0]; rcols = [i for i, c in enumerate(seqs[ref]) if c != "-"]; end = rcols[-1]
g = pd.read_csv(sys.argv[2]); tm = dict(zip(g.UniProt_ID, g.Taxonomy_ID)); sg = pd.read_csv("taxid_subgenus.csv"); sm = dict(zip(sg.Taxonomy_ID, sg.subgenus))
acc_of = {k: (k.split("|")[1] if k[:3] in ("tr|", "sp|") else k) for k in names}
want = ["Igacovirus", "Buldecovirus", "Embecovirus", "Tegacovirus", "Sarbecovirus"]; pick = {}; seen = collections.defaultdict(set); NPER = 4
for k in names:
    s = sm.get(tm.get(acc_of[k])); r = seqs[k][:end + 1]; tx = tm.get(acc_of[k])
    if s in want and tx not in seen[s] and len(seen[s]) < NPER and 280 <= len(r.replace("-", "")) <= 320 and r.count("-") < 20 and re.fullmatch("[ACDEFGHIKLMNPQRSTVWY]+", r.replace("-", "").upper()):
        seen[s].add(tx); pick[(s, acc_of[k])] = k      # distinct species (Taxonomy_ID); only clean sequences (no X)
print("chosen sequences:", [a for (_, a) in pick])
os.makedirs("step11_models", exist_ok=True)
if not os.path.exists("6M2Q.pdb"):
    if os.path.exists("pdb_cache/6M2Q.pdb"): open("6M2Q.pdb", "w").write(open("pdb_cache/6M2Q.pdb").read())
    else: open("6M2Q.pdb", "w").write(requests.get("https://files.rcsb.org/download/6M2Q.pdb", timeout=60).text)
P = PDBParser(QUIET=True); refS = P.get_structure("r", "6M2Q.pdb")[0]
refch = max(refS, key=lambda c: len([r for r in c if r.id[0] == " "])); refd = {r.id[1]: r for r in refch if r.id[0] == " " and "CA" in r}   # by residue number (6M2Q has a few unobserved residues)
refseq = seqs[ref][:end + 1]; rows = []
for (s, _a), k in pick.items():
    row = seqs[k][:end + 1]; us = row.replace("-", "").upper(); f = f"step11_models/{s}_{acc_of[k]}.pdb"
    if not os.path.exists(f):
        r = requests.post("https://api.esmatlas.com/foldSequence/v1/pdb/", data=us, timeout=180); assert r.status_code == 200, (s, r.status_code, r.text[:100]); open(f, "w").write(r.text)
    M = P.get_structure("m", f)[0]; mres = [r for r in M["A"] if "CA" in r]
    # alignment column -> residue index in each structure (6M2Q numbering follows rcols order; model numbering follows the ungapped target sequence)
    ri = {}; mi = {}; a = b = 0
    for c in range(end + 1):
        if refseq[c] != "-": ri[c] = a; a += 1
        if row[c] != "-": mi[c] = b; b += 1
    com = [c for c in range(end + 1) if c in ri and c in mi]
    ok = [c for c in com if (ri[c] + 1) in refd and ri[c] + 1 <= 184]   # superpose on domains I+II (residues 1-184): domain III can sit differently in a monomer model
    fa = [refd[ri[c] + 1]["CA"] for c in ok]; fb = [mres[mi[c]]["CA"] for c in ok]
    sup = Superimposer(); sup.set_atoms(fa, fb); sup.apply(M.get_atoms())
    plddt = 100 * np.mean([at.get_bfactor() for at in M.get_atoms() if at.get_id() == "CA"])   # the web service writes pLDDT as 0-1
    sg117 = refd[117]["SG"].coord; col116, col117 = rcols[115], rcols[116]
    def sg_dist(col):
        if col not in mi: return None, None
        res = mres[mi[col]]
        return (res.get_resname(), round(float(np.linalg.norm(res["SG"].coord - sg117)), 2)) if "SG" in res else (res.get_resname(), None)
    r116, d116 = sg_dist(col116); r117, d117 = sg_dist(col117)
    rows.append(dict(subgenus=s, accession=acc_of[k], aligned_CA=len(ok), rmsd_CA=round(sup.rms, 2), mean_pLDDT=round(plddt, 1), residue_at_116=r116, SG116_to_refSG117_A=d116, residue_at_117=r117, SG117_to_refSG117_A=d117,
                     plddt_116=round(100 * mres[mi[col116]]["CA"].get_bfactor(), 1) if col116 in mi else None, plddt_117=round(100 * mres[mi[col117]]["CA"].get_bfactor(), 1) if col117 in mi else None))
t = pd.DataFrame(rows); print(t.to_string(index=False)); t.to_csv("step11b_multi_models.csv", index=False)
c = t.groupby("subgenus").agg(models=("accession", "count"), median_pLDDT=("mean_pLDDT", "median"), median_SG116_dist=("SG116_to_refSG117_A", "median"), min_SG116=("SG116_to_refSG117_A", "min"), max_SG116=("SG116_to_refSG117_A", "max"), median_SG117_dist=("SG117_to_refSG117_A", "median"), min_SG117=("SG117_to_refSG117_A", "min"), max_SG117=("SG117_to_refSG117_A", "max")).round(2)
print(c.to_string()); c.to_csv("step11b_consistency.csv")
print("Read: SG distance below about 2 A to the SARS-CoV-2 Cys117 sulfur means the model puts a Cys sulfur in the same place. Low pLDDT (below 70) at these residues means do not interpret.")
