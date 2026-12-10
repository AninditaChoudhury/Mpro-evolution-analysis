# Step 7c: deeper MSA from the public ColabFold MMseqs2 API, then weighted PSSM vs the Mpro DMS.
# Run: py step7c_deep_msa_colabfold.py   (needs internet; pip install requests numpy pandas scipy)
# Inputs: step1_per_variant.csv from program 02 (mpro_wt.txt is made automatically), step1_per_variant.csv (cols pos,aa,dms,wt)
# Outputs: msa/uniref.a3m, step7c_scores.csv, printed Spearman
# Check: number of sequences after filtering; Spearman vs published site-independent 0.577.
import requests, time, tarfile, io, os, numpy as np, pandas as pd
from scipy.stats import spearmanr
import os, requests
if not os.path.exists("mpro_wt.txt"):      # SARS-CoV-2 Mpro (nsp5, 306 aa) from UniProt P0DTD1, chain "3C-like proteinase nsp5"
    _j = requests.get("https://rest.uniprot.org/uniprotkb/P0DTD1.json", timeout=60).json()
    _f = [x for x in _j["features"] if x["type"] == "Chain" and "3C-like" in x.get("description", "")][0]["location"]
    open("mpro_wt.txt", "w").write(_j["sequence"]["value"][_f["start"]["value"] - 1:_f["end"]["value"]]); print("wrote mpro_wt.txt")
q=open("mpro_wt.txt").read().strip(); os.makedirs("msa",exist_ok=True)
if not os.path.exists("msa/uniref.a3m"):
    r=requests.post("https://api.colabfold.com/ticket/msa",data={"q":">mpro\n"+q+"\n","mode":"env"},timeout=60); tid=r.json()["id"]
    while True:
        s=requests.get(f"https://api.colabfold.com/ticket/{tid}",timeout=60).json()["status"]; print(s)
        if s=="COMPLETE": break
        if s=="ERROR": raise SystemExit("server error")
        time.sleep(10)
    d=requests.get(f"https://api.colabfold.com/result/download/{tid}",timeout=120)
    tarfile.open(fileobj=io.BytesIO(d.content)).extractall("msa")
AA="ACDEFGHIKLMNPQRSTVWY"; seqs=[]; cur=None
for line in open("msa/uniref.a3m"):
    line=line.rstrip()
    if line.startswith(">"):
        cur=[]; seqs.append(cur)
    elif line.startswith("#"): continue
    else: cur.append(line)
seqs=["".join(c) for c in seqs]
seqs=["".join(ch for ch in s if not ch.islower()) for s in seqs]
seqs=[s for s in seqs if len(s)==len(q)]
M=np.array([[AA.find(c) for c in s] for s in seqs])   # -1 = gap/other
cov=(M>=0).mean(1); M=M[cov>=0.5]; print("sequences with >=50% coverage:",len(M))
ident=np.array([((M[i]==M)&(M>=0)).sum(1)/ (M[i]>=0).sum() for i in range(len(M))])
w=1.0/(ident>=0.8).sum(1); print("effective sequences (80% id):",round(w.sum(),1))
L=len(q); P=np.zeros((L,20))
for a in range(20): P[:,a]=((M==a)*w[:,None]).sum(0)
P = P + 0.05 * w.sum() / 20          # pseudocount: 5% of the effective sequence number, spread over the 20 amino acids
P=P/P.sum(1,keepdims=True)
v=pd.read_csv("step1_per_variant.csv")
v["pssm"]=[np.log(P[p-1,AA.find(a)]/P[p-1,AA.find(q[p-1])]) for p,a in zip(v.pos,v.aa)]
print("Published ProteinGym values for this assay (R1AB_SARS2_Flynn_2022): site-independent 0.577, EVmutation 0.561, EVE ensemble 0.605, GEMME 0.558, PoET 0.667. Your program 16 PSSM on the 1,352-sequence alignment was about 0.50.")
print("Spearman PSSM(deep MSA) vs DMS:",round(spearmanr(v.pssm,v.dms)[0],3),"n=",len(v))
v.to_csv("step7c_scores.csv",index=False)
