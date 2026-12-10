# Step 12a: fetch nucleotide sequences of nsp5 (3CLpro) for the cluster representatives.
# Run: py step12a_fetch_nsp5_cds.py ALIGNMENT.clustal GENUS.csv
#      (needs internet; pip install requests biopython pandas; files: taxid_subgenus.csv from program 06 and step1b_clusters.csv from program 04 must be in the folder)
# Selects up to 30 sequences per subgenus (subgenera with >= 8 sequences), distinct protein sequences spread over the 95%-identity clusters, so that the selection test is done WITHIN subgenus.
# Route: UniProt accession -> UniProt EMBL cross-references (genome accession) -> ENA FASTA
#        -> find nsp5 by translating the 3 forward frames and matching the protein.
# Outputs: step12_nsp5_cds.fasta (one CDS per accession), step12_fetch_log.csv
# Resumable: if interrupted, run the same command again; finished accessions are skipped.
# Check: number of "ok" rows in the log; each CDS should be about 900-930 nt.
import sys, requests, time, csv, os
from Bio.Seq import Seq
from Bio import Align
import pandas as pd
names=[]; rows={}
for l in open(sys.argv[1]):
    if l.startswith("CLUSTAL") or not l.strip() or l.startswith(" "): continue
    p=l.split()
    if len(p)>=2 and "|" in p[0]:
        if p[0] not in rows: rows[p[0]]=""; names.append(p[0])
        rows[p[0]]+=p[1]
prot={}
for n in names:
    acc=n.split("|")[1]; prot[acc]=rows[n][:314].replace("-","")
g=pd.read_csv(sys.argv[2]); t=pd.read_csv("taxid_subgenus.csv"); cl=pd.read_csv("step1b_clusters.csv")
m=g.merge(t[["Taxonomy_ID","subgenus"]],on="Taxonomy_ID",how="left").merge(cl[["acc","cluster95"]],left_on="UniProt_ID",right_on="acc")
m=m[m.UniProt_ID.isin(prot)]
sel=[]
for sg,d in m.groupby("subgenus"):
    if len(d)<8: continue
    d=d.assign(pr=d.UniProt_ID.map(prot)).drop_duplicates("pr").sort_values("cluster95")   # distinct protein sequences only, ordered by cluster, then spread evenly
    idx=[int(i*len(d)/min(30,len(d))) for i in range(min(30,len(d)))]
    sel+= [(a,sg) for a in d.iloc[idx].UniProt_ID]
meta=dict(sel); prot={a:prot[a] for a in meta}
pd.DataFrame(sel,columns=["acc","subgenus"]).to_csv("step12_selected.csv",index=False); print("selected",len(sel))
done_acc=set(l.split(",")[0] for l in open("step12_fetch_log.csv")) if os.path.exists("step12_fetch_log.csv") else set()
out=open("step12_nsp5_cds.fasta","a"); lf=open("step12_fetch_log.csv","a",newline=""); log=csv.writer(lf)
if not done_acc: log.writerow(["acc","status","genome","start_nt","mismatches"])
al=Align.PairwiseAligner(); al.mode="local"; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-4; al.extend_gap_score=-1
def get(u):
    for i in range(3):
        try:
            r=requests.get(u,timeout=60)
            if r.status_code==200: return r
        except Exception: pass
        time.sleep(2)
def locate(g,p):
    best=None
    for f in range(3):
        t=str(Seq(g[f:len(g)-((len(g)-f)%3)]).translate()); i=t.find(p[:8])
        while i!=-1:
            win=t[i:i+len(p)+20]; a=al.align(p,win)[0]
            q,tg=a.aligned; end=tg[-1][1]
            matches=sum(x==y for (s1,e1),(s2,e2) in zip(q,tg) for x,y in zip(p[s1:e1],win[s2:e2]))
            mm=len(p)-matches
            if best is None or mm<best[0]: best=(mm,f+3*i,end)
            i=t.find(p[:8],i+1)
        if best and best[0]<=0.05*len(p): break
    return best
for acc,p in prot.items():
    if acc in done_acc: continue
    out.flush(); lf.flush()
    r=get(f"https://rest.uniprot.org/uniprotkb/{acc}.json")
    if not r: log.writerow([acc,"uniprot_fail","","",""]); continue
    refs=[x["id"] for x in r.json().get("uniProtKBCrossReferences",[]) if x["database"]=="EMBL"]
    ok=False
    for g in refs[:3]:
        rr=get(f"https://www.ebi.ac.uk/ena/browser/api/fasta/{g}")
        if not rr: continue
        gen="".join(rr.text.split("\n")[1:]).upper(); b=locate(gen,p)
        if b and b[0]<=0.05*len(p):
            s=b[1]; out.write(f">{acc}\n{gen[s:s+3*b[2]]}\n"); log.writerow([acc,"ok",g,s,b[0]]); ok=True; break
        time.sleep(0.3)
    if not ok: log.writerow([acc,"no_cds_found",",".join(refs[:3]),"",""])
    time.sleep(0.3)
