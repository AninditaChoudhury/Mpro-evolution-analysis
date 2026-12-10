# Step 12b: codon alignment and per-site selection test WITHIN each subgenus (SLAC-like counting test, written here; HyPhy is not used).
# Run: py step12b_selection_within_subgenus.py        (needs step12_nsp5_cds.fasta, step12_selected.csv from program 23, and mpro_wt.txt)
# pip install biopython pandas scipy numpy
# Outputs: step12_codon_columns_<subgenus>.csv (alignment codon number -> Mpro residue number), step12_sites_of_interest.csv, step12_per_site_all.csv, step12_subgenus_summary.csv, codon alignments step12_codon_aln_<subgenus>.fasta
# Method: every CDS is translated and aligned to SARS-CoV-2 Mpro (mpro_wt.txt) so that columns carry SARS-CoV-2 numbering (insertions dropped);
#   codons are placed back under their amino acids; a neighbour-joining tree is built from nucleotide p-distances;
#   ancestral codons come from Fitch parsimony; each branch change is counted as synonymous (S) or non-synonymous (N)
#   (shortest-path, Nei-Gojobori style); expected N share per site uses the number of N and S sites of that codon and the subgenus-wide dN/dS;
#   a one-sided binomial test gives p(purifying) and p(positive). Low power: with few changes a site can be neither.
import itertools, collections, numpy as np, pandas as pd
from Bio import SeqIO, Align
from Bio.Seq import Seq
from Bio.Align import substitution_matrices
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
from scipy.stats import binom
import os, requests
if not os.path.exists("mpro_wt.txt"):      # SARS-CoV-2 Mpro (nsp5, 306 aa) from UniProt P0DTD1, chain "3C-like proteinase nsp5"
    _j = requests.get("https://rest.uniprot.org/uniprotkb/P0DTD1.json", timeout=60).json()
    _f = [x for x in _j["features"] if x["type"] == "Chain" and "3C-like" in x.get("description", "")][0]["location"]
    open("mpro_wt.txt", "w").write(_j["sequence"]["value"][_f["start"]["value"] - 1:_f["end"]["value"]]); print("wrote mpro_wt.txt")
wt=open("mpro_wt.txt").read().strip()
cds={r.id:str(r.seq).upper() for r in SeqIO.parse("step12_nsp5_cds.fasta","fasta")}
sel=pd.read_csv("step12_selected.csv"); sel=sel[sel.acc.isin(cds)]
al=Align.PairwiseAligner(); al.substitution_matrix=substitution_matrices.load("BLOSUM62"); al.open_gap_score=-10; al.extend_gap_score=-1; al.mode="global"
from Bio.Data import CodonTable
T=CodonTable.unambiguous_dna_by_id[1].forward_table
codons=[a+b+c for a in "ACGT" for b in "ACGT" for c in "ACGT" if a+b+c in T]
def aa(c): return T[c]
def nsites(c):                       # expected synonymous sites of a codon
    s=0.0
    for i in range(3):
        syn=0;tot=0
        for n in "ACGT":
            if n==c[i]: continue
            d=c[:i]+n+c[i+1:]
            if d in T: tot+=1; syn+= (T[d]==T[c])
        s+= syn/3 if tot else 0
    return s
def path_counts(c1,c2):              # (S,N) averaged over shortest mutational paths
    pos=[i for i in range(3) if c1[i]!=c2[i]]
    if not pos: return 0,0
    S=N=0;k=0
    for order in itertools.permutations(pos):
        cur=c1; s=n=0; ok=True
        for i in order:
            nxt=cur[:i]+c2[i]+cur[i+1:]
            if nxt not in T: ok=False;break
            if T[nxt]==T[cur]: s+=1
            else: n+=1
            cur=nxt
        if ok: S+=s;N+=n;k+=1
    return (S/k,N/k) if k else (0,len(pos))
rows=[];summ=[];POI={41:"His41",116:"116",117:"Cys117",145:"Cys145"}
for sg,d in sel.groupby("subgenus"):
    ids=list(d.acc); 
    if len(ids)<8: continue
    col={}                            # id -> list of codon per wt position (None where missing)
    for i in ids:
        s=cds[i]; s=s[:len(s)//3*3]; p=str(Seq(s).translate()).split("*")[0]
        a=al.align(wt,p)[0]; q,t=a.aligned; cl=[None]*len(wt)
        for (s1,e1),(s2,e2) in zip(q,t):
            for k in range(e1-s1):
                c=s[3*(s2+k):3*(s2+k)+3]
                if c in T: cl[s1+k]=c          # ambiguous or stop codons are treated as missing
        col[i]=cl
    cv={i:sum(c is not None for c in col[i]) for i in ids}; med=np.median(list(cv.values()))
    ids=[i for i in ids if cv[i]>=med-9]       # drop sequences with more than 9 extra gaps versus the subgenus median (partial/odd sequences)
    if len(ids)<8: continue
    L=len(wt); cod={p:[col[i][p] for i in ids] for p in range(L)}
    keep=[p for p in range(L) if all(c is not None for c in cod[p])]
    print(sg,len(ids),"columns shared by all:",len(keep))
    if len(keep)<200: continue
    nt={i:"".join(col[i][p] for p in keep) for i in ids}
    pd.DataFrame({"codon_in_alignment_file":range(1,len(keep)+1),"SARS2_Mpro_position":[k+1 for k in keep]}).to_csv(f"step12_codon_columns_{sg}.csv",index=False)   # lets you translate Datamonkey/HyPhy site numbers into Mpro residue numbers
    with open(f"step12_codon_aln_{sg}.fasta","w") as f:
        for i in ids: f.write(f">{i}\n{nt[i]}\n")
    n=len(ids); dm=[[0]*(j+1) for j in range(n)]
    for a_ in range(n):
        for b_ in range(a_):
            x,y=nt[ids[a_]],nt[ids[b_]]; dm[a_][b_]=sum(u!=v for u,v in zip(x,y))/len(x)
    tree=DistanceTreeConstructor().nj(DistanceMatrix(ids,dm)); tree.root_at_midpoint()
    # Fitch on codons
    SC={p:0.0 for p in keep}; NC={p:0.0 for p in keep}
    for ci,p in enumerate(keep):
        state={}
        def up(cl):
            if cl.is_terminal(): state[cl]={cod[p][ids.index(cl.name)]}; return state[cl]
            ch=[up(c) for c in cl.clades]; inter=set.intersection(*ch)
            state[cl]=inter if inter else set.union(*ch); return state[cl]
        up(tree.root)
        def down(cl,parent):
            if parent is None: anc=sorted(state[cl])[0]
            else: anc= parent if parent in state[cl] else sorted(state[cl])[0]
            for c in cl.clades:
                ch=anc if anc in state[c] else sorted(state[c])[0]
                if ch!=anc:
                    s,nn=path_counts(anc,ch); SC[p]+=s; NC[p]+=nn
                down(c,anc)
        down(tree.root,None)
    # sites
    Ss={p:np.mean([nsites(c) for c in set(cod[p])]) for p in keep}; Ns={p:3-Ss[p] for p in keep}
    totS=sum(SC.values()); totN=sum(NC.values()); expS=sum(Ss.values()); expN=sum(Ns.values())
    omega=(totN/expN)/(totS/expS) if totS>0 and totN>0 else float("nan")
    summ.append(dict(subgenus=sg,sequences=n,codons=len(keep),S_changes=round(totS,1),N_changes=round(totN,1),dN_dS_global=round(omega,3)))
    for p in keep:
        k=SC[p]+NC[p]; 
        if k==0 or np.isnan(omega): pl=pp=np.nan
        else:
            pr=Ns[p]*omega/(Ns[p]*omega+Ss[p]); kk=int(round(NC[p])); m=int(round(k))
            pl=binom.cdf(kk,m,pr); pp=binom.sf(kk-1,m,pr)
        rows.append(dict(subgenus=sg,pos=p+1,wt=wt[p],S=round(SC[p],2),N=round(NC[p],2),p_purifying=pl,p_positive=pp))
res=pd.DataFrame(rows); res.to_csv("step12_per_site_all.csv",index=False)
pd.DataFrame(summ).to_csv("step12_subgenus_summary.csv",index=False); print(pd.DataFrame(summ).to_string(index=False))
poi=res[res.pos.isin(POI)].copy(); poi["site"]=poi.pos.map(POI); poi.to_csv("step12_sites_of_interest.csv",index=False)
print(poi[["subgenus","site","wt","S","N","p_purifying","p_positive"]].round(3).to_string(index=False))
print("sites with p_purifying<0.05 per subgenus:",res[res.p_purifying<0.05].groupby("subgenus").size().to_dict())
print("sites with p_positive<0.05 per subgenus (expect ~5% by chance, no multiple-test correction):",res[res.p_positive<0.05].groupby("subgenus").size().to_dict())
