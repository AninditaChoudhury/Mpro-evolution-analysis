# 47_step6d_tree_robustness.py : tree robustness of the residue-117 ancestral call (Figure 5C). Writes step6d_robustness_summary.csv.
# Needs: IQ-TREE 2.4.0 (iqtree2.exe, from https://github.com/iqtree/iqtree2/releases, Windows build; put iqtree2.exe in this folder, in a subfolder, or on PATH; the script searches for it), Biopython (py.exe -3.12 -m pip install biopython),
#   and in this folder: step6_rooted.fasta and step6_iq.treefile (your step 6 files).
# Run (does everything, in order; steps whose output files exist are skipped, so you can stop and rerun):
#   py.exe -3.12 47_step6d_tree_robustness.py all 78
# Runs: 4 maximum-likelihood searches (LG+G4 with UFBoot 1000 + SH-aLRT; LG+I+G4; WAG+G4; LG+G4 fast), 1000 UFBoot trees written, 4 constrained fast searches,
#   AU test (10,000 resamples), ancestral states at residue 117 re-inferred on every tree and on the first 78 bootstrap trees.
# Time: about 45 to 60 minutes on one CPU core (IQ-TREE runs about 35 min, bootstrap-tree annotation about 8 min). Single-core on purpose (-T 1).
# Outputs: step6d_robustness_summary.csv (read by program 44), au10k.iqtree (AU test table), many r*/k_*/a_* IQ-TREE files.
# Check (last printed lines): "bootstrap trees (n=78) ... 78/78 present; wins: {'C': 78}" for all coronaviruses, "71/78 present; wins: {'C': 71}" for Alpha+Gamma+Delta, "78/78 present; wins: {'A': 78}" for Gamma+Delta.
# Small differences in bootstrap counts (a tree or two) are possible on another machine; the conclusion should not change.
import glob,os,subprocess,re,json,sys,collections,csv,shutil
from Bio import Phylo
COL=122  # 0-based column of residue 117 -> 1-based site 123
def groups(tree):
    G={}
    for n in [x.name for x in tree.get_terminals()]:
        g="OUT" if n.startswith("OUT_") else n.split("_")[-1].replace("coronavirus","")
        G.setdefault(g,set()).add(n)
    return G
def load(f):
    return Phylo.read(f,"newick")
def clade_node(t,S):
    m=t.common_ancestor(list(S))
    return m if set(x.name for x in m.get_terminals())==set(S) else None
def state(statefile,node,site=COL+1):
    for l in open(statefile):
        if l.startswith("#") or l.startswith("Node\t"): continue
        p=l.rstrip("\n").split("\t")
        if (p[0]==node or p[0].split("/")[0]==node) and int(p[1])==site: return p
    return None
def label(n):
    nm=n.name or ""
    p=nm.split("/")
    return p[0], (p[1] if len(p)>1 else None), (p[2] if len(p)>2 else None)
def keynodes(t):
    G=groups(t); ing=G["Alpha"]|G["Beta"]|G["Gamma"]|G["Delta"]
    return {"ALL":clade_node(t,ing),"AGD":clade_node(t,G["Alpha"]|G["Gamma"]|G["Delta"]),"GD":clade_node(t,G["Gamma"]|G["Delta"]),"ALPHA":clade_node(t,G["Alpha"]),"DELTA":clade_node(t,G["Delta"])}
HDR="A R N D C Q E G H I L K M F P S T W Y V".split()
OG="OUT_Tobaniviridae_P0C6F3,OUT_Tobaniviridae_Q008X5,OUT_Tobaniviridae_P0C6V8,OUT_Mesoniviridae_F8RL29"
def splits(t):
    allt=frozenset(x.name for x in t.get_terminals()); S=set()
    for c in t.get_nonterminals():
        s=frozenset(x.name for x in c.get_terminals())
        if 1<len(s)<len(allt)-1:
            S.add(min(s,allt-s,key=lambda z:sorted(z)))
    return S
def rf(a,b): return len(splits(a)^splits(b))
def anc(treefile,model,prefix):
    subprocess.run([IQ,"-s","aln.fasta","-m",model,"-te",treefile,"--ancestral","-o",OG,"-T","1","--prefix",prefix,"-quiet","-redo"],check=True,stdout=subprocess.DEVNULL)
    t=load(prefix+".treefile"); out={}
    ll=float(re.search(r"Log-likelihood of the tree: (\S+)",open(prefix+".iqtree").read()).group(1))
    for k,n in keynodes(t).items():
        if n is None: out[k]=None; continue
        s=state(prefix+".state",label(n)[0]); pr=max(map(float,s[3:]))
        pC=float(s[3+HDR.index("C")]); pA=float(s[3+HDR.index("A")])
        out[k]=(s[2],round(pr,3),round(pC,3),round(pA,3))
    return ll,out

def make_constraints():
    t=load("her.treefile"); G=groups(t)
    A,B,Ga,D,O=[sorted(G[k]) for k in ("Alpha","Beta","Gamma","Delta","OUT")]
    for name,S,rest in [("c1_BGD",B+Ga+D,A+O),("c2_AB",A+B,Ga+D+O),("c3_AG",A+Ga,B+D+O),("c4_BD",B+D,A+Ga+O)]:
        open(name+".tree","w").write("(("+",".join(S)+"),"+",".join(rest)+");\n")

OG="OUT_Tobaniviridae_P0C6F3,OUT_Tobaniviridae_Q008X5,OUT_Tobaniviridae_P0C6V8,OUT_Mesoniviridae_F8RL29"
def find_iqtree():
    for n in ("iqtree2.exe","iqtree2","iqtree.exe","iqtree"):
        p=shutil.which(n)
        if p: return p
    here=os.path.dirname(os.path.abspath(__file__)); roots=[here,os.getcwd()]
    for r in roots:
        for pat in ("iqtree2.exe","iqtree2","iqtree*/**/iqtree2.exe","iqtree*/**/iqtree2","**/iqtree2.exe","**/bin/iqtree2"):
            for p in glob.glob(os.path.join(r,pat),recursive=True):
                if os.path.isfile(p) and not p.endswith(".txt"): return os.path.abspath(p)
    sys.exit("IQ-TREE not found: put iqtree2.exe in this folder or give its folder on PATH")
IQ=find_iqtree(); print("using IQ-TREE:",IQ)
def step(out,args):
    if os.path.exists(out): print("skip (exists):",out); return
    print("running:",args,flush=True)
    subprocess.run([IQ,"-s","aln.fasta","-o",OG,"-T","1","-quiet"]+args,check=True)
def run_all():
    for f in ("step6_rooted.fasta","step6_iq.treefile"):
        if not os.path.exists(f): sys.exit("missing input file: "+f)
    shutil.copy("step6_rooted.fasta","aln.fasta"); shutil.copy("step6_iq.treefile","her.treefile"); make_constraints()
    assert os.path.exists("aln.fasta") and os.path.exists("her.treefile") and os.path.exists("c1_BGD.tree")
    step("r2_ufb.treefile",["-m","LG+G4","-B","1000","-alrt","1000","--ancestral","--prefix","r2_ufb","-seed","31"])
    step("r3_LG_I_G4.iqtree",["-m","LG+I+G4","--prefix","r3_LG_I_G4","-seed","41"])
    step("r3_WAG_G4.iqtree",["-m","WAG+G4","--prefix","r3_WAG_G4","-seed","41"])
    step("r5_fast.iqtree",["-m","LG+G4","-fast","--prefix","r5_fast","-seed","71"])
    for c in ("c1_BGD","c2_AB","c3_AG","c4_BD"): step("k_%s.iqtree"%c,["-m","LG+G4","-fast","-g",c+".tree","--prefix","k_"+c,"-seed","51"])
    step("r4_wbt.ufboot",["-m","LG+G4","-B","1000","-wbt","--prefix","r4_wbt","-seed","61"])
    with open("au_trees.nwk","w") as o:
        for f in ["her.treefile","r2_ufb.treefile","r5_fast.treefile"]+["k_%s.treefile"%c for c in ("c1_BGD","c2_AB","c3_AG","c4_BD")]: o.write(open(f).read().strip()+"\n")
    step("au10k.iqtree",["-m","LG+G4","-te","her.treefile","-z","au_trees.nwk","-zb","10000","-au","--prefix","au10k","-seed","5"])
if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="all": run_all(); sys.argv=[sys.argv[0]]+sys.argv[2:]
    N=int(sys.argv[1]) if len(sys.argv)>1 else 100
    ref=load("her.treefile"); rows=[]
    ll,o=anc("her.treefile","LG+G4","a_ref"); rows.append(("supplied tree LG+G4",ll,0,o))
    for f in sorted(glob.glob("r3_*.treefile")+glob.glob("r2_ufb.treefile")+glob.glob("r5_fast.treefile")+glob.glob("k_*.treefile")):
        p=f[:-9]; mod=re.search(r"Model of substitution: (\S+)",open(p+".iqtree").read()).group(1)
        ll2,o=anc(f,mod,"a_"+p); rows.append((p+" "+mod,ll2,rf(ref,load(f)),o))
    bs=[]
    for l in [l for l in open("r4_wbt.ufboot") if l.strip()][:N]:
        open("t.nwk","w").write(l); bs.append(anc("t.nwk","LG+G4","bt")[1])
    out=[]
    for r in rows: out.append([r[0],round(r[1],2),r[2]]+[x for k in ("ALL","AGD","GD") for x in (r[3][k] or ("absent","","",""))])
    for k_ in ("ALL","AGD","GD"): pass
    row=["bootstrap trees (n=%d)"%len(bs),"",""]
    for k in ("ALL","AGD","GD"):
        ok=[b[k] for b in bs if b[k]]; c=collections.Counter(s[0] for s in ok)
        row+=["%d/%d present; wins: %s"%(len(ok),len(bs),dict(c)),"","%.3f"%(sum(s[2] for s in ok)/max(1,len(ok))),"%.3f"%(sum(s[3] for s in ok)/max(1,len(ok)))]
    out.append(row)
    with open("step6d_robustness_summary.csv","w",newline="") as fh:
        w=csv.writer(fh); w.writerow(["tree","logL","RF_vs_supplied"]+[k+"_"+c for k in ("ALL","AGD","GD") for c in ("state","maxprob","pCys","pAla")])
        w.writerows(out)
    print(open("step6d_robustness_summary.csv").read())
