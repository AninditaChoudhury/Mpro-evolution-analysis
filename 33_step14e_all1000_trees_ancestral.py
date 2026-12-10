# Step 14e: ancestral state of residue 117 on ALL 1,000 ultrafast-bootstrap trees (r4_wbt.ufboot), not only 78.
# For each bootstrap tree: IQ-TREE 2.4.0 with that tree FIXED (-te), the same alignment and model as your run (LG+G4), outgroup root, --ancestral.
# Then: is "Gamma+Delta" and "Alpha+Gamma+Delta" a clade in that tree, and the state / posterior at residue 117 at the MRCA of Gamma+Delta, Alpha+Gamma+Delta and all coronaviruses.
# Needs (same folder): aln.fasta and r4_wbt.ufboot, both written by program 47 (47 copies step6_rooted.fasta to aln.fasta and
#   runs IQ-TREE with -B 1000 -wbt to write r4_wbt.ufboot, from the step 6 files of program 12) ; iqtree2.exe (give its path) ; pip install biopython pandas
# Command (Windows path example):  py -3.12 33_step14e_all1000_trees_ancestral.py aln.fasta r4_wbt.ufboot .\iqtree2.exe
# Safe test first (3 trees):  set NTREES=3  (MobaXterm/bash: NTREES=3 py -3.12 ...). Workers: default 4 parallel IQ-TREE runs (set WORKERS=2 if the PC feels slow).
# Resumable: results are appended to step14e_per_tree.csv; if you stop it (Ctrl+C), run the same command again and it continues from the trees not yet done.
# Output: step14e_per_tree.csv (one row per tree) and a summary table printed at the end (also step14e_summary.txt). Keep step14e_per_tree.csv, step14e_summary.txt and the printed summary as the record of the run.
# Time: the program prints seconds per tree, so the total time is visible after the first few trees.
import sys, os, re, subprocess, shutil, time, tempfile, concurrent.futures as cf
import pandas as pd
from Bio import AlignIO, Phylo
from io import StringIO
aln_file, ufb, IQ = sys.argv[1], sys.argv[2], (sys.argv[3] if len(sys.argv) > 3 else "iqtree2")
NT = int(os.environ.get("NTREES", "100000")); W = int(os.environ.get("WORKERS", "4")); OUT = "step14e_per_tree.csv"
aln = AlignIO.read(aln_file, "fasta"); seq = {r.id: str(r.seq).upper() for r in aln}
ref = [n for n in seq if "P0DTD1" in n][0]; refcols = [i for i, c in enumerate(seq[ref]) if c != "-"]; site = refcols[116] + 1
og = [n for n in seq if n.startswith("OUT_")]; ogn = ",".join(og); assert len(og) == 4, og
print("alignment: %d sequences, %d columns; residue 117 of SARS-CoV-2 = alignment column %d; outgroups: %d" % (len(seq), aln.get_alignment_length(), site, len(og)))
trees = [l.strip() for l in open(ufb) if l.strip()][:NT]; print("trees:", len(trees))
done = set(pd.read_csv(OUT).tree) if os.path.exists(OUT) else set()
aln_abs = os.path.abspath(aln_file); iq_abs = os.path.abspath(IQ) if os.path.exists(IQ) else IQ
def tipstate(n): return seq[n][refcols[116]]
def run(i):
    d = tempfile.mkdtemp(prefix="t14e_")
    try:
        open(os.path.join(d, "t.nwk"), "w").write(trees[i] + "\n")
        subprocess.run([iq_abs, "-s", aln_abs, "-m", "LG+G4", "-te", "t.nwk", "--ancestral", "-o", ogn, "-T", "1", "-quiet", "--prefix", "r"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        tr = Phylo.read(os.path.join(d, "r.treefile"), "newick")
        st = pd.read_csv(os.path.join(d, "r.state"), sep=r"\s+", comment="#"); st = st[st.Site == site].set_index("Node"); pc = [c for c in st.columns if c.startswith("p_")]
        G = {}
        for t in tr.get_terminals():
            m = re.search(r"(Alpha|Beta|Gamma|Delta)", t.name)
            if m: G.setdefault(m.group(1), []).append(t)
        row = dict(tree=i + 1)
        def node(label, tips):
            c = tr.common_ancestor(tips); clade = c.count_terminals() == len(tips)
            nm = c.name.split("/")[0] if (c.name and not c.is_terminal()) else None
            if nm in st.index:
                r = st.loc[nm]; p = {k[2:]: float(r[k]) for k in pc}; best = max(p, key=p.get); row.update({label + "_state": best, label + "_post": round(p[best], 3), label + "_Cys": round(p.get("C", 0.0), 3)})
            else: row.update({label + "_state": "?", label + "_post": 0, label + "_Cys": 0})
            row[label + "_isclade"] = clade; row[label + "_ntips"] = c.count_terminals()
        gd = G.get("Gamma", []) + G.get("Delta", []); node("GD", gd); node("AGD", G.get("Alpha", []) + gd)
        node("ALLCoV", [t for t in tr.get_terminals() if not t.name.startswith("OUT_")])
        return row
    finally: shutil.rmtree(d, ignore_errors=True)
todo = [i for i in range(len(trees)) if (i + 1) not in done]; t0 = time.time(); n = 0
with cf.ThreadPoolExecutor(W) as ex:
    futs = {ex.submit(run, i): i for i in todo}
    for f in cf.as_completed(futs):
        r = f.result(); pd.DataFrame([r]).to_csv(OUT, mode="a", header=not os.path.exists(OUT), index=False); n += 1
        if n % 10 == 0 or n == len(todo): print("%d of %d new trees done, %.0f s elapsed (%.1f s per tree)" % (n, len(todo), time.time() - t0, (time.time() - t0) / n), flush=True)
d = pd.read_csv(OUT).drop_duplicates("tree").sort_values("tree"); N = len(d); lines = ["Trees analysed: %d" % N]
for lab, nm in [("GD", "Gamma+Delta"), ("AGD", "Alpha+Gamma+Delta")]:
    lines.append("%s is a clade in %d of %d trees" % (nm, int(d[lab + "_isclade"].sum()), N))
    s = d[d[lab + "_isclade"]]
    if len(s): lines.append("   in those trees, MRCA state at residue 117: " + ", ".join("%s %d" % (k, v) for k, v in s[lab + "_state"].value_counts().items()) + "; posterior of the top state: median %.2f, minimum %.2f; mean P(Cys) %.2f" % (s[lab + "_post"].median(), s[lab + "_post"].min(), s[lab + "_Cys"].mean()))
lines.append("All coronaviruses MRCA (always defined): state counts " + ", ".join("%s %d" % (k, v) for k, v in d.ALLCoV_state.value_counts().items()) + "; posterior of the top state: median %.2f, minimum %.2f; mean P(Cys) %.2f" % (d.ALLCoV_post.median(), d.ALLCoV_post.min(), d.ALLCoV_Cys.mean()))
txt = "\n".join(lines); print("\n" + txt); open("step14e_summary.txt", "w").write(txt + "\n")
