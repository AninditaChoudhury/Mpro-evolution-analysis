# Step 6b: re-test the Cys117 gain-versus-loss root question with MORE outgroups and several alternative alignments of the outgroups.
# Run: py step6b_outgroup_alignment_uncertainty.py step3_clean.fasta GENUS.csv IQTREE_EXE
#   example (Windows): py step6b_outgroup_alignment_uncertainty.py step3_clean.fasta Mpro_genus_table.csv C:\iqtree\bin\iqtree2.exe
# Needs: pip install biopython pandas requests ; internet ; taxid_subgenus.csv (from program 06) ; IQ-TREE 2.
# Resumable: finished IQ-TREE runs (prefix step6b_*) are skipped; run the same command again after an interruption.
# What it does:
#  1. Downloads Nidovirales polyproteins OUTSIDE Coronaviridae and Arteriviridae from UniProt (Tobani-, Mesoni-, Medioni-, Euroni-, Roniviridae and relatives), finds the nsp5 (3CLpro) of each by local alignment to the 4 annotated outgroups of step 6,
#     keeps one per 90%-identity group (max 14). Arterivirus nsp4 is NOT used (different protease family, far too distant).
#  2. Aligns every outgroup to three different coronavirus reference sequences (SARS-CoV-2, a Gamma and an Embecovirus representative) and with two gap-penalty settings
#     = 6 alternative alignments. Reports what the outgroups put in the column of residue 116 and 117 under each alignment, and how often the alignments agree.
#  3. Runs IQ-TREE (-fast, LG+G4, outgroup-rooted) on each alignment and prints the ancestral Cys117 state at the key ancestors. If the answer changes with the alignment, the direction (gain or loss) is NOT decided.
# Outputs: step6b_outgroups.fasta, step6b_window_agreement.csv, step6b_ancestral_summary.csv
import sys, re, os, subprocess, requests, pandas as pd, numpy as np
from Bio import AlignIO, Phylo, Align
from Bio.Align import substitution_matrices
aln_file, genus_csv, IQ = sys.argv[1], sys.argv[2], (sys.argv[3] if len(sys.argv) > 3 else "iqtree2")
aln = AlignIO.read(aln_file, "fasta"); seq = {r.id: str(r.seq).upper() for r in aln}; L = len(next(iter(seq.values())))
g = pd.read_csv(genus_csv); tm = dict(zip(g.UniProt_ID, g.Taxonomy_ID)); sg = pd.read_csv("taxid_subgenus.csv"); sm = dict(zip(sg.Taxonomy_ID, sg.subgenus))
def sub_of(n): return sm.get(tm.get(n.split("_")[0]))
refs = {}
for n in seq:
    if n.startswith("P0DTD1") and "SARS2" not in refs: refs["SARS2"] = n
    s = sub_of(n)
    if s == "Igacovirus" and "Gamma" not in refs: refs["Gamma"] = n
    if s == "Embecovirus" and "Embeco" not in refs: refs["Embeco"] = n
print("reference rows:", refs); assert len(refs) == 3
B = substitution_matrices.load("BLOSUM62")
def gal(rs, s, go, ge):                         # global alignment, BLOSUM62, gap open go, extend ge
    A = Align.PairwiseAligner(); A.substitution_matrix = B; A.open_gap_score = go; A.extend_gap_score = ge; A.mode = "global"
    a = A.align(rs, s)[0]; qa, ta = a.aligned; return list(zip(qa, ta))
# ---- 1. outgroups ----
fa = "step6b_outgroups.fasta"
if not os.path.exists(fa):
    base = {}                                    # the 4 annotated outgroups from step 6
    for l in open("step6_outgroups.fasta"):
        if l.startswith(">"): cur = l[1:].strip().split("_")[-1]; base[cur] = ""
        else: base[cur] += l.strip()
    q = '(taxonomy_id:76804) NOT (taxonomy_id:11118) AND (length:[3000 TO 9000]) AND (replicase OR polyprotein OR "ORF1a")'
    url = "https://rest.uniprot.org/uniprotkb/search"; params = dict(query=q, format="tsv", size=200, fields="accession,organism_name,length,lineage,sequence"); rows = []
    while url:
        r = requests.get(url, params=params, timeout=90); params = None
        for l in r.text.strip().split("\n")[1:]:
            p = l.split("\t")
            if "Arteriviridae" in p[3] or "Coronaviridae" in p[3]: continue
            fam = [x.split(" (")[0] for x in p[3].split(", ") if x.endswith("viridae (family)")]
            rows.append((p[0], p[1], fam[-1] if fam else "?", p[4]))
        nxt = re.search(r'<([^>]+)>; rel="next"', r.headers.get("Link", "")); url = nxt.group(1) if nxt and len(rows) < 600 else None
    print("non-corona, non-arterivirus polyproteins:", len(rows))
    from Bio import Align
    LA = Align.PairwiseAligner(); LA.mode = "local"; LA.substitution_matrix = B; LA.open_gap_score = -10; LA.extend_gap_score = -0.5
    cands = []
    for acc, org, fam, s in rows:
        if acc in base: continue                  # already included as an annotated outgroup
        best = None
        for bn, bs in base.items():
            a = LA.align(bs, s)[0]; (qa, ta) = a.aligned
            ident = sum(x == y for (s1, e1), (s2, e2) in zip(qa, ta) for x, y in zip(bs[s1:e1], s[s2:e2])) / len(bs)
            if best is None or a.score > best[0]: best = (a.score, ident, ta[0][0], ta[-1][1], qa[0][0], qa[-1][1], len(bs))
        if best and best[1] >= 0.30:
            _, ident, t0, t1, q0, q1, lb = best; t0 = max(0, t0 - q0); t1 = min(len(s), t1 + (lb - q1))   # extend the aligned span to the full length of the reference outgroup
            cands.append((acc, org, fam, s[t0:t1], ident))
    keep = []
    for acc, org, fam, s, idn in cands:
        if 250 <= len(s) <= 340 and all(sum(x == y for x, y in zip(s, k[3])) / min(len(s), len(k[3])) < 0.9 for k in keep): keep.append((acc, org, fam, s, idn))
    keep = keep[:14]
    with open(fa, "w") as f:
        for b, s in base.items(): f.write(f">OUT_base_{b}\n{s}\n")
        for acc, org, fam, s, idn in keep: f.write(f">OUT_{fam}_{acc}\n{s}\n")
    print("outgroups written:", len(keep) + len(base))
og = {}
for l in open(fa):
    l = l.strip()
    if l.startswith(">"): cur = re.sub(r"[^A-Za-z0-9_.\-]", "_", l[1:]); og[cur] = ""
    else: og[cur] += l
print("number of outgroups:", len(og))
# ---- 2. alternative alignments ----
variants = [(r, gp) for r in refs for gp in [(-10, -0.5), (-6, -1.0)]]
win = []
for rname, (go, ge) in variants:
    rrow = seq[refs[rname]]; rcols = [i for i, c in enumerate(rrow) if c != "-"]; rs = rrow.replace("-", "")
    rooted = dict(seq)
    for n, s in og.items():
        row = ["-"] * L
        for (s1, e1), (s2, e2) in gal(rs, s, go, ge):
            for k in range(e1 - s1): row[rcols[s1 + k]] = s[s2 + k]
        rooted[n] = "".join(row)
    tag = f"{rname}_{abs(go)}_{abs(ge)}".replace(".", "p"); open(f"step6b_{tag}.fasta", "w").write("".join(f">{n}\n{s}\n" for n, s in rooted.items()))
    sref = seq[[n for n in seq if n.startswith("P0DTD1")][0]]; c117 = [i for i, c in enumerate(sref) if c != "-"][116]; c116 = c117 - 1
    for n in og: win.append(dict(variant=tag, outgroup=n, aa116=rooted[n][c116], aa117=rooted[n][c117]))
w = pd.DataFrame(win); w.to_csv("step6b_window_agreement.csv", index=False)
piv = w.pivot(index="outgroup", columns="variant", values="aa117"); piv["n_distinct_aa117"] = piv.nunique(axis=1); print("\nResidue in the Cys117 column for each outgroup under each alignment:\n", piv.to_string())
print("outgroups whose 117 residue is identical in all 6 alignments:", int((piv.n_distinct_aa117 == 1).sum()), "of", len(piv))
# ---- 3. IQ-TREE per alignment ----
out = []; ogn = ",".join(og)
sref = [n for n in seq if n.startswith("P0DTD1")][0]; refcols = [i for i, c in enumerate(seq[sref]) if c != "-"]; site = refcols[116] + 1
for rname, (go, ge) in variants:
    tag = f"{rname}_{abs(go)}_{abs(ge)}".replace(".", "p"); prefix = f"step6b_iq_{tag}"
    if not os.path.exists(prefix + ".state"):
        subprocess.run([IQ, "-s", f"step6b_{tag}.fasta", "-m", "LG+G4", "-fast", "--ancestral", "-o", ogn, "-T", "1", "--prefix", prefix, "-quiet"], check=True)
    tree = Phylo.read(prefix + ".treefile", "newick"); st = pd.read_csv(prefix + ".state", sep=r"\s+", comment="#"); pc = [c for c in st.columns if c.startswith("p_")]
    sub = st[st.Site == site].set_index("Node"); rooted = {r.id: str(r.seq) for r in AlignIO.read(f"step6b_{tag}.fasta", "fasta")}
    def post(cl):
        if cl.is_terminal(): return {rooted[cl.name][refcols[116]]: 1.0}
        nm = cl.name.split("/")[0] if cl.name else None
        if nm in sub.index: r = sub.loc[nm]; d = {c[2:]: float(r[c]) for c in pc}; return dict(sorted(((k, round(v, 2)) for k, v in d.items()), key=lambda kv: -kv[1])[:2])
        return {}
    G = {}
    for t in tree.get_terminals():
        m = re.search(r"(Alpha|Beta|Gamma|Delta)", t.name)
        if m: G.setdefault(m.group(1), []).append(t)
    ing = [t for t in tree.get_terminals() if not t.name.startswith("OUT_")]
    for lab, tips in [("all coronaviruses", ing), ("Alpha+Gamma+Delta", G.get("Alpha", []) + G.get("Gamma", []) + G.get("Delta", [])), ("Gamma+Delta", G.get("Gamma", []) + G.get("Delta", []))]:
        if tips: out.append(dict(alignment=tag, ancestor=lab, posterior=str(post(tree.common_ancestor(tips)))))
o = pd.DataFrame(out); o.to_csv("step6b_ancestral_summary.csv", index=False); print("\nAncestral residue at Cys117 under each alignment (top 2 states with posterior):\n", o.to_string(index=False))
print("READ: if the 'all coronaviruses' state changes between alignments, or any posterior is below 0.7, say 'direction undecided'. Remember outgroup identity to Mpro is only about 20-35%.")
