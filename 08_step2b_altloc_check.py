# Step 2b: re-measure Cys117-Cys145 SG-SG distance taking alternate conformations (altlocs) into account.
# Reason: step 2 used one altloc per atom; e.g. 8DDL has two Cys117 SG positions (occ 0.48/0.52), one of them 2.06 A from Cys145 SG (disulfide).
# Needs: pip install gemmi pandas numpy ; run AFTER step2 (uses its pdb_cache folder and step2 csv)
# Usage: py step2b_altloc_check.py
# Note: residues 117 and 145 are taken from the step 2 table (which found them by sequence alignment),
# so entries that number their residues differently are measured too (8UDF numbers them 423 and 451,
# 9VUW 116 and 144). Chain names are shortened the same way step 2 does, so the two tables join on chain.
import os, glob, itertools, numpy as np, pandas as pd, gemmi, time, sys
t0 = time.time(); rows = []
prev = pd.read_csv("step2_pdb_wide_cys.csv")
cands = sorted(prev.pdb.unique())
# author residue numbers of the alignment-mapped 117 and 145, per (entry, chain), from step 2
num = {}
for _r in prev.itertuples():
    try: num[(_r.pdb, _r.chain)] = (int(_r.resnum117), int(_r.resnum145))
    except (TypeError, ValueError): pass
for pid in cands:
    fn = glob.glob(f"pdb_cache/{pid}.*")[0]
    try: st = gemmi.read_structure(fn)
    except Exception: continue
    st.shorten_chain_names()
    for ch in st[0]:
        res = {r.seqid.num: r for r in ch if r.het_flag != "H" or r.name in ("CSO", "CSD", "CSX", "OCS")}
        n117, n145 = num.get((pid, ch.name), (117, 145))
        if n117 not in res or n145 not in res: continue
        def sgs(r): return [(a.altloc, a.occ, np.array(a.pos.tolist())) for a in r if a.name == "SG"]
        a, b = sgs(res[n117]), sgs(res[n145])
        if not a or not b: continue
        ds = [(float(np.linalg.norm(p - q)), oa, oq, la, lb) for (la, oa, p) in a for (lb, ob, q) in b for oq in [ob]]
        dmin = min(ds)
        rows.append(dict(pdb=pid, chain=ch.name, n_alt117=len(a), n_alt145=len(b), d_min=dmin[0], occ117_at_min=dmin[1], occ145_at_min=dmin[2],
                         d_all=";".join(f"{d[0]:.2f}" for d in ds)))
df = pd.DataFrame(rows); df.to_csv("step2b_altloc_check.csv", index=False)
print("chains", len(df), "with any altloc at Cys117/145:", int(((df.n_alt117 > 1) | (df.n_alt145 > 1)).sum()), round(time.time() - t0), "s")
print(df[df.d_min < 8].sort_values("d_min").to_string())
print("chains with d_min < 2.5 (disulfide in at least one conformer):", int((df.d_min < 2.5).sum()), "entries:", df[df.d_min < 2.5].pdb.nunique())
