# Step 2: PDB-wide analysis of Cys117 / Cys145 / His41 geometry in SARS-CoV-2 Mpro (UniProt P0DTD1)
# Needs: pip install biopython numpy pandas requests gemmi
# Usage: py step2_pdb_wide_cys.py [max_entries]   (default: all; use 300 for a quick test)
import sys, os, json, gzip, io, time, concurrent.futures as cf
import numpy as np, pandas as pd, requests
from Bio.PDB import PDBParser, MMCIFParser, ShrakeRupley
MAXN = int(sys.argv[1]) if len(sys.argv) > 1 else 10**9
os.makedirs("pdb_cache", exist_ok=True)
Q = {"query":{"type":"terminal","service":"text","parameters":{"attribute":"rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession","operator":"exact_match","value":"P0DTD1"}},
     "return_type":"entry","request_options":{"paginate":{"start":0,"rows":10000},"results_content_type":["experimental"]}}
ids = [r["identifier"] for r in requests.post("https://search.rcsb.org/rcsbsearch/v2/query", json=Q, timeout=60).json()["result_set"]][:MAXN]
print("entries:", len(ids))
def fetch(i):
    for ext in ("pdb", "cif"):
        if os.path.exists(f"pdb_cache/{i}.{ext}"): return f"pdb_cache/{i}.{ext}"
    for ext in ("pdb", "cif"):
        fn = f"pdb_cache/{i}.{ext}"
        if os.path.exists(fn): return fn
        r = requests.get(f"https://files.rcsb.org/download/{i}.{ext}", timeout=60)
        if r.status_code == 200:
            open(fn, "wb").write(r.content); return fn
    return None
def d(a, b): return float(np.linalg.norm(a.coord - b.coord))
REF = ("SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ")
from Bio.Align import PairwiseAligner
from Bio.PDB.Polypeptide import three_to_index, index_to_one
_al = PairwiseAligner(); _al.mode = "local"; _al.match_score = 2; _al.mismatch_score = -1; _al.open_gap_score = -4; _al.extend_gap_score = -0.5
def one(rn):
    try: return index_to_one(three_to_index(rn))
    except Exception: return "X"
MODCYS = {"CSO", "OCS", "CSD", "CME", "CSS", "SOH", "CSX", "CAS", "CSW", "SCY", "YCM", "SCH"}
def analyse(fn):
    pid = os.path.basename(fn).split(".")[0]
    try:
        if fn.endswith("cif"):          # gemmi reads mmCIF ~20x faster than Biopython
            import gemmi, io
            g = gemmi.read_structure(fn); g.shorten_chain_names(); g.remove_hydrogens()
            s = PDBParser(QUIET=True).get_structure(pid, io.StringIO(g.make_pdb_string()))
            s.header["resolution"] = g.resolution or None
        else:
            s = PDBParser(QUIET=True).get_structure(pid, fn)
    except Exception:
        return [], pid
    m = s[0]
    res = s.header.get("resolution"); res = float(res) if res else np.nan
    info = []
    for ch in m:                       # map reference numbering onto each chain by sequence alignment
        rl = [r for r in ch if r.id[0] == " " or r.get_resname() in MODCYS]
        if len(rl) < 250: continue
        seq = "".join("C" if r.get_resname() in MODCYS else one(r.get_resname()) for r in rl)
        try: aln = _al.align(REF, seq)[0]
        except (IndexError, ValueError): continue
        if aln.score < 400: continue
        mp = {}
        for (r0, r1), (q0, q1) in zip(*aln.aligned):
            for k in range(r1 - r0): mp[r0 + k + 1] = rl[q0 + k]
        if not all(k in mp for k in (41, 117, 145)): continue
        info.append((ch.id, mp))
    if not info: return [], pid
    for ch in m:                       # remove water/ligands for SASA (modified Cys are kept as atoms of their residues)
        for r in list(ch):
            if r.id[0] != " " and r.get_resname() not in MODCYS: ch.detach_child(r.id)
    try: ShrakeRupley().compute(m, level="A")
    except Exception: pass
    rows = []
    for cid, mp in info:
        r41, r117, r145 = mp[41], mp[117], mp[145]
        sg117, sg145, ne2 = (r117["SG"] if "SG" in r117 else None), (r145["SG"] if "SG" in r145 else None), (r41["NE2"] if "NE2" in r41 else None)
        rows.append(dict(pdb=pid, chain=cid, resolution=res, resname41=r41.get_resname(), resname117=r117.get_resname(), resname145=r145.get_resname(),
            resnum117=r117.id[1], resnum145=r145.id[1],
            d_SG117_SG145=d(sg117, sg145) if sg117 is not None and sg145 is not None else np.nan,
            d_SG145_NE2_41=d(sg145, ne2) if sg145 is not None and ne2 is not None else np.nan,
            sasa_SG117=getattr(sg117, "sasa", np.nan) if sg117 is not None else np.nan,
            sasa_SG145=getattr(sg145, "sasa", np.nan) if sg145 is not None else np.nan))
    return rows, pid

rows = []
if __name__ == "__main__":
    t = time.time()
    with cf.ThreadPoolExecutor(8) as ex: files = [f for f in ex.map(fetch, ids) if f]
    print("downloaded", len(files), round(time.time()-t), "s")
    # resumable: finished entries are stored in step2_done.jsonl, so you can stop (Ctrl+C) and rerun
    BUDGET = float(os.environ.get("BUDGET_S", "1e9"))
    done = {}
    if os.path.exists("step2_done.jsonl"):
        for line in open("step2_done.jsonl"):
            o = json.loads(line); done[o["pdb"]] = o["rows"]
    with open("step2_done.jsonl", "a") as fh:
        for f in files:
            pid = os.path.basename(f).split(".")[0]
            if pid in done: continue
            if time.time() - t > BUDGET: break
            try: rr, _ = analyse(f)
            except Exception as e: rr = []; print('skipped', pid, type(e).__name__)
            done[pid] = rr
            fh.write(json.dumps({"pdb": pid, "rows": rr}) + "\n"); fh.flush()
    print("processed", len(done), "of", len(files))
    if len(done) < len(files): sys.exit(0)
    rows = [r for v in done.values() for r in v]
    df = pd.DataFrame(rows)
    df.to_csv("step2_pdb_wide_cys.csv", index=False)
    df["modified_cys"] = df.resname117.isin(MODCYS) | df.resname145.isin(MODCYS)
    print("modified Cys117/145 chains:", int(df.modified_cys.sum()), df[df.modified_cys][["resname117","resname145"]].value_counts().to_dict())
    print(df.resname117.value_counts().head(6).to_dict(), df.resname145.value_counts().head(6).to_dict())
    df["state"] = pd.cut(df.d_SG117_SG145, [0, 2.5, 4, 8, 20], labels=["disulfide <2.5", "close 2.5-4", "intermediate 4-8", "far >8"])
    print(df.state.value_counts(dropna=False))
    print(df[["d_SG117_SG145", "d_SG145_NE2_41", "sasa_SG117", "sasa_SG145"]].describe().round(2))
    print("chains:", len(df), "entries_with_mpro:", df.pdb.nunique())
