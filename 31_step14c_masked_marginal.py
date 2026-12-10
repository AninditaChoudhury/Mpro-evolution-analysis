# Step 14c: ESM-2 masked-marginal scores (306 passes, one position masked each time) for ONE model, same method as your old 8M/35M run.
# Needs (same folder): step1_per_variant.csv ; pip install torch transformers pandas scipy ; close Chrome first (650M needs about 3 GB RAM).
# Command:  py -3.12 31_step14c_masked_marginal.py 650M          (other sizes: 8M 35M 150M ; for 3B use program 32, which needs about 6 GB free RAM)
# Resumable: it saves every 20 positions to step14c_masked_650M.csv; if you stop it, run the same command again and it continues.
# Time: my estimate 10 to 30 min for 650M on your CPU; it prints the time per 20 positions so you can see.
# Output: step14c_masked_650M.csv (pos, wt, aa, esm_masked) and the Spearman vs experiment on screen. Compare the printed Spearman with the value in Table 1 for that size.
# Check (only for 8M/35M): the value must match your old step 1 result (35M -0.008). For 650M there is no old masked value to compare.
import sys, os, time, numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from scipy.stats import spearmanr
SZ = sys.argv[1] if len(sys.argv) > 1 else "650M"
NAME = {"8M": "esm2_t6_8M_UR50D", "35M": "esm2_t12_35M_UR50D", "150M": "esm2_t30_150M_UR50D", "650M": "esm2_t33_650M_UR50D"}[SZ]
LIMIT = int(os.environ.get("NPOS", "306"))
WT = "SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ"
assert len(WT) == 306
AAS = "ACDEFGHIKLMNPQRSTVWY"; CACHE = f"step14c_masked_{SZ}.csv"
rows = pd.read_csv(CACHE).to_dict("records") if os.path.exists(CACHE) else []
done = {r["pos"] for r in rows}
tok = AutoTokenizer.from_pretrained("facebook/" + NAME); mdl = EsmForMaskedLM.from_pretrained("facebook/" + NAME).eval()
ids = tok(WT, return_tensors="pt")["input_ids"]; aid = {a: tok.convert_tokens_to_ids(a) for a in AAS}; t0 = time.time()
with torch.no_grad():
    for i in range(LIMIT):
        if i + 1 in done: continue
        x = ids.clone(); x[0, i + 1] = tok.mask_token_id
        lp = torch.log_softmax(mdl(input_ids=x).logits[0, i + 1], -1)
        for a in AAS: rows.append(dict(pos=i + 1, wt=WT[i], aa=a, esm_masked=float(lp[aid[a]] - lp[aid[WT[i]]])))
        if (i + 1) % 20 == 0 or i + 1 == LIMIT:
            pd.DataFrame(rows).to_csv(CACHE, index=False); print("position %d of 306, %.0f s elapsed" % (i + 1, time.time() - t0), flush=True)
pd.DataFrame(rows).to_csv(CACHE, index=False)
if len({r["pos"] for r in rows}) == 306:
    v = pd.read_csv("step1_per_variant.csv").merge(pd.DataFrame(rows)[["pos", "aa", "esm_masked"]], on=["pos", "aa"])
    print("ESM-2 %s masked marginal: Spearman vs experiment = %.3f (n = %d)" % (SZ, spearmanr(v.esm_masked, v.dms)[0], len(v)))
