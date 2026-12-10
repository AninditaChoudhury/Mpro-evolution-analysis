# Step 14d: ESM-2 3B masked marginals (306 passes) on a CPU with limited RAM, weights loaded as bfloat16 (about 6 GB instead of 12 GB).
# RISK: if Windows runs out of memory the script or the PC can freeze. Close Chrome, Word and everything else first. Check Task Manager: at least 8 GB must be FREE before you start.
# Needs (same folder): step1_per_variant.csv and step1c_lm_scores.csv ; the 3B model is already in your Hugging Face cache from step 1c (no new download).
# Command:  py -3.12 32_step14d_3B_masked_bf16.py
# Safe test first (3 positions only, about a few minutes):  set NPOS=3   then the command   (MobaXterm/bash: NPOS=3 py -3.12 ... )
# First it scores the wild-type marginal in bfloat16 (ONE pass) and compares it with your fp32 value 0.475. If that differs by more than 0.02 it stops: bfloat16 is not faithful enough and the masked run would be meaningless.
# Resumable: saves every 10 positions to step14d_masked_3B_bf16.csv ; to stop press Ctrl+C ; run the same command again to continue.
# Time: unknown on your CPU (bfloat16 can be much slower than fp32 on CPUs without bf16 support). The script prints seconds per 10 positions; if the first 10 positions take more than 15 minutes, stop it.
# Output: step14d_masked_3B_bf16.csv and the Spearman vs experiment on screen. The printed Spearman must match the 3B rows of Table 1 (0.475 wild-type, 0.487 masked).
import os, sys, time, gc, numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from scipy.stats import spearmanr
NAME = os.environ.get("MODELNAME", "esm2_t36_3B_UR50D"); DT = torch.float32 if os.environ.get("FP32") else torch.bfloat16; LIMIT = int(os.environ.get("NPOS", "306")); CACHE = "step14d_masked_3B_bf16.csv"
WT = "SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ"
assert len(WT) == 306
AAS = "ACDEFGHIKLMNPQRSTVWY"; torch.set_num_threads(max(1, os.cpu_count() // 2))
v = pd.read_csv("step1_per_variant.csv"); old = pd.read_csv("step1c_lm_scores.csv")
tok = AutoTokenizer.from_pretrained("facebook/" + NAME)
mdl = EsmForMaskedLM.from_pretrained("facebook/" + NAME, torch_dtype=DT, low_cpu_mem_usage=True).eval()
ids = tok(WT, return_tensors="pt")["input_ids"]; aid = {a: tok.convert_tokens_to_ids(a) for a in AAS}
with torch.no_grad():
    t = time.time(); lp = torch.log_softmax(mdl(**tok(WT, return_tensors="pt")).logits[0].float(), -1)
    wm = np.array([(lp[p, aid[a]] - lp[p, aid[w]]).item() for p, a, w in zip(v.pos, v.aa, v.wt)])
r_bf = spearmanr(wm, v.dms)[0]; r_32 = spearmanr(old.esm2_t36_3B_UR50D, old.dms)[0] if "3B" in NAME else float("nan")
print("3B wild-type marginal in bfloat16: %.3f   (your fp32 value: %.3f)   one pass took %.0f s" % (r_bf, r_32, time.time() - t), flush=True)
if "3B" in NAME and abs(r_bf - r_32) > 0.02 and "FORCE" not in os.environ: sys.exit("STOP: bfloat16 differs from fp32 by more than 0.02, masked run not started.")
rows = pd.read_csv(CACHE).to_dict("records") if os.path.exists(CACHE) else []; done = {r["pos"] for r in rows}; t0 = time.time()
with torch.no_grad():
    for i in range(LIMIT):
        if i + 1 in done: continue
        x = ids.clone(); x[0, i + 1] = tok.mask_token_id
        lp = torch.log_softmax(mdl(input_ids=x).logits[0, i + 1].float(), -1)
        for a in AAS: rows.append(dict(pos=i + 1, wt=WT[i], aa=a, esm_masked=float(lp[aid[a]] - lp[aid[WT[i]]])))
        if (i + 1) % 10 == 0 or i + 1 == LIMIT: pd.DataFrame(rows).to_csv(CACHE, index=False); print("position %d of 306, %.0f s elapsed" % (i + 1, time.time() - t0), flush=True)
pd.DataFrame(rows).to_csv(CACHE, index=False)
if len({r["pos"] for r in rows}) == 306:
    m = v.merge(pd.DataFrame(rows)[["pos", "aa", "esm_masked"]], on=["pos", "aa"])
    print("ESM-2 3B masked marginal (bfloat16): Spearman vs experiment = %.3f (n = %d)" % (spearmanr(m.esm_masked, m.dms)[0], len(m)))
