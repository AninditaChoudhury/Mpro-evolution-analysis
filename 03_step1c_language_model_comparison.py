# Step 1c: compare protein language models on the experimental Mpro scan (wild-type-marginal scoring: ONE forward pass per model).
# Models: ESM-2 650M, ESM-2 3B, and the 5-model ESM-1v ensemble. ESM-2 3B needs an 11 GB download and about 16 GB RAM (it ran on CPU in about 40 s here). If RAM is short, delete "esm2_t36_3B_UR50D" from MODELS (then expect rho about 0.1 instead of about 0.5).
# ESM-2 15B is NOT included: it needs about 60 GB RAM.
# Needs: pip install torch transformers pandas scipy ; run step 1 first (makes step1_per_variant.csv).  Download: about 2.6 GB per model, once.  No GPU needed (about 10-60 s per model on CPU).
# Usage: py step1c_language_model_comparison.py
import time, numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from scipy.stats import spearmanr
WT = "SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ"
MODELS = ["esm2_t33_650M_UR50D", "esm2_t36_3B_UR50D"] + [f"esm1v_t33_650M_UR90S_{i}" for i in range(1, 6)]
v = pd.read_csv("step1_per_variant.csv"); out = {}
import gc
import os
for name in MODELS:
    cache = f"step1c_{name}.npy"                       # resumable: finished models are kept
    if os.path.exists(cache): out[name] = np.load(cache); print("%-26s rho = %.3f  (cached)" % (name, spearmanr(out[name], v.dms)[0])); continue
    t = time.time(); tok = AutoTokenizer.from_pretrained("facebook/" + name); m = EsmForMaskedLM.from_pretrained("facebook/" + name).eval()
    with torch.no_grad(): lp = torch.log_softmax(m(**tok(WT, return_tensors="pt")).logits[0], -1)
    ids = {a: tok.convert_tokens_to_ids(a) for a in "ACDEFGHIKLMNPQRSTVWY"}
    out[name] = np.array([(lp[p, ids[a]] - lp[p, ids[w]]).item() for p, a, w in zip(v.pos, v.aa, v.wt)])   # token index p = residue p because of the start token
    np.save(cache, out[name]); print("%-26s rho = %.3f  (%d s)" % (name, spearmanr(out[name], v.dms)[0], time.time() - t)); del m, lp; gc.collect()
e = np.mean([out[k] for k in MODELS if "esm1v" in k], 0); out["esm1v_ensemble"] = e
print("ESM-1v ensemble (mean of 5) rho = %.3f" % spearmanr(e, v.dms)[0])
r = pd.DataFrame(out); r.insert(0, "dms", v.dms.values); r.insert(0, "aa", v.aa.values); r.insert(0, "pos", v.pos.values); r.to_csv("step1c_lm_scores.csv", index=False)
print("Reference points: BLOSUM62 0.218, alignment frequency 0.382 (step 8). Published ProteinGym values for this scan (5,725 variants): ESM2 650M 0.105, ESM2 3B 0.498, ESM2 15B 0.577, ESM-1v ensemble -0.040.")
