# Step 14a: put ALL ESM-2 sizes on the same scoring mode (wild-type marginal: ONE forward pass per model).
# Old state: 8M and 35M were scored by masked marginals (306 passes); 650M and 3B by wild-type marginal. This step rescores 8M and 35M (and 150M, extra) by wild-type marginal and reads 650M and 3B from your step 1c file.
# Needs (same folder): step1_per_variant.csv  step1c_lm_scores.csv   ; pip install torch transformers pandas scipy
# Command:  py -3.12 29_step14a_uniform_wt_marginal.py
# Downloads (once, only if not already cached): 8M about 30 MB, 35M about 140 MB, 150M about 600 MB. Takes under 1 minute on CPU.
# Output: step14a_uniform_wt_marginal.csv  and a table printed on screen. Check: the 650M and 3B rows must say 0.125 and 0.475 (same as the manuscript); if they differ, this is not the reference run.
import numpy as np, pandas as pd, torch
from transformers import AutoTokenizer, EsmForMaskedLM
from scipy.stats import spearmanr
WT = "SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ"
assert len(WT) == 306
v = pd.read_csv("step1_per_variant.csv"); old = pd.read_csv("step1c_lm_scores.csv")
assert (v.wt == [WT[p - 1] for p in v.pos]).all(), "wt column does not match the sequence"
out = v[["pos", "aa", "wt", "dms"]].copy(); rows = []
rho = lambda x: spearmanr(x, v.dms)[0]
for lab, name in [("8M", "esm2_t6_8M_UR50D"), ("35M", "esm2_t12_35M_UR50D"), ("150M", "esm2_t30_150M_UR50D")]:
    tok = AutoTokenizer.from_pretrained("facebook/" + name); m = EsmForMaskedLM.from_pretrained("facebook/" + name).eval()
    with torch.no_grad(): lp = torch.log_softmax(m(**tok(WT, return_tensors="pt")).logits[0], -1)
    ids = {a: tok.convert_tokens_to_ids(a) for a in "ACDEFGHIKLMNPQRSTVWY"}
    out[lab + "_wtmarg"] = np.array([(lp[p, ids[a]] - lp[p, ids[w]]).item() for p, a, w in zip(v.pos, v.aa, v.wt)])   # token p = residue p (start token)
    rows.append((lab, "wild-type marginal (new)", rho(out[lab + "_wtmarg"])))
rows.insert(0, ("8M", "masked marginal (old)", None)); rows.insert(2, ("35M", "masked marginal (old)", rho(v.esm)))
out["35M_masked_old_step1"] = v.esm.values
o = old.set_index(["pos", "aa"])
for lab, col in [("650M", "esm2_t33_650M_UR50D"), ("3B", "esm2_t36_3B_UR50D")]:
    x = o.loc[list(zip(v.pos, v.aa)), col].values; out[lab + "_wtmarg"] = x; rows.append((lab, "wild-type marginal (from step 1c)", rho(x)))
print("\nESM-2 on the Mpro scan, Spearman vs experiment (n = %d)" % len(v))
for lab, mode, r in rows: print("  %-5s %-34s %s" % (lab, mode, "(not stored in your files; not needed)" if r is None else "%.3f" % r))
print("Uniform comparison = the 'wild-type marginal' rows only. Published ProteinGym: 8M -0.009, 35M -0.026, 650M 0.105, 3B 0.498.")
out.to_csv("step14a_uniform_wt_marginal.csv", index=False)
