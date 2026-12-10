# 38_make_esm8M_csv.py : writes esm_esm2_t6_8M_UR50D.csv (ESM-2 8M masked-marginal scores on SARS-CoV-2 Mpro), the file script 40 reads.
# Needs: py.exe -3.12 -m pip install torch transformers pandas   (torch CPU is fine; run once, needs internet)
# Download: facebook/esm2_t6_8M_UR50D from Hugging Face, about 31 MB, cached after the first run.
# Command: py.exe -3.12 38_make_esm8M_csv.py
# Output:  esm_esm2_t6_8M_UR50D.csv in the current folder, columns pos, wt, aa, esm; 6,120 rows (306 positions x 20 residues). Takes about 1 minute on CPU.
# Check:   the last line printed should say rows 6120 positions 306.
import torch, pandas as pd
from transformers import AutoTokenizer, EsmForMaskedLM
MODEL = "esm2_t6_8M_UR50D"
WT = ("SGFRKMAFPSGKVEGCMVQVTCGTTTLNGLWLDDVVYCPRHVICTSEDMLNPNYEDLLIRKSNHNFLVQAGNVQLRVIGHSMQNCVLKLKVDTANPKTPKYKFVRIQPGQTFSVLACYNGSPSGVYQCAMRPNFTIKGSFLNGSCGSVGFNIDYDCVSFCYMHHMELPTGVHAGTDLEGNFYGPFVDRQTAQAAGTDTTITVNVLAWLYAAVINGDRWFLNRFTTTLNDFNLVAMKYNYEPLTQDHVDILGPLSAQTGIAVLDMCASLKELLQNGMNGRTILGSALLEDEFTPFDVVRQCSGVTFQ")
assert len(WT) == 306
AAS = "ACDEFGHIKLMNPQRSTVWY"
tok = AutoTokenizer.from_pretrained("facebook/" + MODEL); mdl = EsmForMaskedLM.from_pretrained("facebook/" + MODEL).eval()
ids = tok(WT, return_tensors="pt")["input_ids"]; aid = {a: tok.convert_tokens_to_ids(a) for a in AAS}; rows = []
with torch.no_grad():
    for i in range(len(WT)):
        x = ids.clone(); x[0, i + 1] = tok.mask_token_id
        lp = torch.log_softmax(mdl(input_ids=x).logits[0, i + 1], -1)
        for a in AAS: rows.append(dict(pos=i + 1, wt=WT[i], aa=a, esm=float(lp[aid[a]] - lp[aid[WT[i]]])))
pd.DataFrame(rows).to_csv("esm_esm2_t6_8M_UR50D.csv", index=False)
print("rows", len(rows), "positions", len(WT))
