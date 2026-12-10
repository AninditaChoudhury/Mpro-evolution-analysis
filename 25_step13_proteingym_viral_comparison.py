# Step 13: is the Mpro pattern (small ESM-2 ~0, evolutionary models high) seen in other viral proteins? Uses PUBLISHED ProteinGym numbers (no model is run here).
# Run: py step13_proteingym_viral_comparison.py        (needs internet; pip install pandas requests numpy scipy)
# Outputs: step13_viral_assays.csv, printed summary. Mpro assay = R1AB_SARS2_Flynn_2022.
# Caveat: these are published per-assay Spearman values from the ProteinGym benchmark (taxon = Virus, 31 assays, ~12 distinct proteins/viruses);
#   it shows whether Mpro is typical, it is not a new experiment and it does not prove a general rule.
import pandas as pd, numpy as np
b="https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/"
ref=pd.read_csv(b+"reference_files/DMS_substitutions.csv")
sp=pd.read_csv(b+"benchmarks/DMS_zero_shot/substitutions/Spearman/DMS_substitutions_Spearman_DMS_level.csv")
d=ref[ref.taxon=="Virus"][["DMS_id","molecule_name","source_organism","seq_len","MSA_N_eff","MSA_Neff_L"]].merge(sp,left_on="DMS_id",right_on="DMS ID")
cols=["Site-Independent","EVmutation","EVE (ensemble)","GEMME","ESM2 (8M)","ESM2 (650M)","ESM2 (3B)","ESM2 (15B)","ESM-1v (ensemble)","TranceptEVE L"]
cols=[c for c in cols if c in d.columns]
out=d[["DMS_id","molecule_name","source_organism","seq_len","MSA_N_eff"]+cols]; out.to_csv("step13_viral_assays.csv",index=False)
pd.set_option("display.width",250); print(out.round(2).to_string(index=False))
print("\nViral assays:",len(d))
print("Mean Spearman over viral assays:"); print(d[cols].mean().round(3).to_string())
print("\nNumber of viral assays where the 650M model beats Site-Independent:",int((d["ESM2 (650M)"]>d["Site-Independent"]).sum()),"of",len(d))
print("Number where Site-Independent beats ESM2 (3B):",int((d["Site-Independent"]>d["ESM2 (3B)"]).sum()),"of",len(d))
print("Correlation across assays between log10 MSA Neff and (Site-Independent minus ESM2 650M):",round(np.corrcoef(np.log10(d.MSA_N_eff),d["Site-Independent"]-d["ESM2 (650M)"])[0,1],2))
