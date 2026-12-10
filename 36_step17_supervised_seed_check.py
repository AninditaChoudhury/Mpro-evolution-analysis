# Step 17: seed check of the supervised benchmark (program 19), no alignment needed.
# Run:  py.exe -3.12 36_step17_supervised_seed_check.py        (needs pandas numpy scipy scikit-learn; about 5 to 10 minutes)
# Input (same folder): step8_variant_predictions.csv (written by program 19; it holds all features)
# Output: step17_seed_check.csv and the printed table. Keep the printed table as the record of the run.
# Check: the seed 0 row must read 0.532 with ESM and 0.519 without ESM (as in the paper).
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import GradientBoostingRegressor
v = pd.read_csv("step8_variant_predictions.csv")
feats = [c for c in ["esm", "esm3b", "blosum", "f_all", "f_nobeta", "f_wt_all", "pssm", "dca"] if c in v.columns]
noesm = [f for f in feats if not f.startswith("esm")]
def cv(cols, seed, size=20):
    blk = (v.pos.values - 1) // size; pred = np.zeros(len(v))
    for b in np.unique(blk):
        tr, te = blk != b, blk == b
        pred[te] = GradientBoostingRegressor(n_estimators=200, max_depth=3, learning_rate=0.05, subsample=0.8, random_state=seed).fit(v.loc[tr, cols], v.dms[tr]).predict(v.loc[te, cols])
    return spearmanr(pred, v.dms)[0]
rows = []
for size, nseed in ((20, 5), (10, 3), (40, 3)):
    for seed in range(nseed):
        a, b = cv(feats, seed, size), cv(noesm, seed, size); rows.append((size, seed, round(a, 3), round(b, 3), round(a - b, 3))); print(rows[-1], flush=True)
o = pd.DataFrame(rows, columns=["block_size", "seed", "rho_with_ESM", "rho_without_ESM", "difference"]); o.to_csv("step17_seed_check.csv", index=False)
print("\nfeatures with ESM:", feats); print(o.groupby("block_size")[["rho_with_ESM", "rho_without_ESM", "difference"]].agg(["min", "max"]).round(3).to_string())
