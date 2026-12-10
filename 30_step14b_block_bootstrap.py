# Step 14b: paired block-bootstrap test of the supervised gain (with ESM features vs without), same held-out blocks as step 8.
# Refits the same gradient-boosting model as step 8 (200 trees, depth 3, lr 0.05, subsample 0.8) for seeds 0-4 and saves the held-out predictions, then resamples blocks of residues with replacement (same resample for both models, so the comparison is paired).
# Needs (same folder): step8_variant_predictions.csv   ; pip install numpy pandas scipy scikit-learn
# Command:  py -3.12 30_step14b_block_bootstrap.py
# Time: about 3-8 minutes (my machine: about 45 s per seed; yours may differ) on CPU (10 model fits per seed x 16 blocks). Nothing is downloaded.
# Output: step14b_oof_predictions.csv, step14b_block_bootstrap.csv and a table on screen.
# Check: the "with ESM, seed 0" rho must be 0.532 and "without ESM, seed 0" 0.519, as in the manuscript. If they differ, this is not the reference run.
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import GradientBoostingRegressor
BLOCK, NBOOT, SEEDS = 20, 2000, [0, 1, 2, 3, 4]
v = pd.read_csv("step8_variant_predictions.csv")
feats = [c for c in ["esm", "esm3b", "blosum", "f_all", "f_nobeta", "f_wt_all", "pssm", "dca"] if c in v.columns]
noesm = [f for f in feats if not f.startswith("esm")]
print("features with ESM:", feats); print("features without ESM:", noesm)
blk = (v.pos.values - 1) // BLOCK; ub = np.unique(blk); print("blocks:", len(ub), "variants:", len(v))
oof = v[["pos", "aa", "dms"]].copy()
def cv(cols, seed):
    p = np.zeros(len(v))
    for b in ub:
        tr, te = blk != b, blk == b
        p[te] = GradientBoostingRegressor(n_estimators=200, max_depth=3, learning_rate=0.05, subsample=0.8, random_state=seed).fit(v.loc[tr, cols], v.dms[tr]).predict(v.loc[te, cols])
    return p
rho = lambda a, b: spearmanr(a, b)[0]
rng = np.random.default_rng(12345); idx = [np.where(blk == b)[0] for b in ub]
draws = [np.concatenate([idx[i] for i in rng.integers(0, len(ub), len(ub))]) for _ in range(NBOOT)]   # same draws for every seed
rows = []
for s in SEEDS:
    pw, po = cv(feats, s), cv(noesm, s); oof["with_esm_seed%d" % s] = pw; oof["without_esm_seed%d" % s] = po
    r1, r0 = rho(pw, v.dms), rho(po, v.dms)
    d = np.array([rho(pw[i], v.dms.values[i]) - rho(po[i], v.dms.values[i]) for i in draws])
    lo, hi = np.percentile(d, [2.5, 97.5]); p = 2 * min((d <= 0).mean(), (d >= 0).mean())
    rows.append(dict(seed=s, rho_with=r1, rho_without=r0, gain=r1 - r0, ci_low=lo, ci_high=hi, boot_p_two_sided=min(1.0, p)))
    print("seed %d: with ESM %.3f | without ESM %.3f | gain %+.3f | 95%% block-bootstrap CI [%+.3f, %+.3f] | two-sided p %.3f" % (s, r1, r0, r1 - r0, lo, hi, min(1.0, p)))
pd.DataFrame(rows).to_csv("step14b_block_bootstrap.csv", index=False); oof.to_csv("step14b_oof_predictions.csv", index=False)
print("Reading: if the CI includes 0, the gain is NOT shown to be different from zero under block resampling (this is not proof of no gain).")
