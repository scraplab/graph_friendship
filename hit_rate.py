"""
hit_rate.py -- top-1 hit rates for the complete neural network models

Reports, for the held-out test participants (N = 1,723), the top-1 hit rate of
the complete (all-feature) GELU model relative to chance, and the difference
between the complete GELU (nonlinear) and linear-activation models -- the
hit-rate counterparts of the Brier skill results in Figure 5A.

Top-1 hit rate: proportion of a participant's trials on which the candidate
with the highest predicted probability was the one chosen; ties for the
maximum count as 1/(number tied), so a model whose predictions are constant
within a trial scores exactly chance (1/k). Per-participant hit rates are
computed for each of the two repeats of each model and then averaged, as for
Brier skill. Effects are per-participant differences in percentage points,
tested with one-sample t tests (two-sided); Cohen's d = mean / SD.

Models: the frozen complete GELU and linear models from train_frozen_models.py
(frozen_models/complete_{gelu,linear}_r{0,1}.keras, plus the StandardScaler
they were trained with), applied to the same seed-1 participant split as the
notebooks.

Two stages: `--predict` (needs TensorFlow) writes test-set predictions to
hit_rate_preds/; the default stage computes the hit rates and runs the predict
stage first, as a separate process, if predictions are missing (with this same
interpreter, or TF_PYTHON if set -- on some Windows setups numpy/scipy crash
once TensorFlow has been loaded in the same process).

Inputs:  alldata.csv, frozen_models/ (Zenodo deposit)
Outputs: hit_rate_preds/, hit_rate_results.csv, hit_rate_participants.csv
"""
import os
import subprocess
import sys

import numpy as np
import pandas as pd

PRED_DIR = "hit_rate_preds"
ARTIFACT_DIR = "frozen_models"
MODELS = [f"complete_{act}_r{r}" for act in ("gelu", "linear") for r in (0, 1)]

# =============================================================================
# stage 1: test-set predictions (TensorFlow)
# =============================================================================
if "--predict" in sys.argv:
    import json
    import pickle
    import tensorflow as tf

    os.makedirs(PRED_DIR, exist_ok=True)
    np.random.seed(1)
    df = pd.read_csv("alldata.csv", low_memory=False)
    usid = np.asarray(df.sid.unique()).copy(); np.random.shuffle(usid)
    n = usid.size; n_tr = int(round(0.70 * n)); n_va = int(round(0.10 * n))
    utest = np.split(usid, [n_tr, n_tr + n_va])[2]
    test = df.loc[df.sid.isin(utest)].copy(); del df
    scaler = pickle.load(open(os.path.join(ARTIFACT_DIR, "scaler.pkl"), "rb"))
    scols = json.load(open(os.path.join(ARTIFACT_DIR, "scaler_cols.json")))
    test[scols] = scaler.transform(test[scols])
    test[["sid", "trial", "id", "binres"]].to_csv(os.path.join(PRED_DIR, "test_rows.csv"), index=False)
    for name in MODELS:
        cols = json.load(open(os.path.join(ARTIFACT_DIR, f"{name}_cols.json")))
        m = tf.keras.models.load_model(os.path.join(ARTIFACT_DIR, f"{name}.keras"))
        np.save(os.path.join(PRED_DIR, name + ".npy"),
                m.predict(test[cols].to_numpy("float32"), batch_size=8192, verbose=0).ravel().astype(np.float32))
        del m; tf.keras.backend.clear_session()
    print("predictions written to", PRED_DIR, flush=True)
    sys.exit(0)

# =============================================================================
# stage 2: hit rates (no TensorFlow)
# =============================================================================
needed = [os.path.join(PRED_DIR, f) for f in ["test_rows.csv"] + [m + ".npy" for m in MODELS]]
if not all(os.path.exists(f) for f in needed):
    subprocess.run([os.environ.get("TF_PYTHON", sys.executable), os.path.abspath(__file__), "--predict"], check=True)

from scipy import stats  # noqa: E402

rows = pd.read_csv(os.path.join(PRED_DIR, "test_rows.csv"))
tkey = rows.sid.to_numpy(np.int64) * 100 + rows.trial.to_numpy()
_, tinv = np.unique(tkey, return_inverse=True)
T = tinv.max() + 1
chosen = rows.binres.to_numpy() == 1
t_sid = np.zeros(T, dtype=np.int64); t_sid[tinv] = rows.sid.to_numpy()
k = np.bincount(tinv, minlength=T)
sids = np.unique(t_sid); s_idx = np.searchsorted(sids, t_sid); n_trials = np.bincount(s_idx)
chance = pd.Series(np.bincount(s_idx, weights=1.0 / k) / n_trials, index=sids)


def hit_rate(p):
    """tie-aware per-participant top-1 hit rate"""
    pmax = np.full(T, -np.inf); np.maximum.at(pmax, tinv, p)
    ismax = p == pmax[tinv]
    nmax = np.bincount(tinv, weights=ismax.astype(float), minlength=T)
    hit_t = np.zeros(T); hit_t[tinv[chosen]] = ismax[chosen] / nmax[tinv[chosen]]
    return pd.Series(np.bincount(s_idx, weights=hit_t) / n_trials, index=sids)


H = {m: hit_rate(np.load(os.path.join(PRED_DIR, m + ".npy"))) for m in MODELS}
gelu = (H["complete_gelu_r0"] + H["complete_gelu_r1"]) / 2
linear = (H["complete_linear_r0"] + H["complete_linear_r1"]) / 2
pd.DataFrame({"hit_gelu": gelu, "hit_linear": linear, "chance": chance}).rename_axis("sid") \
    .to_csv("hit_rate_participants.csv")

out = []
for label, e in [("Complete model vs. chance", gelu - chance), ("Nonlinear (GELU) vs. linear", gelu - linear)]:
    tt = stats.ttest_1samp(e, 0)
    out.append(dict(comparison=label, mean_pp=100 * e.mean(), sd_pp=100 * e.std(ddof=1), d=e.mean() / e.std(ddof=1),
                    t=tt.statistic, df=len(e) - 1, p=tt.pvalue))
res = pd.DataFrame(out)
res["hit_gelu_pct"] = 100 * gelu.mean(); res["hit_linear_pct"] = 100 * linear.mean(); res["chance_pct"] = 100 * chance.mean()
res.to_csv("hit_rate_results.csv", index=False)
print(f"N = {len(gelu)} test participants; hit rate: GELU {100*gelu.mean():.1f}%, linear {100*linear.mean():.1f}%, "
      f"chance {100*chance.mean():.1f}%")
print(res[["comparison", "mean_pp", "sd_pp", "d", "t", "df", "p"]].round(4).to_string(index=False))
