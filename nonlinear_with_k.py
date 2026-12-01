"""
nonlinear_with_k.py -- choice-set-size robustness check for the nonlinear
advantage (Figure S8)

Re-runs the nonlinear-advantage analysis of Figure 5A (total, visual, and
non-visual) with choice-set size (k = number of candidate nodes on the trial)
supplied as an additional input to EVERY model.

Why: the models output an independent sigmoid per candidate row, but Brier
skill is scored against a per-trial chance reference of 1/k. A model that can
infer k (e.g., from self-context features such as self degree) can rescale its
predictions toward the right base rate -- a calibration gain that a linear-
activation network cannot fully exploit (the rescaling is multiplicative), and
which could therefore masquerade as a nonlinear advantage. Giving every model k
directly (as log k and 1/k, which together let even the linear model represent
logit(1/k) = -log(k-1) almost exactly) removes that particular confound.

Everything else is copied from linear_vs_nonlinear_ablation.ipynb /
neural_network_models.ipynb: same data, same participant split (seed 1), same
z-scoring (scaler fit on train), same FEATURE_GROUPS, architecture (7 layers,
next-pow2 width, batch normalization), training (Adam, BCE, 100 epochs, batch
1024, patience 10, restore best), seeds (BASE_SEED + r), N_REPEATS = 2, and the
same decomposition: total = BSS_gelu(complete) - BSS_linear(complete);
visual = the same difference for the visual-only model; non-visual = total -
visual.

Input:   alldata.csv
Outputs: nonlinear_with_k_checkpoint.pkl (per-fit, per-participant Brier
         skill; resumable -- fits already in it are skipped)
         and, via nonlinear_with_k_report.py (run automatically at the end):
         nonlinear_with_k_results.csv, nonlinear_with_k_summary.csv,
         nonlinear_with_k.pdf / .jpg
Runtime: 8 model fits, roughly an hour or two on a CPU-only machine.

The report step runs as a separate process (by default with this same Python
interpreter; set REPORT_PYTHON to use another one). On some Windows setups
numpy/scipy/matplotlib crash once TensorFlow has been loaded in the same
process, which is why the two steps are kept apart.
"""
import gc
import os
import pickle
import subprocess
import sys
import time

import numpy as np
import pandas as pd
import tensorflow as tf
from sklearn.preprocessing import StandardScaler
from tensorflow.keras import Model
from tensorflow.keras.callbacks import EarlyStopping
from tensorflow.keras.initializers import GlorotUniform
from tensorflow.keras.layers import BatchNormalization, Dense, Input

np.random.seed(1)
tf.random.set_seed(1)

CKPT = "nonlinear_with_k_checkpoint.pkl"

# ---- data + split (identical to the notebooks) -----------------------------
t0 = time.time()
df = pd.read_csv("alldata.csv")
print(f"loaded {len(df)} rows in {time.time()-t0:.0f}s", flush=True)
usid = np.asarray(df.sid.unique()).copy()
np.random.shuffle(usid)
n = usid.size
n_train = int(round(0.70 * n)); n_val = int(round(0.10 * n))
utrain, uval, utest = np.split(usid, [n_train, n_train + n_val])

# choice-set size, computed before splitting (a property of the trial)
df["k"] = df.groupby(["sid", "trial"])["id"].transform("size").astype(float)
df["log_k"] = np.log(df["k"])
df["inv_k"] = 1.0 / df["k"]

traindat = df.loc[df.sid.isin(utrain)].copy()
valdat = df.loc[df.sid.isin(uval)].copy()
testdat = df.loc[df.sid.isin(utest)].copy()
del df; gc.collect()
print(f"train={len(utrain)} val={len(uval)} test={len(utest)}", flush=True)

numeric_features = [
    'age', 'degree', 'closeness', 'betweenness', 'eigenvector',
    'clust', 'constr', 'ecc', 'esize', 'comsize',
    'udegree', 'ucloseness', 'ubetweenness', 'ueigenvector',
    'uclust', 'uconstr', 'uecc', 'uesize', 'ucomsize',
    'edgbet', 'udists', 'mutfr', 'dhom', 'structsim', 'aa', 'katz', 'srcos',
    'density', 'assortativity', 'apl', 'modularity', 'netcent', 'netvar',
    'chgmod', 'chgast', 'chapl', 'chub', 'chuc', 'chue',
    'chgcent', 'chgvar', 'chuclust', 'chuconstr', 'chuecc', 'chuesize',
    'vdist', 'vecc', 'uvecc',
    'log_k', 'inv_k',                     # ADDED: choice-set size
]
scaler = StandardScaler().fit(traindat[numeric_features])
for d in (traindat, valdat, testdat):
    d[numeric_features] = scaler.transform(d[numeric_features])

OUTCOME = 'binres'
FEATURE_GROUPS = {
    'target': ['degree', 'closeness', 'betweenness', 'eigenvector', 'clust', 'constr', 'ecc', 'esize', 'comsize'],
    'dyad': ['samecom', 'edgbet', 'udists', 'mutfr', 'dhom', 'structsim', 'aa', 'katz', 'srcos'],
    'network': ['density', 'assortativity', 'apl', 'modularity', 'netcent', 'netvar'],
    'change_network': ['chgmod', 'chgast', 'chapl', 'chgcent', 'chgvar'],
    'self': ['udegree', 'ucloseness', 'ubetweenness', 'ueigenvector', 'uclust', 'uconstr', 'uecc', 'uesize', 'ucomsize'],
    'change_self': ['chub', 'chuc', 'chue', 'chuclust', 'chuconstr', 'chuecc', 'chuesize'],
    'visual': ['vdist', 'vecc', 'uvecc'],
}
K_COLS = ['log_k', 'inv_k']
N_LAYERS = len(FEATURE_GROUPS)   # 7, unchanged
N_REPEATS = 2
BASE_SEED = 100

CONFIGS = {   # every config gets K_COLS appended
    'complete': list(FEATURE_GROUPS.keys()),
    'visual': ['visual'],
}


def cols_for(groups):
    cols = []
    for g in groups:
        cols.extend(FEATURE_GROUPS[g])
    return cols + K_COLS


def next_pow2(n):
    return 1 if n <= 1 else 2 ** (n - 1).bit_length()


def build_model(cols, activation, seed):
    width = next_pow2(len(cols))
    inputs = Input(shape=(len(cols),))
    x = inputs
    for i in range(N_LAYERS):
        x = Dense(width, activation=activation, kernel_initializer=GlorotUniform(seed=seed))(x)
        x = BatchNormalization()(x)
    out = Dense(1, activation='sigmoid')(x)
    m = Model(inputs, out)
    m.compile(optimizer='adam', loss='binary_crossentropy')
    return m


TEST_P_CHANCE = (1.0 / testdat.groupby(['sid', 'trial'])['id'].transform('size')).to_numpy()
TEST_Y = testdat[OUTCOME].to_numpy(dtype='float32')
TEST_SID = testdat['sid'].to_numpy()


def brier_skill(p):
    d = pd.DataFrame({'sid': TEST_SID, 'bs': (TEST_Y - p) ** 2, 'bc': (TEST_Y - TEST_P_CHANCE) ** 2})
    g = d.groupby('sid').mean()
    return (1 - g['bs'] / g['bc']).rename('bss')


ckpt = pickle.load(open(CKPT, 'rb')) if os.path.exists(CKPT) else {}
order = [(c, a, r) for r in range(N_REPEATS) for c in CONFIGS for a in ('gelu', 'linear')]
for (cfg, act, r) in order:
    key = f"{cfg}_{act}_r{r}"
    if key in ckpt:
        continue
    t1 = time.time()
    seed = BASE_SEED + r
    tf.random.set_seed(seed)
    cols = cols_for(CONFIGS[cfg])
    model = build_model(cols, act, seed)
    es = EarlyStopping(monitor='val_loss', patience=10, restore_best_weights=True)
    hist = model.fit(traindat[cols].to_numpy('float32'), traindat[OUTCOME].to_numpy('float32'),
                     validation_data=(valdat[cols].to_numpy('float32'), valdat[OUTCOME].to_numpy('float32')),
                     epochs=100, batch_size=1024, callbacks=[es], verbose=0)
    p = model.predict(testdat[cols].to_numpy('float32'), batch_size=4096, verbose=0).ravel()
    ckpt[key] = brier_skill(p)
    pickle.dump(ckpt, open(CKPT, 'wb'))
    print(f"{key:22s} n_feat={len(cols):2d} epochs={len(hist.history['loss']):3d} "
          f"meanBSS={ckpt[key].mean():.4f} ({(time.time()-t1)/60:.1f} min)", flush=True)
    del model; tf.keras.backend.clear_session(); gc.collect()

# ---- summary + figure: separate process (see docstring) ---------------------
subprocess.run([os.environ.get("REPORT_PYTHON", sys.executable), "nonlinear_with_k_report.py"], check=True)
