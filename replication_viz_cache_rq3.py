"""
replication_viz_cache_rq3.py -- cache for Figure S5 (preregistered replication, RQ3)

Runs the (already-registered, already-locked-in) RQ3 Shapley scoring once --
by importing replication_analysis_rq3.py's own functions directly, so this is
guaranteed to use the exact same scoring/Shapley logic as the confirmatory
analysis, never a re-derived copy of it -- and caches the per-participant
Shapley shares the figure script needs (replication sample, plus the original
sample's for comparison), so replication_figures.py can be rerun in seconds
without rescoring 64 coalition models x 2 repeats each time.

Inputs:  frozen_models/ (train_frozen_models.py), replication_alldata.csv
         (paths set in replication_analysis_rq3.py), nn_results_cache.npz
         (neural_network_models.ipynb)
Outputs: replication_viz_repl_shapley.csv, replication_viz_orig_shapley.csv
"""
import numpy as np
import pandas as pd

import replication_analysis_rq3 as rq3

ORIGINAL_DIR = "."   # where nn_results_cache.npz lives

print("loading frozen model artifacts and replication data...")
frozen = rq3.load_frozen_models(rq3.ARTIFACT_DIR)
repl_data = pd.read_csv(rq3.REPLICATION_ALLDATA_PATH)

print(f"scoring {repl_data['sid'].nunique()} replication participants...")
complete_bss = rq3.score_model_repeats(frozen["complete_gelu"], frozen["scaler"], frozen["scaler_cols"], repl_data)

# the full coalition (all six substantive groups) is the complete model itself
full_set = frozenset(rq3.SUBSTANTIVE_GROUPS)
coalition_bss = {full_set: complete_bss}
n_done = 0
for subset, repeats in frozen["coalitions"].items():
    if subset == full_set:
        continue
    coalition_bss[subset] = rq3.score_model_repeats(repeats, frozen["scaler"], frozen["scaler_cols"], repl_data)
    n_done += 1
    if n_done % 20 == 0:
        print(f"  {n_done}/63 coalitions scored")
print("computing Shapley decomposition...")
shapley_df = rq3.shapley_values(coalition_bss)

# ---- original-sample Shapley shares (already cached, nothing rescored) ------
d = np.load(f"{ORIGINAL_DIR}/nn_results_cache.npz", allow_pickle=True)
orig_shapley = pd.DataFrame.from_records(d["shapley_bss"])
if "sid" in orig_shapley.columns:
    orig_shapley = orig_shapley.set_index("sid")

# plain CSVs rather than pandas pickles, so the cache can be read from a
# different Python environment than the one (with TensorFlow) that wrote it
shapley_df.to_csv("replication_viz_repl_shapley.csv")
orig_shapley[list(rq3.SUBSTANTIVE_GROUPS)].to_csv("replication_viz_orig_shapley.csv")
print("\nwrote replication_viz_repl_shapley.csv / replication_viz_orig_shapley.csv")
