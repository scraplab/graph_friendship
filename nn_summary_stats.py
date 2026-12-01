"""
nn_summary_stats.py -- summary statistics for the neural network analyses
reported in the Results/Discussion text (computed from the notebooks' cached
results, so this runs in seconds)

  1. Pairwise comparisons between feature groups within each analysis variant
     (paired t tests, Holm-corrected within variant), % significant. The
     zero-order and unique comparisons are computed and cached by
     neural_network_models.ipynb (nn_results_cache.npz); the marginal-over-
     visual and Shapley comparisons are computed here from the per-participant
     Brier skill scores cached by that same notebook.
  2. Relative improvement of the complete model's mean Brier skill with
     nonlinear (GELU) rather than linear activation functions
     (linear_vs_nonlinear_ablation.ipynb).

Inputs:  nn_results_cache.npz, linear_vs_nonlinear_results.csv
Output:  nn_pairwise_comparisons.csv
"""
from itertools import combinations

import numpy as np
import pandas as pd
from scipy import stats

data = np.load("nn_results_cache.npz", allow_pickle=True)


def frame(key):
    return pd.DataFrame.from_records(data[key]).set_index("sid")


def holm(p):
    p = np.asarray(p, dtype=float)
    order = np.argsort(p); adj = np.empty(len(p)); run = 0.0
    for rank, idx in enumerate(order):
        run = max(run, min(1.0, (len(p) - rank) * p[idx])); adj[idx] = run
    return adj


def pairwise_table(df, label):
    rows = []
    for g1, g2 in combinations(df.columns, 2):
        x, y = df[g1].to_numpy(), df[g2].to_numpy()
        ok = ~np.isnan(x) & ~np.isnan(y)
        tt = stats.ttest_rel(x[ok], y[ok])
        rows.append({"type": label, "g1": g1, "g2": g2, "mean_diff": (x[ok] - y[ok]).mean(),
                     "t": tt.statistic, "p": tt.pvalue, "n": int(ok.sum())})
    out = pd.DataFrame(rows)
    out["p_holm"] = holm(out["p"])
    return out


pw = pd.concat([
    pd.DataFrame.from_records(data["zero_order_pairwise"]).assign(type="zero_order"),
    pd.DataFrame.from_records(data["unique_pairwise"]).assign(type="unique"),
    pairwise_table(frame("marginal_bss"), "marginal"),
    pairwise_table(frame("shapley_bss"), "shapley"),
], ignore_index=True, sort=False)
pw.to_csv("nn_pairwise_comparisons.csv", index=False)
print("pairwise paired t tests between feature groups (Holm within variant), % significant:")
for v in ["zero_order", "unique", "marginal", "shapley"]:
    s = pw[pw.type == v]
    print(f"  {v:10s} {len(s):2d} pairs  {100 * (s.p_holm < .05).mean():.1f}%")

lvn = pd.read_csv("linear_vs_nonlinear_results.csv", index_col=0)
g, l = lvn["gelu"].mean(), lvn["linear"].mean()
print(f"\ncomplete model mean Brier skill: GELU {g:.4f}, linear {l:.4f}; "
      f"relative improvement with nonlinear activations = {100 * (g - l) / l:.1f}%")
