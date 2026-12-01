"""
nonlinear_with_k_report.py -- assembles nonlinear_with_k.py's checkpointed fits
into nonlinear_with_k_results.csv / nonlinear_with_k_summary.csv and draws
Figure S8 (nonlinear_with_k.pdf / .jpg): the total, visual, and non-visual
nonlinear advantage as originally reported (Figure 5A; read from
panel_a_results.csv, written by linear_vs_nonlinear_ablation.ipynb) next to the
same quantities with choice-set size (k) as an input. Needs no TensorFlow;
nonlinear_with_k.py calls it automatically after fitting.
"""
import pickle

import numpy as np
import pandas as pd
from scipy import stats

CKPT = "nonlinear_with_k_checkpoint.pkl"
N_REPEATS = 2
CONFIGS = ['complete', 'visual']
ckpt = pickle.load(open(CKPT, 'rb'))


# ---- assemble ---------------------------------------------------------------
def avg(cfg, act):
    return pd.concat([ckpt[f"{cfg}_{act}_r{r}"] for r in range(N_REPEATS)], axis=1).mean(axis=1)


res = pd.DataFrame({f"{c}_{a}": avg(c, a) for c in CONFIGS for a in ('gelu', 'linear')})
res['total'] = res['complete_gelu'] - res['complete_linear']
res['visual'] = res['visual_gelu'] - res['visual_linear']
res['nonvisual'] = res['total'] - res['visual']
res.index.name = 'sid'
res.to_csv("nonlinear_with_k_results.csv")

orig_gl = pd.read_csv("linear_vs_nonlinear_results.csv").set_index('sid')
orig_pa = pd.read_csv("panel_a_results.csv").set_index('sid')
orig = {'complete_gelu': orig_gl['gelu'], 'complete_linear': orig_gl['linear'],
        'total': orig_pa['total'], 'visual': orig_pa['visual'], 'nonvisual': orig_pa['nonvisual']}

rows = []
for q in ['complete_gelu', 'complete_linear', 'visual_gelu', 'visual_linear', 'total', 'visual', 'nonvisual']:
    x = res[q].dropna()
    t = stats.ttest_1samp(x, 0)
    o = orig.get(q)
    rows.append({'quantity': q, 'mean_with_k': x.mean(), 'median_with_k': x.median(), 't': t.statistic,
                 'p': t.pvalue, 'n': len(x), 'mean_original': (o.mean() if o is not None else np.nan)})
summ = pd.DataFrame(rows)
summ['pct_gain_gelu_over_linear_with_k'] = np.nan
summ.loc[summ.quantity == 'total', 'pct_gain_gelu_over_linear_with_k'] = \
    100 * res['total'].mean() / res['complete_linear'].mean()
summ.to_csv("nonlinear_with_k_summary.csv", index=False)
print(summ.to_string(index=False))
print(f"\nrelative gain (with k): {100*res['total'].mean()/res['complete_linear'].mean():.1f}%  "
      f"(original: {100*orig['total'].mean()/orig['complete_linear'].mean():.1f}%)")

# ---- Figure S8: original vs with-k, total / visual / non-visual ---------------
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COL = {'total': 'grey', 'visual': '#8C564B', 'nonvisual': 'lightgrey'}
LAB = {'total': 'Total', 'visual': 'Visual', 'nonvisual': 'Non-visual'}


def star(p):
    return '***' if p < .001 else '**' if p < .01 else '*' if p < .05 else ''


panels = [('A', 'Original (Figure 5A)', pd.DataFrame(orig)[['total', 'visual', 'nonvisual']]),
          ('B', 'With choice-set size (k) as input', res[['total', 'visual', 'nonvisual']])]
allv = np.concatenate([p[2].to_numpy().ravel() for p in panels])
lim = np.nanpercentile(np.abs(allv), 99.5) * 1.15
bins = np.linspace(-lim, lim, 61)
fig, axes = plt.subplots(3, 2, figsize=(10, 5.6), sharex=True)
for j, (letter, title, d) in enumerate(panels):
    pv = np.array([stats.ttest_1samp(d[q].dropna(), 0).pvalue for q in ['total', 'visual', 'nonvisual']])
    o_ = np.argsort(pv); adj = np.empty(3); run = 0.0
    for rank, idx in enumerate(o_):                      # Holm step-down (3 tests)
        run = max(run, min(1.0, (3 - rank) * pv[idx])); adj[idx] = run
    pv = adj
    for i, q in enumerate(['total', 'visual', 'nonvisual']):
        ax = axes[i, j]
        x = d[q].dropna().to_numpy()
        ax.hist(x, bins=bins, color=COL[q], edgecolor='white', linewidth=0.3)
        ax.axvline(0, ls='--', color='0.3', lw=1)
        ax.axvline(x.mean(), color='k', lw=1)
        ax.text(0.98, 0.85, f"M = {x.mean():.4f} {star(pv[i])}", transform=ax.transAxes, ha='right', fontsize=9)
        ax.set_yticks([])
        for s in ('top', 'right', 'left'):
            ax.spines[s].set_visible(False)
        if j == 0:
            ax.set_ylabel(LAB[q], rotation=0, ha='right', va='center', fontsize=10)
    axes[0, j].set_title(f"{letter}   {title}", fontsize=10, fontweight='bold', loc='left')
    axes[2, j].set_xlabel('Brier skill score (GELU - linear)')
plt.tight_layout()
plt.savefig("nonlinear_with_k.pdf")
plt.savefig("nonlinear_with_k.jpg", dpi=600)
print("saved nonlinear_with_k.pdf/.jpg")
