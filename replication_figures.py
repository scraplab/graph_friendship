"""
replication_figures.py -- Figure S5 (preregistered replication, RQ3)

Original vs. replication mean Shapley share per feature group (frozen models
from the main sample applied to the replication sample), with Pearson r and
Spearman rho. Loads the cache written by replication_viz_cache_rq3.py, so no
model scoring happens here (and no TensorFlow is needed).

Inputs:  replication_viz_repl_shapley.csv, replication_viz_orig_shapley.csv
Output:  replication_shapley_scatter.pdf

Color convention matches the R-side figures (analyze_nets.R,
replication_figures.R): Target/Dyad/Network/Self in catcol_dark, with the
change groups in the matching catcol_light shade.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from scipy import stats

repl_shapley = pd.read_csv("replication_viz_repl_shapley.csv", index_col=0)
orig_shapley = pd.read_csv("replication_viz_orig_shapley.csv", index_col=0)

CATCOL_DARK = {"target": "#2CA02C", "dyad": "#FF7F0E", "network": "#9467BD", "self": "#1F77B4"}
CATCOL_LIGHT = {"target": "#98DF8A", "dyad": "#FFBB78", "network": "#C5B0D5", "self": "#AEC7E8"}
GROUP_ORDER = ["target", "dyad", "network", "change_network", "self", "change_self"]
GROUP_LABEL = {"target": "Target", "dyad": "Dyad", "network": "Network",
               "change_network": "Change network", "self": "Self", "change_self": "Change self"}
GROUP_COLOR = {
    "target": CATCOL_DARK["target"], "dyad": CATCOL_DARK["dyad"],
    "network": CATCOL_DARK["network"], "change_network": CATCOL_LIGHT["network"],
    "self": CATCOL_DARK["self"], "change_self": CATCOL_LIGHT["self"],
}

fig, ax = plt.subplots(figsize=(5.6, 5.6))
ox = [orig_shapley[g].mean() for g in GROUP_ORDER]
ry = [repl_shapley[g].mean() for g in GROUP_ORDER]
lim = max(abs(v) for v in ox + ry) * 1.15
# manual label offsets (points): a couple of groups land close enough together
# (Target/Change self, Network/Change network) that automatic placement collides
LABEL_OFFSET = {
    "target": (6, -10), "dyad": (6, 4), "network": (6, 4), "change_network": (6, 4),
    "self": (-45, 4), "change_self": (6, 8),
}
for g, x_, y_ in zip(GROUP_ORDER, ox, ry):
    ax.scatter(x_, y_, color=GROUP_COLOR[g], s=90, edgecolor="white", linewidth=0.5, zorder=3)
    ax.annotate(GROUP_LABEL[g], (x_, y_), fontsize=8, xytext=LABEL_OFFSET[g], textcoords="offset points")
ax.plot([-lim, lim], [-lim, lim], linestyle="--", color="0.6", zorder=1)
ax.axhline(0, color="0.9", zorder=0)
ax.axvline(0, color="0.9", zorder=0)
ax.set_xlim(-lim, lim)
ax.set_ylim(-lim, lim)
ax.xaxis.set_major_locator(plt.MaxNLocator(5))
ax.yaxis.set_major_locator(plt.MaxNLocator(5))
r = stats.pearsonr(ox, ry)[0]
rho = stats.spearmanr(ox, ry)[0]
ax.text(0.03, 0.95, f"$r$ = {r:.3f},  ρ = {rho:.3f}", transform=ax.transAxes, fontsize=11, va="top")
ax.set_xlabel("Original sample mean Shapley share")
ax.set_ylabel("Replication sample mean Shapley share")
fig.tight_layout()
fig.savefig("replication_shapley_scatter.pdf")
plt.close(fig)
print("wrote replication_shapley_scatter.pdf")
