"""
feature_correlation_heatmap.py

Pearson correlations among all 48 features used in the neural-network models
(the 32 linear-model predictors plus the 16 trial-level context features),
computed over the fully expanded data (alldata.csv: one row per candidate
node per trial, N = 3,854,294 rows). Rows/columns are ordered by average-
linkage hierarchical clustering on 1 - |r| (with optimal leaf ordering), so
blocks of redundant features sit together regardless of sign. Feature names
are coloured by feature group, using the same colours as the DNN figures
(target green, dyad orange, network-change purple, network-context pink,
self-change blue, self-context teal, visual brown).

Figure S7. Input: alldata.csv
Outputs: feature_correlation_heatmap.pdf/.jpg, feature_correlation_matrix.csv
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import linkage, optimal_leaf_ordering, leaves_list, dendrogram
from scipy.spatial.distance import squareform


FEATURES = {   # column: (display name, group)
    'degree': ("Target degree", 'target'), 'closeness': ("Target closeness", 'target'),
    'betweenness': ("Target betweenness", 'target'), 'eigenvector': ("Target eigenvector", 'target'),
    'clust': ("Target clustering coefficient", 'target'), 'constr': ("Target Burt's constraint", 'target'),
    'ecc': ("Target eccentricity", 'target'), 'esize': ("Target effective size", 'target'),
    'comsize': ("Target community size", 'target'),
    'samecom': ("Same community", 'dyad'), 'edgbet': ("Edge betweenness", 'dyad'),
    'udists': ("Target distance", 'dyad'), 'mutfr': ("Mutual friends", 'dyad'),
    'dhom': ("Degree homophily (|degree difference|)", 'dyad'), 'structsim': ("Structural similarity", 'dyad'),
    'aa': ("Adamic-Adar", 'dyad'), 'katz': ("Katz index", 'dyad'),
    'srcos': ("Successor representation similarity", 'dyad'),
    'chgmod': ("Change modularity", 'change_network'), 'chgast': ("Change assortativity", 'change_network'),
    'chapl': ("Change average path length", 'change_network'), 'chgcent': ("Change centralization", 'change_network'),
    'chgvar': ("Change degree variance", 'change_network'),
    'density': ("Network density", 'network'), 'assortativity': ("Network assortativity", 'network'),
    'apl': ("Network average path length", 'network'), 'modularity': ("Network modularity", 'network'),
    'netcent': ("Network centralization", 'network'), 'netvar': ("Network degree variance", 'network'),
    'chub': ("Change own betweenness", 'change_self'), 'chuc': ("Change own closeness", 'change_self'),
    'chue': ("Change own eigenvector", 'change_self'), 'chuclust': ("Change own clustering coefficient", 'change_self'),
    'chuconstr': ("Change own Burt's constraint", 'change_self'), 'chuecc': ("Change own eccentricity", 'change_self'),
    'chuesize': ("Change own effective size", 'change_self'),
    'udegree': ("Self degree", 'self'), 'ucloseness': ("Self closeness", 'self'),
    'ubetweenness': ("Self betweenness", 'self'), 'ueigenvector': ("Self eigenvector", 'self'),
    'uclust': ("Self clustering coefficient", 'self'), 'uconstr': ("Self Burt's constraint", 'self'),
    'uecc': ("Self eccentricity", 'self'), 'uesize': ("Self effective size", 'self'),
    'ucomsize': ("Self community size", 'self'),
    'vdist': ("Visual distance", 'visual'), 'vecc': ("Target visual eccentricity", 'visual'),
    'uvecc': ("Self visual eccentricity", 'visual'),
}
GROUP_COLOR = {'target': '#2CA02C', 'dyad': '#FF7F0E', 'network': '#E377C2', 'change_network': '#9467BD',
               'self': '#17BECF', 'change_self': '#1F77B4', 'visual': '#8C564B'}
GROUP_LABEL = {'target': 'Target', 'dyad': 'Dyad', 'network': 'Network (context)',
               'change_network': 'Network (change)', 'self': 'Self (context)',
               'change_self': 'Self (change)', 'visual': 'Visual'}

cols = list(FEATURES)
df = pd.read_csv("alldata.csv", usecols=cols, dtype=np.float64)[cols]
print(f"{len(df)} rows x {df.shape[1]} features")
X = df.to_numpy(); del df
X -= X.mean(axis=0); X /= X.std(axis=0)
R = (X.T @ X) / X.shape[0]
np.fill_diagonal(R, 1.0)
names = [FEATURES[c][0] for c in cols]
pd.DataFrame(R, index=names, columns=names).round(4).to_csv("feature_correlation_matrix.csv")

D = 1 - np.abs(R); np.fill_diagonal(D, 0); D = (D + D.T) / 2
Z = linkage(squareform(D, checks=False), method="average")
Z = optimal_leaf_ordering(Z, squareform(D, checks=False))
order = leaves_list(Z)
Ro = R[np.ix_(order, order)]
lab = [names[i] for i in order]
grp = [FEATURES[cols[i]][1] for i in order]

n = len(cols)
fig = plt.figure(figsize=(11, 12.2))
ax_d = fig.add_axes([0.30, 0.835, 0.58, 0.075])
ax_h = fig.add_axes([0.30, 0.235, 0.58, 0.58])
ax_c = fig.add_axes([0.90, 0.235, 0.015, 0.58])
dendrogram(Z, ax=ax_d, color_threshold=0, above_threshold_color="0.4", no_labels=True,
           link_color_func=lambda k: "0.4")
ax_d.set_xlim(0, 10 * n); ax_d.axis("off")
im = ax_h.imshow(Ro, cmap="RdBu_r", vmin=-1, vmax=1, interpolation="nearest", aspect="auto")
ax_h.set_xticks(range(n)); ax_h.set_yticks(range(n))
ax_h.set_xticklabels(lab, rotation=90, fontsize=7.2); ax_h.set_yticklabels(lab, fontsize=7.2)
for tl, g in zip(ax_h.get_xticklabels(), grp): tl.set_color(GROUP_COLOR[g])
for tl, g in zip(ax_h.get_yticklabels(), grp): tl.set_color(GROUP_COLOR[g])
ax_h.tick_params(length=0)
for s in ax_h.spines.values(): s.set_visible(False)
cb = fig.colorbar(im, cax=ax_c); cb.set_label("Pearson r", fontsize=9); cb.ax.tick_params(labelsize=8)
handles = [Patch(color=GROUP_COLOR[g], label=GROUP_LABEL[g]) for g in GROUP_COLOR]
fig.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.02, 0.02), ncol=4, fontsize=8.5, frameon=False,
           title="Feature group (label colour)", title_fontsize=8.5)
plt.savefig("feature_correlation_heatmap.pdf")
plt.savefig("feature_correlation_heatmap.jpg", dpi=600)

off = np.abs(R[np.triu_indices(n, 1)])
print(f"|r| > .9: {(off > .9).sum()} pairs; |r| > .7: {(off > .7).sum()} pairs; median |r| = {np.median(off):.3f}")
iu = np.triu_indices(n, 1)
top = sorted(zip(np.abs(R[iu]), R[iu], [names[i] for i in iu[0]], [names[j] for j in iu[1]]), reverse=True)[:15]
for a, r, x, y in top:
    print(f"  {r:+.3f}  {x}  --  {y}")
print("saved feature_correlation_heatmap.pdf/.jpg")
