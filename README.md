# Code for "The graph theoretic determinants of friendship selection"

This repository contains the analysis code for Thornton, "The graph theoretic determinants of friendship selection," covering both the main sample (N = 8,614) and the preregistered replication (N = 347; preregistration: [osf.io/sqevp](https://osf.io/sqevp/)). The corresponding data (processed task data, cached intermediate results, trained models, and figures) are archived separately on Zenodo at [doi.org/10.5281/zenodo.23628825](https://doi.org/10.5281/zenodo.23628825).

**`task_frontend/`** has the participant-facing task code (the HTML/CSS/JS that presented the network choice task on MySocialBrain.org), shared for transparency rather than as a runnable copy -- see its own README.

## Setup

### R

Requires R 4.3.2 (later 4.x versions should work; this is what was used). Install dependencies once:

```r
install.packages(c("igraph", "RColorBrewer", "psych", "MASS", "diptest",
                   "survival", "RJSONIO", "lmerTest", "data.table"))
```

### Python

Requires Python 3.12. The exact environment used:

```
tensorflow==2.21.0
scikit-learn==1.9.1
numpy==2.5.3
pandas==3.0.5
scipy==1.18.1
matplotlib
jupyter
```

With conda:

```bash
conda create -n graph_friendship python=3.12
conda activate graph_friendship
pip install tensorflow==2.21.0 scikit-learn==1.9.1 numpy==2.5.3 pandas==3.0.5 scipy==1.18.1 matplotlib jupyter
```

Exact pinned versions matter less for the R-side scripts than for the neural network code; TensorFlow's numerics are not bit-identical across versions, so an exact match is the safest way to reproduce the cached Brier skill scores precisely, though results should be qualitatively identical with any reasonably recent 2.x release.

On the Windows machine used for the analyses, numpy/scipy/matplotlib crashed when loaded into the same process as TensorFlow, so the scripts that need both (`hit_rate.py`, `nonlinear_with_k.py`) run their TensorFlow and non-TensorFlow stages as separate processes. By default both stages use the same interpreter; set `TF_PYTHON` (for `hit_rate.py`) or `REPORT_PYTHON` (for `nonlinear_with_k.py`) to use separate environments.

### Data and working directory

None of the scripts take a data-directory argument. The R scripts have a commented-out `setwd()` placeholder near the top, and the Python scripts and notebooks read and write relative to the working directory. **Before running anything**, place the data files from the Zenodo deposit (task data, processed data, and cached results -- see the deposit's README) directly alongside this code, unzip `frozen_models.zip` so that a `frozen_models/` folder sits alongside it too, and run everything from this directory (or edit the `setwd()` lines).

`generate_networks.R` and `expand_all_features.R` additionally read the shared stimulus-graph file (`graphs.csv`, in the Zenodo deposit's `raw/` folder) via a relative path (`../../graphs.csv`), reflecting this project's original folder depth (two levels under a shared `net/` directory with other experiments on the same platform). Adjust that path if your layout differs.

## Main sample

Run in this order to reproduce the full analysis from the earliest shared data. Steps 1-3 are slow and their outputs are in the Zenodo deposit, so to rerun only the analyses, start at step 4 from `alldata.csv`; with the cached results, most later steps that only summarize or plot run in seconds to minutes.

1. **`preprocess/preprocess_main.R`** -- builds the per-trial task data (`net_data.csv`) from the MySocialBrain.org platform exports, applying the exclusions described in the Methods; **`preprocess/exclusion_counts.R`** reports the resulting counts (Participants section). The platform exports cover every study hosted on the platform, so they are not shared -- these scripts document how `net_data.csv` was produced, and the shared data begin with `net_data.csv`.
2. **`generate_networks.R`** -- generates the stimulus graph pool: samples 100,000 random geometric graphs, filters to the 10,000 meeting the study's realism criteria (connected, density < .25, assortativity > 0, modularity > .1), and computes each graph's node- and network-level properties. Produces the `graphs.csv` stimulus pool (written in 10 chunk files to avoid an import timeout; these were concatenated into the single `graphs.csv` the rest of the pipeline reads). You do not need to rerun this unless you want a fresh stimulus pool -- `graphs.csv` is static platform infrastructure, not something regenerated per analysis.
3. **`expand_all_features.R`** -- reads `net_data.csv` and `graphs.csv`, computes every graph theoretic and visual feature used in the study (Table S1), and writes `alldata.csv` (one row per candidate per trial). This consolidates what used to be three separate scripts (feature computation, a second round of additional features, and a merge step) into one; see the comment at the top of the script for exactly how it relates to that earlier version, and for how its output was verified against the original three-script pipeline on a reconstructed sample.
4. **`analyze_nets.R`** -- all main R-side analyses: zero-order, marginal-over-visual, and partial linear probability models (Figure 2, `combined_regression.pdf`); the individual-differences PCA, with Very Simple Structure, parallel analysis, split-half reliability, dip test, and bimodality coefficient (Figure 3, `pca_scree_loadings.pdf`); and the demographic correlates of the components, including the variance demographics explain (Figure 4, `pca_demographics.pdf`). Caches the per-participant coefficients in `coefficients.Rdata` and `mcoef.Rdata`. Runtime: the per-subject coefficient loop is the slow part (tens of minutes for 8,614 subjects).
5. **`lpm_summary_stats.R`** -- summary statistics for the linear probability models reported in the Results: Cohen's d per feature and variant (median and range), the features whose consistent zero-order/marginal effects reverse sign in the partial model, and the % of significant pairwise feature comparisons. Writes `lpm_cohens_d.csv` and `lpm_pairwise_comparisons.csv`. Runs in seconds.
6. **`conditional_logit_robustness.R`** -- robustness check on the partial model: a single pooled conditional logit across every trial (McFadden-style forced choice among that trial's candidates), compared against the mean partial linear-probability coefficients. Produces `conditional_logit_results.csv` and `conditional_logit_diagnostics.pdf`, whose second page (the concordance scatterplot) is Figure S1. The pooled fit takes a few minutes and is cached in `conditional_logit_fit.Rdata` (rerun with `--refit` to refit).
7. **`lpm_within_trial.R`** -- choice-set-size robustness check: refits the three linear-probability-model variants with predictors mean-centred within trial and compares them with the original coefficients and with the conditional logit (Figure S6, `within_trial_vs_original_scatter.pdf`). Uses the shared helpers in `lpm_helpers.R`; the fits take a few minutes and are cached in `lpm_within_trial_coefficients.Rdata` (rerun with `--recompute` to refit).
8. **`feature_correlation_heatmap.py`** -- correlations among all 48 features, hierarchically clustered (Figure S7, `feature_correlation_heatmap.pdf`; `feature_correlation_matrix.csv`).
9. **`demographics_summary.R`** -- the sample demographics reported in the Participants section, for both samples.
10. **`neural_network_models.ipynb`** -- the main neural network analyses: zero-order, unique (leave-one-group-out), marginal-over-visual, and exact Shapley decomposition of each feature group's contribution to predicting choice (Figure 6, `combined_brier_skill.pdf`; cached in `nn_results_cache.npz`). Runtime: by far the slowest step in the whole pipeline (hours), since it fits on the order of 100+ model variants.
11. **`linear_vs_nonlinear_ablation.ipynb`** -- the linear-vs-nonlinear activation comparison, its split into visual and non-visual components, and the Shapley decomposition of the nonlinear advantage across feature groups (Figure 5, `shapley_nonlinear_advantage.pdf`). Also slow (252 model fits for the nonlinear-advantage Shapley decomposition alone); per-repeat fits are checkpointed.
12. **`nn_summary_stats.py`** -- summary statistics for the neural network analyses reported in the text: the % of significant pairwise feature-group comparisons in each variant (`nn_pairwise_comparisons.csv`) and the relative improvement of the complete model with nonlinear activations. Runs in seconds.
13. **`train_frozen_models.py`** -- trains and saves the models that `hit_rate.py` and the replication analyses apply without retraining: the complete GELU model, the complete linear model, the `StandardScaler` they were trained with, and the 63 non-trivial feature-group coalition models needed for the Shapley decomposition (the 64th, all six substantive groups, is the complete model itself -- not a separate fit; see that script's docstring). This is not a new analysis -- the data split, scaling, architecture, and `BASE_SEED+r` training procedure are copied verbatim from `neural_network_models.ipynb` (the GELU models) and `linear_vs_nonlinear_ablation.ipynb` (the one linear-activation model); the only addition is saving each fitted model to disk. Resumable (skips any model whose files already exist). Run once on the full N = 8,614 sample (about 15.5 hours on a CPU-only machine); as a sanity check, the refit complete model's Brier skill (GELU: .0554, linear: .0452, averaged across repeats) landed close to the values cached from the original notebook runs (GELU: .0561-.0563, linear: .0450). **The resulting artifacts (`frozen_models/`, 31MB, including `bss_sanity_check.csv` with the full per-fit numbers) are in the Zenodo deposit, not in this repository.**
14. **`hit_rate.py`** -- top-1 hit rates of the frozen complete models for the held-out test participants: the complete GELU model vs. chance, and GELU vs. linear (reported alongside Figure 5). Predictions are written to `hit_rate_preds/`; results to `hit_rate_results.csv` and `hit_rate_participants.csv`.
15. **`nonlinear_with_k.py`** (+ **`nonlinear_with_k_report.py`**) -- choice-set-size robustness check for the nonlinear advantage: refits the complete and visual-only GELU and linear models with choice-set size as an additional input (Figure S8, `nonlinear_with_k.pdf`). Fits are checkpointed in `nonlinear_with_k_checkpoint.pkl`; the report script rebuilds the summary and figure from that checkpoint without TensorFlow.

## Preregistered replication

1. **`power_analysis_prereg.R`** and **`power_analysis_prereg.py`** -- the power analyses for the preregistered replication analyses, simulated by resampling the main sample's cached results. `power_analysis_prereg.R` covers profile replication (Wasserstein distance + permutation, and Pearson correlation) and the PCA generalization tests; `power_analysis_prereg.py` covers the frozen-model transfer tests. Both print a "HEADLINE" summary for N = 300, the replication's planned sample size, pulled from a grid that also spans a wider range of N. Their outputs are the `power_prereg_*` files in this repository. The Wasserstein+permutation simulation in the R script is the slow part (tens of minutes); everything else runs in well under a minute.
2. **`preprocess/preprocess_replication.R`** -- builds the replication sample's per-trial task data from the platform exports (shared as `replication_net_data.csv`), applying the same exclusions as for the main sample and dropping anyone already in the main sample; `preprocess/exclusion_counts.R` reports the counts.
3. **`expand_all_features.R`** -- the same feature computation as for the main sample. It reads `net_data.csv` and writes `alldata.csv`, so run it in a separate directory containing the replication's task data under that name, and rename the output to `replication_alldata.csv` (the name the replication scripts expect; it is in the Zenodo deposit).
4. **`replication_analysis_rq1_rq2.R`** and **`replication_analysis_rq3.py`** -- the confirmatory analyses, exactly as preregistered: RQ1 (profile replication of the linear probability model coefficients: Wasserstein distance + permutation, and Pearson correlation) and RQ2 (out-of-sample PCA reconstruction + noise ceiling, and Tucker congruence on a fresh fit) in the R script; RQ3 (frozen complete/linear/Shapley-coalition model transfer, with Holm-Bonferroni correction across the six Shapley tests) in the Python script. Outputs: `replication_results_rq1_rq2.csv`, `replication_results_rq3.csv`. Before the replication data existed, both were tested end-to-end on a disjoint held-out subsample of the main sample standing in for a replication cohort, which caught and fixed two bugs: a column-schema mismatch when combining the RQs' result tables in the R script, and a subtler one in the Python script -- the Shapley decomposition's "full coalition" (all six substantive groups) must be the exact same fitted model as the complete model, not an independently retrained copy of the same architecture, or the Shapley shares' defining property (they sum exactly to the complete-vs-chance gap) only holds approximately instead of exactly.

   (The preregistration draft originally also specified a sign-reversal RQ, on mutual friend count and target distance; it was cut before registration, and these scripts' RQ numbering -- and file names -- were shifted down accordingly: the old RQ3 is now RQ2, and the old RQ4/`replication_analysis_rq4.py` is now RQ3/`replication_analysis_rq3.py`.)
5. **`replication_viz_cache.R`** + **`replication_figures.R`** -- Figures S2-S4 (`replication_profile_scatter.pdf`, `replication_congruence_scatter.pdf`, `replication_reconstruction_scatter.pdf`). The cache script reruns the RQ1/RQ2 computations by sourcing `replication_analysis_rq1_rq2.R` itself and saves every intermediate object the figures need (`replication_viz_cache.Rdata`).
6. **`replication_viz_cache_rq3.py`** + **`replication_figures.py`** -- Figure S5 (`replication_shapley_scatter.pdf`). The cache script rescores the frozen models on the replication sample using `replication_analysis_rq3.py`'s own functions and saves the per-participant Shapley shares of both samples (`replication_viz_repl_shapley.csv`, `replication_viz_orig_shapley.csv`); it needs TensorFlow, the figure script does not.

## Where each figure comes from

| Paper | Produced by | Output |
|---|---|---|
| Figure 1 | schematic of the task (not code-generated) | -- |
| Figure 2 | `analyze_nets.R` | `combined_regression.pdf` |
| Figure 3 | `analyze_nets.R` | `pca_scree_loadings.pdf` |
| Figure 4 | `analyze_nets.R` | `pca_demographics.pdf` |
| Figure 5 | `linear_vs_nonlinear_ablation.ipynb` | `shapley_nonlinear_advantage.pdf` |
| Figure 6 | `neural_network_models.ipynb` | `combined_brier_skill.pdf` |
| Figure S1 | `conditional_logit_robustness.R` | `conditional_logit_diagnostics.pdf` (page 2) |
| Figure S2 | `replication_figures.R` | `replication_profile_scatter.pdf` |
| Figure S3 | `replication_figures.R` | `replication_congruence_scatter.pdf` |
| Figure S4 | `replication_figures.R` | `replication_reconstruction_scatter.pdf` |
| Figure S5 | `replication_figures.py` | `replication_shapley_scatter.pdf` |
| Figure S6 | `lpm_within_trial.R` | `within_trial_vs_original_scatter.pdf` |
| Figure S7 | `feature_correlation_heatmap.py` | `feature_correlation_heatmap.pdf` |
| Figure S8 | `nonlinear_with_k_report.py` | `nonlinear_with_k.pdf` |

Table S1's feature definitions follow `expand_all_features.R`. Statistics reported in the text come from the console output of the scripts above -- in particular `analyze_nets.R`, `lpm_summary_stats.R`, `nn_summary_stats.py`, `hit_rate.py`, `demographics_summary.R`, `preprocess/exclusion_counts.R`, and the two notebooks -- and, for the replication, from `replication_results_rq1_rq2.csv` and `replication_results_rq3.csv`.

## Notes

- Each neural network variant is refit multiple times from different random initializations and averaged (2 repeats in most cases; 10 for the leave-one-group-out/unique contribution analysis, which showed meaningfully lower repeat-to-repeat reliability at 2). See the notebooks for the full repeat-reliability diagnostic.
- `conditional_logit_robustness.R` fits one population-average model across all subjects pooled together, not per subject -- a per-subject conditional logit would risk the same quasi-complete-separation problem that motivated using linear probability models over per-subject logistic regression in the first place.
- `generate_networks.R` and `expand_all_features.R` both read the shared stimulus graph pool at `graphs.csv`; this file is not specific to this study and is also used by other experiments on the same platform.
- If you cloned or copied this repository from somewhere that also has a `.git` folder synced via Dropbox or a similar service, make sure you're working against only one copy -- two working directories sharing the same underlying `.git` state (via file sync rather than a real git remote) can corrupt the index if both are touched around the same time. Push this repository to GitHub and treat that as the single source of truth going forward.
