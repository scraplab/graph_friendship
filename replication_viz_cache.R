# ===========================================================================
# replication_viz_cache.R -- cache for the replication figures (Figures S2-S4)
#
# Runs the (already-registered, already-locked-in) RQ1/RQ2 computation once
# -- by sourcing replication_analysis_rq1_rq2.R itself with SKIP_MAIN, so
# this is guaranteed to use the exact same functions/predictor registry/
# coefficients as the real confirmatory analysis, never a re-derived copy
# of that logic -- and caches every intermediate object the figure scripts
# need, so replication_figures.R can be rerun/iterated on in seconds without
# repeating the ~15s per-subject coefficient computation or any PCA fitting.
#
# Re-run this script only if the underlying data or analysis changes;
# re-run replication_figures.R (fast) for anything about how the figures look.
#
# Inputs:  coefficients.Rdata, mcoef.Rdata (analyze_nets.R; see ORIGINAL_CACHE_DIR in
#          replication_analysis_rq1_rq2.R), replication_alldata.csv
# Output:  replication_viz_cache.Rdata
# ===========================================================================

SKIP_MAIN <- TRUE
source("replication_analysis_rq1_rq2.R")

# category labels/index -- identical convention to analyze_nets.R
# (predictor_registry$cat is already populated by the sourced script;
# catidx/catnames themselves aren't, since the analysis script never
# needed them)
catnames <- c("Target", "Dyad", "Network", "Self")
catidx   <- match(predictor_registry$cat, catnames)

# ---- original + replication per-subject coefficients (same as the real analysis) ----
load(file.path(ORIGINAL_CACHE_DIR, "coefficients.Rdata"))   # zcoef, ucoef, udem, spcz, spcu, spcp
colnames(zcoef) <- ponames; colnames(ucoef) <- ponames
load(file.path(ORIGINAL_CACHE_DIR, "mcoef.Rdata"))          # mcoef
colnames(mcoef) <- ponames
orig <- list(zcoef = zcoef, ucoef = ucoef, mcoef = mcoef)

cat("Loading and scoring replication sample from", REPLICATION_ALLDATA_PATH, "...\n")
repl_dat <- prepare_data(REPLICATION_ALLDATA_PATH)
cat("Computing per-subject coefficients for", length(unique(repl_dat$sid)), "replication participants...\n")
repl <- compute_subject_coefs(repl_dat)

# ---- RQ2 PCA machinery, identical to run_rq2() but keeping every intermediate ----
orig_clean <- partial_out_visual(orig$zcoef, orig$ucoef)
repl_clean <- partial_out_visual(repl$zcoef, repl$ucoef)

orig_fit  <- principal(orig_clean, 2)
orig_load <- unclass(orig_fit$loadings)
full_lambda_lambda_t <- orig_load %*% t(orig_load)
orig_cor <- cor(orig_clean)
repl_cor <- cor(repl_clean)

recon_r      <- manual_r(full_lambda_lambda_t[lower.tri(full_lambda_lambda_t)], repl_cor[lower.tri(repl_cor)])
noise_ceil_r <- manual_r(orig_cor[lower.tri(orig_cor)], repl_cor[lower.tri(repl_cor)])
ratio        <- recon_r / noise_ceil_r

repl_fit  <- principal(repl_clean, 2)
repl_load_raw <- unclass(repl_fit$loadings)

# ---- align the replication loadings to the original's component order/sign ----
# match_congruence() (sourced above) only returns the two congruence VALUES; for
# plotting we need the actual aligned-and-sign-corrected loadings matrix, so this
# repeats its brute-force 2-permutation search but keeps the winning permutation
# and signs instead of discarding them.
align_loadings <- function(sub_load, ref_load) {
    best <- -Inf; best_perm <- c(1, 2); best_signs <- c(1, 1)
    for (perm in list(c(1, 2), c(2, 1))) {
        c1 <- tucker(sub_load[, perm[1]], ref_load[, 1])
        c2 <- tucker(sub_load[, perm[2]], ref_load[, 2])
        tot <- abs(c1) + abs(c2)
        if (tot > best) {
            best <- tot; best_perm <- perm
            best_signs <- c(sign(c1), sign(c2))
        }
    }
    aligned <- sub_load[, best_perm, drop = FALSE]
    aligned <- sweep(aligned, 2, best_signs, `*`)
    colnames(aligned) <- colnames(ref_load)
    list(loadings = aligned, perm = best_perm, signs = best_signs,
         congruence = c(tucker(aligned[, 1], ref_load[, 1]), tucker(aligned[, 2], ref_load[, 2])))
}
aligned <- align_loadings(repl_load_raw, orig_load)
repl_load <- aligned$loadings
cong <- aligned$congruence

# category index for the substantive (non-visual) predictor set that
# orig_clean/repl_clean/orig_load/repl_load are all ordered by (ponames_substantive)
catidx_substantive <- catidx[!visualidx]

cat(sprintf("\nRQ2 recap -- recon_r=%.4f noise_ceil_r=%.4f ratio=%.4f; congruence=%.4f, %.4f\n",
            recon_r, noise_ceil_r, ratio, cong[1], cong[2]))

save(orig, repl, ponames, ponames_substantive, catidx, catidx_substantive, catnames,
     visualidx, predictor_registry,
     orig_clean, repl_clean, orig_fit, repl_fit, orig_load, repl_load,
     orig_cor, repl_cor, full_lambda_lambda_t, recon_r, noise_ceil_r, ratio, cong,
     file = "replication_viz_cache.Rdata")
cat("wrote replication_viz_cache.Rdata\n")
