# ===========================================================================
# lpm_summary_stats.R -- summary statistics for the linear probability models
# reported in the Results text (computed from analyze_nets.R's cached
# per-participant coefficients, so this runs in seconds)
#
#  1. Effect sizes: one-sample Cohen's d (mean / SD of participants'
#     coefficients) for every feature in each variant (zero-order, marginal
#     over visual, partial); median |d| and range of |d| per variant
#  2. Sign reversals: features with Holm-significant, same-signed effects in
#     both the zero-order and marginal-over-visual variants whose partial
#     effect is significant in the opposite direction (or non-significant)
#  3. Pairwise comparisons: paired t tests between every pair of features
#     within each variant, Holm-corrected within variant; % significant
#
# Inputs:  coefficients.Rdata, mcoef.Rdata (analyze_nets.R)
# Outputs: lpm_cohens_d.csv, lpm_pairwise_comparisons.csv
# ===========================================================================
# setwd("PATH/TO/graph_friendship")  # uncomment and edit to point at this repo, or run from this directory
source("lpm_helpers.R")
load("coefficients.Rdata")   # zcoef (zero-order), ucoef (partial)
load("mcoef.Rdata")          # mcoef (marginal over visual; all-NA for the visual covariates)
colnames(zcoef) <- colnames(ucoef) <- colnames(mcoef) <- PRED
coefs <- list(zero_order = zcoef, marginal = mcoef, partial = ucoef)
tests <- lapply(coefs, test_coefs)

# ---- 1. Cohen's d ------------------------------------------------------------
dval <- sapply(names(coefs), function(v) tests[[v]]$mean / apply(coefs[[v]], 2, sd, na.rm = TRUE))
write.csv(data.frame(feature = PNAME, category = catnames[PCAT], visual = VIS,
                     d_zero_order = dval[, "zero_order"], p_holm_zero_order = tests$zero_order$p_holm,
                     d_marginal = dval[, "marginal"], p_holm_marginal = tests$marginal$p_holm,
                     d_partial = dval[, "partial"], p_holm_partial = tests$partial$p_holm),
          "lpm_cohens_d.csv", row.names = FALSE)
cat("Cohen's |d| by variant:\n")
for (v in names(coefs)) {
    a <- abs(dval[, v]); a <- a[is.finite(a)]
    cat(sprintf("  %-10s n=%d  median=%.2f  range=%.3f-%.2f\n", v, length(a), median(a), min(a), max(a)))
}

# ---- 2. sign reversals in the partial model -----------------------------------
tz <- tests$zero_order; tm <- tests$marginal; tu <- tests$partial
consistent <- tz$p_holm < .05 & tm$p_holm < .05 & sign(tz$mean) == sign(tm$mean)
consistent[is.na(consistent)] <- FALSE
reversed <- consistent & tu$p_holm < .05 & sign(tu$mean) != sign(tz$mean)
vanished <- consistent & tu$p_holm >= .05
cat(sprintf("\nconsistent (significant, same sign) in zero-order and marginal: %d features\n", sum(consistent)))
cat(sprintf("  of these, significant with the opposite sign in the partial model: %d\n", sum(reversed)))
cat(sprintf("  of these, non-significant in the partial model: %d\n", sum(vanished)))
cat("  reversed:", paste(PNAME[reversed], collapse = "; "), "\n")

# ---- 3. pairwise comparisons -------------------------------------------------
pairwise_table <- function(mat, label) {
    keep <- which(colSums(is.finite(mat)) > 2)        # drops the all-NA visual columns of mcoef
    cb <- combn(keep, 2)
    out <- do.call(rbind, lapply(seq_len(ncol(cb)), function(k) {
        i <- cb[1, k]; j <- cb[2, k]
        d <- mat[, i] - mat[, j]; d <- d[is.finite(d)]
        tt <- t.test(d)
        data.frame(feature_1 = PNAME[i], feature_2 = PNAME[j], mean_diff = mean(d),
                   t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value, N = length(d))
    }))
    out$p_holm <- p.adjust(out$p, method = "holm")
    out$analysis <- label
    out
}
pw <- do.call(rbind, lapply(names(coefs), function(v) pairwise_table(coefs[[v]], v)))
write.csv(pw, "lpm_pairwise_comparisons.csv", row.names = FALSE)
cat("\npairwise paired t tests (Holm within variant), % significant:\n")
for (v in names(coefs)) {
    s <- pw[pw$analysis == v, ]
    cat(sprintf("  %-10s %d pairs  %.1f%%\n", v, nrow(s), 100 * mean(s$p_holm < .05)))
}
