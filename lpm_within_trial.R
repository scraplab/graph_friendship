# ===========================================================================
# lpm_within_trial.R -- choice-set-size robustness check for the linear
# probability models (Figure S6)
#
# analyze_nets.R pools each participant's rows across trials, so under purely
# random choice P(chosen) = 1/k still varies across trials (k = 5-22
# candidates), and any predictor that covaries with network or neighbourhood
# size could pick up a non-zero slope for that reason alone. Centring every
# predictor within trial (sid x trial) before z-scoring removes all between-
# trial variation -- equivalent to trial fixed effects, i.e. the linear
# analogue of the conditional logit in conditional_logit_robustness.R.
#
# Steps
#  1. validation: recompute the ORIGINAL (uncentred) coefficients with the
#     vectorised helpers in lpm_helpers.R and check they reproduce
#     coefficients.Rdata / mcoef.Rdata from analyze_nets.R
#  2. recompute zero-order / marginal-over-visual / partial coefficients with
#     within-trial-centred predictors (z-scored by their within-trial SD)
#  3. one-sample t tests (Holm) for both versions; correlations (Pearson and
#     Spearman) between the original and within-trial mean coefficients
#  4. within_trial_vs_original_scatter.pdf (Figure S6): mean coefficients with
#     vs. without centring for each variant (A-C), plus the pooled conditional
#     logit vs. the within-trial partial coefficients (D)
#
# Inputs:  alldata.csv, coefficients.Rdata, mcoef.Rdata (analyze_nets.R),
#          conditional_logit_results.csv (conditional_logit_robustness.R)
# Outputs: lpm_within_trial_coefficients.Rdata (cache), lpm_within_trial_summary.csv,
#          within_trial_vs_original_scatter.pdf
# The per-participant fits take a few minutes and are cached; rerun with
# --recompute to refit from alldata.csv.
# ===========================================================================
# setwd("PATH/TO/graph_friendship")  # uncomment and edit to point at this repo, or run from this directory
source("lpm_helpers.R")
load("coefficients.Rdata")   # zcoef, ucoef (original, uncentred)
load("mcoef.Rdata")          # mcoef
orig <- list(zero = zcoef, marginal = mcoef, partial = ucoef)
for (v in names(orig)) colnames(orig[[v]]) <- PRED

CACHE <- "lpm_within_trial_coefficients.Rdata"
use_cache <- file.exists(CACHE) && !("--recompute" %in% commandArgs(TRUE))
if (use_cache) {
    cat("loading cached coefficients (run with --recompute to refit)\n"); load(CACHE)
} else {
    # ---- 1. validation -------------------------------------------------------
    cat("validation: recomputing uncentred coefficients...\n")
    dt0 <- load_lpm_data(center = FALSE)
    co0 <- lpm_coefs(dt0, PRED, covars = PRED[VIS])
    rm(dt0); invisible(gc())
    # ---- 2. within-trial-centred ---------------------------------------------
    cat("within-trial centred coefficients...\n")
    dt1 <- load_lpm_data(center = TRUE)
    co1 <- lpm_coefs(dt1, PRED, covars = PRED[VIS])
    rm(dt1); invisible(gc())
    save(co0, co1, file = CACHE)
}
cat("validation against analyze_nets.R coefficients:\n")
for (v in names(orig)) {
    a <- orig[[v]]; b <- co0[[v]]; ok <- is.finite(a) & is.finite(b)
    cat(sprintf("  %-8s max|diff| = %.2e   min column r = %.6f\n", v, max(abs(a[ok] - b[ok])),
                min(sapply(seq_len(ncol(a)), function(j) { o <- ok[, j]; if (sum(o) < 3) NA else cor(a[o, j], b[o, j]) }), na.rm = TRUE)))
}

# ---- 3. tests and agreement --------------------------------------------------
summ <- do.call(rbind, lapply(names(orig), function(v) {
    to <- test_coefs(orig[[v]]); tc <- test_coefs(co1[[v]])
    data.frame(variant = v, feature = PNAME, category = catnames[PCAT],
               mean_original = to$mean, p_holm_original = to$p_holm,
               mean_within = tc$mean, t_within = tc$t, p_holm_within = tc$p_holm,
               sig_original = to$p_holm < .05, sig_within = tc$p_holm < .05,
               sign_flip = sign(to$mean) != sign(tc$mean))
}))
write.csv(summ, "lpm_within_trial_summary.csv", row.names = FALSE)

cat("\nagreement between original and within-trial mean coefficients:\n")
for (v in names(orig)) {
    s <- summ[summ$variant == v & is.finite(summ$mean_within), ]
    cat(sprintf("  %-8s n=%d  Pearson r=%.3f  Spearman rho=%.3f\n", v, nrow(s),
                cor(s$mean_original, s$mean_within), cor(s$mean_original, s$mean_within, method = "spearman")))
}

cl <- read.csv("conditional_logit_results.csv")
cl <- cl[match(PRED, cl$col), ]
mu1 <- colMeans(co1$partial, na.rm = TRUE); mu0 <- colMeans(orig$partial, na.rm = TRUE)
cat(sprintf("\nconditional logit vs partial: original r=%.3f rho=%.3f | within-trial r=%.3f rho=%.3f\n",
            cor(cl$clogit_coef, mu0), cor(cl$clogit_coef, mu0, method = "spearman"),
            cor(cl$clogit_coef, mu1), cor(cl$clogit_coef, mu1, method = "spearman")))

# ---- 4. Figure S6 ------------------------------------------------------------
pdf("within_trial_vs_original_scatter.pdf", width = 9, height = 8.6)
par(mfrow = c(2, 2), mar = c(4.2, 4.4, 3.2, 1), mgp = c(2.4, 0.6, 0), las = 1, cex.axis = .85)
rr_lab <- function(x, y) {   # "r = .., rho = .." with a real Greek rho (plotmath)
    as.expression(bquote(italic(r) == .(sprintf("%.2f", cor(x, y))) * "," ~~ rho == .(sprintf("%.2f", cor(x, y, method = "spearman")))))
}
sc <- function(x, y, title, xlab, ylab, cols) {
    plot(x, y, type = "n", xlab = xlab, ylab = ylab, main = "")
    title(main = title, line = 1.6, cex.main = .95, font.main = 2)
    abline(h = 0, v = 0, lty = 2, col = "grey60")
    abline(lm(y ~ x), col = "grey75")
    points(x, y, pch = 21, bg = cols, col = "white", cex = 1.4, lwd = .5)
    legend("topleft", bty = "n", cex = .85, legend = rr_lab(x, y))
}
for (v in c("zero", "marginal", "partial")) {
    x <- colMeans(orig[[v]], na.rm = TRUE); y <- colMeans(co1[[v]], na.rm = TRUE); ok <- is.finite(x) & is.finite(y)
    sc(x[ok], y[ok], c(zero = "A  Zero-order", marginal = "B  Marginal over visual", partial = "C  Partial")[v],
       "Original mean coefficient", "Within-trial mean coefficient", catcol_dark[PCAT[ok]])
}
x <- cl$clogit_coef; y <- colMeans(co1$partial)
sc(x, y, "D  Conditional logit vs. within-trial partial",
   "Pooled conditional logit coefficient", "Within-trial partial mean coefficient", catcol_dark[PCAT])
mtext(as.expression(bquote("(original partial: " * italic(r) == .(sprintf("%.2f", cor(x, mu0))) * "," ~~
                           rho == .(sprintf("%.2f", cor(x, mu0, method = "spearman"))) * ")")),
      side = 3, line = 0.25, cex = .75)
legend("bottomright", legend = catnames, pt.bg = catcol_dark, pch = 21, col = "white", bty = "n", cex = .8)
dev.off()
cat("\nsaved within_trial_vs_original_scatter.pdf\n")
