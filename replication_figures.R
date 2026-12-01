# ===========================================================================
# replication_figures.R -- Figures S2-S4 (preregistered replication, RQ1/RQ2)
#
# Loads replication_viz_cache.Rdata (built once by replication_viz_cache.R),
# so this script itself is fast and safe to iterate on -- no per-subject
# recomputation or PCA refitting happens here, just plotting.
#
#   Figure S2  replication_profile_scatter.pdf        (RQ1) original vs.
#              replication mean coefficient per predictor, one panel per
#              linear-probability-model variant
#   Figure S3  replication_congruence_scatter.pdf     (RQ2) original vs.
#              replication PCA loadings, with Tucker's congruence
#   Figure S4  replication_reconstruction_scatter.pdf (RQ2) model-implied
#              vs. replication correlations (reconstruction), and original
#              vs. replication correlations (noise ceiling)
#
# Color convention identical to analyze_nets.R / conditional_logit_
# robustness.R: catcol_dark for zero-order, catcol_light for marginal-
# over-visual and unique/partial.
# ===========================================================================

load("replication_viz_cache.Rdata")

catcol_dark  <- c("#2CA02C", "#FF7F0E", "#9467BD", "#1F77B4")
catcol_light <- c("#98DF8A", "#FFBB78", "#C5B0D5", "#AEC7E8")

# ===========================================================================
# Figure S2 (RQ1) -- original vs. replication per-predictor coefficient
# MEANS, one scatterplot per variant, with Pearson r and Spearman rho.
# ===========================================================================
pdf("replication_profile_scatter.pdf", width = 12, height = 4.2)
par(mfrow = c(1, 3), mar = c(4.5, 4.5, 3, 1))

plot_profile <- function(orig_mat, repl_mat, title, colvec) {
    keep <- !is.na(colSums(orig_mat)) & !is.na(colSums(repl_mat))
    ox <- colMeans(orig_mat[, keep, drop = FALSE])
    ry <- colMeans(repl_mat[, keep, drop = FALSE])
    r <- cor(ox, ry)
    lim <- c(-1, 1) * max(abs(c(ox, ry)))
    plot(ox, ry, pch = 19, col = colvec[keep], xlim = lim, ylim = lim,
         xlab = "Original sample (N=8,614)", ylab = "Replication sample (N=347)",
         main = title, bty = "l")
    abline(0, 1, lty = 2, col = "grey60")
    abline(h = 0, v = 0, lty = 3, col = "grey85")
    rho <- cor(ox, ry, method = "spearman")
    legend("topleft", bty = "n", cex = 1.0,
           legend = as.expression(bquote(italic(r) == .(sprintf("%.3f", r)) * "," ~~ rho == .(sprintf("%.3f", rho)) ~~
                                         .(sprintf("(n=%d predictors)", sum(keep))))))
}

plot_profile(orig$zcoef, repl$zcoef, "Zero-order", catcol_dark[catidx])
plot_profile(orig$mcoef, repl$mcoef, "Marginal-over-visual", catcol_light[catidx])
plot_profile(orig$ucoef, repl$ucoef, "Unique / partial", catcol_light[catidx])
dev.off()

# ===========================================================================
# Figure S3 (RQ2b) -- original vs. replication loading per predictor, one
# panel per component, with Tucker's congruence annotated (replication
# solution aligned in component order/sign to the original by
# replication_viz_cache.R).
# ===========================================================================
pdf("replication_congruence_scatter.pdf", width = 9, height = 4.5)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
for (comp in 1:2) {
    plot(orig_load[, comp], repl_load[, comp], pch = 19, col = catcol_dark[catidx_substantive],
         xlim = c(-1, 1), ylim = c(-1, 1), xlab = "Original loading", ylab = "Replication loading (aligned)",
         main = sprintf("Component %d", comp), bty = "l")
    abline(0, 1, lty = 2, col = "grey60")
    abline(h = 0, v = 0, lty = 3, col = "grey85")
    legend("topleft", legend = sprintf("Tucker's congruence = %.4f", cong[comp]), bty = "n", cex = 0.95)
}
dev.off()

# ===========================================================================
# Figure S4 (RQ2a) -- model-implied vs. replication-empirical correlation
# (the reconstruction test), and original-empirical vs. replication-
# empirical correlation (the noise ceiling), lower-triangle predictor pairs.
# ===========================================================================
pdf("replication_reconstruction_scatter.pdf", width = 9, height = 4.5)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
repl_lower <- repl_cor[lower.tri(repl_cor)]
model_lower <- full_lambda_lambda_t[lower.tri(full_lambda_lambda_t)]
orig_lower <- orig_cor[lower.tri(orig_cor)]

plot(model_lower, repl_lower, pch = 19, col = "#1F77B880", cex = 0.6,
     xlab = "Model-implied correlation (original loadings)", ylab = "Replication empirical correlation",
     main = "(a) Reconstruction", bty = "l")
abline(0, 1, lty = 2, col = "grey60")
legend("topleft", legend = sprintf("r = %.4f", recon_r), bty = "n", cex = 1.0)

plot(orig_lower, repl_lower, pch = 19, col = "#2CA02C80", cex = 0.6,
     xlab = "Original empirical correlation", ylab = "Replication empirical correlation",
     main = "(b) Noise ceiling", bty = "l")
abline(0, 1, lty = 2, col = "grey60")
legend("topleft", legend = sprintf("r = %.4f  (ratio a/b = %.4f)", noise_ceil_r, ratio), bty = "n", cex = 1.0)
dev.off()

cat("wrote replication_profile_scatter.pdf, replication_congruence_scatter.pdf, replication_reconstruction_scatter.pdf\n")
