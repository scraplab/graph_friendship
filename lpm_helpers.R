# ===========================================================================
# lpm_helpers.R -- shared helpers for lpm_within_trial.R and lpm_summary_stats.R
#
#  * predictor registry: the same 32 linear-model predictors, display names,
#    and categories as analyze_nets.R, in the same column order as the
#    per-participant coefficient matrices it saves (coefficients.Rdata /
#    mcoef.Rdata)
#  * load_lpm_data(): reads alldata.csv with data.table, z-scores exactly as
#    analyze_nets.R does, and optionally centres every predictor within trial
#    (sid x trial) before z-scoring -- i.e., trial fixed effects, the linear
#    analogue of a conditional logit
#  * lpm_coefs(): per-participant zero-order / marginal-over-visual / partial
#    coefficients, numerically identical to the lm() loops in analyze_nets.R
#    but vectorised (simple slopes, Frisch-Waugh residualising for the
#    marginal variant, lm.fit for the partial variant)
#  * test_coefs(): one-sample t tests against zero, Holm-corrected
# ===========================================================================
suppressMessages(library(data.table))

predictor_registry <- data.frame(
    col = c("degree","closeness","betweenness","eigenvector","samecom","edgbet",
            "chgmod","chgast","chapl","udists","chub","chuc","chue",
            "mutfr","clust","chuclust","constr","chuconstr",
            "vdist","ecc","chuecc","vecc","dhom","structsim",
            "esize","chuesize","aa","katz","srcos","comsize",
            "chgcent","chgvar"),
    name = c("Target degree","Target closeness","Target betweenness","Target eigenvector",
             "Same community","Edge betweenness",
             "Change modularity","Change assortativity","Change average path length",
             "Target distance","Change own betweenness","Change own closeness","Change own eigenvector",
             "Mutual friends","Target clustering coefficient",
             "Change own clustering coefficient","Target Burt's constraint",
             "Change own Burt's constraint",
             "Visual distance","Target eccentricity","Change own eccentricity",
             "Target visual eccentricity","Degree homophily",
             "Structural similarity","Target effective size",
             "Change own effective size","Adamic-Adar","Katz index",
             "Successor representation similarity","Target community size",
             "Change centralization","Change degree variance"),
    stringsAsFactors = FALSE)
cat_map <- list(
    Target  = c("degree","closeness","betweenness","eigenvector","clust","constr","ecc","vecc","esize","comsize"),
    Dyad    = c("samecom","edgbet","udists","mutfr","vdist","dhom","structsim","aa","katz","srcos"),
    Network = c("chgmod","chgast","chapl","chgcent","chgvar"),
    Self    = c("chub","chuc","chue","chuclust","chuconstr","chuecc","chuesize"))
predictor_registry$cat <- sapply(predictor_registry$col, function(x)
    names(cat_map)[sapply(cat_map, function(v) x %in% v)])
predictor_registry$visual <- predictor_registry$col %in% c("vdist", "vecc")
catnames     <- c("Target", "Dyad", "Network", "Self")
catcol_dark  <- c("#2CA02C", "#FF7F0E", "#9467BD", "#1F77B4")
catcol_light <- c("#98DF8A", "#FFBB78", "#C5B0D5", "#AEC7E8")
PRED  <- predictor_registry$col
PNAME <- predictor_registry$name
PCAT  <- match(predictor_registry$cat, catnames)
VIS   <- predictor_registry$visual

# columns analyze_nets.R z-scores (samecom, binary, is left unscaled)
ZCOLS <- setdiff(PRED, "samecom")

load_lpm_data <- function(center = FALSE, path = "alldata.csv") {
    cols <- c("rid", "sid", "trial", "binres", PRED)
    dt <- fread(path, select = cols, showProgress = FALSE)
    # integer columns (degree, distance, mutual friends, ...) must be double
    # before any grouped (by =) assignment, or data.table truncates the
    # centred values back to integer
    dt[, (PRED) := lapply(.SD, as.numeric), .SDcols = PRED]
    if (center) {
        dt[, (PRED) := lapply(.SD, function(v) v - mean(v)), by = .(sid, trial), .SDcols = PRED]
    }
    # z-score (after centring, if requested): per within-trial SD when centred
    dt[, (ZCOLS) := lapply(.SD, function(v) (v - mean(v)) / sd(v)), .SDcols = ZCOLS]
    dt
}

lpm_coefs <- function(dt, feats, covars, partial_feats = feats, verbose = TRUE) {
    uid  <- unique(dt$sid)
    rows <- split(seq_len(nrow(dt)), factor(dt$sid, levels = uid))
    X_all <- as.matrix(dt[, ..feats]); y_all <- dt$binres
    C_all <- as.matrix(dt[, ..covars])
    P_idx <- match(partial_feats, feats)
    ns <- length(uid); nf <- length(feats)
    zc <- mc <- uc <- matrix(NA_real_, ns, nf, dimnames = list(uid, feats))
    is_cov <- feats %in% covars
    t0 <- Sys.time()
    for (i in seq_len(ns)) {
        r <- rows[[i]]; X <- X_all[r, , drop = FALSE]; y <- y_all[r]
        # zero-order (simple regression slope)
        xc <- sweep(X, 2, colMeans(X)); yc <- y - mean(y)
        den <- colSums(xc^2)
        zc[i, ] <- ifelse(den > 1e-12, colSums(xc * yc) / den, NA)
        # marginal over covariates (Frisch-Waugh)
        Q <- qr.Q(qr(cbind(1, C_all[r, , drop = FALSE])))
        RX <- X - Q %*% crossprod(Q, X); ry <- y - Q %*% crossprod(Q, y)
        den <- colSums(RX^2)
        m <- ifelse(den > 1e-10, colSums(RX * as.vector(ry)) / den, NA)
        m[is_cov] <- NA
        mc[i, ] <- m
        # partial
        fit <- lm.fit(cbind(1, X[, P_idx, drop = FALSE]), y)
        uc[i, P_idx] <- fit$coefficients[-1]
        if (verbose && i %% 2000 == 0) cat(sprintf("  %d/%d  %.1f s\n", i, ns, as.numeric(Sys.time() - t0, units = "secs")))
    }
    list(zero = zc, marginal = mc, partial = uc)
}

test_coefs <- function(mat) {
    res <- t(apply(mat, 2, function(x) {
        x <- x[is.finite(x)]
        if (length(x) < 3) return(c(NA, NA, NA, NA))
        tt <- t.test(x); c(mean(x), tt$statistic, tt$p.value, length(x))
    }))
    colnames(res) <- c("mean", "t", "p", "n")
    res <- as.data.frame(res); res$p_holm <- p.adjust(res$p, "holm")
    res
}
