# ===========================================================================
# exclusion_counts.R -- participant counts and exclusions reported in the
# Methods (Participants), for the main and replication samples
#
# Applies the same filters as preprocess_main.R / preprocess_replication.R,
# sequentially, and counts participants at each step. Participants without a
# post-task survey did not complete the study and are not counted as
# exclusions; tester sessions are dropped from all counts.
#
# Inputs: the platform exports read by the two preprocessing scripts (not
# shared -- see those scripts), one directory per sample.
# ===========================================================================
MAIN_DIR        <- "main_exports"         # net_results.csv, posttest.csv, demographics.csv (September 4, 2026)
REPLICATION_DIR <- "replication_exports"  # the same three exports (November 7, 2026) + net_results2.csv
                                          # (= the main sample's net_results.csv)

count_exclusions <- function(dir, label, replication = FALSE) {
    net  <- read.csv(file.path(dir, "net_results.csv"), header = TRUE)
    post <- read.csv(file.path(dir, "posttest.csv"), header = FALSE)
    demo <- read.csv(file.path(dir, "demographics.csv"), header = FALSE)
    colnames(net) <- paste0("V", 1:7)
    net <- net[net$V6 == 1, ]                  # first session only
    net <- net[net$V7 != "NULL", ]             # self node recorded
    if (replication) {                         # anyone already in the main sample's export
        n2 <- read.csv(file.path(dir, "net_results2.csv"))
        net <- net[!(net$V1 %in% unique(n2$id)), ]
    }
    ids <- unique(net$V1)
    pn <- post[post$V2 == "net", ]             # this study's post-task survey
    p  <- pn[pn$V7 == 0 & pn$V1 %in% ids, ]    # non-tester completers
    n0 <- length(unique(p$V1))
    p1 <- p[(p$V3 == 1) & (p$V4 == 0), ];  n1 <- length(unique(p1$V1))   # not taken before
    p2 <- p1[p1$V5 == 0, ];                n2 <- length(unique(p2$V1))   # no technical issues
    demo <- unique(demo); demo <- demo[!duplicated(demo$V1), ]; rownames(demo) <- demo$V1
    age <- suppressWarnings(as.numeric(demo[as.character(unique(p2$V1)), 2]))
    bad <- is.na(age) | age < 18 | age >= 100  # invalid age
    cat(sprintf("\n===== %s =====\n", label))
    cat("completers (non-tester sessions with a post-task survey):", n0, "\n")
    cat("excluded, sequentially: taken before", n0 - n1, "| technical issues", n1 - n2,
        "| invalid age", sum(bad), "\n")
    cat(sprintf("final N = %d; exclusion rate = %.1f%%\n", sum(!bad), 100 * (n0 - sum(!bad)) / n0))
}

count_exclusions(MAIN_DIR, "Main sample")
count_exclusions(REPLICATION_DIR, "Replication sample", replication = TRUE)
