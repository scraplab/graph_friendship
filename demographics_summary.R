# ===========================================================================
# demographics_summary.R -- sample demographics reported in the Methods
# (Participants) for the main and replication samples
#
# One row per participant is taken from the per-trial task data, and the
# platform's response options are collapsed into the categories reported in
# the paper (e.g., the Asian subgroups into "Asian"; Master's, doctorate, and
# professional degrees into "graduate degrees"). "0" codes a declined /
# unanswered item.
#
# Inputs: net_data.csv (main sample), replication_net_data.csv (replication)
# ===========================================================================
# setwd("PATH/TO/graph_friendship")  # uncomment and edit to point at this repo, or run from this directory

ASIAN <- c("Asian Indian", "Chinese", "Filipino", "Japanese", "Korean", "Other Asian", "South Asian", "Vietnamese")

collapse <- function(d) {
    s <- function(x) { x <- as.character(x); x[is.na(x) | x == ""] <- "0"; x }
    gender <- s(d$gender); race <- s(d$race); eth <- s(d$ethnicity)
    nat <- s(d$nationality); edu <- s(d$education)
    list(
        gender = table(factor(ifelse(gender == "Woman", "women",
                              ifelse(gender == "Man", "men",
                              ifelse(gender == "0", "declined", "other gender options"))),
                              levels = c("women", "men", "declined", "other gender options"))),
        race = table(factor(ifelse(race == "White", "White",
                            ifelse(race == "0", "declined",
                            ifelse(race == "Black or African American", "Black",
                            ifelse(race %in% ASIAN, "Asian",
                            ifelse(race == "Multiracial", "multiracial", "other race options"))))),
                            levels = c("White", "declined", "Black", "Asian", "multiracial", "other race options"))),
        ethnicity = table(factor(ifelse(eth == "0", "declined", eth),
                                 levels = c("Not Hispanic or Latino", "declined", "Hispanic or Latino"))),
        nationality = table(factor(ifelse(nat == "USA", "US American", ifelse(nat == "0", "declined", "other nationality")),
                                   levels = c("US American", "other nationality", "declined"))),
        # matched on word stems: some responses carry a mis-encoded apostrophe
        education = table(factor(
            ifelse(grepl("^Master|^Doctorate|^Professional", edu), "graduate degree",
            ifelse(grepl("^Bachelor", edu), "bachelor's degree",
            ifelse(grepl("^Associate", edu), "associate's degree",
            ifelse(edu == "Some college", "some college",
            ifelse(edu == "High school graduate", "high school graduate",
            ifelse(edu %in% c("High school no degree", "None", "Elementary"), "some high school or less",
            ifelse(edu == "0", "declined", "UNMAPPED"))))))),
            levels = c("graduate degree", "bachelor's degree", "associate's degree", "some college",
                       "high school graduate", "some high school or less", "declined", "UNMAPPED")))
    )
}

for (f in c("net_data.csv", "replication_net_data.csv")) {
    d <- read.csv(f, stringsAsFactors = FALSE)
    d <- d[!duplicated(d$sid), ]
    cat(sprintf("\n===== %s: N = %d =====\n", f, nrow(d)))
    cat(sprintf("age: mean = %.2f, SD = %.2f, range = %g-%g\n", mean(d$age), sd(d$age), min(d$age), max(d$age)))
    for (tab in collapse(d)) print(tab[tab > 0 | names(tab) != "UNMAPPED"])
}
