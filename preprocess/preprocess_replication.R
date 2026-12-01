# ===========================================================================
# preprocess_replication.R -- builds the preregistered replication sample's
# per-trial task data (net_data.csv, shared as replication_net_data.csv;
# N = 347) from the platform exports downloaded on November 7, 2026
#
# Inputs (MySocialBrain.org platform exports, read from the working directory):
#   net_results.csv   per-trial task responses
#   demographics.csv  demographic survey
#   posttest.csv      post-task survey (tester flag, "taken before", "technical
#                     issues")
# These exports cover every study hosted on the platform (and use platform
# IDs), so they are not shared; this script's output, with participants
# renumbered, is in the Zenodo deposit.
#
# Steps: keep each participant's first session and its first 30 trials; drop
# sessions with no recorded self node (data collected before April 21, 2020 --
# see Methods); keep participants with a non-tester post-task survey (i.e., who
# completed the study) who reported neither having taken the study before nor
# technical issues; attach demographics; renumber participants (sid); drop
# invalid ages (missing, < 18, or >= 100). preprocess/exclusion_counts.R
# reports the resulting counts.
# Additionally drops everyone already in the main sample's export
# (net_results2.csv = the main sample's net_results.csv).
# ===========================================================================

# load data
net <- read.csv("net_results.csv",header=T)
demo <- read.csv("demographics.csv",header=F)
post <- read.csv("posttest.csv",header=F)

ncn <- colnames(net)
colnames(net) <- paste0("V",1:7)

net <- net[net$V6 == 1,] # only people's first time
net <- net[,-6]
nt <- table(net$V1)
did <- as.numeric(names(nt[nt>30]))
for (i in did){
  net <- net[-which(net$V1==i)[-(1:30)],]
}

# remove Study 1
net <- net[net$V7 != "NULL",]


# remove study 2
n2 <- read.csv("net_results2.csv")
u2 <- unique(n2$id)
net <- net[!(net$V1 %in% u2),]

post <- post[post$V2 == "net",] # only post-test for network study
post <- post[post$V7 == 0, ] # remove tester data
post <- post[(post$V3 == 1) & (post$V4==0),] # remove people who've taken it before
post <- post[(post$V5==0),] # remove people with technical issues
post <- post[post$V1 %in% unique(net$V1),]
upid <- unique(post$V1)
sn <- length(upid)

net <- net[net$V1 %in% upid, ]
demo <- unique(demo)
demo <- demo[!duplicated(demo$V1),]
rownames(demo)<-demo$V1
dat <- cbind(net,demo[as.character(net$V1),c(2:7,9)]) # add demographic data

# renumber
dat[,1] <- match(dat[,1], upid)


colnames(dat)<-c("sid","trial","netid","response","rt","unode","age","race","ethnicity","sex","education","nationality","gender")
dat$age <- as.numeric(dat$age)

# remove invalid ages ( greater than 100, less than 18)
dat <- dat[dat$age < 100,]
dat <- dat[dat$age >= 18,]
dat <- dat[!is.na(dat$age),]

dat$gender[dat$gender == "NULL"] <- "0"

write.csv(dat,"net_data.csv",row.names = F)
