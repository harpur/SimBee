#!/usr/bin/env Rscript
# Pilot of the version 6 switches (reinfestation within yards, swarm brood break).
#   Rscript pilot_v6.R [nReps=10] [outFile=results_v6/pilot_v6.csv] [cores=4]
# Reference design otherwise: h2 0.2, polygenic, swarm first-winter survival 0.3, independent
# winters, 30 years, 128 csd alleles.
args <- commandArgs(trailingOnly = TRUE)
nReps <- if (length(args) >= 1) as.integer(args[1]) else 10L
outF  <- if (length(args) >= 2) args[2] else "results_v6/pilot_v6.csv"
cores <- if (length(args) >= 3) as.integer(args[3]) else 4L
here <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))),
                 error = function(e) ".")
source(file.path(here, "R", "model.R")); source(file.path(here, "R", "grid.R"))
dir.create(dirname(outF), showWarnings = FALSE, recursive = TRUE)
settings <- list(
  none      = list(),
  oneYard   = list(yardSize = Inf, driftMax = 0.5, bombShare = 0.5),
  yards10   = list(yardSize = 10,  driftMax = 0.5, bombShare = 0.5),
  spaced    = list(yardSize = 1,   driftMax = 0.5, bombShare = 0.5),
  broodBreak = list(swarmMiteCut = 0.5, parentMiteCut = 0.3))
settingsAll <- settings
only <- Sys.getenv("PILOT_SETTINGS"); if (nzchar(only)) settings <- settings[strsplit(only, ",")[[1]]]
design <- expand.grid(rep = seq_len(nReps), N = c(50, 250, 1000), setting = names(settings), stringsAsFactors = FALSE)
one <- function(i) {
  d <- design[i, ]
  P <- modifyList(fixedParams, c(list(h2 = 0.2, N = d$N, m = 0, swarmSurv = 0.3, sdYear = 0, nCsdAlleles = 128,
                                      freqRange = c(0.05, 0.95), seed = 900000L + 1000L * match(d$setting, names(settingsAll)) + 10L * match(d$N, c(50, 250, 1000)) + d$rep), settings[[d$setting]]))
  r <- runReplicate(P)
  y <- r$yearly
  cbind(d, r$summary[, c("extinct", "extinctYear", "reachedBy20", "survExpectedY20", "pHomBroodY20", "neCsdQueensY20",
                         "nCsdQueensY20", "r2GMitesY20", "minSpring", "seconds")],
        meanMitesY1 = y$meanMites[1], meanMitesOwnY1 = y$meanMitesOwn[1], meanDriftY1 = y$meanDrift[1],
        meanBombY1 = y$meanBomb[1], survRealizedY1 = y$survRealized[1], r2GMitesY1 = y$r2GMites[1],
        reinfestShift = if (is.null(r$calibration$reinfestShift)) 0 else r$calibration$reinfestShift,
        survRealizedY20 = if (nrow(y) >= 20) y$survRealized[20] else NA)
}
res <- parallel::mclapply(seq_len(nrow(design)), function(i) tryCatch(one(i), error = function(e) {message(e); NULL}),
                          mc.cores = cores, mc.preschedule = FALSE)
res <- do.call(rbind, res)
write.csv(res, outF, row.names = FALSE)
cat("wrote", nrow(res), "runs to", outF, "\n")
