#!/usr/bin/env Rscript
# Run all replicates of one scenario.
#   Rscript run_scenario.R <scenario> [nReps] [outDir]
# or on SLURM: scenario is taken from SLURM_ARRAY_TASK_ID when not given.
# Writes <outDir>/scenario_<id>.rds and skips replicates already on disk
# (safe to resubmit after a timeout).

args <- commandArgs(trailingOnly = TRUE)
here <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))),
                 error = function(e) ".")
source(file.path(here, "R", "model.R"))
source(file.path(here, "R", "grid.R"))

sc    <- if (length(args) >= 1) as.integer(args[1]) else as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
nReps <- if (length(args) >= 2) as.integer(args[2]) else 50L
out   <- if (length(args) >= 3) args[3] else "results"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

grid <- makeGrid()
stopifnot(!is.na(sc), sc >= 1, sc <= nrow(grid))
row <- grid[sc, ]
file <- file.path(out, sprintf("scenario_%04d.rds", sc))
res <- if (file.exists(file)) readRDS(file) else list(scenario = row, reps = list())

params <- modifyList(fixedParams, as.list(row[c("arch", "rQW", "h2", "N", "m", "cull", "swarmSurv", "sdYear", "nCsdAlleles")]))
params$freqRange <- freqRanges[[row$freq]]
params$majorDom <- isTRUE(row$dom)
# version 6 columns (absent from grids written before version 6)
for (k in c("yardSize", "driftMax", "bombShare", "swarmMiteCut", "parentMiteCut"))
  if (!is.null(row[[k]])) params[[k]] <- row[[k]]
# optional overrides, e.g. BEESIM_OVERRIDES="feralMode=static,years=25"
ov <- Sys.getenv("BEESIM_OVERRIDES")
if (nzchar(ov)) for (kv in strsplit(strsplit(ov, ",")[[1]], "=")) {
  val <- type.convert(kv[2], as.is = TRUE)
  params[[kv[1]]] <- val
  res$overrides[[kv[1]]] <- val
}
for (rep in seq_len(nReps)) {
  if (!is.null(res$reps[[as.character(rep)]])) next
  params$seed <- sc * 10000L + rep
  r <- runReplicate(params)
  # keep everything needed downstream; drop the large params copy
  res$reps[[as.character(rep)]] <- list(yearly = r$yearly, summary = r$summary,
                                        qtl = r$qtl, qtlTraj = r$qtlTraj)
  res$calibration <- r$calibration
  saveRDS(res, file)
  cat(sprintf("scenario %d rep %d done in %.1fs (block %s, N=%d, m=%.2f, h2=%.1f, swarmSurv=%.1f, sdYear=%.1f, cull=%s, %s, r=%.1f, csd=%d, %s)\n",
              sc, rep, r$summary$seconds, row$block, row$N, row$m, row$h2, row$swarmSurv, row$sdYear, row$cull,
              row$arch, row$rQW, as.integer(row$nCsdAlleles), row$freq))
}
