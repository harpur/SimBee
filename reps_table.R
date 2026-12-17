#!/usr/bin/env Rscript
# One row per replicate: the scenario's grid columns plus the replicate's summary.
#   Rscript reps_table.R resultsDir   -> resultsDir/reps_by_scenario.csv
args <- commandArgs(TRUE); dir <- args[1]
here <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))),
                 error = function(e) ".")
source(file.path(here, "R", "grid.R")); GRID <- makeGrid()
files <- sort(list.files(dir, pattern = "^scenario_\\d+\\.rds$", full.names = TRUE))
rows <- lapply(files, function(f) {
  x <- readRDS(f); sc <- GRID[GRID$scenario == x$scenario$scenario, ]; rownames(sc) <- NULL
  S <- do.call(rbind, lapply(names(x$reps), function(k) cbind(rep = as.integer(k), x$reps[[k]]$summary)))
  cbind(sc[rep(1, nrow(S)), ], S)
})
D <- do.call(rbind, rows)
write.csv(D, file.path(dir, "reps_by_scenario.csv"), row.names = FALSE)
cat("wrote", nrow(D), "replicates from", length(files), "scenarios\n")
