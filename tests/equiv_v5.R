# With the version 6 switches off (reinfestation, swarm brood break), the model must reproduce
# version 5 draw for draw. Optionally also compare against stored version 5 runs.
#   Rscript tests/equiv_v5.R [repoDir] [storedResultsDir]
args <- commandArgs(trailingOnly = TRUE)
here <- if (length(args) >= 1) args[1] else "."
stored <- if (length(args) >= 2) args[2] else NA
e5 <- new.env(); sys.source(file.path(here, "tests", "model_v5_reference.R"), envir = e5)
e6 <- new.env(); sys.source(file.path(here, "R", "model.R"), envir = e6)
cfgs <- list(list(N = 100, m = 0.1, swarmSurv = 0.3, seed = 5), list(N = 50, m = 0, cull = TRUE, sdYear = 0.5, seed = 7),
             list(N = 25, m = 0.25, nCsdAlleles = 128, seed = 9))
for (cfg in cfgs) {
  a <- e5$runReplicate(modifyList(cfg, list(years = 20)))
  b <- e6$runReplicate(modifyList(cfg, list(years = 20)))
  common <- intersect(names(a$yearly), names(b$yearly))
  ok <- isTRUE(all.equal(a$yearly[common], b$yearly[common]))
  cat(sprintf("N=%d m=%.2f: identical to version 5 = %s (%0.1fs)\n", cfg$N, cfg$m, ok, b$summary$seconds))
  stopifnot(ok)
}
if (!is.na(stored)) {
  source(file.path(here, "R", "grid.R")); grid <- makeGrid()
  for (sc in c(1L, 43L)) {
    row <- grid[sc, ]; f <- file.path(stored, sprintf("scenario_%04d.rds", sc))
    if (!file.exists(f)) next
    old <- readRDS(f)$reps[["1"]]
    params <- modifyList(fixedParams, as.list(row[c("arch", "rQW", "h2", "N", "m", "cull", "swarmSurv", "sdYear", "nCsdAlleles")]))
    params$freqRange <- freqRanges[[row$freq]]; params$majorDom <- isTRUE(row$dom); params$seed <- sc * 10000L + 1L
    b <- e6$runReplicate(params)
    common <- setdiff(intersect(names(old$yearly), names(b$yearly)), "seconds")
    ok <- isTRUE(all.equal(old$yearly[common], b$yearly[common]))
    cat(sprintf("scenario %d replicate 1: identical to stored run = %s\n", sc, ok))
    stopifnot(ok)
  }
}
