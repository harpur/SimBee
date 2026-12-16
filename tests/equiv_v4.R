# With the version 5 switches off, the model must reproduce version 4 draw for draw.
args <- commandArgs(trailingOnly = TRUE)
here <- if (length(args)) args[1] else "."
cfgs <- list(list(N = 100, m = 0.1, cull = FALSE, seed = 5), list(N = 50, m = 0, cull = TRUE, seed = 7),
             list(N = 25, m = 0.25, cull = FALSE, seed = 9))
e4 <- new.env(); sys.source(file.path(here, "tests", "model_v4_reference.R"), envir = e4)
e5 <- new.env(); sys.source(file.path(here, "R", "model.R"), envir = e5)
for (cfg in cfgs) {
  a <- e4$runReplicate(modifyList(cfg, list(years = 20)))
  b <- e5$runReplicate(modifyList(cfg, list(years = 20)))
  common <- intersect(names(a$yearly), names(b$yearly))
  ok <- isTRUE(all.equal(a$yearly[common], b$yearly[common]))
  cat(sprintf("N=%d m=%.2f cull=%s: identical=%s (survFinal %.4f vs %.4f, %0.1fs)\n", cfg$N, cfg$m, cfg$cull, ok,
              a$summary$survExpectedFinal, b$summary$survExpectedFinal, b$summary$seconds))
  stopifnot(ok)
}
r <- e5$runReplicate(list(N = 250, m = 0, years = 30, swarmSurv = 0.3, sdYear = 0.5, seed = 11))
print(r$yearly[, c("year","nSpring","nColonies","nFounders","nDiedFounder","survEstablished","survFounders","survExpected","yearEff","Fpop","nCsdQueens","pHomBrood")], digits = 3)
print(r$summary[, c("extinct","extinctYear","reachedBy20","survExpectedY20","minSpring","yearMinSpring","seconds")])
