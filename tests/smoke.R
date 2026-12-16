source("R/model.R")
for (cfg in list(list(N=100, m=0.1, cull=FALSE), list(N=100, m=0.1, cull=TRUE), list(N=25, m=0, cull=FALSE))) {
  r <- runReplicate(modifyList(cfg, list(years = 20, seed = 5)))
  cat("\n==", paste(names(cfg), cfg, collapse = " "), "==\n")
  print(r$yearly[, c("year","nSpring","nCulled","nSwarmed","nAfterswarms","nSuperseded","nEscaped","nColonies","meanStrength","meanMites","survRealized","survExpected","meanQueenAge","Fpop","nCsdQueens","pHomBrood","pColoniesDiploidMales")], digits = 3)
  print(r$summary[, c("reachedTarget","yearTarget","extinct","survExpectedFinal","minColonies","seconds")])
}
