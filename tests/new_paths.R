source("R/model.R"); source("R/grid.R")
cfgs <- list(csd128 = list(N = 50, m = 0.05, nCsdAlleles = 128, swarmSurv = 0.5),
             rare = list(N = 100, m = 0, freqRange = freqRanges$rare, swarmSurv = 0.5),
             cull = list(N = 100, m = 0.1, cull = TRUE, swarmSurv = 0.3, sdYear = 0.5),
             oligo = list(N = 100, m = 0, arch = "oligogenic", rQW = -0.5, swarmSurv = 0.5))
for (k in names(cfgs)) {
  r <- runReplicate(modifyList(fixedParams, modifyList(cfgs[[k]], list(years = 30, seed = 3))))
  y <- r$yearly; l <- y[nrow(y), ]
  cat(sprintf("%-7s yr1: surv=%.3f sdG=%.3f csd=%d fav=%.3f | last yr %d: n=%d surv=%.3f F=%.3f csd=%d hom=%.3f fav=%.3f extinct=%s minSpring=%s %.0fs\n",
      k, y$survExpected[1], y$sdG[1], y$nCsdQueens[1], y$meanFavFreq[1], l$year, l$nColonies, l$survExpected, l$Fpop,
      l$nCsdQueens, l$pHomBrood, l$meanFavFreq, r$summary$extinct, r$summary$minSpring, r$summary$seconds))
}
