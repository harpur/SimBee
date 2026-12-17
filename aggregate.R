#!/usr/bin/env Rscript
# Combine scenario_*.rds files into scenario-level tables.
#   Rscript aggregate.R [resultsDir]
# Writes into resultsDir:
#   summary_by_scenario.csv  year-20 (or last-year) outcomes: mean and SD across replicates,
#                            probabilities with Wilson 95% intervals
#   yearly_by_scenario.csv   mean and SD of every yearly metric across replicates still alive
#   qtl_fate.csv             QTL fixed / lost / segregating at the end, by effect size

args <- commandArgs(trailingOnly = TRUE)
dir <- if (length(args)) args[1] else "results"
here <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))),
                 error = function(e) ".")
source(file.path(here, "R", "grid.R")); GRID <- makeGrid()
files <- sort(list.files(dir, pattern = "^scenario_\\d+\\.rds$", full.names = TRUE))
stopifnot(length(files) > 0)

wilson <- function(x, n, z = 1.96) {
  p <- x / n; d <- 1 + z^2 / n
  c1 <- (p + z^2 / (2 * n)) / d; h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  pmin(1, pmax(0, c(c1 - h, c1 + h)))
}
msd <- function(x, name) {
  x <- x[is.finite(x)]
  setNames(data.frame(if (length(x)) mean(x) else NA, if (length(x) > 1) sd(x) else NA),
           paste0(name, c("_mean", "_sd")))
}

endVars <- c(survExpected = "survExpectedFinal", survRealized = "survRealizedFinal",
             survExpectedAll = "survExpectedAllFinal", survMitesRealized = "survMitesRealizedFinal",
             totalDiedDM = "totalDiedDM", yearTargetAll = "yearTargetAll",
             shareDeathsDM = "shareDeathsDM", diedDMperHive = "diedDMperHive",
             totalKilledCutoff = "totalKilledCutoff",
             meanMites = "meanMitesFinal", nColonies = "nColoniesFinal", pHivesFull = "pHivesFullFinal",
             minColonies = "minColonies", minSpringShare = "minSpringShare", Fpop = "FpopFinal", Find = "FindFinal",
             nCsdQueens = "nCsdQueensFinal", nCsdPool = "nCsdPoolFinal",
             pHomBrood = "pHomBroodFinal", pColoniesDiploidMales = "pColoniesDiploidMalesFinal",
             pColoniesDM5 = "pColoniesDM5Final",
             meanQueenAge = "meanQueenAgeFinal", meanFavFreq = "meanFavFreqFinal",
             propQtlFixed = "propQtlFixed", propQtlLost = "propQtlLost",
             totalCulled = "totalCulled", totalEscaped = "totalEscaped", yearTarget = "yearTarget",
             survExpectedY20 = "survExpectedY20", FpopY20 = "FpopY20", nCsdQueensY20 = "nCsdQueensY20",
             pHomBroodY20 = "pHomBroodY20", nColoniesY20 = "nColoniesY20",
             minSpring = "minSpring", yearMinSpring = "yearMinSpring", totalDiedFounder = "totalDiedFounder",
             neCsdQueensY20 = "neCsdQueensY20", neCsdPoolY20 = "neCsdPoolY20", r2GMitesY20 = "r2GMitesY20")
yrVars <- c("nSpring", "nCulled", "nSwarmed", "nAfterswarms", "nSuperseded", "nEscaped",
            "nColonies", "pHivesFull", "meanStrength", "meanMites", "medianMites", "pUnder1",
            "survRealized", "survExpected", "meanQueenAge", "meanG", "sdG", "meanFavFreq",
            "nQtlFixed", "nQtlLost", "Fpop", "Find", "nCsdQueens", "nCsdPool", "pHomBrood",
            "pColoniesDiploidMales", "pColoniesDM5", "survExpectedAll", "survMitesRealized", "nDiedDM",
            "nKilledCutoff", "nFounders", "nDiedFounder", "survEstablished", "survFounders",
            "neCsdQueens", "neCsdPool", "meanMitesOwn", "meanDrift", "meanBomb", "nCollapsing", "r2GMites")

summ <- list(); yearly <- list(); fate <- list()
for (f in files) {
  r <- readRDS(f)
  # scenario description from the grid (files written before a grid column was added lack it)
  sc <- GRID[GRID$scenario == r$scenario$scenario, ]; rownames(sc) <- NULL
  S <- do.call(rbind, lapply(r$reps, `[[`, "summary"))
  n <- nrow(S); alive <- !S$extinct
  # lowest number of colonies alive in spring (after year 1), as a share of hives
  S$minSpringShare <- vapply(r$reps, function(x) {
    ns <- x$yearly$nSpring[-1]; if (length(ns)) min(ns) / sc$N else NA_real_ }, numeric(1))
  # share of the final winter's deaths caused by diploid males (0 when that death is off)
  S$shareDeathsDM <- vapply(r$reps, function(x) {
    l <- x$yearly[nrow(x$yearly), ]; d <- l$nDied
    if (is.null(l$nDiedDM) || d == 0) NA_real_ else l$nDiedDM / d }, numeric(1))
  S$diedDMperHive <- if (is.null(S$totalDiedDM)) NA_real_ else S$totalDiedDM / sc$N
  reach <- sum(S$reachedTarget); ext <- sum(S$extinct)
  reachAll <- if (is.null(S$reachedTargetAll)) NA else sum(S$reachedTargetAll)
  o <- data.frame(sc, nReps = n, dmDeath = isTRUE(r$overrides$dmDeath),
                  pReachTarget = reach / n, pReachLo = wilson(reach, n)[1], pReachHi = wilson(reach, n)[2],
                  pExtinct = ext / n, pExtinctLo = wilson(ext, n)[1], pExtinctHi = wilson(ext, n)[2],
                  extinctYear_median = if (ext) median(S$extinctYear, na.rm = TRUE) else NA,
                  pReachTargetAll = reachAll / n,
                  pReachAllLo = if (is.na(reachAll)) NA else wilson(reachAll, n)[1],
                  pReachAllHi = if (is.na(reachAll)) NA else wilson(reachAll, n)[2])
  # end-of-run outcomes among programs still alive at year 20
  for (v in names(endVars)) {
    x <- S[[endVars[v]]]
    # lowest spring count is reported over every run (extinct ones included)
    if (!v %in% c("yearTarget", "yearTargetAll", "minSpring", "yearMinSpring")) x <- x[alive]
    o <- cbind(o, msd(x, v))
  }
  # apiaries whose average diploid-male brood is above 5% at year 20 (share of those alive)
  over <- sum(S$pHomBroodFinal[alive] > 0.05); na <- sum(alive)
  o$pApiaryOver5 <- if (na) over / na else NA
  ci <- if (na) wilson(over, na) else c(NA, NA); o$pApiaryOver5Lo <- ci[1]; o$pApiaryOver5Hi <- ci[2]
  r20 <- sum(S$reachedBy20); e20 <- sum(S$extinct & S$extinctYear <= 20)
  o$pReachBy20 <- r20 / n; o$pReachBy20Lo <- wilson(r20, n)[1]; o$pReachBy20Hi <- wilson(r20, n)[2]
  o$pExtinctBy20 <- e20 / n
  # persisted to year 30 with resistance (>= target by year 20) -- the joint outcome
  ok <- sum(!S$extinct & S$reachedBy20); o$pPersistAndReach <- ok / n
  o$pCullExtinct <- mean(S$cullExtinct)
  o$secondsPerRep <- mean(S$seconds)
  summ[[f]] <- o

  Y <- do.call(rbind, Map(function(x, k) cbind(rep = k, x$yearly), r$reps, names(r$reps)))
  yr <- lapply(split(Y, Y$year), function(d) {
    z <- data.frame(year = d$year[1], nAlive = nrow(d), pAlive = nrow(d) / n,
                    pApiaryOver5 = mean(d$pHomBrood > 0.05))
    for (v in yrVars) z <- cbind(z, msd(d[[v]], v))
    z
  })
  yearly[[f]] <- cbind(sc, dmDeath = isTRUE(r$overrides$dmDeath), do.call(rbind, yr))

  if (any(alive)) {
    Q <- do.call(rbind, Map(function(x, k) cbind(rep = k, x$qtl), r$reps[alive], names(r$reps)[alive]))
    Q$effectClass <- ave(Q$varShare, Q$rep, FUN = function(v)
      as.character(cut(rank(v, ties.method = "first") / length(v), c(0, 1/3, 2/3, 1),
                       labels = c("small", "medium", "large"))))
    Q$status <- ifelse(Q$freqFinal == 1, "fixed", ifelse(Q$freqFinal == 0, "lost", "segregating"))
    tab <- as.data.frame(prop.table(table(Q$effectClass, Q$status), 1))
    names(tab) <- c("effectClass", "status", "proportion")
    fate[[f]] <- cbind(sc, tab)
  }
}
write.csv(do.call(rbind, summ),   file.path(dir, "summary_by_scenario.csv"), row.names = FALSE)
write.csv(do.call(rbind, yearly), file.path(dir, "yearly_by_scenario.csv"),  row.names = FALSE)
if (length(fate)) write.csv(do.call(rbind, fate), file.path(dir, "qtl_fate.csv"), row.names = FALSE)
cat("Aggregated", length(files), "scenarios into", dir, "\n")
