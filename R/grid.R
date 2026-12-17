# Version 5 grid: persistence under natural selection. Row number = scenario id (= SLURM array index).
# The grid is a set of blocks around one reference design, not a full factorial (which would be
# 8,000+ scenarios). Every factor is crossed with apiary size, migration and the persistence settings.
#
#   block  ids       what varies (everything else at the reference)
#   A      1-100     reference: h2 0.2, polygenic, r 0, no cull, 100,000 csd alleles, common alleles
#   B      101-300   heritability 0.1 and 0.3
#   C      301-400   worst-offender cull
#   D      401-450   extra migration levels m = 0.02 and 0.50
#   E      451-490   small apiaries N = 10 and 25
#   F      491-544   architecture: oligogenic and/or queen-worker correlation -0.5
#   G      545-589   realistic csd diversity: 128 alleles
#   H      590-607   favourable alleles start rare (frequency 0.01-0.10)
#   J      728-787   version 6 reference: 128 csd alleles; h2 0.1/0.2/0.3, N 50-1,000, m 0/5/10/25%, swarm
#                    survival 0.3, independent winters (replaces block A/B at that setting on the site)
#   K      788-832   reinfestation within yards (driftMax 0.5, bombShare 0.5): one yard of N hives, yards of 10, or
#                    colonies spaced apart (no neighbours); 128 alleles, h2 0.2, N 50-1,000, m 0/5/10%
#   L      833-862   swarm founding: brood break (swarmMiteCut 0.5, parentMiteCut 0.3) with swarm survival 0.3 or
#                    0.5, and swarm survival 0.5 alone; 128 alleles, h2 0.2, N 50-1,000, m 0/5%
#   I      608-727   three large-effect loci on a polygenic background ("major"), additive (608-667) and
#                    dominant (668-727); the loci start at 0.16 and hold 60% of the starting genetic variance
#
# Persistence settings (swarmSurv, sdYear): (1, 0) = version 4 (free refilling, independent winters);
# (0.5, 0), (0.5, 0.5), (0.3, 0), (0.3, 0.5).
makeGrid <- function() {
  persist5 <- data.frame(swarmSurv = c(1, 0.5, 0.3, 0.5, 0.3), sdYear = c(0, 0, 0, 0.5, 0.5))
  persist3 <- data.frame(swarmSurv = c(1, 0.5, 0.3), sdYear = c(0, 0, 0.5))
  persistI <- data.frame(swarmSurv = c(1, 0.5, 0.3), sdYear = c(0, 0.5, 0.5))
  p03 <- data.frame(swarmSurv = 0.3, sdYear = 0); p05 <- data.frame(swarmSurv = 0.5, sdYear = 0)
  block <- function(name, N, m, persist, h2 = 0.2, arch = "polygenic", rQW = 0, cull = FALSE,
                    nCsdAlleles = 100000, freq = "common", dom = FALSE, yardSize = Inf, driftMax = 0,
                    bombShare = 0, swarmMiteCut = 0, parentMiteCut = 0) {
    g <- expand.grid(N = N, m = m, p = seq_len(nrow(persist)), stringsAsFactors = FALSE)
    data.frame(block = name, arch = arch, rQW = rQW, h2 = h2, N = g$N, m = g$m,
               swarmSurv = persist$swarmSurv[g$p], sdYear = persist$sdYear[g$p], cull = cull,
               nCsdAlleles = nCsdAlleles, freq = freq, dom = dom, yardSize = yardSize, driftMax = driftMax,
               bombShare = bombShare, swarmMiteCut = swarmMiteCut, parentMiteCut = parentMiteCut,
               stringsAsFactors = FALSE)
  }
  Nmain <- c(50, 100, 250, 500, 1000); mMain <- c(0, 0.05, 0.10, 0.25)
  g <- rbind(
    block("A", Nmain, mMain, persist5),
    block("B", Nmain, mMain, persist5, h2 = 0.1),
    block("B", Nmain, mMain, persist5, h2 = 0.3),
    block("C", Nmain, mMain, persist5, cull = TRUE),
    block("D", Nmain, c(0.02, 0.50), persist5),
    block("E", c(10, 25), mMain, persist5),
    block("F", c(100, 250, 500), c(0, 0.10), persist3, arch = "oligogenic"),
    block("F", c(100, 250, 500), c(0, 0.10), persist3, rQW = -0.5),
    block("F", c(100, 250, 500), c(0, 0.10), persist3, arch = "oligogenic", rQW = -0.5),
    block("G", Nmain, c(0, 0.05, 0.10), persist3, nCsdAlleles = 128),
    block("H", c(100, 250, 1000), c(0, 0.10), persist3, freq = "rare"),
    block("I", Nmain, mMain, persistI, arch = "major"),
    block("I", Nmain, mMain, persistI, arch = "major", dom = TRUE),
    # version 6 (ids from 728; earlier ids unchanged)
    do.call(rbind, lapply(c(0.1, 0.2, 0.3), function(h) block("J", Nmain, mMain, p03, h2 = h, nCsdAlleles = 128))),
    do.call(rbind, lapply(c(Inf, 10, 1), function(y)
      block("K", Nmain, c(0, 0.05, 0.10), p03, nCsdAlleles = 128, yardSize = y, driftMax = 0.5, bombShare = 0.5))),
    block("L", Nmain, c(0, 0.05), p03, nCsdAlleles = 128, swarmMiteCut = 0.5, parentMiteCut = 0.3),
    block("L", Nmain, c(0, 0.05), p05, nCsdAlleles = 128, swarmMiteCut = 0.5, parentMiteCut = 0.3),
    block("L", Nmain, c(0, 0.05), p05, nCsdAlleles = 128))
  rownames(g) <- NULL
  g$scenario <- seq_len(nrow(g))
  g
}
freqRanges <- list(common = c(0.05, 0.95), rare = c(0.01, 0.10))

# Held fixed across the grid (any defaultParams() entry can be overridden here)
fixedParams <- list(
  years = 30,
  pSwarm = 0.9, afterswarmMean = 1, maxAfterswarms = 2, pSupersede = 0.3,
  strengthMites = 0.5, cullThreshold = 2,
  octMeanMites = 4.52, sdLogMites = 1, deathMites = 20, baseSurvival = 0.30, sdWinter = 0.5,
  feralMode = "population", nPopulation = Inf, nFeral = 1000, mBack = 0, csdEqual = TRUE,
  octDeathMites = 5
)
