# =============================================================================
# "Seeley model": natural selection only, with mite QTL.
# SIMplyBee 0.4.1 / AlphaSimR 1.6.1
#
# Seeley's selection half of Darwinian beekeeping (Bees for Development J. 122, 2017):
#   - no treatment: mites kill colonies over winter (Underwood-calibrated, as in v2); an optional
#     pre-winter treatment of every colony (`treat`, off by default) is a control arm only;
#   - colonies reproduce on their own by swarming; the beekeeper only hives swarms
#     into empty boxes of an N-hive apiary;
#   - bees choose the larvae for queens: every new queen is a daughter of her own
#     colony's queen (emergency/swarm cells), never a graft from a chosen mother;
#   - plenty of drone comb: drone output is proportional to colony strength, so
#     strong, healthy colonies father more of the next generation;
#   - optional: Seeley's suggestion 10, culling the worst offenders (colonies whose
#     mites exploded last season) before they swarm or make drones.
# Colony strength falls with mite load and with homozygous (diploid-male) brood, so
# diploid-male producers swarm less and father fewer drones.
# The beekeeper never ranks colonies or chooses parents.
# =============================================================================

suppressPackageStartupMessages(library(SIMplyBee))

defaultParams <- function() {
  list(
    # genetic architecture
    arch = "polygenic", nQtl = NULL, oligoShare = c(0.02, 0.09),
    # arch = "major": majorN loci of large effect on a polygenic background of 1,000 loci. The major loci
    # act through the workers only (no queen effect), start at frequency majorFreq in the apiary and in
    # the outside population, and together hold majorShare of the starting genetic variance (h2 is the
    # total). majorDom = TRUE: a worker carrying one copy shows the full effect of two.
    majorN = 3, majorShare = 0.6, majorFreq = 0.16, majorDom = FALSE,
    freqRange = c(0.05, 0.95),       # common alleles only
    rQW = 0, h2 = 0.2,
    # apiary
    N = 100, years = 20,
    m = 0.25,                        # share of fathers that are feral drones
    # natural colony reproduction
    pSwarm = 0.9,                    # swarming probability of a colony at strength 1
    afterswarmMean = 1,              # mean afterswarms of a swarming colony at strength 1
    maxAfterswarms = 2,
    pSupersede = 0.3,                # annual supersedure of non-swarming queens with >= 2 winters
    strengthMites = 0.5,             # strength falls by exp(-0.5) per SD of log mite count
    # Seeley's suggestion 10 (off by default)
    cull = FALSE, cullThreshold = 2, # kill survivors whose last October count was > 2 / 100 bees
    # mites and survival (Underwood et al. 2023, chemical-free arm)
    octMeanMites = 4.52, sdLogMites = 1.0, deathMites = 20,
    octDeathMites = 5,               # extra hard cutoff: October count above this (mites/100 bees) dies over winter
    baseSurvival = 0.30, sdWinter = 0.5, target = 0.80,
    highThreshold = 1,               # reporting only: share of colonies at <= 1 mite / 100 bees
    dmBad = 0.05,                    # reporting only: a colony is "bad" above this share of diploid-male brood
    dmDeath = FALSE,                 # TRUE: any diploid-male production (a csd-matched father) kills the colony over winter
    # version 5: persistence
    swarmSurv = 1,                   # first-winter survival of a swarm-founded colony (prime swarm or afterswarm in a
                                     # new nest) relative to an established colony with the same mites; 1 = version 4
    sdYear = 0,                      # SD of a winter effect shared by all colonies (log-mite scale, added to the
                                     # October-to-winter rise); 0 = independent winters as in version 4
    # pre-winter chemical treatment control (off by default): every colony alive in October is treated
    # before winter. Efficacy (share of mites killed) is drawn per colony per year from
    # Normal(treatEff, treatEffSD), truncated to [0, treatEffMax]. The treated count replaces the October
    # count in both winter-death rules; the untreated count is still what sets next spring's strength and
    # the cull, and survExpected stays the untreated (genetic) survival. No carryover between years.
    treat = FALSE, treatEff = 0.9, treatEffSD = 0.05, treatEffMax = 0.99,
    # version 6 (all off by default; with these values the model reproduces version 5 draw for draw)
    # Reinfestation between colonies. The N hives stand in yards of yardSize hives (Inf = one yard).
    # Each October the colonies are placed in randomly chosen hives, and a colony's mite count is
    #   M = (1 - d) * M_own + d * (mean own count of its k yard neighbours) + bomb,  d = driftMax * k / (k + driftHalf)
    #   bomb = bombShare * (sum of own counts of yard neighbours collapsing this autumn) / k
    # Drift exchanges mites between neighbours, more so the more neighbours there are (it saturates); a colony is
    # collapsing when its own count is above octDeathMites, and its mites then pass to its neighbours (mite bombs:
    # robbing and drifting from collapsing colonies). Own counts are shifted so that unselected colonies in a yard
    # of yardRef hives still survive winter at baseSurvival (the Underwood calibration is taken to include
    # reinfestation at that density): smaller yards fare better than the calibration, larger ones worse.
    # survExpected stays the expected survival of a colony of a given genotype without reinfestation.
    yardSize = Inf, driftMax = 0, driftHalf = 10, yardRef = 20, bombShare = 0,
    # Swarm brood break: the share by which a broodless period cuts the October mite count of a colony
    # founded by a swarm (prime swarm or afterswarm; swarmMiteCut) and of a parent hive that swarmed and
    # was requeened by a daughter (parentMiteCut). 0 = version 5.
    swarmMiteCut = 0, parentMiteCut = 0,
    # feral background
    # "population": one background population (feral + managed) at base frequencies carrying
    # nCsdAlleles csd alleles. The apiary's founding queens are sampled from it and feral drones
    # come from it. nPopulation = Inf: the feral side never drifts and always carries every csd
    # allele at equal frequency; a finite value draws realised frequencies for that many colonies.
    feralMode = "population", nPopulation = Inf, nFeral = 1000, mBack = 0,
    # genome
    nChr = 16, genLen = 3.2, nNeutralPerChr = 100, nCsdAlleles = 100000, csdEqual = TRUE,
    nFathersMean = 15, nBaseDPQ = 200,
    seed = NULL, fast = TRUE
  )
}
# ---- helpers ------------------------------------------------------------------
rsample <- function(x, size, replace = FALSE) x[sample.int(length(x), size, replace)]

pruneCaste <- function(SP, keepIds) {
  # SIMplyBee keeps a caste label for every bee ever created; keep live bees only
  priv <- SP$.__enclos_env__$private
  priv$.caste <- priv$.caste[names(priv$.caste) %in% keepIds]
  invisible(NULL)
}
fatherIds <- function(queens) unlist(lapply(queens@misc$fathers, function(p) p@id))

# csd allele id (0-based) -> bits at the csd sites, first site = lowest bit. This matches
# SIMplyBee's editCsdLocus(), which uses rows 1..nCsdAlleles of expand.grid(0:1, 0:1, ...).
csdBits <- function(ids, nSites) {
  m <- vapply(seq_len(nSites) - 1L, function(k) bitwAnd(bitwShiftR(ids, k), 1L), integer(length(ids)))
  matrix(m, ncol = nSites)
}

# ---- the large background population (feralMode = "population") --------------------
# nPopulation colonies (default 100,000) in Hardy-Weinberg and linkage equilibrium. Its
# realised allele frequencies are drawn once per replicate: binomial over its 2 x nPopulation
# genomes at every site, and multinomial over the nCsdAlleles csd alleles. The feral
# population stays at that size and those frequencies for the whole run (drift in 100,000
# colonies over 20 years is negligible). A feral drone is a gamete of a random feral queen,
# i.e. a haploid genome drawn at the population frequencies.
makeInfiniteFeral <- function(fd, P) {
  structure(list(genMap = fd$genMap, freq = fd$siteFreq, csdChr = 3L, csdCols = fd$csdCols,
                 nCsdSites = ceiling(log2(P$nCsdAlleles)), nCsd = P$nCsdAlleles, csdProb = fd$csdFreq),
            class = "infFeral")
}
feralDrones <- function(FER, n, SP) {
  haplos <- lapply(seq_along(FER$freq), function(c) {
    f <- FER$freq[[c]]
    h <- matrix(as.integer(runif(n * length(f)) < rep(f, each = n)), n, length(f))
    if (c == FER$csdChr && !is.null(FER$csdCols))
      h[, FER$csdCols] <- csdBits(sample.int(FER$nCsd, n, replace = TRUE, prob = FER$csdProb) - 1L, FER$nCsdSites)
    h
  })
  d <- newPop(newMapPop(FER$genMap, haplos, inbred = TRUE), simParam = SP)
  d@sex[] <- "M"; SP$addToCaste(id = d@id, caste = "drones"); d
}

# ---- founders: random haplotypes, QTL favourable-allele frequency ~ U(range) ----
makeFounders <- function(P) {
  popMode <- P$feralMode == "population"
  nHap <- if (popMode) 2 * P$N else 2 * (P$N + P$nFeral + P$nBaseDPQ)
  nCsdSites <- ceiling(log2(P$nCsdAlleles))
  csdCols <- NULL
  # csd allele frequencies in the background population (equal in expectation)
  csdFreq <- if (popMode && is.finite(P$nPopulation))
    as.vector(rmultinom(1, 2 * P$nPopulation, rep(1, P$nCsdAlleles))) / (2 * P$nPopulation) else
    rep(1 / P$nCsdAlleles, P$nCsdAlleles)
  qtlChr <- sort(sample.int(P$nChr, P$nQtl, replace = TRUE))
  # extra draw only for arch = "major", so every other architecture keeps its random stream
  majorIdx <- if (P$arch == "major") sort(sample.int(P$nQtl, P$majorN)) else integer(0)
  genMap <- haplos <- role <- freqs <- vector("list", P$nChr)
  for (chr in seq_len(P$nChr)) {
    nQ <- sum(qtlChr == chr)
    nL <- nQ + P$nNeutralPerChr + if (chr == 3) nCsdSites else 0
    r <- rep("neutral", nL)
    if (chr == 3) { s <- floor(nL * 0.865); r[s:(s + nCsdSites - 1)] <- "csd" }
    r[rsample(which(r == "neutral"), nQ)] <- "qtl"
    f <- ifelse(r == "qtl", runif(nL, P$freqRange[1], P$freqRange[2]), runif(nL, 0.05, 0.95))
    if (length(majorIdx)) {
      qpos <- which(r == "qtl"); gi <- sum(qtlChr < chr) + seq_along(qpos)   # QTL order = chromosome, then site
      f[qpos[gi %in% majorIdx]] <- P$majorFreq
    }
    if (popMode) {
      # realised frequencies in the background population; founders are a random sample of it
      if (is.finite(P$nPopulation)) f <- rbinom(nL, 2 * P$nPopulation, f) / (2 * P$nPopulation)
      h <- matrix(as.integer(runif(nHap * nL) < rep(f, each = nHap)), nHap, nL)
    } else {
      h <- matrix(0L, nHap, nL)
      for (j in seq_len(nL)) h[sample.int(nHap, round(f[j] * nHap)), j] <- 1L
    }
    if (chr == 3 && (popMode || isTRUE(P$csdEqual))) {
      # csd: each founder carries two different alleles drawn from the population's csd frequencies
      csdCols <- which(r == "csd"); nI <- nHap / 2
      a <- sample.int(P$nCsdAlleles, nI, replace = TRUE, prob = csdFreq)
      b <- sample.int(P$nCsdAlleles, nI, replace = TRUE, prob = csdFreq)
      while (any(same <- a == b)) b[same] <- sample.int(P$nCsdAlleles, sum(same), replace = TRUE, prob = csdFreq)
      ids <- integer(nHap); ids[c(TRUE, FALSE)] <- a - 1L; ids[c(FALSE, TRUE)] <- b - 1L
      h[, csdCols] <- csdBits(ids, nCsdSites)
    }
    genMap[[chr]] <- sort(runif(nL, 0, P$genLen)); haplos[[chr]] <- h
    role[[chr]] <- r; freqs[[chr]] <- f
  }
  site <- unlist(lapply(seq_len(P$nChr), function(c) paste(c, seq_along(role[[c]]), sep = "_")))
  role <- unlist(role); freqs <- unlist(freqs)
  list(founders = newMapPop(genMap, haplos),
       qtl = site[role == "qtl"], qtlFreq = freqs[role == "qtl"], major = seq_len(P$nQtl) %in% majorIdx,
       neutral = site[role == "neutral"],
       genMap = genMap, siteFreq = lapply(seq_len(P$nChr), function(c) freqs[sub("_.*", "", site) == c]),
       csdCols = csdCols, csdFreq = csdFreq)
}

# ---- QTL effects on log mite count (favourable allele = coded 1, lowers mites) --
# G = sum aQ q + aW (q/2 + dbar) - mu0;  q = queen dosage, dbar = mean father allele
# Var(G) = sum (aQ + aW/2)^2 2p(1-p) + aW^2 p(1-p) E[1/nF]   (HWE, LE, random fathers)
makeEffects <- function(P, p, major = rep(FALSE, length(p))) {
  n <- P$nQtl; r <- P$rQW
  z1 <- rnorm(n); z2 <- r * z1 + sqrt(1 - r^2) * rnorm(n)
  aQ <- z1; aW <- z2
  flip <- (aQ + aW) > 0; aQ[flip] <- -aQ[flip]; aW[flip] <- -aW[flip]
  invNF <- mean(1 / pmax(1, rpois(1e5, P$nFathersMean)))
  vLocus <- function(aQ, aW) (aQ + aW / 2)^2 * 2 * p * (1 - p) + aW^2 * p * (1 - p) * invNF
  if (P$arch == "oligogenic") {
    share <- runif(n, P$oligoShare[1], P$oligoShare[2]); share <- share / sum(share)
    s <- sqrt(share / vLocus(aQ, aW)); aQ <- aQ * s; aW <- aW * s
  }
  if (P$arch == "major") {
    # background loci hold (1 - majorShare) of the genetic variance; each major locus holds majorShare / majorN.
    # Colony value of a major locus = aW * c, with c the workers' mean dosage (additive: q/2 + dbar, 0..2) or
    # twice the share of workers carrying the allele (dominant: 2 [1 - (1 - q/2)(1 - dbar)], 0..2).
    bg <- !major; dom <- isTRUE(P$majorDom)
    kb <- sqrt((1 - P$majorShare) * P$h2 / sum(vLocus(aQ, aW)[bg])); aQ <- aQ * kb; aW <- aW * kb
    nMC <- 4e5; vC <- eC <- numeric(n)
    for (j in which(major)) {
      u <- rbinom(nMC, 2, p[j]) / 2; nF <- pmax(1, rpois(nMC, P$nFathersMean)); d <- rbinom(nMC, nF, p[j]) / nF
      cc <- if (dom) 2 * (u + d - u * d) else u + d
      vC[j] <- var(cc); eC[j] <- mean(cc)
    }
    aQ[major] <- 0; aW[major] <- -sqrt(P$majorShare * P$h2 / sum(major) / vC[major])
    vs <- vLocus(aQ, aW) / P$h2; vs[major] <- P$majorShare / sum(major)
    return(list(aQ = aQ, aW = aW, varShare = vs, major = major, dom = dom,
                mu0 = sum(2 * p[bg] * (aQ[bg] + aW[bg])) + sum(aW[major] * eC[major])))
  }
  k <- sqrt(P$h2 / sum(vLocus(aQ, aW))); aQ <- aQ * k; aW <- aW * k
  list(aQ = aQ, aW = aW, varShare = vLocus(aQ, aW) / P$h2, mu0 = sum(2 * p * (aQ + aW)))
}

colonyGenetics <- function(queens, qtl, eff, SP) {
  qg <- pullMarkerGeno(queens, markers = qtl, simParam = SP)
  fathers <- queens@misc$fathers
  nF <- vapply(fathers, function(p) p@nInd, numeric(1))
  allF <- mergePops(fathers)
  fg <- pullMarkerGeno(allF, markers = qtl, simParam = SP) / 2       # DH drones
  fbar <- rowsum(fg, rep(seq_along(nF), nF)) / nF
  if (isTRUE(eff$dom)) {
    # dominant major loci: aW * 2 [u + d - u d], u = q/2, d = mean father allele; the rest stays additive
    mj <- which(eff$major); lq <- eff$aQ + eff$aW / 2; lf <- eff$aW; lq[mj] <- 0; lf[mj] <- 0
    u <- qg[, mj, drop = FALSE] / 2; d <- fbar[, mj, drop = FALSE]
    G <- as.vector(qg %*% lq + fbar %*% lf + (2 * (u + d - u * d)) %*% eff$aW[mj]) - eff$mu0
  } else
  G <- as.vector(qg %*% (eff$aQ + eff$aW / 2) + fbar %*% eff$aW) - eff$mu0
  list(G = G, qg = qg, allF = allF, nF = nF)
}

pHomBroodVec <- function(queens, allF, nF, SP) {
  qa <- apply(getCsdAlleles(queens, simParamBee = SP), 1, paste0, collapse = "")
  qa <- matrix(qa, ncol = 2, byrow = TRUE)
  fa <- apply(getCsdAlleles(allF, simParamBee = SP), 1, paste0, collapse = "")
  owner <- rep(seq_along(nF), nF)
  hit <- fa == qa[owner, 1] | fa == qa[owner, 2]
  as.vector(tapply(hit, owner, sum)) / (2 * nF)
}

# ---- drones, daughters, crossing ------------------------------------------------
# fast = TRUE: vectorised equivalents of SIMplyBee's createDrones(),
# createVirginQueens() and cross(); fast = FALSE uses SIMplyBee's functions.
FAST <- new.env(); FAST$on <- TRUE

makeDrones <- function(queens, n, SP, weights = NULL) {
  # n drones; each drone's mother drawn with probability proportional to `weights`
  if (n == 0) return(NULL)
  if (inherits(queens, "infFeral")) return(feralDrones(queens, n, SP))
  idx <- sample.int(nInd(queens), n, replace = TRUE, prob = weights)
  if (!FAST$on) {
    cnt <- tabulate(idx, nbins = nInd(queens)); keep <- which(cnt > 0)
    return(createDrones(queens[keep], nInd = cnt[keep], simParamBee = SP))
  }
  d <- makeDH(queens[idx], nDH = 1, keepParents = FALSE, simParam = SP)
  d@sex[] <- "M"; SP$addToCaste(id = d@id, caste = "drones"); d
}

csdHet <- function(pop, SP) {
  h <- pullMarkerHaplo(pop, markers = paste(SP$csdChr, SP$csdPosStart:SP$csdPosStop, sep = "_"),
                       simParam = SP)
  h <- apply(h, 1, paste0, collapse = "")
  h[c(TRUE, FALSE)] != h[c(FALSE, TRUE)]
}

daughtersOf <- function(queens, mothers, SP) {
  if (!FAST$on) {
    cnt <- tabulate(mothers, nbins = nInd(queens)); keep <- which(cnt > 0)
    col <- createMultiColony(queens[keep], simParamBee = SP)
    return(mergePops(createVirginQueens(col, nInd = cnt[keep], simParamBee = SP)))
  }
  fl <- queens@misc$fathers
  nF <- vapply(fl, function(p) p@nInd, numeric(1))
  off <- c(0, cumsum(nF))[seq_along(nF)]
  allF <- mergePops(fl)
  kept <- list(); need <- mothers
  while (length(need) > 0) {
    # Father choice as in SIMplyBee (AlphaSimR randCross2, balance = FALSE): a
    # queen's fathers are each used once before any is reused (sampAllComb)
    need <- sort(need)
    pick <- unlist(lapply(base::split(need, need), function(mm) {
      k <- nF[mm[1]]; c <- length(mm)
      c(rep(seq_len(k), c %/% k), sample.int(k, c %% k))
    }), use.names = FALSE)
    fIdx <- off[need] + pick
    kids <- makeCross2(queens[need], allF[fIdx],
                       crossPlan = cbind(seq_along(need), seq_along(need)), simParam = SP)
    ok <- csdHet(kids, SP)                       # csd homozygotes = diploid males
    kept[[length(kept) + 1]] <- kids[ok]; need <- need[!ok]
  }
  vq <- mergePops(kept); vq@sex[] <- "F"
  SP$addToCaste(id = vq@id, caste = "virginQueens"); vq
}

crossPop <- function(virgins, groups, SP) {
  if (!FAST$on) return(cross(virgins, drones = groups, simParamBee = SP))
  allD <- mergePops(groups)
  nF <- vapply(groups, function(p) p@nInd, numeric(1))
  SP$changeCaste(id = virgins@id, caste = "queen")
  SP$changeCaste(id = allD@id, caste = "fathers")
  n <- nInd(virgins)
  virgins@misc$fathers <- unname(groups)
  virgins@misc$nWorkers <- rep(0, n); virgins@misc$nDrones <- rep(0, n)
  virgins@misc$nHomBrood <- rep(0, n)
  virgins@misc$pHomBrood <- pHomBroodVec(virgins, allD, nF, SP)
  virgins
}

openMating <- function(virgins, mainDPQ, otherDPQ, pOther, SP, nFathersMean, mainWeights = NULL) {
  # each father comes from otherDPQ with probability pOther, else from mainDPQ
  nV <- nInd(virgins)
  nF <- extraDistr::rtpois(nV, lambda = nFathersMean, a = 0)
  slot <- rep(seq_len(nV), nF)
  other <- runif(length(slot)) < pOther
  if (is.null(otherDPQ)) other[] <- FALSE
  if (is.null(mainDPQ))  other[] <- TRUE
  nMain <- sum(!other); nOther <- sum(other)
  dM <- makeDrones(mainDPQ, nMain, SP, mainWeights); dO <- makeDrones(otherDPQ, nOther, SP)
  dca <- if (is.null(dM)) dO else if (is.null(dO)) dM else c(dM, dO)
  idx <- integer(length(slot))
  if (nMain > 0)  idx[!other] <- sample.int(nMain)
  if (nOther > 0) idx[other]  <- nMain + sample.int(nOther)
  groups <- lapply(base::split(idx, slot), function(ix) dca[ix])
  crossPop(virgins, groups, SP)
}

# ---- expected winter survival given colony genetic value G ----------------------------
# Underwood rule (die once end-of-winter mites pass deathMites) plus the hard October
# cutoff (die if October count > octDeathMites). Both share the October environmental
# deviation e, so integrate over e: P = int_{e <= c - G} phi(e) Phi((K - s(G + e)) / sdWinter) de.
survGivenG <- function(G, cal, varE, P, lnDeath) {
  K <- lnDeath - cal$lnW - cal$mu
  if (!is.finite(P$octDeathMites)) return(pnorm((K - cal$s * G) / sqrt(cal$s^2 * varE + P$sdWinter^2)))
  sdE <- sqrt(varE); cE <- (log(P$octDeathMites) - cal$mu) / cal$s
  e <- seq(-7, 7, length.out = 401) * sdE; w <- dnorm(e, 0, sdE) * (e[2] - e[1])
  ok <- outer(G, e, function(g, ee) ee <= cE - g)
  pw <- pnorm(outer(G, e, function(g, ee) (K - cal$s * (g + ee)) / P$sdWinter))
  as.vector((ok * pw) %*% w)
}

# ---- mite scale and survival calibration -------------------------------------------
miteCalibration <- function(P) {
  s <- P$sdLogMites
  mu <- log(P$octMeanMites) - s^2 / 2                  # base mean of log October count
  # log rise from October to winter so that base survival = baseSurvival
  lnW <- log(P$deathMites) - mu - qnorm(P$baseSurvival) * sqrt(s^2 + P$sdWinter^2)
  list(s = s, mu = mu, lnW = lnW,
       pHighBase = pnorm((log(P$highThreshold) - mu) / s),
       octLethal = P$deathMites / exp(lnW))            # October count that dies on average
}


# ---- version 6 helpers --------------------------------------------------------------------
# Effective number of csd alleles, 1 / sum(p^2), from a matrix with one csd haplotype per row.
# With k equally common alleles this is k; it is what sets diploid-male brood (about 1 / ne under
# random mating), unlike a count of distinct alleles, which rare alleles inflate.
neCsd <- function(h) {
  if (is.null(h) || nrow(h) == 0) return(NA_real_)
  p <- as.vector(table(apply(h, 1, paste0, collapse = ""))) / nrow(h)
  1 / sum(p^2)
}

# Reinfestation within yards (see defaultParams). lnOwn = log own October count on the calibrated scale.
#   M = (1 - d) * own + d * (mean own count of yard neighbours) + bomb,  d = driftMax * k / (k + driftHalf)
#   bomb = bombShare * (sum of own counts of collapsing yard neighbours) / k
# Drift exchanges mites between colonies (it moves mites, it does not create them); mite bombs add the mites of
# collapsing neighbours. `shift` lowers own counts so that unselected colonies in a yard of yardRef hives survive
# winter at baseSurvival (see reinfestShift). Returns the log total count and its parts for reporting.
reinfest <- function(lnOwn, P, cal, shift = 0, yard = NULL) {
  n <- length(lnOwn)
  if (P$driftMax <= 0 && P$bombShare <= 0)
    return(list(lnM = lnOwn, own = exp(lnOwn), drift = rep(0, n), bomb = rep(0, n), nCollapsing = 0L))
  own <- exp(lnOwn + shift)
  if (is.null(yard)) yard <- if (is.finite(P$yardSize)) ceiling(sample.int(P$N, n) / P$yardSize) else rep(1L, n)
  k <- ave(own, yard, FUN = length) - 1                       # yard neighbours
  d <- P$driftMax * k / (k + P$driftHalf)
  meanNb <- ifelse(k > 0, (ave(own, yard, FUN = sum) - own) / pmax(k, 1), 0)
  drift <- d * (meanNb - own)                                 # net mites gained by drift (negative = lost)
  coll <- own > P$octDeathMites
  sumColl <- ave(own * coll, yard, FUN = sum)
  bomb <- ifelse(k > 0, P$bombShare * (sumColl - own * coll) / pmax(k, 1), 0)
  list(lnM = log(own + drift + bomb), own = own, drift = drift, bomb = bomb, nCollapsing = sum(coll))
}

# Shift (log scale) of own mite counts such that unselected colonies in yards of yardRef hives survive winter at
# baseSurvival under both death rules. Monte Carlo with its own seed; the main random stream is left untouched.
reinfestShift <- function(P, cal) {
  if (P$driftMax <= 0 && P$bombShare <= 0) return(0)
  had <- exists(".Random.seed", envir = .GlobalEnv); if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had) assign(".Random.seed", old, envir = .GlobalEnv) else rm(".Random.seed", envir = .GlobalEnv))
  set.seed(20261217)
  nY <- 2000; yard <- rep(seq_len(nY), each = P$yardRef); n <- length(yard)
  z <- rnorm(n); w <- rnorm(n, 0, P$sdWinter)
  surv <- function(sh) {
    rf <- reinfest(cal$mu + cal$s * z, P, cal, shift = sh, yard = yard)
    mean(rf$lnM + cal$lnW + w <= log(P$deathMites) & exp(rf$lnM) <= P$octDeathMites)
  }
  uniroot(function(sh) surv(sh) - P$baseSurvival, c(-4, 2), tol = 1e-4)$root
}

# ---- one replicate: Seeley-style natural selection -----------------------------------
# Spring:  survivors of last winter (each carries last October's mite count).
#          Optional cull: kill colonies whose last October count exceeded cullThreshold.
#          Strength w = (1 - homozygous brood) * exp(-strengthMites * z), z = standardised
#          log mite count. Strength scales swarming and drone output.
#          Swarming: a colony swarms with probability min(1, pSwarm * w); a swarming colony
#          issues a prime swarm (old queen) and 0-2 afterswarms (Poisson(afterswarmMean * w)).
#          The parent hive and every afterswarm are headed by daughters the colony rears
#          from its own brood. Non-swarming queens of age >= 2 are superseded with
#          probability pSupersede (daughter again).
#          New queens mate in the open: each father is feral with probability m, otherwise
#          a drone from a program colony drawn in proportion to its strength.
#          The apiary has N hives: parent hives keep their box; swarms are hived into empty
#          boxes while any are free, the rest escape.
# October: every colony gets this season's mite count.
# Winter:  a colony dies once mites pass deathMites (Underwood-calibrated), as in v2.
runReplicate <- function(params = list()) {
  P <- modifyList(defaultParams(), params)
  if (is.null(P$nQtl)) P$nQtl <- switch(P$arch, polygenic = 1000, major = 1000 + P$majorN, 10)
  if (!is.null(P$seed)) set.seed(P$seed)
  FAST$on <- isTRUE(P$fast)
  t0 <- proc.time()[["elapsed"]]

  fd <- makeFounders(P)
  SP <- SimParamBee$new(fd$founders, nCsdAlleles = P$nCsdAlleles, nFathers = P$nFathersMean)
  SP$nThreads <- 1L
  assign("SP", SP, envir = .GlobalEnv)
  eff <- makeEffects(P, fd$qtlFreq, fd$major)
  cal <- miteCalibration(P)
  varE <- 1 - P$h2
  sdSurvGivenG <- sqrt(cal$s^2 * varE + P$sdWinter^2)
  rfShift <- reinfestShift(P, cal)                     # 0 unless reinfestation is on
  cal$reinfestShift <- rfShift
  lnDeath <- log(P$deathMites)

  # in population mode the founders already carry csd alleles sampled from the population
  base <- createVirginQueens(fd$founders, editCsd = P$feralMode != "population", simParamBee = SP)
  if (P$feralMode == "population") {
    # founding queens are mated in the background population
    feral <- makeInfiniteFeral(fd, P)
    prog  <- openMating(base[seq_len(P$N)], NULL, feral, 1, SP, P$nFathersMean)
  } else {
    baseDPQ <- base[P$N + P$nFeral + seq_len(P$nBaseDPQ)]
    prog  <- openMating(base[seq_len(P$N)], baseDPQ, NULL, 0, SP, P$nFathersMean)
    feral <- openMating(base[P$N + seq_len(P$nFeral)], baseDPQ, NULL, 0, SP, P$nFathersMean)
  }
  age <- rep(0L, P$N)                                  # winters survived by the queen
  # pre-programme mite count of the founding colonies (stands in for "last October")
  cg0 <- colonyGenetics(prog, fd$qtl, eff, SP)
  lnMprev <- cal$mu + cal$s * (cg0$G + rnorm(P$N, 0, sqrt(varE)))
  hom <- pHomBroodVec(prog, cg0$allF, cg0$nF, SP)

  H0 <- { g <- pullMarkerGeno(base, fd$neutral, simParam = SP); p <- colMeans(g) / 2; mean(2 * p * (1 - p)) }
  favFreq0 <- colMeans(pullMarkerGeno(prog, fd$qtl, simParam = SP)) / 2

  out <- vector("list", P$years)
  # yearly favourable-allele frequency in queens: every locus (oligogenic) or the major loci only
  trajLoci <- switch(P$arch, oligogenic = seq_len(P$nQtl), major = which(fd$major), NULL)
  qtlTraj <- if (length(trajLoci)) matrix(NA, P$years, length(trajLoci)) else NULL
  extinctYear <- NA_integer_; cullExtinct <- FALSE
  for (yr in seq_len(P$years)) {
    nSpring <- nInd(prog)
    # -- spring cull of the worst offenders (Seeley's suggestion 10) --
    # (not in year 1: founding colonies have no untreated mite history)
    culled <- if (P$cull && yr > 1) which(exp(lnMprev) > P$cullThreshold) else integer(0)
    if (length(culled) == nSpring) { extinctYear <- yr; cullExtinct <- TRUE; break }
    if (length(culled)) {
      keep <- setdiff(seq_len(nSpring), culled)
      prog <- prog[keep]; age <- age[keep]; lnMprev <- lnMprev[keep]; hom <- hom[keep]
    }
    n <- nInd(prog)

    # -- strength, swarming, supersedure --
    z <- (lnMprev - cal$mu) / cal$s
    w <- (1 - hom) * exp(-P$strengthMites * z)
    swarms <- runif(n) < pmin(1, P$pSwarm * w)
    nAfter <- ifelse(swarms, pmin(P$maxAfterswarms, rpois(n, P$afterswarmMean * w)), 0L)
    supersede <- !swarms & age >= 2 & runif(n) < P$pSupersede
    # daughters: one per swarming parent hive, one per afterswarm, one per supersedure
    nDaughters <- swarms + nAfter + supersede
    mothers <- rep(seq_len(n), nDaughters)
    # unit table: which hive each new or old queen ends up in
    units <- data.frame(
      kind = c(rep("parentDaughter", sum(swarms)), rep("afterswarm", sum(nAfter)),
               rep("superseded", sum(supersede)), rep("primeSwarm", sum(swarms)),
               rep("stay", sum(!swarms & !supersede))),
      mother = c(which(swarms), rep(seq_len(n), nAfter), which(supersede),
                 which(swarms), which(!swarms & !supersede)))
    # hives: parent hives (daughter / superseded / stay) keep their box; swarms need a box
    isParent <- units$kind %in% c("parentDaughter", "superseded", "stay")
    free <- P$N - sum(isParent)
    swarmIdx <- which(!isParent)
    hived <- if (length(swarmIdx) > free) rsample(swarmIdx, free) else swarmIdx
    units <- units[c(which(isParent), hived), ]
    nEscaped <- length(swarmIdx) - length(hived)

    # build the new queens (only daughters that ended up in a hive need mating)
    dRows <- which(units$kind %in% c("parentDaughter", "afterswarm", "superseded"))
    oRows <- which(units$kind %in% c("primeSwarm", "stay"))
    newQ <- NULL
    if (length(dRows)) {
      virgins <- daughtersOf(prog, units$mother[dRows], SP)
      newQ <- openMating(virgins, prog, if (P$m > 0) feral else NULL, P$m, SP,
                         P$nFathersMean, mainWeights = w)
    }
    oldQ <- if (length(oRows)) prog[units$mother[oRows]] else NULL
    prog <- if (is.null(newQ)) oldQ else if (is.null(oldQ)) newQ else c(oldQ, newQ)
    age <- c(age[units$mother[oRows]] + 0L, rep(0L, length(dRows)))  # ages advance at winter
    # swarm-founded colonies (new nest): prime swarms and afterswarms; same order as prog
    founder <- c(units$kind[oRows] == "primeSwarm", units$kind[dRows] == "afterswarm")
    swarmedParent <- c(rep(FALSE, length(oRows)), units$kind[dRows] == "parentDaughter")
    stopifnot(length(prog@misc$fathers) == nInd(prog), length(age) == nInd(prog))
    nSummer <- nInd(prog)

    # -- October: this season's mite count --
    cg <- colonyGenetics(prog, fd$qtl, eff, SP)
    G <- cg$G
    lnM <- cal$mu + cal$s * (G + rnorm(nSummer, 0, sqrt(varE)))
    # -- version 6: swarm brood break and reinfestation (no random draws unless switched on) --
    lnM <- lnM + log1p(-P$swarmMiteCut) * founder + log1p(-P$parentMiteCut) * swarmedParent
    rf <- reinfest(lnM, P, cal, shift = rfShift)
    lnM <- rf$lnM
    mites <- exp(lnM)
    hom <- pHomBroodVec(prog, cg$allF, cg$nF, SP)
    winterNoise <- rnorm(nSummer, 0, P$sdWinter)
    # extra draws happen only when the version 5 switches are on, so that with
    # swarmSurv = 1 and sdYear = 0 the random stream matches version 4 exactly
    yearEff <- if (P$sdYear > 0) rnorm(1, 0, P$sdYear) else 0
    # pre-winter treatment (draws happen only when it is on, so untreated runs keep their random stream)
    effTreat <- if (isTRUE(P$treat)) pmin(P$treatEffMax, pmax(0, rnorm(nSummer, P$treatEff, P$treatEffSD))) else rep(0, nSummer)
    lnMw <- lnM + log1p(-effTreat)                     # mite count carried into winter
    survUnderwood <- lnMw + cal$lnW + yearEff + winterNoise <= lnDeath
    survMites <- survUnderwood & exp(lnMw) <= P$octDeathMites
    survUntreated <- (lnM + cal$lnW + yearEff + winterNoise <= lnDeath) & mites <= P$octDeathMites
    dmDead <- if (isTRUE(P$dmDeath)) hom > 0 else rep(FALSE, nSummer)
    founderDead <- if (P$swarmSurv < 1) founder & runif(nSummer) >= P$swarmSurv else rep(FALSE, nSummer)
    surv <- survMites & !dmDead & !founderDead
    pMite <- survGivenG(G, cal, varE, P, lnDeath)

    fav <- colMeans(cg$qg) / 2
    if (!is.null(qtlTraj)) qtlTraj[yr, ] <- fav[trajLoci]
    ng <- pullMarkerGeno(prog, fd$neutral, simParam = SP)
    pN <- colMeans(ng) / 2
    hExp <- if (nSummer > 1) mean(2 * pN * (1 - pN)) * (2 * nSummer) / (2 * nSummer - 1) else NA
    csdPool <- nrow(unique(rbind(getCsdAlleles(prog, simParamBee = SP),
                                 getCsdAlleles(cg$allF, simParamBee = SP))))
    S <- sum(surv)
    out[[yr]] <- data.frame(
      year = yr, nSpring = nSpring, nCulled = length(culled),
      nSwarmed = sum(swarms), nAfterswarms = sum(nAfter), nSuperseded = sum(supersede),
      nEscaped = nEscaped, nColonies = nSummer, pHivesFull = nSummer / P$N,
      meanStrength = mean(w), meanMites = mean(mites), medianMites = median(mites),
      pUnder1 = mean(mites <= P$highThreshold),
      nDied = nSummer - S, survRealized = S / nSummer,
      survExpected = mean(pMite),
      survExpectedAll = mean(pMite * !dmDead), survMitesRealized = mean(survMites),
      nDiedDM = sum(dmDead), nKilledCutoff = sum(survUnderwood & exp(lnMw) > P$octDeathMites),
      meanTreatEff = mean(effTreat), meanMitesTreated = mean(exp(lnMw)),
      survUntreatedRealized = mean(survUntreated),
      nFounders = sum(founder), nDiedFounder = sum(founderDead & survMites & !dmDead),
      survEstablished = if (any(!founder)) mean(surv[!founder]) else NA,
      survFounders = if (any(founder)) mean(surv[founder]) else NA,
      yearEff = yearEff,
      meanQueenAge = mean(age), meanG = mean(G), sdG = if (nSummer > 1) sd(G) else NA,
      meanFavFreq = mean(fav), nQtlFixed = sum(fav == 1), nQtlLost = sum(fav == 0),
      Fpop = 1 - hExp / H0, Find = 1 - mean(ng == 1) / H0,
      nCsdQueens = nCsdAlleles(prog, simParamBee = SP), nCsdPool = csdPool,
      neCsdQueens = neCsd(getCsdAlleles(prog, simParamBee = SP)),
      neCsdPool = neCsd(rbind(getCsdAlleles(prog, simParamBee = SP), getCsdAlleles(cg$allF, simParamBee = SP))),
      meanMitesOwn = mean(rf$own), meanDrift = mean(rf$drift), meanBomb = mean(rf$bomb),
      nCollapsing = rf$nCollapsing, r2GMites = if (nSummer > 2 && sd(lnM) > 0) cor(G, lnM)^2 else NA,
      pHomBrood = mean(hom), pColoniesDiploidMales = mean(hom > 0),
      pColoniesDM5 = mean(hom > P$dmBad)
    )

    if (S == 0) { extinctYear <- yr; break }
    if (yr == P$years) break
    # -- winter --
    keep <- which(surv)
    prog <- prog[keep]; age <- age[keep] + 1L; lnMprev <- lnM[keep]; hom <- hom[keep]
    pruneCaste(SP, c(prog@id, fatherIds(prog),
                     if (inherits(feral, "infFeral")) NULL else c(feral@id, fatherIds(feral))))
  }

  yearly <- do.call(rbind, out[!vapply(out, is.null, logical(1))])
  alive <- yearly
  hit <- which(alive$survExpected >= P$target)
  y20 <- alive[alive$year == 20, ]
  hitAll <- which(alive$survExpectedAll >= P$target)
  last <- alive[nrow(alive), ]
  favFinal <- if (!is.na(extinctYear) || nInd(prog) == 0) rep(NA, P$nQtl) else colMeans(pullMarkerGeno(prog, fd$qtl, simParam = SP)) / 2
  summary <- data.frame(
    reachedTarget = length(hit) > 0, yearTarget = if (length(hit)) alive$year[min(hit)] else NA_integer_,
    extinct = !is.na(extinctYear), extinctYear = extinctYear, cullExtinct = cullExtinct,
    reachedTargetAll = length(hitAll) > 0, yearTargetAll = if (length(hitAll)) alive$year[min(hitAll)] else NA_integer_,
    yearsRun = nrow(yearly),
    reachedBy20 = any(alive$survExpected[alive$year <= 20] >= P$target),
    survExpectedY20 = if (nrow(y20)) y20$survExpected else NA_real_,
    FpopY20 = if (nrow(y20)) y20$Fpop else NA_real_,
    nCsdQueensY20 = if (nrow(y20)) y20$nCsdQueens else NA_real_,
    pHomBroodY20 = if (nrow(y20)) y20$pHomBrood else NA_real_,
    neCsdQueensY20 = if (nrow(y20)) y20$neCsdQueens else NA_real_,
    neCsdPoolY20 = if (nrow(y20)) y20$neCsdPool else NA_real_,
    r2GMitesY20 = if (nrow(y20)) y20$r2GMites else NA_real_,
    nColoniesY20 = if (nrow(y20)) y20$nColonies else NA_real_,
    minSpring = if (nrow(alive) > 1) min(alive$nSpring[-1]) else NA_real_,
    yearMinSpring = if (nrow(alive) > 1) alive$year[-1][which.min(alive$nSpring[-1])] else NA_integer_,
    totalDiedFounder = sum(yearly$nDiedFounder),
    survExpectedFinal = last$survExpected, survRealizedFinal = last$survRealized,
    survExpectedAllFinal = last$survExpectedAll, survMitesRealizedFinal = last$survMitesRealized,
    totalDiedDM = sum(yearly$nDiedDM),
    totalKilledCutoff = sum(yearly$nKilledCutoff),
    meanMitesFinal = last$meanMites, meanGFinal = last$meanG,
    nColoniesFinal = last$nColonies, pHivesFullFinal = last$pHivesFull,
    minColonies = min(alive$nColonies),
    FpopFinal = last$Fpop, FindFinal = last$Find,
    nCsdQueensFinal = last$nCsdQueens, nCsdPoolFinal = last$nCsdPool,
    pHomBroodFinal = last$pHomBrood, pColoniesDiploidMalesFinal = last$pColoniesDiploidMales,
    pColoniesDM5Final = last$pColoniesDM5,
    meanQueenAgeFinal = last$meanQueenAge, meanFavFreqFinal = last$meanFavFreq,
    propQtlFixed = last$nQtlFixed / P$nQtl, propQtlLost = last$nQtlLost / P$nQtl,
    totalCulled = sum(yearly$nCulled), totalEscaped = sum(alive$nEscaped),
    seconds = proc.time()[["elapsed"]] - t0
  )
  qtl <- data.frame(qtl = fd$qtl, aQ = eff$aQ, aW = eff$aW, varShare = eff$varShare,
                    freq0 = favFreq0, freqFinal = favFinal, major = fd$major)
  list(params = P, calibration = cal, yearly = yearly, summary = summary,
       qtl = qtl, qtlTraj = qtlTraj)
}
