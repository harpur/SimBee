#!/usr/bin/env Rscript
# Pre-winter treatment control arm against the untreated reference (Figure 2/3 apiary: 250 hives, polygenic,
# h2 0.2, swarm-founded colonies survive their first winter at 0.3 the rate of established ones, independent
# winters; m = 0, 0.05, 0.10, 0.25 = scenarios 43, 48, 53, 58). Every colony is treated just before winter, with a
# per-colony efficacy drawn from Normal(mean, SD) truncated to [0, 0.99]; see `treat` in R/model.R.
#   a  colonies alive in spring (% of hives); runs that died out count as 0
#   b  realised winter survival (what the beekeeper sees, with treatment)
#   c  expected untreated winter survival of an established colony (the genetic resistance of the stock)
#   Rscript compare_treatment.R results results_treat outDir      (reads results_treat90/70/50)
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(TRUE); base <- args[1]; tpre <- args[2]; out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
scs <- c(43, 48, 53, 58); ms <- c(0, 0.05, 0.10, 0.25); N <- 250; years <- 30; minAlive <- 10
arms <- data.frame(dir = c(base, paste0(tpre, c(50, 70, 90))),
                   lab = c("Untreated", "Treated, efficacy 50% (SD 20)", "Treated, efficacy 70% (SD 15)", "Treated, efficacy 90% (SD 5)"))

wilson <- function(k, n, z = 1.96) {
  p <- k / n; d <- 1 + z^2 / n; c0 <- (p + z^2 / (2 * n)) / d; h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  pmin(1, pmax(0, c(c0 - h, c0 + h)))
}
yr <- list(); sm <- list()
for (a in seq_len(nrow(arms))) for (i in seq_along(scs)) {
  f <- file.path(arms$dir[a], sprintf("scenario_%04d.rds", scs[i])); if (!file.exists(f)) next
  x <- readRDS(f)
  for (k in names(x$reps)) {
    y <- x$reps[[k]]$yearly; s <- x$reps[[k]]$summary; pad <- rep(NA, years - nrow(y))
    occ <- numeric(years); occ[y$year] <- y$nSpring / N
    yr[[length(yr) + 1]] <- data.frame(arm = arms$lab[a], m = ms[i], rep = k, winters = seq_len(years) - 1,
                                       occ = 100 * occ, survR = c(y$survRealized, pad), surv = c(y$survExpected, pad))
    y30 <- y[y$year == years, ]; y20 <- y[y$year == 20, ]
    sm[[length(sm) + 1]] <- data.frame(arm = arms$lab[a], m = ms[i], extinct = s$extinct, reached = s$reachedBy20,
      yearTarget = s$yearTarget, survY20 = s$survExpectedY20, survY30 = if (nrow(y30)) y30$survExpected else NA,
      GY30 = if (nrow(y30)) y30$meanG else NA, survRealMean = mean(y$survRealized),
      foundersDiedShare = sum(y$nDiedFounder) / sum(y$nDied),
      occY30 = if (nrow(y30)) y30$nSpring / N else 0, minSpring = s$minSpring,
      dmY20 = s$pHomBroodY20, FY20 = s$FpopY20, csdY20 = s$nCsdQueensY20)
  }
}
Y <- do.call(rbind, yr); Sm <- do.call(rbind, sm)

# per-arm, per-m summary table
mn <- function(v) mean(v, na.rm = TRUE); sdv <- function(v) sd(v, na.rm = TRUE)
Tab <- do.call(rbind, lapply(split(Sm, list(Sm$arm, Sm$m), drop = TRUE), function(d) {
  n <- nrow(d); ci <- wilson(sum(d$reached), n)
  data.frame(arm = d$arm[1], m = d$m[1], nReps = n, pExtinct = mean(d$extinct),
             pResistantBy20 = mean(d$reached), pResistantLo = ci[1], pResistantHi = ci[2],
             medianYearResistant = if (any(d$reached)) median(d$yearTarget, na.rm = TRUE) else NA,
             untreatedSurvY20 = mn(d$survY20), untreatedSurvY20SD = sdv(d$survY20),
             untreatedSurvY30 = mn(d$survY30), untreatedSurvY30SD = sdv(d$survY30),
             meanGY30 = mn(d$GY30), realisedSurvMean = mn(d$survRealMean),
             shareDeathsSwarmFounders = mn(d$foundersDiedShare),
             hivesOccupiedY30 = mean(d$occY30), minSpringColonies = mn(d$minSpring),
             dmBroodY20 = mn(d$dmY20), FY20 = mn(d$FY20), csdQueensY20 = mn(d$csdY20))
}))
Tab$arm <- factor(Tab$arm, levels = arms$lab); Tab <- Tab[order(Tab$m, Tab$arm), ]
write.csv(Tab, file.path(out, "FigS3_treatment_summary.csv"), row.names = FALSE)
print(format(Tab, digits = 3), row.names = FALSE)

# yearly means
S <- do.call(rbind, lapply(split(Y, list(Y$arm, Y$m, Y$winters), drop = TRUE), function(d) {
  alive <- !is.na(d$surv)
  data.frame(arm = d$arm[1], m = d$m[1], winters = d$winters[1], nRuns = nrow(d), nAlive = sum(alive),
             occ = mean(d$occ), occS = sd(d$occ), survR = mn(d$survR), survRS = sdv(d$survR),
             surv = mn(d$surv), survS = sdv(d$surv))
}))
S[S$nAlive < minAlive, c("survR", "survRS", "surv", "survS")] <- NA
S <- S[order(S$arm, S$m, S$winters), ]
write.csv(S, file.path(out, "FigS3_treatment_data.csv"), row.names = FALSE)

# figure: rows = measure, columns = outside-drone share, lines = arm
# palette checked with the dataviz validator (light surface): all hard checks pass; the light orange is under 3:1
# contrast, so the plotted values are also written to FigS3_treatment_data.csv
cols <- setNames(c("#2a78d6", "#e5a03a", "#c05a16", "#85350f"), arms$lab)
mLab <- setNames(c("Closed: no outside drones", "5% outside drones", "10% outside drones", "25% outside drones"), ms)
meas <- c(occ = "a  Colonies alive\nin spring\n(% of hives)", survR = "b  Realised\nwinter survival\n(%, with treatment)",
          surv = "c  Untreated\nwinter survival of\nan established\ncolony (%)")
L <- do.call(rbind, lapply(names(meas), function(v) {
  d <- S[, c("arm", "m", "winters")]; d$y <- S[[v]] * (if (v == "occ") 1 else 100); d$meas <- meas[[v]]; d
}))
L <- L[!is.na(L$y), ]
L$arm <- factor(L$arm, levels = arms$lab); L$mF <- factor(mLab[as.character(L$m)], levels = mLab)
L$meas <- factor(L$meas, levels = meas)
ref <- data.frame(meas = factor(meas[["surv"]], levels = meas), y = 80)
th <- theme_classic(base_size = 8) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "grey25", size = 7),
        axis.line = element_line(linewidth = 0.3, colour = "grey40"), axis.ticks = element_line(linewidth = 0.3),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25),
        strip.background = element_blank(), strip.text.x = element_text(face = "bold", hjust = 0, size = 7.5),
        strip.text.y = element_text(hjust = 0, angle = 0, size = 7.5), legend.position = "top",
        legend.justification = "left", legend.title = element_blank(), legend.text = element_text(size = 7.5),
        legend.key.width = unit(8, "mm"), plot.margin = margin(2, 2, 2, 2, "mm"), panel.spacing = unit(3, "mm"))
p <- ggplot(L, aes(winters, y, colour = arm)) +
  geom_hline(data = ref, aes(yintercept = y), colour = "grey45", linewidth = 0.3, linetype = "22") +
  geom_line(linewidth = 0.6) +
  facet_grid(meas ~ mF, switch = "y") +
  scale_colour_manual(values = cols) + guides(colour = guide_legend(nrow = 2)) +
  scale_x_continuous(breaks = c(0, 10, 20, 29), expand = expansion(mult = c(0.01, 0.03))) +
  scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.03))) +
  labs(x = "Winters", y = NULL) + th + theme(strip.placement = "outside")
ggsave(file.path(out, "FigS3_treatment.pdf"), p, width = 180, height = 130, units = "mm")
ggsave(file.path(out, "FigS3_treatment.png"), p, width = 180, height = 130, units = "mm", dpi = 300, bg = "white")
