#!/usr/bin/env Rscript
# Seeley model figures, mean +/- 1 SD across replicates.
#   Rscript plots.R results [previousResultsDir]
# The optional second directory holds the previous Seeley runs (128 csd alleles, a fixed
# pool of 1,000 feral colonies, no October cutoff) for the before/after figure (fig9).
# (Formerly: the threshold-selection (v2) results for the
# scheme comparison figure.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE)
dir <- args[1]; prevdir <- if (length(args) > 1) args[2] else NULL
S <- read.csv(file.path(dir, "summary_by_scenario.csv"))
Y <- read.csv(file.path(dir, "yearly_by_scenario.csv"))

ink1 <- "#0b0b0b"; ink2 <- "#52514e"; gridc <- "#e6e5e1"; surf <- "#fcfcfb"
ramp <- c("m = 0.00" = "#86b6ef", "m = 0.10" = "#3987e5", "m = 0.25" = "#1c5cab", "m = 0.50" = "#0d366b")
rampN <- c("#86b6ef", "#619fe9", "#3987e5", "#2771ca", "#1c5cab", "#14498b", "#0d366b")   # 7-step ordinal
cat3 <- c("#2a78d6", "#eb6834", "#1baf7a")                                               # categorical slots 1-3
mlab <- function(m) factor(sprintf("m = %.2f", m), levels = names(ramp))
Nbreaks <- c(10, 25, 50, 100, 250, 500, 1000)
Nfmt <- function(n) format(n, big.mark = ",", trim = TRUE)
theme_bee <- theme_minimal(base_size = 10.5) +
  theme(plot.background = element_rect(fill = surf, colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major.y = element_line(colour = gridc, linewidth = 0.3),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        strip.text = element_text(colour = ink1, hjust = 0, face = "bold"),
        plot.title = element_text(colour = ink1, face = "bold"),
        plot.subtitle = element_text(colour = ink2), plot.caption = element_text(colour = ink2, hjust = 0),
        legend.position = "top", legend.justification = "left",
        legend.title = element_text(colour = ink2), legend.text = element_text(colour = ink1),
        panel.spacing = unit(1.1, "lines"))
colScale <- scale_colour_manual(values = ramp, name = "Share of fathers that are feral drones", drop = FALSE)
fillScale <- scale_fill_manual(values = ramp, guide = "none", drop = FALSE)
xN <- scale_x_log10(breaks = Nbreaks, labels = Nfmt(Nbreaks))
save <- function(p, name, w, h) {
  ggsave(file.path(dir, name), p, width = w, height = h, dpi = 160, bg = surf)
  cat("wrote", file.path(dir, name), "\n")
}
isMain <- function(d) d$arch == "polygenic" & d$rQW == 0 & d$h2 == 0.2
scheme <- function(cull) if (cull) "Seeley model with worst-offender cull" else "Seeley model (natural selection only)"
repsNote <- function(d) {
  r <- sort(unique(d$nReps))
  if (length(r) == 1) sprintf("%d replicates per point", r) else
    sprintf("%d replicates per point (%d for N >= 500)", max(r), min(r))
}
msdPanel <- function(d, col, lab, scale = 1) {
  mu <- d[[paste0(col, "_mean")]]; s <- d[[paste0(col, "_sd")]]; s[is.na(s)] <- 0
  data.frame(N = d$N, m = d$m, panel = lab, y = mu * scale, lo = pmax((mu - s) * scale, 0), hi = (mu + s) * scale)
}
propPanel <- function(d, col, lab) data.frame(N = d$N, m = d$m, panel = lab, y = d[[col]], lo = NA_real_, hi = NA_real_)
dodge <- position_dodge(width = 0.09)
dmBad <- 0.05   # a colony is "bad" above this share of diploid-male brood

for (cl in c(FALSE, TRUE)) {
  sfx <- if (cl) "_cull" else "_nocull"
  main <- S[isMain(S) & S$cull == cl, ]; mainY <- Y[isMain(Y) & Y$cull == cl, ]
  if (!nrow(main)) next
  sub <- sprintf("%s.\n100,000 csd alleles in the population; the apiary samples its founders from it; feral drones always carry all 100,000.\nColonies above 5 mites/100 bees in October die, on top of the Underwood winter rule.\nPolygenic (1,000 QTL, common alleles), heritability 0.2, queen-worker r = 0; %s",
                 scheme(cl), repsNote(main))

  # ---- Figure 1: year-20 outcomes against apiary size ---------------------------------
  labs1 <- c("A. Untreated survival", "B. October mites per 100 bees",
             "C. Lowest spring colony count over 20 years (% of hives)", "D. Inbreeding (loss of heterozygosity, F)",
             "E. csd alleles in queens (100,000 in the population)", "F. Homozygous (diploid-male) brood (%)",
             "G. Colonies with > 5% diploid-male brood (%)", "H. Favourable QTL alleles lost (%)",
             "I. Reached 80% untreated survival by year 20", "J. Apiary went extinct by year 20")
  L <- rbind(msdPanel(main, "survExpected", labs1[1]), msdPanel(main, "meanMites", labs1[2]),
             msdPanel(main, "minSpringShare", labs1[3], 100), msdPanel(main, "Fpop", labs1[4]),
             msdPanel(main, "nCsdQueens", labs1[5]), msdPanel(main, "pHomBrood", labs1[6], 100),
             msdPanel(main, "pColoniesDM5", labs1[7], 100), msdPanel(main, "propQtlLost", labs1[8], 100),
             propPanel(main, "pReachTarget", labs1[9]), propPanel(main, "pExtinct", labs1[10]))
  L$panel <- factor(L$panel, levels = labs1); L$mLab <- mlab(L$m)
  nR <- max(main$nReps)
  p1 <- ggplot(L, aes(N, y, colour = mLab, group = mLab)) +
    geom_hline(data = data.frame(panel = factor(labs1[c(1, 6)], levels = labs1), yi = c(0.8, 100 * dmBad)),
               aes(yintercept = yi), linetype = "22", linewidth = 0.4, colour = ink2) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.45, position = dodge, na.rm = TRUE) +
    geom_line(linewidth = 0.6, position = dodge, na.rm = TRUE) +
    geom_point(size = 1.9, stroke = 0, position = dodge, na.rm = TRUE) +
    facet_wrap(~panel, ncol = 2, scales = "free_y") + xN + colScale +
    labs(x = "Hives in the apiary (N)", y = NULL,
         title = "Outcomes after 20 years by apiary size and feral gene flow", subtitle = sub,
         caption = paste0("A-H: mean +/- 1 SD across replicates still alive at year 20. I-J: share of replicates ",
                          "(0 of ", nR, " has a 95% upper bound of ", round(1 - 0.025^(1 / nR), 2), ").\nDashed lines: 80% survival target (A), 5% diploid-male limit (F).\n",
                          "Colonies reproduce only by swarming; new queens are daughters of their own colony; ",
                          "drone output follows colony strength; no treatment.")) +
    theme_bee
  save(p1, sprintf("fig1_year20_by_size%s.png", sfx), 9.5, 15)

  # ---- Figures 2-4: trajectories --------------------------------------------------------
  traj <- function(var, ylab, title, file, scale = 1, hline = NULL) {
    d <- mainY
    d$y <- d[[paste0(var, "_mean")]] * scale; d$sd <- d[[paste0(var, "_sd")]] * scale
    d$sd[is.na(d$sd)] <- 0
    d$mLab <- mlab(d$m); d$Nlab <- factor(paste0("N = ", Nfmt(d$N)), levels = paste0("N = ", Nfmt(Nbreaks)))
    p <- ggplot(d, aes(year, y, colour = mLab, fill = mLab, group = mLab)) +
      { if (!is.null(hline)) geom_hline(yintercept = hline, linetype = "22", linewidth = 0.4, colour = ink2) } +
      geom_ribbon(aes(ymin = pmax(y - sd, 0), ymax = y + sd), alpha = 0.13, colour = NA) +
      geom_line(linewidth = 0.65) +
      facet_wrap(~Nlab, ncol = 4) + colScale + fillScale +
      scale_x_continuous(breaks = c(1, 5, 10, 15, 20)) +
      labs(x = "Year", y = ylab, title = title, subtitle = sub,
           caption = "Line = mean, band = +/- 1 SD across replicates still alive that year; extinct apiaries drop out (fig1 panel J).") +
      theme_bee
    save(p, sprintf(file, sfx), 10, 6.2)
  }
  traj("survExpected", "Untreated survival", "Untreated survival over time", "fig2_survival_trajectory%s.png", hline = 0.8)
  mainY$springShare_mean <- mainY$nSpring_mean / mainY$N; mainY$springShare_sd <- mainY$nSpring_sd / mainY$N
  traj("springShare", "Colonies alive in spring (% of hives)",
       "Colonies surviving each winter, before swarms refill the apiary", "fig3_spring_colonies%s.png", scale = 100)
  traj("meanMites", "October mites per 100 bees", "October mite load over time", "fig4_mites_trajectory%s.png", hline = 1)

  # ---- Figure 7: inbreeding and csd over 20 years, one line per apiary size ----------------
  rows <- c("A. Inbreeding (F)", "B. csd alleles in queens", "C. Diploid-male brood (%)", "D. Colonies > 5% diploid males (%)")
  Ns <- sort(unique(mainY$N)); rN <- setNames(rampN[seq_along(Ns)], paste0("N = ", Nfmt(Ns)))
  long <- rbind(
    data.frame(mainY[c("year", "N", "m")], metric = rows[1], y = mainY$Fpop_mean, sd = mainY$Fpop_sd),
    data.frame(mainY[c("year", "N", "m")], metric = rows[2], y = mainY$nCsdQueens_mean, sd = mainY$nCsdQueens_sd),
    data.frame(mainY[c("year", "N", "m")], metric = rows[3], y = 100 * mainY$pHomBrood_mean, sd = 100 * mainY$pHomBrood_sd),
    data.frame(mainY[c("year", "N", "m")], metric = rows[4], y = 100 * mainY$pColoniesDM5_mean, sd = 100 * mainY$pColoniesDM5_sd))
  long$metric <- factor(long$metric, levels = rows); long$sd[is.na(long$sd)] <- 0
  long$Nlab <- factor(paste0("N = ", Nfmt(long$N)), levels = names(rN))
  long$hi <- ifelse(long$metric == rows[4], pmin(long$y + long$sd, 100), long$y + long$sd)
  long$mLab <- factor(sprintf("Feral drone share m = %.2f", long$m))
  p7 <- ggplot(long, aes(year, y, colour = Nlab, fill = Nlab, group = Nlab)) +
    geom_hline(data = data.frame(metric = factor(rows[3], levels = rows), yi = 100 * dmBad), aes(yintercept = yi),
               linetype = "22", linewidth = 0.4, colour = ink2) +
    geom_ribbon(aes(ymin = pmax(y - sd, 0), ymax = hi), alpha = 0.12, colour = NA) +
    geom_line(linewidth = 0.65) +
    facet_grid(metric ~ mLab, scales = "free_y", switch = "y") +
    scale_colour_manual(values = rN, name = "Hives in the apiary") + scale_fill_manual(values = rN, guide = "none") +
    scale_x_continuous(breaks = c(1, 5, 10, 15, 20)) +
    guides(colour = guide_legend(nrow = 1, override.aes = list(linewidth = 1.2))) +
    labs(x = "Year", y = NULL, title = "Inbreeding and csd diversity over 20 years, by apiary size", subtitle = sub,
         caption = paste0("Line = mean, band = +/- 1 SD across replicates still alive that year. F = loss of neutral heterozygosity relative to the founders.\n",
                          "B: N queens can carry at most 2N of the 100,000 csd alleles in the population, so small apiaries start lower. ",
                          "C: share of brood homozygous at csd (diploid males); dashed line = 5% limit. D: share of colonies above that limit.")) +
    theme_bee + theme(strip.placement = "outside", strip.text.y = element_text(hjust = 0.5))
  save(p7, sprintf("fig7_inbreeding_csd_by_size%s.png", sfx), 12, 12)

  # ---- Figure 8: diploid-male production against the 5% limit ----------------------------------
  rows8 <- c("A. Colonies with > 5% diploid-male brood (%)", "B. Diploid-male share of a colony's brood (%)",
             "C. Apiaries averaging > 5% diploid-male brood")
  L8 <- rbind(msdPanel(main, "pColoniesDM5", rows8[1], 100), msdPanel(main, "pHomBrood", rows8[2], 100),
              data.frame(N = main$N, m = main$m, panel = rows8[3], y = main$pApiaryOver5,
                         lo = main$pApiaryOver5Lo, hi = main$pApiaryOver5Hi))
  L8$panel <- factor(L8$panel, levels = rows8); L8$mLab <- mlab(L8$m)
  L8$hi[L8$panel != rows8[3]] <- pmin(L8$hi[L8$panel != rows8[3]], 100)
  y1 <- mainY[mainY$year == 1, ]
  ref <- data.frame(panel = factor(rows8[1:2], levels = rows8),
                    y = c(100 * mean(y1$pColoniesDM5_mean), 100 * mean(y1$pHomBrood_mean)))
  ref$lab <- sprintf("Year 1: %.1f%%", ref$y)
  lim <- data.frame(panel = factor(rows8[2], levels = rows8), y = 100 * dmBad, lab = "5% limit")
  p8 <- ggplot(L8, aes(N, y, colour = mLab, group = mLab)) +
    geom_hline(data = ref, aes(yintercept = y), linetype = "13", linewidth = 0.4, colour = ink2) +
    geom_text(data = ref, aes(x = 10, y = y, label = lab), inherit.aes = FALSE, hjust = 0, vjust = -0.5, size = 3, colour = ink2) +
    geom_hline(data = lim, aes(yintercept = y), linetype = "22", linewidth = 0.5, colour = ink1) +
    geom_text(data = lim, aes(x = 1000, y = y, label = lab), inherit.aes = FALSE, hjust = 1, vjust = -0.5, size = 3, colour = ink1) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.45, position = dodge, na.rm = TRUE) +
    geom_line(linewidth = 0.6, position = dodge, na.rm = TRUE) + geom_point(size = 2, stroke = 0, position = dodge, na.rm = TRUE) +
    facet_wrap(~panel, ncol = 3, scales = "free_y") + xN +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) + colScale +
    labs(x = "Hives in the apiary (N)", y = NULL,
         title = "Diploid-male production after 20 years, against a 5% limit", subtitle = sub,
         caption = paste0("A: share of colonies whose brood is more than 5% csd-homozygous (with ~15 fathers, at least 2 of the queen's mates share one of her csd alleles). ",
                          "B: share of fertilised eggs that are csd-homozygous.\n",
                          "A-B: mean +/- 1 SD across replicates still alive at year 20; dotted line = year 1. ",
                          "C: share of replicates whose apiary-wide average is above 5%, with Wilson 95% intervals.")) +
    theme_bee
  save(p8, sprintf("fig8_diploid_males_by_size%s.png", sfx), 14, 5.6)
}

# ---- Figure 6: architecture and heritability at N = 100 (no cull) ----------------------------
C <- S[S$N == 100 & S$m %in% c(0.10, 0.25) & !S$cull, ]
if (nrow(C) > 4) {
  C$archLab <- factor(paste0(C$arch, ", queen-worker r = ", C$rQW),
                      levels = c("polygenic, queen-worker r = 0", "polygenic, queen-worker r = -0.5",
                                 "oligogenic, queen-worker r = 0", "oligogenic, queen-worker r = -0.5"))
  C$mLab <- mlab(C$m)
  K <- rbind(
    data.frame(C[c("h2", "archLab", "mLab")], metric = "Untreated survival, year 20 (mean +/- SD)",
               y = C$survExpected_mean, lo = C$survExpected_mean - C$survExpected_sd, hi = C$survExpected_mean + C$survExpected_sd),
    data.frame(C[c("h2", "archLab", "mLab")], metric = "Reached 80% by year 20 (Wilson 95% CI)",
               y = C$pReachTarget, lo = C$pReachLo, hi = C$pReachHi))
  dd <- position_dodge(width = 0.025)
  p6 <- ggplot(K, aes(h2, y, colour = mLab, group = mLab)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.45, position = dd) +
    geom_line(linewidth = 0.6, position = dd) + geom_point(size = 2, stroke = 0, position = dd) +
    facet_grid(metric ~ archLab, scales = "free_y", switch = "y") +
    scale_x_continuous(breaks = c(0.1, 0.2, 0.3)) +
    scale_colour_manual(values = ramp, limits = levels(droplevels(C$mLab)), name = "Share of fathers that are feral drones") +
    labs(x = "Heritability of October mite count", y = NULL, title = "Heritability and architecture at N = 100 (Seeley model, no cull)",
         subtitle = sprintf("Common alleles; %d replicates per point", max(C$nReps))) +
    theme_bee + theme(strip.placement = "outside", strip.text.y = element_text(hjust = 0.5))
  save(p6, "fig6_contrasts_N100.png", 11, 6.5)
}

# ---- Figure 9: this run versus the previous Seeley runs -----------------------------------
if (!is.null(prevdir)) {
  R0 <- read.csv(file.path(prevdir, "summary_by_scenario.csv")); R0 <- R0[isMain(R0), ]
  M <- S[isMain(S), ]
  M$run <- "100,000 csd alleles, 5% cutoff"; R0$run <- "128 csd alleles, 1,000 feral colonies"
  cols <- c("N", "m", "cull", "run", "pExtinct", "survExpected_mean", "survExpected_sd", "nCsdQueens_mean", "nCsdQueens_sd",
            "pHomBrood_mean", "pHomBrood_sd")
  B <- rbind(M[cols], R0[cols])
  lv9 <- c("No cull, 128 csd alleles, 1,000 feral colonies", "No cull, 100,000 csd alleles, 5% cutoff",
           "With cull, 128 csd alleles, 1,000 feral colonies", "With cull, 100,000 csd alleles, 5% cutoff")
  B$series <- factor(paste0(ifelse(B$cull, "With cull, ", "No cull, "), B$run), levels = lv9)
  rows9 <- c("Untreated survival", "Apiary went extinct", "csd alleles in queens", "Diploid-male brood (%)")
  P9 <- rbind(
    data.frame(B[c("N", "m", "series")], metric = rows9[1], y = B$survExpected_mean,
               lo = B$survExpected_mean - B$survExpected_sd, hi = B$survExpected_mean + B$survExpected_sd),
    data.frame(B[c("N", "m", "series")], metric = rows9[2], y = B$pExtinct, lo = NA, hi = NA),
    data.frame(B[c("N", "m", "series")], metric = rows9[3], y = B$nCsdQueens_mean,
               lo = B$nCsdQueens_mean - B$nCsdQueens_sd, hi = B$nCsdQueens_mean + B$nCsdQueens_sd),
    data.frame(B[c("N", "m", "series")], metric = rows9[4], y = 100 * B$pHomBrood_mean,
               lo = 100 * (B$pHomBrood_mean - B$pHomBrood_sd), hi = 100 * (B$pHomBrood_mean + B$pHomBrood_sd)))
  P9$metric <- factor(P9$metric, levels = rows9); P9$lo <- pmax(P9$lo, 0)
  P9$mLab <- factor(sprintf("Feral drone share m = %.2f", P9$m))
  sCol <- setNames(c(cat3[1], cat3[1], cat3[2], cat3[2]), lv9)
  sLty <- setNames(c("22", "solid", "22", "solid"), lv9)
  p9 <- ggplot(P9, aes(N, y, colour = series, linetype = series, group = series)) +
    geom_hline(data = data.frame(metric = factor(rows9[c(1, 4)], levels = rows9), yi = c(0.8, 100 * dmBad)), aes(yintercept = yi),
               linetype = "13", linewidth = 0.4, colour = ink2) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.45, linetype = "solid", position = dodge, na.rm = TRUE) +
    geom_line(linewidth = 0.6, position = dodge, na.rm = TRUE) + geom_point(size = 1.8, stroke = 0, position = dodge, na.rm = TRUE) +
    facet_grid(metric ~ mLab, scales = "free_y", switch = "y") + xN +
    scale_colour_manual(values = sCol, name = NULL) + scale_linetype_manual(values = sLty, name = NULL) +
    guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
    labs(x = "Hives in the apiary (N)", y = NULL, title = "This run versus the previous Seeley runs",
         subtitle = "Polygenic, heritability 0.2, queen-worker r = 0. Solid: 100,000 csd alleles, 5% October cutoff. Dashed: previous runs",
         caption = paste0("Mean +/- 1 SD across replicates still alive at year 20; extinction is the share of replicates. Dotted lines: 80% target, 5% diploid-male limit.\n",
                          "All rows are year 20. Previous runs: 128 csd alleles, feral drones from a fixed pool of 1,000 colonies, Underwood rule only.")) +
    theme_bee + theme(strip.placement = "outside", strip.text.y = element_text(hjust = 0.5), legend.key.width = unit(2, "lines"))
  save(p9, "fig9_vs_previous.png", 13, 10)
}

# ---- Figure 10: where both goals are met (80% survival and < 5% diploid-male brood) ----------
M <- S[isMain(S), ]
if (nrow(M) && "pColoniesDM5_mean" %in% names(M)) {
  okS <- M$survExpected_mean >= 0.8; okD <- M$pHomBrood_mean < dmBad
  lv10 <- c("Both met", "Survival only (diploid males > 5%)", "Diploid males only (survival < 80%)", "Neither")
  M$status <- factor(ifelse(okS & okD, lv10[1], ifelse(okS, lv10[2], ifelse(okD, lv10[3], lv10[4]))), levels = lv10)
  M$lab <- sprintf("%.2f\n%.1f%%", M$survExpected_mean, 100 * M$pHomBrood_mean)
  M$Nf <- factor(Nfmt(M$N), levels = Nfmt(Nbreaks)); M$mf <- factor(sprintf("%.2f", M$m))
  M$cullLab <- factor(ifelse(M$cull, "With worst-offender cull", "Natural selection only"),
                      levels = c("Natural selection only", "With worst-offender cull"))
  p10 <- ggplot(M, aes(Nf, mf, fill = status)) +
    geom_tile(colour = surf, linewidth = 1.2) +
    geom_text(aes(label = lab, colour = status %in% lv10[1:2]), size = 3, lineheight = 0.9, show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "#ffffff", `FALSE` = ink1)) +
    scale_fill_manual(values = setNames(c(cat3[3], cat3[1], cat3[2], gridc), lv10), name = NULL, drop = FALSE) +
    facet_wrap(~cullLab, ncol = 2) +
    labs(x = "Hives in the apiary (N)", y = "Share of fathers that are feral drones (m)",
         title = "Where both goals are met after 20 years",
         subtitle = "Goals: mean untreated survival >= 80% and mean diploid-male brood < 5%. Seeley model, polygenic, heritability 0.2, queen-worker r = 0",
         caption = paste0("Cell text: mean year-20 untreated survival (top) and mean share of brood that is diploid male (bottom), across replicates still alive.\n",
                          "Colours use unrounded means, so cells showing 0.80 can fall on either side of the target. Borderline cells reach 80% in only some replicates (summary CSV, pReachTarget).")) +
    theme_bee + theme(panel.grid.major.y = element_blank(), legend.position = "top")
  save(p10, "fig10_goals_met.png", 12, 4.8)
}
