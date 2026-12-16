#!/usr/bin/env Rscript
# Version 5 figures (persistence under natural selection). Means are +/- 1 SD across replicates;
# probabilities carry Wilson 95% intervals.
#   Rscript plots.R resultsDir
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); dir <- args[1]
S <- read.csv(file.path(dir, "summary_by_scenario.csv"))
Y <- read.csv(file.path(dir, "yearly_by_scenario.csv"))

ink1 <- "#0b0b0b"; ink2 <- "#52514e"; gridc <- "#e6e5e1"; surf <- "#fcfcfb"
rampN <- c("#86b6ef", "#619fe9", "#3987e5", "#2771ca", "#1c5cab", "#14498b", "#0d366b")   # 7-step ordinal
cat3 <- c("#2a78d6", "#eb6834", "#1baf7a")                                               # categorical slots 1-3
mLevels <- c(0, 0.02, 0.05, 0.10, 0.25, 0.50)
mCols <- setNames(rampN[c(1, 2, 3, 5, 6, 7)], sprintf("%g%%", 100 * mLevels))
mlab <- function(m) factor(sprintf("%g%%", 100 * m), levels = names(mCols))
pLevels <- c("1.0, independent winters (version 4)", "0.5, independent winters", "0.5, shared bad winters",
             "0.3, independent winters", "0.3, shared bad winters")
plab <- function(d) factor(sprintf("%.1f, %s%s", d$swarmSurv, ifelse(d$sdYear > 0, "shared bad winters", "independent winters"),
                                   ifelse(d$swarmSurv == 1, " (version 4)", "")), levels = pLevels)
pCols <- setNames(rampN[c(1, 3, 4, 6, 7)], pLevels)
Nbreaks <- c(10, 25, 50, 100, 250, 500, 1000)
xN <- scale_x_log10(breaks = Nbreaks, labels = format(Nbreaks, big.mark = ",", trim = TRUE))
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
save <- function(p, name, w, h) {
  ggsave(file.path(dir, name), p, width = w, height = h, dpi = 160, bg = surf); cat("wrote", name, "\n") }
wil <- function(p, n, z = 1.96) { d <- 1 + z^2 / n; c1 <- (p + z^2 / (2 * n)) / d
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d; cbind(lo = pmax(0, c1 - h), hi = pmin(1, c1 + h)) }
S$persist <- plab(S); Y$persist <- plab(Y); S$mF <- mlab(S$m); Y$mF <- mlab(Y$m)
ref <- function(d) d$arch == "polygenic" & d$rQW == 0 & d$h2 == 0.2 & !d$cull & d$nCsdAlleles == 1e5 & d$freq == "common"
A <- S[ref(S) & S$block %in% c("A", "D", "E"), ]; AY <- Y[ref(Y) & Y$block %in% c("A", "D", "E"), ]
dodge <- position_dodge(width = 0.07)
capRef <- "Reference design: polygenic, heritability 0.2, no cull, 100,000 csd alleles, common alleles. 30-year runs."
mScale <- scale_colour_manual(values = mCols, name = "Share of fathers that are feral drones", drop = TRUE)
pScale <- scale_colour_manual(values = pCols, name = "Swarm first-winter survival (relative to established), winters")

probPlot <- function(d, col, colour, scale, facet, title, ylab, sub = NULL, cap = capRef) {
  ci <- wil(d[[col]], d$nReps); d$y <- d[[col]]; d$lo <- ci[, "lo"]; d$hi <- ci[, "hi"]
  ggplot(d, aes(N, y, colour = .data[[colour]], group = .data[[colour]])) +
    geom_linerange(aes(ymin = lo, ymax = hi), position = dodge, linewidth = 0.4, alpha = 0.55) +
    geom_line(position = dodge, linewidth = 0.8) + geom_point(position = dodge, size = 1.9) +
    facet_wrap(as.formula(paste("~", facet)), nrow = 1) + xN + scale + theme_bee +
    scale_y_continuous(limits = c(0, 1), labels = function(x) paste0(100 * x, "%")) +
    labs(title = title, subtitle = sub, x = "Hives in the apiary (log scale)", y = ylab, caption = cap) +
    guides(colour = guide_legend(nrow = 1))
}
meanPlot <- function(d, col, colour, scale, facet, title, ylab, mult = 1, hline = NULL, logy = FALSE, sub = NULL, cap = capRef) {
  mu <- d[[paste0(col, "_mean")]]; s <- d[[paste0(col, "_sd")]]; s[is.na(s)] <- 0
  d$y <- mu * mult; d$lo <- pmax((mu - s) * mult, if (logy) 1 else 0); d$hi <- (mu + s) * mult
  p <- ggplot(d, aes(N, y, colour = .data[[colour]], group = .data[[colour]]))
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, colour = ink2, linetype = "22", linewidth = 0.4)
  p <- p + geom_linerange(aes(ymin = lo, ymax = hi), position = dodge, linewidth = 0.4, alpha = 0.55) +
    geom_line(position = dodge, linewidth = 0.8) + geom_point(position = dodge, size = 1.9) +
    facet_wrap(as.formula(paste("~", facet)), nrow = 1) + xN + scale + theme_bee +
    labs(title = title, subtitle = sub, x = "Hives in the apiary (log scale)", y = ylab, caption = cap) +
    guides(colour = guide_legend(nrow = 1))
  if (logy) p + scale_y_log10() else p
}
wrapP <- function(d) { levels(d$persist) <- gsub(", ", ",\n", levels(d$persist)); d }
main4 <- function(d) d[d$m %in% c(0, 0.05, 0.10, 0.25), ]

# fig1: die-out within 30 years, by migration panel, one line per persistence setting
d <- main4(A); d$panel <- factor(sprintf("%g%% feral drones", 100 * d$m), levels = sprintf("%g%% feral drones", 100 * c(0, 0.05, 0.10, 0.25)))
save(probPlot(d, "pExtinct", "persist", pScale, "panel", "Apiaries that die out within 30 years",
              "Share of runs (Wilson 95% interval)") + guides(colour = guide_legend(nrow = 2)), "fig1_dieout_by_size.png", 11, 4.6)
# fig2: persists and reaches 80% by year 20, panels = persistence, lines = migration
d <- wrapP(A)
save(probPlot(d, "pPersistAndReach", "mF", mScale, "persist", "Apiaries that persist and reach 80% untreated winter survival by year 20",
              "Share of runs (Wilson 95% interval)"), "fig2_persist_and_reach.png", 12.5, 4.6)
# fig3: resistance at year 20 and year 30
save(meanPlot(d, "survExpectedY20", "mF", mScale, "persist", "Untreated winter survival at year 20 (surviving apiaries; start 0.30)",
              "Expected survival of an established colony", hline = 0.8) + coord_cartesian(ylim = c(0.3, 1)), "fig3_survival_year20.png", 12.5, 4.6)
save(meanPlot(d, "survExpected", "mF", mScale, "persist", "Untreated winter survival at year 30 (surviving apiaries; start 0.30)",
              "Expected survival of an established colony", hline = 0.8) + coord_cartesian(ylim = c(0.3, 1)), "fig3b_survival_year30.png", 12.5, 4.6)
# fig4-6: sex locus and inbreeding at year 20
save(meanPlot(d, "pHomBroodY20", "mF", mScale, "persist", "Diploid-male (csd-homozygous) brood at year 20",
              "Share of brood (%)", mult = 100, hline = 5), "fig4_diploid_male_brood.png", 12.5, 4.6)
save(meanPlot(d, "nCsdQueensY20", "mF", mScale, "persist", "csd alleles carried by queens at year 20 (founders carry up to 2 per hive)",
              "csd alleles (log scale)", logy = TRUE), "fig5_csd_alleles.png", 12.5, 4.6)
save(meanPlot(d, "FpopY20", "mF", mScale, "persist", "Inbreeding at year 20", "F (loss of expected heterozygosity)"), "fig6_inbreeding.png", 12.5, 4.6)
save(meanPlot(d, "minSpring", "mF", mScale, "persist", "Depth of the crash: lowest spring colony count in 30 years (all runs)",
              "Colonies (log scale)", logy = TRUE), "fig7_lowest_spring_count.png", 12.5, 4.6)

# fig8: trajectories at 250 and 1,000 hives, closed and 5% feral
tr <- AY[AY$N %in% c(100, 250, 1000) & AY$m %in% c(0, 0.05), ]
tr$panel <- factor(sprintf("%s hives, %g%% feral", format(tr$N, big.mark = ",", trim = TRUE), 100 * tr$m),
                   levels = as.vector(t(outer(c("100", "250", "1,000"), c(0, 5), function(n, m) sprintf("%s hives, %g%% feral", n, m)))))
trajPlot <- function(col, title, ylab, mult = 1, hline = NULL, share = FALSE) {
  mu <- tr[[paste0(col, "_mean")]]; s <- tr[[paste0(col, "_sd")]]; s[is.na(s)] <- 0
  k <- if (share) 1 / tr$N else 1
  z <- transform(tr, y = mu * mult * k, lo = pmax(mu - s, 0) * mult * k, hi = (mu + s) * mult * k)
  p <- ggplot(z, aes(year, y, colour = persist, fill = persist, group = persist))
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, colour = ink2, linetype = "22", linewidth = 0.4)
  p + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.10, colour = NA) + geom_line(linewidth = 0.8) +
    facet_wrap(~panel, nrow = 1) + pScale + scale_fill_manual(values = pCols, guide = "none") + theme_bee +
    labs(title = title, x = "Year", y = ylab, caption = paste(capRef, "Bands are +/- 1 SD across runs still alive.")) +
    guides(colour = guide_legend(nrow = 2))
}
save(trajPlot("nSpring", "Colonies alive in spring, as a share of hives", "Share of hives occupied in spring", share = TRUE), "fig8_spring_colonies_by_year.png", 13, 4.8)
save(trajPlot("survExpected", "Untreated winter survival by year", "Expected survival of an established colony", hline = 0.8), "fig9_survival_by_year.png", 13, 4.8)
save(trajPlot("nCsdQueens", "csd alleles carried by queens by year", "csd alleles") + scale_y_log10(), "fig10_csd_by_year.png", 13, 4.8)
save(trajPlot("pHomBrood", "Diploid-male brood by year", "Share of brood (%)", mult = 100, hline = 5), "fig11_diploid_males_by_year.png", 13, 4.8)
save(trajPlot("Fpop", "Inbreeding by year", "F"), "fig12_inbreeding_by_year.png", 13, 4.8)

# contrasts against the reference: one categorical factor at a time
contrast <- function(sel, labs3, name, title, cols = c("pExtinct", "pPersistAndReach"), keepM = c(0, 0.10), keepP = NULL) {
  d <- S[sel & S$m %in% keepM, ]
  if (!is.null(keepP)) d <- d[as.integer(d$persist) %in% keepP, ]
  if (!nrow(d)) return(invisible())
  d$grp <- labs3(d); d <- wrapP(d)
  d$panel <- interaction(sprintf("%g%% feral", 100 * d$m), d$persist, sep = "\n", lex.order = TRUE)
  sc <- scale_colour_manual(values = setNames(cat3[seq_along(levels(d$grp))], levels(d$grp)), name = NULL)
  ylabs <- c(pExtinct = "Dies out within 30 years", pPersistAndReach = "Persists and reaches 80% by year 20")
  for (cc in cols) save(probPlot(d, cc, "grp", sc, "panel", paste0(title, ": ", tolower(ylabs[[cc]])), "Share of runs (Wilson 95% interval)",
                                 cap = "Everything not named in the legend is at the reference design. 30-year runs.") +
                          theme(strip.text = element_text(size = 7.5)),
                        sprintf("%s_%s.png", name, if (cc == "pExtinct") "dieout" else "persist_reach"), 14, 4.8)
  invisible(d)
}
base <- S$arch == "polygenic" & S$rQW == 0 & !S$cull & S$nCsdAlleles == 1e5 & S$freq == "common" & S$block %in% c("A", "B")
contrast(base, function(d) factor(sprintf("Heritability %.1f", d$h2)), "fig13_heritability", "Heritability", keepM = c(0, 0.05), keepP = c(1, 3, 5))
contrast(base, function(d) factor(sprintf("Heritability %.1f", d$h2)), "fig13b_heritability_m10", "Heritability, 10% feral drones", keepM = 0.10)
cl <- S$arch == "polygenic" & S$rQW == 0 & S$h2 == 0.2 & S$nCsdAlleles == 1e5 & S$freq == "common" & S$block %in% c("A", "C")
contrast(cl, function(d) factor(ifelse(d$cull, "Worst mite colonies removed each spring", "No cull"), levels = c("No cull", "Worst mite colonies removed each spring")),
         "fig14_cull", "Worst-offender cull", keepM = c(0, 0.10), keepP = c(1, 3, 5))
ar <- S$h2 == 0.2 & !S$cull & S$nCsdAlleles == 1e5 & S$freq == "common" & S$block %in% c("A", "F") & S$N %in% c(100, 250, 500) & S$rQW == 0
contrast(ar, function(d) factor(ifelse(d$arch == "polygenic", "1,000 QTL", "10 QTL"), levels = c("1,000 QTL", "10 QTL")), "fig15_architecture", "Number of QTL", keepP = c(1, 2, 5))
qw <- S$h2 == 0.2 & !S$cull & S$nCsdAlleles == 1e5 & S$freq == "common" & S$block %in% c("A", "F") & S$N %in% c(100, 250, 500) & S$arch == "polygenic"
contrast(qw, function(d) factor(sprintf("Queen-worker correlation %g", d$rQW), levels = c("Queen-worker correlation 0", "Queen-worker correlation -0.5")),
         "fig16_queen_worker_r", "Queen-worker correlation", keepP = c(1, 2, 5))
fr <- S$h2 == 0.2 & !S$cull & S$nCsdAlleles == 1e5 & S$arch == "polygenic" & S$rQW == 0 & S$block %in% c("A", "H") & S$N %in% c(100, 250, 1000)
contrast(fr, function(d) factor(ifelse(d$freq == "common", "Common alleles (0.05-0.95)", "Rare alleles (0.01-0.10)")), "fig17_rare_alleles", "Starting allele frequency", keepP = c(1, 2, 5))

# csd 128 vs 100,000: diploid-male brood and csd alleles
cs <- S[S$h2 == 0.2 & !S$cull & S$freq == "common" & S$arch == "polygenic" & S$rQW == 0 & S$block %in% c("A", "G") &
          S$m %in% c(0, 0.05, 0.10) & as.integer(S$persist) %in% c(1, 2, 5), ]
if (any(cs$block == "G")) {
  cs$grp <- factor(ifelse(cs$nCsdAlleles == 128, "128 csd alleles", "100,000 csd alleles"), levels = c("100,000 csd alleles", "128 csd alleles"))
  cs <- wrapP(cs); cs$panel <- interaction(sprintf("%g%% feral", 100 * cs$m), cs$persist, sep = "\n", lex.order = TRUE)
  sc <- scale_colour_manual(values = setNames(cat3[1:2], levels(cs$grp)), name = NULL)
  save(meanPlot(cs, "pHomBroodY20", "grp", sc, "panel", "csd alleles in the wider population: diploid-male brood at year 20", "Share of brood (%)",
                mult = 100, hline = 5, cap = "Everything else at the reference design.") + theme(strip.text = element_text(size = 7.5)),
       "fig18_csd128_diploid_males.png", 14, 4.8)
}
