#!/usr/bin/env Rscript
# Time courses at one swarm-survival setting, panels by apiary size, lines by outside-drone share:
#   1  share of apiaries still alive (at least one colony)
#   2  resistance: expected untreated winter survival of an established colony, mean +/- 1 SD over runs alive
#   3  csd diversity: csd alleles carried by queens, mean +/- 1 SD over runs alive (log scale)
# Reference design otherwise (polygenic, heritability 0.2, no cull, 100,000 csd alleles, common alleles).
#   Rscript time_plots.R resultsDir outDir [swarmSurv=0.3]
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); dir <- args[1]; out <- args[2]; ss <- if (length(args) > 2) as.numeric(args[3]) else 0.3
dir.create(out, showWarnings = FALSE, recursive = TRUE)
Y <- read.csv(file.path(dir, "yearly_by_scenario.csv")); S <- read.csv(file.path(dir, "summary_by_scenario.csv"))
ref <- function(d) d$arch == "polygenic" & d$rQW == 0 & d$h2 == 0.2 & !d$cull & d$nCsdAlleles == 1e5 & d$freq == "common"
Ns <- c(50, 100, 250, 500, 1000); ms <- c(0, 0.02, 0.05, 0.10, 0.25, 0.50)
mCols <- setNames(c("#f0a04b", "#86b6ef", "#4f94e6", "#2a6fc4", "#164e94", "#0b2f5e"), sprintf("%g%%", 100 * ms))
wil <- function(p, n, z = 1.96) { d <- 1 + z^2 / n; c1 <- (p + z^2 / (2 * n)) / d
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d; cbind(lo = pmax(0, c1 - h), hi = pmin(1, c1 + h)) }
theme_t <- theme_classic(base_size = 9) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 8),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3),
        strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 9),
        plot.title = element_text(face = "bold", size = 11), plot.title.position = "plot",
        plot.subtitle = element_text(size = 8.5, colour = "grey25"),
        plot.caption = element_text(size = 7.5, colour = "grey25", hjust = 0), plot.caption.position = "plot",
        legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -5, 0), legend.key.width = unit(7, "mm"), legend.key.height = unit(3.5, "mm"),
        panel.spacing = unit(4.5, "mm"), plot.margin = margin(3, 4, 3, 3, "mm"))

make <- function(sy, tag, wlab) {
  y <- Y[ref(Y) & Y$swarmSurv == ss & Y$sdYear == sy & Y$N %in% Ns & Y$m %in% ms, ]
  n <- S[ref(S) & S$swarmSurv == ss & S$sdYear == sy, c("scenario", "nReps")]
  y <- merge(y, n, by = "scenario")
  y$Nf <- factor(sprintf("%s hives", format(y$N, big.mark = ",", trim = TRUE)),
                 levels = sprintf("%s hives", format(Ns, big.mark = ",", trim = TRUE)))
  y$mF <- factor(sprintf("%g%%", 100 * y$m), levels = names(mCols))
  y <- y[order(y$scenario, y$year), ]
  xs <- function(b) scale_x_continuous(breaks = b, expand = expansion(mult = c(0.02, 0.03)))
  sc <- list(scale_colour_manual(values = mCols, name = "Matings with outside drones"),
             scale_fill_manual(values = mCols, name = "Matings with outside drones"),
             guides(colour = guide_legend(nrow = 1), fill = guide_legend(nrow = 1)), theme_t)
  sub <- sprintf("Swarm-founded colonies survive their first winter at %.1f the rate of established colonies; %s. Heritability 0.2, no treatment.", ss, wlab)
  save <- function(p, name) { f <- sprintf("time_swarm%02.0f_%s_%s.png", 10 * ss, name, tag)
    ggsave(file.path(out, f), p, width = 250, height = 92, units = "mm", dpi = 300, bg = "white"); cat("wrote", f, "\n") }

  # 1 apiary survival (year 0 = all alive)
  ci <- wil(y$pAlive, y$nReps); a <- data.frame(y[, c("scenario", "year", "Nf", "mF")], v = y$pAlive, lo = ci[, "lo"], hi = ci[, "hi"])
  a0 <- a[a$year == 1, ]; a0$year <- 0; a0$v <- 1; a0$lo <- 1; a0$hi <- 1; a <- rbind(a0, a); a <- a[order(a$scenario, a$year), ]
  p1 <- ggplot(a, aes(year, 100 * v, colour = mF, fill = mF, group = mF)) +
    geom_step(linewidth = 0.7, alpha = 0.95) +
    facet_wrap(~Nf, nrow = 1) + sc + xs(c(0, 10, 20, 30)) + scale_y_continuous(limits = c(0, 100), expand = expansion(mult = c(0, 0.03))) +
    labs(title = "1  Apiaries still alive", subtitle = sub, x = "Year without treatment", y = "Apiaries with at least one colony (%)",
         caption = "No bands, to keep the lines readable: a Wilson 95% interval is about 15 points either side at 40 runs and 30 points at 10 runs.\n40 runs per line at 50 to 250 hives (20 at 2% and 50% outside drones), 20 at 500 hives, 10 at 1,000 hives.")
  save(p1, "1_apiary_survival")

  ok <- y$nAlive >= 3
  band <- function(mu, sd, lo0 = -Inf) { sd[is.na(sd)] <- 0; data.frame(v = mu, lo = pmax(mu - sd, lo0), hi = mu + sd) }
  # 2 resistance
  r <- cbind(y[, c("scenario", "year", "Nf", "mF")], band(y$survExpected_mean, y$survExpected_sd, 0))[ok, ]
  p2 <- ggplot(r, aes(year, v, colour = mF, fill = mF, group = mF)) +
    geom_hline(yintercept = 0.8, colour = "grey40", linetype = "22", linewidth = 0.3) +
    geom_ribbon(aes(ymin = lo, ymax = pmin(hi, 1)), alpha = 0.10, colour = NA) + geom_line(linewidth = 0.65) +
    facet_wrap(~Nf, nrow = 1) + sc + xs(c(1, 10, 20, 30)) + scale_y_continuous(limits = c(0.2, 1), breaks = seq(0.2, 1, 0.2), expand = c(0, 0)) +
    labs(title = "2  Resistance", subtitle = sub, x = "Year without treatment", y = "Expected untreated winter survival\nof an established colony",
         caption = "Means over apiaries still alive, bands +/- 1 SD; a line stops when fewer than 3 apiaries are left. Unselected stock starts at 0.30; dashed line at 0.80.")
  save(p2, "2_resistance")

  # 3 csd diversity
  d <- cbind(y[, c("scenario", "year", "Nf", "mF")], band(y$nCsdQueens_mean, y$nCsdQueens_sd, 1))[ok, ]
  p3 <- ggplot(d, aes(year, v, colour = mF, fill = mF, group = mF)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.10, colour = NA) + geom_line(linewidth = 0.65) +
    facet_wrap(~Nf, nrow = 1) + sc + xs(c(1, 10, 20, 30)) +
    scale_y_log10(breaks = c(2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000), labels = function(x) format(x, big.mark = ",", trim = TRUE)) +
    labs(title = "3  Sex-locus (csd) diversity", subtitle = sub, x = "Year without treatment", y = "csd alleles carried by queens\n(log scale)",
         caption = "Means over apiaries still alive, bands +/- 1 SD; a line stops when fewer than 3 apiaries are left. The wider population holds 100,000 alleles, so each queen starts with two unique ones.")
  save(p3, "3_csd_diversity")
}
make(0, "independent_winters", "each colony draws its own winter luck")
make(0.5, "shared_winters", "plus a winter effect shared by the whole apiary")
