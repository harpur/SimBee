#!/usr/bin/env Rscript
# Draft main-text figures in journal format (180 mm wide, 8 pt, vector PDF + 600 dpi PNG, no in-figure titles).
#   Fig 2  dynamics of the crash and recovery (one apiary size, three swarm-survival settings)
#   Fig 3  outcome map: probability of ending resistant with a healthy sex locus
#   Fig 4  gene-flow trade-off: resistance, diploid-male brood and overall success against outside-drone share
# Needs summary_by_scenario.csv, yearly_by_scenario.csv (aggregate.R) and fate_by_scenario.csv (fate.R).
#   Rscript paper_figures.R resultsDir outDir
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); dir <- args[1]; out <- args[2]; dir.create(out, showWarnings = FALSE, recursive = TRUE)
S <- read.csv(file.path(dir, "summary_by_scenario.csv"))
Y <- read.csv(file.path(dir, "yearly_by_scenario.csv"))
Fa <- read.csv(file.path(dir, "fate_by_scenario.csv"), check.names = FALSE)
mm <- 1 / 25.4
ref <- function(d) d$arch == "polygenic" & d$rQW == 0 & d$h2 == 0.2 & !d$cull & d$nCsdAlleles == 1e5 & d$freq == "common"
wil <- function(p, n, z = 1.96) { d <- 1 + z^2 / n; c1 <- (p + z^2 / (2 * n)) / d
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d; cbind(lo = pmax(0, c1 - h), hi = pmin(1, c1 + h)) }

theme_paper <- theme_classic(base_size = 8) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 7),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 8),
        legend.title = element_text(size = 7.5), legend.text = element_text(size = 7.5),
        legend.key.height = unit(3.2, "mm"), legend.key.width = unit(8, "mm"),
        legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -4, 0), panel.spacing = unit(5, "mm"),
        plot.margin = margin(2, 3, 2, 2, "mm"))
save2 <- function(p, name, w, h) {
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = w * mm, height = h * mm, device = cairo_pdf)
  ggsave(file.path(out, paste0(name, ".png")), p, width = w * mm, height = h * mm, dpi = 600, bg = "white")
  cat("wrote", name, "\n") }

setKey <- function(d) paste(d$swarmSurv, d$sdYear)

# ---- Fig 2: dynamics ---------------------------------------------------------------------------------
N2 <- 250
y <- Y[ref(Y) & Y$N == N2 & Y$m == 0 & setKey(Y) %in% c("1 0", "0.5 0.5", "0.3 0.5"), ]
sLab <- c("1 0" = "1.0, independent winters (free refilling)", "0.5 0.5" = "0.5, shared winter effect", "0.3 0.5" = "0.3, shared winter effect")
y$set <- factor(sLab[setKey(y)], levels = sLab)
mk <- function(lab, mu, sd, mult = 1) data.frame(year = y$year, set = y$set, measure = lab, v = mu * mult,
                                                lo = pmax((mu - sd) * mult, 0), hi = (mu + sd) * mult)
z0 <- function(x) ifelse(is.na(x), 0, x)
mLev <- c("a   Colonies alive in spring (% of hives)", "b   Expected untreated winter survival",
          "c   csd alleles carried by queens", "d   Diploid-male brood (%)")
d2 <- rbind(mk(mLev[1], y$nSpring_mean / N2, z0(y$nSpring_sd) / N2, 100),
            mk(mLev[2], y$survExpected_mean, z0(y$survExpected_sd)),
            mk(mLev[3], y$nCsdQueens_mean, z0(y$nCsdQueens_sd)),
            mk(mLev[4], y$pHomBrood_mean, z0(y$pHomBrood_sd), 100))
d2$measure <- factor(d2$measure, levels = mLev)
h2l <- data.frame(measure = factor(mLev[c(2, 4)], levels = mLev), yint = c(0.8, 5))
cols3 <- c("#2a78d6", "#eb6834", "#1baf7a"); lty3 <- c("solid", "42", "11")
p2 <- ggplot(d2, aes(year, v, colour = set, fill = set, linetype = set)) +
  geom_hline(data = h2l, aes(yintercept = yint), colour = "grey45", linetype = "22", linewidth = 0.3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.16, colour = NA) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~measure, ncol = 2, scales = "free_y") +
  scale_colour_manual(values = setNames(cols3, sLab), name = "Swarm first-winter survival") +
  scale_fill_manual(values = setNames(cols3, sLab), name = "Swarm first-winter survival") +
  scale_linetype_manual(values = setNames(lty3, sLab), name = "Swarm first-winter survival") +
  scale_x_continuous(breaks = seq(0, 30, 5), expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Year without treatment", y = NULL) + theme_paper
save2(p2, "Fig2_dynamics", 180, 125)

# ---- Fig 3: outcome map ------------------------------------------------------------------------------
lev <- c("Died out", "Alive, but short of 80% winter survival by year 20", "Resistant, but over 5% diploid-male brood",
         "Resistant, with diploid-male brood under 5%")
W <- reshape(Fa[, c("scenario", "h2", "N", "m", "swarmSurv", "sdYear", "nReps", "fate", "share")],
             idvar = c("scenario", "h2", "N", "m", "swarmSurv", "sdYear", "nReps"), timevar = "fate", direction = "wide")
for (i in 1:4) names(W)[names(W) == paste0("share.", lev[i])] <- paste0("f", i)
W$why <- ifelse(W$f4 < 0.5, c("extinct", "stalled", "DM > 5%")[max.col(as.matrix(W[, c("f1", "f2", "f3")]), ties.method = "first")], "")
rowLab <- c("0.5 0.5" = "Swarm first-winter\nsurvival 0.5", "0.3 0.5" = "Swarm first-winter\nsurvival 0.3")
d3 <- W[setKey(W) %in% names(rowLab) & W$m %in% c(0, 0.05, 0.10, 0.25) & W$N >= 50, ]
d3$set <- factor(rowLab[setKey(d3)], levels = rowLab)
d3$Nf <- factor(format(d3$N, big.mark = ",", trim = TRUE), levels = c("50", "100", "250", "500", "1,000"))
d3$mF <- factor(100 * d3$m, levels = c(25, 10, 5, 0))
d3$hF <- factor(sprintf("Heritability %.1f", d3$h2), levels = sprintf("Heritability %.1f", c(0.1, 0.2, 0.3)))
p3 <- ggplot(d3, aes(Nf, mF)) +
  geom_tile(aes(fill = f4), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.0f", 100 * f4), colour = ifelse(f4 >= 0.55, "white", "black"),
                y = as.numeric(mF) + ifelse(why == "", 0, 0.14)), size = 2.5, fontface = "bold") +
  geom_text(aes(label = why, y = as.numeric(mF) - 0.22), colour = "grey25", size = 1.75) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#f1f0ec", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"),
                       values = c(0, 0.15, 0.4, 0.65, 0.85, 1), limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = c("0", "50", "100"), name = "Apiaries resistant with diploid-male\nbrood at or under 5% (%)") +
  facet_grid(set ~ hF, switch = "y") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = "Hives in the apiary at the start", y = "Matings with unselected outside drones (%)") +
  guides(fill = guide_colourbar(barwidth = unit(28, "mm"), barheight = unit(2.4, "mm"), title.position = "left", title.vjust = 0.8)) +
  theme_paper + theme(axis.line = element_blank(), axis.ticks = element_blank(), strip.placement = "outside",
                      strip.text.y.left = element_text(angle = 90, hjust = 0.5, face = "bold", size = 7.5),
                      strip.text.x = element_text(size = 8.5), panel.spacing = unit(4, "mm"))
save2(p3, "Fig3_outcome_map", 180, 118)

# ---- Fig 4: gene-flow trade-off ------------------------------------------------------------------------
Ns <- c(100, 250, 500, 1000)
colLab <- c("0.5 0.5" = "Swarm first-winter survival 0.5", "0.3 0.5" = "Swarm first-winter survival 0.3")
s4 <- S[ref(S) & S$N %in% Ns & setKey(S) %in% names(colLab), ]
f4 <- W[W$h2 == 0.2 & W$N %in% Ns & setKey(W) %in% names(colLab), ]
rLev <- c("Untreated winter\nsurvival, year 30", "Diploid-male brood,\nyear 20 (%)",
          "Resistant, diploid-male brood\nat or under 5% (% of apiaries)")
ci <- wil(f4$f4, f4$nReps)
d4 <- rbind(
  data.frame(N = s4$N, m = s4$m, set = colLab[setKey(s4)], measure = rLev[1], v = s4$survExpected_mean,
             lo = s4$survExpected_mean - z0(s4$survExpected_sd), hi = pmin(s4$survExpected_mean + z0(s4$survExpected_sd), 1)),
  data.frame(N = s4$N, m = s4$m, set = colLab[setKey(s4)], measure = rLev[2], v = 100 * s4$pHomBroodY20_mean,
             lo = 100 * pmax(s4$pHomBroodY20_mean - z0(s4$pHomBroodY20_sd), 0), hi = 100 * (s4$pHomBroodY20_mean + z0(s4$pHomBroodY20_sd))),
  data.frame(N = f4$N, m = f4$m, set = colLab[setKey(f4)], measure = rLev[3], v = 100 * f4$f4, lo = 100 * ci[, "lo"], hi = 100 * ci[, "hi"]))
d4 <- d4[!is.na(d4$v), ]
d4$set <- factor(d4$set, levels = colLab); d4$measure <- factor(d4$measure, levels = rLev)
d4$mF <- factor(100 * d4$m, levels = c(0, 2, 5, 10, 25, 50))
d4$Nf <- factor(format(d4$N, big.mark = ",", trim = TRUE), levels = format(Ns, big.mark = ",", trim = TRUE))
h4 <- data.frame(measure = factor(rLev[1:2], levels = rLev), yint = c(0.8, 5))
tag4 <- expand.grid(set = factor(colLab, levels = colLab), measure = factor(rLev, levels = rLev))
tag4$lab <- letters[1:6]
colsN <- c("#86b6ef", "#3987e5", "#1c5cab", "#0d366b"); dg <- position_dodge(width = 0.45)
p4 <- ggplot(d4, aes(mF, v, colour = Nf, shape = Nf, group = Nf)) +
  geom_hline(data = h4, aes(yintercept = yint), colour = "grey45", linetype = "22", linewidth = 0.3) +
  geom_linerange(aes(ymin = lo, ymax = hi), position = dg, linewidth = 0.3, alpha = 0.7) +
  geom_line(position = dg, linewidth = 0.5) + geom_point(position = dg, size = 1.5) +
  geom_text(data = tag4, aes(label = lab), x = Inf, y = Inf, hjust = 1.4, vjust = 1.5, size = 3.2, fontface = "bold",
            colour = "black", inherit.aes = FALSE) +
  facet_grid(measure ~ set, scales = "free_y", switch = "y") +
  scale_colour_manual(values = setNames(colsN, levels(d4$Nf)), name = "Hives in the apiary at the start") +
  scale_shape_manual(values = setNames(c(16, 17, 15, 18), levels(d4$Nf)), name = "Hives in the apiary at the start") +
  scale_y_continuous(expand = expansion(mult = c(0.04, 0.06))) +
  labs(x = "Matings with unselected outside drones (%)", y = NULL) +
  theme_paper + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = 0.5, size = 7.5),
                      legend.key.width = unit(6, "mm"))
save2(p4, "Fig4_gene_flow", 180, 165)
