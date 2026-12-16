#!/usr/bin/env Rscript
# Sex-locus companion to FigS3_treatment: csd diversity and diploid-male brood, treated against untreated, in the
# Figure 2/3 apiary (250 hives, polygenic, h2 0.2, swarm survival 0.3, independent winters; scenarios 43, 48, 53, 58).
#   a  csd alleles carried by queens
#   b  diploid-male brood (% of brood)
#   c  colonies with more than 5% diploid-male brood (% of colonies)
# Means over runs still alive (runs that died out drop out; a mean over fewer than 10 runs is not drawn).
#   Rscript compare_treatment_csd.R results results_treat outDir      (reads results_treat90/70/50)
suppressPackageStartupMessages({ library(ggplot2) })
args <- commandArgs(TRUE); base <- args[1]; tpre <- args[2]; out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
scs <- c(43, 48, 53, 58); ms <- c(0, 0.05, 0.10, 0.25); years <- 30; minAlive <- 10
arms <- data.frame(dir = c(base, paste0(tpre, c(50, 70, 90))),
                   lab = c("Untreated", "Treated, efficacy 50% (SD 20)", "Treated, efficacy 70% (SD 15)",
                           "Treated, efficacy 90% (SD 5)"))
yr <- list()
for (a in seq_len(nrow(arms))) for (i in seq_along(scs)) {
  x <- readRDS(file.path(arms$dir[a], sprintf("scenario_%04d.rds", scs[i])))
  for (k in names(x$reps)) {
    y <- x$reps[[k]]$yearly; pad <- rep(NA, years - nrow(y))
    yr[[length(yr) + 1]] <- data.frame(arm = arms$lab[a], m = ms[i], rep = k, winters = seq_len(years) - 1,
                                       csd = c(y$nCsdQueens, pad), dm = 100 * c(y$pHomBrood, pad),
                                       dm5 = 100 * c(y$pColoniesDM5, pad))
  }
}
Y <- do.call(rbind, yr)
mn <- function(v) mean(v, na.rm = TRUE); sdv <- function(v) sd(v, na.rm = TRUE)
S <- do.call(rbind, lapply(split(Y, list(Y$arm, Y$m, Y$winters), drop = TRUE), function(d)
  data.frame(arm = d$arm[1], m = d$m[1], winters = d$winters[1], nAlive = sum(!is.na(d$csd)),
             csd = mn(d$csd), csdS = sdv(d$csd), dm = mn(d$dm), dmS = sdv(d$dm), dm5 = mn(d$dm5), dm5S = sdv(d$dm5))))
S[S$nAlive < minAlive, c("csd", "csdS", "dm", "dmS", "dm5", "dm5S")] <- NA
S <- S[order(S$arm, S$m, S$winters), ]
write.csv(S, file.path(out, "FigS4_treatment_csd_data.csv"), row.names = FALSE)

# same palette as FigS3 (validated; light orange under 3:1 contrast, values in the csv)
cols <- setNames(c("#2a78d6", "#e5a03a", "#c05a16", "#85350f"), arms$lab)
mLab <- setNames(c("Closed: no outside drones", "5% outside drones", "10% outside drones", "25% outside drones"), ms)
meas <- c(csd = "a  csd alleles\ncarried by queens", dm = "b  Diploid-male\nbrood (% of brood)",
          dm5 = "c  Colonies over 5%\ndiploid-male brood\n(% of colonies)")
L <- do.call(rbind, lapply(names(meas), function(v) {
  d <- S[, c("arm", "m", "winters")]; d$y <- S[[v]]; d$meas <- meas[[v]]; d }))
L <- L[!is.na(L$y), ]
L$arm <- factor(L$arm, levels = arms$lab); L$mF <- factor(mLab[as.character(L$m)], levels = mLab)
L$meas <- factor(L$meas, levels = meas)
ref <- data.frame(meas = factor(meas[["dm"]], levels = meas), y = 5)
th <- theme_classic(base_size = 8) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "grey25", size = 7),
        axis.line = element_line(linewidth = 0.3, colour = "grey40"), axis.ticks = element_line(linewidth = 0.3),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25),
        strip.background = element_blank(), strip.text.x = element_text(face = "bold", hjust = 0, size = 7.5),
        strip.text.y = element_text(hjust = 0, angle = 0, size = 7.5), strip.placement = "outside",
        legend.position = "top", legend.justification = "left", legend.title = element_blank(),
        legend.text = element_text(size = 7.5), legend.key.width = unit(8, "mm"),
        plot.margin = margin(2, 2, 2, 2, "mm"), panel.spacing = unit(3, "mm"))
p <- ggplot(L, aes(winters, y, colour = arm)) +
  geom_hline(data = ref, aes(yintercept = y), colour = "grey45", linewidth = 0.3, linetype = "22") +
  geom_blank(data = data.frame(meas = factor(meas, levels = meas), y = 0, winters = 0), aes(winters, y),
             inherit.aes = FALSE) +
  geom_line(linewidth = 0.6) +
  facet_grid(meas ~ mF, switch = "y", scales = "free_y") +
  scale_colour_manual(values = cols) + guides(colour = guide_legend(nrow = 2)) +
  scale_x_continuous(breaks = c(0, 10, 20, 29), expand = expansion(mult = c(0.01, 0.03))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
  labs(x = "Winters", y = NULL) + th
ggsave(file.path(out, "FigS4_treatment_csd.pdf"), p, width = 180, height = 130, units = "mm")
ggsave(file.path(out, "FigS4_treatment_csd.png"), p, width = 180, height = 130, units = "mm", dpi = 300, bg = "white")
