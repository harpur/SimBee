#!/usr/bin/env Rscript
# Figure 1: the model. (a) the annual cycle simulated for every colony; (b) the winter-survival rule and the October
# mite counts of unselected stock; (c) how strongly winter selects on a colony's genetic value at each heritability.
# Settings as in the paper: polygenic trait, swarm-founded colonies survive their first winter at 0.3 the rate of
# established colonies, independent winters. Parameter values are read from R/model.R and R/grid.R.
#   Rscript paper_fig1_model.R outDir
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); out <- args[1]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "R", "model.R")); source(file.path(here, "R", "grid.R"))
P <- modifyList(modifyList(defaultParams(), fixedParams), list(swarmSurv = 0.3, sdYear = 0, h2 = 0.2))
cal <- miteCalibration(P); lnDeath <- log(P$deathMites)
mm <- 1 / 25.4; ink <- "black"; ink2 <- "grey30"
blue <- "#2a78d6"; orange <- "#eb6834"; hcols <- c("0.1" = "#86b6ef", "0.2" = "#2a78d6", "0.3" = "#0d366b")

base8 <- theme_classic(base_size = 8) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink, size = 7),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25),
        plot.title = element_text(face = "bold", size = 9, margin = margin(0, 0, 2, 0)), plot.title.position = "plot",
        legend.title = element_text(size = 7.5), legend.text = element_text(size = 7.5),
        legend.key.height = unit(3, "mm"), legend.key.width = unit(6, "mm"), legend.background = element_blank(),
        plot.margin = margin(2, 3, 2, 2, "mm"))

# ---- (a) annual cycle ------------------------------------------------------------------------------------------
box <- data.frame(
  id = 1:6, x = c(0, 1, 2, 2, 1, 0), y = c(1, 1, 1, 0, 0, 0),
  head = c("1  Spring", "2  Swarming and queen rearing", "3  Mating",
           "4  Hiving", "5  October mite count", "6  Winter"),
  body = c(sprintf("Colonies that survived winter.\nStrength falls with last October's\nmites (x exp(-%.1f) per SD) and with\ndiploid-male brood", P$strengthMites),
           sprintf("Swarms with probability %.1f x strength,\nplus 0 to %d afterswarms. Old queens\nsuperseded (p = %.1f). Each new queen\nis a daughter of her colony's queen",
                   P$pSwarm, P$maxAfterswarms, P$pSupersede),
           sprintf("About %d drones per queen, from the\napiary's colonies in proportion to\nstrength (closed apiary). A father with\nthe queen's csd allele: diploid males", P$nFathersMean),
           "Parent colony keeps its hive.\nSwarms fill empty hives up to N;\nthe rest escape. No colonies are\nbought, split or replaced",
           sprintf("log mites = genetic value + environment.\n1,000 additive loci with queen and\nworker effects; heritability 0.1 to 0.3.\nUnselected stock: %.1f per 100 bees", P$octMeanMites),
           sprintf("Dies once mites pass %d per 100 bees;\neach colony draws its own winter.\nSwarm-founded colonies survive their\nfirst winter at %.1f x the established rate",
                   P$deathMites, P$swarmSurv)))
bw <- 0.88; bh <- 0.62
box$x0 <- box$x - bw / 2; box$x1 <- box$x + bw / 2; box$y0 <- box$y - bh / 2; box$y1 <- box$y + bh / 2
box$fill <- ifelse(box$id %in% c(5, 6), "#e8f1fc", ifelse(box$id == 3, "#f7f6f3", "#f7f6f3"))
g <- 0.07
arr <- data.frame(x = c(0 + bw / 2 + g / 2, 1 + bw / 2 + g / 2, 2, 2 - bw / 2 - g / 2, 1 - bw / 2 - g / 2, 0),
                  xend = c(1 - bw / 2 - g / 2, 2 - bw / 2 - g / 2, 2, 1 + bw / 2 + g / 2, 0 + bw / 2 + g / 2, 0),
                  y = c(1, 1, 1 - bh / 2 - 0.02, 0, 0, 0 + bh / 2 + 0.02),
                  yend = c(1, 1, 0 + bh / 2 + 0.02, 0, 0, 1 - bh / 2 - 0.02))
pa <- ggplot() +
  geom_rect(data = box, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1, fill = fill), colour = "grey55", linewidth = 0.3) +
  scale_fill_identity() +
  geom_segment(data = arr, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.45, colour = ink2,
               arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  geom_text(data = box, aes(x = x0 + 0.03, y = y1 - 0.06, label = head), hjust = 0, vjust = 1, fontface = "bold", size = 2.6) +
  geom_text(data = box, aes(x = x0 + 0.03, y = y1 - 0.19, label = body), hjust = 0, vjust = 1, size = 2.25, lineheight = 0.92, colour = ink) +
  annotate("text", x = 1, y = 0.5, label = "One year. Selection acts only through winter death (blue boxes):\nno treatment, no culling and no choice of breeders",
           size = 2.3, colour = ink2, fontface = "italic", lineheight = 0.95) +
  coord_cartesian(xlim = c(-0.47, 2.47), ylim = c(-0.34, 1.34), expand = FALSE, clip = "off") +
  labs(title = "a") + theme_void(base_size = 8) +
  theme(plot.title = element_text(face = "bold", size = 9), plot.title.position = "plot", plot.margin = margin(2, 3, 1, 2, "mm"))

# ---- (b) winter survival against October mite count ---------------------------------------------------------------
M <- exp(seq(log(0.05), log(30), length.out = 400))
pEst <- ifelse(M <= P$octDeathMites, pnorm((lnDeath - cal$lnW - log(M)) / P$sdWinter), 0)
cur <- rbind(data.frame(M = M, p = pEst, who = "Established colony"),
             data.frame(M = M, p = pEst * P$swarmSurv, who = "Swarm-founded colony, first winter"))
den <- data.frame(M = M, d = dnorm(log(M), cal$mu, cal$s)); den$d <- den$d / max(den$d) * 0.55
pBase <- survGivenG(0, cal, 1, P, lnDeath)
pb <- ggplot() +
  geom_area(data = den, aes(M, d), fill = "grey85", colour = NA) +
  annotate("text", x = 12, y = 0.3, label = "October mite\ncounts,\nunselected\nstock", size = 2.3, colour = ink2, lineheight = 0.95, hjust = 0.5, vjust = 0) +
  geom_line(data = cur, aes(M, p, colour = who), linewidth = 0.7) +
  geom_vline(xintercept = P$octDeathMites, linetype = "22", colour = "grey45", linewidth = 0.3) +
  annotate("text", x = P$octDeathMites * 1.08, y = 0.97, label = sprintf("%d per 100 bees:\nall die", P$octDeathMites), hjust = 0, vjust = 1, size = 2.2, colour = ink2, lineheight = 0.95) +
  annotate("segment", x = 0.05, xend = 0.075, y = 0.81, yend = 0.81, colour = blue, linewidth = 0.9) +
  annotate("segment", x = 0.05, xend = 0.075, y = 0.23, yend = 0.23, colour = orange, linewidth = 0.9) +
  annotate("text", x = 0.08, y = 0.81, label = "0.81  Seeley 2017", hjust = 0, size = 2.2, colour = blue) +
  annotate("text", x = 0.08, y = 0.23, label = "0.23  Seeley 2017", hjust = 0, size = 2.2, colour = orange) +
  annotate("text", x = 0.06, y = 0.965, label = "Established colony", hjust = 0, vjust = 1, size = 2.5, colour = blue, fontface = "bold") +
  annotate("text", x = 0.06, y = 0.355, label = "Swarm-founded colony,\nfirst winter", hjust = 0, vjust = 0, lineheight = 0.92, size = 2.5, colour = orange, fontface = "bold") +
  scale_colour_manual(values = c("Established colony" = blue, "Swarm-founded colony, first winter" = orange), name = NULL) +
  scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10, 30), labels = c("0.1", "0.3", "1", "3", "10", "30")) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "b", x = "October mite count (mites per 100 bees, log scale)", y = "Probability of surviving winter") +
  base8 + theme(legend.position = "none")

# ---- (c) selection on genetic value ---------------------------------------------------------------------------------
x <- seq(-3, 3, length.out = 121)
sel <- do.call(rbind, lapply(c(0.1, 0.2, 0.3), function(h) {
  Ph <- modifyList(P, list(h2 = h))
  data.frame(x = x, p = survGivenG(-x * sqrt(h), cal, 1 - h, Ph, lnDeath), h2 = as.character(h)) }))
dg <- data.frame(x = x, d = dnorm(x) / dnorm(0) * 0.35)
pc <- ggplot() +
  geom_area(data = dg, aes(x, d), fill = "grey85") +
  annotate("text", x = 2.05, y = 0.04, label = "Genetic values,\nunselected stock", size = 2.3, colour = ink2, vjust = 0, lineheight = 0.95) +
  geom_line(data = sel, aes(x, p, colour = h2), linewidth = 0.7) +
  scale_colour_manual(values = hcols, name = "Heritability\nof mite load") +
  scale_x_continuous(breaks = -3:3, labels = c("-3", "-2", "-1", "0", "+1", "+2", "+3")) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = expansion(mult = c(0, 0.02))) +
  labs(title = "c", x = "Colony genetic value for low mite load (genetic SD)", y = "Expected survival, established colony") +
  base8 + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1))

# ---- compose with grid viewports --------------------------------------------------------------------------------------
W <- 180; H <- 135; topH <- 60
draw <- function() {
  grid::grid.newpage()
  vp <- function(x, y, w, h) grid::viewport(x = x / W, y = y / H, width = w / W, height = h / H, just = c(0, 0))
  print(pa, vp = vp(0, H - topH, W, topH))
  print(pb, vp = vp(0, 0, W / 2, H - topH))
  print(pc, vp = vp(W / 2, 0, W / 2, H - topH))
}
cairo_pdf(file.path(out, "Fig1_model.pdf"), width = W * mm, height = H * mm); draw(); invisible(dev.off())
png(file.path(out, "Fig1_model.png"), width = W * mm, height = H * mm, units = "in", res = 600, type = "cairo"); draw(); invisible(dev.off())
cat(sprintf("wrote Fig1_model; base survival %.3f; October count with 50%% survival %.2f\n", pBase, cal$octLethal))
for (h in c(0.1, 0.2, 0.3)) cat(sprintf("h2 %.1f: survival at -2, 0, +2 genetic SD = %s\n", h,
  paste(sprintf("%.2f", survGivenG(-c(-2, 0, 2) * sqrt(h), cal, 1 - h, modifyList(P, list(h2 = h)), lnDeath)), collapse = ", ")))
