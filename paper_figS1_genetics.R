#!/usr/bin/env Rscript
# Figure S1: the genetics underneath Figure 2. Same reference apiary (250 hives, closed, polygenic trait, swarm-founded
# colonies survive their first winter at 0.3 the rate of established colonies, independent winters), by heritability,
# with the no-heritability control (h2 = 0, from the null queue).
#   a  change in the apiary's mean genetic value for mite load since year 1, in phenotypic SDs (negative = fewer mites)
#   b  genetic SD among colonies, relative to year 1
#   c  csd alleles carried by queens
#   d  inbreeding (1 - expected heterozygosity / starting heterozygosity, neutral markers)
# Means over runs still alive, shown while at least 10 runs remain; bands are +/- 1 SD.
#   Rscript paper_figS1_genetics.R resultsDir nullDir outDir
suppressPackageStartupMessages({ library(ggplot2); library(grid) })
args <- commandArgs(TRUE); dir <- args[1]; nullDir <- args[2]; out <- args[3]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "R", "grid.R")); G <- makeGrid()
mm <- 1 / 25.4; N <- 250; years <- 30; minAlive <- 10

sc <- G[G$arch == "polygenic" & G$rQW == 0 & !G$cull & G$nCsdAlleles == 1e5 & G$freq == "common" & G$m == 0 &
        G$swarmSurv == 0.3 & G$sdYear == 0 & G$N == N & G$h2 %in% c(0.1, 0.2, 0.3), ]
runs <- rbind(data.frame(file = file.path(dir, sprintf("scenario_%04d.rds", sc$scenario)), h2 = sc$h2),
              data.frame(file = file.path(nullDir, sprintf("scenario_%04d.rds", sc$scenario[sc$h2 == 0.2])), h2 = 0))
yr <- list()
for (i in seq_len(nrow(runs))) {
  x <- readRDS(runs$file[i])
  for (k in names(x$reps)) {
    y <- x$reps[[k]]$yearly; pad <- rep(NA, years - nrow(y))
    yr[[length(yr) + 1]] <- data.frame(h2 = runs$h2[i], winters = seq_len(years) - 1,
      dG = c(y$meanG - y$meanG[1], pad),
      rsd = c(if (runs$h2[i] > 0) y$sdG / y$sdG[1] else rep(NA, nrow(y)), pad),
      csd = c(y$nCsdQueens, pad), F = c(y$Fpop, pad))
  }
}
Y <- do.call(rbind, yr)
vars <- c("dG", "rsd", "csd", "F")
S <- do.call(rbind, lapply(split(Y, list(Y$h2, Y$winters)), function(d) {
  r <- data.frame(h2 = d$h2[1], winters = d$winters[1], nAlive = sum(!is.na(d$csd)))
  for (v in vars) { z <- d[[v]][!is.na(d[[v]])]; r[[v]] <- if (length(z)) mean(z) else NA; r[[paste0(v, "S")]] <- if (length(z) > 1) sd(z) else NA }
  r
}))
S[S$nAlive < minAlive, c(vars, paste0(vars, "S"))] <- NA
write.csv(S[order(S$h2, S$winters), ], file.path(out, "FigS1_genetics_data.csv"), row.names = FALSE)

hLab <- c("0" = "0 (control)", "0.1" = "0.1", "0.2" = "0.2", "0.3" = "0.3")
cols <- setNames(c("#8a8985", "#86b6ef", "#2a78d6", "#0d366b"), hLab)
ltys <- setNames(c("22", "solid", "solid", "solid"), hLab)
S$hF <- factor(hLab[as.character(S$h2)], levels = hLab)
th <- theme_classic(base_size = 8) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 7),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25),
        legend.title = element_text(size = 7.5), legend.text = element_text(size = 7.5),
        legend.key.height = unit(3.2, "mm"), legend.key.width = unit(8, "mm"),
        legend.position = "none", plot.margin = margin(2, 4, 2, 2, "mm"))
tag <- function(l) annotation_custom(textGrob(l, x = unit(-7, "mm"), y = unit(1, "npc") + unit(1, "mm"),
                                              just = c("left", "bottom"), gp = gpar(fontface = "bold", fontsize = 9)))
lineP <- function(v, ylab, ylim, l, hline = NULL) {
  d <- S; d$y <- d[[v]]; d$s <- d[[paste0(v, "S")]]; d <- d[!is.na(d$y), ]; d$s[is.na(d$s)] <- 0
  ggplot(d, aes(winters, y, colour = hF, fill = hF, linetype = hF)) +
    { if (!is.null(hline)) geom_hline(yintercept = hline, colour = "grey70", linewidth = 0.3) } +
    geom_ribbon(aes(ymin = pmax(y - s, ylim[1]), ymax = pmin(y + s, ylim[2])), alpha = 0.13, colour = NA) +
    geom_line(linewidth = 0.6) +
    scale_x_continuous(breaks = c(0, 5, 10, 15, 20, 25, 29), limits = c(0, 29), expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_continuous(limits = ylim, expand = expansion(mult = c(0, 0.03))) +
    scale_colour_manual(values = cols, name = "Heritability of mite load") +
    scale_fill_manual(values = cols, name = "Heritability of mite load") +
    scale_linetype_manual(values = ltys, name = "Heritability of mite load") +
    labs(x = "Winters without treatment", y = ylab) + coord_cartesian(clip = "off") + tag(l) + th
}
pa <- lineP("dG", "Change in mean genetic value\n(phenotypic SDs)", c(-3, 0.5), "a", 0)
pb <- lineP("rsd", "Genetic SD among colonies\n(relative to year 1)", c(0, 1.2), "b", 1)
pc <- lineP("csd", "csd alleles carried by queens", c(0, 520), "c")
pd <- lineP("F", "Inbreeding (loss of heterozygosity)", c(-0.01, 0.4), "d", 0)

g <- ggplotGrob(pa + theme(legend.position = "top", legend.justification = "left"))
leg <- g$grobs[[which(grepl("guide-box", g$layout$name))[1]]]
draw <- function() {
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(3, 2, heights = unit(c(7, 1, 1), c("mm", "null", "null")))))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2, x = unit(6, "mm"), just = "left")); grid.draw(leg); popViewport()
  pl <- list(pa, pb, pc, pd); pos <- list(c(2, 1), c(2, 2), c(3, 1), c(3, 2))
  for (i in 1:4) { pushViewport(viewport(layout.pos.row = pos[[i]][1], layout.pos.col = pos[[i]][2]))
                   pushViewport(viewport(x = unit(4, "mm"), width = unit(1, "npc") - unit(4, "mm"), just = "left"))
                   print(pl[[i]], newpage = FALSE); popViewport(2) }
  popViewport()
}
W <- 180 * mm; H <- 128 * mm
cairo_pdf(file.path(out, "FigS1_genetics.pdf"), width = W, height = H); draw(); invisible(dev.off())
png(file.path(out, "FigS1_genetics.png"), width = W, height = H, units = "in", res = 600, bg = "white", type = "cairo"); draw(); invisible(dev.off())
cat("wrote FigS1_genetics\n")
print(format(S[S$winters %in% c(0, 5, 10, 20, 29), c("h2", "winters", "nAlive", vars)], digits = 3), row.names = FALSE)
