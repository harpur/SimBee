#!/usr/bin/env Rscript
# Figure 2: how the model behaves, broadly. One reference apiary (250 hives, closed, polygenic trait, swarm-founded
# colonies survive their first winter at 0.3 the rate of established colonies, independent winters), by heritability
# of mite load, with a no-heritability control (h2 = 0, from the null queue).
#   a  colonies alive in spring (% of hives); runs that died out count as 0
#   b  mean October mite load (mites per 100 bees), over runs still alive
#   c  expected untreated winter survival of an established colony, over runs still alive
#   d  fate of every run: died out within 30 years / alive at year 30 but short of 0.80 by year 20 / resistant by year 20
# Specifics (apiary size, outside drones, sex locus) are left for Figure 3. The earlier one-panel-per-size version of
# Figure 2 is paper_fig2_population.R.
#   Rscript paper_fig2_overview.R resultsDir nullDir outDir
suppressPackageStartupMessages({ library(ggplot2); library(grid) })
args <- commandArgs(TRUE); dir <- args[1]; nullDir <- args[2]; out <- args[3]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "R", "grid.R")); G <- makeGrid()
mm <- 1 / 25.4; N <- 250; years <- 30; minAlive <- 10

sc <- G[G$arch == "polygenic" & G$rQW == 0 & !G$cull & G$nCsdAlleles == 1e5 & G$freq == "common" & G$m == 0 &
        G$swarmSurv == 0.3 & G$sdYear == 0 & G$N == N & G$h2 %in% c(0.1, 0.2, 0.3), ]
runs <- rbind(data.frame(file = file.path(dir, sprintf("scenario_%04d.rds", sc$scenario)), h2 = sc$h2),
              data.frame(file = file.path(nullDir, sprintf("scenario_%04d.rds", sc$scenario[sc$h2 == 0.2])), h2 = 0))

yr <- list(); fa <- list()
for (i in seq_len(nrow(runs))) {
  x <- readRDS(runs$file[i])
  if (runs$h2[i] == 0) stopifnot(isTRUE(all.equal(as.numeric(x$overrides$h2), 0)))
  for (k in names(x$reps)) {
    y <- x$reps[[k]]$yearly; s <- x$reps[[k]]$summary
    occ <- numeric(years); occ[y$year] <- y$nSpring / N
    yr[[length(yr) + 1]] <- data.frame(h2 = runs$h2[i], rep = k, winters = seq_len(years) - 1, occ = 100 * occ,
                                       mites = c(y$meanMites, rep(NA, years - nrow(y))),
                                       surv = c(y$survExpected, rep(NA, years - nrow(y))))
    fa[[length(fa) + 1]] <- data.frame(h2 = runs$h2[i], fate = if (s$extinct) 1L else if (!s$reachedBy20) 2L else 3L)
  }
}
Y <- do.call(rbind, yr); Fa <- do.call(rbind, fa)

summ <- function(v, keepNA = FALSE) { v <- v[!is.na(v)]; c(m = mean(v), s = sd(v), n = length(v)) }
S <- do.call(rbind, lapply(split(Y, list(Y$h2, Y$winters)), function(d) {
  o <- summ(d$occ); mi <- summ(d$mites); su <- summ(d$surv)
  data.frame(h2 = d$h2[1], winters = d$winters[1], occ = o["m"], occS = o["s"], nRuns = o["n"],
             mites = mi["m"], mitesS = mi["s"], surv = su["m"], survS = su["s"], nAlive = mi["n"])
}))
S[S$nAlive < minAlive, c("mites", "mitesS", "surv", "survS")] <- NA      # means over too few survivors are noise
write.csv(S[order(S$h2, S$winters), ], file.path(out, "Fig2_overview_data.csv"), row.names = FALSE)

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
xs <- scale_x_continuous(breaks = c(0, 5, 10, 15, 20, 25, 29), expand = expansion(mult = c(0.01, 0.02)))
tag <- function(l) annotation_custom(textGrob(l, x = unit(-7, "mm"), y = unit(1, "npc") + unit(1, "mm"),
                                              just = c("left", "bottom"), gp = gpar(fontface = "bold", fontsize = 9)))
lineP <- function(v, vs, ylab, ylim, hline = NULL, l, hcol = "grey70", hlty = "solid") {
  d <- S; d$m <- d[[v]]; d$s <- d[[vs]]
  ggplot(d[!is.na(d$m), ], aes(winters, m, colour = hF, fill = hF, linetype = hF)) +
    { if (!is.null(hline)) geom_hline(yintercept = hline, colour = hcol, linewidth = 0.3, linetype = hlty) } +
    geom_ribbon(aes(ymin = pmax(m - s, ylim[1]), ymax = pmin(m + s, ylim[2])), alpha = 0.13, colour = NA) +
    geom_line(linewidth = 0.6) + xs +
    scale_y_continuous(limits = ylim, expand = expansion(mult = c(0, 0.03))) +
    scale_colour_manual(values = cols, name = "Heritability of mite load") +
    scale_fill_manual(values = cols, name = "Heritability of mite load") +
    scale_linetype_manual(values = ltys, name = "Heritability of mite load") +
    labs(x = "Winters without treatment", y = ylab) + coord_cartesian(clip = "off") + tag(l) + th
}
pa <- lineP("occ", "occS", "Colonies alive in spring (% of hives)", c(0, 100), 100, "a")
pb <- lineP("mites", "mitesS", "October mite load (mites per 100 bees)", c(0, 6), NULL, "b")
pc <- lineP("surv", "survS", "Winter survival of an established colony", c(0, 1), 0.8, "c", "grey45", "22") +
  annotate("text", x = 0.5, y = 0.83, label = "0.80", size = 2.4, hjust = 0, vjust = 0, colour = "grey35")

fates <- c("Died out", "Alive, not resistant", "Resistant by year 20")
fCols <- setNames(c("#d03b3b", "#eda100", "#256abf"), fates)
Fs <- as.data.frame(table(h2 = Fa$h2, fate = factor(fates[Fa$fate], levels = fates)))
Fs$n <- ave(Fs$Freq, Fs$h2, FUN = sum); Fs$pct <- 100 * Fs$Freq / Fs$n
Fs$n <- ave(Fs$Freq, Fs$h2, FUN = sum)
xLab <- setNames(sprintf("%s\nn = %d", c("0\n(control)", "0.1", "0.2", "0.3"), tapply(Fs$Freq, Fs$h2, sum)[c("0", "0.1", "0.2", "0.3")]), hLab)
Fs$hF <- factor(hLab[as.character(Fs$h2)], levels = hLab)
Fs$fate <- factor(Fs$fate, levels = rev(fates))                        # died out at the bottom
pd <- ggplot(Fs, aes(hF, pct, fill = fate)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.3) +
  geom_text(data = Fs[Fs$pct >= 8, ], aes(label = sprintf("%.0f", pct)), position = position_stack(vjust = 0.5),
            colour = "white", size = 2.5, fontface = "bold") +
  scale_fill_manual(values = fCols, breaks = fates, name = NULL) + scale_x_discrete(labels = xLab) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
  labs(x = "Heritability of mite load", y = "Apiaries by year 30 (% of runs)") +
  coord_cartesian(clip = "off") + tag("d") + th +
  theme(legend.position = "right", legend.key.size = unit(3, "mm"), legend.text = element_text(size = 7),
        legend.margin = margin(0, 0, 0, -2, "mm"))

legG <- function(p) { g <- ggplotGrob(p + theme(legend.position = "top", legend.justification = "left"))
                      g$grobs[[which(sapply(g$layout$name, function(n) grepl("guide-box", n)))[1]]] }
leg <- legG(pa)
draw <- function() {
  grid.newpage()
  lay <- grid.layout(3, 2, heights = unit(c(7, 1, 1), c("mm", "null", "null")))
  pushViewport(viewport(layout = lay))
  pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:2, x = unit(6, "mm"), just = "left")); grid.draw(leg); popViewport()
  pl <- list(pa, pb, pc, pd); pos <- list(c(2, 1), c(2, 2), c(3, 1), c(3, 2))
  for (i in 1:4) { pushViewport(viewport(layout.pos.row = pos[[i]][1], layout.pos.col = pos[[i]][2]))
                   pushViewport(viewport(x = unit(4, "mm"), width = unit(1, "npc") - unit(4, "mm"), just = "left"))
                   print(pl[[i]], newpage = FALSE); popViewport(2) }
  popViewport()
}
W <- 180 * mm; H <- 128 * mm
cairo_pdf(file.path(out, "Fig2_overview.pdf"), width = W, height = H); draw(); invisible(dev.off())
png(file.path(out, "Fig2_overview.png"), width = W, height = H, units = "in", res = 600, bg = "white", type = "cairo"); draw(); invisible(dev.off())
cat("wrote Fig2_overview\n")
print(format(S[S$winters %in% c(0, 3, 5, 7, 10, 15, 20, 29), c("h2", "winters", "occ", "nAlive", "mites", "surv")], digits = 3), row.names = FALSE)
Fs$fate <- as.character(Fs$fate); print(Fs[, c("h2", "fate", "Freq", "pct")])
