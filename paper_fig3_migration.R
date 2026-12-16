#!/usr/bin/env Rscript
# Lines are means (SDs are in Fig3_migration_data.csv; bands for five lines overlap too much to read).
# Figure 3: the impact of migration (queens mating with outside drones). Same reference apiary as Figure 2 (250 hives,
# polygenic trait, heritability 0.2, swarm-founded colonies survive their first winter at 0.3 the rate of established
# colonies, independent winters); lines are the share of each queen's fathers that are outside drones. Outside drones
# come from a large unselected population (100,000 colonies, every csd allele present), so they bring in susceptible
# alleles and new sex alleles at the same time.
#   a  colonies alive in spring (% of hives); runs that died out count as 0
#   b  expected untreated winter survival of an established colony, over runs still alive
#   c  diploid-male brood (% of brood), over runs still alive
#   d  fate of every run: died out / alive, short of 0.80 by year 20 / resistant by year 20 with diploid-male brood
#      above or at most 5% at year 20
#   Rscript paper_fig3_migration.R resultsDir outDir
suppressPackageStartupMessages({ library(ggplot2); library(grid) })
args <- commandArgs(TRUE); dir <- args[1]; out <- args[2]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "R", "grid.R")); G <- makeGrid()
mm <- 1 / 25.4; N <- 250; years <- 30; minAlive <- 10; ms <- c(0, 0.05, 0.10, 0.25, 0.50)

sc <- G[G$arch == "polygenic" & G$rQW == 0 & !G$cull & G$nCsdAlleles == 1e5 & G$freq == "common" & G$h2 == 0.2 &
        G$swarmSurv == 0.3 & G$sdYear == 0 & G$N == N & G$m %in% ms, ]
stopifnot(nrow(sc) == length(ms))

yr <- list(); fa <- list()
for (i in seq_len(nrow(sc))) {
  x <- readRDS(file.path(dir, sprintf("scenario_%04d.rds", sc$scenario[i])))
  for (k in names(x$reps)) {
    y <- x$reps[[k]]$yearly; s <- x$reps[[k]]$summary; pad <- rep(NA, years - nrow(y))
    occ <- numeric(years); occ[y$year] <- y$nSpring / N
    yr[[length(yr) + 1]] <- data.frame(m = sc$m[i], rep = k, winters = seq_len(years) - 1, occ = 100 * occ,
                                       surv = c(y$survExpected, pad), dm = 100 * c(y$pHomBrood, pad))
    fa[[length(fa) + 1]] <- data.frame(m = sc$m[i], fate = if (s$extinct) 1L else if (!s$reachedBy20) 2L else
                                                           if (s$pHomBroodY20 > 0.05) 3L else 4L)
  }
}
Y <- do.call(rbind, yr); Fa <- do.call(rbind, fa)

summ <- function(v) { v <- v[!is.na(v)]; c(m = mean(v), s = sd(v), n = length(v)) }
S <- do.call(rbind, lapply(split(Y, list(Y$m, Y$winters)), function(d) {
  o <- summ(d$occ); su <- summ(d$surv); dm <- summ(d$dm)
  data.frame(m = d$m[1], winters = d$winters[1], occ = o["m"], occS = o["s"], nRuns = o["n"],
             surv = su["m"], survS = su["s"], dm = dm["m"], dmS = dm["s"], nAlive = su["n"])
}))
S[S$nAlive < minAlive, c("surv", "survS", "dm", "dmS")] <- NA          # means over too few survivors are noise
write.csv(S[order(S$m, S$winters), ], file.path(out, "Fig3_migration_data.csv"), row.names = FALSE)

mLab <- setNames(c("0% (closed)", "5%", "10%", "25%", "50%"), ms)
# closed = the heritability-0.2 blue of Figure 2 (the same runs); more outside drones = darker orange
cols <- setNames(c("#2a78d6", "#f2b05e", "#e07b24", "#b04a0f", "#5e2504"), mLab)
S$mF <- factor(mLab[as.character(S$m)], levels = mLab)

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
lineP <- function(v, vs, ylab, ylim, hline, l, hcol = "grey45", hlty = "22", hlab = NULL) {
  d <- S; d$y <- d[[v]]; d$s <- d[[vs]]
  ggplot(d[!is.na(d$y), ], aes(winters, y, colour = mF, fill = mF)) +
    geom_hline(yintercept = hline, colour = hcol, linewidth = 0.3, linetype = hlty) +
    { if (!is.null(hlab)) annotate("text", x = 0.5, y = hline + 0.03 * diff(ylim), label = hlab, size = 2.4,
                                   hjust = 0, vjust = 0, colour = "grey35") } +
    geom_line(linewidth = 0.6) + xs +
    scale_y_continuous(limits = ylim, expand = expansion(mult = c(0, 0.03))) +
    scale_colour_manual(values = cols, name = "Fathers that are outside drones") +
    scale_fill_manual(values = cols, name = "Fathers that are outside drones") +
    labs(x = "Winters without treatment", y = ylab) + coord_cartesian(clip = "off") + tag(l) + th
}
pa <- lineP("occ", "occS", "Colonies alive in spring (% of hives)", c(0, 100), 100, "a", "grey70", "solid")
pb <- lineP("surv", "survS", "Winter survival of an established colony", c(0, 1), 0.8, "b", hlab = "0.80")
pc <- lineP("dm", "dmS", "Diploid-male brood (% of brood)", c(0, 15), 5, "c", hlab = "5%")

fates <- c("Died out", "Alive, not resistant", "Resistant, diploid-male brood over 5%", "Resistant, diploid-male brood 5% or less")
fCols <- setNames(c("#d03b3b", "#eda100", "#6da7ec", "#256abf"), fates)
Fs <- as.data.frame(table(m = Fa$m, fate = factor(fates[Fa$fate], levels = fates)))
Fs$pct <- 100 * Fs$Freq / ave(Fs$Freq, Fs$m, FUN = sum)
nRun <- tapply(Fs$Freq, Fs$m, sum)
xLab <- setNames(sprintf("%s\n(%d)", c("0%", "5%", "10%", "25%", "50%"), nRun[as.character(ms)]), mLab)
Fs$mF <- factor(mLab[as.character(Fs$m)], levels = mLab)
Fs$fate <- factor(Fs$fate, levels = rev(fates))                        # died out at the bottom
pd <- ggplot(Fs, aes(mF, pct, fill = fate)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.3) +
  geom_text(data = Fs[Fs$pct >= 8, ], aes(label = sprintf("%.0f", pct)), position = position_stack(vjust = 0.5),
            colour = "white", size = 2.5, fontface = "bold") +
  scale_fill_manual(values = fCols, breaks = fates, name = NULL) + scale_x_discrete(labels = xLab) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
  labs(x = "Fathers that are outside drones (runs)", y = "Apiaries by year 30 (% of runs)") +
  coord_cartesian(clip = "off") + tag("d") + th +
  guides(fill = guide_legend(ncol = 2)) +
  theme(legend.position = "bottom", legend.justification = "left", legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 7), legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(-2, 0, 0, -12, "mm"))

legG <- function(p) { g <- ggplotGrob(p + theme(legend.position = "top", legend.justification = "left"))
                      g$grobs[[which(grepl("guide-box", g$layout$name))[1]]] }
leg <- legG(pa)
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
cairo_pdf(file.path(out, "Fig3_migration.pdf"), width = W, height = H); draw(); invisible(dev.off())
png(file.path(out, "Fig3_migration.png"), width = W, height = H, units = "in", res = 600, bg = "white", type = "cairo"); draw(); invisible(dev.off())
cat("wrote Fig3_migration\n")
print(format(S[S$winters %in% c(0, 3, 5, 10, 15, 20, 29), c("m", "winters", "occ", "nAlive", "surv", "dm")], digits = 3), row.names = FALSE)
Fs$fate <- as.character(Fs$fate); print(Fs[order(Fs$m), c("m", "fate", "Freq", "pct")], row.names = FALSE)
