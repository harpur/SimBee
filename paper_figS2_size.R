#!/usr/bin/env Rscript
# Figure S2 (was Figure 2): the apiary crashes and then grows back only when mite load is heritable.
# Polygenic trait, closed apiaries, swarm-founded colonies survive their first winter at 0.3 the rate of established
# colonies, independent winters (each colony draws its own winter luck). Columns: apiary size. Lines: heritability of mite
# load, including a control with no genetic variance (h2 = 0, run by the null queue into results_null).
# y = colonies alive in spring as % of hives; runs that died out count as 0, so the mean is over every run.
#   Rscript paper_figS2_size.R resultsDir nullDir outDir
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); dir <- args[1]; nullDir <- args[2]; out <- args[3]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "R", "grid.R")); G <- makeGrid()
mm <- 1 / 25.4; Ns <- c(100, 250, 1000); years <- 30

sc <- G[G$arch == "polygenic" & G$rQW == 0 & !G$cull & G$nCsdAlleles == 1e5 & G$freq == "common" & G$m == 0 &
        G$swarmSurv == 0.3 & G$sdYear == 0 & G$N %in% Ns & G$h2 %in% c(0.1, 0.2, 0.3), ]
runs <- rbind(data.frame(file = file.path(dir, sprintf("scenario_%04d.rds", sc$scenario)), h2 = sc$h2, N = sc$N, sdYear = sc$sdYear),
              { s0 <- sc[sc$h2 == 0.2, ]
                data.frame(file = file.path(nullDir, sprintf("scenario_%04d.rds", s0$scenario)), h2 = 0, N = s0$N, sdYear = s0$sdYear) })

traj <- do.call(rbind, lapply(seq_len(nrow(runs)), function(i) {
  x <- readRDS(runs$file[i])
  if (runs$h2[i] == 0) stopifnot(identical(x$overrides$h2, 0L) || identical(x$overrides$h2, 0))
  do.call(rbind, lapply(names(x$reps), function(k) {
    y <- x$reps[[k]]$yearly; occ <- numeric(years); occ[y$year] <- y$nSpring / runs$N[i]   # 0 after die-out
    data.frame(h2 = runs$h2[i], N = runs$N[i], sdYear = runs$sdYear[i], rep = k, winters = seq_len(years) - 1, occ = 100 * occ)
  }))
}))
S <- aggregate(occ ~ h2 + N + sdYear + winters, traj, function(v) c(m = mean(v), s = sd(v), n = length(v)))
S <- data.frame(S[, 1:4], m = S$occ[, "m"], s = S$occ[, "s"], n = S$occ[, "n"])
alive <- aggregate(occ ~ h2 + N + sdYear, traj[traj$winters == years - 1, ], function(v) mean(v > 0))
write.csv(S, file.path(out, "FigS2_size_data.csv"), row.names = FALSE)

hLab <- c("0" = "0 (control)", "0.1" = "0.1", "0.2" = "0.2", "0.3" = "0.3")
cols <- c("#8a8985", "#86b6ef", "#2a78d6", "#0d366b"); names(cols) <- hLab
ltys <- c("22", "solid", "solid", "solid"); names(ltys) <- hLab
S$hF <- factor(hLab[as.character(S$h2)], levels = hLab)
S$Nf <- factor(sprintf("%s hives", format(S$N, big.mark = ",", trim = TRUE)), levels = sprintf("%s hives", c("100", "250", "1,000")))
tags <- data.frame(Nf = factor(levels(S$Nf), levels = levels(S$Nf)), lab = letters[1:3])

p <- ggplot(S, aes(winters, m, colour = hF, fill = hF, linetype = hF)) +
  geom_hline(yintercept = 100, colour = "grey70", linewidth = 0.3) +
  geom_ribbon(aes(ymin = pmax(m - s, 0), ymax = pmin(m + s, 100)), alpha = 0.13, colour = NA) +
  geom_line(linewidth = 0.6) +
  geom_text(data = tags, aes(x = 29, y = 97, label = lab), inherit.aes = FALSE, fontface = "bold", size = 3, hjust = 1, vjust = 1) +
  facet_wrap(~Nf, nrow = 1) +
  scale_colour_manual(values = cols, name = "Heritability of mite load") +
  scale_fill_manual(values = cols, name = "Heritability of mite load") +
  scale_linetype_manual(values = ltys, name = "Heritability of mite load") +
  scale_x_continuous(breaks = c(0, 5, 10, 15, 20, 25, 29), labels = c(0, 5, 10, 15, 20, 25, 29), expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Winters without treatment", y = "Colonies alive in spring (% of hives)") +
  theme_classic(base_size = 8) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 7),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25),
        strip.background = element_blank(), strip.text.x = element_text(face = "bold", hjust = 0, size = 8),
        strip.text.y.left = element_text(face = "bold", angle = 90, size = 8), strip.placement = "outside",
        legend.title = element_text(size = 7.5), legend.text = element_text(size = 7.5),
        legend.key.height = unit(3.2, "mm"), legend.key.width = unit(8, "mm"),
        legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -4, 0), panel.spacing = unit(4, "mm"), plot.margin = margin(2, 3, 2, 2, "mm"))
for (ext in c("pdf", "png")) {
  f <- file.path(out, paste0("FigS2_size.", ext))
  if (ext == "pdf") ggsave(f, p, width = 180 * mm, height = 68 * mm, device = cairo_pdf)
  else ggsave(f, p, width = 180 * mm, height = 68 * mm, dpi = 600, bg = "white")
}
cat("wrote FigS2_size\n")
print(alive)
k <- S[S$winters %in% c(0, 2, 5, 7, 10, 20, 29), c("h2", "N", "sdYear", "winters", "m", "s", "n")]
print(format(k[order(k$sdYear, k$N, k$h2, k$winters), ], digits = 3), row.names = FALSE)
