#!/usr/bin/env Rscript
# Figure 4: putting it together. Every polygenic cell under the paper settings (swarm-founded colonies survive their
# first winter at 0.3 the rate of established colonies, independent winters), crossed over heritability (columns),
# apiary size (x) and outside-drone share (y).
#   top row     % of runs resistant by year 20 (expected untreated winter survival of an established colony >= 0.80)
#   bottom row  % of runs resistant by year 20 AND diploid-male brood at or under 5% at year 20
# Lines are the outside-drone share (Figure 3 colours), x is apiary size on a log scale. Wilson 95% intervals are in
# Fig4_synthesis_data.csv (as bars they hid the lines).
# The earlier tile (checkerboard) version is paper/old_settings/paper_fig4_synthesis_tiles.R.
#   Rscript paper_fig4_synthesis.R resultsDir outDir
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); dir <- args[1]; out <- args[2]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "R", "grid.R")); G <- makeGrid()
mm <- 1 / 25.4; Ns <- c(50, 100, 250, 500, 1000); ms <- c(0, 0.05, 0.10, 0.25)

sc <- G[G$arch == "polygenic" & G$rQW == 0 & !G$cull & G$nCsdAlleles == 1e5 & G$freq == "common" &
        G$swarmSurv == 0.3 & G$sdYear == 0 & G$N %in% Ns & G$m %in% ms & G$h2 %in% c(0.1, 0.2, 0.3), ]
stopifnot(nrow(sc) == 3 * length(Ns) * length(ms))
W <- do.call(rbind, lapply(seq_len(nrow(sc)), function(i) {
  x <- readRDS(file.path(dir, sprintf("scenario_%04d.rds", sc$scenario[i])))
  s <- do.call(rbind, lapply(x$reps, function(r) r$summary[, c("extinct", "reachedBy20", "pHomBroodY20")]))
  f <- ifelse(s$extinct, 1L, ifelse(!s$reachedBy20, 2L, ifelse(s$pHomBroodY20 > 0.05, 3L, 4L)))
  sh <- as.numeric(table(factor(f, levels = 1:4))) / length(f)
  data.frame(scenario = sc$scenario[i], h2 = sc$h2[i], N = sc$N[i], m = sc$m[i], nReps = length(f),
             f1 = sh[1], f2 = sh[2], f3 = sh[3], f4 = sh[4])
}))

wil <- function(p, n, z = 1.96) { d <- 1 + z^2 / n; c1 <- (p + z^2 / (2 * n)) / d
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d; cbind(lo = pmax(0, c1 - h), hi = pmin(1, c1 + h)) }
rows <- c("Resistant by year 20", "Resistant, diploid males 5% or less")
D <- rbind(transform(W, row = rows[1], p = f3 + f4), transform(W, row = rows[2], p = f4))
D <- cbind(D, wil(D$p, D$nReps))
D$row <- factor(D$row, levels = rows)
write.csv(D[, c("scenario", "h2", "N", "m", "nReps", "row", "p", "lo", "hi", "f1", "f2", "f3", "f4")],
          file.path(out, "Fig4_synthesis_data.csv"), row.names = FALSE)
D$hF <- factor(sprintf("Heritability %.1f", D$h2), levels = sprintf("Heritability %.1f", c(0.1, 0.2, 0.3)))
mLab <- setNames(c("0% (closed)", "5%", "10%", "25%"), ms)
cols <- setNames(c("#2a78d6", "#f2b05e", "#e07b24", "#b04a0f"), mLab)        # as Figure 3
D$mF <- factor(mLab[as.character(D$m)], levels = mLab)
D$x <- D$N * c(0.96, 0.987, 1.013, 1.04)[match(D$m, ms)]                     # slight dodge on the log axis
tags <- data.frame(row = factor(rows[c(1, 1, 1, 2, 2, 2)], levels = rows),
                   hF = factor(levels(D$hF)[c(1:3, 1:3)], levels = levels(D$hF)), lab = letters[1:6])

p <- ggplot(D, aes(x, 100 * p, colour = mF)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.3) +
  geom_text(data = tags, aes(x = 44, y = 104, label = lab), inherit.aes = FALSE, hjust = 0.4, vjust = 0,
            fontface = "bold", size = 3) +
  facet_grid(row ~ hF, labeller = labeller(row = label_wrap_gen(22))) +
  scale_colour_manual(values = cols, name = "Fathers that are outside drones") +
  scale_x_log10(breaks = Ns, labels = c("50", "100", "250", "500", "1,000")) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  coord_cartesian(xlim = c(44, 1120), ylim = c(-2, 102), expand = FALSE, clip = "off") +
  labs(x = "Hives in the apiary", y = "Apiaries (% of runs)") +
  theme_classic(base_size = 8) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 7),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        panel.grid.major.y = element_line(colour = "grey93", linewidth = 0.25),
        strip.background = element_blank(), strip.text.x = element_text(face = "bold", hjust = 0, size = 8.5, margin = margin(0, 0, 4, 4, "mm")),
        strip.text.y = element_text(face = "bold", angle = -90, size = 7.5),
        legend.title = element_text(size = 7.5), legend.text = element_text(size = 7.5),
        legend.key.width = unit(8, "mm"), legend.position = "top", legend.justification = "left",
        legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -2, 0),
        panel.spacing.x = unit(6, "mm"), panel.spacing.y = unit(8, "mm"), plot.margin = margin(2, 2, 2, 5, "mm"))
ggsave(file.path(out, "Fig4_synthesis.pdf"), p, width = 180 * mm, height = 115 * mm, device = cairo_pdf)
ggsave(file.path(out, "Fig4_synthesis.png"), p, width = 180 * mm, height = 115 * mm, dpi = 600, bg = "white")
cat("wrote Fig4_synthesis\n")
