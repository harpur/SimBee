#!/usr/bin/env Rscript
# Figure 4: putting it together. Every polygenic cell under the paper settings (swarm-founded colonies survive their
# first winter at 0.3 the rate of established colonies, independent winters), crossed over heritability (columns),
# apiary size (x) and outside-drone share (y).
#   top row     % of runs resistant by year 20 (expected untreated winter survival of an established colony >= 0.80)
#   bottom row  % of runs resistant by year 20 AND diploid-male brood at or under 5% at year 20
# Where fewer than half the runs succeed, the commonest other outcome is named under the number.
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
write.csv(W, file.path(out, "Fig4_synthesis_data.csv"), row.names = FALSE)

# top: success = f3 + f4, failures = died out / stalled; bottom: success = f4, failures also include DM > 5%
D <- rbind(transform(W, row = "Resistant by year 20", p = f3 + f4,
                     why = ifelse(f3 + f4 < 0.5, c("died out", "not resistant")[ifelse(f1 >= f2, 1, 2)], "")),
           transform(W, row = "Resistant, with diploid-male\nbrood at or under 5%", p = f4,
                     why = ifelse(f4 < 0.5, c("died out", "not resistant", "DM > 5%")[max.col(cbind(f1, f2, f3), ties.method = "first")], "")))
D$row <- factor(D$row, levels = c("Resistant by year 20", "Resistant, with diploid-male\nbrood at or under 5%"))
D$Nf <- factor(format(D$N, big.mark = ",", trim = TRUE), levels = c("50", "100", "250", "500", "1,000"))
D$mF <- factor(100 * D$m, levels = c(25, 10, 5, 0))
D$hF <- factor(sprintf("Heritability %.1f", D$h2), levels = sprintf("Heritability %.1f", c(0.1, 0.2, 0.3)))
tags <- data.frame(row = factor(levels(D$row)[c(1, 1, 1, 2, 2, 2)], levels = levels(D$row)),
                   hF = factor(levels(D$hF)[c(1:3, 1:3)], levels = levels(D$hF)), lab = letters[1:6])

p <- ggplot(D, aes(Nf, mF)) +
  geom_tile(aes(fill = p), colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.0f", 100 * p), colour = ifelse(p >= 0.55, "white", "black"),
                y = as.numeric(mF) + ifelse(why == "", 0, 0.14)), size = 2.5, fontface = "bold") +
  geom_text(aes(label = why, y = as.numeric(mF) - 0.22), colour = "grey25", size = 1.75) +
  geom_text(data = tags, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = 1.6, vjust = -0.6,
            fontface = "bold", size = 3) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#f1f0ec", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"),
                       values = c(0, 0.15, 0.4, 0.65, 0.85, 1), limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = c("0", "50", "100"), name = "Apiaries (% of runs)") +
  facet_grid(row ~ hF, switch = "y") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  labs(x = "Hives in the apiary", y = "Fathers that are outside drones (%)") +
  guides(fill = guide_colourbar(barwidth = unit(28, "mm"), barheight = unit(2.4, "mm"), title.position = "left",
                                title.vjust = 0.8)) +
  theme_classic(base_size = 8) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 7),
        axis.line = element_blank(), axis.ticks = element_blank(),
        strip.background = element_blank(), strip.placement = "outside",
        strip.text.x = element_text(face = "bold", hjust = 0, size = 8.5),
        strip.text.y.left = element_text(angle = 90, hjust = 0.5, face = "bold", size = 7.5),
        legend.title = element_text(size = 7.5), legend.text = element_text(size = 7),
        legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, -2, 0), panel.spacing.x = unit(5, "mm"), panel.spacing.y = unit(6, "mm"),
        plot.margin = margin(2, 3, 2, 2, "mm"))
ggsave(file.path(out, "Fig4_synthesis.pdf"), p, width = 180 * mm, height = 122 * mm, device = cairo_pdf)
ggsave(file.path(out, "Fig4_synthesis.png"), p, width = 180 * mm, height = 122 * mm, dpi = 600, bg = "white")
cat("wrote Fig4_synthesis\n")
print(range(W$nReps))
print(reshape(transform(D, v = round(100 * p))[, c("row", "h2", "m", "N", "v")], idvar = c("row", "h2", "m"),
              timevar = "N", direction = "wide"), row.names = FALSE)
