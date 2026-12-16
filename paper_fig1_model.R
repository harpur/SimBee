#!/usr/bin/env Rscript
# Figure 1: the model as a simple annual cycle. Polygenic trait, swarm-founded colonies survive their first winter at
# 0.3 the rate of established colonies, independent winters. (The earlier three-panel version is in
# paper/old_settings/paper_fig1_model_3panel.R.)
#   Rscript paper_fig1_model.R outDir
suppressPackageStartupMessages(library(ggplot2))
out <- commandArgs(TRUE)[1]; mm <- 1 / 25.4

box <- data.frame(
  x = c(0, 1, 2, 2, 1, 0), y = c(1, 1, 1, 0, 0, 0),
  head = c("1  Spring", "2  Reproduction", "3  Mating", "4  Hiving", "5  Mite load", "6  Winter"),
  body = c("Colonies that survived\nthe winter",
           "Colonies swarm or replace\ntheir queen; every new queen\nis a daughter of the old one.\nColonies with fewer mites\nswarm more",
           "Each queen mates with about\n15 drones from the apiary;\ncolonies with fewer mites\nsupply more drones",
           "Swarms fill empty hives,\nup to N hives; extra swarms\nleave the apiary",
           "October mite count =\ngenetic value (1,000 loci)\n+ environment",
           "Colonies with high mite loads\ndie. New swarms survive at\n0.3 x the rate of established\ncolonies"))
bw <- 0.8; bh <- 0.66; g <- 0.04
box$x0 <- box$x - bw / 2; box$x1 <- box$x + bw / 2; box$y0 <- box$y - bh / 2; box$y1 <- box$y + bh / 2
arr <- data.frame(x    = c(bw / 2 + g, 1 + bw / 2 + g, 2,            2 - bw / 2 - g, 1 - bw / 2 - g, 0),
                  xend = c(1 - bw / 2 - g, 2 - bw / 2 - g, 2,        1 + bw / 2 + g, bw / 2 + g,     0),
                  y    = c(1, 1, 1 - bh / 2 - g, 0, 0, bh / 2 + g),
                  yend = c(1, 1, bh / 2 + g,     0, 0, 1 - bh / 2 - g))
p <- ggplot() +
  geom_rect(data = box, aes(xmin = x0, xmax = x1, ymin = y0, ymax = y1), fill = "white", colour = "black", linewidth = 0.35) +
  geom_segment(data = arr, aes(x = x, xend = xend, y = y, yend = yend), linewidth = 0.4,
               arrow = arrow(length = unit(1.5, "mm"), type = "closed")) +
  geom_text(data = box, aes(x = x, y = y1 - 0.07, label = head), vjust = 1, fontface = "bold", size = 2.9) +
  geom_text(data = box, aes(x = x, y = y1 - 0.21, label = body), vjust = 1, size = 2.5, lineheight = 0.95) +
  annotate("text", x = 1, y = 0.5, label = "One year. No treatment; winter death is the only selection.", size = 2.5, fontface = "italic") +
  coord_cartesian(xlim = c(-0.43, 2.43), ylim = c(-0.36, 1.36), expand = FALSE, clip = "off") +
  theme_void() + theme(plot.margin = margin(1, 1, 1, 1, "mm"))
ggsave(file.path(out, "Fig1_model.pdf"), p, width = 160 * mm, height = 64 * mm, device = cairo_pdf)
ggsave(file.path(out, "Fig1_model.png"), p, width = 160 * mm, height = 64 * mm, dpi = 600, bg = "white")
cat("wrote Fig1_model\n")
