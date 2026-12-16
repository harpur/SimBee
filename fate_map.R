#!/usr/bin/env Rscript
# Outcome map: one tile per condition (apiary size x outside-drone share), by heritability and swarm survival.
# Tile = share of runs that end resistant with a healthy sex locus (alive at year 30, expected untreated winter
# survival of 0.80 reached by year 20, diploid-male brood at or under 5% at year 20). Where fewer than half
# succeed, small text names the commonest other fate. Reads fate_by_scenario.csv written by fate.R.
#   Rscript fate_map.R resultsDir [sdYear]   (sdYear 0.5 = shared winters, the default; 0 = independent winters)
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); dir <- args[1]
sy <- if (length(args) >= 2) as.numeric(args[2]) else 0.5   # 0 = independent winters
out <- if (sy == 0) "fate_map_independent_winters.png" else "fate_map.png"
ink1 <- "#0b0b0b"; ink2 <- "#52514e"; surf <- "#fcfcfb"
D <- read.csv(file.path(dir, "fate_by_scenario.csv"), check.names = FALSE)
lev <- c("Died out", "Alive, but short of 80% winter survival by year 20", "Resistant, but over 5% diploid-male brood",
         "Resistant, with diploid-male brood under 5%")
why <- c("died out", "not resistant", "diploid males")
W <- reshape(D[, c("scenario", "h2", "N", "m", "swarmSurv", "sdYear", "nReps", "fate", "share")],
             idvar = c("scenario", "h2", "N", "m", "swarmSurv", "sdYear", "nReps"), timevar = "fate", direction = "wide")
for (i in 1:4) names(W)[names(W) == paste0("share.", lev[i])] <- paste0("f", i)
W$success <- W$f4
W$why <- ifelse(W$success < 0.5, why[max.col(as.matrix(W[, c("f1", "f2", "f3")]), ties.method = "first")], "")

sets <- list(c(0.5, sy), c(0.3, sy))
setLab <- c("New swarms survive first winter\nat 0.5 x established colonies",
            "New swarms survive first winter\nat 0.3 x established (as wild)")
d <- do.call(rbind, lapply(1:2, function(i) {
  x <- W[W$swarmSurv == sets[[i]][1] & W$sdYear == sets[[i]][2] & W$m %in% c(0, 0.05, 0.10, 0.25) & W$N >= 50, ]
  x$set <- setLab[i]; x }))
d$set <- factor(d$set, levels = setLab)
d$Nf <- factor(format(d$N, big.mark = ",", trim = TRUE), levels = c("50", "100", "250", "500", "1,000"))
d$mF <- factor(sprintf("%g%%", 100 * d$m), levels = c("25%", "10%", "5%", "0%"))      # closed apiaries on the top row
d$hF <- factor(sprintf("Heritability %.1f", d$h2), levels = sprintf("Heritability %.1f", c(0.1, 0.2, 0.3)))
d$pct <- sprintf("%.0f%%", 100 * d$success)
d$txtCol <- ifelse(d$success >= 0.55, "white", ink1)

p <- ggplot(d, aes(Nf, mF)) +
  geom_tile(aes(fill = success), colour = surf, linewidth = 1.2) +
  geom_text(aes(label = pct, colour = txtCol, y = as.numeric(mF) + ifelse(why == "", 0, 0.13)), size = 4.1, fontface = "bold") +
  geom_text(aes(label = why, y = as.numeric(mF) - 0.2), colour = ink2, size = 2.55) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#f1f0ec", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"),
                       values = c(0, 0.15, 0.4, 0.65, 0.85, 1), limits = c(0, 1),
                       breaks = c(0, 0.5, 1), labels = c("0", "50", "100%"),
                       name = "Apiaries that end resistant with a healthy sex locus") +
  facet_grid(set ~ hF, switch = "y") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = "Natural selection alone delivers Varroa resistance in one corner of the map",
       subtitle = paste0("Each tile is one starting condition. The number is the share of simulated untreated apiaries that survive, reach 80% winter survival\n",
                         "by year 20 and keep diploid-male brood under 5%. Where fewer than half succeed, the small text gives the commonest other fate."),
       x = "Hives in the apiary at the start", y = "Matings with outside (unselected) drones",
       caption = paste0("SIMplyBee, Seeley natural-selection model version 5. No treatment, colonies replaced only by the apiary's own swarms, ", if (sy == 0) "independent winters" else "shared hard winters", ", 30-year runs, 10 to 40 runs per tile.\nSwarms always settle in the apiary's empty hives. The two rows differ only in how often a newly founded colony gets through its first winter. ",
                        "Unselected stock starts at 30% winter survival.\ndied out = no colony left within 30 years; not resistant = alive but short of 80% by year 20; ",
                        "diploid males = resistant, but more than 5% of brood is diploid male at year 20.\nPolygenic trait, 100,000 csd alleles in the wider population.")) +
  guides(fill = guide_colourbar(barwidth = unit(9, "lines"), barheight = unit(0.55, "lines"), title.position = "left", title.vjust = 0.9)) +
  theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = surf, colour = NA), panel.grid = element_blank(),
        axis.text = element_text(colour = ink2, size = 10), axis.title = element_text(colour = ink2),
        axis.title.x = element_text(margin = margin(t = 8)), axis.ticks = element_blank(),
        strip.text.x = element_text(colour = ink1, face = "bold", hjust = 0, size = 12),
        strip.text.y.left = element_text(colour = ink1, face = "bold", angle = 90, size = 9.5, lineheight = 1.05),
        strip.placement = "outside",
        plot.title = element_text(colour = ink1, face = "bold", size = 15),
        plot.subtitle = element_text(colour = ink2, size = 10.5, margin = margin(b = 6)),
        plot.caption = element_text(colour = ink2, hjust = 0, size = 8.5, margin = margin(t = 10)),
        plot.title.position = "plot", plot.caption.position = "plot",
        legend.position = "top", legend.justification = "left",
        legend.title = element_text(colour = ink2, size = 9.5), legend.text = element_text(colour = ink2, size = 8.5),
        legend.margin = margin(0, 0, 2, 0),
        panel.spacing.x = unit(1.3, "lines"), panel.spacing.y = unit(1.3, "lines"))
ggsave(file.path(dir, out), p, width = 12.5, height = 7.8, dpi = 200, bg = surf); cat("wrote", out, "\n")
