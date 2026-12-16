#!/usr/bin/env Rscript
# Headline figure: the fate of every simulated apiary, by heritability, size and outside mating.
# Each run falls into exactly one of four fates:
#   died out                      no colony alive after some winter within 30 years
#   alive, not resistant          alive at year 30, expected untreated winter survival below 0.80 at year 20
#   resistant, sex locus eroded   reached 0.80 by year 20, diploid-male brood above 5% at year 20
#   resistant, sex locus healthy  reached 0.80 by year 20, diploid-male brood at or below 5%
#   Rscript fate.R resultsDir                (reads the rds files, writes fate_by_scenario.csv and three figures)
#   Rscript fate.R resultsDir independent    (redraws the swarm-survival-0.3 figure for independent winters from the CSV)
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); dir <- args[1]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "R", "grid.R")); GRID <- makeGrid()
ink1 <- "#0b0b0b"; ink2 <- "#52514e"; gridc <- "#e6e5e1"; surf <- "#fcfcfb"
fates <- c("Died out", "Alive, but short of 80% winter survival by year 20", "Resistant, but over 5% diploid-male brood",
           "Resistant, with diploid-male brood under 5%")
# validated with the dataviz palette checker (adjacent pairs, light surface): all hard checks pass
fateCols <- setNames(c("#d03b3b", "#eda100", "#6da7ec", "#256abf"), fates)

fromCsv <- length(args) >= 2 && args[2] == "independent"   # Rscript fate.R results independent: redraw from the CSV
if (!fromCsv) {
files <- list.files(dir, pattern = "^scenario_.*\\.rds$", full.names = TRUE)
rows <- lapply(files, function(f) {
  x <- readRDS(f); sc <- GRID[GRID$scenario == x$scenario$scenario, ]
  if (!(sc$arch == "polygenic" && sc$rQW == 0 && !sc$cull && sc$nCsdAlleles == 1e5 && sc$freq == "common")) return(NULL)
  s <- do.call(rbind, lapply(x$reps, function(r) r$summary[, c("extinct", "reachedBy20", "pHomBroodY20")]))
  fate <- ifelse(s$extinct, 1L, ifelse(!s$reachedBy20, 2L, ifelse(s$pHomBroodY20 > 0.05, 3L, 4L)))
  data.frame(scenario = sc$scenario, h2 = sc$h2, N = sc$N, m = sc$m, swarmSurv = sc$swarmSurv, sdYear = sc$sdYear,
             nReps = nrow(s), fate = factor(fates, levels = fates),
             share = as.numeric(table(factor(fate, levels = 1:4))) / nrow(s))
})
D <- do.call(rbind, rows)
write.csv(D, file.path(dir, "fate_by_scenario.csv"), row.names = FALSE)
} else D <- read.csv(file.path(dir, "fate_by_scenario.csv"))

theme_fate <- theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = surf, colour = NA),
        panel.grid = element_blank(),
        axis.text = element_text(colour = ink2), axis.title = element_text(colour = ink2),
        axis.ticks = element_blank(),
        strip.text.x = element_text(colour = ink1, hjust = 0, face = "bold"),
        strip.text.y = element_text(colour = ink1, face = "bold", angle = 0, hjust = 0),
        plot.title = element_text(colour = ink1, face = "bold", size = 15),
        plot.subtitle = element_text(colour = ink2, size = 10.5, margin = margin(b = 8)),
        plot.caption = element_text(colour = ink2, hjust = 0, size = 8.5, margin = margin(t = 10)),
        plot.title.position = "plot", plot.caption.position = "plot",
        legend.position = "top", legend.justification = "left", legend.title = element_blank(),
        legend.text = element_text(colour = ink1, size = 9.5), legend.key.size = unit(0.9, "lines"),
        legend.margin = margin(0, 0, 4, 0), legend.box.margin = margin(0, 0, 0, -6),
        panel.spacing.x = unit(1.2, "lines"), panel.spacing.y = unit(1.1, "lines"))

fatePlot <- function(ss, sy, title, sub, name) {
  d <- D[D$swarmSurv == ss & D$sdYear == sy & D$m %in% c(0, 0.05, 0.10, 0.25) & D$N >= 50, ]
  d$Nf <- factor(format(d$N, big.mark = ",", trim = TRUE), levels = c("50", "100", "250", "500", "1,000"))
  d$hF <- factor(sprintf("Heritability\n%.1f", d$h2), levels = sprintf("Heritability\n%.1f", c(0.3, 0.2, 0.1)))
  mLab <- c("Closed: no outside drones", "5% outside drones", "10% outside drones", "25% outside drones")
  d$mF <- factor(mLab[match(d$m, c(0, 0.05, 0.10, 0.25))], levels = mLab)
  lab <- d[d$fate == fates[4] & d$share >= 0.14, ]
  lab$txt <- sprintf("%.0f%%", 100 * lab$share)
  p <- ggplot(d, aes(Nf, share, fill = fate)) +
    geom_col(width = 0.82, colour = surf, linewidth = 0.5) +          # surface-coloured gap between segments
    geom_text(data = lab, aes(Nf, share / 2, label = txt), colour = "white", size = 2.9, fontface = "bold",
              inherit.aes = FALSE) +
    facet_grid(hF ~ mF, switch = "y") +
    scale_fill_manual(values = fateCols, breaks = rev(fates)) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "50", "100%"), expand = c(0, 0)) +
    labs(title = title, subtitle = sub, x = "Hives in the apiary at the start", y = "Share of simulated apiaries",
         caption = paste0("SIMplyBee, Seeley natural-selection model version 5. No treatment, colonies replaced only by the apiary's own swarms, 30-year runs, 10 to 40 runs per bar.\n",
                          "Unselected stock starts at 30% winter survival. Resistant = expected untreated winter survival of an established colony reaches 80% by year 20.\n",
                          "Diploid-male brood is measured at year 20. Polygenic trait, 100,000 csd alleles in the wider population. White numbers give the dark-blue share.")) +
    guides(fill = guide_legend(nrow = 1)) + theme_fate +
    theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, vjust = 0.5))
  ggsave(file.path(dir, name), p, width = 12.5, height = 7.6, dpi = 200, bg = surf); cat("wrote", name, "\n")
}

if (fromCsv) {
  fatePlot(0.3, 0, "Left to wild swarm survival, resistance with a healthy sex locus needs a large apiary and high heritability",
           "Fate of untreated apiaries when swarms establish as poorly as wild ones (first-winter survival 0.3 of an established colony, as at Ithaca); independent winters",
           "fate_swarms_left_wild_independent_winters.png")
  quit(save = "no")
}
fatePlot(0.5, 0.5, "Natural selection alone produces Varroa resistance only in one corner",
         "Fate of untreated apiaries when swarms are hived and looked after (a new swarm survives its first winter half as often as an established colony)",
         "fate_swarms_looked_after.png")
fatePlot(0.3, 0.5, "Left to wild swarm survival, the corner shrinks to large apiaries with high heritability",
         "Fate of untreated apiaries when swarms establish as poorly as wild ones (first-winter survival 0.3 of an established colony, as at Ithaca)",
         "fate_swarms_left_wild.png")
fatePlot(1, 0, "With free refilling of empty hives (version 4), no apiary dies out and only gene flow and heritability matter",
         "Fate of untreated apiaries when every empty hive gets a swarm that overwinters as well as an established colony",
         "fate_free_refilling.png")
