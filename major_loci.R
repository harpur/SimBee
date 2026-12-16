#!/usr/bin/env Rscript
# Block I: three large-effect loci ("a la Gotland") against the polygenic reference (block A), same cells.
# The three loci start at 0.16, act through the workers only and hold 60% of the starting genetic variance on the
# usual 1,000-locus background; total heritability stays 0.2. Additive and dominant versions.
#   Rscript major_loci.R referenceDir majorDir
# Writes into majorDir:
#   major_by_rep.csv        one row per run: fate, year 0.80 is reached, year-20 outcomes, major-allele frequencies
#   major_summary.csv       per architecture x cell: die-out, reach by 20, year reached, fate shares, csd, diploid males
#   major_yearly.csv        per architecture x cell x year: means and SD over runs alive, incl. major-allele frequency
#   major_outcome_map.png   outcome map by architecture
#   major_time_courses.png  survival and major-allele frequency through time
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(TRUE); refDir <- args[1]; majDir <- args[2]
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
source(file.path(here, "R", "grid.R")); GRID <- makeGrid()
I <- GRID[GRID$block == "I", ]
key <- function(d) paste(d$N, d$m, d$swarmSurv, d$sdYear)
A <- GRID[GRID$block == "A" & key(GRID) %in% key(I), ]
archLab <- c("Polygenic (reference)", "3 major loci, additive", "3 major loci, dominant")
lab <- function(sc) if (sc$arch == "polygenic") archLab[1] else if (!sc$dom) archLab[2] else archLab[3]

one <- function(sc, dir) {
  f <- file.path(dir, sprintf("scenario_%04d.rds", sc$scenario)); if (!file.exists(f)) return(NULL)
  x <- tryCatch(readRDS(f), error = function(e) NULL); if (is.null(x) || !length(x$reps)) return(NULL)   # file being written
  reps <- lapply(names(x$reps), function(k) {
    r <- x$reps[[k]]; s <- r$summary; y <- r$yearly
    fate <- if (s$extinct) 1L else if (!s$reachedBy20) 2L else if (s$pHomBroodY20 > 0.05) 3L else 4L
    tr <- if (sc$arch == "major") r$qtlTraj[y$year, , drop = FALSE] else matrix(NA_real_, nrow(y), 3)
    at <- function(yr, FUN) if (yr %in% y$year) FUN(tr[y$year == yr, ]) else NA_real_
    list(rep = data.frame(scenario = sc$scenario, arch = lab(sc), N = sc$N, m = sc$m, swarmSurv = sc$swarmSurv,
                          sdYear = sc$sdYear, rep = as.integer(k), fate = fate, extinct = s$extinct,
                          reachedBy20 = s$reachedBy20, yearTarget = s$yearTarget, survExpectedY20 = s$survExpectedY20,
                          pHomBroodY20 = s$pHomBroodY20, nCsdQueensY20 = s$nCsdQueensY20,
                          minSpringShare = if (nrow(y) > 1) min(y$nSpring[-1]) / sc$N else NA_real_,
                          majorMeanY7 = at(7, mean), majorMaxY7 = at(7, max), majorMeanY20 = at(20, mean),
                          majorMaxY20 = at(20, max)),
         yearly = data.frame(scenario = sc$scenario, rep = as.integer(k), year = y$year,
                             survExpected = y$survExpected, survRealized = y$survRealized,
                             survEstablished = y$survEstablished, springShare = y$nSpring / sc$N,
                             meanMites = y$meanMites, nCsdQueens = y$nCsdQueens, pHomBrood = y$pHomBrood,
                             majorMean = rowMeans(tr), majorMax = apply(tr, 1, max)))
  })
  list(rep = do.call(rbind, lapply(reps, `[[`, "rep")), yearly = do.call(rbind, lapply(reps, `[[`, "yearly")))
}
all <- c(lapply(seq_len(nrow(A)), function(i) one(A[i, ], refDir)), lapply(seq_len(nrow(I)), function(i) one(I[i, ], majDir)))
all <- all[!vapply(all, is.null, logical(1))]
R <- do.call(rbind, lapply(all, `[[`, "rep")); Y <- do.call(rbind, lapply(all, `[[`, "yearly"))
R$arch <- factor(R$arch, levels = archLab)
write.csv(R, file.path(majDir, "major_by_rep.csv"), row.names = FALSE)

mn <- function(x) if (any(is.finite(x))) mean(x[is.finite(x)]) else NA_real_
sdv <- function(x) if (sum(is.finite(x)) > 1) sd(x[is.finite(x)]) else NA_real_
S <- do.call(rbind, lapply(split(R, R$scenario), function(d) {
  al <- !d$extinct
  data.frame(d[1, c("scenario", "arch", "N", "m", "swarmSurv", "sdYear")], nReps = nrow(d),
             pExtinct = mean(d$extinct), pReachBy20 = mean(d$reachedBy20), pSuccess = mean(d$fate == 4),
             fDiedOut = mean(d$fate == 1), fStalled = mean(d$fate == 2), fDM = mean(d$fate == 3),
             yearTarget_mean = mn(d$yearTarget), yearTarget_sd = sdv(d$yearTarget), pReached = mean(is.finite(d$yearTarget)),
             survExpectedY20 = mn(d$survExpectedY20[al]), pHomBroodY20 = mn(d$pHomBroodY20[al]),
             nCsdQueensY20 = mn(d$nCsdQueensY20[al]), minSpringShare = mn(d$minSpringShare),
             majorMeanY7 = mn(d$majorMeanY7), pAnyMajorOver90Y7 = mean(d$majorMaxY7 >= 0.9, na.rm = TRUE),
             majorMeanY20 = mn(d$majorMeanY20), pAnyMajorOver90Y20 = mean(d$majorMaxY20 >= 0.9, na.rm = TRUE))
}))
write.csv(S[order(S$arch, S$swarmSurv, S$sdYear, S$m, S$N), ], file.path(majDir, "major_summary.csv"), row.names = FALSE)

Y <- merge(Y, unique(R[, c("scenario", "arch", "N", "m", "swarmSurv", "sdYear")]), by = "scenario")
vars <- c("survExpected", "survRealized", "survEstablished", "springShare", "meanMites", "nCsdQueens", "pHomBrood", "majorMean", "majorMax")
YS <- do.call(rbind, lapply(split(Y, list(Y$scenario, Y$year), drop = TRUE), function(d) {
  o <- data.frame(d[1, c("scenario", "arch", "N", "m", "swarmSurv", "sdYear", "year")], nAlive = nrow(d))
  for (v in vars) { o[[paste0(v, "_mean")]] <- mn(d[[v]]); o[[paste0(v, "_sd")]] <- sdv(d[[v]]) }
  o }))
write.csv(YS[order(YS$scenario, YS$year), ], file.path(majDir, "major_yearly.csv"), row.names = FALSE)

# ---- outcome map by architecture -------------------------------------------------------------------------------
ink1 <- "#0b0b0b"; ink2 <- "#52514e"; surf <- "#fcfcfb"
d <- S[S$sdYear == 0.5, ]
setLab <- c("New swarms survive first winter\nat 0.5 the rate of established colonies",
            "New swarms survive first winter\nat 0.3 the rate (as wild colonies do)")
d$set <- factor(setLab[match(d$swarmSurv, c(0.5, 0.3))], levels = setLab)
d$Nf <- factor(format(d$N, big.mark = ",", trim = TRUE), levels = c("50", "100", "250", "500", "1,000"))
d$mF <- factor(sprintf("%g%%", 100 * d$m), levels = c("25%", "10%", "5%", "0%"))
other <- c("died out", "not resistant", "diploid males")
d$why <- ifelse(d$pSuccess < 0.5, other[max.col(as.matrix(d[, c("fDiedOut", "fStalled", "fDM")]), ties.method = "first")], "")
d$pct <- sprintf("%.0f%%", 100 * d$pSuccess); d$txtCol <- ifelse(d$pSuccess >= 0.55, "white", ink1)
p <- ggplot(d, aes(Nf, mF)) +
  geom_tile(aes(fill = pSuccess), colour = surf, linewidth = 1.2) +
  geom_text(aes(label = pct, colour = txtCol, y = as.numeric(mF) + ifelse(why == "", 0, 0.13)), size = 4.1, fontface = "bold") +
  geom_text(aes(label = why, y = as.numeric(mF) - 0.2), colour = ink2, size = 2.55) +
  scale_colour_identity() +
  scale_fill_gradientn(colours = c("#f1f0ec", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"),
                       values = c(0, 0.15, 0.4, 0.65, 0.85, 1), limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = c("0", "50", "100%"), name = "Apiaries that end resistant with a healthy sex locus") +
  facet_grid(set ~ arch, switch = "y") + scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(title = "Three large-effect loci widen the corner where natural selection works, but small apiaries still fail",
       subtitle = paste0("Same model and heritability (0.2). In the two right-hand columns, three loci starting at a frequency of 0.16 hold 60% of the genetic variance.\n",
                         "The number is the share of untreated apiaries that survive, reach 80% winter survival by year 20 and keep diploid-male brood at or under 5%."),
       x = "Hives in the apiary at the start", y = "Matings with outside (unselected) drones",
       caption = paste0("SIMplyBee, Seeley natural-selection model version 5, shared hard winters, 30-year runs. 20 runs per tile at 50 to 250 hives and 10 at 500 and 1,000 for the major-locus columns;\n",
                        "40, 20 and 10 for the reference. Outside drones carry the major alleles at 0.16. Dominant = a worker with one copy shows the full effect.\n",
                        "died out = no colony left within 30 years; not resistant = alive but short of 80% by year 20; diploid males = resistant, but over 5% of brood is diploid male at year 20.")) +
  guides(fill = guide_colourbar(barwidth = unit(9, "lines"), barheight = unit(0.55, "lines"), title.position = "left", title.vjust = 0.9)) +
  theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = surf, colour = NA), panel.grid = element_blank(),
        axis.text = element_text(colour = ink2, size = 10), axis.title = element_text(colour = ink2),
        axis.title.x = element_text(margin = margin(t = 8)), axis.ticks = element_blank(),
        strip.text.x = element_text(colour = ink1, face = "bold", hjust = 0, size = 12),
        strip.text.y.left = element_text(colour = ink1, face = "bold", angle = 90, size = 9.5, lineheight = 1.05),
        strip.placement = "outside", plot.title = element_text(colour = ink1, face = "bold", size = 15),
        plot.subtitle = element_text(colour = ink2, size = 10.5, margin = margin(b = 6)),
        plot.caption = element_text(colour = ink2, hjust = 0, size = 8.5, margin = margin(t = 10)),
        plot.title.position = "plot", plot.caption.position = "plot", legend.position = "top", legend.justification = "left",
        legend.title = element_text(colour = ink2, size = 9.5), legend.text = element_text(colour = ink2, size = 8.5),
        legend.margin = margin(0, 0, 2, 0), panel.spacing.x = unit(1.3, "lines"), panel.spacing.y = unit(1.3, "lines"))
ggsave(file.path(majDir, "major_outcome_map.png"), p, width = 12.5, height = 7.8, dpi = 200, bg = surf); cat("wrote major_outcome_map.png\n")

# ---- time courses: closed apiaries, swarm survival 0.3, shared winters -------------------------------------------
cols <- setNames(c("#52514e", "#2a78d6", "#eb6834"), archLab)
t <- YS[YS$m == 0 & YS$swarmSurv == 0.3 & YS$sdYear == 0.5 & YS$N %in% c(100, 250, 1000) & YS$nAlive >= 3, ]
t$Nf <- factor(sprintf("%s hives", format(t$N, big.mark = ",", trim = TRUE)), levels = sprintf("%s hives", c("100", "250", "1,000")))
long <- function(v, name) data.frame(t[, c("arch", "Nf", "year")], v = t[[paste0(v, "_mean")]], s = t[[paste0(v, "_sd")]], panel = name)
pn <- c("Expected winter survival,\nestablished colony", "Realised winter survival,\nall colonies",
        "Major-allele frequency\nin queens (mean of 3)")
L <- rbind(long("survExpected", pn[1]), long("survRealized", pn[2]), long("majorMean", pn[3]))
L$panel <- factor(L$panel, levels = pn); L$s[is.na(L$s)] <- 0; L <- L[is.finite(L$v), ]
ref <- data.frame(panel = factor(pn[1:2], levels = pn), y = 0.8)
gl <- data.frame(panel = factor(pn[3], levels = pn), year = 7, v = 0.97, Nf = factor("250 hives", levels = levels(t$Nf)))
p2 <- ggplot(L, aes(year, v, colour = arch, fill = arch)) +
  geom_hline(data = ref, aes(yintercept = y), colour = "grey40", linetype = "22", linewidth = 0.3) +
  geom_ribbon(aes(ymin = pmax(v - s, 0), ymax = pmin(v + s, 1)), alpha = 0.12, colour = NA) + geom_line(linewidth = 0.75) +
  geom_point(data = gl, aes(year, v), inherit.aes = FALSE, shape = 4, size = 2.2, stroke = 0.9, colour = ink1) +
  geom_text(data = gl, aes(year + 1, v, label = "Gotland marker allele, 2007"), inherit.aes = FALSE, hjust = 0, size = 2.7, colour = ink1) +
  facet_grid(panel ~ Nf, switch = "y") + scale_colour_manual(values = cols, name = NULL) + scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(breaks = c(1, 5, 10, 20, 30)) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), expand = c(0, 0)) +
  labs(title = "Large-effect loci bring resistance sooner, but not in five years",
       subtitle = "Closed apiaries, heritability 0.2, swarm-founded colonies survive their first winter at 0.3 the rate of established ones, shared winters.",
       x = "Year without treatment", y = NULL,
       caption = paste0("Means over apiaries still alive, bands +/- 1 SD; a line stops when fewer than 3 apiaries are left. Dashed line at 0.80. The cross marks the Gotland chromosome 7\n",
                        "marker allele, which rose from 0.16 to 0.97 in seven years (Lattorff et al. 2015). Major alleles start at 0.16 here too.")) +
  theme_classic(base_size = 9.5) +
  theme(text = element_text(colour = "black"), axis.text = element_text(colour = "black", size = 8),
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        panel.grid.major.y = element_line(colour = "grey92", linewidth = 0.3), strip.background = element_blank(),
        strip.text.x = element_text(face = "bold", hjust = 0, size = 9.5), strip.text.y.left = element_text(angle = 90, size = 9),
        strip.placement = "outside", plot.title = element_text(face = "bold", size = 12), plot.title.position = "plot",
        plot.subtitle = element_text(size = 8.5, colour = "grey25"), plot.caption = element_text(size = 7.5, colour = "grey25", hjust = 0),
        plot.caption.position = "plot", legend.position = "top", legend.justification = "left", legend.margin = margin(0, 0, -4, 0),
        panel.spacing = unit(4.5, "mm"), plot.margin = margin(3, 4, 3, 3, "mm"))
ggsave(file.path(majDir, "major_time_courses.png"), p2, width = 230, height = 185, units = "mm", dpi = 300, bg = "white"); cat("wrote major_time_courses.png\n")
