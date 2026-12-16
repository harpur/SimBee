# Figure plan and draft legends for a paper

Figures are in this folder as vector PDF and 600 dpi PNG, 160 to 180 mm wide, 8 pt type, no in-figure titles. Each
has its own script (below) and a `_data.csv` with the plotted values.

## Main text

Settings for every figure: polygenic trait only; swarm-founded colonies survive their first
winter at 0.3 the rate of established colonies; independent winters (no shared winter effect).

| Item | Content | Script | Status |
|---|---|---|---|
| Figure 1 | The model as a simple annual cycle | `Rscript paper_fig1_model.R paper` | Drafted |
| Figure 2 | The overall result in one reference apiary (250 hives, closed): colonies alive, October mite load, winter survival and the fate of every run, by heritability, with a no-heritability control | `Rscript paper_fig2_overview.R results results_null paper` | Drafted |
| Figure 3 | Impact of migration in the same apiary: colonies alive, winter survival, diploid-male brood and the fate of every run, by outside-drone share 0 to 50% | `Rscript paper_fig3_migration.R results paper` | Drafted |
| Figure 4 | Putting it together: % of runs resistant, and resistant with a healthy sex locus, against apiary size (50 to 1,000), one line per outside-drone share (0 to 25%), one column per heritability. The earlier tile version is in `paper/old_settings/` | `Rscript paper_fig4_synthesis.R results paper` | Drafted |
| Table 1 | Parameters, values and sources (Underwood calibration, Seeley life-history values, heritability range) | | To write |
| Table 2 | Smallest apiary that persists and reaches 80% survival in at least 90% of runs, with and without the diploid-male limit | | In the results doc, to redo with the settings above |

## Supplement

| Item | Content | Script | Status |
|---|---|---|---|
| Figure S1 | The genetics under Figure 2: change in mean genetic value, genetic SD, csd alleles and inbreeding, by heritability, with the control | `Rscript paper_figS1_genetics.R results results_null paper` | Drafted |
| Figure S2 | Apiary size: colonies alive over time at 100, 250 and 1,000 hives, by heritability, with the control | `Rscript paper_figS2_size.R results results_null paper` | Drafted |
| Figure S3 | Major-locus architecture (3 loci, Gotland-like) against the polygenic reference | `Rscript major_loci.R results results_major` | Results in `results_major/`, figure to redraw with the settings above |

Other supplementary material:

- Sensitivity to the queen-worker correlation, the worst-offender cull, rare starting alleles and 128 csd alleles
  (existing figures 14 to 18, drawn under the earlier settings).
- Full tables for every block (`results/RESULTS.md`).
- Check that version 5 reproduces version 4 with both switches off (`tests/equiv_v4.R`).
- Comparison with field data: Gotland (150 colonies, fewer than 30 at the low point, stable by year 5) and Ithaca
  (founder and established-colony survival).

Earlier drafts under other settings (shared winters, other swarm survival) are in `paper/old_settings/`.

## Draft legends

**Figure 1. The model.** Each simulated year, for every colony in an apiary of N hives. No colony is treated,
culled or replaced by the beekeeper, and every new queen is a daughter of her own colony's queen, so winter death
is the only selection. Mite load is a polygenic trait (1,000 additive loci). A swarm-founded colony survives its
first winter at 0.3 times the rate of an established colony with the same mite load, and each colony draws its
own winter. Winter survival is calibrated so that unselected stock survives at 0.30 (Underwood et al. 2023).

**Figure 2. An untreated apiary crashes, and grows back as resistance rises only when mite load is heritable.**
One closed apiary of 250 hives (no outside drones and no incoming swarms) over 30 years without treatment. Polygenic trait, independent winters (each colony
draws its own winter luck), and swarm-founded colonies survive their first winter at 0.3 the rate of established
colonies. Lines are the heritability of mite load; the dashed control has no genetic variance (heritability 0).
(a) Colonies alive in spring as a percentage of hives, with apiaries that died out counted as zero. (b) Mean October
mite load (mites per 100 bees). (c) Expected untreated winter survival of an established colony; the dashed line
marks 0.80. In b and c, means are over apiaries still alive and are shown only while at least 10 runs remain, so the
control and heritability 0.1 lines stop early. Bands are +/- 1 SD. (d) Fate of every run: died out within 30 years,
alive at year 30 but short of 0.80 by year 20, or resistant (0.80 reached by year 20). 40 runs at heritability 0 and
0.2, 20 at 0.1 and 0.3.

**Figure 3. Mating with outside drones slows the recovery and, above about 10%, prevents resistance.** The same
apiary as Figure 2 (250 hives, polygenic trait, heritability of mite load 0.2, independent winters, swarm-founded
colonies survive their first winter at 0.3 the rate of established colonies). Lines are the share of each queen's
fathers that are drones from outside the apiary; 0% is the closed apiary of Figure 2. Outside drones come from a
large unselected population that carries every sex allele, so they bring in both susceptibility and new sex alleles.
No swarms enter from outside. (a) Colonies alive in spring as a percentage of hives, with apiaries that died out
counted as zero. (b) Expected untreated winter survival of an established colony; the dashed line marks 0.80.
(c) Percentage of brood that is diploid male; the dashed line marks 5%. In b and c, means are over apiaries still
alive and are shown only while at least 10 runs remain. Lines are means; SDs are in Fig3_migration_data.csv. (d) Fate
of every run: died out within 30 years; alive at year 30 but short of 0.80 by year 20; resistant by year 20 with
diploid-male brood at year 20 above 5%; or resistant with diploid-male brood at or under 5%. Runs per setting are in
brackets.

**Figure 4. A resistant apiary with a healthy sex locus needs heritability of at least 0.2, a few hundred hives and
no more than about 10% outside matings.** Every polygenic starting condition under the paper settings (swarm-founded
colonies survive their first winter at 0.3 the rate of established colonies, independent winters). Columns are the
heritability of mite load, x is the number of hives in the apiary (log scale) and lines are the share of each
queen's fathers that are drones from unselected stock outside the apiary. (a to c) Percentage of runs that reached
an expected untreated winter survival of 0.80 by year 20. (d to f) Percentage of runs that did so and also had
diploid-male brood at or under 5% at year 20. 40 runs per point at heritability 0.2 and 50 to 250 hives, 20 at 500
hives and 10 at 1,000 hives; 20 runs per point at heritability 0.1 and 0.3 and 50 to 250 hives, 10 above. Points
from 10 runs carry Wilson 95% intervals of about +/- 30 points (Fig4_synthesis_data.csv lists every interval).

## Supplementary legends

**Figure S1. Selection moves the apiary's genetic value steadily while keeping most of its genetic variance, but
the crash strips the sex locus.** The apiary of Figure 2 (250 hives, closed). Lines are the heritability of mite
load; the dashed control has none. (a) Change in the apiary's mean genetic value for mite load since year 1, in
phenotypic standard deviations (negative is fewer mites). (b) Genetic standard deviation among colonies, relative to
year 1. (c) Number of csd alleles carried by queens (the founding 250 queens carry about 500). (d) Inbreeding,
measured as the loss of expected heterozygosity at neutral markers since the start. Means over apiaries still alive,
shown while at least 10 runs remain; bands are +/- 1 SD.

**Figure S2. Apiary size: an untreated apiary crashes and then grows back, and only when mite load is heritable.** Colonies
alive in spring as a percentage of hives, over 30 years without treatment, in apiaries of (a) 100, (b) 250 and
(c) 1,000 hives. Polygenic trait, closed apiaries (no outside drones), independent winters (each colony draws its
own winter luck), and swarm-founded colonies survive their first winter at 0.3 the rate of established colonies.
Lines are the heritability of mite load; the dashed control has no genetic variance (heritability 0), and every
control apiary died out (150 of 150 runs, median 7 winters, at most 12). Lines are means over all runs, with
apiaries that died out counted as zero, and bands are +/- 1 SD. 40 runs per line at 100 and 250 hives (20 at
heritability 0.1 and 0.3) and 10 at 1,000 hives.

## Earlier figures (old settings, in `paper/old_settings/`)

**Earlier Figure 2 (old settings, in `paper/old_settings/`). An untreated apiary crashes, then recovers as resistance rises, and the crash strips the sex locus.**
Closed apiary of 250 hives, heritability of mite load 0.2, polygenic trait. Lines are means over runs still alive
(40 runs per setting) and bands are +/- 1 SD. Colours give the first-winter survival of swarm-founded colonies
relative to established colonies; the two lower settings also include a winter effect shared by the whole apiary.
(a) Colonies alive in spring as a percentage of hives. (b) Expected untreated winter survival of an established
colony; the dashed line marks 0.80. (c) Number of csd alleles carried by queens. (d) Percentage of brood that is
diploid male; the dashed line marks 5%.

**Earlier Figure 3 (old settings). Natural selection alone yields a resistant apiary with a healthy sex locus only when heritability is
high, the apiary is large and few queens mate with outside drones.** Each tile is one starting condition. Numbers
and shading give the percentage of simulated apiaries that are alive at year 30, reached an expected untreated
winter survival of 0.80 by year 20 and had diploid-male brood at or under 5% at year 20. Where fewer than half
succeed, the commonest other outcome is named: extinct (no colony left within 30 years), stalled (alive, but short
of 0.80 by year 20) or DM > 5% (resistant, but more than 5% diploid-male brood). Columns are the heritability of
mite load. Rows are the first-winter survival of swarm-founded colonies relative to established colonies (0.3 is
the value for wild colonies at Ithaca). All runs include a shared winter effect. 10 to 40 runs per tile.

**Earlier Figure 4 (old settings). A small share of outside drones protects the sex locus at little cost to resistance; a large share
prevents resistance.** Heritability 0.2, polygenic trait, shared winter effect. Columns are the first-winter
survival of swarm-founded colonies relative to established colonies. (a, b) Expected untreated winter survival at
year 30; the dashed line marks 0.80. (c, d) Percentage of brood that is diploid male at year 20; the dashed line
marks 5%. (e, f) Percentage of apiaries that end resistant with diploid-male brood at or under 5%, as in Figure 3.
Points in a to d are means over runs still alive with +/- 1 SD; bars in e and f are Wilson 95% intervals. Missing
points are conditions in which no run survived. 10 to 40 runs per point.

## What a reviewer will ask for before these are final

- More runs per condition. Cells rest on 10 to 40 runs, so a Wilson interval at 10 runs spans about 30 points
  either side. Aim for 100 or more per cell in the conditions shown in the main figures.
- Interactions. The design varies one factor at a time around the reference, except heritability, which is crossed
  with size, gene flow and swarm survival. Cull, architecture and rare alleles are not crossed with heritability.
- Thresholds. The 80% survival and 5% diploid-male limits are choices. Report the continuous outcomes beside them
  (Figure 4 a to d do this) and show that conclusions hold at 70% and 90%, and at 2% and 10%.
- Calibration of the two new parameters. Swarm first-winter survival rests on one population, and the SD of the
  shared winter effect (0.5 on the log-mite scale) is not fitted to any loss series.
- A statistical summary. A binomial model of success on log apiary size, outside-drone share, heritability and
  swarm survival would give effect sizes and smooth contours for Figure 3.
