# Version 6: reinfestation, swarm brood break, effective csd alleles

**What changed from version 5** (all switches off by default; with them off the model reproduces version 5 draw for
draw, checked against stored version 5 runs by `Rscript tests/equiv_v5.R . <storedResultsDir>`):
- **Reinfestation within yards** (`yardSize`, `driftMax`, `driftHalf`, `yardRef`, `bombShare`). The N hives stand in
  yards of `yardSize` hives (`Inf` = one yard). Each October colonies are placed in randomly chosen hives and a colony's
  mite count becomes M = (1 - d) x M_own + d x (mean own count of its k yard neighbours) + bomb, where
  d = `driftMax` x k / (k + `driftHalf`) is the share of the colony's mites exchanged with neighbours (drifting and
  robbing; mixing keeps the apiary mean unchanged), and
  bomb = `bombShare` x (sum of own counts of yard neighbours that are collapsing this autumn) / k.
  A colony is collapsing when its own count is above `octDeathMites`. Drift rises with the number of neighbours and
  saturates; mite bombs scale with the number of collapsing neighbours (Seeley & Smith 2015, Apidologie 46:716;
  Peck & Seeley 2019, PLoS ONE 14:e0218392). Calibration: `reinfestShift(P, cal)` finds, by Monte Carlo (fixed seed,
  the model's random stream is saved and restored) and `uniroot`, a shift of log own counts such that unselected
  colonies in a yard of `yardRef` hives survive winter at `baseSurvival` (0.30) including drift and mite bombs. Yards
  smaller than `yardRef`, and isolated colonies, are therefore better off than the calibration, larger yards worse.
  `survExpected` stays the expected
  survival of a colony of a given genotype at the reference density without mite bombs; realised survival
  (`survRealized`) includes reinfestation. Because part of a colony's count now reflects its neighbours, the share of
  variance in log mite count explained by the colony's genotype falls; it is reported each year as `r2GMites`.
- **Swarm brood break** (`swarmMiteCut`, `parentMiteCut`): the October mite count of a colony founded by a swarm (prime
  swarm or afterswarm) is multiplied by 1 - `swarmMiteCut`, and that of a parent hive that swarmed and was requeened by a
  daughter by 1 - `parentMiteCut` (Loftus, Smith & Seeley 2016, PLoS ONE 11:e0150362). These are sensitivity
  parameters; no published value is used.
- **New outputs:** `neCsdQueens` and `neCsdPool`, the effective number of csd alleles (1 / sum p^2) among queens and among
  queens plus their mates; `meanMitesOwn`, `meanDrift`, `meanBomb`, `nCollapsing`, `r2GMites` per year; year-20
  `neCsdQueensY20`, `neCsdPoolY20`, `r2GMitesY20`. Diploid-male brood is close to 1 / (effective number of alleles in the
  mating pool), so effective numbers, unlike counts of distinct alleles, are comparable between the 128-allele and
  100,000-allele settings.
- `pilot_v6.R` runs a small pilot of these switches.
- **Grid** (`R/grid.R`): 862 scenarios; new blocks J (scenarios 728-787: the reference design with 128 csd alleles,
  heritability 0.1/0.2/0.3, N 50-1,000, outside matings 0/5/10/25%), K (788-832: reinfestation with `driftMax` 0.5,
  `bombShare` 0.5, `yardSize` Inf/10/1) and L (833-862: brood break 0.5/0.3, swarm survival 0.3 and 0.5). Run with
  `Rscript run_queue_r.R queue_v6.txt results_v6 4`, then `aggregate.R results_v6` and `reps_table.R results_v6`.
  Results: `results_v6/RESULTS_v6.md`.

---

# Version 5: persistence under natural selection

**What changed from version 4:**
- **Swarm establishment** (`swarmSurv`, default 1): a swarm-founded colony (prime swarm or afterswarm in a new nest) survives its first winter at this fraction of an established colony's rate. Version 4 refilled empty hives for free, so an apiary could not fail to rebuild.
- **Shared bad winters** (`sdYear`, default 0): a winter effect common to every colony in the apiary, on the log-mite scale.
- **Runs are 30 years.** Year-20 values are kept for comparison with version 4 (`survExpectedY20`, `FpopY20`, `nCsdQueensY20`, `pHomBroodY20`, `reachedBy20`).
- **New outputs:** `nFounders`, `nDiedFounder`, `survEstablished`, `survFounders`, `yearEff` per year; `minSpring`, `yearMinSpring`, `pReachBy20`, `pExtinctBy20`, `pPersistAndReach` per scenario.
- **Grid** (`R/grid.R`): 607 scenarios in 8 blocks around a reference design (see `results/RESULTS.md`). `nCsdAlleles` and the starting allele-frequency range (`freq`: common 0.05-0.95, rare 0.01-0.10) are now grid columns.
- With both switches off the model reproduces version 4 draw for draw: `Rscript tests/equiv_v4.R .`

**Running:**
```bash
Rscript run_scenario.R 77 20 results     # one scenario, 20 replicates (resumes if interrupted)
./run_queue.sh queue_main.txt            # block A on 4 cores; queue_rest.txt = blocks B-H
sbatch slurm_array.sh                    # all 607 scenarios on a cluster
Rscript aggregate.R results && Rscript plots.R results
```
Built with R 4.3.3, AlphaSimR 1.6.1 and SIMplyBee 0.4.1 (both from GitHub source). Cost on one core for 30 years: about 5 s per replicate at 50 hives, 20 s at 250, 90 s at 1,000 with free refilling; less when the apiary crashes.

**Figures** (`results/`, means +/- 1 SD, probabilities with Wilson 95% intervals): fig1 die-out by size; fig2 persists and reaches 80%; fig3 survival at year 20 and 30; fig4 diploid-male brood; fig5 csd alleles; fig6 inbreeding; fig7 depth of the crash; fig8-12 yearly trajectories (colonies, survival, csd, diploid males, inbreeding); fig13 heritability; fig14 cull; fig15 number of QTL; fig16 queen-worker correlation; fig17 rare alleles; fig18 128 csd alleles.

`plots_v4_reference.R` and `tests/model_v4_reference.R` are the unchanged version 4 files. The rest of this file describes the shared model as of version 4.

---

# The Seeley model: natural selection on mite QTL (SIMplyBee)

This model is the selection half of Seeley's Darwinian beekeeping (Bees for Development Journal 122, 2017). The beekeeper never ranks colonies or chooses parents. Mites, winter, swarming and drone competition decide which colonies pass on genes.

Questions:
- How large must an apiary be, and how much feral drone gene flow can it absorb, to reach 80% untreated survival in 20 years?
- What does it cost in inbreeding and csd diversity?

Built on SIMplyBee 0.4.1 and AlphaSimR 1.6.1.

## The annual cycle (`R/model.R`)

1. **Spring.**
   - Colonies are last winter's survivors. Each carries last October's mite count.
   - *Optional cull* (Seeley's suggestion 10): from year 2 on, the beekeeper kills survivors whose count last October was above 2 mites/100 bees. This removes the worst offenders before they swarm or make drones; at the start it is about 12% of survivors.
2. **Colony strength.** w = (1 − share of homozygous brood) × exp(−0.5 × z), where z is the colony's standardised log mite count. Strength sets swarming and drone output. Colonies with heavy mites or diploid-male brood reproduce less.
3. **Swarming (the only female reproduction).**
   - A colony swarms with probability min(1, 0.9·w).
   - A swarming colony sends out a prime swarm with the old queen, plus Poisson(1·w) afterswarms (at most 2).
   - The parent hive and each afterswarm are headed by daughters the colony rears from its own brood. Bees choose the larvae; there is no grafting from chosen mothers.
   - Non-swarming queens that have survived at least 2 winters are superseded by a daughter with probability 0.3 per year.
4. **Natural mating.**
   - Each new queen mates with a truncated-Poisson number of drones (mean 15).
   - Each father is a feral drone with probability m. Otherwise he comes from a program colony drawn in proportion to its strength, reflecting 10–20% drone comb and drone competition.
5. **Hiving.** The apiary has N hives. Parent hives keep their box, and swarms are hived into empty boxes until none are left. The rest escape and are lost to the program. If survivors swarm too little, hives stay empty and the apiary shrinks.
6. **October and winter.**
   - Every colony gets this season's mite count, log M = μ + (G + e), with Var(G) = h².
   - μ is set so base colonies average 4.52 mites/100 bees (Underwood chemical-free arm).
   - A colony dies once its mites pass 20/100 bees. The October-to-winter rise is set so base colonies survive 30% of winters, which means colonies above ~1.5 mites in October usually die.
   - No treatment.
7. **Extinction.** The apiary is extinct when no colony survives a winter, or the cull removes every colony left.

The mite trait itself and its calibration are identical to the threshold-selection model (v2), so the two schemes can be compared directly.

## Grid (`R/grid.R`, 672 scenarios)

| Factor | Levels |
|---|---|
| Architecture | polygenic (1,000 QTL), oligogenic (10 QTL, variance shares 2–9% rescaled to h²) |
| Queen–worker effect correlation | 0, −0.5 |
| h² of log October mite count | 0.1, 0.2, 0.3 |
| Apiary size N | 10, 25, 50, 100, 250, 500, 1000 |
| Feral drone share m | 0, 0.10, 0.25, 0.50 |
| Worst-offender cull | no, yes |

Every QTL starts with its favourable allele at a frequency between 0.05 and 0.95 (common alleles).

## Outputs (`aggregate.R`)

**`summary_by_scenario.csv`:**
- probability of reaching 80% untreated survival by year 20;
- probability of extinction;
- year-20 mean and SD of: untreated survival, mites, hives occupied, inbreeding F, csd alleles, homozygous brood, colonies producing any diploid males, colonies above 5% diploid-male brood, QTL fixed and lost, queen age, colonies culled and swarms escaped;
- share of apiaries averaging above 5% diploid-male brood (`pApiaryOver5`, with Wilson 95% interval).

**`yearly_by_scenario.csv`:** the yearly mean and SD of every metric.

**`qtl_fate.csv`:** QTL fate by effect-size third.

## Figures (`plots.R`, all mean ± 1 SD)

`_nocull` and `_cull` versions are produced for each of these:

| File | Shows |
|---|---|
| fig1 | Ten year-20 outcomes against apiary size |
| fig2 | Survival by year |
| fig3 | Hives occupied by year |
| fig4 | Mites by year |
| fig7 | Inbreeding, csd alleles and homozygous brood by year, one line per apiary size |
| fig8 | Diploid-male production against a 5% limit: colonies above it, mean share of brood, apiaries averaging above it |

**Additional figures:**
- **fig6:** heritability × architecture × queen–worker r at N = 100.
- **fig9:** the Seeley model (with and without cull) against threshold selection (needs the v2 results directory).
- **fig10:** the N x m cells where mean survival is at least 80% and mean diploid-male brood is under 5%.

**Lethal diploid males (`dmDeath = TRUE`).** Any colony whose queen mated with a csd-matched drone dies that winter, on top of mite deaths. Run it with `start_dmdeath.sh` (sets `BEESIM_OVERRIDES="dmDeath=TRUE"`). Results are in `results_dmdeath/` (summary in `RESULTS_DMDEATH.md`), and `plots_dmdeath.R results_dmdeath results_dm5` draws its figures, including fig9 with versus without lethal diploid males.

A colony counts as "bad" for diploid males when more than 5% of its brood is csd-homozygous (`dmBad = 0.05`, reporting only; it does not change the simulation). Colony strength, and so swarming and drone output, falls in proportion to homozygous brood at any level.

## Running

```bash
Rscript run_scenario.R 77 20 results          # one scenario, 20 replicates
sbatch slurm_array.sh                          # all 672 scenarios
Rscript aggregate.R results && Rscript plots.R results [v2_results_dir]
# pilot results with the 5% count: results_dm5/
```

**Cost:** about 50 s per replicate at N = 1000 and under 10 s at N ≤ 100 (one core, 20 years).

## Assumptions to revisit

These have no direct calibration:
- swarming probability 0.9 and 1 afterswarm per swarming colony at average strength;
- supersedure 0.3 per year;
- strength falls by 40% per SD of log mites (`strengthMites = 0.5`);
- strength falls in proportion to homozygous brood;
- cull at 2 mites/100 bees.

**Not modelled:**
- Seeley's environmental half: spacing, small cavities and propolis;
- reinfestation between colonies, and the mite drop from swarming brood breaks;
- mite evolution;
- a separate tolerance trait (survival is driven by mite load alone);
- escaped swarms joining the feral population (the feral background is held at its starting state);
- bait hives catching feral swarms.

## Headline figure (fate.R)

`Rscript fate.R results` reads the per-run rds files and sorts every run of the heritability x size x feral-share
design into one of four fates: died out; alive but short of 80% winter survival by year 20; resistant with more
than 5% diploid-male brood at year 20; resistant with diploid-male brood at or under 5%. It writes
`results/fate_by_scenario.csv` and three stacked-bar figures, one per swarm-survival setting
(`fate_swarms_looked_after.png`, `fate_swarms_left_wild.png`, `fate_free_refilling.png`).
`Rscript fate_map.R results` draws the same fates as a map (`results/fate_map.png`): one tile per starting condition,
labelled with the share of runs that end resistant with diploid-male brood at or under 5%, and the commonest other
fate where fewer than half succeed.

## Figures for a paper (paper_figures.R)

`Rscript paper_figures.R results paper` writes draft main-text figures in journal format (180 mm wide, 8 pt, PDF and
600 dpi PNG) to `paper/`: Fig2_dynamics, Fig3_outcome_map, Fig4_gene_flow. `paper/figure_plan_and_legends.md` has
the figure plan, draft legends and the open points a reviewer would raise. Run `fate.R` first.


## Time courses at one swarm-survival setting (time_plots.R)

`Rscript time_plots.R results results 0.3` writes three plots for swarm first-winter survival 0.3, panels by apiary
size and lines by outside-drone share: share of apiaries still alive, resistance, and csd alleles carried by queens.
Each comes in two versions, `_independent_winters` and `_shared_winters`.

## Block I: three large-effect loci (major_loci.R)

`arch = "major"` puts three loci of large effect on the 1,000-locus background. They start at 0.16 in the apiary and
in the outside population, act through the workers only and together hold 60% of the starting genetic variance, so
total heritability is unchanged (`majorN`, `majorShare`, `majorFreq`, `majorDom` in `defaultParams()`). Scenarios
608-667 are additive and 668-727 dominant (a worker with one copy shows the full effect). Existing scenarios keep
their random streams and reproduce draw for draw.

    ./run_queue.sh queue_major.txt results_major      # 120 scenarios, about 9 CPU-hours
    Rscript aggregate.R results_major
    Rscript major_loci.R results results_major        # comparison with block A at the same cells

Outputs are in `results_major/`; `RESULTS_major.md` summarises them.


## The no-heritability control and Figure S2 (paper_figS2_size.R)

`queue_null.txt` reruns the polygenic, closed, swarm-survival-0.3 reference cells (scenarios 41-45 and 81-85) with
`BEESIM_OVERRIDES="h2=0"` into `results_null/`, as a control with no genetic variance:

    BEESIM_OVERRIDES="h2=0" xargs -P 4 -L 1 bash -c 'Rscript run_scenario.R "$0" "$1" results_null' < queue_null.txt
    Rscript paper_figS2_size.R results results_null paper

`paper/FigS2_size.{pdf,png}` (formerly Fig2_population) shows colonies alive in spring by heritability (0, 0.1, 0.2,
0.3) and apiary size (100, 250, 1,000); `paper/FigS2_size_data.csv` holds the plotted means and SDs.

## Figure 2: the overall result (paper_fig2_overview.R)

    Rscript paper_fig2_overview.R results results_null paper

One closed apiary of 250 hives (scenarios 43, 143, 243 and the h2 = 0 control): (a) colonies alive in spring,
(b) October mite load, (c) expected winter survival of an established colony, (d) fate of every run.
`paper/Fig2_overview_data.csv` holds the plotted means and SDs.

## Figure 3: the impact of migration (paper_fig3_migration.R)

    Rscript paper_fig3_migration.R results paper

The Figure 2 apiary (250 hives, h2 0.2; scenarios 43, 48, 53, 58 and 428) with 0, 5, 10, 25 and 50% of fathers from
outside: (a) colonies alive, (b) expected winter survival of an established colony, (c) diploid-male brood, (d) fate
of every run. `paper/Fig3_migration_data.csv` holds the plotted means and SDs.

## Figure 4 and Figure S1 (paper_fig4_synthesis.R, paper_figS1_genetics.R)

    Rscript paper_fig4_synthesis.R results paper
    Rscript paper_figS1_genetics.R results results_null paper

Figure 4 maps every polygenic cell under the paper settings (h2 0.1 to 0.3, 50 to 1,000 hives, 0 to 25% outside
drones): the share of runs resistant by year 20, and resistant with diploid-male brood at or under 5%. Figure S1
shows the genetics under Figure 2: mean genetic value, genetic SD, csd alleles and inbreeding.

## Figure 1: the model (paper_fig1_model.R)

`Rscript paper_fig1_model.R paper` draws the annual cycle, the winter-survival rule and the selection gradient from
the parameter values in `R/model.R` and `R/grid.R` (polygenic, swarm survival 0.3, independent winters). Figures
drafted under earlier settings are in `paper/old_settings/`.

## Control arm: every colony treated before winter (run_treat.sh, compare_treatment.R)

`treat = TRUE` treats every colony alive in October just before winter, the usual beekeeping practice. Each colony
gets its own efficacy (share of mites killed) each year, drawn from Normal(`treatEff`, `treatEffSD`) and truncated to
[0, 0.99]. The treated count replaces the October count in both winter-death rules. The untreated October count still
sets next spring's strength (swarming, drone output) and the cull, and `survExpected` stays the expected *untreated*
survival, so it still measures the genetic resistance of the stock. Swarm-founded colonies still die at the
`swarmSurv` rate. There is no carryover: mites are redrawn each October, so treatment protects one winter only, and
neither reinfestation nor mite resistance to the treatment is modelled. With `treat = FALSE` (the default) no extra
random draws are made and every existing scenario reproduces draw for draw. New yearly outputs: `meanTreatEff`,
`meanMitesTreated`, `survUntreatedRealized` (who would have survived without treatment, same draws).

    ./run_treat.sh                                              # 4 cells x 3 efficacies x 40 reps, ~1 h on 4 cores
    Rscript compare_treatment.R results results_treat paper     # FigS3_treatment.{pdf,png} + _data.csv + _summary.csv

Cells: the Figure 2/3 apiary (250 hives, polygenic, h2 0.2, swarm survival 0.3, independent winters) at 0, 5, 10
and 25% outside drones (scenarios 43, 48, 53, 58), with efficacy 90% (SD 5), 70% (SD 15) and 50% (SD 20), written to
`results_treat90/`, `results_treat70/` and `results_treat50/`.
