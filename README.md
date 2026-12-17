# SimBee

> **This project is an experiment in doing research with AI.** It was carried out by me, the repository owner,
> working together with Anthropic's Claude models **Claude Opus** and **Claude Fable**. The model, the R code,
> the simulations, the figures, this README and the [project site](https://harpur.github.io/SimBee/) all came out
> of that collaboration, built on [SIMplyBee](https://github.com/HighlanderLab/SIMplyBee) in R. Read the results
> with that in mind: they have not been peer reviewed.

**Can an untreated honey bee apiary evolve resistance to *Varroa* mites by natural selection alone?**

SimBee is an individual-based simulation of Darwinian (treatment-free) beekeeping, after Seeley (2017). An apiary of
N hives is left untreated for 30 years. Mites, winter, swarming and drone competition decide which colonies pass on
their genes; the beekeeper never ranks colonies or chooses parents. The model tracks mite resistance as a polygenic
trait, the complementary sex determiner (*csd*) locus, diploid-male brood and inbreeding, and asks how large an apiary
must be, and how much mating with outside drones it can absorb, to become resistant without losing its sex alleles.

**Project site:** https://harpur.github.io/SimBee/

Built in R on [SIMplyBee](https://github.com/HighlanderLab/SIMplyBee) 0.4.1 and
[AlphaSimR](https://github.com/gaynorr/AlphaSimR) 1.6.1.

![The annual cycle of the model](paper/Fig1_model.png)

## Main findings

Reference runs (version 6, block J): heritability 0.2, swarm first-winter survival 0.3, independent winters, no
mite exchange between colonies, outside population with 128 *csd* alleles. Sex-locus diversity is the effective
number of *csd* alleles (1 / sum of squared frequencies); about 20 effective alleles give 5% diploid-male brood.

- **An untreated apiary crashes, then grows back only if mite load is heritable.** In a closed apiary of 250 hives,
  colonies fall to about 16 by year 8, and expected untreated winter survival rises from 0.30 to 0.83 by year 20.
  With no genetic variance every apiary died out (150 of 150 runs, version 5).
- **The crash strips the sex locus.** The effective number of *csd* alleles falls from about 100 to under 10 at
  250 hives, and diploid-male brood settles at 13-14%. Apiary size matters more than gene flow: 4, 10, 20 and 29
  effective alleles at year 20 for 50, 250, 500 and 1,000 closed hives; 5-10% outside matings add only a few.
- **Outside drones cost resistance.** 5% outside matings costs little (0.81 against 0.83 at 250 hives); 10% and
  above hold resistance at or below 0.80.
- **Putting it together:** a resistant apiary with no more than 5% diploid-male brood needed a heritability of at
  least 0.2 and about 500 hives or more (45-55% of runs at 500 hives with up to 10% outside matings; 90% at 1,000).
- **A negative queen-worker correlation (-0.5) closes the window for gene flow** (version 5): with 10% outside
  matings almost no apiary persisted and reached 0.80.
- **Reinfestation between colonies removes the advantage of size.** With all hives in one yard, apiaries of every
  size stalled near 0.70 at year 20 and up to 25% of large apiaries died out; yards of 10 or spaced colonies avoid
  collapse but take about a decade longer to reach 0.80, and tolerate less gene flow.
- **Swarm founding:** first-winter survival of 0.5 instead of 0.3 removes most extinctions and speeds adaptation; a
  swarm brood break also removes extinctions and keeps diploid-male brood near 3%, but weakens selection.
- **Treatment removes the crash but stalls adaptation.** With every colony treated before winter no apiary died out,
  but almost no treated run (3 of 480) reached 80% untreated survival by year 20.

See the [Limitations](https://harpur.github.io/SimBee/#limits) on the site: colony density, the contrast between the
apiary and the outside population, and swarm mortality all bear on these conclusions.

Summary tables of every scenario are in the repository (`results/*.csv`).
Interactive explorer: [harpur.github.io/SimBee/#explorer](https://harpur.github.io/SimBee/#explorer).

Full tables: [`results/RESULTS.md`](results/RESULTS.md), [`RESULTS_treatment.md`](RESULTS_treatment.md),
[`results_major/RESULTS_major.md`](results_major/RESULTS_major.md).

## Repository layout

| Path | Contents |
|---|---|
| `R/model.R` | The model: one replicate of the annual cycle (`runReplicate()`, `defaultParams()`) |
| `R/grid.R` | The 862-scenario design (plus blocks for major loci) |
| `run_scenario.R` | Run every replicate of one scenario; resumes if interrupted |
| `run_queue.sh`, `run_treat.sh`, `slurm_array.sh` | Run many scenarios on a workstation or a SLURM cluster |
| `queue_*.txt` | Scenario queues (`scenario replicates` per line) |
| `aggregate.R` | Summarise per-replicate output into `summary_by_scenario.csv`, `yearly_by_scenario.csv`, `qtl_fate.csv` |
| `plots.R`, `time_plots.R`, `fate.R`, `fate_map.R`, `major_loci.R`, `compare_treatment*.R` | Working figures and analyses |
| `paper_fig*.R` | Draft paper figures (180 mm, 8 pt, PDF and 600 dpi PNG) |
| `site_figures.py`, `explorer_data.py` | The figures and explorer data on the project site (Python, matplotlib) |
| `run_queue_r.R`, `queue_v6.txt`, `reps_table.R` | Version 6 runner, queue and per-replicate table |
| `results_v6/` | Version 6 summary tables and `RESULTS_v6.md` |
| `paper/` | Paper figures with their plotted data (`*_data.csv`), figure plan and draft legends |
| `results/`, `results_major/` | Summary tables (CSV), working figures and the results write-ups |
| `tests/` | Smoke tests, checks and the version 4 equivalence test |
| `docs/` | The GitHub Pages site |
| `MODEL.md` | Full model description, parameters, grid and how every figure was made |

The per-replicate `.rds` files (about 500 MB) are not in the repository; `run_scenario.R` regenerates them, and
the summary CSVs built from them are included.

## Quick start

Requires R (built with 4.3.3) and the packages AlphaSimR 1.6.1 and SIMplyBee 0.4.1.

```r
install.packages("AlphaSimR")
remotes::install_github("HighlanderLab/SIMplyBee")
```

```bash
Rscript tests/smoke.R                         # a quick check that the model runs
Rscript run_scenario.R 43 20 results          # scenario 43 (the 250-hive reference apiary), 20 replicates
./run_queue.sh queue_main.txt                 # block A on 4 cores; queue_rest.txt = blocks B-H
sbatch slurm_array.sh                         # all 862 scenarios on a cluster
Rscript aggregate.R results && Rscript plots.R results
Rscript fate.R results                        # needed before the paper figures
Rscript paper_fig2_overview.R results results_null paper
```

One replicate of 30 years takes about 5 s at 50 hives, 20 s at 250 and 90 s at 1,000 on one core. See
[`MODEL.md`](MODEL.md) for every script's arguments.

## The model in brief

Each year, for every colony in an apiary of N hives:

1. **Spring.** Colonies are last winter's survivors. Colony strength falls with mite load and with diploid-male brood.
2. **Swarming** is the only female reproduction. Every new queen is a daughter of her own colony's queen.
3. **Mating.** Each queen mates with about 15 drones. A share *m* come from an unselected outside population; the rest
   come from apiary colonies in proportion to strength.
4. **Hiving.** Swarms fill empty hives up to N; the rest leave.
5. **Mite load.** October mite count = genetic value (1,000 additive loci) + environment, calibrated so unselected
   colonies average 4.52 mites per 100 bees and survive 30% of winters (Underwood et al. 2023).
6. **Winter.** Colonies with high mite loads die. Swarm-founded colonies survive their first winter at 0.3 times the
   rate of established colonies.

## Limitations that bear on the conclusions

- **Colony density is not controlled.** In the version 5 results each colony's mite load depends only on its own
  genotype; there is no reinfestation by drifting or robbing, and no "mite bombs" from collapsing neighbours. The
  "several hundred hives" conclusion therefore describes colonies that do not exchange mites. In one yard, such an
  apiary is the opposite of the widely spaced colonies Darwinian beekeeping calls for, and crowding raises mite loads
  and losses (Seeley & Smith 2015; Peck & Seeley 2019). Version 6 adds reinfestation within yards (see `MODEL.md`):
  with it the advantage of a large apiary disappears (see Main findings and `results_v6/RESULTS_v6.md`). Only one
  setting of the reinfestation terms was run.
- **The apiary and the outside population are assumed to differ greatly.** Outside drones come from an infinite,
  never-selected population that carries 128 equally common *csd* alleles (100,000 in version 5). Managed and
  feral bees exchange genes, share most of the roughly 116-145 *csd* alleles known in the species (Lechner et al. 2014),
  and feral colonies may themselves be under selection by the mite. If the difference is smaller, gene flow costs less
  resistance and restores fewer sex alleles than modelled.
- **Swarm mortality is probably too high.** New swarms get a mite load drawn like an established colony's and then a
  further first-winter survival factor of 0.3, taken from wild colonies that were already living with the mite
  (Seeley 2017b), which counts mite deaths twice unless the two hazards are independent. The brood break that comes with
  swarming, which lowers mite loads (Loftus, Smith & Seeley 2016), is left out. Both deepen the bottleneck; block L
  (swarm survival 0.5, brood break) shows how much: most extinctions disappear.
- **csd allele counts depend on the number of alleles in the outside population.** Counts of distinct *csd*
  haplotypes in the 100,000-allele runs are not biologically meaningful (the starting value is just two per founding
  queen). Diploid-male brood, and the effective number of alleles derived from it, are robust to this choice.

## License

MIT; see [`LICENSE`](LICENSE).

## Status

Results and figures are drafts and may change.
