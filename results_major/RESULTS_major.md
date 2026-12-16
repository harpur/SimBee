# Block I: three large-effect loci ("a la Gotland")

120 scenarios (ids 608-727), 30 years each, 1,920 runs. Same model as the reference (version 5, heritability 0.2,
no cull, 100,000 csd alleles), with one change to the genetic architecture:

- three loci of large effect sit on the usual 1,000-locus background;
- they start at a frequency of 0.16 in the apiary and in the outside population (the starting frequency of the
  Gotland chromosome 7 marker allele in Lattorff et al. 2015);
- together they hold 60% of the starting genetic variance (20% each), so total heritability is still 0.2;
- they act through the workers only (no queen effect);
- **additive** (ids 608-667): colony value follows the workers' mean dosage. Each allele copy is worth 0.72 SD of
  log mite load per unit of worker dosage, so fixing one locus cuts mites to about a third;
- **dominant** (ids 668-727): a worker with one copy shows the full effect of two. At the same variance share the
  full effect per locus is smaller (0.86 SD against 1.44 SD).

Cells: 50, 100, 250, 500 and 1,000 hives x 0, 5, 10 and 25% outside drones x three persistence settings (free
refilling; swarm survival 0.5 with shared winters; swarm survival 0.3 with shared winters). 20 runs per cell at 50
to 250 hives and 10 at 500 and 1,000. The comparison is block A of the main run at the same cells (40, 20, 10 runs).
The existing scenarios reproduce draw for draw with the new code (checked on scenarios 6 and 491).

Files: `major_summary.csv` (per cell), `major_yearly.csv` (per cell and year), `major_by_rep.csv` (per run),
`major_outcome_map.png`, `major_time_courses.png`; `summary_by_scenario.csv` and `yearly_by_scenario.csv` are the
standard aggregate tables for these 120 scenarios. `Rscript major_loci.R results results_major` rebuilds them.

## What changes

**Resistance arrives sooner, but not in five years.** Mean year in which expected winter survival of an
established colony reaches 0.80 (range over apiary sizes and persistence settings, among runs that reach it):

| Architecture | Closed | 5% outside drones | 10% | 25% |
|---|---|---|---|---|
| Polygenic (reference) | 15 to 17 | 16 to 20 | 18 to 23 | rarely reached |
| 3 major loci, additive | 9 to 11 | 9 to 12 | 9 to 13 | 13 to 18 |
| 3 major loci, dominant | 10 to 15 | 13 to 16 | 13 to 17 | rarely reached |

Realised winter survival of established colonies, 250 hives, closed, swarm survival 0.3:

| Architecture | Year 5 | Year 7 | Year 10 | Year 20 |
|---|---|---|---|---|
| Polygenic (reference) | 0.52 | 0.56 | 0.59 | 0.84 |
| 3 major loci, additive | 0.65 | 0.67 | 0.81 | 0.96 |
| 3 major loci, dominant | 0.59 | 0.74 | 0.78 | 0.83 |

Gotland was at 0.81 to 0.87 in years 5 and 6. The additive major-locus model gets there at about year 10.

**The model does not reproduce the Gotland sweep by selection.** The three alleles rise from 0.16 to a mean of 0.37
at year 7 at every apiary size, and to 0.57 to 0.68 at year 20 when closed (0.43 to 0.49 with 25% outside drones). One of the three reached 0.90 by year 7 in 7 of 1,849
runs, and every one of those apiaries had fallen to one or two colonies. A rise from 0.16 to 0.97 in seven years
needs drift through a bottleneck of that order on top of selection, or a much higher heritability than 0.2.

**Fewer apiaries die out.** Closed, swarm survival 0.3, shared winters (50 / 100 / 250 / 500 / 1,000 hives):
polygenic 70 / 45 / 22 / 15 / 0%; additive 15 / 5 / 10 / 0 / 0%; dominant 65 / 30 / 5 / 0 / 0%.

**The sex locus is better preserved, because the trough is shorter and shallower.** Closed, 250 hives, swarm
survival 0.3, year 20: 13 csd alleles and 14.9% diploid-male brood (polygenic), 30 and 5.7% (additive), 20 and 11.1%
(dominant).

**The corner where everything works is wider.** Share of apiaries that survive, reach 0.80 by year 20 and have
diploid-male brood at or under 5% (swarm survival 0.3, shared winters; polygenic / additive / dominant):

| Outside drones | 100 hives | 250 hives | 500 hives | 1,000 hives |
|---|---|---|---|---|
| 0% | 0 / 0 / 0 | 5 / 45 / 30 | 20 / 70 / 70 | 30 / 100 / 90 |
| 5% | 0 / 0 / 5 | 8 / 60 / 50 | 15 / 100 / 90 | 80 / 100 / 90 |
| 10% | 2 / 25 / 0 | 5 / 80 / 45 | 10 / 90 / 70 | 10 / 100 / 100 |
| 25% | 0 / 30 / 5 | 0 / 65 / 15 | 0 / 90 / 0 | 0 / 90 / 20 |

**Tolerance of gene flow depends on dominance.** With additive major loci, 25% outside drones no longer prevents
resistance: selection on each locus is strong enough to outrun the dilution. With dominant loci of the same
variance share it still does, because each allele has a smaller effect and the susceptible allele is hidden in
heterozygous workers. Outside drones carry the major alleles at 0.16 in both cases.

**Small apiaries still fail.** At 50 and 100 hives almost no apiary ends with diploid-male brood under 5% unless
empty hives are refilled for free and some outside drones come in.

## Caveats

- One parameterisation. The 60% variance share, the equal split over three loci and the 0.16 starting frequency
  are assumptions. A pilot at a 30% share (250 hives, closed, 4 runs) gave 0.80 at year 11 to 13 against 10 to 12.
- Fixing all three additive loci cuts mite load to about 3% of the starting level, which is more than any field
  population shows. The effect size was set by the variance share, not by a measured effect.
- 10 to 20 runs per cell: a share of 0 or 100% at 10 runs still allows a true rate of up to 28% or down to 72%.
- Mite pressure, viruses and mite transfer are unchanged from the reference model.
