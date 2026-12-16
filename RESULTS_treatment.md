# Control arm: every colony treated before winter

Cells: the Figure 2/3 apiary (250 hives, polygenic, h2 0.2, swarm-founded colonies survive their first winter at 0.3,
independent winters) at 0, 5, 10 and 25% outside drones (scenarios 43, 48, 53, 58). 40 replicates per cell and arm,
same seeds as the untreated runs. Every colony alive in October is treated just before winter; per-colony efficacy is
drawn each year from Normal(mean, SD), truncated to [0, 0.99]. Figure: `paper/FigS3_treatment.{pdf,png}`; numbers:
`paper/FigS3_treatment_summary.csv` (per cell) and `paper/FigS3_treatment_data.csv` (yearly means and SDs).
Untreated survival = expected winter survival of an established colony if it were *not* treated, i.e. the genetic
resistance of the stock. It starts at 0.30 in every arm.

| Outside drones | Arm | Died out | Resistant (untreated surv. >= 0.80) by yr 20 | Untreated surv. yr 20 | yr 30 | Realised surv. (mean, yrs 1-30) | Lowest spring count | Diploid-male brood yr 20 | F yr 20 | csd alleles yr 20 |
|---|---|---|---|---|---|---|---|---|---|---|
| 0% | Untreated | 0% | 72.5% | 0.84 | 0.92 | 0.47 | 18 | 10.0% | 0.15 | 18 |
| 0% | 50% (SD 20) | 0% | 5% | 0.76 | 0.87 | 0.62 | 90 | 2.9% | 0.03 | 53 |
| 0% | 70% (SD 15) | 0% | 0% | 0.67 | 0.80 | 0.71 | 127 | 2.3% | 0.02 | 69 |
| 0% | 90% (SD 5) | 0% | 0% | 0.52 | 0.64 | 0.90 | 208 | 1.5% | 0.01 | 103 |
| 5% | Untreated | 5% | 67.5% | 0.81 | 0.88 | 0.43 | 15 | 11.4% | 0.17 | 37 |
| 5% | 50% (SD 20) | 0% | 2.5% | 0.73 | 0.82 | 0.59 | 87 | 2.4% | 0.03 | 85 |
| 5% | 70% (SD 15) | 0% | 0% | 0.64 | 0.74 | 0.69 | 130 | 1.8% | 0.02 | 106 |
| 5% | 90% (SD 5) | 0% | 0% | 0.49 | 0.56 | 0.90 | 207 | 1.1% | 0.01 | 150 |
| 10% | Untreated | 15% | 50% | 0.78 | 0.84 | 0.38 | 13 | 7.9% | 0.12 | 54 |
| 10% | 50% (SD 20) | 0% | 0% | 0.68 | 0.76 | 0.55 | 87 | 1.9% | 0.02 | 111 |
| 10% | 70% (SD 15) | 0% | 0% | 0.59 | 0.67 | 0.66 | 125 | 1.4% | 0.01 | 134 |
| 10% | 90% (SD 5) | 0% | 0% | 0.46 | 0.51 | 0.89 | 206 | 0.8% | 0.01 | 187 |
| 25% | Untreated | 32.5% | 0% | 0.66 | 0.71 | 0.30 | 9 | 6.7% | 0.12 | 54 |
| 25% | 50% (SD 20) | 0% | 0% | 0.58 | 0.61 | 0.49 | 85 | 1.0% | 0.01 | 178 |
| 25% | 70% (SD 15) | 0% | 0% | 0.51 | 0.53 | 0.61 | 124 | 0.7% | 0.01 | 208 |
| 25% | 90% (SD 5) | 0% | 0% | 0.40 | 0.41 | 0.87 | 204 | 0.4% | 0.00 | 275 |

(Untreated survival and diploid-male brood are means over runs still alive; untreated runs that died out are left out.)

**Reading.**
- Treatment removes the crash and the extinction risk entirely: no treated apiary died out, the lowest spring count
  stays at 85-210 of 250 hives against 9-18 untreated, and inbreeding and diploid-male brood stay low.
- It slows adaptation in proportion to efficacy but does not stop it. In the closed apiary, untreated survival rises
  from 0.30 to 0.92 by year 30 without treatment, to 0.80 at 70% efficacy and 0.64 at 90%. Gene flow and treatment
  compound: at 90% efficacy with 25% outside drones the stock barely moves (0.30 to 0.41).
- Almost no treated run reaches 0.80 untreated survival by year 20 (3 of 480), so the paper's headline outcome
  depends on not treating.
- Why some gain is left: (1) colonies where treatment underperforms still die; (2) in this model a colony's untreated
  October mite count still lowers next year's swarming and drone output. Channel (2) is probably too strong under
  treatment, because a treated colony starts the next season with few mites. The treated gains are therefore best read
  as an upper bound. Also, about 55-67% of winter deaths in the treated arms are swarm-founded colonies dying at the
  fixed swarm-survival rate, which is not selective.
- Not modelled: reinfestation between colonies, mite resistance to the miticide, and mite carryover between years.

## Sex locus under treatment (FigS4_treatment_csd)

`Rscript compare_treatment_csd.R results results_treat paper` draws csd alleles carried by queens, diploid-male brood
and colonies over 5% diploid-male brood for the same cells (`paper/FigS4_treatment_csd.{pdf,png}`, `_data.csv`).
Treatment avoids the early crash, so csd diversity falls slowly instead of collapsing (closed apiary, year 30: 17
alleles untreated, 43-74 treated; diploid-male brood 9.5% untreated, 2-3% treated). In a closed apiary the treated
arms still lose alleles every decade; with 10-25% outside drones they level off at 120-280 alleles.
