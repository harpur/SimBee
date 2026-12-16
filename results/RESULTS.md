# Version 5 results: can an untreated apiary persist and adapt?

607 scenarios, 30 years each. Version 5 is version 4 (Seeley natural-selection model, Underwood winter-death
calibration, 5% October cutoff, diploid males cost strength only) plus two switches:

- `swarmSurv`: first-winter survival of a swarm-founded colony (prime swarm or afterswarm in a new nest)
  relative to an established colony with the same mites. 1 = version 4 (free refilling).
- `sdYear`: SD of a winter effect shared by every colony in the apiary (log-mite scale). 0 = independent winters.

With both switches off the model reproduces version 4 draw for draw (`tests/equiv_v4.R`).

**Design.** Blocks around one reference design, not a full factorial.

| Block | Scenario ids | What varies | Replicates |
|---|---|---|---|
| A | 1-100 | Reference: polygenic, h2 0.2, r 0, no cull, 100,000 csd alleles, common alleles. N 50-1,000 x m 0/5/10/25% x 5 persistence settings | 40 (20 at N=500, 10 at N=1,000) |
| B | 101-300 | Heritability 0.1 and 0.3 | 20 (10 at N>=500) |
| C | 301-400 | Worst-offender cull (kill survivors above 2 mites/100 bees last October, from year 2) | 20 (10) |
| D | 401-450 | Feral drone share 2% and 50% | 20 (10) |
| E | 451-490 | N = 10 and 25 | 20 |
| F | 491-544 | Oligogenic (10 QTL) and/or queen-worker correlation -0.5; N 100/250/500, m 0/10% | 20 (10) |
| G | 545-589 | 128 csd alleles instead of 100,000; m 0/5/10% | 20 (10) |
| H | 590-607 | Favourable alleles start rare (0.01-0.10); N 100/250/1,000, m 0/10% | 20 (10) |

**Outcomes.** "Dies out" = no colony alive after some winter within 30 years. "Persists and reaches 80%" = alive at
year 30 and expected untreated winter survival of an established colony reached 0.80 by year 20. Survival, F, csd
and diploid-male values are means over runs still alive. Probabilities at 10 replicates have wide intervals
(0 of 10 still allows a true rate up to 28%).

## Reference design (blocks A, D, E)

**Apiary dies out within 30 years**

| Swarm survival, winters | Feral drones | 10 | 25 | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 45% | 0% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 2% |  |  | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 5% | 65% | 0% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 40% | 0% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 25% | 35% | 10% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 50% |  |  | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 0% | 70% | 30% | 10% | 2% | 0% | 0% | 0% |
| 0.5, independent | 2% |  |  | 5% | 0% | 0% | 0% | 0% |
| 0.5, independent | 5% | 85% | 65% | 18% | 0% | 0% | 0% | 0% |
| 0.5, independent | 10% | 90% | 35% | 15% | 2% | 0% | 0% | 0% |
| 0.5, independent | 25% | 90% | 70% | 12% | 15% | 0% | 0% | 0% |
| 0.5, independent | 50% |  |  | 40% | 20% | 0% | 0% | 0% |
| 0.5, shared bad winters | 0% | 80% | 60% | 25% | 12% | 2% | 0% | 0% |
| 0.5, shared bad winters | 2% |  |  | 25% | 10% | 5% | 0% | 0% |
| 0.5, shared bad winters | 5% | 85% | 80% | 32% | 15% | 2% | 0% | 0% |
| 0.5, shared bad winters | 10% | 90% | 50% | 50% | 15% | 0% | 0% | 0% |
| 0.5, shared bad winters | 25% | 90% | 55% | 45% | 18% | 5% | 5% | 0% |
| 0.5, shared bad winters | 50% |  |  | 55% | 30% | 15% | 0% | 0% |
| 0.3, independent | 0% | 95% | 60% | 57% | 48% | 0% | 0% | 0% |
| 0.3, independent | 2% |  |  | 50% | 25% | 5% | 0% | 0% |
| 0.3, independent | 5% | 90% | 80% | 52% | 35% | 5% | 0% | 0% |
| 0.3, independent | 10% | 95% | 75% | 68% | 40% | 15% | 0% | 0% |
| 0.3, independent | 25% | 95% | 95% | 78% | 55% | 32% | 0% | 0% |
| 0.3, independent | 50% |  |  | 95% | 90% | 90% | 70% | 30% |
| 0.3, shared bad winters | 0% | 100% | 85% | 70% | 45% | 22% | 15% | 0% |
| 0.3, shared bad winters | 2% |  |  | 75% | 60% | 15% | 10% | 10% |
| 0.3, shared bad winters | 5% | 95% | 70% | 68% | 48% | 30% | 15% | 0% |
| 0.3, shared bad winters | 10% | 95% | 85% | 68% | 55% | 35% | 15% | 0% |
| 0.3, shared bad winters | 25% | 100% | 90% | 88% | 82% | 52% | 25% | 10% |
| 0.3, shared bad winters | 50% |  |  | 100% | 100% | 85% | 90% | 80% |

**Apiary persists and reaches 80% survival by year 20**

| Swarm survival, winters | Feral drones | 10 | 25 | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 25% | 60% | 85% | 100% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 2% |  |  | 75% | 90% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 5% | 15% | 45% | 62% | 82% | 92% | 100% | 100% |
| 1.0, independent (version 4) | 10% | 20% | 20% | 32% | 48% | 55% | 45% | 70% |
| 1.0, independent (version 4) | 25% | 5% | 10% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 50% |  |  | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 0% | 25% | 45% | 65% | 90% | 100% | 100% | 100% |
| 0.5, independent | 2% |  |  | 70% | 80% | 90% | 90% | 100% |
| 0.5, independent | 5% | 10% | 25% | 48% | 68% | 85% | 100% | 100% |
| 0.5, independent | 10% | 10% | 20% | 22% | 38% | 28% | 55% | 70% |
| 0.5, independent | 25% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 50% |  |  | 0% | 0% | 0% | 0% | 0% |
| 0.5, shared bad winters | 0% | 15% | 40% | 55% | 68% | 95% | 95% | 100% |
| 0.5, shared bad winters | 2% |  |  | 65% | 55% | 90% | 100% | 100% |
| 0.5, shared bad winters | 5% | 10% | 10% | 38% | 65% | 88% | 85% | 100% |
| 0.5, shared bad winters | 10% | 5% | 35% | 30% | 38% | 38% | 45% | 70% |
| 0.5, shared bad winters | 25% | 5% | 10% | 8% | 2% | 0% | 0% | 0% |
| 0.5, shared bad winters | 50% |  |  | 0% | 5% | 0% | 0% | 0% |
| 0.3, independent | 0% | 5% | 30% | 30% | 48% | 72% | 90% | 90% |
| 0.3, independent | 2% |  |  | 35% | 60% | 70% | 80% | 100% |
| 0.3, independent | 5% | 10% | 10% | 32% | 35% | 65% | 80% | 90% |
| 0.3, independent | 10% | 5% | 5% | 18% | 12% | 50% | 35% | 40% |
| 0.3, independent | 25% | 0% | 5% | 0% | 10% | 0% | 0% | 0% |
| 0.3, independent | 50% |  |  | 0% | 0% | 0% | 0% | 0% |
| 0.3, shared bad winters | 0% | 0% | 15% | 25% | 45% | 68% | 75% | 90% |
| 0.3, shared bad winters | 2% |  |  | 15% | 30% | 65% | 70% | 90% |
| 0.3, shared bad winters | 5% | 5% | 30% | 25% | 38% | 55% | 70% | 90% |
| 0.3, shared bad winters | 10% | 5% | 5% | 22% | 30% | 35% | 45% | 30% |
| 0.3, shared bad winters | 25% | 0% | 0% | 0% | 8% | 5% | 0% | 10% |
| 0.3, shared bad winters | 50% |  |  | 0% | 0% | 10% | 0% | 0% |

**Untreated winter survival at year 20 (start 0.30)**

| Swarm survival, winters | Feral drones | 10 | 25 | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.80 | 0.83 | 0.85 | 0.86 | 0.87 | 0.87 | 0.87 |
| 1.0, independent (version 4) | 2% |  |  | 0.83 | 0.85 | 0.86 | 0.86 | 0.86 |
| 1.0, independent (version 4) | 5% | 0.72 | 0.78 | 0.81 | 0.82 | 0.83 | 0.84 | 0.84 |
| 1.0, independent (version 4) | 10% | 0.69 | 0.75 | 0.77 | 0.79 | 0.80 | 0.80 | 0.80 |
| 1.0, independent (version 4) | 25% | 0.63 | 0.68 | 0.68 | 0.69 | 0.69 | 0.70 | 0.70 |
| 1.0, independent (version 4) | 50% |  |  | 0.55 | 0.54 | 0.56 | 0.56 | 0.56 |
| 0.5, independent | 0% | 0.83 | 0.81 | 0.82 | 0.85 | 0.86 | 0.87 | 0.87 |
| 0.5, independent | 2% |  |  | 0.81 | 0.82 | 0.84 | 0.85 | 0.85 |
| 0.5, independent | 5% | 0.78 | 0.80 | 0.79 | 0.81 | 0.83 | 0.84 | 0.83 |
| 0.5, independent | 10% | 0.86 | 0.73 | 0.76 | 0.78 | 0.79 | 0.80 | 0.80 |
| 0.5, independent | 25% | 0.57 | 0.66 | 0.64 | 0.67 | 0.70 | 0.70 | 0.71 |
| 0.5, independent | 50% |  |  | 0.55 | 0.55 | 0.56 | 0.58 | 0.57 |
| 0.5, shared bad winters | 0% | 0.80 | 0.88 | 0.84 | 0.84 | 0.87 | 0.87 | 0.89 |
| 0.5, shared bad winters | 2% |  |  | 0.83 | 0.81 | 0.85 | 0.86 | 0.86 |
| 0.5, shared bad winters | 5% | 0.74 | 0.75 | 0.79 | 0.82 | 0.83 | 0.83 | 0.85 |
| 0.5, shared bad winters | 10% | 0.66 | 0.76 | 0.77 | 0.78 | 0.79 | 0.79 | 0.81 |
| 0.5, shared bad winters | 25% | 0.71 | 0.69 | 0.67 | 0.70 | 0.71 | 0.71 | 0.70 |
| 0.5, shared bad winters | 50% |  |  | 0.56 | 0.57 | 0.58 | 0.55 | 0.58 |
| 0.3, independent | 0% | 0.92 | 0.87 | 0.83 | 0.86 | 0.84 | 0.86 | 0.86 |
| 0.3, independent | 2% |  |  | 0.80 | 0.82 | 0.83 | 0.84 | 0.85 |
| 0.3, independent | 5% | 0.82 | 0.76 | 0.82 | 0.78 | 0.81 | 0.82 | 0.82 |
| 0.3, independent | 10% | 0.77 | 0.72 | 0.78 | 0.73 | 0.78 | 0.79 | 0.79 |
| 0.3, independent | 25% | 0.38 | 0.60 | 0.66 | 0.70 | 0.69 | 0.70 | 0.70 |
| 0.3, independent | 50% |  |  | 0.70 | 0.65 | 0.52 | 0.56 | 0.56 |
| 0.3, shared bad winters | 0% | – | 0.85 | 0.86 | 0.85 | 0.86 | 0.85 | 0.84 |
| 0.3, shared bad winters | 2% |  |  | 0.80 | 0.81 | 0.83 | 0.84 | 0.86 |
| 0.3, shared bad winters | 5% | 0.71 | 0.87 | 0.82 | 0.80 | 0.83 | 0.81 | 0.83 |
| 0.3, shared bad winters | 10% | 0.82 | 0.74 | 0.81 | 0.79 | 0.77 | 0.78 | 0.79 |
| 0.3, shared bad winters | 25% | – | 0.71 | 0.67 | 0.71 | 0.70 | 0.69 | 0.72 |
| 0.3, shared bad winters | 50% |  |  | – | – | 0.64 | 0.53 | 0.63 |

**Untreated winter survival at year 30**

| Swarm survival, winters | Feral drones | 10 | 25 | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.86 | 0.91 | 0.92 | 0.94 | 0.94 | 0.95 | 0.95 |
| 1.0, independent (version 4) | 2% |  |  | 0.90 | 0.92 | 0.93 | 0.93 | 0.93 |
| 1.0, independent (version 4) | 5% | 0.74 | 0.85 | 0.88 | 0.90 | 0.91 | 0.91 | 0.91 |
| 1.0, independent (version 4) | 10% | 0.73 | 0.81 | 0.84 | 0.85 | 0.86 | 0.86 | 0.86 |
| 1.0, independent (version 4) | 25% | 0.63 | 0.67 | 0.71 | 0.73 | 0.73 | 0.73 | 0.74 |
| 1.0, independent (version 4) | 50% |  |  | 0.55 | 0.57 | 0.57 | 0.57 | 0.57 |
| 0.5, independent | 0% | 0.86 | 0.87 | 0.90 | 0.92 | 0.94 | 0.95 | 0.94 |
| 0.5, independent | 2% |  |  | 0.89 | 0.91 | 0.92 | 0.93 | 0.93 |
| 0.5, independent | 5% | 0.78 | 0.83 | 0.87 | 0.88 | 0.90 | 0.91 | 0.91 |
| 0.5, independent | 10% | 0.86 | 0.78 | 0.82 | 0.85 | 0.86 | 0.87 | 0.86 |
| 0.5, independent | 25% | 0.71 | 0.69 | 0.68 | 0.72 | 0.74 | 0.74 | 0.75 |
| 0.5, independent | 50% |  |  | 0.54 | 0.58 | 0.59 | 0.58 | 0.59 |
| 0.5, shared bad winters | 0% | 0.81 | 0.90 | 0.90 | 0.92 | 0.94 | 0.94 | 0.96 |
| 0.5, shared bad winters | 2% |  |  | 0.90 | 0.90 | 0.93 | 0.93 | 0.93 |
| 0.5, shared bad winters | 5% | 0.76 | 0.86 | 0.86 | 0.88 | 0.91 | 0.90 | 0.91 |
| 0.5, shared bad winters | 10% | 0.69 | 0.83 | 0.83 | 0.84 | 0.86 | 0.85 | 0.88 |
| 0.5, shared bad winters | 25% | 0.74 | 0.71 | 0.69 | 0.74 | 0.75 | 0.74 | 0.74 |
| 0.5, shared bad winters | 50% |  |  | 0.61 | 0.56 | 0.59 | 0.58 | 0.61 |
| 0.3, independent | 0% | 0.95 | 0.92 | 0.89 | 0.92 | 0.92 | 0.94 | 0.94 |
| 0.3, independent | 2% |  |  | 0.87 | 0.90 | 0.91 | 0.92 | 0.93 |
| 0.3, independent | 5% | 0.77 | 0.73 | 0.87 | 0.85 | 0.88 | 0.90 | 0.90 |
| 0.3, independent | 10% | 0.89 | 0.75 | 0.80 | 0.77 | 0.84 | 0.85 | 0.86 |
| 0.3, independent | 25% | 0.73 | 0.62 | 0.70 | 0.69 | 0.73 | 0.73 | 0.75 |
| 0.3, independent | 50% |  |  | 0.52 | 0.58 | 0.54 | 0.49 | 0.55 |
| 0.3, shared bad winters | 0% | – | 0.89 | 0.92 | 0.91 | 0.93 | 0.93 | 0.94 |
| 0.3, shared bad winters | 2% |  |  | 0.85 | 0.90 | 0.91 | 0.92 | 0.93 |
| 0.3, shared bad winters | 5% | 0.86 | 0.84 | 0.86 | 0.85 | 0.90 | 0.89 | 0.91 |
| 0.3, shared bad winters | 10% | 0.75 | 0.73 | 0.83 | 0.83 | 0.83 | 0.86 | 0.87 |
| 0.3, shared bad winters | 25% | – | 0.74 | 0.71 | 0.72 | 0.73 | 0.72 | 0.78 |
| 0.3, shared bad winters | 50% |  |  | – | – | 0.57 | 0.52 | 0.62 |

**Lowest spring colony count in 30 years (mean over all runs)**

| Swarm survival, winters | Feral drones | 10 | 25 | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 2 | 7 | 13 | 30 | 74 | 147 | 292 |
| 1.0, independent (version 4) | 2% |  |  | 14 | 30 | 74 | 149 | 299 |
| 1.0, independent (version 4) | 5% | 2 | 6 | 13 | 28 | 74 | 147 | 300 |
| 1.0, independent (version 4) | 10% | 2 | 6 | 14 | 30 | 74 | 153 | 292 |
| 1.0, independent (version 4) | 25% | 2 | 6 | 13 | 28 | 73 | 148 | 296 |
| 1.0, independent (version 4) | 50% |  |  | 13 | 29 | 72 | 143 | 298 |
| 0.5, independent | 0% | 1 | 3 | 7 | 16 | 47 | 93 | 193 |
| 0.5, independent | 2% |  |  | 7 | 15 | 41 | 90 | 204 |
| 0.5, independent | 5% | 1 | 2 | 7 | 16 | 43 | 96 | 191 |
| 0.5, independent | 10% | 2 | 3 | 7 | 16 | 42 | 89 | 194 |
| 0.5, independent | 25% | 2 | 2 | 6 | 13 | 40 | 84 | 190 |
| 0.5, independent | 50% |  |  | 4 | 8 | 32 | 82 | 154 |
| 0.5, shared bad winters | 0% | 1 | 3 | 4 | 9 | 28 | 44 | 113 |
| 0.5, shared bad winters | 2% |  |  | 5 | 9 | 23 | 66 | 127 |
| 0.5, shared bad winters | 5% | 2 | 2 | 4 | 9 | 31 | 47 | 86 |
| 0.5, shared bad winters | 10% | 1 | 2 | 4 | 9 | 26 | 34 | 110 |
| 0.5, shared bad winters | 25% | 2 | 2 | 3 | 8 | 21 | 38 | 144 |
| 0.5, shared bad winters | 50% |  |  | 2 | 4 | 16 | 27 | 85 |
| 0.3, independent | 0% | 1 | 2 | 3 | 4 | 18 | 38 | 66 |
| 0.3, independent | 2% |  |  | 4 | 6 | 15 | 39 | 61 |
| 0.3, independent | 5% | 1 | 1 | 3 | 4 | 15 | 35 | 63 |
| 0.3, independent | 10% | 1 | 2 | 3 | 4 | 13 | 34 | 61 |
| 0.3, independent | 25% | 1 | 2 | 2 | 3 | 9 | 20 | 50 |
| 0.3, independent | 50% |  |  | 2 | 2 | 1 | 2 | 4 |
| 0.3, shared bad winters | 0% | 1 | 2 | 2 | 4 | 10 | 16 | 24 |
| 0.3, shared bad winters | 2% |  |  | 2 | 5 | 12 | 25 | 22 |
| 0.3, shared bad winters | 5% | 1 | 3 | 3 | 4 | 9 | 15 | 67 |
| 0.3, shared bad winters | 10% | 2 | 2 | 2 | 3 | 7 | 15 | 30 |
| 0.3, shared bad winters | 25% | 1 | 2 | 2 | 3 | 7 | 7 | 27 |
| 0.3, shared bad winters | 50% |  |  | 2 | 1 | 2 | 2 | 2 |

**Inbreeding F at year 20**

| Swarm survival, winters | Feral drones | 10 | 25 | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.543 | 0.270 | 0.141 | 0.069 | 0.028 | 0.014 | 0.006 |
| 1.0, independent (version 4) | 2% |  |  | 0.123 | 0.063 | 0.027 | 0.014 | 0.006 |
| 1.0, independent (version 4) | 5% | 0.413 | 0.193 | 0.116 | 0.058 | 0.022 | 0.012 | 0.006 |
| 1.0, independent (version 4) | 10% | 0.289 | 0.164 | 0.087 | 0.044 | 0.018 | 0.009 | 0.004 |
| 1.0, independent (version 4) | 25% | 0.176 | 0.081 | 0.046 | 0.025 | 0.010 | 0.004 | 0.002 |
| 1.0, independent (version 4) | 50% |  |  | 0.016 | 0.010 | 0.005 | 0.002 | 0.001 |
| 0.5, independent | 0% | 0.622 | 0.427 | 0.271 | 0.133 | 0.046 | 0.023 | 0.012 |
| 0.5, independent | 2% |  |  | 0.246 | 0.118 | 0.048 | 0.024 | 0.012 |
| 0.5, independent | 5% | 0.433 | 0.334 | 0.175 | 0.111 | 0.039 | 0.020 | 0.010 |
| 0.5, independent | 10% | 0.411 | 0.235 | 0.148 | 0.085 | 0.034 | 0.015 | 0.009 |
| 0.5, independent | 25% | 0.138 | 0.171 | 0.110 | 0.052 | 0.021 | 0.010 | 0.005 |
| 0.5, independent | 50% |  |  | 0.049 | 0.044 | 0.012 | 0.005 | 0.002 |
| 0.5, shared bad winters | 0% | 0.706 | 0.427 | 0.322 | 0.167 | 0.089 | 0.053 | 0.019 |
| 0.5, shared bad winters | 2% |  |  | 0.282 | 0.181 | 0.079 | 0.027 | 0.018 |
| 0.5, shared bad winters | 5% | 0.535 | 0.385 | 0.238 | 0.158 | 0.055 | 0.045 | 0.017 |
| 0.5, shared bad winters | 10% | 0.378 | 0.217 | 0.152 | 0.135 | 0.065 | 0.069 | 0.012 |
| 0.5, shared bad winters | 25% | 0.211 | 0.197 | 0.111 | 0.066 | 0.043 | 0.018 | 0.011 |
| 0.5, shared bad winters | 50% |  |  | 0.066 | 0.050 | 0.030 | 0.018 | 0.007 |
| 0.3, independent | 0% | 0.687 | 0.413 | 0.408 | 0.315 | 0.147 | 0.061 | 0.038 |
| 0.3, independent | 2% |  |  | 0.313 | 0.274 | 0.132 | 0.053 | 0.037 |
| 0.3, independent | 5% | 0.646 | 0.612 | 0.264 | 0.277 | 0.144 | 0.055 | 0.032 |
| 0.3, independent | 10% | 0.313 | 0.228 | 0.211 | 0.222 | 0.118 | 0.054 | 0.026 |
| 0.3, independent | 25% | 0.173 | 0.209 | 0.167 | 0.115 | 0.095 | 0.066 | 0.022 |
| 0.3, independent | 50% |  |  | 0.150 | 0.134 | 0.076 | 0.071 | 0.058 |
| 0.3, shared bad winters | 0% | – | 0.425 | 0.422 | 0.353 | 0.214 | 0.141 | 0.087 |
| 0.3, shared bad winters | 2% |  |  | 0.391 | 0.213 | 0.183 | 0.067 | 0.074 |
| 0.3, shared bad winters | 5% | 0.472 | 0.510 | 0.284 | 0.286 | 0.184 | 0.115 | 0.038 |
| 0.3, shared bad winters | 10% | 0.313 | 0.348 | 0.246 | 0.244 | 0.186 | 0.129 | 0.077 |
| 0.3, shared bad winters | 25% | – | 0.176 | 0.110 | 0.152 | 0.135 | 0.085 | 0.037 |
| 0.3, shared bad winters | 50% |  |  | – | – | 0.229 | 0.060 | 0.092 |

**csd alleles carried by queens at year 20**

| Swarm survival, winters | Feral drones | 10 | 25 | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 4 | 7 | 13 | 26 | 60 | 115 | 230 |
| 1.0, independent (version 4) | 2% |  |  | 17 | 32 | 74 | 144 | 289 |
| 1.0, independent (version 4) | 5% | 5 | 12 | 20 | 38 | 94 | 185 | 360 |
| 1.0, independent (version 4) | 10% | 7 | 15 | 26 | 52 | 122 | 246 | 470 |
| 1.0, independent (version 4) | 25% | 9 | 21 | 40 | 78 | 192 | 374 | 757 |
| 1.0, independent (version 4) | 50% |  |  | 55 | 106 | 261 | 522 | 1028 |
| 0.5, independent | 0% | 4 | 5 | 8 | 16 | 40 | 80 | 160 |
| 0.5, independent | 2% |  |  | 12 | 20 | 51 | 103 | 207 |
| 0.5, independent | 5% | 5 | 9 | 17 | 28 | 70 | 135 | 267 |
| 0.5, independent | 10% | 5 | 12 | 21 | 39 | 95 | 192 | 370 |
| 0.5, independent | 25% | 8 | 14 | 28 | 60 | 154 | 307 | 602 |
| 0.5, independent | 50% |  |  | 40 | 68 | 193 | 418 | 842 |
| 0.5, shared bad winters | 0% | 3 | 5 | 7 | 14 | 32 | 52 | 116 |
| 0.5, shared bad winters | 2% |  |  | 11 | 18 | 43 | 95 | 164 |
| 0.5, shared bad winters | 5% | 4 | 6 | 14 | 25 | 61 | 113 | 215 |
| 0.5, shared bad winters | 10% | 6 | 12 | 20 | 34 | 83 | 140 | 341 |
| 0.5, shared bad winters | 25% | 8 | 15 | 27 | 54 | 126 | 278 | 550 |
| 0.5, shared bad winters | 50% |  |  | 31 | 61 | 129 | 305 | 652 |
| 0.3, independent | 0% | 2 | 5 | 6 | 8 | 18 | 35 | 58 |
| 0.3, independent | 2% |  |  | 8 | 11 | 25 | 55 | 99 |
| 0.3, independent | 5% | 3 | 3 | 13 | 15 | 38 | 79 | 146 |
| 0.3, independent | 10% | 7 | 11 | 16 | 20 | 54 | 108 | 222 |
| 0.3, independent | 25% | 8 | 10 | 18 | 38 | 62 | 100 | 254 |
| 0.3, independent | 50% |  |  | 21 | 24 | 26 | 26 | 36 |
| 0.3, shared bad winters | 0% | – | 6 | 5 | 7 | 13 | 21 | 31 |
| 0.3, shared bad winters | 2% |  |  | 7 | 14 | 22 | 46 | 61 |
| 0.3, shared bad winters | 5% | 4 | 6 | 12 | 15 | 31 | 52 | 144 |
| 0.3, shared bad winters | 10% | 7 | 9 | 17 | 23 | 40 | 60 | 134 |
| 0.3, shared bad winters | 25% | – | 14 | 25 | 31 | 57 | 75 | 229 |
| 0.3, shared bad winters | 50% |  |  | – | – | 14 | 29 | 24 |

**Diploid-male (csd-homozygous) brood at year 20**

| Swarm survival, winters | Feral drones | 10 | 25 | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 32.0% | 19.1% | 10.2% | 5.7% | 2.8% | 1.5% | 0.8% |
| 1.0, independent (version 4) | 2% |  |  | 9.0% | 5.0% | 2.4% | 1.3% | 0.7% |
| 1.0, independent (version 4) | 5% | 23.5% | 12.2% | 8.4% | 4.9% | 2.2% | 1.1% | 0.6% |
| 1.0, independent (version 4) | 10% | 17.7% | 10.1% | 6.6% | 3.7% | 1.7% | 0.9% | 0.5% |
| 1.0, independent (version 4) | 25% | 13.9% | 6.0% | 3.6% | 2.1% | 0.9% | 0.5% | 0.3% |
| 1.0, independent (version 4) | 50% |  |  | 1.6% | 0.8% | 0.4% | 0.2% | 0.1% |
| 0.5, independent | 0% | 31.2% | 24.9% | 18.2% | 9.3% | 4.1% | 2.2% | 1.2% |
| 0.5, independent | 2% |  |  | 14.9% | 8.6% | 3.9% | 2.0% | 1.0% |
| 0.5, independent | 5% | 25.6% | 15.9% | 11.3% | 7.9% | 3.2% | 1.8% | 0.9% |
| 0.5, independent | 10% | 21.6% | 13.5% | 9.3% | 5.8% | 2.8% | 1.5% | 0.7% |
| 0.5, independent | 25% | 14.5% | 10.1% | 6.8% | 3.6% | 1.6% | 0.8% | 0.4% |
| 0.5, independent | 50% |  |  | 3.2% | 2.5% | 0.9% | 0.4% | 0.2% |
| 0.5, shared bad winters | 0% | 36.8% | 24.4% | 21.3% | 11.3% | 6.7% | 4.1% | 1.7% |
| 0.5, shared bad winters | 2% |  |  | 17.1% | 10.9% | 5.4% | 2.3% | 1.6% |
| 0.5, shared bad winters | 5% | 31.3% | 25.4% | 13.0% | 10.7% | 4.2% | 3.3% | 1.5% |
| 0.5, shared bad winters | 10% | 23.2% | 14.5% | 9.5% | 8.5% | 4.4% | 4.4% | 1.0% |
| 0.5, shared bad winters | 25% | 11.0% | 11.7% | 7.4% | 4.4% | 3.0% | 1.3% | 0.9% |
| 0.5, shared bad winters | 50% |  |  | 3.7% | 2.8% | 2.1% | 1.1% | 0.4% |
| 0.3, independent | 0% | 50.0% | 23.0% | 23.0% | 19.6% | 10.0% | 4.8% | 3.4% |
| 0.3, independent | 2% |  |  | 17.9% | 17.9% | 9.0% | 4.5% | 2.6% |
| 0.3, independent | 5% | 30.3% | 37.2% | 15.4% | 16.6% | 9.7% | 4.1% | 2.4% |
| 0.3, independent | 10% | 15.2% | 13.2% | 12.6% | 13.8% | 7.9% | 4.3% | 2.3% |
| 0.3, independent | 25% | 15.9% | 15.5% | 10.2% | 7.3% | 5.3% | 4.4% | 1.8% |
| 0.3, independent | 50% |  |  | 4.6% | 4.0% | 3.8% | 4.1% | 3.5% |
| 0.3, shared bad winters | 0% | – | 23.4% | 25.3% | 22.0% | 14.9% | 9.7% | 6.6% |
| 0.3, shared bad winters | 2% |  |  | 21.9% | 13.3% | 12.4% | 5.3% | 5.6% |
| 0.3, shared bad winters | 5% | 21.7% | 26.0% | 18.0% | 18.0% | 11.9% | 7.6% | 3.0% |
| 0.3, shared bad winters | 10% | 17.8% | 18.3% | 12.9% | 12.2% | 11.6% | 9.6% | 4.8% |
| 0.3, shared bad winters | 25% | – | 11.0% | 6.9% | 9.3% | 8.0% | 5.2% | 2.5% |
| 0.3, shared bad winters | 50% |  |  | – | – | 8.1% | 2.1% | 3.3% |

**Colonies going into winter at year 20**

| Swarm survival, winters | Feral drones | 10 | 25 | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 10 | 25 | 50 | 100 | 250 | 500 | 1000 |
| 1.0, independent (version 4) | 2% |  |  | 50 | 100 | 250 | 500 | 1000 |
| 1.0, independent (version 4) | 5% | 10 | 25 | 50 | 100 | 250 | 500 | 1000 |
| 1.0, independent (version 4) | 10% | 10 | 25 | 50 | 100 | 250 | 500 | 1000 |
| 1.0, independent (version 4) | 25% | 10 | 25 | 50 | 100 | 250 | 500 | 1000 |
| 1.0, independent (version 4) | 50% |  |  | 50 | 100 | 250 | 500 | 1000 |
| 0.5, independent | 0% | 10 | 25 | 50 | 98 | 250 | 500 | 1000 |
| 0.5, independent | 2% |  |  | 50 | 100 | 250 | 500 | 1000 |
| 0.5, independent | 5% | 10 | 25 | 49 | 99 | 250 | 500 | 1000 |
| 0.5, independent | 10% | 10 | 25 | 49 | 100 | 250 | 500 | 1000 |
| 0.5, independent | 25% | 10 | 23 | 46 | 97 | 250 | 500 | 1000 |
| 0.5, independent | 50% |  |  | 44 | 86 | 233 | 500 | 1000 |
| 0.5, shared bad winters | 0% | 10 | 23 | 46 | 100 | 250 | 500 | 1000 |
| 0.5, shared bad winters | 2% |  |  | 50 | 100 | 250 | 500 | 1000 |
| 0.5, shared bad winters | 5% | 10 | 23 | 49 | 95 | 250 | 500 | 1000 |
| 0.5, shared bad winters | 10% | 10 | 25 | 50 | 95 | 250 | 484 | 1000 |
| 0.5, shared bad winters | 25% | 10 | 25 | 45 | 95 | 233 | 500 | 967 |
| 0.5, shared bad winters | 50% |  |  | 37 | 75 | 168 | 371 | 815 |
| 0.3, independent | 0% | 10 | 23 | 47 | 90 | 219 | 500 | 1000 |
| 0.3, independent | 2% |  |  | 46 | 83 | 229 | 481 | 1000 |
| 0.3, independent | 5% | 9 | 15 | 49 | 84 | 221 | 500 | 977 |
| 0.3, independent | 10% | 10 | 25 | 46 | 68 | 208 | 471 | 984 |
| 0.3, independent | 25% | 7 | 17 | 31 | 74 | 139 | 251 | 672 |
| 0.3, independent | 50% |  |  | 26 | 35 | 30 | 31 | 44 |
| 0.3, shared bad winters | 0% | – | 25 | 45 | 82 | 201 | 418 | 840 |
| 0.3, shared bad winters | 2% |  |  | 34 | 87 | 198 | 489 | 831 |
| 0.3, shared bad winters | 5% | 10 | 22 | 44 | 77 | 192 | 389 | 909 |
| 0.3, shared bad winters | 10% | 10 | 23 | 46 | 88 | 166 | 285 | 722 |
| 0.3, shared bad winters | 25% | – | 25 | 49 | 58 | 125 | 181 | 534 |
| 0.3, shared bad winters | 50% |  |  | – | – | 19 | 27 | 34 |

## Heritability (block B)

**Heritability 0.1: dies out within 30 years**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 5% | 5% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 0% | 45% | 35% | 5% | 0% | 0% |
| 0.5, independent | 5% | 55% | 35% | 0% | 0% | 0% |
| 0.5, independent | 10% | 60% | 30% | 5% | 0% | 0% |
| 0.5, independent | 25% | 70% | 50% | 20% | 0% | 0% |
| 0.5, shared bad winters | 0% | 80% | 60% | 30% | 20% | 0% |
| 0.5, shared bad winters | 5% | 70% | 45% | 40% | 0% | 20% |
| 0.5, shared bad winters | 10% | 80% | 70% | 40% | 10% | 0% |
| 0.5, shared bad winters | 25% | 85% | 70% | 50% | 20% | 0% |
| 0.3, independent | 0% | 90% | 80% | 75% | 40% | 20% |
| 0.3, independent | 5% | 90% | 80% | 55% | 50% | 60% |
| 0.3, independent | 10% | 95% | 90% | 95% | 90% | 30% |
| 0.3, independent | 25% | 100% | 100% | 90% | 90% | 100% |
| 0.3, shared bad winters | 0% | 95% | 90% | 80% | 70% | 60% |
| 0.3, shared bad winters | 5% | 100% | 95% | 90% | 60% | 80% |
| 0.3, shared bad winters | 10% | 100% | 90% | 90% | 90% | 60% |
| 0.3, shared bad winters | 25% | 95% | 100% | 100% | 100% | 90% |

**Heritability 0.1: persists and reaches 80% by year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 5% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 0% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 5% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 10% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.5, shared bad winters | 0% | 0% | 0% | 5% | 0% | 0% |
| 0.5, shared bad winters | 5% | 0% | 0% | 0% | 0% | 0% |
| 0.5, shared bad winters | 10% | 0% | 0% | 0% | 0% | 0% |
| 0.5, shared bad winters | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.3, independent | 0% | 0% | 5% | 0% | 0% | 0% |
| 0.3, independent | 5% | 0% | 0% | 0% | 0% | 0% |
| 0.3, independent | 10% | 0% | 0% | 0% | 10% | 0% |
| 0.3, independent | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.3, shared bad winters | 0% | 0% | 5% | 0% | 0% | 0% |
| 0.3, shared bad winters | 5% | 0% | 0% | 5% | 0% | 0% |
| 0.3, shared bad winters | 10% | 0% | 0% | 5% | 0% | 0% |
| 0.3, shared bad winters | 25% | 0% | 0% | 0% | 0% | 0% |

**Heritability 0.1: survival at year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.67 | 0.68 | 0.69 | 0.71 | 0.71 |
| 1.0, independent (version 4) | 5% | 0.62 | 0.66 | 0.66 | 0.68 | 0.68 |
| 1.0, independent (version 4) | 10% | 0.59 | 0.64 | 0.64 | 0.63 | 0.64 |
| 1.0, independent (version 4) | 25% | 0.54 | 0.55 | 0.55 | 0.56 | 0.55 |
| 0.5, independent | 0% | 0.67 | 0.69 | 0.68 | 0.68 | 0.68 |
| 0.5, independent | 5% | 0.62 | 0.65 | 0.63 | 0.65 | 0.68 |
| 0.5, independent | 10% | 0.64 | 0.62 | 0.61 | 0.62 | 0.63 |
| 0.5, independent | 25% | 0.57 | 0.56 | 0.56 | 0.56 | 0.55 |
| 0.5, shared bad winters | 0% | 0.64 | 0.70 | 0.71 | 0.68 | 0.70 |
| 0.5, shared bad winters | 5% | 0.66 | 0.63 | 0.66 | 0.66 | 0.66 |
| 0.5, shared bad winters | 10% | 0.66 | 0.59 | 0.61 | 0.62 | 0.64 |
| 0.5, shared bad winters | 25% | 0.61 | 0.54 | 0.55 | 0.57 | 0.56 |
| 0.3, independent | 0% | 0.64 | 0.75 | 0.71 | 0.72 | 0.68 |
| 0.3, independent | 5% | 0.68 | 0.66 | 0.68 | 0.66 | 0.69 |
| 0.3, independent | 10% | 0.66 | 0.63 | 0.60 | 0.68 | 0.69 |
| 0.3, independent | 25% | – | – | 0.62 | 0.62 | – |
| 0.3, shared bad winters | 0% | 0.75 | 0.75 | 0.70 | 0.69 | 0.70 |
| 0.3, shared bad winters | 5% | – | 0.72 | 0.76 | 0.65 | 0.67 |
| 0.3, shared bad winters | 10% | – | 0.75 | 0.77 | 0.77 | 0.59 |
| 0.3, shared bad winters | 25% | 0.67 | – | – | – | 0.71 |

**Heritability 0.1: survival at year 30**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.77 | 0.79 | 0.80 | 0.81 | 0.82 |
| 1.0, independent (version 4) | 5% | 0.70 | 0.74 | 0.76 | 0.77 | 0.77 |
| 1.0, independent (version 4) | 10% | 0.67 | 0.70 | 0.71 | 0.71 | 0.72 |
| 1.0, independent (version 4) | 25% | 0.56 | 0.59 | 0.60 | 0.60 | 0.60 |
| 0.5, independent | 0% | 0.73 | 0.78 | 0.77 | 0.80 | 0.80 |
| 0.5, independent | 5% | 0.66 | 0.70 | 0.73 | 0.74 | 0.77 |
| 0.5, independent | 10% | 0.68 | 0.67 | 0.69 | 0.71 | 0.71 |
| 0.5, independent | 25% | 0.56 | 0.56 | 0.59 | 0.59 | 0.60 |
| 0.5, shared bad winters | 0% | 0.76 | 0.78 | 0.79 | 0.80 | 0.81 |
| 0.5, shared bad winters | 5% | 0.69 | 0.70 | 0.74 | 0.75 | 0.75 |
| 0.5, shared bad winters | 10% | 0.72 | 0.64 | 0.69 | 0.70 | 0.72 |
| 0.5, shared bad winters | 25% | 0.61 | 0.59 | 0.59 | 0.59 | 0.61 |
| 0.3, independent | 0% | 0.71 | 0.79 | 0.76 | 0.79 | 0.78 |
| 0.3, independent | 5% | 0.69 | 0.72 | 0.71 | 0.74 | 0.79 |
| 0.3, independent | 10% | 0.74 | 0.61 | 0.63 | 0.66 | 0.71 |
| 0.3, independent | 25% | – | – | 0.52 | 0.54 | – |
| 0.3, shared bad winters | 0% | 0.80 | 0.76 | 0.75 | 0.80 | 0.77 |
| 0.3, shared bad winters | 5% | – | 0.74 | 0.75 | 0.77 | 0.73 |
| 0.3, shared bad winters | 10% | – | 0.73 | 0.75 | 0.83 | 0.70 |
| 0.3, shared bad winters | 25% | 0.60 | – | – | – | 0.65 |

**Heritability 0.1: diploid-male brood at year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 13.0% | 7.0% | 3.2% | 1.7% | 0.9% |
| 1.0, independent (version 4) | 5% | 9.7% | 5.8% | 2.7% | 1.4% | 0.7% |
| 1.0, independent (version 4) | 10% | 8.2% | 4.6% | 2.0% | 1.1% | 0.6% |
| 1.0, independent (version 4) | 25% | 4.7% | 2.6% | 1.1% | 0.6% | 0.3% |
| 0.5, independent | 0% | 23.0% | 14.6% | 8.9% | 4.2% | 2.5% |
| 0.5, independent | 5% | 15.6% | 15.0% | 7.4% | 3.7% | 1.8% |
| 0.5, independent | 10% | 12.3% | 10.2% | 5.5% | 2.9% | 1.7% |
| 0.5, independent | 25% | 7.8% | 8.3% | 4.2% | 2.8% | 1.4% |
| 0.5, shared bad winters | 0% | 26.8% | 22.1% | 12.6% | 6.1% | 2.4% |
| 0.5, shared bad winters | 5% | 21.2% | 15.2% | 13.0% | 9.4% | 4.6% |
| 0.5, shared bad winters | 10% | 9.5% | 14.6% | 7.5% | 5.9% | 4.3% |
| 0.5, shared bad winters | 25% | 8.0% | 10.0% | 7.6% | 4.3% | 2.1% |
| 0.3, independent | 0% | 32.9% | 25.8% | 24.9% | 17.6% | 13.1% |
| 0.3, independent | 5% | 25.3% | 27.0% | 16.2% | 12.6% | 12.3% |
| 0.3, independent | 10% | 24.1% | 23.6% | 13.4% | 13.9% | 13.0% |
| 0.3, independent | 25% | – | – | 18.6% | 8.7% | – |
| 0.3, shared bad winters | 0% | 32.8% | 39.1% | 36.5% | 6.0% | 23.9% |
| 0.3, shared bad winters | 5% | – | 19.7% | 33.4% | 17.8% | 13.1% |
| 0.3, shared bad winters | 10% | – | 27.2% | 31.8% | 9.5% | 10.1% |
| 0.3, shared bad winters | 25% | 10.2% | – | – | – | 11.3% |

**Heritability 0.3: dies out within 30 years**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 5% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 0% | 15% | 0% | 0% | 0% | 0% |
| 0.5, independent | 5% | 5% | 0% | 0% | 0% | 0% |
| 0.5, independent | 10% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.5, shared bad winters | 0% | 35% | 0% | 0% | 0% | 0% |
| 0.5, shared bad winters | 5% | 5% | 0% | 5% | 0% | 0% |
| 0.5, shared bad winters | 10% | 5% | 0% | 0% | 0% | 0% |
| 0.5, shared bad winters | 25% | 20% | 10% | 0% | 0% | 0% |
| 0.3, independent | 0% | 20% | 5% | 0% | 0% | 0% |
| 0.3, independent | 5% | 20% | 10% | 0% | 0% | 0% |
| 0.3, independent | 10% | 30% | 0% | 0% | 0% | 0% |
| 0.3, independent | 25% | 35% | 25% | 0% | 0% | 0% |
| 0.3, shared bad winters | 0% | 50% | 15% | 0% | 0% | 0% |
| 0.3, shared bad winters | 5% | 40% | 20% | 5% | 0% | 0% |
| 0.3, shared bad winters | 10% | 35% | 20% | 0% | 0% | 0% |
| 0.3, shared bad winters | 25% | 60% | 35% | 15% | 10% | 0% |

**Heritability 0.3: persists and reaches 80% by year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 100% | 100% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 5% | 100% | 100% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 10% | 90% | 100% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 25% | 35% | 25% | 25% | 10% | 0% |
| 0.5, independent | 0% | 80% | 100% | 100% | 100% | 100% |
| 0.5, independent | 5% | 95% | 100% | 100% | 100% | 100% |
| 0.5, independent | 10% | 90% | 100% | 100% | 100% | 100% |
| 0.5, independent | 25% | 30% | 20% | 35% | 0% | 10% |
| 0.5, shared bad winters | 0% | 60% | 100% | 100% | 100% | 100% |
| 0.5, shared bad winters | 5% | 90% | 100% | 95% | 100% | 100% |
| 0.5, shared bad winters | 10% | 80% | 100% | 100% | 100% | 100% |
| 0.5, shared bad winters | 25% | 30% | 45% | 45% | 80% | 60% |
| 0.3, independent | 0% | 80% | 95% | 100% | 100% | 100% |
| 0.3, independent | 5% | 80% | 90% | 100% | 100% | 100% |
| 0.3, independent | 10% | 70% | 70% | 100% | 100% | 100% |
| 0.3, independent | 25% | 40% | 40% | 45% | 10% | 30% |
| 0.3, shared bad winters | 0% | 50% | 85% | 100% | 100% | 100% |
| 0.3, shared bad winters | 5% | 60% | 80% | 90% | 100% | 100% |
| 0.3, shared bad winters | 10% | 65% | 80% | 100% | 100% | 100% |
| 0.3, shared bad winters | 25% | 15% | 40% | 25% | 60% | 30% |

**Heritability 0.3: survival at year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.93 | 0.93 | 0.94 | 0.94 | 0.95 |
| 1.0, independent (version 4) | 5% | 0.89 | 0.90 | 0.90 | 0.91 | 0.91 |
| 1.0, independent (version 4) | 10% | 0.86 | 0.88 | 0.88 | 0.88 | 0.88 |
| 1.0, independent (version 4) | 25% | 0.75 | 0.78 | 0.78 | 0.78 | 0.78 |
| 0.5, independent | 0% | 0.90 | 0.92 | 0.94 | 0.94 | 0.94 |
| 0.5, independent | 5% | 0.88 | 0.89 | 0.91 | 0.92 | 0.91 |
| 0.5, independent | 10% | 0.85 | 0.88 | 0.88 | 0.88 | 0.89 |
| 0.5, independent | 25% | 0.76 | 0.76 | 0.79 | 0.78 | 0.79 |
| 0.5, shared bad winters | 0% | 0.88 | 0.93 | 0.94 | 0.95 | 0.95 |
| 0.5, shared bad winters | 5% | 0.90 | 0.91 | 0.91 | 0.92 | 0.92 |
| 0.5, shared bad winters | 10% | 0.84 | 0.87 | 0.88 | 0.88 | 0.90 |
| 0.5, shared bad winters | 25% | 0.76 | 0.77 | 0.79 | 0.80 | 0.79 |
| 0.3, independent | 0% | 0.91 | 0.94 | 0.94 | 0.94 | 0.94 |
| 0.3, independent | 5% | 0.89 | 0.90 | 0.91 | 0.91 | 0.92 |
| 0.3, independent | 10% | 0.86 | 0.84 | 0.88 | 0.88 | 0.89 |
| 0.3, independent | 25% | 0.76 | 0.76 | 0.78 | 0.78 | 0.79 |
| 0.3, shared bad winters | 0% | 0.93 | 0.93 | 0.94 | 0.94 | 0.94 |
| 0.3, shared bad winters | 5% | 0.82 | 0.90 | 0.91 | 0.90 | 0.90 |
| 0.3, shared bad winters | 10% | 0.85 | 0.88 | 0.87 | 0.88 | 0.88 |
| 0.3, shared bad winters | 25% | 0.75 | 0.77 | 0.77 | 0.80 | 0.78 |

**Heritability 0.3: survival at year 30**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.98 | 0.98 | 0.99 | 0.98 | 0.99 |
| 1.0, independent (version 4) | 5% | 0.94 | 0.95 | 0.96 | 0.96 | 0.96 |
| 1.0, independent (version 4) | 10% | 0.92 | 0.92 | 0.93 | 0.92 | 0.93 |
| 1.0, independent (version 4) | 25% | 0.77 | 0.80 | 0.81 | 0.81 | 0.81 |
| 0.5, independent | 0% | 0.95 | 0.97 | 0.98 | 0.98 | 0.98 |
| 0.5, independent | 5% | 0.94 | 0.95 | 0.96 | 0.96 | 0.96 |
| 0.5, independent | 10% | 0.89 | 0.91 | 0.92 | 0.93 | 0.93 |
| 0.5, independent | 25% | 0.79 | 0.79 | 0.82 | 0.81 | 0.82 |
| 0.5, shared bad winters | 0% | 0.94 | 0.98 | 0.98 | 0.99 | 0.99 |
| 0.5, shared bad winters | 5% | 0.95 | 0.96 | 0.96 | 0.96 | 0.97 |
| 0.5, shared bad winters | 10% | 0.89 | 0.91 | 0.93 | 0.93 | 0.94 |
| 0.5, shared bad winters | 25% | 0.78 | 0.80 | 0.82 | 0.82 | 0.84 |
| 0.3, independent | 0% | 0.97 | 0.97 | 0.98 | 0.98 | 0.98 |
| 0.3, independent | 5% | 0.93 | 0.94 | 0.96 | 0.96 | 0.96 |
| 0.3, independent | 10% | 0.88 | 0.88 | 0.92 | 0.92 | 0.93 |
| 0.3, independent | 25% | 0.80 | 0.79 | 0.82 | 0.82 | 0.83 |
| 0.3, shared bad winters | 0% | 0.97 | 0.98 | 0.98 | 0.98 | 0.98 |
| 0.3, shared bad winters | 5% | 0.91 | 0.95 | 0.95 | 0.95 | 0.96 |
| 0.3, shared bad winters | 10% | 0.89 | 0.92 | 0.92 | 0.93 | 0.93 |
| 0.3, shared bad winters | 25% | 0.79 | 0.80 | 0.81 | 0.83 | 0.83 |

**Heritability 0.3: diploid-male brood at year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 9.7% | 5.3% | 2.4% | 1.3% | 0.7% |
| 1.0, independent (version 4) | 5% | 6.9% | 4.0% | 2.0% | 1.0% | 0.6% |
| 1.0, independent (version 4) | 10% | 5.2% | 3.2% | 1.5% | 0.8% | 0.4% |
| 1.0, independent (version 4) | 25% | 3.3% | 1.9% | 0.8% | 0.4% | 0.2% |
| 0.5, independent | 0% | 14.6% | 7.6% | 3.2% | 1.7% | 0.9% |
| 0.5, independent | 5% | 8.6% | 5.5% | 2.5% | 1.4% | 0.7% |
| 0.5, independent | 10% | 8.2% | 4.4% | 1.9% | 1.1% | 0.6% |
| 0.5, independent | 25% | 4.4% | 2.6% | 1.2% | 0.6% | 0.3% |
| 0.5, shared bad winters | 0% | 17.4% | 8.3% | 4.4% | 2.2% | 1.4% |
| 0.5, shared bad winters | 5% | 10.3% | 7.0% | 3.4% | 1.8% | 0.9% |
| 0.5, shared bad winters | 10% | 9.2% | 6.1% | 2.5% | 1.3% | 0.8% |
| 0.5, shared bad winters | 25% | 5.3% | 3.2% | 1.5% | 0.9% | 0.4% |
| 0.3, independent | 0% | 20.1% | 10.9% | 5.4% | 2.6% | 1.6% |
| 0.3, independent | 5% | 13.6% | 9.2% | 4.0% | 2.3% | 1.1% |
| 0.3, independent | 10% | 12.1% | 8.4% | 3.2% | 1.9% | 1.1% |
| 0.3, independent | 25% | 6.4% | 5.4% | 2.6% | 1.2% | 0.7% |
| 0.3, shared bad winters | 0% | 24.1% | 15.0% | 6.6% | 3.8% | 2.5% |
| 0.3, shared bad winters | 5% | 15.0% | 14.4% | 6.5% | 7.0% | 3.9% |
| 0.3, shared bad winters | 10% | 12.1% | 8.0% | 5.0% | 3.3% | 2.6% |
| 0.3, shared bad winters | 25% | 9.7% | 6.5% | 3.2% | 2.9% | 0.8% |

## Worst-offender cull (block C)

**With cull: dies out within 30 years**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 5% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 0% | 30% | 5% | 0% | 0% | 0% |
| 0.5, independent | 5% | 25% | 0% | 0% | 0% | 0% |
| 0.5, independent | 10% | 15% | 10% | 0% | 0% | 0% |
| 0.5, independent | 25% | 25% | 15% | 0% | 0% | 0% |
| 0.5, shared bad winters | 0% | 35% | 10% | 0% | 0% | 0% |
| 0.5, shared bad winters | 5% | 50% | 5% | 5% | 0% | 0% |
| 0.5, shared bad winters | 10% | 45% | 15% | 10% | 0% | 0% |
| 0.5, shared bad winters | 25% | 45% | 20% | 5% | 0% | 0% |
| 0.3, independent | 0% | 70% | 55% | 5% | 0% | 0% |
| 0.3, independent | 5% | 70% | 60% | 10% | 0% | 0% |
| 0.3, independent | 10% | 80% | 65% | 0% | 0% | 0% |
| 0.3, independent | 25% | 90% | 65% | 35% | 0% | 0% |
| 0.3, shared bad winters | 0% | 70% | 55% | 35% | 30% | 0% |
| 0.3, shared bad winters | 5% | 90% | 50% | 50% | 10% | 10% |
| 0.3, shared bad winters | 10% | 85% | 60% | 40% | 10% | 30% |
| 0.3, shared bad winters | 25% | 85% | 75% | 60% | 20% | 30% |

**With cull: persists and reaches 80% by year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 95% | 100% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 5% | 70% | 80% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 10% | 40% | 65% | 75% | 80% | 100% |
| 1.0, independent (version 4) | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 0% | 50% | 80% | 100% | 100% | 100% |
| 0.5, independent | 5% | 60% | 95% | 85% | 100% | 100% |
| 0.5, independent | 10% | 40% | 75% | 70% | 70% | 80% |
| 0.5, independent | 25% | 0% | 0% | 0% | 0% | 0% |
| 0.5, shared bad winters | 0% | 55% | 75% | 100% | 100% | 100% |
| 0.5, shared bad winters | 5% | 25% | 80% | 85% | 100% | 100% |
| 0.5, shared bad winters | 10% | 35% | 50% | 60% | 80% | 90% |
| 0.5, shared bad winters | 25% | 0% | 0% | 5% | 0% | 0% |
| 0.3, independent | 0% | 30% | 35% | 90% | 90% | 100% |
| 0.3, independent | 5% | 15% | 20% | 80% | 90% | 100% |
| 0.3, independent | 10% | 10% | 10% | 55% | 60% | 70% |
| 0.3, independent | 25% | 10% | 0% | 5% | 0% | 0% |
| 0.3, shared bad winters | 0% | 25% | 40% | 60% | 70% | 100% |
| 0.3, shared bad winters | 5% | 10% | 40% | 50% | 50% | 90% |
| 0.3, shared bad winters | 10% | 10% | 25% | 30% | 60% | 50% |
| 0.3, shared bad winters | 25% | 5% | 5% | 10% | 0% | 10% |

**With cull: survival at year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.87 | 0.87 | 0.89 | 0.89 | 0.88 |
| 1.0, independent (version 4) | 5% | 0.82 | 0.83 | 0.85 | 0.85 | 0.85 |
| 1.0, independent (version 4) | 10% | 0.78 | 0.80 | 0.81 | 0.81 | 0.82 |
| 1.0, independent (version 4) | 25% | 0.71 | 0.69 | 0.71 | 0.71 | 0.71 |
| 0.5, independent | 0% | 0.81 | 0.85 | 0.87 | 0.88 | 0.87 |
| 0.5, independent | 5% | 0.82 | 0.84 | 0.84 | 0.84 | 0.85 |
| 0.5, independent | 10% | 0.78 | 0.82 | 0.81 | 0.81 | 0.82 |
| 0.5, independent | 25% | 0.70 | 0.68 | 0.70 | 0.72 | 0.72 |
| 0.5, shared bad winters | 0% | 0.85 | 0.85 | 0.89 | 0.89 | 0.88 |
| 0.5, shared bad winters | 5% | 0.80 | 0.83 | 0.84 | 0.85 | 0.85 |
| 0.5, shared bad winters | 10% | 0.79 | 0.79 | 0.81 | 0.82 | 0.83 |
| 0.5, shared bad winters | 25% | 0.67 | 0.69 | 0.73 | 0.73 | 0.73 |
| 0.3, independent | 0% | 0.84 | 0.83 | 0.88 | 0.85 | 0.87 |
| 0.3, independent | 5% | 0.81 | 0.78 | 0.84 | 0.84 | 0.84 |
| 0.3, independent | 10% | 0.77 | 0.77 | 0.80 | 0.80 | 0.80 |
| 0.3, independent | 25% | 0.74 | 0.69 | 0.68 | 0.71 | 0.71 |
| 0.3, shared bad winters | 0% | 0.83 | 0.83 | 0.84 | 0.88 | 0.87 |
| 0.3, shared bad winters | 5% | 0.85 | 0.85 | 0.82 | 0.81 | 0.86 |
| 0.3, shared bad winters | 10% | 0.75 | 0.81 | 0.76 | 0.81 | 0.82 |
| 0.3, shared bad winters | 25% | 0.70 | 0.66 | 0.70 | 0.68 | 0.75 |

**With cull: diploid-male brood at year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 10.5% | 6.0% | 2.8% | 1.5% | 0.8% |
| 1.0, independent (version 4) | 5% | 8.2% | 4.8% | 2.2% | 1.2% | 0.6% |
| 1.0, independent (version 4) | 10% | 6.1% | 4.0% | 1.9% | 1.0% | 0.5% |
| 1.0, independent (version 4) | 25% | 3.7% | 2.2% | 1.0% | 0.5% | 0.3% |
| 0.5, independent | 0% | 18.7% | 10.7% | 4.7% | 2.6% | 1.4% |
| 0.5, independent | 5% | 11.8% | 7.5% | 3.7% | 2.1% | 1.1% |
| 0.5, independent | 10% | 9.4% | 5.0% | 3.3% | 1.7% | 0.9% |
| 0.5, independent | 25% | 6.4% | 4.6% | 1.9% | 0.9% | 0.6% |
| 0.5, shared bad winters | 0% | 19.2% | 15.4% | 6.5% | 3.0% | 1.9% |
| 0.5, shared bad winters | 5% | 16.3% | 9.9% | 5.5% | 3.0% | 2.0% |
| 0.5, shared bad winters | 10% | 10.8% | 7.8% | 4.7% | 2.2% | 1.3% |
| 0.5, shared bad winters | 25% | 6.7% | 5.4% | 2.6% | 2.3% | 0.9% |
| 0.3, independent | 0% | 33.4% | 23.2% | 10.8% | 9.1% | 3.7% |
| 0.3, independent | 5% | 20.6% | 19.9% | 12.9% | 6.0% | 3.4% |
| 0.3, independent | 10% | 12.7% | 11.1% | 8.4% | 4.7% | 2.9% |
| 0.3, independent | 25% | 14.4% | 10.3% | 8.3% | 3.5% | 3.8% |
| 0.3, shared bad winters | 0% | 24.8% | 27.2% | 15.1% | 16.7% | 6.7% |
| 0.3, shared bad winters | 5% | 15.4% | 22.3% | 18.1% | 13.0% | 6.3% |
| 0.3, shared bad winters | 10% | 18.6% | 12.7% | 12.2% | 5.5% | 7.0% |
| 0.3, shared bad winters | 25% | 12.3% | 8.1% | 10.3% | 6.5% | 4.7% |

## Architecture (block F; compare with the reference tables at the same cells)

**10 QTL, r 0: dies out within 30 years**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 5% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% |
| 0.5, independent | 0% | 10% | 10% | 0% |
| 0.5, independent | 10% | 10% | 0% | 0% |
| 0.3, shared bad winters | 0% | 70% | 40% | 20% |
| 0.3, shared bad winters | 10% | 65% | 60% | 20% |

**10 QTL, r 0: persists and reaches 80% by year 20**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 55% | 45% | 80% |
| 1.0, independent (version 4) | 10% | 30% | 40% | 10% |
| 0.5, independent | 0% | 50% | 40% | 70% |
| 0.5, independent | 10% | 25% | 40% | 10% |
| 0.3, shared bad winters | 0% | 15% | 55% | 60% |
| 0.3, shared bad winters | 10% | 15% | 10% | 30% |

**10 QTL, r 0: survival at year 20 (mean)**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.80 | 0.80 | 0.83 |
| 1.0, independent (version 4) | 10% | 0.74 | 0.76 | 0.74 |
| 0.5, independent | 0% | 0.77 | 0.79 | 0.86 |
| 0.5, independent | 10% | 0.73 | 0.77 | 0.75 |
| 0.3, shared bad winters | 0% | 0.82 | 0.86 | 0.83 |
| 0.3, shared bad winters | 10% | 0.79 | 0.77 | 0.74 |

**10 QTL, r 0: survival at year 20 (SD between runs)**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.09 | 0.07 | 0.08 |
| 1.0, independent (version 4) | 10% | 0.08 | 0.11 | 0.05 |
| 0.5, independent | 0% | 0.13 | 0.11 | 0.06 |
| 0.5, independent | 10% | 0.08 | 0.09 | 0.04 |
| 0.3, shared bad winters | 0% | 0.09 | 0.07 | 0.06 |
| 0.3, shared bad winters | 10% | 0.06 | 0.08 | 0.05 |

**1,000 QTL, r -0.5: dies out within 30 years**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% |
| 0.5, independent | 0% | 5% | 0% | 0% |
| 0.5, independent | 10% | 0% | 0% | 0% |
| 0.3, shared bad winters | 0% | 75% | 45% | 20% |
| 0.3, shared bad winters | 10% | 90% | 55% | 30% |

**1,000 QTL, r -0.5: persists and reaches 80% by year 20**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 55% | 90% | 100% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% |
| 0.5, independent | 0% | 60% | 70% | 80% |
| 0.5, independent | 10% | 0% | 5% | 0% |
| 0.3, shared bad winters | 0% | 20% | 55% | 40% |
| 0.3, shared bad winters | 10% | 5% | 5% | 20% |

**1,000 QTL, r -0.5: survival at year 20 (mean)**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.80 | 0.82 | 0.83 |
| 1.0, independent (version 4) | 10% | 0.74 | 0.75 | 0.75 |
| 0.5, independent | 0% | 0.80 | 0.82 | 0.82 |
| 0.5, independent | 10% | 0.72 | 0.75 | 0.76 |
| 0.3, shared bad winters | 0% | 0.85 | 0.84 | 0.81 |
| 0.3, shared bad winters | 10% | 0.74 | 0.73 | 0.75 |

**1,000 QTL, r -0.5: survival at year 20 (SD between runs)**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.04 | 0.02 | 0.02 |
| 1.0, independent (version 4) | 10% | 0.03 | 0.02 | 0.02 |
| 0.5, independent | 0% | 0.05 | 0.02 | 0.03 |
| 0.5, independent | 10% | 0.04 | 0.04 | 0.02 |
| 0.3, shared bad winters | 0% | 0.05 | 0.03 | 0.07 |
| 0.3, shared bad winters | 10% | 0.07 | 0.04 | 0.04 |

**10 QTL, r -0.5: dies out within 30 years**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% |
| 0.5, independent | 0% | 15% | 10% | 0% |
| 0.5, independent | 10% | 5% | 0% | 0% |
| 0.3, shared bad winters | 0% | 50% | 55% | 50% |
| 0.3, shared bad winters | 10% | 80% | 50% | 80% |

**10 QTL, r -0.5: persists and reaches 80% by year 20**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 50% | 50% | 40% |
| 1.0, independent (version 4) | 10% | 30% | 35% | 20% |
| 0.5, independent | 0% | 25% | 50% | 40% |
| 0.5, independent | 10% | 20% | 15% | 0% |
| 0.3, shared bad winters | 0% | 35% | 25% | 20% |
| 0.3, shared bad winters | 10% | 5% | 25% | 0% |

**10 QTL, r -0.5: survival at year 20 (mean)**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.78 | 0.75 | 0.75 |
| 1.0, independent (version 4) | 10% | 0.69 | 0.73 | 0.70 |
| 0.5, independent | 0% | 0.76 | 0.78 | 0.80 |
| 0.5, independent | 10% | 0.72 | 0.71 | 0.72 |
| 0.3, shared bad winters | 0% | 0.82 | 0.80 | 0.81 |
| 0.3, shared bad winters | 10% | 0.72 | 0.76 | 0.70 |

**10 QTL, r -0.5: survival at year 20 (SD between runs)**

| Swarm survival, winters | Feral drones | 100 | 250 | 500 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.13 | 0.14 | 0.12 |
| 1.0, independent (version 4) | 10% | 0.10 | 0.09 | 0.12 |
| 0.5, independent | 0% | 0.09 | 0.12 | 0.09 |
| 0.5, independent | 10% | 0.10 | 0.08 | 0.09 |
| 0.3, shared bad winters | 0% | 0.12 | 0.06 | 0.07 |
| 0.3, shared bad winters | 10% | 0.10 | 0.12 | 0.05 |

## 128 csd alleles (block G)

**128 csd alleles: dies out within 30 years**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 5% | 0% | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% | 0% | 0% |
| 0.5, independent | 0% | 20% | 0% | 0% | 0% | 0% |
| 0.5, independent | 5% | 30% | 0% | 0% | 0% | 0% |
| 0.5, independent | 10% | 10% | 0% | 0% | 0% | 0% |
| 0.3, shared bad winters | 0% | 70% | 45% | 25% | 10% | 0% |
| 0.3, shared bad winters | 5% | 75% | 50% | 50% | 30% | 0% |
| 0.3, shared bad winters | 10% | 75% | 45% | 20% | 0% | 10% |

**128 csd alleles: persists and reaches 80% by year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 85% | 95% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 5% | 55% | 85% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 10% | 40% | 45% | 50% | 70% | 40% |
| 0.5, independent | 0% | 60% | 95% | 100% | 100% | 100% |
| 0.5, independent | 5% | 35% | 75% | 95% | 100% | 100% |
| 0.5, independent | 10% | 40% | 40% | 45% | 50% | 80% |
| 0.3, shared bad winters | 0% | 20% | 45% | 70% | 90% | 100% |
| 0.3, shared bad winters | 5% | 20% | 30% | 35% | 40% | 90% |
| 0.3, shared bad winters | 10% | 5% | 50% | 30% | 70% | 50% |

**128 csd alleles: csd alleles in queens at year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 13 | 23 | 49 | 76 | 109 |
| 1.0, independent (version 4) | 5% | 19 | 35 | 67 | 96 | 121 |
| 1.0, independent (version 4) | 10% | 25 | 43 | 80 | 110 | 125 |
| 0.5, independent | 0% | 7 | 15 | 35 | 61 | 92 |
| 0.5, independent | 5% | 15 | 27 | 54 | 86 | 114 |
| 0.5, independent | 10% | 20 | 34 | 67 | 101 | 122 |
| 0.3, shared bad winters | 0% | 5 | 7 | 14 | 24 | 38 |
| 0.3, shared bad winters | 5% | 13 | 19 | 35 | 47 | 81 |
| 0.3, shared bad winters | 10% | 13 | 22 | 38 | 72 | 75 |

**128 csd alleles: diploid-male brood at year 20**

| Swarm survival, winters | Feral drones | 50 | 100 | 250 | 500 | 1,000 |
|---|---|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 10.3% | 6.5% | 3.2% | 2.1% | 1.4% |
| 1.0, independent (version 4) | 5% | 9.0% | 4.8% | 2.7% | 1.9% | 1.3% |
| 1.0, independent (version 4) | 10% | 6.7% | 4.2% | 2.4% | 1.5% | 1.3% |
| 0.5, independent | 0% | 19.1% | 9.7% | 4.3% | 2.7% | 1.8% |
| 0.5, independent | 5% | 10.9% | 8.0% | 3.7% | 2.3% | 1.7% |
| 0.5, independent | 10% | 9.0% | 6.9% | 3.2% | 2.0% | 1.4% |
| 0.3, shared bad winters | 0% | 26.3% | 19.6% | 11.8% | 11.7% | 4.4% |
| 0.3, shared bad winters | 5% | 16.4% | 11.4% | 8.0% | 8.6% | 3.6% |
| 0.3, shared bad winters | 10% | 13.3% | 11.2% | 9.2% | 4.8% | 4.7% |

## Rare starting alleles (block H)

**Rare alleles: dies out within 30 years**

| Swarm survival, winters | Feral drones | 100 | 250 | 1,000 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0% | 0% | 0% |
| 1.0, independent (version 4) | 10% | 0% | 0% | 0% |
| 0.5, independent | 0% | 0% | 0% | 0% |
| 0.5, independent | 10% | 10% | 0% | 0% |
| 0.3, shared bad winters | 0% | 35% | 15% | 0% |
| 0.3, shared bad winters | 10% | 45% | 20% | 0% |

**Rare alleles: persists and reaches 80% by year 20**

| Swarm survival, winters | Feral drones | 100 | 250 | 1,000 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 100% | 100% | 100% |
| 1.0, independent (version 4) | 10% | 80% | 100% | 100% |
| 0.5, independent | 0% | 100% | 95% | 100% |
| 0.5, independent | 10% | 70% | 90% | 100% |
| 0.3, shared bad winters | 0% | 60% | 80% | 100% |
| 0.3, shared bad winters | 10% | 40% | 50% | 80% |

**Rare alleles: survival at year 20**

| Swarm survival, winters | Feral drones | 100 | 250 | 1,000 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 0.91 | 0.91 | 0.91 |
| 1.0, independent (version 4) | 10% | 0.83 | 0.85 | 0.84 |
| 0.5, independent | 0% | 0.90 | 0.90 | 0.90 |
| 0.5, independent | 10% | 0.81 | 0.83 | 0.85 |
| 0.3, shared bad winters | 0% | 0.89 | 0.89 | 0.89 |
| 0.3, shared bad winters | 10% | 0.80 | 0.82 | 0.83 |

**Rare alleles: favourable QTL alleles lost by year 30**

| Swarm survival, winters | Feral drones | 100 | 250 | 1,000 |
|---|---|---|---|---|
| 1.0, independent (version 4) | 0% | 35.5% | 11.6% | 0.6% |
| 1.0, independent (version 4) | 10% | 11.1% | 2.0% | 0.0% |
| 0.5, independent | 0% | 45.3% | 20.2% | 1.8% |
| 0.5, independent | 10% | 14.5% | 3.1% | 0.0% |
| 0.3, shared bad winters | 0% | 68.5% | 49.0% | 21.8% |
| 0.3, shared bad winters | 10% | 27.3% | 7.3% | 6.5% |

## Not modelled

- Mite or virus evolution, reinfestation between colonies, and any relief from lower mite transfer as colonies thin out.
- A separate tolerance trait (survival is driven by mite load alone).
- An evolving feral population: feral drones stay at base frequencies and escaped swarms add nothing to them.
- Seeley's environmental half (spacing, small cavities) except through `swarmSurv` and `sdYear`.
- Any cost of diploid-male brood beyond colony strength.
- Swarming rate, supersedure and the cost of mites to colony strength are uncalibrated, as in version 4.
