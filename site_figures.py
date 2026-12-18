#!/usr/bin/env python3
"""Draw the three summary figures on the project site (docs/figures/1_recipe_map.png, 2_tradeoff.png, 3_story.png)
from results/summary_by_scenario.csv, fate_by_scenario.csv and yearly_by_scenario.csv.
Reference design, swarm first-winter survival 0.3, independent winters.
    python3 site_figures.py [resultsDir=results] [outDir=docs/figures]"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl, matplotlib.pyplot as plt
from scipy.stats import beta

B = sys.argv[1] if len(sys.argv) > 1 else "results"
O = sys.argv[2] if len(sys.argv) > 2 else "docs/figures"
os.makedirs(O, exist_ok=True)
s = pd.read_csv(os.path.join(B, "summary_by_scenario.csv"))
f = pd.read_csv(os.path.join(B, "fate_by_scenario.csv"))
y = pd.read_csv(os.path.join(B, "yearly_by_scenario.csv"),
                usecols=["scenario", "year", "nAlive", "survExpected_mean", "nCsdQueens_mean", "pHomBrood_mean", "nSpring_mean"])
ref = s[(s.arch == "polygenic") & (s.rQW == 0) & (s.cull == False) & (s.nCsdAlleles == 100000)
        & (s.freq == "common") & (s.sdYear == 0)].copy()
ok = f[f.fate == "Resistant, with diploid-male brood under 5%"][["scenario", "share"]].rename(columns={"share": "success"})
ref = ref.merge(ok, on="scenario")
ref["k"] = np.round(ref.success * ref.nReps).astype(int)
ref["lo"] = [0 if k == 0 else beta.ppf(.025, k, n - k + 1) for k, n in zip(ref.k, ref.nReps)]   # Clopper-Pearson
ref["hi"] = [1 if k == n else beta.ppf(.975, k + 1, n - k) for k, n in zip(ref.k, ref.nReps)]
mpl.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
cols = {0: "#e8913a", 0.02: "#f2c27b", 0.05: "#7fb2ea", 0.1: "#2f6fc4", 0.25: "#16407e", 0.5: "#0b1f3f"}

# 1. Recipe map
d = ref[(ref.swarmSurv == 0.3) & (ref.N >= 50) & (ref.m.isin([0, .05, .1, .25]))]
Ns, ms = [50, 100, 250, 500, 1000], [0.25, 0.1, 0.05, 0]
fig, axs = plt.subplots(1, 3, figsize=(10, 3.6), sharey=True)
cmap = mpl.colormaps["Blues"]
for ax, h in zip(axs, [0.1, 0.2, 0.3]):
    for i, m in enumerate(ms):
        for j, N in enumerate(Ns):
            r = d[(d.h2 == h) & (d.m == m) & (d.N == N)]
            if r.empty: continue
            r = r.iloc[0]; v = r.success
            ax.add_patch(plt.Rectangle((j, i), 0.95, 0.95, color=cmap(0.08 + 0.92 * v)))
            if r.hi - r.lo > 0.5:
                ax.add_patch(plt.Rectangle((j, i), 0.95, 0.95, fill=False, hatch="////", ec="#888", lw=0))
            c = "white" if v > .55 else "#111"
            ax.text(j + .475, i + .55, f"{v*100:.0f}%", ha="center", va="center", fontweight="bold", color=c)
            ax.text(j + .475, i + .22, f"n={r.nReps}", ha="center", va="center", fontsize=6.5, color="white" if v > .55 else "#555")
    ax.set_xlim(0, 5); ax.set_ylim(0, 4)
    ax.set_xticks(np.arange(5) + .475, [f"{n:,}" for n in Ns]); ax.set_yticks(np.arange(4) + .475, [f"{m*100:g}%" for m in ms])
    ax.set_title(f"Heritability {h}", fontweight="bold", loc="left"); ax.tick_params(length=0)
    for sp in ax.spines.values(): sp.set_visible(False)
axs[1].set_xlabel("Hives in the apiary"); axs[0].set_ylabel("Matings with outside drones")
fig.suptitle("Where natural selection works: % of apiaries resistant with diploid-male brood ≤ 5% by year 20",
             x=0.01, ha="left", fontweight="bold", fontsize=11)
fig.text(0.01, -0.02, "New swarms survive their first winter at 0.3× an established colony; independent winters. "
         "n = simulated apiaries per cell. Hatched: 95% interval wider than 50 points.", fontsize=7.5, color="#555")
fig.tight_layout(); fig.savefig(os.path.join(O, "1_recipe_map.png"), dpi=170, bbox_inches="tight"); plt.close()

# 2. Trade-off
d = ref[(ref.h2 == 0.2) & (ref.swarmSurv == 0.3) & (ref.N >= 50) & ref.survExpectedY20_mean.notna()]
fig, ax = plt.subplots(figsize=(7, 4.6))
ax.axvspan(0.8, 1, color="#eaf3ea", zorder=0)
for m, g in d.groupby("m"):
    g = g.sort_values("N")
    ax.plot(g.survExpectedY20_mean, g.nCsdQueensY20_mean, color=cols[m], lw=1, alpha=.6)
    ax.scatter(g.survExpectedY20_mean, g.nCsdQueensY20_mean, s=12 + g.N / 6, color=cols[m], edgecolor="white", lw=.6,
               label=f"{m*100:g}%", zorder=3)
ax.set_yscale("log"); ax.axvline(0.8, color="#444", ls=":", lw=1)
ax.set_xlabel("Resistance at year 20: expected untreated winter survival"); ax.set_ylabel("csd alleles carried by queens at year 20 (log)")
ax.text(0.805, ax.get_ylim()[1] * 0.8, "resistant →", fontsize=8, color="#333")
ax.text(0.875, 6.5, "resistant but\ninbred at the sex locus", fontsize=8, color="#8a3b12")
leg1 = ax.legend(title="Outside matings", frameon=False, fontsize=8, title_fontsize=8, loc="upper left")
ax.add_artist(leg1)
hand = [ax.scatter([], [], s=12 + n / 6, color="#9a9a9a", edgecolor="white", lw=.6) for n in (50, 100, 250, 500, 1000)]
ax.legend(hand, ["50", "100", "250", "500", "1,000"], title="Hives in the apiary", frameon=False, fontsize=8,
          title_fontsize=8, loc="upper left", bbox_to_anchor=(0.16, 1.0), labelspacing=1.1, borderpad=0.6)
ax.set_title("The trade-off: gene flow buys sex alleles, costs resistance", loc="left", fontweight="bold")
fig.text(0.01, -0.03, "Heritability 0.2, swarm survival 0.3, independent winters. Each point is one setting (apiary size x outside matings): "
         "mean resistance and csd alleles at year 20 over apiaries still alive.", fontsize=7.5, color="#555")
fig.tight_layout(); fig.savefig(os.path.join(O, "2_tradeoff.png"), dpi=170, bbox_inches="tight"); plt.close()

# 3. Story of one apiary
sc = ref[(ref.h2 == 0.2) & (ref.swarmSurv == 0.3) & (ref.N == 250) & (ref.m.isin([0, .05, .1, .25]))][["scenario", "m"]]
yy = y.merge(sc, on="scenario")
fig, axs = plt.subplots(1, 4, figsize=(12, 3.1))
specs = [("nSpring_mean", "a  Colonies alive in spring", 1, None), ("survExpected_mean", "b  Resistance (untreated survival)", 1, 0.8),
         ("nCsdQueens_mean", "c  csd alleles carried by queens", 1, None), ("pHomBrood_mean", "d  Diploid-male brood (%)", 100, 5)]
for ax, (c, t, k, rl) in zip(axs, specs):
    for m, g in yy.groupby("m"):
        g = g.sort_values("year")
        v = g[c] * k if c == "nSpring_mean" else (g[c] * k).where(g.nAlive >= 3)
        ax.plot(g.year, v, color=cols[m], lw=2.2 if m == 0.05 else 1.4, label=f"{m*100:g}%")
    if rl: ax.axhline(rl, color="#444", ls=":", lw=1)
    ax.set_title(t, loc="left", fontsize=9.5, fontweight="bold"); ax.set_xlabel("Year")
axs[0].legend(title="Outside matings", frameon=False, fontsize=7.5, title_fontsize=7.5)
fig.suptitle("Story of one apiary (250 hives, heritability 0.2): crash, sex alleles lost, then recovery",
             x=0.01, ha="left", fontweight="bold", fontsize=11)
fig.tight_layout(); fig.savefig(os.path.join(O, "3_story.png"), dpi=170, bbox_inches="tight"); plt.close()
print("wrote", O)
