#!/usr/bin/env python3
"""Rebuild docs/explorer_data.json for the site's interactive explorer.
Swarm survival 0.3 (independent winters) comes from the version 6 reference runs with 128 csd alleles (block J);
swarm survival 0.5 and 1 keep the version 5 runs (100,000 csd alleles). Each entry gets `ne`, the effective number
of csd alleles, 1 / mean diploid-male brood share, in place of the raw count of distinct csd haplotypes.
    python3 explorer_data.py [v6Dir=results_v6] [json=docs/explorer_data.json]"""
import sys, json, numpy as np, pandas as pd
V = sys.argv[1] if len(sys.argv) > 1 else "results_v6"
J = sys.argv[2] if len(sys.argv) > 2 else "docs/explorer_data.json"
old = json.load(open(J))
keep = [d for d in old if d["ss"] != 0.3 and d.get("csdA", 100000) == 100000]
r3 = lambda x: None if x is None or not np.isfinite(x) else round(float(x), 4)
for d in keep:
    d["csdA"] = 100000
    d["ne"] = [None if (v is None or v <= 0) else round(1 / v, 2) for v in d["dm"]]
    d.pop("csd", None)
reps = pd.read_csv(f"{V}/reps_by_scenario.csv")
yr = pd.read_csv(f"{V}/yearly_by_scenario.csv")
new = []
for sc, g in reps[(reps.block == "J")].groupby("scenario"):
    s0 = g.iloc[0]
    fate = np.where(g.extinct, "died", np.where(~g.reachedBy20, "short", np.where(g.pHomBroodY20 > 0.05, "resDM", "resOK")))
    y = yr[yr.scenario == sc].sort_values("year").set_index("year").reindex(range(1, 31))
    n = len(g)
    new.append(dict(sc=int(sc), h2=float(s0.h2), N=int(s0.N), m=float(s0.m), ss=0.3, csdA=128, reps=n,
                    fates={k: round(float(np.mean(fate == k)), 4) for k in ["died", "short", "resDM", "resOK"]},
                    alive=[round(float(v), 4) for v in (y.nAlive.fillna(0) / n)],
                    nAlive=[int(v) for v in y.nAlive.fillna(0)],
                    surv=[r3(v) for v in y.survExpected_mean], dm=[r3(v) for v in y.pHomBrood_mean],
                    ne=[None if not np.isfinite(v) or v <= 0 else round(1 / v, 2) for v in y.pHomBrood_mean]))
out = keep + new
json.dump(out, open(J, "w"), separators=(",", ":"))
print(len(keep), "version 5 entries kept,", len(new), "version 6 entries added")
