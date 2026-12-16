#!/bin/bash
# Pre-winter treatment control arm: Figure 2/3 reference cells (250 hives, h2 0.2, swarm survival 0.3,
# independent winters; m = 0, 0.05, 0.10, 0.25) with every colony treated before winter, 40 replicates.
#   ./run_treat.sh     -> results_treat90/, results_treat70/, results_treat50/
# Set COPY_TO=/some/dir to also copy each finished scenario file there.
cd "$(dirname "$0")"
mkdir -p logs
job() {
  case "$1" in 90) ov="treat=TRUE,treatEff=0.9,treatEffSD=0.05";; 70) ov="treat=TRUE,treatEff=0.7,treatEffSD=0.15";;
               50) ov="treat=TRUE,treatEff=0.5,treatEffSD=0.2";; esac
  BEESIM_OVERRIDES="$ov" Rscript run_scenario.R "$2" 40 "results_treat$1" >> "logs/treat$1_sc$2.log" 2>&1 &&
    if [ -n "$COPY_TO" ]; then mkdir -p "$COPY_TO/results_treat$1/" &&
      cp "results_treat$1/$(printf 'scenario_%04d.rds' "$2")" "$COPY_TO/results_treat$1/"; fi
}
export -f job
for e in 90 70 50; do for s in 43 48 53 58; do echo "$e $s"; done; done | xargs -P 4 -L 1 bash -c 'job "$0" "$1"'
touch logs/done_treat
