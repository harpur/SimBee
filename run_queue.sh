#!/bin/bash
# Run a queue file ("scenario reps" per line) on 4 workers.
# Set COPY_TO=/some/dir to also copy each finished scenario file there.
#   ./run_queue.sh queue_main.txt [outDir=results]
cd "$(dirname "$0")"
q="$1"
out="${2:-results}"; export out
job() {
  Rscript run_scenario.R "$1" "$2" "$out" >> "logs/sc_$1.log" 2>&1 &&
    if [ -n "$COPY_TO" ]; then mkdir -p "$COPY_TO/$out/" && cp "$out/$(printf 'scenario_%04d.rds' "$1")" "$COPY_TO/$out/"; fi
}
export -f job
mkdir -p logs
xargs -P 4 -L 1 bash -c 'job "$0" "$1"' < "$q"
touch "logs/done_$(basename "$q")"
