#!/usr/bin/env Rscript
# Run a queue file ("scenario reps" per line) on several cores from R (no bash or xargs needed).
#   Rscript run_queue_r.R queue_v6.txt [outDir=results_v6] [cores=4]
args <- commandArgs(trailingOnly = TRUE)
q <- read.table(args[1], col.names = c("scenario", "reps"))
out <- if (length(args) >= 2) args[2] else "results_v6"
cores <- if (length(args) >= 3) as.integer(args[3]) else 4L
here <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))),
                 error = function(e) ".")
rs <- file.path(R.home("bin"), "Rscript")
dir.create(file.path(here, "logs"), showWarnings = FALSE)
invisible(parallel::mclapply(seq_len(nrow(q)), function(i)
  system(paste(shQuote(rs), shQuote(file.path(here, "run_scenario.R")), q$scenario[i], q$reps[i], shQuote(out),
               ">>", shQuote(file.path(here, "logs", sprintf("sc_%d.log", q$scenario[i]))), "2>&1")),
  mc.cores = cores, mc.preschedule = FALSE))
cat("queue", args[1], "finished\n")
