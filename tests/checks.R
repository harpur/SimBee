source("R/model.R")
# 1. calibration of the founding generation (year 1, before any natural selection)
for (a in c("polygenic", "oligogenic")) for (h2 in c(0.1, 0.3)) {
  r <- runReplicate(list(arch = a, h2 = h2, N = 800, years = 1, m = 0, seed = 31))
  y <- r$yearly
  cat(sprintf("%-10s h2=%.1f varG=%.3f meanMites=%.2f survExpected=%.3f survRealized=%.3f pUnder1=%.3f\n",
              a, h2, y$sdG^2, y$meanMites, y$survExpected, y$survRealized, y$pUnder1))
}
# 2. no-selection control: nobody dies, strength ignores mites -> G should only drift
r <- runReplicate(list(N = 200, years = 12, m = 0, baseSurvival = 0.9999, strengthMites = 0, seed = 32))
print(r$yearly[c(1, 4, 8, 12), c("year", "nColonies", "survRealized", "meanG", "sdG", "Fpop", "nCsdQueens", "pHomBrood")], digits = 3)
# 3. timing at N = 1000
r <- runReplicate(list(N = 1000, years = 20, m = 0.25, seed = 33))
cat("N=1000 seconds:", r$summary$seconds, " final survival", round(r$summary$survExpectedFinal, 3), "\n")
