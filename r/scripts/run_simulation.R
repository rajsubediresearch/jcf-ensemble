# Rscript scripts/run_simulation.R                            Tier A: 72 scenarios x 20 replicates x 200 origins
# Rscript scripts/run_simulation.R --reps=3 --origins=60      quick test, saved as results/sim_tierA_quick*
source("load.R")
a <- commandArgs(TRUE); num <- function(n, d) { x <- grep(paste0("^--", n, "="), a, value = TRUE); if (length(x)) as.integer(sub(".*=", "", x)) else d }
r <- num("reps", 20); n <- num("origins", 200); t0 <- proc.time()[["elapsed"]]
S <- run_simulation(r, n, num("cores", default_cores()), if (r < 20 || n < 200) "_quick" else "")
print(S[c("phi", "tau", "rho", "kNB", "median_ratio_lam0_lam1_h4", "lo95", "hi95")], digits = 3, row.names = FALSE)
cat(sprintf("\nDone in %.1f min. Tables and plot are in results/\n", (proc.time()[["elapsed"]] - t0) / 60))
