# How much do the results depend on the random draws? After run_dataset.R with --seed=2, --seed=3, ...:
# Rscript scripts/compare_seeds.R        writes results/seeds.csv: JCF lambda = 0 against lambda = 1 at the longest horizon
source("load.R")
f <- list.files("results", "_summary.csv$"); f <- f[!grepl("persistence|smoke|sim_tierA", f)]; k <- sub("_seed[0-9]+", "", sub("_summary.csv$", "", f))
A <- do.call(rbind, lapply(seq_along(f), function(i) { x <- read.csv(file.path("results", f[i])); x <- x[x$h == max(x$h) & x$method == "JCF-lam000", ]
  data.frame(run = k[i], seed = if (grepl("_seed", f[i])) as.integer(sub(".*_seed([0-9]+).*", "\\1", f[i])) else 1L, ratio = x$gmean_ratio, p_DM = x$p_DM) }))
S <- do.call(rbind, lapply(split(A, A$run), function(x) data.frame(run = x$run[1], seeds = nrow(x), ratio_seed1 = x$ratio[x$seed == 1][1], ratio_min = min(x$ratio), ratio_max = max(x$ratio),
  p_min = min(x$p_DM), p_max = max(x$p_DM), significant = sum(x$p_DM < 0.05))))
write.csv(S, "results/seeds.csv", row.names = FALSE); S[-(1:2)] <- lapply(S[-(1:2)], signif, 3); print(S, row.names = FALSE)
