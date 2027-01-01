# Rscript scripts/run_dataset.R ebola --smoke          quick test: 3 windows, B = 10
# Rscript scripts/run_dataset.R ebola                  full run of one dataset
# Rscript scripts/run_dataset.R measles_jal mpox_us    several in turn ('all' for every dataset)
# Options: --windows=1-20  --B=100  --starts=5  --cores=10  --no-fit
#          --seed=2   other random draws, results in results/<key>_seed2_*. These fits are deleted at the end (keep them with --keep)
source("load.R")
a <- commandArgs(TRUE); keys <- a[!grepl("^--", a)]
val <- function(n) { x <- grep(paste0("^--", n, "="), a, value = TRUE); if (length(x)) sub("^[^=]*=", "", x) }
num <- function(n) if (!is.null(val(n))) as.integer(val(n))
if (!length(keys)) stop("Name a dataset: ", paste(KEYS, collapse = ", "), " or all")
if (identical(keys, "all")) keys <- KEYS
w <- val("windows"); if (!is.null(w)) { w <- as.integer(strsplit(w, "-")[[1]]); w <- w[1]:w[length(w)] }
seed <- if (is.null(num("seed"))) 1 else num("seed")
t0 <- proc.time()[["elapsed"]]
for (k in keys) run_dataset(k, w, num("B"), num("starts"), if (is.null(num("cores"))) default_cores() else num("cores"),
                            fit = !"--no-fit" %in% a, smoke = "--smoke" %in% a, seed = seed, keep = seed == 1 || "--keep" %in% a)
cat(sprintf("\nAll done in %.1f min. Tables and plots are in results/\n", (proc.time()[["elapsed"]] - t0) / 60))
