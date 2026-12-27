# Two checks against your Python JCF. Nothing in the Python folder is changed.
#
# Rscript scripts/check_against_python.R layer ebola
#     The R weighting and scoring run on the member fits saved by PYTHON. Every number should
#     match the published CSV, because no random fitting is involved.
# Rscript scripts/check_against_python.R full ebola
#     Compares results/<key>_summary.csv from R fits with the published summary. Small
#     differences are expected (different optimizer and random draws).
# The published results are read from ../results and the Python member fits, for "layer", from ../members
# (not on GitHub: run scripts/run_dataset.py first). For another folder add --python=/path/to/jcf-ensemble
source("load.R")
a <- commandArgs(TRUE); p <- grep("^--python=", a, value = TRUE)
py <- if (length(p)) sub("^--python=", "", p) else ".."
a <- a[!grepl("^--", a)]
if (length(a) < 2 || !a[1] %in% c("layer", "full")) stop("Usage: check_against_python.R layer|full dataset [dataset ...]")
if (!dir.exists(py)) stop("Python JCF folder not found: ", py)
pub <- function(f) read.csv(file.path(py, "results", f), na.strings = c("", "NA"))

for (key in a[-1]) {
  D <- jcf_dataset(key)
  if (a[1] == "layer") {
    have <- vapply(D$tstarts, function(t) all(file.exists(file.path(py, "members", key, sprintf("%s-tstart-%d.npz", D$models, t)))), NA)
    if (!all(have)) cat(key, ": Python fits found for", sum(have), "of", length(have), "windows\n")
    win <- which(have)
    if (!length(win) || any(diff(win) != 1)) stop("No usable run of Python fits for ", key)
    for (v in VARIANTS) {
      t <- variant_tag(v[[1]], v[[2]])
      R <- run_ensembles(D, function(D, m, w) read_member_python(D, m, w, file.path(py, "members")), win, v[[1]], v[[2]])
      P <- pub(paste0(key, t, "_scores.csv")); P <- P[P$window %in% win, ]
      i <- match(paste(R$window, R$method, R$h), paste(P$window, P$method, P$h))
      if (anyNA(i) || nrow(R) != nrow(P)) stop("The tables do not have the same rows.")
      cols <- c("WIS", "WIS_disp", "WIS_under", "WIS_over", "MAE", "Cov95", "Width95", "WIS_calib", "relWIS_flat")
      e <- vapply(cols, function(k) max(abs(R[[k]] - P[[k]][i]) / pmax(1, abs(P[[k]][i]))), 0)
      wt <- mean(R$weights == ifelse(is.na(P$weights[i]), "", P$weights[i]))
      cat(sprintf("%-28s %6d rows  largest difference %.1e (%s)  weights equal %.1f%%  %s\n", paste0(key, t), nrow(R),
                  max(e), names(e)[which.max(e)], 100 * wt, if (max(e) < 1e-6) "MATCH" else "DIFFERENT"))
    }
  } else for (v in VARIANTS) {
    t <- variant_tag(v[[1]], v[[2]]); f <- paste0(key, t, "_summary.csv")
    if (!file.exists(file.path("results", f))) stop("Run scripts/run_dataset.R ", key, " first.")
    R <- read.csv(file.path("results", f)); P <- pub(f); h <- max(D$scoreH)
    if (R$nWindows[1] != P$nWindows[1]) stop("R has ", R$nWindows[1], " scored windows, Python ", P$nWindows[1], ". Run all windows first.")
    R <- R[R$h == h, ]; P <- P[P$h == h, ]; P <- P[match(R$method, P$method), ]
    x <- data.frame(method = R$method, WIS_R = signif(R$meanWIS, 5), WIS_Python = signif(P$meanWIS, 5),
                    diff_pct = round(100 * (R$meanWIS / P$meanWIS - 1), 1), ratio_R = round(R$gmean_ratio, 3),
                    ratio_Python = round(P$gmean_ratio, 3), p_R = signif(R$p_DM, 2), p_Python = signif(P$p_DM, 2))
    cat("\n", key, t, ", h = ", h, ", ", R$nWindows[1], " windows. ratio = WIS / WIS(JCF-lam100)\n", sep = "")
    print(x, row.names = FALSE)
  }
}
