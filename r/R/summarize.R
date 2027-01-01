# Tests, the summary table, plots and the run of one dataset. Port of stats.py and summarize.py.
dm_test <- function(d, L) {
  d <- d[!is.na(d)]; n <- length(d)
  if (n < 3 || all(d == d[1])) return(NA_real_)
  L <- min(L, n - 1); e <- d - mean(d); g0 <- sum(e^2) / n; v <- g0
  for (j in seq_len(L)) v <- v + 2 * (1 - j / (L + 1)) * sum(e[(j + 1):n] * e[1:(n - j)]) / n
  if (v <= 0) v <- g0
  k <- L + 1
  stat <- sqrt((n + 1 - 2 * k + k * (k - 1) / n) / n) * mean(d) / sqrt(v / n)
  2 * pt(-abs(stat), n - 1)
}
dm_lag <- function(h, shift, n) max(ceiling(h / shift) - 1, floor(4 * (n / 100)^(2 / 9)))

# Two-sided Wilcoxon signed-rank test, exact up to 15 windows. It treats windows as independent, so the DM test is the main one.
signrank <- function(x) { x <- x[!is.na(x) & x != 0]; if (length(x)) suppressWarnings(wilcox.test(x, exact = length(x) <= 15, correct = TRUE)$p.value) else NA_real_ }

# loo_*: range of the ratio and largest DM p when each window is left out in turn
# Windows without a previous window are left out, as in the Python version
summarize_scores <- function(D, Tb, reference = "JCF-lam100") {
  Tb <- Tb[Tb$has_prev == 1, ]
  if (!nrow(Tb)) stop("No window has a previous window.")
  do.call(rbind, lapply(D$scoreH, function(h) {
    X <- Tb[Tb$h == h, ]; R <- X[X$method == reference, ]; L <- dm_lag(h, D$shift, nrow(R))
    S <- do.call(rbind, lapply(unique(X$method), function(m) {
      x <- X[X$method == m, ]; x <- x[match(R$window, x$window), ]; lr <- log(x$WIS / R$WIS)
      differs <- any(lr != 0); loo <- if (differs) vapply(seq_along(lr), function(i) dm_test(lr[-i], L), 0) else NA; loo <- loo[!is.na(loo)]
      one_out <- (sum(lr) - lr) / (length(lr) - 1)
      data.frame(dataset = D$key, h = h, method = m, type = x$type[1], meanWIS = mean(x$WIS), meanDisp = mean(x$WIS_disp), meanUnder = mean(x$WIS_under),
                 meanOver = mean(x$WIS_over), meanWidth95 = mean(x$Width95), meanMAE = mean(x$MAE),
                 meanCov95 = mean(x$Cov95), gmean_relWIS = exp(mean(log(x$relWIS_flat))), gmean_ratio = exp(mean(lr)),
                 pct_better = 100 * mean(lr < 0), p_signrank = signrank(lr), p_DM = if (differs) dm_test(lr, L) else NA,
                 loo_ratio_min = if (differs) exp(min(one_out)) else NA, loo_ratio_max = if (differs) exp(max(one_out)) else NA,
                 loo_pDM_max = if (length(loo)) max(loo) else NA)
    }))
    S$rank <- rank(S$meanWIS, ties.method = "first"); S$nWindows <- nrow(R); S
  }))
}

# Page 1: ratio against lambda, WIS by window. Page 2: weights by window. Page 3: persistence of the ranking.
plot_jcf <- function(D, Tb, S, P, file) {
  pdf(file, 9, 8); on.exit(dev.off()); par(mfrow = c(2, 1), mar = c(4, 4.5, 3, 1))
  J <- S[grepl("^JCF-lam[0-9]{3}$", S$method), ]; J$lambda <- as.numeric(sub("JCF-lam", "", J$method)) / 100
  col <- c("#9ECAE1", "#6BAED6", "#3182BD", "#08519C")
  plot(NA, xlim = c(0, 1), ylim = range(J$gmean_ratio, 1), xlab = "lambda (weight on calibration WIS)",
       ylab = "WIS / WIS(lambda = 1)", main = paste0(D$name, ": JCF against calibration-only weighting"))
  abline(h = 1, lty = 3)
  for (i in seq_along(D$scoreH)) { x <- J[J$h == D$scoreH[i], ]; lines(x$lambda, x$gmean_ratio, type = "b", pch = 19, col = col[i]) }
  legend("topleft", paste("h =", D$scoreH), col = col, lty = 1, pch = 19, bty = "n", cex = 0.85)
  hL <- max(D$scoreH); m <- c("JCF-lam100", "JCF-lam000", "EQUAL", "BASE-FLAT"); cl <- c("#2166AC", "#B2182B", "grey50", "#E08214")
  X <- Tb[Tb$h == hL & Tb$method %in% m, ]
  plot(NA, xlim = range(X$window), ylim = range(X$WIS), log = "y", xlab = "Window", ylab = sprintf("WIS, mean of h = 1 to %d", hL), main = "WIS by window")
  for (i in seq_along(m)) { x <- X[X$method == m[i], ]; lines(x$window, x$WIS, col = cl[i], lwd = 1.5) }
  legend("bottomright", m, col = cl, lwd = 1.5, bty = "n", cex = 0.85)
  for (m in c("JCF-lam100", "JCF-lam000")) {
    x <- Tb[Tb$method == m & Tb$h == hL, ]; W <- vapply(strsplit(x$weights, ";"), function(s) as.numeric(sub(".*=", "", s)), numeric(length(strsplit(x$weights[1], ";")[[1]])))
    nm <- sub("=.*", "", strsplit(x$weights[1], ";")[[1]]); cw <- hcl.colors(length(nm), "Dark 3")
    barplot(W, space = 0, xlim = c(0, 1.18 * ncol(W)), border = NA, col = cw, names.arg = x$window, xlab = "Window", ylab = "Weight", main = paste(m, "weights")); legend("topright", nm, fill = cw, border = NA, cex = 0.8, bty = "n")
  }
  plot_persistence(D, P)
}

variant_tag <- function(add_baselines, flat) paste0(if (add_baselines) "_withbase", if (flat == "empirical") "_empflat")
VARIANTS <- list(list(FALSE, "legacy"), list(TRUE, "legacy"), list(TRUE, "empirical"))

# Fits (unless fit = FALSE), then ensembles and summaries of the three variants
run_dataset <- function(key, windows = NULL, B = NULL, starts = NULL, cores = default_cores(), seed = 1, fit = TRUE, smoke = FALSE, keep = seed == 1) {
  D <- jcf_dataset(key); tag <- paste0(if (smoke) "_smoke", if (seed != 1) paste0("_seed", seed))
  if (is.null(windows)) windows <- if (smoke) 1:3 else seq_along(D$tstarts)
  if (is.null(B)) B <- if (smoke) 10 else D$B
  if (is.null(starts)) starts <- if (smoke) 3 else D$starts
  if (fit) run_members(D, windows, B, starts, cores, seed, tag)
  dir.create("results", showWarnings = FALSE)
  for (v in VARIANTS) {
    t <- paste0(key, tag, variant_tag(v[[1]], v[[2]]))
    Tb <- run_ensembles(D, function(D, m, w) read_member_r(D, m, w, tag), windows, v[[1]], v[[2]], seed, cores)
    S <- summarize_scores(D, Tb); P <- persistence(D, Tb)
    write.csv(Tb, file.path("results", paste0(t, "_scores.csv")), row.names = FALSE)
    write.csv(S, file.path("results", paste0(t, "_summary.csv")), row.names = FALSE)
    write.csv(P$windows, file.path("results", paste0(t, "_persistence_windows.csv")), row.names = FALSE)
    write.csv(P$summary, file.path("results", paste0(t, "_persistence_summary.csv")), row.names = FALSE)
    plot_jcf(D, Tb, S, P, file.path("results", paste0(t, ".pdf")))
    x <- S[S$h == max(S$h) & S$method %in% c("JCF-lam000", "JCF-lam050", "JCF-lam100", "EQUAL", "BASE-FLAT", D$models), ]
    x <- x[order(x$meanWIS), c("h", "method", "meanWIS", "gmean_relWIS", "gmean_ratio", "p_DM", "meanCov95")]
    cat("\n", t, ", ", x$nWindows, S$nWindows[1], " scored windows\n", sep = "")
    x[-(1:2)] <- lapply(x[-(1:2)], signif, 4); print(x, row.names = FALSE)
  }
  if (fit && !keep) unlink(file.path("members", paste0(key, tag)), recursive = TRUE)     # fits of extra seeds are large (keep = TRUE keeps them)
  invisible(TRUE)
}
