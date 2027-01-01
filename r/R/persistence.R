# Does JCF gain where the ranking of the members persists from one window to the next? Descriptive. Port of persistence.py.

# Peaks and troughs (row numbers). A peak is the highest value within hw steps, at least min_frac of the maximum and
# (1 + min_change) times the higher of its two bases. Troughs the other way round. Of two closer than 2 hw the more extreme is kept.
turning_points <- function(y, hw = 5, min_change = 0.25, min_frac = 0.10) {
  n <- length(y); eps <- .Machine$double.eps
  base <- function(i, side, s) {                       # most extreme value before the curve passes y[i] again. s = 1 peak, -1 trough
    j <- if (side < 0) rev(seq_len(i - 1)) else i + seq_len(n - i)
    k <- which(s * y[j] > s * y[i]); if (length(k)) j <- j[seq_len(k[1] - 1)]
    if (length(j)) s * min(s * y[j]) else y[i]
  }
  find <- function(s) {
    k <- Filter(function(i) {
      if (s * y[i] < max(s * y[(i - hw):(i + hw)]) || s * y[i] <= s * y[i - 1]) return(FALSE)
      b <- c(base(i, -1, s), base(i, 1, s))
      if (s > 0) y[i] >= min_frac * max(y) && y[i] >= (1 + min_change) * max(b, eps) else min(b) >= (1 + min_change) * max(y[i], eps)
    }, if (n > 2 * hw) (hw + 1):(n - hw) else integer())
    j <- 1
    while (j < length(k)) if (k[j + 1] - k[j] < 2 * hw) k <- k[-(if (s * y[k[j]] >= s * y[k[j + 1]]) j + 1 else j)] else j <- j + 1
    k
  }
  list(peaks = find(1), troughs = find(-1))
}

# For every window with a previous one: ranking of the members on the observed steps of the previous forecast against their ranking in this one,
# phase of the epidemic over the forecast, and gain = log(WIS lambda 0 / WIS lambda 1), below 0 when lambda 0 is better
persistence <- function(D, Tb) {
  H <- D$H; s <- min(D$shift, H); y <- load_series(D)[, 2]; tp <- turning_points(y, if (D$shift >= 7 || H > 10) 21 else 4)
  mem <- unique(Tb$method[Tb$type == "model"]); if (any(grepl("BASE", Tb$weights))) mem <- c(mem, "BASE-FLAT", "BASE-TREND")
  X <- tapply(Tb$WIS, list(Tb$window, Tb$method, Tb$h), identity); g <- function(w, m, h) X[as.character(w), m, as.character(h)]
  dates <- if (nzchar(D$dates)) read.csv(file.path("..", "data", D$dates))
  W <- do.call(rbind, lapply(sort(unique(Tb$window[Tb$has_prev == 1])), function(w) {
    a <- g(w - 1, mem, s); b <- g(w, mem, H); o <- D$tstarts[w] + D$W                        # row of the first forecast
    data.frame(window = w, origin_t = o - 1, phase = if (any(c(tp$peaks, tp$troughs) %in% ((o - 1):(o + H - 1)))) "turning" else if (y[min(o + H - 1, length(y))] > y[o - 1]) "growth" else "decline",
               dist_peak = if (length(tp$peaks)) o - tp$peaks[which.min(abs(tp$peaks - o))] else NA, rho = suppressWarnings(cor(a, b, method = "spearman")),
               prev_best = mem[which.min(a)], curr_best = mem[which.min(b)], stays_best = which.min(a) == which.min(b),
               WIS_lam000 = g(w, "JCF-lam000", H), WIS_lam100 = g(w, "JCF-lam100", H), gain_H = log(g(w, "JCF-lam000", H) / g(w, "JCF-lam100", H)),
               gain_s = log(g(w, "JCF-lam000", s) / g(w, "JCF-lam100", s)), row.names = NULL)
  }))
  G <- c(list(all = rep(TRUE, nrow(W))), sapply(paste0("phase=", c("growth", "turning", "decline")), function(p) paste0("phase=", W$phase) == p, simplify = FALSE),
         list(stays_best = W$stays_best, best_changes = !W$stays_best & !is.na(W$rho)))
  S <- do.call(rbind, lapply(names(G), function(k) {
    x <- W[G[[k]], ]; n <- sum(!is.na(x$rho)); r <- if (k == "all" && n > 3) cor(x$rho, x$gain_H, method = "spearman", use = "complete.obs") else NA
    data.frame(dataset = D$key, group = k, nWindows = nrow(x), mean_rho = mean(x$rho, na.rm = TRUE), pct_stays_best = 100 * mean(x$stays_best),
               gmean_ratio_lam0_vs_lam1_H = exp(mean(x$gain_H)), pct_lam0_better_H = 100 * mean(x$gain_H < 0), gmean_ratio_lam0_vs_lam1_s = exp(mean(x$gain_s)),
               spearman_rho_vs_gain = r, p_rho_vs_gain = 2 * pt(-abs(r) * sqrt((n - 2) / (1 - r^2)), n - 2))
  }))
  list(windows = W, summary = S, y = y, turning = tp)
}

plot_persistence <- function(D, P) {
  W <- P$windows; col <- c(growth = "#D95319", turning = "#7E2F8E", decline = "#0072BD"); t <- seq_along(P$y)
  plot(t, P$y, type = "l", xlab = "Row of the data", ylab = "Cases", main = paste0(D$name, ": forecast origins by phase"))
  points(W$origin_t, P$y[W$origin_t], pch = 19, cex = 0.6, col = col[W$phase]); points(P$turning$peaks, P$y[P$turning$peaks], pch = 25, bg = 1); points(P$turning$troughs, P$y[P$turning$troughs], pch = 24)
  legend("topright", c(names(col), "peak", "trough"), pch = c(19, 19, 19, 25, 24), pt.bg = 1, col = c(col, 1, 1), bty = "n", cex = 0.85)
  plot(W$origin_t, W$gain_H, type = "h", lwd = 2, xlim = range(t), col = ifelse(W$stays_best, "#338033", "grey70"), xlab = "Row of the data", ylab = "log(WIS lambda 0 / lambda 1)", main = "Gain of forecast-skill weighting (below 0 = better)")
  abline(h = 0); legend("topright", c("best member stays best", "best member changes"), lwd = 2, col = c("#338033", "grey70"), bty = "n", cex = 0.85)
}
