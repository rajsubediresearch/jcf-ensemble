# Tier A simulation (docs/analysis_plan.md, sections 3 and 5). Port of sim_tierA.py. Forecasts are generated directly, without fitting.
#   phi  persistence of each member's error from one origin to the next     tau  size of the errors
#   rho  correlation of a member's calibration error with its forecast error     kNB  negative binomial size of the data (smaller = noisier)
SIM_LAMBDA <- c(0, 0.25, 0.5, 0.75, 1)
SIM_MULTI <- data.frame(lambda = c(0, 0, 0.5, 0.5), m = c(2, 4, 2, 4))      # previous forecasts averaged over m windows

simulate_jcf <- function(phi, tau, rho, kNB, n = 200, W = 12, H = 4, sig = c(0.15, 0.2, 0.25, 0.3), M = 400) {
  K <- length(sig); t <- 0:(W + n + H); mu <- 100 + 900 * exp(-((t %% 52) - 26)^2 / 72); y <- rnbinom(length(mu), size = kNB, mu = mu)
  b <- matrix(tau * rnorm(n * K), n); for (o in 2:n) b[o, ] <- phi * b[o - 1, ] + sqrt(1 - phi^2) * b[o, ]        # log errors of the forecasts
  cb <- rho * b + sqrt(1 - rho^2) * tau * rnorm(n * K)                                                             # and of the calibration fits
  L <- length(SIM_LAMBDA); A <- array(NA, c(n, H, L + nrow(SIM_MULTI) + 1)); prev <- matrix(NA, n, K); rk <- stay <- rep(NA_real_, n)
  for (o in 1:n) {
    i <- o + seq_len(W + H) - 1; Z <- matrix(rnorm((W + H) * M), W + H)                  # the members share the random numbers
    X <- lapply(1:K, function(k) mu[i] * exp(rep(c(cb[o, k], b[o, k]), c(W, H)) + sig[k] * Z))
    R <- lapply(X, function(x) score_draws(score_prep(x), rep(1 / M, M), y[i], W, H)); cal <- vapply(R, `[[`, 0, "WISC")
    prev[o, ] <- vapply(R, function(r) r$F$WIS[1], 0); if (o == 1) next
    now <- vapply(R, function(r) r$F$WIS[H], 0); rk[o] <- cor(prev[o - 1, ], now, method = "spearman"); stay[o] <- which.min(prev[o - 1, ]) == which.min(now)
    P <- score_prep(do.call(cbind, X)); pool <- function(w) score_draws(P, rep(w / M, each = M), y[i], W, H)$F$WIS
    last <- function(m) colMeans(prev[max(1, o - m):(o - 1), , drop = FALSE])
    A[o, , ] <- log(cbind(vapply(SIM_LAMBDA, function(l) pool(jcf_weights(l, cal, last(1))), numeric(H)),
                          mapply(function(l, m) pool(jcf_weights(l, cal, last(m))), SIM_MULTI$lambda, SIM_MULTI$m), pool(rep(1 / K, K))))
  }
  g <- function(j, k, h = H) exp(mean(A[-1, h, j] - A[-1, h, k])); r4 <- vapply(1:(L + nrow(SIM_MULTI)), g, 0, k = L)
  nm <- c(sprintf("ratio_lam%03d_lam1_h4", 100 * SIM_LAMBDA), sprintf("ratio_lam%03d_m%d_lam1_h4", 100 * SIM_MULTI$lambda, SIM_MULTI$m))
  data.frame(ratio_lam0_lam1_h1 = g(1, L, 1), ratio_lam0_lam1_h4 = r4[1], ratio_lam0_equal_h4 = g(1, dim(A)[3]), best_lambda_h4 = SIM_LAMBDA[which.min(r4[1:L])],
             as.list(setNames(r4, nm)), mean_rank_rho = mean(rk, na.rm = TRUE), pct_stays_best = 100 * mean(stay, na.rm = TRUE))
}

run_simulation <- function(reps = 20, n = 200, cores = default_cores(), tag = "") {
  G <- expand.grid(phi = c(0, 0.5, 0.8, 0.95), tau = c(0.05, 0.15, 0.30), rho = c(0, 0.5, 0.9), kNB = c(5, 50)); J <- expand.grid(rep = seq_len(reps), scenario = seq_len(nrow(G)))
  Raw <- do.call(rbind, .par_lapply(seq_len(nrow(J)), function(j) { s <- J$scenario[j]; set.seed(1000 * s + J$rep[j])
    cbind(J[j, 2:1], G[s, ], do.call(simulate_jcf, c(as.list(G[s, ]), n = n))) }, cores))
  S <- do.call(rbind, lapply(split(Raw, Raw$scenario), function(x) { r <- sort(x$ratio_lam0_lam1_h4); k <- length(r); b <- table(x$best_lambda_h4)
    data.frame(x[1, names(G)], reps = k, median_ratio_lam0_lam1_h4 = median(r), lo95 = r[floor(0.025 * k) + 1], hi95 = r[ceiling(0.975 * k)], pct_reps_lam0_better_h4 = 100 * mean(r < 1),
               median_ratio_lam0_lam1_h1 = median(x$ratio_lam0_lam1_h1), median_ratio_lam0_equal_h4 = median(x$ratio_lam0_equal_h4), modal_best_lambda_h4 = as.numeric(names(b)[which.max(b)]),
               mean_rank_rho = mean(x$mean_rank_rho), mean_pct_stays_best = mean(x$pct_stays_best), lapply(x[grepl("_m[24]_", names(x))], median)) }))
  dir.create("results", showWarnings = FALSE); f <- file.path("results", paste0("sim_tierA", tag))
  write.csv(Raw, paste0(f, "_raw.csv"), row.names = FALSE); write.csv(S, paste0(f, "_summary.csv"), row.names = FALSE)
  pdf(paste0(f, ".pdf"), 11, 6.5); on.exit(dev.off()); par(mfrow = c(2, 3), mar = c(4, 4.5, 3, 1)); col <- c("#4D99E6", "#E68C1A", "#A62640")
  for (k in unique(G$kNB)) for (r in unique(G$rho)) {
    plot(NA, xlim = c(0, 1), ylim = c(0.7, 1.4), log = "y", xlab = "phi (persistence of member errors)", ylab = "WIS ratio, lambda 0 / lambda 1", main = sprintf("rho = %.1f, NB size %d", r, k)); abline(h = 1, lty = 3)
    for (j in 1:3) { x <- S[S$kNB == k & S$rho == r & S$tau == unique(G$tau)[j], ]; polygon(c(x$phi, rev(x$phi)), c(x$lo95, rev(x$hi95)), col = adjustcolor(col[j], 0.15), border = NA); lines(x$phi, x$median_ratio_lam0_lam1_h4, type = "b", pch = 19, col = col[j]) }
    legend("topright", paste("tau =", unique(G$tau)), col = col, lwd = 1.5, bty = "n", cex = 0.85)
  }
  invisible(S)
}
