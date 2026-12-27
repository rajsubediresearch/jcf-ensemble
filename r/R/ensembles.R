# JCF weights and every comparison rule. Port of weights.py and ensembles.py.

# S = lambda * calibration WIS + (1 - lambda) * WIS of the previous forecast; weights ~ 1/S
jcf_weights <- function(lambda, cal, prev = NULL) {
  S <- if (is.null(prev) || all(is.na(prev))) cal else lambda * cal + (1 - lambda) * prev
  if (any(!is.finite(S) | S <= 0)) { warning("Non-positive JCF score, equal weights used."); return(rep(1 / length(S), length(S))) }
  (1 / S) / sum(1 / S)
}
one_hot <- function(x) { x[!is.finite(x)] <- Inf; replace(numeric(length(x)), which.min(x), 1) }
akaike <- function(a) { v <- exp(-(a - min(a)) / 2); v / sum(v) }

.rules <- function(D) {
  lam <- c(0, 0.25, 0.5, 0.75, 1); s <- min(D$shift, D$H)
  rbind(data.frame(name = c("EQUAL", "AKAIKE", "SELECT-CAL", "SELECT-AICC", "SELECT-PREV"), lambda = NA, m = 1),
        data.frame(name = sprintf("JCF-lam%03d", round(100 * lam)), lambda = lam, m = 1),
        data.frame(name = "JCF-len", lambda = D$W / (D$W + s), m = 1),
        data.frame(name = c("JCF-lam000-m2", "JCF-lam000-m4", "JCF-lam050-m2", "JCF-lam050-m4"),
                   lambda = c(0, 0, 0.5, 0.5), m = c(2, 4, 2, 4)))
}

# Baselines have no in-sample fit: use their one-step-ahead WIS within the window
one_step_wis <- function(y, kind, seed) {
  v <- vapply(3:(length(y) - 1), function(t) {
    d <- baseline_forecast(y[1:t], 1, kind, 1000, seed)[t + 1, , drop = FALSE]
    if (any(!is.finite(d))) NA_real_ else score_draws(score_prep(d), rep(1 / ncol(d), ncol(d)), y[t + 1], 0, 1)$F$WIS
  }, 0)
  mean(v, na.rm = TRUE)
}

# read(D, model, w) returns one member. Returns list(scores, weights).
run_ensembles <- function(D, read = read_member_r, windows = seq_along(D$tstarts), add_baselines = FALSE,
                          flat = c("legacy", "empirical"), seed = 1, cores = default_cores()) {
  kinds <- c(if (match.arg(flat) == "legacy") "flat_legacy" else "flat", "trend")
  bn <- c("BASE-FLAT", "BASE-TREND"); H <- D$H; W <- D$W; s <- min(D$shift, H)
  Km <- length(D$models); nm <- c(D$models, if (add_baselines) bn); K <- length(nm); rules <- .rules(D)
  numpy_unif(100000, seed)                           # so the parallel windows share the same numbers

  # Step 1: score the members of each window
  prep <- function(w) {
    M <- lapply(D$models, function(m) read(D, m, w))
    dl <- M[[1]]$data; y <- dl[, 2]
    for (x in M) if (!isTRUE(all.equal(x$data, dl))) stop("Window ", w, ": members were fitted to different data.")
    draws <- lapply(M, function(x) pmax(x$draws, 0)); Nd <- ncol(draws[[1]])
    base <- lapply(kinds, function(k) baseline_forecast(y[1:W], H, k, Nd, seed))
    if (any(!is.finite(unlist(lapply(base, function(b) b[W + 1:H, ]))))) stop("Window ", w, ": too little history for a baseline.")
    one <- function(X) score_draws(score_prep(X), rep(1 / ncol(X), ncol(X)), y, W, H)
    R <- c(lapply(draws, one), lapply(base, one))
    cal <- c(vapply(R[1:Km], `[[`, 0, "WISC"), vapply(kinds, function(k) one_step_wis(y[1:W], k, seed), 0))
    list(y = y, draws = c(draws, if (add_baselines) base), R = R, cal = unname(cal), AICc = vapply(M, `[[`, 0, "AICc"))
  }
  obs <- function(p) vapply(p$R, function(r) r$F$WIS[s], 0)[seq_len(K)]

  # Each window needs only the observed scores of up to 4 earlier ones, so windows run in parallel
  light <- function(w) { p <- prep(w); p$draws <- NULL; p }
  app <- function(x, f) {
    o <- if (cores > 1) parallel::mclapply(x, f, mc.cores = cores) else lapply(x, f)
    e <- vapply(o, inherits, NA, "try-error"); if (any(e)) stop(o[e][[1]]); o
  }
  L <- app(windows, light)
  chain <- integer(length(windows))                 # number of consecutive previous windows
  for (i in seq_along(windows)) if (i > 1 && windows[i - 1] == windows[i] - 1 && has_previous(D, windows[i])) chain[i] <- chain[i - 1] + 1L
  Fobs <- t(vapply(seq_along(windows), function(i) if (chain[i] > 0) obs(L[[i - 1]]) else rep(NA_real_, K), numeric(K)))

  # Step 2: combine and score under every rule
  comb <- function(i) {
    w <- windows[i]; p <- prep(w); cal <- p$cal[seq_len(K)]; have <- chain[i] > 0
    P <- score_prep(do.call(cbind, p$draws)); Mk <- vapply(p$draws, ncol, 0L)
    row <- function(name, type, lambda, F, wisc, wt = "")
      data.frame(dataset = D$key, window = w, tstart = D$tstarts[w], has_prev = as.integer(have), method = name, type = type,
                 lambda = lambda, F, WIS_calib = wisc, weights = wt)
    out <- c(lapply(seq_len(Km), function(k) row(D$models[k], "model", NA, p$R[[k]]$F, cal[k])),
             lapply(1:2, function(b) row(bn[b], "baseline", NA, p$R[[Km + b]]$F, p$cal[Km + b])))
    for (r in seq_len(nrow(rules))) {
      pad <- function(x) c(x, numeric(K - Km))
      wt <- switch(rules$name[r], "EQUAL" = rep(1 / K, K), "AKAIKE" = pad(akaike(p$AICc)), "SELECT-CAL" = one_hot(cal),
                   "SELECT-AICC" = pad(one_hot(p$AICc)), "SELECT-PREV" = one_hot(if (have) Fobs[i, ] else cal),
                   if (have) jcf_weights(rules$lambda[r], cal, colMeans(Fobs[(i - min(rules$m[r], chain[i]) + 1):i, , drop = FALSE]))
                   else jcf_weights(1, cal))
      R <- score_draws(P, rep(wt / Mk, Mk), p$y, W, H)
      out <- c(out, list(row(rules$name[r], "ensemble", rules$lambda[r], R$F, R$WISC, paste(sprintf("%s=%.3f", nm, wt), collapse = ";"))))
    }
    do.call(rbind, out)
  }
  Tb <- do.call(rbind, app(seq_along(windows), comb))
  ref <- Tb[Tb$method == "BASE-FLAT", ]
  Tb$WIS_flat <- ref$WIS[match(paste(Tb$window, Tb$h), paste(ref$window, ref$h))]
  Tb$relWIS_flat <- Tb$WIS / Tb$WIS_flat
  Tb
}
