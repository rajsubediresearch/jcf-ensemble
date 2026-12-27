# Exact scores of a weighted empirical distribution (linear pool). Port of score.py.
ALPHAS <- c(0.02, 0.05, seq(0.1, 0.9, 0.1))
LEVELS <- c(ALPHAS / 2, 0.5, rev(1 - ALPHAS / 2))

score_prep <- function(X) {
  X <- pmax(X, 0)
  I <- t(apply(X, 1, order, method = "radix"))
  list(X = matrix(X[cbind(c(row(X)), c(I))], nrow(X)), I = I)
}

# v: column weights. y: observations of the n calibration and H forecast rows.
score_draws <- function(P, v, y, n, H) {
  Tt <- n + H; N <- ncol(P$X); Q <- matrix(0, Tt, 23)
  for (i in seq_len(Tt)) {
    cw <- cumsum(v[P$I[i, ]]); cw <- cw / cw[N]
    k <- findInterval(LEVELS - 1e-12, cw, left.open = TRUE) + 1     # first draw with F >= p
    Q[i, ] <- P$X[i, pmin(k, N)]
  }
  y <- y[seq_len(Tt)]; A <- length(ALPHAS)
  L <- Q[, 1:A, drop = FALSE]; U <- Q[, 23:(24 - A), drop = FALSE]; m <- Q[, 12]
  wk <- ALPHAS / 2; den <- A + 0.5
  disp <- drop((U - L) %*% wk) / den
  # (2/alpha) * (alpha/2) = 1, so the penalties are plain sums
  under <- (rowSums(pmax(y - U, 0)) + 0.5 * pmax(y - m, 0)) / den
  over <- (rowSums(pmax(L - y, 0)) + 0.5 * pmax(m - y, 0)) / den
  wis <- disp + under + over
  cm <- function(x) cumsum(x[n + seq_len(H)]) / seq_len(H)
  list(WISC = if (n > 0) mean(wis[1:n]) else NaN,
       F = data.frame(h = seq_len(H), WIS = cm(wis), WIS_disp = cm(disp), WIS_under = cm(under), WIS_over = cm(over),
                      MAE = cm(abs(y - m)), Cov95 = cm(100 * (y >= L[, 2] & y <= U[, 2])), Width95 = cm(U[, 2] - L[, 2])))
}
