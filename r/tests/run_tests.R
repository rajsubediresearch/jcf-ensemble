# Rscript tests/run_tests.R     from the r/ folder, a few seconds
source("load.R")
ok <- function(what, pass) { cat(if (isTRUE(pass)) "ok    " else "FAIL  ", what, "\n", sep = ""); if (!isTRUE(pass)) quit(status = 1) }
near <- function(x, y, tol = 1e-8) all(abs(x - y) <= tol * pmax(1, abs(y)))

n <- c(ebola = 6, covid = 92, covid42 = 92, flu = 233, ili_nat = 190, ili_r2 = 190, ili_r6 = 190, ili_r10 = 190,
       ebola_sl = 41, mpox_us = 35, measles_jal = 32)
ok("window counts of the 11 datasets", all(vapply(names(n), function(k) length(jcf_dataset(k)$tstarts), 0L) == n))
D <- jcf_dataset("ili_nat")
ok("ILI has 8 season breaks", sum(!vapply(2:190, has_previous, NA, D = D)) == 8)
ok("random numbers equal numpy RandomState(1)", near(numpy_unif(3, 1), c(0.417022004702574, 0.7203244934421581, 0.00011437481734488664), 1e-15))

o <- member_options(jcf_dataset("ebola"), "GOMK"); C <- solve_model(o, 0:40, c(r = 0.3, K = 5000), X0 = 3)$states[, 1]
ok("GOMK equals its closed form", near(C, 5000 * exp(log(3 / 5000) * exp(-0.3 * 0:40)), 1e-7))
w <- c(1, 2, 4); f <- c(4, 2, 1)
ok("lambda = 1 uses calibration only", near(jcf_weights(1, w, f), (1 / w) / sum(1 / w)))
ok("lambda = 0 uses the previous forecast only", near(jcf_weights(0, w, f), (1 / f) / sum(1 / f)))
ok("no previous window gives calibration weights", near(jcf_weights(0.3, w), jcf_weights(1, w, f)))

set.seed(1); X <- matrix(rgamma(16 * 2000, 20, 0.2), 16); Y <- matrix(rgamma(16 * 2000, 10, 0.2), 16); y <- rpois(16, 100)
a <- score_draws(score_prep(X), rep(1 / 2000, 2000), y, 12, 4)
b <- score_draws(score_prep(cbind(X, Y)), rep(c(1 / 2000, 0), each = 2000), y, 12, 4)
ok("WIS parts add up", near(a$F$WIS_disp + a$F$WIS_under + a$F$WIS_over, a$F$WIS))
ok("pool with all weight on one member equals that member", near(b$F$WIS, a$F$WIS))

# Best fits saved by the Python version (quantdiffforecast 2.3.1), Ebola window 1: AICc
D <- jcf_dataset("ebola"); ref <- list(GLM = 134.6873871, RICH = 136.2603938, GOMK = 133.0021311)
for (m in D$models) { x <- fit_member(D, m, 1, B = 2, cores = 1); ok(paste("Ebola window 1,", m, "AICc equals Python"), x$converged && near(x$AICc, ref[[m]], 1e-5)) }

# Flu windows where a search once stopped at a poor GLM fit
D <- jcf_dataset("flu"); y <- load_series(D); best <- c("46" = 12760713, "113" = 346037.5)
ok("GLM best fit in flu windows 46 and 113", all(vapply(names(best), function(w) { set.seed(1); i <- as.integer(w); fit_ode(member_options(D, "GLM"), y[i:(i + 11), ])$fval }, 0) < best * 1.0001))

# Two windows of saved Python scores for the baselines
D <- jcf_dataset("ebola")
ok("flat baseline WIS equals Python (Ebola window 1, h = 1, 2)", {
  y <- load_series(D)[1:24, 2]; B <- baseline_forecast(y[1:20], 4, "flat_legacy", 6000, 1)
  near(score_draws(score_prep(B), rep(1 / 6000, 6000), y, 20, 4)$F$WIS[1:2], c(19.896521739130435, 24.563478260869566)) })

# Published Python results in ../results: the summary and persistence tables from the same scores
same <- function(a, b, cols) all(vapply(cols, function(k) isTRUE(all.equal(if (is.logical(a[[k]])) as.character(a[[k]]) else a[[k]], if (is.logical(a[[k]])) toupper(b[[k]]) else b[[k]], tolerance = 1e-9)), NA))
pub <- function(x) read.csv(file.path("../results", paste0("measles_jal_withbase", x, ".csv")), na.strings = "")
D <- jcf_dataset("measles_jal"); Tb <- pub("_scores"); S <- summarize_scores(D, Tb); P <- persistence(D, Tb)
b <- pub("_summary"); b <- b[match(paste(S$h, S$method), paste(b$h, b$method)), ]
ok("summary, signed-rank and leave-one-out equal Python", same(S, b, c("meanWIS", "gmean_ratio", "p_DM", "p_signrank", "loo_ratio_min", "loo_ratio_max", "loo_pDM_max")))
ok("ranking persistence equals Python", same(P$windows, pub("_persistence_windows"), names(P$windows)) && same(P$summary, pub("_persistence_summary"), names(P$summary)[-1]))
set.seed(1); x <- simulate_jcf(0.95, 0.3, 0, 50, n = 60); z <- simulate_jcf(0, 0.05, 0.9, 50, n = 60)
ok("simulation: lambda = 0 helps when errors persist", x$ratio_lam0_lam1_h4 < 0.98 && abs(z$ratio_lam0_lam1_h4 - 1) < 0.03 && x$ratio_lam100_lam1_h4 == 1)
cat("All tests passed\n")
