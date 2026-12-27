# The 11 JCF dataset designs, copied from src/jcf/datasets.py.
KEYS <- c("ebola", "covid", "covid42", "flu", "ili_nat", "ili_r2", "ili_r6", "ili_r10",
          "ebola_sl", "mpox_us", "measles_jal")
JCF_MODELS <- list(GGM = GGM, GLM = GLM, RICH = RICH, GOMK = GOMK)      # defined in quantdiffforecast-r

# Bounds of each member: est(initial, lower, upper)
.bounds <- function(rhi, K, init_r, init_K, rlo = 1e-4, richr = 1e3, gomr = 10, p0 = 0.8, a0 = 1) list(
  GGM  = list(r = est(init_r[1], rlo, rhi), p = est(p0, 0, 1)),
  GLM  = list(r = est(init_r[2], rlo, rhi), p = est(p0, 0, 1), K = est(init_K[1], K[1], K[2])),
  RICH = list(r = est(init_r[3], rlo, richr), a = est(a0, 1e-4, 10), K = est(init_K[2], K[1], K[2])),
  GOMK = list(r = est(init_r[4], rlo, gomr), K = est(init_K[3], K[1], K[2])))
.weekly <- function(K0, init) .bounds(1e6, c(K0, 1e9), c(0.5, 0.5, 0.3, 0.2), rep(init, 3))

jcf_dataset <- function(key) {
  four <- c("GGM", "GLM", "RICH", "GOMK")
  D <- list(key = key, dist1 = 0, H = 4, shift = 1, scoreH = 1:4, models = four, starts = 10, B = 300, dates = "")
  put <- function(...) modifyList(D, list(...))
  if (key %in% c("covid", "covid42")) {
    W <- if (key == "covid") 90 else 42
    put(file = "covid-deaths-usa-daily-ma7.txt", name = "COVID-19 USA", W = W, H = 30, shift = 7,
        tstarts = seq(6, 643, 7) + 90 - W, scoreH = c(7, 10, 20, 30),
        dates = "covid-deaths-usa-daily-ma7_dates.csv",
        bounds = .bounds(1e5, c(1, 1e9), c(0.2, 0.2, 0.05, 0.02), rep(1e5, 3), gomr = 5))
  } else if (key == "flu") {
    put(file = "flu-hosp-usa-weekly.txt", name = "Influenza USA", dist1 = 2, W = 12, tstarts = 1:233,
        dates = "flu-hosp-usa-weekly_dates.csv", bounds = .weekly(1, 1e5))
  } else if (key == "ebola") {
    put(file = "ebola-scenario-1.txt", name = "Ebola Scenario 1", W = 20, shift = 4, tstarts = seq(1, 21, 4),
        models = four[-1], starts = 20,
        bounds = .bounds(1e3, c(100, 1e9), rep(0.1, 4), c(2000, 10000, 5000), rlo = 0.001, p0 = 0.5))
  } else if (grepl("^ili_", key) && key %in% KEYS) {
    loc <- sub("ili_", "", key)
    first <- c(1, 37, 73, 109, 145, 182, 218, 254, 290); last <- c(36, 72, 108, 144, 181, 217, 253, 289, 325)
    put(file = sprintf("ili-%s-weekly.txt", loc), name = paste("ILI", toupper(loc)), W = 12,
        tstarts = unlist(Map(function(a, b) a:(b - 15), first, last)),   # windows never cross a season
        dates = sprintf("ili-%s-weekly_dates.csv", loc), bounds = .weekly(0.1, 100))
  } else if (key %in% KEYS) {
    x <- switch(key, ebola_sl = list("ebola-sierraleone-2014-weekly.txt", "Ebola Sierra Leone 2014", 52),
                mpox_us = list("mpox-usa-2022-weekly.txt", "Mpox USA 2022", 46),
                measles_jal = list("measles-jalisco-2025-weekly.txt", "Measles Jalisco 2025", 43))
    put(file = x[[1]], name = x[[2]], dist1 = 2, W = 8, tstarts = seq_len(x[[3]] - 11), bounds = .weekly(1, 1e4))
  } else stop("Unknown dataset '", key, "'. Available: ", paste(KEYS, collapse = ", "))
}

has_previous <- function(D, w) w >= 2 && D$tstarts[w] - D$tstarts[w - 1] == D$shift
load_series <- function(D) unname(as.matrix(read.table(file.path("..", "data", D$file))[, 1:2]))

# quantdiffforecast-r settings of one member: least squares, first observation fixed, log-scale search
member_options <- function(D, model, B = D$B, starts = D$starts)
  qdf_options(JCF_MODELS[[model]], load_series(D), D$bounds[[model]], fit = c(C = "incidence"), fixI0 = TRUE, method1 = 0,
              dist1 = D$dist1, B = B, numstartpoints = starts, windowsize1 = D$W, tstart1 = D$tstarts[1], forecastingperiod = D$H, name = model)
