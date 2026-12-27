# Fit and forecast every member in every window with quantdiffforecast-r, one .rds file each.
# Files from the same toolbox version and settings are reused, so a stopped run can be restarted. Others are refitted.

member_path <- function(D, model, ts, tag = "") file.path("members", paste0(D$key, tag), sprintf("%s-tstart-%d.rds", model, ts))

fit_member <- function(D, model, w, B = D$B, starts = D$starts, cores = default_cores(), seed = 1) {
  t0 <- proc.time()[["elapsed"]]
  set.seed(seed + 1000 * w + match(model, D$models))          # results do not depend on run order or cores
  o <- member_options(D, model, B, starts); ts <- D$tstarts[w]
  x <- run_window(o, o$data, ts, cores)
  list(draws = x$series[[1]]$draws, AICc = x$AICc[["AICc"]], data = o$data[ts:(ts + D$W + D$H - 1), ], n = D$W, P = x$fit$P,
       converged = x$fit$converged, startAgreement = x$fit$startAgreement, dist_used = x$noise$dist1, factor1 = x$noise$factor1,
       refits_converged = x$converged_refits, stamp = member_stamp(B, starts, seed), seconds = proc.time()[["elapsed"]] - t0)
}
member_stamp <- function(B, starts, seed) paste(QDF_VERSION, "B", B, "starts", starts, "seed", seed)

run_members <- function(D, windows = seq_along(D$tstarts), B = D$B, starts = D$starts, cores = default_cores(),
                        seed = 1, tag = "", verbose = TRUE) {
  dir.create(file.path("members", paste0(D$key, tag)), recursive = TRUE, showWarnings = FALSE)
  for (m in D$models) .model_symbols(JCF_MODELS[[m]], "C")    # compile first
  t0 <- proc.time()[["elapsed"]]; n <- 0
  for (w in windows) {
    line <- character()
    for (m in D$models) {
      f <- member_path(D, m, D$tstarts[w], tag)
      if (file.exists(f) && identical(readRDS(f)$stamp, member_stamp(B, starts, seed))) next
      x <- fit_member(D, m, w, B, starts, cores, seed)
      tmp <- paste0(f, ".tmp"); saveRDS(x, tmp, compress = FALSE); file.rename(tmp, f)
      n <- n + 1; line <- c(line, sprintf("%s %.1f s%s", m, x$seconds, if (x$converged) "" else " (not converged)"))
    }
    if (verbose && length(line)) cat(sprintf("%s window %d/%d: %s\n", D$key, w, length(D$tstarts), paste(line, collapse = ", ")))
  }
  s <- proc.time()[["elapsed"]] - t0
  if (verbose) cat(sprintf("%s: %d fits in %.1f min on %d core(s)\n", D$key, n, s / 60, cores))
  invisible(s)
}

read_member_r <- function(D, model, w, tag = "") {
  f <- member_path(D, model, D$tstarts[w], tag)
  if (!file.exists(f)) stop("Missing member, run the fits first: ", f)
  x <- readRDS(f)
  if (!startsWith(x$stamp, paste0(QDF_VERSION, " "))) stop(f, " was fitted with another version of quantdiffforecast-r. Run the fits again.")
  x
}

# ---- Members saved by the Python version (.npz), read with base R only ----
.npz_get <- function(path, name) {
  con <- unz(path, paste0(name, ".npy"), "rb"); on.exit(close(con))
  readBin(con, "raw", 8)
  hl <- readBin(con, "integer", 1, size = 2, signed = FALSE, endian = "little")
  h <- rawToChar(readBin(con, "raw", hl))
  type <- sub(".*'descr': '([^']+)'.*", "\\1", h)
  dims <- as.numeric(regmatches(sub(".*'shape': \\(([^)]*)\\).*", "\\1", h), gregexpr("[0-9]+", sub(".*'shape': \\(([^)]*)\\).*", "\\1", h)))[[1]])
  size <- as.integer(sub("^.[a-z]", "", type))
  x <- readBin(con, if (grepl("f", type)) "double" else "integer", prod(dims), size = size, endian = "little")
  if (length(dims) == 2) matrix(x, dims[1], dims[2], byrow = !grepl("'fortran_order': True", h)) else x
}
read_member_python <- function(D, model, w, dir) {
  f <- file.path(dir, D$key, sprintf("%s-tstart-%d.npz", model, D$tstarts[w]))
  if (!file.exists(f)) stop("Missing Python member: ", f)
  list(draws = .npz_get(f, "forecast2"), AICc = .npz_get(f, "AICc"), data = .npz_get(f, "datalatest"),
       n = D$W, dist_used = .npz_get(f, "dist1_boot"))
}
