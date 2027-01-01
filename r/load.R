# Run from the r/ folder of jcf-ensemble: source("load.R")
# The members are fitted with https://github.com/rajsubediresearch/quantdiffforecast-r, cloned next to jcf-ensemble.
# For another location set the environment variable QDF_R.
.qdf <- c(Sys.getenv("QDF_R"), "../../quantdiffforecast-r", "../../../repos/quantdiffforecast-r", "../../../work/quantdiffforecast-r")
.qdf <- .qdf[nzchar(.qdf) & file.exists(file.path(.qdf, "load.R"))]
if (!length(.qdf)) stop("quantdiffforecast-r was not found. Clone it next to jcf-ensemble or set QDF_R=/path/to/quantdiffforecast-r")
source(file.path(.qdf[1], "load.R"))
for (f in c("datasets", "members", "score", "ensembles", "persistence", "summarize", "simulation")) source(file.path("R", paste0(f, ".R")))
rm(f, .qdf)
