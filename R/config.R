########################################
# Settings and packages shared by simulations/03_simulations.R and openml/04_openml.R.
# Run all scripts from the repository root.
########################################

alpha     <- 0.10      # miscoverage; intervals target 90%
num_trees <- 2000      # DRF trees (drfpi default); num.features stays at drf's default of 10

# TabPFN runs through reticulate and must be imported BEFORE the R packages
# that load OpenMP (libomp conflict).
# The paper uses tabpfn 10.3.0 with the v3.5 model (requirements.txt). Python: $TABPFN_PYTHON if
# set, else .venv/bin/python in this repository (see README.md).
run_tabpfn    <- TRUE
tabpfn_python <- Sys.getenv("TABPFN_PYTHON", ".venv/bin/python")
if (!file.exists(path.expand(tabpfn_python)))
  stop("No Python with tabpfn at ", tabpfn_python, "; see README.md or set TABPFN_PYTHON")
Sys.setenv(TABPFN_MODEL_VERSION = Sys.getenv("TABPFN_MODEL_VERSION", "v3.5"))   # read by tabpfn at import
tabpfn_device <- "mps"   # Apple silicon; "cuda" or "cpu" elsewhere

data_dir    <- "data/ctr23"
results_dir <- "results"

if (run_tabpfn) {
  library(reticulate)
  use_python(tabpfn_python, required = TRUE)
  tabpfn_version <- as.character(import("tabpfn")$`__version__`)
  if (package_version(tabpfn_version) < "10.3.0")
    stop("tabpfn ", tabpfn_version, " found; the paper uses 10.3.0 (requirements.txt)")
}

suppressPackageStartupMessages({
  library(data.table)
  library(glmnet)
})
source("R/load_drfpi.R")

# With torch's libomp loaded, multithreaded data.table segfaults
# (gforce in grouped means), so keep data.table single-threaded.
if (run_tabpfn) setDTthreads(1)

dir.create(results_dir, showWarnings = FALSE)
