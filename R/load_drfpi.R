########################################
# Load drfpi from the snapshot in drfpi/ (path relative to the folder scripts are run from,
# the top of this repository). Set the environment variable DRFPI_PATH to use another copy.
########################################
drfpi_path <- Sys.getenv("DRFPI_PATH", "drfpi")
devtools::load_all(drfpi_path, quiet = TRUE)
