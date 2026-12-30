########################################
# Download the OpenML-CTR23 regression datasets with n <= 10,000 and write
# them as numeric CSVs for run_openml.R.
#
# OpenML-CTR23 (Fischer, Feurer and Bischl 2023): OpenML study 353,
# https://www.openml.org/search?type=study&study_type=task&id=353
#
# Per dataset: the ARFF file is downloaded from OpenML; the default target
# becomes y, row-id and ignore attributes are dropped, and categorical features
# are one-hot encoded with the first level as reference (missing categories
# get their own level). Missing numeric values stay NA; run_openml.R imputes them
# with D_train means.
#
# Usage, from the repository root:  Rscript openml/get_data.R
# Output: data/ctr23/dataset_<id>.csv, data/ctr23/datasets.csv,
#         and the raw files in data/ctr23/raw/
########################################

library(jsonlite)
library(foreign)
library(data.table)

out_dir <- "data/ctr23"
raw_dir <- file.path(out_dir, "raw")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

ids <- c(44962, 44967, 44960, 44994, 44970, 44959, 44965, 44966, 44987, 41021,
         44957, 44972, 44958, 45402, 44956, 44971, 44978, 44980, 44981, 44973)

info <- rbindlist(lapply(ids, function(id) {
  d <- fromJSON(sprintf("https://www.openml.org/api/v1/json/data/%d", id))$data_set_description
  f <- file.path(raw_dir, sprintf("%d.arff", id))
  if (!file.exists(f)) download.file(d$url, f, mode = "wb", quiet = TRUE)
  # foreign::read.arff does not know the ARFF type INTEGER, which means NUMERIC
  lines <- readLines(f)
  att <- grepl("^\\s*@attribute", lines, ignore.case = TRUE)
  lines[att] <- sub("\\s+integer\\s*$", " numeric", lines[att], ignore.case = TRUE)
  df <- read.arff(textConnection(lines))

  target <- d$default_target_attribute
  drop   <- c(target, unlist(d$row_id_attribute), unlist(d$ignore_attribute))
  y  <- as.numeric(df[[target]])
  Xd <- df[setdiff(names(df), drop)]

  categorical <- vapply(Xd, function(v) is.factor(v) || is.character(v), logical(1))
  for (j in which(categorical)) Xd[[j]] <- addNA(factor(Xd[[j]]), ifany = TRUE)
  X <- model.matrix(~ ., model.frame(~ ., Xd, na.action = na.pass))[, -1, drop = FALSE]

  keep <- !is.na(y)
  fwrite(data.table(X[keep, , drop = FALSE], y = y[keep]),
         file.path(out_dir, sprintf("dataset_%d.csv", id)))
  cat(sprintf("%6d %-32s n = %5d  p = %3d (%d categorical)\n",
              id, d$name, sum(keep), ncol(X), sum(categorical)))

  data.table(id = id, name = d$name, version = as.integer(d$version),
             n = sum(keep), p_raw = ncol(Xd), p = ncol(X),
             n_categorical = sum(categorical), n_missing = sum(is.na(X[keep, ])),
             target = target, licence = d$licence, url = d$url)
}))

setorder(info, n)
fwrite(info, file.path(out_dir, "datasets.csv"))
