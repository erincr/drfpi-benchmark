########################################
# OpenML-CTR23 benchmark for the paper (Section 4.2): runs and figures in one script.
#
# Datasets: the OpenML-CTR23 datasets with n <= 10,000 in data/ctr23 (openml/get_data.R), except
#   forest_fires; 50 random splits each, with the same splits, seeds and imputation for every
#   method: D_train 40%, D_cal 40%, D_test 20%; missing feature values imputed
#   with the D_train column means.
# Base models (fit on D_train): lasso (cv.glmnet, lambda.min) and TabPFN (mean).
# Methods, with both base models (CQR has no base model, so it is the same under both):
#   Split            split conformal, |y - f(x)| scores
#   Local            locally weighted split conformal; grf regression forest on |D_train residuals|
#   CQR              conformalized quantile regression; grf quantile forest on D_train
#   TabPFN           TabPFN's quantiles of the D_cal residuals of the base model (not conformal)
#   DRF-PI           DRF-PI (Algorithm 1)
#   DRF-PI+          DRF-PI+ (Algorithm 2, widen only), from the same forest
#   DRF-PI-conf      DRF-PI conformalized as in CQR: DRF on half of D_cal, CQR step on the other half
#   DRF-PI-oob       DRF-PI conformalized as in CQR with out-of-bag scores, no split
#   RLCP             randomly-localized conformal (Hore and Barber 2025), |y - f(x)| scores; Gaussian
#                    kernel on all columns of the same (one-hot encoded, imputed) design matrix, with
#                    zero-variance columns dropped and the rest standardized with the D_cal means/sds;
#                    bandwidth h by the authors' own rule, n_eff(h) = sqrt(n_train) on the D_train covariates
#                    (rlcp_bandwidth and method_rlcp_neff, R/methods.R). Run after every other method, under its own seed
#                    (1000 * id + run + 1000), with R's random-number state restored, so no other number
#                    changes. Infinite intervals count as covering; widths are averaged over finite
#                    intervals (also the median and the Winkler score); `unbounded` is the share of
#                    infinite intervals. h, n_eff and whether the target was reached: in `metrics`.
# These are the method names of every script in the paper (colours and labels: R/palette.R).
# The methods are in R/methods.R, shared with simulations/03_simulations.R and the TCGA notebooks.
# Every forest (DRF and grf) uses 2,000 trees, min.node.size = 5, honest splitting and an 80% subsample per tree.
# Coverage is observed (the truth is unknown): whether each test response is inside its interval.
#
# Usage, from the repository root:
#   Rscript openml/04_openml.R                          50 splits of every dataset
# Results: results/openml_paper_grf.Rdata (metrics, pointwise, settings, session), saved after each
#   dataset. An interrupted run continues: datasets already in the file are skipped.
#   pointwise: one row per dataset, split, base, method and test point, with covered, width and
#   mu = the lasso prediction (both bases), by which openml/make_openml_outputs.R groups test points.
# Figures: openml/make_openml_outputs.R on these results, once per base model:
#   lasso  -> figures/openml_main.pdf, openml_appendix.pdf, ... (the usual names)
#   tabpfn -> the same names ending in _tabpfn
########################################

source("R/config.R")
source("R/methods.R")       # every interval method (Split, Local, CQR, TabPFN, DRF-PI and versions)
suppressPackageStartupMessages(library(grf))

# ---- settings ----
args     <- commandArgs(trailingOnly = TRUE)
n_runs   <- if (length(args) >= 1) as.integer(args[1]) else 50
datasets <- fread(file.path(data_dir, "datasets.csv"))
ids      <- if (length(args) >= 2) as.integer(strsplit(args[2], ",")[[1]]) else datasets$id
stopifnot(all(ids %in% datasets$id))
skip     <- "forest_fires"        # left out of the benchmark
ids      <- ids[!datasets[match(ids, id), name] %in% skip]
props    <- c(tr = 0.4, ca = 0.4, te = 0.2)
forest   <- list(num.trees = 2000, min.node.size = 5, honesty = TRUE,   # every forest: DRF and grf
                 sample.fraction = 0.8, ci.group.size = 1)   # each tree sees 80% of the data (drf/grf default: 50%)
test_run <- n_runs < 20           # a quick check writes to *_test files, so it never overwrites real results
# optional: RUN_TAG (environment variable) is added to every results, runs and figure file name,
# e.g. RUN_TAG=_tabpfn35 for a rerun with another TabPFN, so the saved results are never reused or
# overwritten. Unset, nothing changes.
tag      <- paste0(Sys.getenv("RUN_TAG"), if (test_run) "_test" else "")
out_file <- file.path(results_dir, sprintf("openml_paper_grf%s.Rdata", tag))
stopifnot(run_tabpfn)

# ============================================================
# One split: every method with both base models
# ============================================================
run_split <- function(sets, alpha, rlcp_seed = NULL, context = "") {
  tr <- sets$tr; ca <- sets$ca; te <- sets$te
  n_ca <- nrow(ca$X)
  h    <- sample(n_ca) <= n_ca %/% 2                              # halves of D_cal for DRF-PI-conf
  cqr  <- method_cqr_grf(tr$X, tr$y, ca$X, ca$y, te$X, alpha)     # no base model: same for both

  lasso <- cv.glmnet(tr$X, tr$y)
  mu_l  <- function(X) as.vector(predict(lasso, X, s = "lambda.min"))
  m_tr  <- tabpfn_fit(tr$X, tr$y, tabpfn_device)
  mu_t  <- function(X) tabpfn_mean(m_tr, X)
  bases <- list(
    lasso  = list(tr = mu_l(tr$X), ca = mu_l(ca$X), te = mu_l(te$X)),
    tabpfn = list(tr = mu_t(tr$X), ca = mu_t(ca$X), te = mu_t(te$X)))

  out <- list()
  record <- function(b, nm, r) {
    L <- r$intervals[, 1]; U <- r$intervals[, 2]; w <- U - L
    cov <- covered_of(r, te$y)
    fin <- is.finite(w)
    rl  <- r$rlcp                                                  # RLCP only
    list(
      metrics = data.table(base = b, method = nm, coverage = mean(cov), width = fmean(w),
                           width_median = median(w[fin]), unbounded = mean(!fin),
                           winkler = fmean(w + (2 / alpha) * (pmax(L - te$y, 0) + pmax(te$y - U, 0))),
                           rlcp_h = if (is.null(rl)) NA_real_ else rl$h,
                           rlcp_neff = if (is.null(rl)) NA_real_ else rl$neff,
                           rlcp_reached = if (is.null(rl)) NA else rl$reached,
                           rlcp_d = if (is.null(rl)) NA_integer_ else rl$d,
                           rlcp_beyond_grid = if (is.null(rl)) NA else rl$beyond_grid),
      pointwise = data.table(base = b, method = nm, test_idx = te$idx, covered = as.integer(cov),
                             width = w, mu = bases$lasso$te))      # grouped by the lasso prediction
  }
  for (b in names(bases)) {
    mu <- bases[[b]]
    d  <- method_drf_both(ca$X, ca$y, mu$ca, te$X, mu$te, alpha)
    res <- list(
      "Split"       = method_split(mu$ca, ca$y, mu$te, alpha),
      "Local"       = method_local_grf(tr$X, tr$y, mu$tr, ca$X, ca$y, mu$ca, te$X, mu$te, alpha),
      "CQR"         = cqr,
      "TabPFN"      = method_tabpfn(ca$X, ca$y, mu$ca, te$X, mu$te, alpha, tabpfn_device),
      "DRF-PI"      = d[["DRF-PI"]],
      "DRF-PI+"     = d[["DRF-PI+"]],
      "DRF-PI-conf" = method_drf_conf(ca$X, ca$y, mu$ca, te$X, mu$te, alpha, h),
      "DRF-PI-oob"  = d[["DRF-PI-oob"]])
    for (nm in names(res)) out[[length(out) + 1]] <- record(b, nm, res[[nm]])
  }
  # RLCP last, under its own seed; R's random-number state is restored afterwards
  bw_rl <- if (!is.null(rlcp_seed)) rlcp_bandwidth(tr$X, ca$X, context = context)   # one for both bases
  if (!is.null(rlcp_seed)) for (b in names(bases)) {
    mu <- bases[[b]]
    r  <- method_rlcp_neff(tr$X, ca$X, ca$y, mu$ca, te$X, mu$te, alpha, seed = rlcp_seed, bw = bw_rl)
    out[[length(out) + 1]] <- record(b, "RLCP", r)
  }
  lapply(list(metrics = "metrics", pointwise = "pointwise"),
         function(t) rbindlist(lapply(out, `[[`, t), fill = TRUE))
}

run_dataset <- function(did) {
  d <- fread(file.path(data_dir, sprintf("dataset_%d.csv", did)))
  X <- as.matrix(d[, !"y"]); y <- d$y
  name <- datasets[id == did, name]
  cat("Running:", name, sprintf("(n = %d, p = %d)\n", nrow(X), ncol(X)))
  out <- vector("list", n_runs)
  for (run in seq_len(n_runs)) {
    t0 <- Sys.time()
    set.seed(1000 * did + run)                                   # one fixed split per dataset and run
    perm <- sample(nrow(X))
    part <- cut(seq_along(perm), c(0, cumsum(props)) * length(perm), labels = names(props))
    idx  <- split(perm, part)
    m  <- colMeans(X[idx$tr, , drop = FALSE], na.rm = TRUE)      # impute with D_train column means
    Xi <- X
    for (j in which(colSums(is.na(Xi)) > 0)) Xi[is.na(Xi[, j]), j] <- m[j]
    sets <- lapply(idx, function(i) list(X = Xi[i, , drop = FALSE], y = y[i], idx = i))

    ev <- tryCatch(run_split(sets, alpha, rlcp_seed = 1000 * did + run + 1000,
                             context = sprintf("%s, split %d", name, run)), error = function(e) {   # a failed split is logged and skipped
      cat(sprintf("  Run %d FAILED: %s\n", run, conditionMessage(e))); NULL })
    if (is.null(ev)) next
    for (t in names(ev)) ev[[t]][, `:=`(run = run, dataset = name, dataset_id = did)]
    out[[run]] <- ev
    cat(sprintf("  Run %d done (%.0f s)\n", run, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  out <- Filter(Negate(is.null), out)
  lapply(list(metrics = "metrics", pointwise = "pointwise"),
         function(t) rbindlist(lapply(out, `[[`, t)))
}

# ============================================================
# Run every dataset not yet in the results file
# ============================================================
settings <- list(n_runs = n_runs, ids = ids, props = props, alpha = alpha, forest = forest,
                 tabpfn_version = tryCatch(as.character(reticulate::py_to_r(
                   reticulate::py_get_attr(reticulate::import("tabpfn"), "__version__"))),
                   error = function(e) NA_character_))
session <- sessionInfo()
prev <- NULL
if (file.exists(out_file)) {
  e <- new.env(); load(out_file, envir = e)
  if (identical(e$settings$n_runs, n_runs)) prev <- e
}
done <- if (is.null(prev)) character() else unique(prev$metrics$dataset)
res  <- list()
for (k in ids) {
  nm <- datasets[id == k, name]
  if (nm %in% done) { cat("Skipping (already done):", nm, "\n"); next }
  res[[as.character(k)]] <- run_dataset(k)
  metrics   <- rbindlist(c(list(prev$metrics),   lapply(res, `[[`, "metrics")),   fill = TRUE)
  pointwise <- rbindlist(c(list(prev$pointwise), lapply(res, `[[`, "pointwise")), fill = TRUE)
  save(metrics, pointwise, settings, session, file = out_file)
  cat("  Saved after", nm, "\n")
  print(metrics[dataset == nm, .(coverage = round(mean(coverage), 3), width = round(fmean(width), 3),
                                 pct_infinite = round(100 * mean(unbounded), 2)),
                by = .(base, method)])
}

# ============================================================
# Figures: openml/make_openml_outputs.R once per base model
# ============================================================
extra_layouts <- FALSE   # TRUE: also the TabPFN-base figures (*_tabpfn.pdf) and the figures not in the paper
for (b in if (extra_layouts) c("lasso", "tabpfn") else "lasso") {
  env <- new.env()
  env$extra_layouts <- extra_layouts
  env$results_file <- out_file
  env$fig_base     <- b
  env$out_tag      <- paste0(if (b == "lasso") "" else paste0("_", b), tag)
  source("openml/make_openml_outputs.R", local = env)
}
cat("\nDone!\n")
