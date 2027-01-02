########################################
# Simulations for the paper (Section 4.1): runs and figures in one script.
#
# Designs:  Two-Group, Heteroscedastic, Nonlinear (R/sims.R); p = 10.
# Sizes:    n training, n calibration and n_test test points per run; 50 runs.
# Base models (fit on D_train): lasso (cv.glmnet, lambda.min) and TabPFN (mean).
# Methods, each with both base models (CQR has no base model, so it is the same under both):
#   Split         split conformal, |y - f(x)| scores
#   Local         locally weighted split conformal; scale model: grf regression forest on the
#                 |D_train residuals| of the base model (in-sample, for both base models)
#   CQR           conformalized quantile regression; grf quantile forest on (X, y) of D_train
#   TabPFN        TabPFN's quantiles of the D_cal residuals (not conformal)
#   DRF-PI        key of the initial interval: drf_pi on the D_cal residuals (Step 1 only);
#                 shown as "Initial interval"
#   DRF-PI+       key of DRF-PI as the paper defines it: the same forest, locally recalibrated,
#                 widen only (Steps 1 and 2); shown as "DRF-PI"
#   DRF-PI-conf   DRF-PI conformalized as in CQR instead of recalibrated: D_cal is split in
#                 half; the DRF is fit on one half and the CQR step uses the other half.
#   DRF-PI-oob    DRF-PI conformalized as in CQR with out-of-bag scores: no split; the forest is
#                 the DRF-PI+ one, and each calibration point is scored with its out-of-bag interval.
#   DRF-PI-conf2  DRF-PI conformalized as in CQR with n extra points: the forest is the DRF-PI+ one
#                 (all of D_cal), and the CQR step uses a separate, fresh set of n points.
#   RLCP          randomly-localized conformal (Hore and Barber 2025), |y - f(x)| scores; Gaussian
#                 kernel on all covariates, standardized with the D_cal means/sds; bandwidth h chosen by
#                 the authors' own rule, n_eff(h) = sqrt(n_train) on the D_train covariates (rlcp_bandwidth and
#                 method_rlcp_neff, R/methods.R). Run after every other method, under its own seed
#                 (1000 + run), with R's random-number state restored, so no other number changes.
#                 Its intervals can be infinite: widths are averaged over finite intervals, infinite
#                 intervals count as covering, and `unbounded` is their share.
# All forests (DRF and grf) use 2,000 trees, min.node.size = 5, honest splitting and a subsample
# of 80% of the data per tree (sample.fraction = 0.8, with ci.group.size = 1; the default is 50%).
# Coverage is exact: P(lo <= Y <= hi | X = x) from the known data-generating process.
#
# Usage, from the repository root:
#   Rscript simulations/03_simulations.R            50 runs, n = 300, 5,000 test points
#   Rscript simulations/03_simulations.R 2 300 500  quick check (writes *_test files only)
#   Rscript simulations/03_simulations.R figures    figures only, from the runs saved so far
#                                                   (works while a run is still going)
#
# Needs: 
# R/config.R 
# R/sims.R, 
# R/methods.R
########################################

source("R/config.R")
source("R/sims.R")
source("R/methods.R")       # every interval method (Split, Local, CQR, TabPFN, DRF-PI and versions)
source("R/palette.R")       # method names, colours and labels shared by every figure

# The paper has one method, DRF-PI. The results files and this script still use the old keys:
#   "DRF-PI"         the initial interval (Step 1 only)
#   "DRF-PI+"        DRF-PI as the paper defines it (Steps 1 and 2)
#   "DRF-PI-conf"    the initial interval, conformalized: DRF on half of D_cal, CQR step on the other half
#   "DRF-PI-oob"     the initial interval, conformalized with out-of-bag scores
#   "DRF-PI-conf2"   the initial interval, conformalized on n extra points
# The keys are never shown. The names shown in every figure of this script are set here.
# Once method_label() in R/palette.R returns these names itself, this block can be deleted.
shown_as <- c("DRF-PI"       = "Initial interval",
              "DRF-PI+"      = "DRF-PI",
              "DRF-PI-conf"  = "Initial, conformalized (half split)",
              "DRF-PI-oob"   = "Initial, conformalized (out-of-bag)",
              "DRF-PI-conf2" = "Initial, conformalized (n extra points)")
method_label_shared <- method_label
method_label <- function(x, ...) {
  key <- as.character(x)
  out <- as.character(method_label_shared(x, ...))
  hit <- key %in% names(shown_as)
  out[hit] <- unname(shown_as[key[hit]])
  out
}

require(ggplot2)

# ---- settings ----
args    <- commandArgs(trailingOnly = TRUE)
figures_only <- length(args) >= 1 && args[1] == "figures"   # draw from the runs saved so far
if (figures_only) args <- args[-1]
# "rlcp": recompute only RLCP in the saved runs (rlcp_update, below), then save and draw as usual
rlcp_only <- length(args) >= 1 && args[1] == "rlcp"
if (rlcp_only) args <- args[-1]
n_runs  <- if (length(args) >= 1) as.integer(args[1]) else 50
n       <- if (length(args) >= 2) as.integer(args[2]) else 300
n_test  <- if (length(args) >= 3) as.integer(args[3]) else 5000
p_dim   <- 10
designs <- c("Two-Group", "Heteroscedastic", "Nonlinear")
forest  <- list(num.trees = 2000, min.node.size = 5, honesty = TRUE,   # every forest: DRF and grf
                sample.fraction = 0.8, ci.group.size = 1)   # each tree sees 80% of the data (drf/grf default: 50%)
rerun   <- FALSE        # TRUE: recompute even if the results file exists
test_run <- n_runs < 50 # a quick check writes to *_test files, so it never overwrites real results
stopifnot(run_tabpfn)

# optional: RUN_TAG (environment variable) is added to every results, runs and figure file name,
# e.g. RUN_TAG=_tabpfn35 for a rerun with another TabPFN, so the saved results are never reused or
# overwritten. Unset, nothing changes.
tag      <- paste0(Sys.getenv("RUN_TAG"), if (test_run) "_test" else "")
out_file <- file.path(results_dir, sprintf("sim_paper_grf_n%d%s.Rdata", n, tag))
runs_dir <- file.path(results_dir, sprintf("sim_paper_grf_n%d%s_runs", n, tag))   # one file per run
dir.create(runs_dir, showWarnings = FALSE)
run_file <- function(sim_name, run) file.path(runs_dir, sprintf("%s_run%02d.rds", gsub("[^A-Za-z]", "", sim_name), run))

# ============================================================
# Truth (exact conditional coverage)
# ============================================================
truth <- list(
  "Two-Group"       = function(X) list(m = ifelse(X[, 1] <= 1, rowSums(X[, 1:5]), rowSums(X[, 6:10])), s = 0.5),
  "Heteroscedastic" = function(X) list(m = 2 * X[, 1] + X[, 2]^2, s = 0.5 + abs(X[, 1])),
  "Nonlinear"       = function(X) list(m = sin(2 * X[, 1]) + X[, 2]^2 + X[, 1] * X[, 2], s = 0.5))
cond_cov <- function(sim_name, X, lo, hi) {
  lo[is.na(lo)] <- -Inf; hi[is.na(hi)] <- Inf
  t <- truth[[sim_name]](X)
  pnorm((hi - t$m) / t$s) - pnorm((lo - t$m) / t$s)
}
check_truth <- function(sim_name, te) {         # the truth above must match R/sims.R
  q   <- quantile(te$y, c(0.1, 0.9))
  emp <- mean(te$y >= q[1] & te$y <= q[2])
  cc  <- mean(cond_cov(sim_name, te$X, rep(q[1], length(te$y)), rep(q[2], length(te$y))))
  if (abs(emp - cc) > 4 * sqrt(0.16 / length(te$y)))
    stop(sprintf("%s: truth does not match R/sims.R (empirical %.3f, exact %.3f)", sim_name, emp, cc))
}

evaluate <- function(res, sim_name, te, alpha) {
  out <- lapply(names(res), function(lab) {
    r  <- res[[lab]]
    L  <- r$intervals[, 1]; U <- r$intervals[, 2]; w <- U - L
    cc <- cond_cov(sim_name, te$X, L, U)
    rl <- r$rlcp                                   # RLCP only: bandwidth and n_eff
    list(metrics = data.table(label = lab, coverage = mean(cc), observed = mean(covered_of(r, te$y)),
                              cc_mae = mean(abs(cc - (1 - alpha))), cc_q10 = unname(quantile(cc, 0.1)),
                              width = fmean(w), unbounded = mean(!is.finite(w)),
                              rlcp_h = if (is.null(rl)) NA_real_ else rl$h,
                              rlcp_neff = if (is.null(rl)) NA_real_ else rl$neff,
                              rlcp_reached = if (is.null(rl)) NA else rl$reached,
                              rlcp_beyond_grid = if (is.null(rl)) NA else rl$beyond_grid),
         pointwise = data.table(label = lab, cond_cov = cc, width = w,
                                X1 = te$X[, 1], X2 = te$X[, 2]))
  })
  lapply(list(metrics = "metrics", pointwise = "pointwise"),
         function(t) rbindlist(lapply(out, `[[`, t)))
}

# ============================================================
# One design: n_runs runs
# ============================================================
sim_list <- list("Two-Group" = sim_two_group, "Heteroscedastic" = sim_heteroscedastic,
                 "Nonlinear" = sim_nonlinear)

# Recompute RLCP only, in a saved run: rebuild the run's data and both base models exactly as run_design
# does (the same random draws, in the same order, without fitting the forests), check them against the
# saved run, and replace its RLCP rows. The lasso must give the saved Split width exactly; TabPFN on the
# Apple GPU is reproducible only to about 1e-9, so its difference is printed.
rlcp_update <- function(sim_name, run, rf) {
  sim_fun <- sim_list[[sim_name]]
  old <- readRDS(rf)
  set.seed(run)
  tr <- sim_fun(n = n, p = p_dim); ca <- sim_fun(n = n, p = p_dim)
  as <- sim_fun(n = n, p = p_dim); te <- sim_fun(n = n_test, p = p_dim)
  invisible(sample(n))                               # halves of D_cal for DRF-PI-conf
  invisible(runif(1, 0, .Machine$integer.max))       # CQR: grf's default seed argument
  lasso <- cv.glmnet(tr$X, tr$y)
  mu_l  <- function(X) as.vector(predict(lasso, X, s = "lambda.min"))
  m_tr  <- tabpfn_fit(tr$X, tr$y, tabpfn_device)
  mu_t  <- function(X) tabpfn_mean(m_tr, X)
  bases <- list(lasso  = list(ca = mu_l(ca$X), te = mu_l(te$X)),
                tabpfn = list(ca = mu_t(ca$X), te = mu_t(te$X)))
  d_split <- sapply(names(bases), function(b) {
    w_new <- 2 * conf_q(abs(ca$y - bases[[b]]$ca), alpha)
    w_old <- old$metrics[method == "Split" & base == b, width]
    abs(w_new - w_old)
  })
  if (d_split[["lasso"]] != 0 || !identical(old$pointwise[method == "Split" & base == "lasso", X1], te$X[, 1]))
    stop(sprintf("%s run %d: the rebuilt data or lasso differ from the saved run", sim_name, run))
  bw_rl <- rlcp_bandwidth(tr$X, ca$X, context = sprintf("%s, run %d", sim_name, run))
  res <- list()
  for (b in names(bases))
    res[[paste0("RLCP|", b)]] <- method_rlcp_neff(tr$X, ca$X, ca$y, bases[[b]]$ca, te$X, bases[[b]]$te, alpha,
                                                  seed = 1000 + run, bw = bw_rl)
  ev <- evaluate(res, sim_name, te, alpha)
  for (t in names(ev)) {
    ev[[t]][, `:=`(method = sub("\\|.*$", "", label), base = sub("^.*\\|", "", label))]
    ev[[t]][, label := NULL]
    ev[[t]][, `:=`(run = run, simulation = sim_name, n = n)]
    ev[[t]] <- rbindlist(list(old[[t]][method != "RLCP"], ev[[t]]), fill = TRUE)
  }
  rm(m_tr, mu_t); invisible(gc())
  reticulate::import("gc")$collect()
  if (tabpfn_device == "mps") reticulate::import("torch")$mps$empty_cache()
  list(ev = ev, d_tabpfn = d_split[["tabpfn"]], h = bw_rl$h)
}

run_design <- function(sim_name) {
  sim_fun <- sim_list[[sim_name]]
  cat("Running:", sim_name, "n =", n, "n_test =", n_test, if (rlcp_only) "(RLCP only)", "\n")
  out <- vector("list", n_runs)
  for (run in seq_len(n_runs)) {
    rf <- run_file(sim_name, run)
    if (rlcp_only) {
      if (!file.exists(rf)) stop("RLCP only: no saved run ", rf)
      t0 <- Sys.time()
      u <- rlcp_update(sim_name, run, rf)
      out[[run]] <- u$ev
      saveRDS(u$ev, rf)
      cat(sprintf("  Run %d: RLCP replaced (%.0f s); h = %.3f; lasso rebuilt exactly; TabPFN Split width differs by %.1e\n",
                  run, as.numeric(difftime(Sys.time(), t0, units = "secs")), u$h, u$d_tabpfn))
      next
    }
    if (file.exists(rf) && !rerun) { out[[run]] <- readRDS(rf); next }   # finished earlier
    t0 <- Sys.time()
    set.seed(run)
    # `as` (n fresh points) is the extra set for DRF-PI-conf2
    tr <- sim_fun(n = n, p = p_dim); ca <- sim_fun(n = n, p = p_dim)
    as <- sim_fun(n = n, p = p_dim); te <- sim_fun(n = n_test, p = p_dim)
    if (run == 1) check_truth(sim_name, te)
    h <- sample(n) <= n %/% 2                       # halves of D_cal for DRF-PI-conf
    
    cqr <- method_cqr_grf(tr$X, tr$y, ca$X, ca$y, te$X, alpha)   # no base model: same for both
    
    # base models: predictions on D_train (for Local), D_cal and D_test
    lasso <- cv.glmnet(tr$X, tr$y)
    mu_l  <- function(X) as.vector(predict(lasso, X, s = "lambda.min"))
    m_tr  <- tabpfn_fit(tr$X, tr$y, tabpfn_device)
    mu_t  <- function(X) tabpfn_mean(m_tr, X)
    bases <- list(
      lasso  = list(tr = mu_l(tr$X), ca = mu_l(ca$X), te = mu_l(te$X), x = mu_l(as$X)),
      tabpfn = list(tr = mu_t(tr$X), ca = mu_t(ca$X), te = mu_t(te$X), x = mu_t(as$X)))
    
    res <- list()
    for (b in names(bases)) {
      mu <- bases[[b]]
      d  <- method_drf_both(ca$X, ca$y, mu$ca, te$X, mu$te, alpha)
      res[[paste0("Split|", b)]]        <- method_split(mu$ca, ca$y, mu$te, alpha)
      res[[paste0("Local|", b)]]        <- method_local_grf(tr$X, tr$y, mu$tr, ca$X, ca$y, mu$ca,
                                                            te$X, mu$te, alpha)
      res[[paste0("CQR|", b)]]          <- cqr
      res[[paste0("TabPFN|", b)]]       <- method_tabpfn(ca$X, ca$y, mu$ca, te$X, mu$te, alpha,
                                                         tabpfn_device)
      res[[paste0("DRF-PI|", b)]]       <- d[["DRF-PI"]]
      res[[paste0("DRF-PI+|", b)]]      <- d[["DRF-PI+"]]
      res[[paste0("DRF-PI-oob|", b)]]   <- d[["DRF-PI-oob"]]
      # n extra points for the CQR step: `as`, a fresh draw of n points that nothing else uses
      res[[paste0("DRF-PI-conf2|", b)]] <- method_drf_conf_extra(d$fit, as$X, as$y, mu$x, alpha)
      res[[paste0("DRF-PI-conf|", b)]]  <- method_drf_conf(ca$X, ca$y, mu$ca, te$X, mu$te, alpha, h)
    }
    # RLCP last, under its own seed; R's random-number state is restored afterwards.
    # The bandwidth depends only on the covariates: one for both base models.
    bw_rl <- rlcp_bandwidth(tr$X, ca$X, context = sprintf("%s, run %d", sim_name, run))
    for (b in names(bases)) {
      mu <- bases[[b]]
      res[[paste0("RLCP|", b)]] <- method_rlcp_neff(tr$X, ca$X, ca$y, mu$ca, te$X, mu$te, alpha,
                                                    seed = 1000 + run, bw = bw_rl)
    }
    
    ev <- evaluate(res, sim_name, te, alpha)
    for (t in names(ev)) {
      ev[[t]][, `:=`(method = sub("\\|.*$", "", label), base = sub("^.*\\|", "", label))]
      ev[[t]][, label := NULL]
      ev[[t]][, `:=`(run = run, simulation = sim_name, n = n)]
    }
    out[[run]] <- ev
    saveRDS(ev, rf)                                  # saved now, so figures can be drawn early
    cat(sprintf("  Run %d done (%.0f s)\n", run, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  m <- rbindlist(lapply(out, `[[`, "metrics"), fill = TRUE)
  print(m[, .(coverage = round(mean(coverage), 3), cc_q10 = round(mean(cc_q10), 3),
              width = round(fmean(width), 2), pct_infinite = round(100 * mean(unbounded), 2)),
          by = .(base, method)])
  lapply(list(metrics = "metrics", pointwise = "pointwise"),
         function(t) rbindlist(lapply(out, `[[`, t), fill = TRUE))
}

# ============================================================
# Run (or reuse the saved results)
# ============================================================
settings <- list(n = n, n_runs = n_runs, n_test = n_test, p = p_dim, alpha = alpha,
                 forest = forest, designs = designs,
                 tabpfn_version = tryCatch(as.character(reticulate::py_to_r(
                   reticulate::py_get_attr(reticulate::import("tabpfn"), "__version__"))),
                   error = function(e) NA_character_))
have <- file.exists(out_file) && !rerun && !rlcp_only &&
  all(designs %in% local({ e <- new.env(); load(out_file, envir = e); unique(e$results_sim$simulation) }))
if (figures_only) {
  cat("Figures only, from the runs saved so far\n")
} else if (have) {
  cat("Using the saved results in", out_file, "(set rerun <- TRUE to recompute)\n")
} else {
  session <- sessionInfo()
  sims <- list()
  for (nm in designs) {
    sims[[nm]]  <- run_design(nm)
    results_sim <- rbindlist(lapply(sims, `[[`, "metrics"), fill = TRUE)
    pointwise   <- rbindlist(lapply(sims, `[[`, "pointwise"), fill = TRUE)
  }
  save(results_sim, pointwise, settings, session, file = out_file)
  cat("Saved all runs to", out_file, "\n")
  rm(sims, results_sim, pointwise); invisible(gc())
}

# ============================================================
# Figures, from out_file
# ============================================================
# ---- settings ----
variant  <- ""
p_dim    <- 10
mtry_arg <- "default"
main_n   <- n             # size used for the figures (the n of the runs above)
main_base    <- "lasso"           # base model used for the main figure and table
target       <- 0.90
under_cut    <- 0.85
main_designs <- c("Two-Group", "Heteroscedastic", "Nonlinear")
openml_methods <- c("Local", "CQR", "TabPFN", "RLCP", "DRF-PI+")   # the lines of the figure (as in the OpenML figures)
# Second figure: why recalibrate locally instead of conformalizing? The initial interval, DRF-PI and
# the conformalized versions of the initial interval (half split, out-of-bag, n extra points).
conf_methods <- c("DRF-PI", "DRF-PI-conf", "DRF-PI-oob", "DRF-PI-conf2", "DRF-PI+")
conf_pal <- method_cols      # R/palette.R
conf_lab <- method_label
fig_bases    <- c("lasso", "tabpfn")
# CQR as published (CQR-resid goes to the appendix).
main_methods <- c("Split", "Local", "CQR", "DRF-PI", "DRF-PI+")
# The same with TabPFN on the residuals, for its own figure: the DRF-PI pipeline with TabPFN in place
# of the forest (TabPFN fitted to the calibration residuals of the base model, no conformal step).
# "TabPFN-y" would be TabPFN fitted to Y itself on all training and calibration points.
resid_methods <- c("Split", "Local", "CQR", "TabPFN", "RLCP", "DRF-PI", "DRF-PI+")
latent_design <- "Latent Gradient"   # its subgroup is a latent z; z < 0 is the minority quarter
z_breaks  <- seq(-1, 1, by = 0.2)   # bins of z, used when the results file saved z
bin_fun   <- list("Heteroscedastic" = function(X1, X2) abs(X1),
                  "Nonlinear"       = function(X1, X2) sin(2 * X1) + X2^2 + X1 * X2,
                  "Latent Gradient" = function(X1, X2) X1 + X2)   # all the features say about z
bin_lab   <- c("Two-Group" = "X1", "Heteroscedastic" = "|X1|", "Nonlinear" = "m(x)",   # m(x): the true regression function (caption)
               "Latent Gradient" = "X1 + X2")
bin_xlab  <- "Mean within bin"   
x1_breaks <- c(-Inf, qnorm(seq(0.1, 0.8, 0.1)), 1, 1.5, Inf)
set.seed(1)                                   # fixed deciles of each bin_fun under X1, X2 ~ N(0, 1)
zz <- matrix(rnorm(2e6), ncol = 2)
# (the latent design's features are not standard normal; its deciles are taken from results files)
bin_breaks <- lapply(bin_fun[setdiff(names(bin_fun), latent_design)],
                     function(f) c(-Inf, quantile(f(zz[, 1], zz[, 2]), seq(0.1, 0.9, 0.1)), Inf))
rm(zz)

results_dir <- "results"
# runs with another p or another number of features per split get their own folders
p_tag       <- paste0(if (p_dim == 10) "" else paste0("_p", p_dim),
                      if (mtry_arg == "default") "" else paste0("_mtry", mtry_arg))
fig_dir     <- paste0("figures", p_tag)
tab_dir     <- paste0("tables", p_tag)
dir.create(fig_dir, showWarnings = FALSE)
dir.create(tab_dir, showWarnings = FALSE)

sem <- function(x) sd(x) / sqrt(length(x))

# ============================================================
# Read the results file for main_n; keep only what the figure draws, as binned summaries per run
# ============================================================
# the combined file if the runs are complete, otherwise the runs saved so far
if (file.exists(out_file) && !figures_only) {
  f <- out_file
  e <- new.env(); load(f, envir = e)
  pw <- as.data.table(e$pointwise); rm(e)
} else {
  rfs <- list.files(runs_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rfs)) stop("No runs saved yet in ", runs_dir)
  f  <- sprintf("%s (%d runs saved so far)", runs_dir, length(rfs))
  pw <- rbindlist(lapply(rfs, function(x) readRDS(x)$pointwise))
}
main_designs <- intersect(main_designs, unique(pw$simulation))   # designs with results so far
# only the rows and columns the figure needs: this is most of the saving
pw <- pw[method %in% c(openml_methods, conf_methods) & base %in% fig_bases & simulation %in% main_designs,
         .(simulation, base, method, run, X1, X2 = if ("X2" %in% names(pw)) X2 else X1, cond_cov, width)]

z <- 2 * qnorm(1 - (1 - target) / 2)               # width of the true conditional interval (Gaussian designs)
pw[, oracle_w := fcase(simulation == "Heteroscedastic", z * (0.5 + abs(X1)),
                       simulation %in% c("Two-Group", "Nonlinear"), z * 0.5,
                       default = NA_real_)]
pw[, w_fin := fifelse(is.finite(width), width, NA_real_)]   # finite widths only; plain columns keep the averages fast
pw[, `:=`(x = X1, bin = cut(X1, x1_breaks, labels = FALSE))]
for (d in intersect(names(bin_fun), main_designs)) {
  pw[simulation == d, x := bin_fun[[d]](X1, X2)]
  pw[simulation == d, bin := cut(x, bin_breaks[[d]], labels = FALSE)]
}
bins <- pw[!is.na(bin), .(cov = mean(cond_cov), width = mean(w_fin, na.rm = TRUE),
                          mid = mean(x), oracle = mean(oracle_w)),
           by = .(simulation, base, method, run, bin)]
bins[, `:=`(n = main_n, by_z = FALSE)]
# mean width of each run, for the box plots of how much the conformal step widens or narrows
wid_run <- pw[method %in% conf_methods, .(width = mean(w_fin, na.rm = TRUE)),
              by = .(simulation, base, method, run)]
# test points where RLCP's interval is infinite (for the rug in the width rows), pooled over runs
inf_pts <- pw[method == "RLCP" & !is.finite(width), .(simulation, base, x)]
# percentage of test points in each bin where RLCP's interval is infinite, pooled over runs
inf_bins <- pw[method == "RLCP" & !is.na(bin), .(pinf = 100 * mean(!is.finite(width))), by = .(simulation, base, bin)]
rm(pw)
message(sprintf("Read %s: %d runs", f, max(bins$run)))

# ============================================================
# Figures
# ============================================================
# Styling follows the motivating figure (motivating_example_width.pdf): same font, theme, line
# and point sizes, figure width, and the same colours for the methods the two figures share.

# one sans font via showtext (needs internet the first time); set to NULL for the default font
body_font <- "Source Sans 3"
fam_body  <- "sans"
if (!is.null(body_font)) {
  font_ok <- tryCatch({ sysfonts::font_add_google(body_font, "body"); TRUE },
                      error = function(e) {
                        message("Could not load ", body_font, " (", conditionMessage(e), "); using the default font.")
                        FALSE
                      })
  if (font_ok) {                 # note: showtext_auto() stays on for the R session
    showtext::showtext_auto()
    showtext::showtext_opts(dpi = 300)
    fam_body <- "body"
  }
}
ink   <- "#2B2B2B"
fig_w <- 8                       # figure width in inches (the motivating figure is 8 wide)
base_pt <- 11.5                  # text size in points; every label scales with it (the motivating figure uses 9)
fig_h_binned <- 4.6              # height in inches of a coverage / width figure for one base model
fig_h_bases  <- 5.0#6.6              # height in inches of the figure with two base models (four rows)
width_from_zero <- FALSE         # TRUE starts the width axis at 0, as in the motivating figure
width_bg <- "#F7F4EC"            # background tint of the width rows, to tell them from the coverage rows;
# NA for none. Not grey: grey already marks the minority region.
show_caption <- TRUE             # print the explanatory line inside those figures; FALSE once LaTeX captions replace it
baseline_alpha <- 0.7            # opacity of the non-DRF methods in the line figures; 1 = fully opaque
is_drf    <- function(m) grepl("^DRF", as.character(m))
key_alpha <- function(m) ifelse(is_drf(levels(droplevels(m))), 1, baseline_alpha)   # same opacity in the legend

# Colours and labels of the methods: R/palette.R, shared by every figure in the paper.
# bases_figure() warns if two methods in one figure share a colour.
openml_pal <- method_cols
openml_lab <- method_label
openml_focus <- "DRF-PI+"; focus_lw <- lw_focus; other_lw <- lw_other   # line widths: R/palette.R
# coverage rows with a broken y-axis, as in the OpenML main figure: above axis_break the scale is as
# usual, below it it is squeezed (a step of 0.10 takes the room of 0.10 * squeeze) and the part below is
# tinted. mark: open circles on groups whose coverage is clearly below the target (the whole interval
# of +/- 1.96 standard errors over runs lies under it).
axis_break <- 0.80
squeeze    <- 0.10
broken_trans <- function(at, by) scales::trans_new(
  "broken",
  transform = function(y) ifelse(y >= at, y, at - (at - y) * by),
  inverse   = function(z) ifelse(z >= at, z, at - (at - z) / by))
# Tick marks of a coverage axis broken at `at`: every 0.05 from the break up to 1, plus the bottom
# of the axis (floor_y) only if its label has room, i.e. after squeezing it lands at least
# `min_gap` of a regular tick step below the break. Otherwise the two labels print on top of each other.
cov_breaks <- function(floor_y, at, by = squeeze, step = 0.05, min_gap = 0.6) {
  reg <- seq(at, 1, by = step)
  if ((at - floor_y) * by >= min_gap * step) c(floor_y, reg) else reg
}
break_tint <- "grey93"          # below the break, as in the OpenML figures (note: the minority region is also grey93)

theme_paper <- theme_minimal(base_size = base_pt, base_family = fam_body) +
  theme(text            = element_text(colour = ink),
        axis.text       = element_text(colour = "grey30"),
        panel.grid      = element_blank(),     # the motivating figure's shading covers its gridlines
        panel.border    = element_rect(colour = "grey55", fill = NA, linewidth = 0.4),
        plot.background = element_rect(fill = "white", colour = NA),
        strip.text.x    = element_text(face = "bold", size = base_pt + 1, hjust = 0, colour = ink,
                                       margin = margin(t = 2, b = 6)),   # column headers, like its panel titles
        strip.text.y    = element_text(size = base_pt, colour = ink),          # row labels, like its axis titles
        strip.placement = "outside",
        plot.caption    = element_text(colour = "grey30"),
        plot.margin     = margin(8, 10, 8, 8),
        legend.position = "bottom",
        legend.key.width = unit(24, "pt"),     # wide enough to show a dashed key
        legend.title    = element_blank())
target_lab <- sprintf("%d%%", round(100 * target))

# ---- Figure: conditional coverage and width across the feature space ----
# Four rows, stacked with patchwork like the OpenML main figure: for each base model a coverage row over
# a width row, each with its title at the top left; the design names head the first row only. Rows of the
# same measure share their y-range across the two base models.
if (!requireNamespace("patchwork", quietly = TRUE)) stop("This figure needs the patchwork package.")
suppressPackageStartupMessages(library(patchwork))
base_names <- c(lasso = "Lasso base", tabpfn = "TabPFN base")
rug_infinite <- FALSE            # width rows: rug of the test points where RLCP's interval is infinite
inf_strip    <- TRUE             # bottom row: % of RLCP intervals that are infinite, per bin
rug_alpha    <- 0.08
block_gap  <- 0.12               # space between the base-model pairs, relative to a row height of 1

bases_figure <- function(file, methods = openml_methods, n_fig = main_n, base_fig = fig_bases,
                         designs = main_designs, height = fig_h_bases, brk = axis_break, mark = TRUE,
                         pal = openml_pal, lab = openml_lab, focus = openml_focus) {
  b <- bins[n == n_fig & base %in% base_fig & simulation %in% designs & method %in% methods]
  if (nrow(b) == 0) stop("No results for n = ", n_fig)
  absent <- setdiff(methods, unique(b$method))
  if (length(absent)) message("Left out (not in the results): ", paste(absent, collapse = ", "))
  methods <- intersect(methods, unique(b$method))
  if (anyDuplicated(pal[methods]))
    warning("two methods share a colour; give them distinct entries in `pal`.", call. = FALSE)
  b <- b[, .(mid = mean(mid), cov = mean(cov), cov_se = sem(cov),
             width = mean(width), width_se = sem(width), oracle = mean(oracle)),
         by = .(base, simulation, method, bin)]
  b[, below := !is.na(cov_se) & cov + 1.96 * cov_se < target]   # coverage clearly below the target
  long <- rbind(b[, .(base, simulation, method, mid, meas = "cov",   value = cov,   se = cov_se,   below)],
                b[, .(base, simulation, method, mid, meas = "width", value = width, se = width_se, below)])
  long[, `:=`(simulation = factor(simulation, levels = designs), method = factor(method, levels = methods))]
  long[, `:=`(drf = is_drf(method), foc = method %in% focus)]
  setorder(long, method)                                      # the focus method is last, drawn on top
  orc <- b[!is.na(oracle), .(value = mean(oracle), mid = mean(mid)), by = .(base, simulation, bin)]
  orc[, simulation := factor(simulation, levels = designs)]
  # y-range of each measure over every base shown (curves and bands)
  lim <- long[, .(y = range(c(value, value - 1.96 * se, value + 1.96 * se), na.rm = TRUE)), by = meas]
  # broken y-axis of the coverage rows, only if some coverage lies below the break
  low <- lim[meas == "cov", min(y)]
  if (!is.null(brk) && low >= brk) brk <- NULL
  floor_y <- floor(low * 10) / 10
  strip <- setNames(sprintf("%s\nby %s", designs, ifelse(is.na(bin_lab[designs]), "X1", bin_lab[designs])), designs)
  s1 <- if ("Two-Group" %in% designs) data.table(simulation = factor("Two-Group", levels = designs), at = 1)
  # rug of the test points with an infinite RLCP interval; points beyond the outermost bin means are
  # drawn at the panel edge (they are mostly in the tails)
  rug <- NULL
  if (rug_infinite && "RLCP" %in% methods && exists("inf_pts") && nrow(inf_pts)) {
    rng <- b[, .(lo = min(mid), hi = max(mid)), by = simulation]
    rug <- merge(inf_pts[simulation %in% designs], rng, by = "simulation")
    rug[, `:=`(x = pmin(pmax(x, lo), hi), simulation = factor(simulation, levels = designs))]
  }
  lw_vals <- c("TRUE" = focus_lw, "FALSE" = other_lw)
  key_lw  <- ifelse(levels(droplevels(long$method)) %in% focus, focus_lw, other_lw)
  # one x-range per design, used in every row, so the panels of a column share their x-axis
  xr    <- long[, .(lo = min(mid), hi = max(mid)), by = simulation]
  x_lim <- function(des) c(xr[simulation == des, lo], xr[simulation == des, hi])
  cov_lim <- lim[meas == "cov", y]
  by_lab  <- setNames(ifelse(is.na(bin_lab[designs]), "X1", bin_lab[designs]), designs)
  
  # One panel (base model bb, measure "cov" or "width", design des) per plot, as in the OpenML figures:
  # patchwork then lines up the panels of each column.
  panel_plot <- function(bb, meas, des, first_col, xlab = NULL) {
    meas_ <- meas
    d <- long[base == bb & get('meas') == meas_ & simulation == des]
    g <- ggplot(d, aes(mid, value, colour = method))
    if (meas == "cov" && !is.null(brk))
      g <- g + annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = brk, fill = break_tint) +
      geom_hline(yintercept = brk, colour = "white", linewidth = 0.9)
    if (des == "Two-Group") {   # shade the minority region (X1 > 1) and mark the boundary
      g <- g + annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey93") +
        geom_vline(xintercept = 1, colour = "#666666", linetype = "dashed")
      if (meas == "cov" && bb == base_fig[1])   # group labels, inside the top of the first coverage panel
        g <- g +
          annotate("text", x = 1, y = Inf, label = "majority ", hjust = 1, vjust = 1.4,
                   size = 0.85 * base_pt / .pt, colour = "grey40", family = fam_body) +
          annotate("text", x = 1, y = Inf, label = " minority", hjust = 0, vjust = 1.4,
                   size = 0.85 * base_pt / .pt, colour = "grey40", family = fam_body)
    }
    g <- if (meas == "cov") g + geom_hline(yintercept = target, linetype = 2, colour = "grey40")
    else g + geom_line(data = orc[base == bb & simulation == des], aes(mid, value), inherit.aes = FALSE,
                       linetype = 3, colour = "grey30")
    if (meas == "width" && !is.null(rug))
      g <- g + geom_rug(data = rug[base == bb & simulation == des], aes(x = x), inherit.aes = FALSE, sides = "b",
                        colour = pal[["RLCP"]], alpha = rug_alpha, length = unit(0.06, "npc"))
    g <- g +
      geom_ribbon(aes(ymin = value - 1.96 * se, ymax = value + 1.96 * se, fill = method),
                  alpha = 0.12, colour = NA, show.legend = FALSE) +
      # lines and points of the other methods first, then the focus method's, so it is always on top
      lapply(list(d[foc == FALSE], d[foc == TRUE]), function(dd) list(
        geom_line(data = dd, aes(alpha = drf, linewidth = foc)),
        (if (mark) geom_point(data = dd, aes(alpha = drf, shape = "other"), size = 0.8)
         else geom_point(data = dd, aes(alpha = drf), size = 0.8)),
        (if (mark && any(long$below))
          geom_point(data = dd[below == TRUE], aes(shape = "below"), fill = "white", size = 1.5, stroke = 0.6,
                     show.legend = c(colour = FALSE, shape = TRUE))))) +
      scale_linewidth_manual(values = lw_vals, guide = "none") +
      (if (mark) scale_shape_manual(
        name = NULL, values = c(other = 19, below = 21), breaks = "below",
        labels = c(below = sprintf("coverage below %s", target_lab)),   # the caption gives the 1.96 standard errors
        guide = guide_legend(order = 2, override.aes = list(size = 1.8, colour = "grey25", fill = "white",
                                                            alpha = 1, stroke = 0.6)))) +
      (if (meas == "cov") {   # coverage panels share one y-range; each width panel has its own
        if (!is.null(brk)) scale_y_continuous(trans = broken_trans(brk, squeeze), limits = cov_lim,
                                              breaks = cov_breaks(floor_y, brk))
        else scale_y_continuous(limits = cov_lim)
      }) +
      coord_cartesian(xlim = x_lim(des)) +
      # limits = methods: every panel has the same legend, so patchwork collects it once
      scale_colour_manual(values = pal, labels = lab, limits = methods, na.value = "grey50") +
      scale_fill_manual(values = pal, limits = methods, na.value = "grey50") +
      scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = baseline_alpha), guide = "none") +
      guides(colour = guide_legend(order = 1, ncol = length(methods), byrow = TRUE,
                                   override.aes = list(alpha = key_alpha(long$method), linewidth = key_lw))) +
      # header of each coverage panel: the design, then the base model and the binning variable
      labs(title    = if (meas == "cov") des else NULL,
           subtitle = if (meas == "cov") sprintf("%s, by %s", base_names[[bb]], by_lab[[des]]) else NULL,
           x = xlab, y = if (first_col) c(cov = "Coverage", width = "Width")[[meas]] else NULL) +
      theme_paper +
      theme(plot.title    = element_text(size = base_pt, face = "bold", colour = ink, margin = margin(b = 1)),
            plot.subtitle = element_text(size = base_pt - 1, colour = ink, margin = margin(b = 4)),
            plot.title.position = "panel",
            panel.background = if (meas == "width" && !is.na(width_bg)) element_rect(fill = width_bg, colour = NA)
            else element_blank(),
            axis.title.y = element_text(size = base_pt, colour = ink, margin = margin(r = 6)),
            plot.margin  = margin(2, 6, 4, 4))
    if (meas == "cov") g <- g + theme(axis.text.x = element_blank())
    g
  }
  
  # bottom strip: % of RLCP intervals that are infinite in each bin (the same for every base model,
  # since it depends only on the covariates and the bandwidth), at the bins' mean positions
  strip_plot <- NULL
  if (inf_strip && "RLCP" %in% methods && exists("inf_bins")) {
    ib <- merge(inf_bins[base == base_fig[1] & simulation %in% designs],
                b[base == base_fig[1], .(mid = mean(mid)), by = .(simulation, bin)], by = c("simulation", "bin"))
    ymax <- max(ib$pinf)
    p_br <- pretty(c(0, ymax), n = 2); p_br <- c(0, max(p_br[p_br <= ymax]))   # one scale for all three
    strip_plot <- function(des, first_col, xlab) ggplot(ib[simulation == des], aes(mid, pinf)) +
      geom_segment(aes(xend = mid, y = 0, yend = pinf), colour = pal[["RLCP"]], linewidth = 1.6, lineend = "butt") +
      coord_cartesian(xlim = x_lim(des)) +
      scale_y_continuous(limits = c(0, ymax), breaks = p_br, labels = function(v) paste0(v, "%"),
                         expand = expansion(mult = c(0, 0.12))) +
      labs(x = xlab, y = if (first_col) "RLCP\ninfinite" else NULL) +
      theme_paper +
      theme(axis.title.y = element_text(size = base_pt, colour = ink, margin = margin(r = 6)),
            plot.margin  = margin(2, 6, 4, 4))
  }
  
  # assemble: one column per design; per base model a coverage row and a width row, then the RLCP strip
  nd  <- length(designs)
  mid_col <- ceiling(nd / 2)               # the x-axis title goes under the middle column only
  parts <- list(); hts <- numeric()
  for (i in seq_along(base_fig)) {
    if (i > 1) { parts <- c(parts, rep(list(plot_spacer()), nd)); hts <- c(hts, block_gap) }
    last_block <- i == length(base_fig) && is.null(strip_plot)
    for (m in c("cov", "width"))
      parts <- c(parts, lapply(seq_len(nd), function(j)
        panel_plot(base_fig[i], m, designs[j], j == 1,
                   xlab = if (m == "width" && last_block && j == mid_col) bin_xlab else NULL)))
    hts <- c(hts, 1, 0.8)
  }
  if (!is.null(strip_plot)) {
    parts <- c(parts, lapply(seq_len(nd), function(j)
      strip_plot(designs[j], j == 1, if (j == mid_col) bin_xlab else NULL)))
    hts <- c(hts, 0.22); height <- height + 0.5
  }
  fig <- wrap_plots(parts, ncol = nd, byrow = TRUE, heights = hts, guides = "collect") &
    theme(legend.position = "bottom", legend.box = "horizontal", legend.spacing.y = unit(0, "pt"))
  ggsave(file.path(fig_dir, file), fig, width = fig_w, height = height, bg = "white")
  invisible(fig)
}

bases_figure(paste0("sim_binned_bases", tag, ".pdf"))   # paper, Figure 5
extra_layouts <- FALSE   # TRUE: also sim_binned_conf.pdf and sim_conf_shift.pdf (not in the paper)
if (extra_layouts) {
  cat("\nWrote", file.path(fig_dir, paste0("sim_binned_bases", tag, ".pdf")), "\n")
  
  # the initial interval vs DRF-PI vs the initial interval conformalized (as in CQR)
  bases_figure(paste0("sim_binned_conf", tag, ".pdf"), methods = conf_methods,
               pal = conf_pal, lab = conf_lab, focus = "DRF-PI+")
  cat("Wrote", file.path(fig_dir, paste0("sim_binned_conf", tag, ".pdf")), "\n")
  
  # How much each version changes the width of the initial interval (key "DRF-PI"): per run, the mean
  # width over the test points relative to the initial interval's in the same run, in percent; one box
  # per method, over runs.
  # For the out-of-bag and n-extra versions, (change in width) = 2 Q at every test point, because the
  # same shift Q moves both ends of every interval. The half-split version starts from a DRF fit on
  # half of D_cal, so its change also includes the effect of that smaller forest.
  shift_figure <- function(file, height = 5.2) {
    d <- merge(wid_run[method != "DRF-PI"],
               wid_run[method == "DRF-PI", .(simulation, base, run, w0 = width)],
               by = c("simulation", "base", "run"))
    d[, change := 100 * (width / w0 - 1)]
    d[, `:=`(method = factor(method, levels = setdiff(conf_methods, "DRF-PI")),
             simulation = factor(simulation, levels = main_designs),
             base = factor(base_names[as.character(base)], levels = unname(base_names[fig_bases])))]
    print(d[, .(median_change_pct = round(median(change), 1), share_narrower = round(mean(change < 0), 2)),
            by = .(base, simulation, method)][order(base, simulation, method)])
    
    g <- ggplot(d, aes(method, change, colour = method, fill = method)) +
      geom_hline(yintercept = 0, colour = "grey40", linetype = 2) +
      geom_boxplot(alpha = 0.15, outlier.shape = NA, width = 0.6, linewidth = 0.5) +
      geom_point(position = position_jitter(width = 0.15, height = 0, seed = 1), size = 0.7, alpha = 0.6) +
      facet_grid(base ~ simulation, scales = "free_y") +
      scale_colour_manual(values = conf_pal, labels = conf_lab) +
      scale_fill_manual(values = conf_pal, labels = conf_lab) +
      guides(colour = guide_legend(ncol = 2, byrow = TRUE), fill = guide_legend(ncol = 2, byrow = TRUE)) +
      labs(x = NULL, y = "Change in mean width vs the initial interval (%)",
           title = "How much each version widens (> 0) or narrows (< 0) the initial interval, per run") +
      theme_paper +
      theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
            strip.text = element_text(face = "bold", size = base_pt + 1, colour = ink),
            plot.title = element_text(size = base_pt + 2, face = "bold", colour = ink),
            plot.title.position = "plot", legend.position = "bottom")
    ggsave(file.path(fig_dir, file), g, width = fig_w, height = height, bg = "white")
    invisible(g)
  }
  shift_figure(paste0("sim_conf_shift", tag, ".pdf"))
  cat("Wrote", file.path(fig_dir, paste0("sim_conf_shift", tag, ".pdf")), "\n")
}