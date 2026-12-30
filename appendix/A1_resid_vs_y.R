########################################
# Appendix: DRF on the residuals of a base model vs. DRF on y directly.
#
# Standalone: not part of simulations/03_simulations.R or openml/04_openml.R, and no TabPFN.
# It uses the same data, splits, seeds, lasso base model and forest settings as those scripts,
# and fits two versions of DRF-PI (Algorithm 2, "DRF-PI+" in the results files):
#   resid    DRF-PI as in the paper: DRF on the D_cal residuals of the lasso fit on D_train
#   y        the same algorithm with base model 0, i.e. DRF on y, on the same D_cal points
# DRF-PI is refit here, so its numbers are close to but not exactly those of the main runs
# (the lasso's cross-validation folds draw from a different random-number stream).
#
# Metrics are those of the main text (no new metric):
#   Simulations (exact coverage, as in 03_simulations.R): coverage, cc_q10 = 10th percentile over
#     test points of the conditional coverage, width
#   OpenML (observed coverage, as in make_openml_outputs.R): coverage, lowest = coverage of the
#     lowest of 10 equal groups of the lasso prediction (pooled over splits), shortfall = mean
#     over groups of max(0.9 - coverage, 0), width
#
# Usage, from the repository root:
#   Rscript appendix/A1_resid_vs_y.R                  50 runs of everything
#   Rscript appendix/A1_resid_vs_y.R 2                quick check (writes *_test files)
#   Rscript appendix/A1_resid_vs_y.R 50 sim           only the simulations (or: openml)
# Results: results/resid_vs_y.Rdata (sim_res: per run; sim_pw: per test point; openml_pw: per test
#   point), saved after each design / dataset; an interrupted run continues where it stopped.
# Tables: tables/resid_vs_y_sim.csv, tables/resid_vs_y_openml.csv, tables/resid_vs_y.tex
# Figure: figures/resid_vs_y.pdf (three designs and three OpenML datasets; fig_sets at the end)
########################################

suppressPackageStartupMessages({
  library(data.table)
  library(glmnet)
})
source("R/load_drfpi.R")
source("R/sims.R")

# ---- settings (as in R/config.R, 03_simulations.R and 04_openml.R) ----
args     <- commandArgs(trailingOnly = TRUE)
n_runs   <- if (length(args) >= 1) as.integer(args[1]) else 50
parts    <- if (length(args) >= 2) args[2] else c("sim", "openml")
alpha    <- 0.10
target   <- 1 - alpha
forest   <- list(num.trees = 2000, min.node.size = 5, honesty = TRUE,
                 sample.fraction = 0.8, ci.group.size = 1)
n_sim    <- 300; n_test_sim <- 5000; p_dim <- 10
designs  <- c("Two-Group", "Heteroscedastic", "Nonlinear")
data_dir <- "data/ctr23"
props    <- c(tr = 0.4, ca = 0.4, te = 0.2)
skip     <- "forest_fires"
max_bins <- 10
tag      <- if (n_runs < 20) "_test" else ""
out_file <- file.path("results", sprintf("resid_vs_y%s.Rdata", tag))
dir.create("results", showWarnings = FALSE); dir.create("tables", showWarnings = FALSE)
versions <- c(resid = "DRF on residuals", y = "DRF on y")

# ---- the two versions of DRF-PI, on one split ----
two_drfs <- function(tr, ca, te) {
  lasso <- cv.glmnet(tr$X, tr$y)
  mu    <- function(X) as.vector(predict(lasso, X, s = "lambda.min"))
  pi    <- function(X, y, yhat, yhat_te)
    do.call(drf_pi, c(list(X, y, yhat, te$X, yhat_te, level = 1 - alpha, method = "widen"),
                      forest))$intervals
  zero  <- function(n) rep(0, n)
  list(resid = pi(ca$X, ca$y, mu(ca$X), mu(te$X)),
       y     = pi(ca$X, ca$y, zero(nrow(ca$X)), zero(nrow(te$X))),
       mu_te = mu(te$X))
}

# ============================================================
# Simulations
# ============================================================
sim_list <- list("Two-Group" = sim_two_group, "Heteroscedastic" = sim_heteroscedastic,
                 "Nonlinear" = sim_nonlinear)
truth <- list(   # as in 03_simulations.R
  "Two-Group"       = function(X) list(m = ifelse(X[, 1] <= 1, rowSums(X[, 1:5]), rowSums(X[, 6:10])), s = 0.5),
  "Heteroscedastic" = function(X) list(m = 2 * X[, 1] + X[, 2]^2, s = 0.5 + abs(X[, 1])),
  "Nonlinear"       = function(X) list(m = sin(2 * X[, 1]) + X[, 2]^2 + X[, 1] * X[, 2], s = 0.5))
cond_cov <- function(sim_name, X, lo, hi) {
  t <- truth[[sim_name]](X)
  pnorm((hi - t$m) / t$s) - pnorm((lo - t$m) / t$s)
}

run_sim <- function(sim_name) {
  sim_fun <- sim_list[[sim_name]]
  res <- lapply(seq_len(n_runs), function(run) {
    set.seed(run)                                   # the same draws as 03_simulations.R
    tr <- sim_fun(n = n_sim, p = p_dim); ca <- sim_fun(n = n_sim, p = p_dim)
    as <- sim_fun(n = n_sim, p = p_dim); te <- sim_fun(n = n_test_sim, p = p_dim)
    d  <- two_drfs(tr, ca, te)
    # per test point, for the figure: exact conditional coverage and width, with X1 and X2 to bin by
    pw <- rbindlist(lapply(names(versions), function(v) {
      I <- d[[v]]
      data.table(version = v, X1 = te$X[, 1], X2 = te$X[, 2],
                 cond_cov = cond_cov(sim_name, te$X, I[, 1], I[, 2]), width = I[, 2] - I[, 1])
    }))
    out <- pw[, .(coverage = mean(cond_cov), cc_q10 = unname(quantile(cond_cov, 0.1)),
                  width = mean(width)), by = version]
    cat(sprintf("  %s run %d done\n", sim_name, run))
    list(metrics = out[, `:=`(simulation = sim_name, run = run)],
         pw      = pw[, `:=`(simulation = sim_name, run = run)])
  })
  list(metrics = rbindlist(lapply(res, `[[`, "metrics")), pw = rbindlist(lapply(res, `[[`, "pw")))
}

# ============================================================
# OpenML
# ============================================================
datasets <- fread(file.path(data_dir, "datasets.csv"))
ids      <- datasets[!name %in% skip, id]

run_openml <- function(did) {
  d <- fread(file.path(data_dir, sprintf("dataset_%d.csv", did)))
  X <- as.matrix(d[, !"y"]); y <- d$y
  name <- datasets[id == did, name]
  rbindlist(lapply(seq_len(n_runs), function(run) {
    set.seed(1000 * did + run)                      # the same split as 04_openml.R
    perm <- sample(nrow(X))
    part <- cut(seq_along(perm), c(0, cumsum(props)) * length(perm), labels = names(props))
    idx  <- split(perm, part)
    m  <- colMeans(X[idx$tr, , drop = FALSE], na.rm = TRUE)
    Xi <- X
    for (j in which(colSums(is.na(Xi)) > 0)) Xi[is.na(Xi[, j]), j] <- m[j]
    sets <- lapply(idx, function(i) list(X = Xi[i, , drop = FALSE], y = y[i]))
    dd <- two_drfs(sets$tr, sets$ca, sets$te)
    out <- rbindlist(lapply(names(versions), function(v) {
      I <- dd[[v]]
      data.table(version = v, covered = as.integer(sets$te$y >= I[, 1] & sets$te$y <= I[, 2]),
                 width = I[, 2] - I[, 1], mu = dd$mu_te)
    }))
    cat(sprintf("  %s run %d done\n", name, run))
    out[, `:=`(dataset = name, run = run)]
  }))
}

# ============================================================
# Run what is not in the results file yet
# ============================================================
sim_res <- NULL; sim_pw <- NULL; openml_pw <- NULL
if (file.exists(out_file)) load(out_file)
save_all <- function() save(sim_res, sim_pw, openml_pw, file = out_file)

# a design is done when its per-point results are saved (runs from before sim_pw existed are redone)
if ("sim" %in% parts) for (s in designs) {
  if (!is.null(sim_pw) && s %in% sim_pw$simulation) next
  r <- run_sim(s)
  sim_res <- rbind(sim_res[sim_res$simulation != s, ], r$metrics)
  sim_pw  <- rbind(sim_pw, r$pw); save_all()
}
if ("openml" %in% parts) for (k in ids) {
  nm <- datasets[id == k, name]
  if (!is.null(openml_pw) && nm %in% openml_pw$dataset) next
  openml_pw <- rbind(openml_pw, run_openml(k)); save_all()
}

# ============================================================
# Tables
# ============================================================
sem <- function(x) sd(x) / sqrt(length(x))
if (!is.null(sim_res)) {
  sim_tab <- sim_res[, .(coverage = mean(coverage), cc_q10 = mean(cc_q10), width = mean(width),
                         width_se = sem(width)), by = .(simulation, version)]
  fwrite(sim_tab, sprintf("tables/resid_vs_y_sim%s.csv", tag))
  print(dcast(sim_tab, simulation ~ version, value.var = c("coverage", "cc_q10", "width")), digits = 3)
}
if (!is.null(openml_pw)) {
  pw <- copy(openml_pw)
  # equal groups of the lasso prediction within each split, the same for every version
  pw[, bin := ceiling(frank(mu, ties.method = "first") * max_bins / .N), by = .(dataset, run, version)]
  binned <- pw[, .(cov = mean(covered)), by = .(dataset, version, bin)]
  cond   <- binned[, .(lowest = min(cov), shortfall = mean(pmax(target - cov, 0))), by = .(dataset, version)]
  marg   <- pw[, .(coverage = mean(covered), width = mean(width)), by = .(dataset, version, run)][
    , .(coverage = mean(coverage), width = mean(width)), by = .(dataset, version)]
  openml_tab <- merge(marg, cond, by = c("dataset", "version"))
  fwrite(openml_tab, sprintf("tables/resid_vs_y_openml%s.csv", tag))
  print(dcast(openml_tab, dataset ~ version, value.var = c("coverage", "lowest", "width")), digits = 3)
}

# ---- LaTeX: one row per design / dataset; width of DRF on y relative to DRF on residuals ----
if (!is.null(sim_res) && !is.null(openml_pw)) {
  f2 <- function(x) sprintf("%.2f", x)
  row_of <- function(lab, t, cond) {
    g <- function(v, col) t[version == v][[col]]
    sprintf("    %s & %s & %s & %s & %s & %s \\\\", gsub("_", "\\\\_", lab),
            f2(g("resid", "coverage")), f2(g("y", "coverage")),
            f2(g("resid", cond)), f2(g("y", cond)),
            f2(g("y", "width") / g("resid", "width")))
  }
  head_ <- c("  \\begin{tabular}{l|cc|cc|c}", "    \\toprule",
             "    & \\multicolumn{2}{c|}{Coverage} & \\multicolumn{2}{c|}{%s} & Width ratio \\\\",
             "    & Resid. & $y$ & Resid. & $y$ & $y$ / resid. \\\\", "    \\midrule")
  tex <- c(sprintf(head_, "10th pct.\\ cond.\\ coverage"),
           sapply(designs, function(s) row_of(s, sim_tab[simulation == s], "cc_q10")),
           "    \\midrule",
           sprintf("    & \\multicolumn{2}{c|}{} & \\multicolumn{2}{c|}{%s} & \\\\",
                   "Lowest group"),
           "    \\midrule",
           sapply(sort(unique(openml_tab$dataset)), function(dn) row_of(dn, openml_tab[dataset == dn], "lowest")),
           "    \\bottomrule", "  \\end{tabular}")
  writeLines(tex, sprintf("tables/resid_vs_y%s.tex", tag))
  cat("Wrote", sprintf("tables/resid_vs_y%s.tex", tag), "\n")
}

# ============================================================
# Figure: coverage and width by bin, for three designs (top) and three OpenML datasets (bottom).
# Bins as in the main figures: the simulation bins of 03_simulations.R (exact conditional coverage),
# and deciles of the lasso prediction for OpenML (observed coverage). Mean over runs, +-1.96 SE.
# ============================================================
fig_sets <- c("grid_stability", "concrete_compressive_strength", "socmob")
if (!is.null(sim_pw) && !is.null(openml_pw) && tag == "") {
  suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
  source("R/palette.R")

  # simulations: X1 (finer above 1, the minority group), |X1|, or the true regression function
  x1_breaks <- c(-Inf, qnorm(seq(0.1, 0.8, 0.1)), 1, 1.5, Inf)
  bin_var   <- list("Two-Group"       = function(X1, X2) X1,
                    "Heteroscedastic" = function(X1, X2) abs(X1),
                    "Nonlinear"       = function(X1, X2) sin(2 * X1) + X2^2 + X1 * X2)
  sp <- copy(sim_pw)
  sp[, x := bin_var[[simulation[1]]](X1, X2), by = simulation]
  sp[, bin := if (simulation[1] == "Two-Group") cut(x, x1_breaks, labels = FALSE)
              else cut(x, quantile(x, 0:10 / 10), include.lowest = TRUE, labels = FALSE), by = simulation]
  sim_bins <- sp[, .(x = mean(x), cov = mean(cond_cov), width = mean(width)),
                 by = .(panel = simulation, version, run, bin)]

  # OpenML: deciles of the lasso prediction within each split
  op <- openml_pw[dataset %in% fig_sets]
  op[, bin := ceiling(frank(mu, ties.method = "first") * max_bins / .N), by = .(dataset, run, version)]
  op_bins <- op[, .(x = bin[1], cov = mean(covered), width = mean(width)),
                by = .(panel = dataset, version, run, bin)]

  over_runs <- function(b) b[, .(x = mean(x), cov = mean(cov), cov_se = sem(cov),
                                 width = mean(width), width_se = sem(width)), by = .(panel, version, bin)]
  ver_cols <- c(resid = method_cols[["DRF-PI+"]], y = "grey50")
  ver_labs <- c(resid = "DRF on the residuals of the lasso (DRF-PI)", y = "DRF on y")

  # a coverage row and a width row, one panel per design or dataset
  block <- function(d, panels, strip, xlab, x_breaks = waiver()) {
    d[, panel := factor(panel, levels = panels)]
    row <- function(col, ylab, top) {
      ggplot(d, aes(x, .data[[col]], colour = version)) +
        (if (col == "cov") geom_hline(yintercept = target, linetype = 2, colour = "grey40")) +
        geom_ribbon(aes(ymin = .data[[col]] - 1.96 * .data[[paste0(col, "_se")]],
                        ymax = .data[[col]] + 1.96 * .data[[paste0(col, "_se")]], fill = version),
                    alpha = 0.15, colour = NA, show.legend = FALSE) +
        geom_line() + geom_point(size = 1) +
        facet_wrap(~ panel, nrow = 1, scales = "free", labeller = as_labeller(strip)) +
        scale_colour_manual(values = ver_cols, labels = ver_labs, name = NULL) +
        scale_fill_manual(values = ver_cols) +
        scale_x_continuous(breaks = x_breaks) +
        labs(x = if (top) NULL else xlab, y = ylab) +
        theme_bw(base_size = 10) +
        theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
              strip.text = if (top) element_text(face = "bold") else element_blank(),
              panel.background = element_rect(fill = if (top) "white" else "#F7F4EC"),   # width rows tinted, as in the main figures
              legend.key = element_rect(fill = "white"))
    }
    list(row("cov", "Coverage", TRUE), row("width", "Width", FALSE))
  }

  sim_strip <- c("Two-Group" = "Two-Group, by X1", "Heteroscedastic" = "Heteroscedastic, by |X1|",
                 "Nonlinear" = "Nonlinear, by true regression function")
  rows <- c(block(over_runs(sim_bins), designs, sim_strip, "Mean within bin"),
            block(over_runs(op_bins), fig_sets, setNames(gsub("_", " ", fig_sets), fig_sets),
                  "Lasso prediction (decile)", x_breaks = c(1, 4, 7, 10)))
  fig <- wrap_plots(rows, ncol = 1) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
  ggsave("figures/resid_vs_y.pdf", fig, width = 8, height = 5.5)
  cat("Wrote figures/resid_vs_y.pdf\n")
}
