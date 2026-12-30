########################################
# Appendix figure: why not conformalize the initial interval instead of recalibrating it locally
# (DRF-PI)? Figure 3 with distributional conformal prediction (DCP; Chernozhukov, Wuthrich and Zhu,
# 2021) added. Standalone: it draws its own simulated data, reads the OpenML datasets itself, runs
# the methods, saves the results and draws the figure. It does not read the results of
# 03_simulations.R or 04_openml.R.
#
# Panels (lasso base model, as in Figure 3):
#   Two-Group (Section 5.1 design), binned by X1; exact conditional coverage
#   the OpenML datasets in `openml_sets` (Section 5.2), binned by deciles of the lasso prediction;
#   observed coverage
#
# Methods:
#   Initial interval                      DRF-PI Step 1 only                       (method_drf_both)
#   DRF-PI                                Steps 1 and 2                             (method_drf_both)
#   DCP, DRF on half of D_cal             DRF on one half of D_cal, conformalized on the probability
#                                         scale on the other half (method_drf_dcp below)
# Two-Group only:
#   Conformalized, DRF on half of D_cal   CQR-style additive correction on the other half (method_drf_conf),
#                                         with the same half split as DCP
#   Conformalized on n extra points       CQR-style, DRF on all of D_cal, correction on n fresh points
#   DCP on n extra points                 DCP, DRF on all of D_cal, scores on the same n fresh points
# The CQR-style versions are not rerun on OpenML: they are in Figure 3.
#
# OpenML splits, imputation and the half split of D_cal follow openml/04_openml.R: seed
# 1000 * id + run, 40/40/20 split, missing values imputed with the D_train column means, then the
# half split and the lasso drawn in the same order. The forests draw their own random numbers, so
# DRF-PI here is not identical, draw for draw, to Figure 3 and Figure 6.
#
# Needs R/sims.R, R/methods.R, the drfpi package, and data/ctr23 (openml/get_data.R). Does not load
# TabPFN. Output: results/appendix_why_not_conformalize_n<n>.rds and
# figures/conf_examples_appendix.pdf
#
# Usage, from the repository root:
#   Rscript intro_example/02_appendix_why_not_conformalize.R          50 runs
#   Rscript intro_example/02_appendix_why_not_conformalize.R 2        quick check (*_test files)
#   Rscript intro_example/02_appendix_why_not_conformalize.R figures  figure only, from the runs saved
#                                                                     so far (works while a run is going)
########################################

# R/config.R is not sourced: it sets up TabPFN (torch), whose OpenMP library can crash R together
# with data.table and the forest packages. The settings this script needs are set here.
alpha       <- 0.1
results_dir <- "results"
data_dir    <- "data/ctr23"
library(data.table); setDTthreads(1)
devtools::load_all(Sys.getenv("DRFPI_PATH", "drfpi"), quiet = TRUE)   # drf_pi(), used by R/methods.R
source("R/sims.R")
source("R/methods.R")
library(glmnet)
library(ggplot2)
library(patchwork)

# ---- settings ----
args    <- commandArgs(trailingOnly = TRUE)
figures_only <- length(args) >= 1 && args[1] == "figures"   # draw from the runs saved so far
if (figures_only) args <- args[-1]
n_runs  <- if (length(args) >= 1) as.integer(args[1]) else 50
n       <- 300; n_test <- 5000; p_dim <- 10          # Two-Group, as in Section 5.1
props   <- c(tr = 0.4, ca = 0.4, te = 0.2)           # OpenML, as in 04_openml.R
# panel title = regular expression matched (ignoring case) against the dataset names in
# data/ctr23/datasets.csv; each must match exactly one dataset
openml_sets <- c("Auction verification" = "auction.verification",
                 "Grid stability"       = "grid.stability",
                 "Red wine"             = "red.wine")
forest  <- list(num.trees = 2000, min.node.size = 5, honesty = TRUE,   # every forest, as in the paper
                sample.fraction = 0.8, ci.group.size = 1)
rerun   <- FALSE               # TRUE: recompute runs that are already saved
tag     <- if (n_runs < 50) "_test" else ""
runs_dir <- file.path(results_dir, sprintf("appendix_why_not_conformalize_n%d%s_runs", n, tag))
out_file <- file.path(results_dir, sprintf("appendix_why_not_conformalize_n%d%s.rds", n, tag))
dir.create(runs_dir, showWarnings = FALSE, recursive = TRUE)

# ============================================================
# DCP with a DRF
# ============================================================
# Fit a DRF to the residuals (X_fit, r_fit); score each scoring point by |F_hat(r | x) - 1/2|;
# q_hat is the ceiling((1 - alpha)(n2 + 1))-th smallest score; the interval at x is
# mu(x) + [Q_hat(1/2 - q_hat | x), Q_hat(1/2 + q_hat | x)]. F_hat is a step function, so the upper
# end is the first atom where F_hat exceeds 1/2 + q_hat (slightly conservative). If q_hat >= 1/2,
# the interval is the whole line. Finite-sample marginal coverage holds in every case.
# If method_drf_conf (R/methods.R) fits its DRF differently from drf::drf() with `forest`, make
# this fit match it, so the two half-split versions differ only in how they conformalize.
dcp_core <- function(X_fit, r_fit, X_sc, r_sc, X_te, mu_te, alpha, forest_args = forest) {
  fit <- do.call(drf::drf, c(list(X = X_fit, Y = as.matrix(r_fit)),
                             forest_args[intersect(names(forest_args), names(formals(drf::drf)))]))
  ord <- order(r_fit); r_sorted <- r_fit[ord]
  cum_w <- function(Xnew) {           # row j: F_hat(r_sorted | x_j)
    W <- as.matrix(predict(fit, newdata = Xnew)$weights)[, ord, drop = FALSE]
    C <- t(apply(W, 1, cumsum))
    if (nrow(W) == 1) C <- matrix(C, nrow = 1)
    C
  }
  C2   <- cum_w(X_sc)
  k_le <- findInterval(r_sc, r_sorted)
  F2   <- ifelse(k_le == 0, 0, C2[cbind(seq_along(r_sc), pmax(k_le, 1))])
  scores <- abs(F2 - 0.5)
  n2 <- length(r_sc); k <- ceiling((1 - alpha) * (n2 + 1))
  q  <- if (k > n2) Inf else sort(scores)[k]
  if (!is.finite(q) || q >= 0.5)
    return(list(intervals = cbind(rep(-Inf, nrow(X_te)), rep(Inf, nrow(X_te))), q = q))
  Ct <- cum_w(X_te); eps <- 1e-12
  lo <- r_sorted[apply(Ct >= 0.5 - q - eps, 1, which.max)]
  hi_idx <- apply(Ct > 0.5 + q + eps, 1, function(v) if (any(v)) which.max(v) else NA_integer_)
  hi <- ifelse(is.na(hi_idx), Inf, r_sorted[hi_idx])
  list(intervals = cbind(mu_te + lo, mu_te + hi), q = q)
}
# DCP on the half split of D_cal (h = TRUE: the half the DRF is fit on)
method_drf_dcp <- function(X_ca, y_ca, mu_ca, X_te, mu_te, alpha, h) {
  r <- y_ca - mu_ca
  dcp_core(X_ca[h, , drop = FALSE], r[h], X_ca[!h, , drop = FALSE], r[!h], X_te, mu_te, alpha)
}
# DCP with the DRF fit on all of D_cal and the scores on n extra points (the ablation)
method_drf_dcp_extra <- function(X_ca, y_ca, mu_ca, X_ex, y_ex, mu_ex, X_te, mu_te, alpha) {
  dcp_core(X_ca, y_ca - mu_ca, X_ex, y_ex - mu_ex, X_te, mu_te, alpha)
}

# ============================================================
# Two-Group: exact conditional coverage
# ============================================================
truth_two_group <- function(X) list(m = ifelse(X[, 1] <= 1, rowSums(X[, 1:5]), rowSums(X[, 6:10])), s = 0.5)
cond_cov <- function(X, lo, hi) {
  lo[is.na(lo)] <- -Inf; hi[is.na(hi)] <- Inf
  t <- truth_two_group(X)
  pnorm((hi - t$m) / t$s) - pnorm((lo - t$m) / t$s)
}

two_group_run <- function(run) {
  set.seed(run)
  tr <- sim_two_group(n = n, p = p_dim); ca <- sim_two_group(n = n, p = p_dim)
  ex <- sim_two_group(n = n, p = p_dim); te <- sim_two_group(n = n_test, p = p_dim)   # ex: n extra points
  h  <- sample(n) <= n %/% 2                                                         # halves of D_cal
  
  lasso <- cv.glmnet(tr$X, tr$y)
  mu <- function(X) as.vector(predict(lasso, X, s = "lambda.min"))
  mu_ca <- mu(ca$X); mu_te <- mu(te$X); mu_ex <- mu(ex$X)
  
  d <- method_drf_both(ca$X, ca$y, mu_ca, te$X, mu_te, alpha)
  ints <- list(
    "Initial interval"                              = d[["DRF-PI"]]$intervals,
    "DRF-PI"                                        = d[["DRF-PI+"]]$intervals,
    "Conformalized, DRF on half of calibration set" = method_drf_conf(ca$X, ca$y, mu_ca, te$X, mu_te, alpha, h)$intervals,
    "DCP, DRF on half of calibration set"           = method_drf_dcp(ca$X, ca$y, mu_ca, te$X, mu_te, alpha, h)$intervals,
    "Conformalized on n extra points"               = method_drf_conf_extra(d$fit, ex$X, ex$y, mu_ex, alpha)$intervals,
    "DCP on n extra points"                         = method_drf_dcp_extra(ca$X, ca$y, mu_ca, ex$X, ex$y, mu_ex,
                                                                           te$X, mu_te, alpha)$intervals)
  rbindlist(lapply(names(ints), function(m) {
    I <- ints[[m]]
    data.table(panel = "Two-Group", method = m, run = run, x = te$X[, 1],
               cov = cond_cov(te$X, I[, 1], I[, 2]), width = I[, 2] - I[, 1])
  }))
}

# ============================================================
# OpenML: observed coverage; split, imputation, half split and lasso as in 04_openml.R
# ============================================================
datasets <- fread(file.path(data_dir, "datasets.csv"))
resolve_dataset <- function(pattern) {
  hit <- datasets[grepl(pattern, name, ignore.case = TRUE)]
  if (nrow(hit) != 1)
    stop("'", pattern, "' matches ", nrow(hit), " datasets (need 1): ", paste(datasets$name, collapse = ", "))
  hit
}

openml_run <- function(did, panel, X, y, run) {
  set.seed(1000 * did + run)                                   # one fixed split per dataset and run
  perm <- sample(nrow(X))
  part <- cut(seq_along(perm), c(0, cumsum(props)) * length(perm), labels = names(props))
  idx  <- split(perm, part)
  m  <- colMeans(X[idx$tr, , drop = FALSE], na.rm = TRUE)      # impute with D_train column means
  Xi <- X
  for (j in which(colSums(is.na(Xi)) > 0)) Xi[is.na(Xi[, j]), j] <- m[j]
  tr <- list(X = Xi[idx$tr, , drop = FALSE], y = y[idx$tr])
  ca <- list(X = Xi[idx$ca, , drop = FALSE], y = y[idx$ca])
  te <- list(X = Xi[idx$te, , drop = FALSE], y = y[idx$te])
  
  n_ca <- nrow(ca$X)
  h <- sample(n_ca) <= n_ca %/% 2                              # halves of D_cal, as for DRF-PI-conf
  invisible(runif(1, 0, .Machine$integer.max))                 # CQR's grf seed in 04_openml.R
  lasso <- cv.glmnet(tr$X, tr$y)
  mu <- function(X) as.vector(predict(lasso, X, s = "lambda.min"))
  mu_ca <- mu(ca$X); mu_te <- mu(te$X)
  
  d <- method_drf_both(ca$X, ca$y, mu_ca, te$X, mu_te, alpha)
  ints <- list(
    "Initial interval"                    = d[["DRF-PI"]]$intervals,
    "DRF-PI"                              = d[["DRF-PI+"]]$intervals,
    "DCP, DRF on half of calibration set" = method_drf_dcp(ca$X, ca$y, mu_ca, te$X, mu_te, alpha, h)$intervals)
  rbindlist(lapply(names(ints), function(nm) {
    I <- ints[[nm]]
    data.table(panel = panel, method = nm, run = run, x = mu_te,   # x: the lasso prediction, binned by run
               cov = as.numeric(te$y >= I[, 1] & te$y <= I[, 2]), width = I[, 2] - I[, 1])
  }))
}

# ============================================================
# Runs (one file per panel and run, so an interrupted job resumes)
# ============================================================
run_file <- function(panel, run) file.path(runs_dir, sprintf("%s_run%02d.rds", gsub("[^A-Za-z]", "", panel), run))
cached <- function(panel, run, f) {
  rf <- run_file(panel, run)
  if (file.exists(rf) && !rerun) return(readRDS(rf))
  t0 <- Sys.time()
  r  <- tryCatch(f(), error = function(e) {                    # a failed run is logged and skipped
    cat(sprintf("%s run %d FAILED: %s\n", panel, run, conditionMessage(e))); NULL })
  if (is.null(r)) return(NULL)
  saveRDS(r, rf)
  cat(sprintf("%s run %d done (%.0f s)\n", panel, run, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  r
}

if (figures_only) {
  rfs <- list.files(runs_dir, pattern = "\\.rds$", full.names = TRUE)
  if (!length(rfs)) stop("No runs saved yet in ", runs_dir)
  pw <- rbindlist(lapply(rfs, readRDS))
  cat("Figures only, from the runs saved so far:\n")
  print(pw[, .(runs = uniqueN(run)), by = panel])
} else {
  pw <- list()
  pw[["Two-Group"]] <- rbindlist(lapply(seq_len(n_runs), function(run) cached("Two-Group", run, function() two_group_run(run))))
  for (panel in names(openml_sets)) {
    ds <- resolve_dataset(openml_sets[[panel]])
    dd <- fread(file.path(data_dir, sprintf("dataset_%d.csv", ds$id)))
    X  <- as.matrix(dd[, !"y"]); y <- dd$y
    cat(sprintf("Running: %s (n = %d, p = %d)\n", ds$name, nrow(X), ncol(X)))
    pw[[panel]] <- rbindlist(lapply(seq_len(n_runs), function(run)
      cached(panel, run, function() openml_run(ds$id, panel, X, y, run))))
  }
  pw <- rbindlist(pw)
  saveRDS(pw, out_file)
  cat("Saved", out_file, "\n")
}

# marginal summary, for the text (minority: X1 > 1, Two-Group only)
print(pw[, .(marginal_coverage = round(mean(cov), 3),
             minority_coverage = if (panel[1] == "Two-Group") round(mean(cov[x > 1]), 3) else NA_real_,
             mean_width = round(mean(width[is.finite(width)]), 3),
             pct_infinite = round(100 * mean(!is.finite(width)), 1)),
         by = .(panel, method)])

# ============================================================
# Binned summaries: Two-Group by X1 (bins as in Figure 5), OpenML by deciles of the lasso
# prediction within each run (as in Figure 3)
# ============================================================
target <- 1 - alpha
sem <- function(x) sd(x) / sqrt(length(x))
x1_breaks <- c(-Inf, qnorm(seq(0.1, 0.8, 0.1)), 1, 1.5, Inf)   # no bin mixes the two groups
pw[panel == "Two-Group", `:=`(bin = cut(x, x1_breaks, labels = FALSE), mid = x)]
pw[panel != "Two-Group", bin := cut(x, quantile(x, 0:10 / 10), include.lowest = TRUE, labels = FALSE),
   by = .(panel, run, method)]
pw[panel != "Two-Group", mid := as.numeric(bin)]
pw[, w_fin := fifelse(is.finite(width), width, NA_real_)]
b <- pw[!is.na(bin), .(cov = mean(cov), width = mean(w_fin, na.rm = TRUE), mid = mean(mid)),
        by = .(panel, method, run, bin)]
b <- b[, .(mid = mean(mid), cov = mean(cov), cov_se = sem(cov), width = mean(width), width_se = sem(width)),
       by = .(panel, method, bin)]
b[, below := !is.na(cov_se) & cov + 1.96 * cov_se < target]

# ============================================================
# Figure (styling as in 02_why_not_conformalize.R)
# ============================================================
panels <- intersect(c("Two-Group", names(openml_sets)), unique(pw$panel))   # panels with results so far
# the CQR-style versions are computed and saved (for the numbers in the text) but not drawn
meth <- c("Initial interval", "DRF-PI", "DCP, DRF on half of calibration set", "DCP on n extra points")
lab  <- setNames(c("Initial interval", "DRF-PI", "DCP, DRF on half of calibration set",
                   "DCP on n extra points (Two-Group only)"), meth)
pal  <- setNames(c("#A14DCB", "#4B1D72", "#8B2E16", "#C98B6B"), meth)
lw   <- setNames(c(0.55, 1.1, 0.55, 0.55), meth)
b <- b[method %in% meth]
b[, method := factor(method, levels = meth)]

body_font <- "Source Sans 3"; fam_body <- "sans"
if (tryCatch({ sysfonts::font_add_google(body_font, "body"); showtext::showtext_auto(); TRUE },
             error = function(e) FALSE)) fam_body <- "body"
ink <- "#2B2B2B"; base_pt <- 10.5; width_bg <- "#F7F4EC"
axis_break <- 0.85; squeeze <- 0.10
broken_trans <- function(at, by) scales::trans_new("broken",
                                                   transform = function(y) ifelse(y >= at, y, at - (at - y) * by),
                                                   inverse   = function(z) ifelse(z >= at, z, at - (at - z) / by))
theme_paper <- theme_minimal(base_size = base_pt, base_family = fam_body) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = "grey30"),
        panel.grid = element_blank(), panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.4),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(size = base_pt + 1, face = "bold", colour = ink, margin = margin(b = 4)),
        legend.position = "bottom", legend.title = element_blank(),
        legend.key.width = unit(24, "pt"), plot.margin = margin(4, 8, 4, 4))

lo_cov  <- b[, min(cov - 1.96 * cov_se, na.rm = TRUE)]
brk     <- if (lo_cov < axis_break) axis_break else NULL
floor_y <- floor(lo_cov * 10) / 10
cov_lim <- c(floor_y, b[, min(1, max(cov + 1.96 * cov_se, na.rm = TRUE))])

panel_plot <- function(pn, m, first_col) {
  d <- copy(b[panel == pn])
  d[, value := if (m == "cov") cov else width]
  d[, se    := if (m == "cov") cov_se else width_se]
  sim <- pn == "Two-Group"
  g <- ggplot(d, aes(mid, value, colour = method))
  if (m == "cov" && !is.null(brk))
    g <- g + annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = brk, fill = "grey93") +
    geom_hline(yintercept = brk, colour = "white", linewidth = 0.9)
  if (sim)
    g <- g + annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_vline(xintercept = 1, colour = "#666666", linetype = "dashed")
  if (m == "cov") g <- g + geom_hline(yintercept = target, linetype = 2, colour = "grey40")
  g <- g +
    geom_ribbon(aes(ymin = value - 1.96 * se, ymax = value + 1.96 * se, fill = method),
                alpha = 0.12, colour = NA, show.legend = FALSE) +
    geom_line(aes(linewidth = method)) +
    geom_point(size = 0.8) +
    geom_point(data = d[below == TRUE], aes(shape = "below"), fill = "white", size = 1.5, stroke = 0.6,
               show.legend = c(colour = FALSE, shape = TRUE)) +
    scale_linewidth_manual(values = lw, guide = "none") +
    scale_shape_manual(NULL, values = c(below = 21), labels = c(below = sprintf("coverage below %d%%", round(100 * target))),
                       guide = guide_legend(order = 2, override.aes = list(size = 1.8, colour = "grey25", fill = "white", stroke = 0.6))) +
    scale_colour_manual(values = pal, labels = lab, limits = meth, drop = FALSE) +
    scale_fill_manual(values = pal, limits = meth) +
    guides(colour = guide_legend(order = 1, nrow = 2, byrow = TRUE, override.aes = list(linewidth = unname(lw)))) +
    scale_x_continuous(breaks = if (sim) waiver() else c(1, 3, 5, 7, 9)) +
    labs(title = if (m == "cov") (if (sim) "Two-group example" else pn) else NULL,
         x = if (m == "width") (if (sim) expression("Bin of " * X[1] * " (midpoint)") else "Lasso prediction (decile)") else NULL,
         y = if (first_col) c(cov = "Coverage", width = "Width")[[m]] else NULL) +
    theme_paper
  # one legend: the Two-Group panel has every method; the others would add a second, partial legend
  if (!sim) g <- g + guides(colour = "none", shape = "none")
  if (m == "cov") {
    g + (if (!is.null(brk)) scale_y_continuous(trans = broken_trans(brk, squeeze), limits = cov_lim,
                                               breaks = seq(brk, 1, by = 0.05))
         else scale_y_continuous(limits = cov_lim))
  } else g + theme(panel.background = element_rect(fill = width_bg, colour = NA))
}

np <- length(panels)
parts <- c(lapply(seq_len(np), function(j) panel_plot(panels[j], "cov",   j == 1)),
           lapply(seq_len(np), function(j) panel_plot(panels[j], "width", j == 1)))
fig <- wrap_plots(parts, ncol = np, byrow = TRUE, heights = c(1, 0.85), guides = "collect") &
  theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = unit(0, "pt"))
dir.create("figures", showWarnings = FALSE)
f_fig <- file.path("figures", sprintf("conf_examples_appendix%s.pdf", tag))
ggsave(f_fig, fig, width = 8, height = 5, bg = "white")
cat("Wrote", f_fig, "\n")