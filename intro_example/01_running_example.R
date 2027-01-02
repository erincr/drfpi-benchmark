########################################
# Sections 1-2: the two-group running example.
# Paper outputs:
#   figures/motivating_example_grid.pdf   Figure 1 (coverage, width and DRF weights)
#   figures/widening.pdf                  Figure 2 (initial interval vs DRF-PI)
#   figures/clusters_example.pdf          Figure 4 (cluster summaries)
#   numbers/section2.txt                  every number quoted in Sections 1-2
# With extra_layouts <- TRUE it also writes versions not in the paper: motivating_example_width.pdf,
#   motivating_example_row.pdf, weights_example.pdf and tables/two_group_coverage.tex.
# Does not use TabPFN. Figures 1 and 2 also show RLCP (Hore and Barber 2025), through method_rlcp in
# R/methods.R, which downloads the authors' code at a pinned commit into external/.
#
# Usage, from the repository root:   Rscript intro_example/01_running_example.R
########################################

library(drf)
library(glmnet)
library(ggplot2)
library(patchwork)
library(data.table)


source("R/load_drfpi.R")   # the drfpi snapshot in drfpi/ (or DRFPI_PATH)
source("R/palette.R")      # method colours and labels

# The paper has one method, DRF-PI. This script still uses two keys of R/palette.R internally:
#   "DRF-PI"    the initial interval (Step 1 only)       shown as "Initial interval"
#   "DRF-PI+"   the final interval (Steps 1 and 2)       shown as "DRF-PI"
# The names shown in every figure, in the table and in numbers/section2.txt are set here.
# Once method_label() in R/palette.R returns these names itself, this block can be deleted.
shown_as <- c("DRF-PI" = "Initial interval", "DRF-PI+" = "DRF-PI", "RLCP" = "RLCP",
              "RLCP-X1" = "RLCP (X1)", "Split" = "Split", "LCP-DRF" = "LCP (DRF)")
method_label_shared <- method_label
method_label <- function(x, ...) {
  key <- as.character(x)
  out <- as.character(method_label_shared(x, ...))
  hit <- key %in% names(shown_as)
  out[hit] <- unname(shown_as[key[hit]])
  out
}
extra_layouts <- FALSE   # TRUE: also save the figures and table not in the paper
dir.create("figures", showWarnings = FALSE)
# everything printed from here on is also written to numbers/section2.txt (the numbers for the text)
dir.create("numbers", showWarnings = FALSE)
sink("numbers/section2.txt", split = TRUE)
cat("Numbers for the two-group example (method section). Written by intro_example/01_running_example.R on",
    format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")

set.seed(1)
level <- 0.9
# Every forest (DRF, and grf for CQR) uses the settings of the simulations and OpenML (Section 4):
# 2,000 trees, min.node.size = 5, honest splitting, and 80% of the data per tree.
forest <- list(num.trees = 2000, min.node.size = 5, honesty = TRUE,
               sample.fraction = 0.8, ci.group.size = 1)
show  <- c("Split", "CQR", "RLCP", "DRF-PI+")   # methods drawn in the figure

# Colours and legend labels of the methods: R/palette.R, shared by every figure in the paper.
# RLCP gets a green (not teal, orange/gold, purple or red, which other methods use) until
# R/palette.R defines it.
if (!"RLCP" %in% names(method_cols)) method_cols[["RLCP"]] <- "#5B8C2A"
# RLCP with an oracle kernel on X1 alone: a lighter green, as a variant of RLCP
if (!"RLCP-X1" %in% names(method_cols)) method_cols[["RLCP-X1"]] <- "#A6C76C"
# localized conformal with the DRF weights as the kernel: vermilion (not used by another method)
if (!"LCP-DRF" %in% names(method_cols)) method_cols[["LCP-DRF"]] <- "#E0622A"
cols_m <- method_cols[show]

# 1. simulate ----------------------------------------------------------------
sim_two_group <- function(n, p = 10) {
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  group <- ifelse(X[, 1] <= 1, 1, 2)
  beta1 <- c(rep(1, p / 2), rep(0, p / 2))
  beta2 <- c(rep(0, p / 2), rep(1, p / 2))
  y <- ifelse(group == 1, X %*% beta1, X %*% beta2) + rnorm(n) / 2
  list(X = X, y = as.numeric(y), group = group)
}
train <- sim_two_group(1000)    # fit base models (lasso, quantile forest)
cal   <- sim_two_group(300)     # calibrate (conformal, CQR, DRF on residuals)
test  <- sim_two_group(10000)  # large test set: smooths the binned curves
m_te  <- ifelse(test$group == 1, rowSums(test$X[, 1:5]), rowSums(test$X[, 6:10]))   # true mean of y

# 2. base model: linear regression fit on the training set ---------------------
fit      <- lm(y ~ ., data = data.frame(y = train$y, train$X))
yhat_cal <- as.numeric(predict(fit, newdata = data.frame(cal$X)))
yhat_te  <- as.numeric(predict(fit, newdata = data.frame(test$X)))

# 3. intervals ---------------------------------------------------------------
res <- do.call(drf_pi, c(list(cal$X, cal$y, yhat_cal, test$X, yhat_te,
                              method = "widen", level = level), forest))

# split conformal: symmetric, constant width, same lasso
r_cal <- cal$y - yhat_cal
n_cal <- length(r_cal)
k_cal <- min(ceiling((n_cal + 1) * level), n_cal)
q_cf  <- sort(abs(r_cal))[k_cal]

# CQR (Romano et al. 2019): quantile forest fit on train, conformalized on cal.
# Forest settings as the DRF (`forest`; grf's quantile forest has no ci.group.size).
qlev <- c((1 - level) / 2, (1 + level) / 2)
qf   <- do.call(grf::quantile_forest, c(list(train$X, train$y, quantiles = qlev),
                                        forest[names(forest) != "ci.group.size"]))
qp_cal  <- predict(qf, cal$X,  quantiles = qlev)$predictions
qp_te   <- predict(qf, test$X, quantiles = qlev)$predictions
E_cal   <- pmax(qp_cal[, 1] - cal$y, cal$y - qp_cal[, 2])
q_cqr   <- sort(E_cal)[k_cal]
cqr_lo  <- qp_te[, 1] - q_cqr
cqr_hi  <- qp_te[, 2] + q_cqr

# RLCP (Hore and Barber 2025): Gaussian kernel on standardized X (method_rlcp in R/methods.R).
# Bandwidth as in the simulations and OpenML experiments (rlcp_bandwidth, R/methods.R): h such that
# the authors' effective sample size estimate (optimum_RLCP_h) equals sqrt(n_train), on the training
# covariates (their "pretraining set"), so the calibration data are not used and RLCP keeps its
# finite-sample guarantee. (They used n_eff = 50 at n = 2000, about sqrt(n).) The random draws are
# made once, with a fixed seed, and R's random-number state is restored afterwards, so this changes
# no other number in the script.
# Placed after CQR: grf draws its seed from R's generator, so running RLCP earlier would
# change the CQR intervals and every number below. Later steps that use random numbers
# (clustering, make_weights_figure) set their own seeds.
source("R/methods.R")        # adjust if the methods file lives elsewhere

neff_target <- sqrt(nrow(train$X))                          # sqrt(n_train), as in the experiments
target_ess  <- median(ess_rows(res$W_te))                    # DRF's median ESS: printed for reference only
sc_rlcp     <- standardize_with(cal$X)
bw_rlcp     <- rlcp_bandwidth(train$X, cal$X, neff_target = neff_target)
stopifnot(all(bw_rlcp$keep))                                 # all 10 covariates vary
h_rlcp      <- bw_rlcp$h
set.seed(2)                  # RLCP draws random localization centres
rl    <- method_rlcp(cal$X, cal$y, yhat_cal, test$X, yhat_te, alpha = 1 - level, h = h_rlcp)
rl_lo <- rl$intervals[, 1]
rl_hi <- rl$intervals[, 2]
cat(sprintf("\n== RLCP: n_eff(h) = %.1f (sqrt(n_train), Hore and Barber's estimate), bandwidth h = %.2f, infinite intervals %.1f%%;",
            neff_target, h_rlcp, 100 * mean(!is.finite(rl_hi))),
    sprintf("median ESS of the DRF weights %.1f ==\n", target_ess))

# RLCP with an "oracle" kernel on X1 alone (the covariate that defines the groups), bandwidth
# chosen the same way (n_eff(h) = sqrt(n_train)). Not in the paper figures: used in the exploration only.
X1_cal <- cal$X[, 1, drop = FALSE]; X1_tr <- train$X[, 1, drop = FALSE]; X1_te <- test$X[, 1, drop = FALSE]
sc_x1  <- standardize_with(X1_cal)
h_x1   <- rlcp_h_for_neff_authors(sc_x1(X1_tr), target = neff_target)
set.seed(3)
rl_x1  <- method_rlcp(X1_cal, cal$y, yhat_cal, X1_te, yhat_te, alpha = 1 - level, h = h_x1)
cat(sprintf("== RLCP, kernel on X1: bandwidth h = %.2f, infinite intervals %.1f%% ==\n",
            h_x1, 100 * mean(!is.finite(rl_x1$intervals[, 2]))))

# Localized conformal prediction (Guan 2023) with the DRF weights as the kernel, in place of
# RLCP's Gaussian kernel: the weighted (1 - alpha) quantile of |r_j| with weights w_j(x) from the
# DRF fit above (res$W_te), plus a point mass at +Inf for the test point. The test point's own
# forest weight is not available from drf, so it is replaced by max_j w_j(x), which it is at least
# as large as. Heuristic: the forest is fit on the calibration data, so there is no finite-sample
# guarantee. Deterministic (no random numbers), so it changes nothing else in this script.
# Not in the paper figures: used in the exploration figure only.
# Move to R/methods.R once settled.
method_lcp_drf <- function(W_te, r_ca, mu_te, alpha) {
  W  <- as.matrix(W_te)
  W  <- W / rowSums(W)                              # rows sum to 1
  o  <- order(abs(r_ca)); a <- abs(r_ca)[o]; W <- W[, o, drop = FALSE]
  w_inf <- apply(W, 1, max)                         # stand-in for the test point's own weight
  P  <- W / (1 + w_inf)                             # calibration mass; the test point has w_inf / (1 + w_inf)
  cp <- t(apply(P, 1, cumsum))                      # cumulative calibration mass, scores sorted
  k  <- rowSums(cp < 1 - alpha) + 1                 # first sorted score reaching 1 - alpha
  q  <- ifelse(k > length(a), Inf, a[pmin(k, length(a))])   # Inf: only the test point's mass reaches it
  list(intervals = cbind(mu_te - q, mu_te + q), point_pred = mu_te)
}
ld    <- method_lcp_drf(res$W_te, cal$y - yhat_cal, yhat_te, alpha = 1 - level)
ld_lo <- ld$intervals[, 1]
ld_hi <- ld$intervals[, 2]
cat(sprintf("== LCP with DRF weights: infinite intervals %.1f%% ==\n", 100 * mean(!is.finite(ld_hi))))

# ---- Exploration only (not in the paper; nothing below changes any figure or saved number) ----
# RLCP with an "oracle" kernel on X1 alone, which is the covariate that defines the groups, and
# RLCP on all covariates at other values of n_eff. Printed with message(), so it goes to the
# console and not to numbers/section2.txt. Set explore_rlcp <- FALSE to skip.
explore_rlcp <- TRUE
if (explore_rlcp) {
  rlcp_summary <- function(name, int, h, ess) {
    cc <- pnorm((int[, 2] - m_te) / 0.5) - pnorm((int[, 1] - m_te) / 0.5)   # exact conditional coverage
    w  <- int[, 2] - int[, 1]
    message(sprintf("%-28s h = %5.2f  n_eff = %5.1f | coverage maj %.3f min %.3f | mean width maj %.2f min %.2f | infinite %.1f%%",
                    name, h, ess,
                    mean(cc[test$group == 1]), mean(cc[test$group == 2]),
                    fmean(w[test$group == 1]), fmean(w[test$group == 2]),
                    100 * mean(!is.finite(w))))
  }
  message("\n== RLCP exploration (console only) ==")
  rlcp_summary("RLCP, all 10 covariates", rl$intervals, h_rlcp, neff_target)
  
  # (1) oracle kernel on X1 (computed above)
  rlcp_summary("RLCP, oracle kernel on X1", rl_x1$intervals, h_x1, neff_target)
  
  # (2) all covariates, other values of n_eff
  for (ess_small in c(50, 10)) {
    h_small <- rlcp_h_for_neff_authors(sc_rlcp(train$X), target = ess_small)
    set.seed(4)
    rl_small <- method_rlcp(cal$X, cal$y, yhat_cal, test$X, yhat_te, alpha = 1 - level, h = h_small)
    rlcp_summary(sprintf("RLCP, all covariates, n_eff %d", ess_small), rl_small$intervals, h_small, ess_small)
  }
}

# 4. long data.table ---------------------------------------------------------
labs_m   <- c("Split", "CQR", "RLCP", "DRF-PI+")

make_dt <- function(name, lo, hi) {
  data.table(method = name, x1 = test$X[, 1], group = test$group,
             cond_cov = pnorm((hi - m_te) / 0.5) - pnorm((lo - m_te) / 0.5),   # exact conditional coverage
             lo = lo - yhat_te, hi = hi - yhat_te)
}
dt <- rbindlist(list(
  make_dt(labs_m[1], yhat_te - q_cf, yhat_te + q_cf),
  make_dt(labs_m[2], cqr_lo, cqr_hi),
  make_dt(labs_m[3], rl_lo, rl_hi),
  make_dt(labs_m[4], res$intervals[, 1], res$intervals[, 2])
))
dt[, method  := factor(method, levels = labs_m)]
setorder(dt, method, x1)

summ <- dt[, .(coverage = round(mean(cond_cov), 3),
               median_width = round(median(hi - lo), 3)),
           by = .(method, group)][order(method, group)]
cat("\n== Introduction and Figure 1 (300 calibration points): coverage and median width by group",
    "('DRF-PI ... nearly half as wide as CQR where the base model is more accurate') ==\n")
print(copy(summ)[, method := method_label(method)])

# marginal coverage over the whole test set, shown in the legend of Figure 1
marg <- dt[, .(marginal = mean(cond_cov)), by = method]
cat("\n== Figure 1 legend: marginal coverage ==\n"); print(marg[, .(method = method_label(method), marginal = round(marginal, 3))])
# where Figure 1 shows it: "box" (a small table in the lower left of the coverage panel) or
# "legend" (after each method's name in the legend)
if (!exists("marg_style")) marg_style <- "box"
# with the box, the box also identifies the colours, so the legend under the figure can go
bottom_legend <- marg_style != "box"
fig1_label <- if (marg_style == "legend") function(x) {
  m <- setNames(marg$marginal, as.character(marg$method))[as.character(x)]
  sprintf("%s  %.1f%%", method_label(x), 100 * m)
} else method_label
fig1_legend_title <- if (marg_style == "legend") "Marginal coverage:" else NULL

# equal-width bins of X1 ------------------------------------------------------
bin_width <- 0.25      # 1 is a multiple of 0.25 from -3, so the group boundary
# (X1 = 1) falls on a bin edge and no bin mixes the groups
x_range   <- c(-3, 3)  # points outside this range are not binned
min_n     <- 50        # drop bins with fewer test points (sparse tails of N(0,1))

brks <- seq(x_range[1], x_range[2], by = bin_width)
dt[, bin := cut(x1, brks, include.lowest = TRUE)]
dt_bin <- dt[method %in% show & !is.na(bin),
             .(x1 = mean(x1), n = .N,
               cov_hat = mean(cond_cov), width = fmean(hi - lo),   # mean over finite widths (RLCP)
               pinf = 100 * mean(!is.finite(hi - lo))),            # % infinite intervals
             by = .(method, bin)][n >= min_n]

# 5. plots -------------------------------------------------------------------
# one sans font via showtext (needs internet); set to NULL for the default font
body_font <- "Source Sans 3"
if (!is.null(body_font)) {      # note: showtext_auto() stays on for the R session
  sysfonts::font_add_google(body_font, "body")
  showtext::showtext_auto()
  showtext::showtext_opts(dpi = 300)
}
fam_body <- if (!is.null(body_font)) "body" else "sans"
ink      <- "#2B2B2B"

shade <- list(
  annotate("rect", xmin = -Inf, xmax = 1,   ymin = -Inf, ymax = Inf, fill = "white"),
  annotate("rect", xmin = 1,    xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey93"),
  annotate("text", x = 0.93, y = -Inf, label = "majority", hjust = 1, vjust = -0.8,
           size = 8 / .pt, colour = "grey40", family = fam_body),
  annotate("text", x = 1.07, y = -Inf, label = "minority", hjust = 0, vjust = -0.8,
           size = 8 / .pt, colour = "grey40", family = fam_body)
)
base_theme <- theme_minimal(base_size = 9, base_family = fam_body) +
  theme(text               = element_text(colour = ink),
        axis.text          = element_text(colour = "grey30"),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.border       = element_rect(colour = "grey55", fill = NA, linewidth = 0.4),
        plot.background    = element_rect(fill = "white", colour = NA),
        plot.title         = element_text(face = "bold", size = 10, hjust = 0,
                                          margin = margin(b = 6)),
        plot.margin        = margin(8, 10, 8, 8),
        legend.position    = "bottom")

# marginal-coverage box: lower left of the coverage panel, in data units (x: X1, y: coverage)
marg_box <- if (marg_style == "box") {
  mb <- marg[match(show, as.character(method))]
  txt_box <- 2.5                                             # text size in the box (mm; was 2.85)
  x0 <- min(dt_bin$x1); x1b <- x0 + 2.5                      # left and right edge of the box (was + 3.6)
  y_top <- 0.8                                               # top of the box (coverage units)
  # yy <- y_top - 0.055 - 0.056 * seq_along(show)              # one row per method
  yy    <- y_top - 0.065 - 0.07 * seq_along(show)  # was 0.055 and 0.056
  box_fill <- "grey95"                                        # fill of the rounded box
  list(annotation_custom(grid::roundrectGrob(r = unit(5, "pt"), gp = grid::gpar(fill = box_fill, col = NA)),
                         xmin = x0 - 0.05, xmax = x1b + 0.05, ymin = min(yy) - 0.04, ymax = y_top),
       annotate("text", x = x0 + 0.08, y = y_top - 0.032, label = "Marginal coverage", hjust = 0,
                size = txt_box, fontface = "bold", colour = ink, family = fam_body),
       annotate("segment", x = x0 + 0.08, xend = x0 + 0.26, y = yy, yend = yy,
                colour = cols_m[show], linewidth = ifelse(show == "DRF-PI+", lw_focus, lw_other) * 1.6),
       annotate("text", x = x0 + 0.30, y = yy, label = method_label(show), hjust = 0,
                size = txt_box, colour = ink, family = fam_body),
       annotate("text", x = x1b - 0.08, y = yy, label = sprintf("%.1f%%", 100 * mb$marginal),
                hjust = 1, size = txt_box, colour = ink, family = fam_body))
} else NULL

pcov <- ggplot(dt_bin, aes(x1, cov_hat, colour = method)) +
  shade +
  geom_hline(yintercept = level, linetype = 2, colour = "grey40") +
  geom_line(aes(linewidth = method == "DRF-PI+")) +
  scale_linewidth_manual(values = c("TRUE" = lw_focus, "FALSE" = lw_other), guide = "none") +
  geom_vline(aes(xintercept = 1), color = "#666666", linetype = "dashed") +
  geom_point(size = 0.8) +
  marg_box +
  scale_colour_manual(values = cols_m, breaks = show, labels = fig1_label, name = fig1_legend_title) +
  coord_cartesian(ylim = c(0.35, 1)) +
  labs(title = "Coverage by group", x = expression(X[1]), y = "Coverage") +
  base_theme

pwid <- ggplot(dt_bin, aes(x1, width, colour = method)) +
  shade +
  geom_line(aes(linewidth = method == "DRF-PI+")) +
  scale_linewidth_manual(values = c("TRUE" = lw_focus, "FALSE" = lw_other), guide = "none") +
  geom_vline(aes(xintercept = 1), color = "#666666", linetype = "dashed") +
  geom_point(size = 0.8) +
  scale_colour_manual(values = cols_m, breaks = show, labels = fig1_label, name = fig1_legend_title) +
  coord_cartesian(ylim = c(0, NA)) +
  labs(title = "Width by group", x = expression(X[1]), y = "Width") +
  base_theme

fig <- (pcov | plot_spacer() | pwid) +
  plot_layout(guides = "collect", widths = c(1, 0.12, 1)) +
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", colour = NA))) &
  theme(legend.position = if (bottom_legend) "bottom" else "none",
        legend.text = element_text(size = 10),
        legend.title = element_text(size = 10, face = "bold"),
        legend.key.spacing.x = unit(16, "pt"))   # space between the methods in the legend   # legend font size (pt); default was ~7
print(fig)
if (extra_layouts) ggsave("figures/motivating_example_width.pdf", fig, width = 8, height = if (bottom_legend) 3 else 2.6, bg = "white")

# =============================================================================
# Figure 3: the initial interval (Step 1) vs DRF-PI (both steps), same data and fits as Figure 1
# =============================================================================
# res was fit with method = "widen", so it holds both intervals:
#   res$basic      key "DRF-PI":  the initial interval (Step 1)
#   res$intervals  key "DRF-PI+": the final interval (Step 2: recalibrated levels, never narrower)
# The keys stay as they are because R/palette.R is indexed by them; the names shown are set
# at the top of this script (shown_as).
fig3_methods <- c("Split", "CQR", "RLCP", "DRF-PI", "DRF-PI+")
cols3   <- method_cols[fig3_methods]
alphas3 <- c("Split" = 0.4, "CQR" = 0.4, "RLCP" = 0.4, "DRF-PI" = 1, "DRF-PI+" = 1)   # baselines faded

dt3 <- rbindlist(list(
  make_dt("Split",           yhat_te - q_cf, yhat_te + q_cf),
  make_dt("CQR",             cqr_lo,         cqr_hi),
  make_dt("RLCP",            rl_lo,          rl_hi),
  make_dt("DRF-PI",          res$basic[, 1],     res$basic[, 2]),
  make_dt("DRF-PI+",         res$intervals[, 1], res$intervals[, 2])))
dt3[, method := factor(method, levels = fig3_methods)]

# numbers for the text: marginal and by-group coverage, mean width
cat("\n== Two-group example (300 calibration points): minority coverage of the initial interval,",
    "DRF-PI, split conformal and CQR; the same intervals as Figure 3 and the table ==\n")
print(dt3[, .(marginal   = round(mean(cond_cov), 3),
              majority   = round(mean(cond_cov[group == 1]), 3),
              minority   = round(mean(cond_cov[group == 2]), 3),
              mean_width = round(fmean(hi - lo), 2),   # over finite widths (RLCP)
              median_width = round(median(hi - lo), 2)), by = method][, method := method_label(method)])

# same equal-width bins of X1 as Figure 1
dt3[, bin := cut(x1, brks, include.lowest = TRUE)]
db3 <- dt3[!is.na(bin), .(x1 = mean(x1), n = .N,
                          cov = mean(cond_cov), width = fmean(hi - lo)),   # mean over finite widths (RLCP)
           by = .(method, bin)][n >= min_n]

# shaded bands: the change from the initial interval to DRF-PI in each bin
rib_of <- function(v) db3[method %in% c("DRF-PI", "DRF-PI+"),
                          .(x1 = mean(x1), lo = min(get(v)), hi = max(get(v))), by = bin]
rib_wid <- rib_of("width")
rib_cov <- rib_of("cov")

# no legend: the coloured rows of group means under the panels name the methods
scl3 <- list(scale_colour_manual(values = cols3, guide = "none"),
             scale_alpha_manual(values = alphas3, guide = "none"))
xr3  <- range(db3$x1)                   # shared by each panel and the numbers below it

p3_cov <- ggplot(db3, aes(x1, cov, colour = method, alpha = method)) +
  shade +
  geom_ribbon(data = rib_cov, aes(x = x1, ymin = lo, ymax = hi),
              fill = cols3[["DRF-PI+"]], alpha = 0.25, inherit.aes = FALSE) +
  geom_hline(yintercept = level, linetype = 2, colour = "grey40") +
  geom_vline(xintercept = 1, colour = "#666666", linetype = "dashed") +
  geom_line(aes(linewidth = method == "DRF-PI+")) +
  scale_linewidth_manual(values = c("TRUE" = lw_focus, "FALSE" = lw_other), guide = "none") + geom_point(size = 0.8) +
  scl3 +
  coord_cartesian(xlim = xr3, ylim = c(0.35, 1)) +
  labs(title = "Coverage", x = expression(X[1]), y = "Coverage") +
  base_theme + theme(plot.margin = margin(8, 10, 0, 8))   # no gap above the numbers

p3_wid <- ggplot(db3, aes(x1, width, colour = method, alpha = method)) +
  shade +
  geom_ribbon(data = rib_wid, aes(x = x1, ymin = lo, ymax = hi),
              fill = cols3[["DRF-PI+"]], alpha = 0.25, inherit.aes = FALSE) +
  geom_vline(xintercept = 1, colour = "#666666", linetype = "dashed") +
  geom_line(aes(linewidth = method == "DRF-PI+")) +
  scale_linewidth_manual(values = c("TRUE" = lw_focus, "FALSE" = lw_other), guide = "none") + geom_point(size = 0.8) +
  scl3 +
  coord_cartesian(xlim = xr3, ylim = c(0, NA)) +
  labs(title = "Width", x = expression(X[1]), y = "Width") +
  base_theme + theme(plot.margin = margin(8, 10, 0, 8))

# group means under each panel: one row per method in its colour, majority values under
# the majority region and minority values under the minority region (the numbers of
# tables/two_group_coverage.tex); method names once, at the left of the coverage block
# numbers under the Figure 2 panels (around line 325)
gm3 <- dt3[, .(cov_1 = mean(cond_cov[group == 1]), cov_2 = mean(cond_cov[group == 2]),
               wid_1 = fmean((hi - lo)[group == 1]), wid_2 = fmean((hi - lo)[group == 2])),
           by = method]
# gm3 <- dt3[, .(cov_1 = mean(cond_cov[group == 1]), cov_2 = mean(cond_cov[group == 2]),
#                wid_1 = mean((hi - lo)[group == 1]), wid_2 = mean((hi - lo)[group == 2])),
#            by = method]
gm3[, row := length(fig3_methods) + 1 - as.integer(method)]   # Split conformal on top
x_grp <- c(0.45, 1.7)                  # under the "majority" and "minority" labels in the panels
txt3  <- 3.2                           # text size of the numbers, names and headers (mm; about 9 pt)
means_block <- function(v, header) {   # header centred over the two columns
  d <- rbind(gm3[, .(method, row, x = x_grp[1], val = get(paste0(v, "_1")))],
             gm3[, .(method, row, x = x_grp[2], val = get(paste0(v, "_2")))])
  g <- ggplot(d, aes(x, row, colour = method)) +
    geom_text(aes(label = sprintf("%.2f", val)), colour = ink, size = txt3, family = fam_body) +   # numbers in black; names carry the colour
    annotate("text", x = x_grp, y = length(fig3_methods) + 1, label = c("majority", "minority"),
             size = txt3, colour = "grey40", family = fam_body) +                    # column labels
    annotate("text", x = mean(x_grp), y = length(fig3_methods) + 2, label = header,
             size = txt3, colour = ink, family = fam_body, fontface = "bold") +
    scale_colour_manual(values = cols3, guide = "none") +
    coord_cartesian(xlim = xr3, ylim = c(0.6, length(fig3_methods) + 2.4), clip = "off") +
    theme_void(base_family = fam_body) + theme(plot.margin = margin(0, 10, 2, 8))
  # method names in their colours, right-aligned just before the first column of numbers
  g + geom_text(data = gm3, aes(x = x_grp[1] - 0.42, y = row, label = method_label(method)),
                hjust = 1, size = txt3, family = fam_body, fontface = "bold")
}
t3_cov <- means_block("cov", "Coverage")   # mean coverage by group
t3_wid <- means_block("wid", "Width")      # mean width by group

fig3 <- wrap_plots(p3_cov, plot_spacer(), p3_wid,
                   t3_cov, plot_spacer(), t3_wid,
                   ncol = 3, widths = c(1, 0.12, 1), heights = c(1, 0.78)) +   # five rows of numbers under the panels
  plot_annotation(theme = theme(plot.background = element_rect(fill = "white", colour = NA)))
print(fig3)
# saved at the printed width (full text width, 6.5 in), so the fonts print at their set sizes
ggsave("figures/widening.pdf", fig3, width = 6.5, height = 3.1, bg = "white")   # paper, Figure 2


# =============================================================================
# Table for Section 2.4: coverage and width by group, from the same intervals as Figure 3
# =============================================================================
# Writes only the tabular; the caption and \label live in the paper:
#   \begin{table}[ht] \centering \input{tables/two_group_coverage.tex} \caption{...} \label{tab:two_group_300} \end{table}

# table (around line 365)
tab <- dt3[, .(marginal = mean(cond_cov),
               cov_maj  = mean(cond_cov[group == 1]),
               cov_min  = mean(cond_cov[group == 2]),
               wid_maj  = fmean((hi - lo)[group == 1]),
               wid_min  = fmean((hi - lo)[group == 2]),
               pct_inf  = round(100 * mean(!is.finite(hi - lo)), 1)),
           by = method][order(method)]
print(copy(tab)[, method := method_label(method)], digits = 3)

# marginal coverage is printed above but not in the table (by group only)
rows <- tab[, sprintf("    %-15s & %.2f & %.2f & %.2f & %.2f \\\\",
                      method_label(method), cov_maj, cov_min, wid_maj, wid_min)]
if (extra_layouts) {
  dir.create("tables", showWarnings = FALSE)
  writeLines(c(
    # booktabs pads above and below each rule, which breaks vertical lines; remove the
    # padding (inside braces, so it only affects this table) and add row spacing instead
    "  {\\setlength{\\aboverulesep}{0pt}\\setlength{\\belowrulesep}{0pt}\\renewcommand{\\arraystretch}{1.25}",
    "  \\small",
    "  \\begin{tabular}{r|cc|cc}",
    "    \\toprule",
    "    & \\multicolumn{2}{c|}{Coverage} & \\multicolumn{2}{c}{Width} \\\\",
    "    \\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
    "    Method & Majority & Minority & Majority & Minority \\\\",
    "    \\midrule",
    rows,
    "    \\bottomrule",
    "  \\end{tabular}}"),
    "tables/two_group_coverage.tex")
  cat("Wrote tables/two_group_coverage.tex\n")
}


# =============================================================================
# Figure 4 and Section 2.5: further uses of the DRF weights, on the same fit (res)
# =============================================================================
# Boosting: res$point_pred = f(x) + DRF-weighted mean residual at x
cat("\n== 'Further uses of the DRF weights', boosting example: test MSE before and after one round ==\n")
mse <- function(pred, g) mean((test$y - pred)[test$group == g]^2)
print(data.table(group   = c("majority", "minority"),
                 base    = round(c(mse(yhat_te, 1), mse(yhat_te, 2)), 2),
                 boosted = round(c(mse(res$point_pred, 1), mse(res$point_pred, 2)), 2)))


make_cluster_figure <- function(
    res,                                  # drf_pi fit (main example)
    k            = 2,
    seed         = 1,                     # spectral clustering uses k-means
    left         = c("scatter", "heatmap"),   # top-left panel
    summary_only = TRUE,                  # TRUE: just the width / bias / ESS row
    cluster_cols = c("#31688E", "#35B779", "#FDE725", "#440154"),  # viridis; one per cluster
    heat_option  = "magma",
    ink          = "#2B2B2B", body_font = "Source Sans 3", bg = "white",
    font_size    = 9,                     # base font size (pt) at the saved size
    file = NULL, fig_width = 8, fig_height = 6) {
  
  left <- match.arg(left)
  stopifnot(length(cluster_cols) >= k)
  cc <- setNames(cluster_cols[seq_len(k)], seq_len(k))
  
  # 1. clusters and summaries ------------------------------------------------------
  decomp <- drf_pi_weight_decomp(res)
  set.seed(seed)
  cl <- spectral_clusters(decomp, k)
  cs <- cluster_summary(decomp, cl)
  x1 <- res$drf_obj$X.orig[, 1]
  n  <- length(cl)
  
  # 2. fonts and theme --------------------------------------------------------------
  if (!is.null(body_font)) {
    sysfonts::font_add_google(body_font, "body")
    showtext::showtext_auto(); showtext::showtext_opts(dpi = 300)
  }
  fam <- if (!is.null(body_font)) "body" else "sans"
  title_theme <- theme(plot.title = element_text(face = "bold", size = font_size + 1, hjust = 0,
                                                 margin = margin(b = 6)))
  base_theme <- theme_minimal(base_size = font_size, base_family = fam) +
    theme(text = element_text(colour = ink),
          axis.text = element_text(colour = "grey30"),
          panel.grid = element_blank(),
          panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.4),
          plot.background = element_rect(fill = bg, colour = NA),
          plot.margin = margin(8, 10, 8, 8)) + title_theme
  
  # 3a. calibration residuals against X1, coloured by cluster -----------------------
  dS <- data.table(x1 = x1, r = res$r, cluster = factor(cl))
  p_scat <- ggplot(dS, aes(x1, r, colour = cluster)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_point(size = 0.9, alpha = 0.6) +
    scale_colour_manual(values = cc, labels = paste("Cluster", seq_len(k)), name = NULL) +
    labs(title = "Residuals by fitted cluster",
         subtitle = "(calibration set)",
         x = expression(X[1]), y = expression("Residual " * (y - hat(f)(x)))) +
    base_theme + theme(legend.position = "none")   # colours are named by the tree leaves
  
  # 3b. heatmap of the symmetrized OOB weights, sorted by cluster then X1 ------------
  o     <- order(cl, x1)
  sizes <- tabulate(cl, k)
  edges_b <- cumsum(sizes)[-k] + 0.5                     # block boundaries
  mids    <- cumsum(sizes) - sizes / 2
  Sm <- decomp$S[o, o]
  dW <- data.table(i = rep(seq_len(n), times = n),
                   j = rep(seq_len(n), each  = n),
                   w = as.vector(Sm))
  clab <- paste("Cluster", seq_len(k))
  
  p_heat <- ggplot(dW, aes(j, i, fill = w)) +
    geom_raster() +
    geom_vline(xintercept = edges_b, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_hline(yintercept = edges_b, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    scale_fill_viridis_c(option = heat_option, direction = -1, trans = "sqrt",
                         name = "Symmetrized OOB weight") +
    guides(fill = guide_colorbar(
      theme = theme(legend.key.width = unit(3, "cm"), legend.key.height = unit(0.25, "cm"),
                    legend.title.position = "top", legend.title = element_text(hjust = 0.5)))) +
    scale_x_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0), breaks = mids, labels = clab) +
    scale_y_reverse(limits = c(n + 0.5, 0.5), expand = c(0, 0), breaks = mids, labels = clab) +
    labs(title = "Out-of-bag weights between calibration points",
         x = expression("Calibration points (sorted by cluster, then " * X[1] * ")"),
         y = NULL) +
    base_theme +
    theme(axis.text.y = element_text(angle = 90, hjust = 0.5), legend.position = "bottom")
  
  # 4. CART tree describing the clusters --------------------------------------------
  rt    <- cs$rule_tree
  frame <- rt$frame
  ids   <- as.numeric(rownames(frame))
  leaf  <- frame$var == "<leaf>"
  lab_n <- labels(rt, digits = 3)                        # split condition leading to each node
  xpos  <- numeric(length(ids)); counter <- 0
  place <- function(id) {
    r <- match(id, ids)
    if (leaf[r]) {
      counter <<- counter + 1; xpos[r] <<- counter
    } else {
      place(2 * id); place(2 * id + 1)
      xpos[r] <<- mean(xpos[match(c(2 * id, 2 * id + 1), ids)])
    }
  }
  place(1)
  nodes <- data.table(id = ids, x = xpos, y = -floor(log2(ids)), leaf = leaf,
                      n = frame$n, cluster = frame$yval)
  nodes[, text := vapply(seq_len(.N), function(r) {
    if (leaf[r]) paste0("Cluster ", cluster[r], "\nn = ", n[r])
    else paste0(gsub("<", " < ", lab_n[match(2 * id[r], ids)]), "?")      # left child = condition true
  }, character(1))]
  nodes[, fill   := ifelse(leaf, cc[as.character(cluster)], "white")]
  nodes[, txtcol := ifelse(leaf, ifelse(cluster == 2 & k == 2, "white", "white"), ink)]
  
  tr_edges <- nodes[id > 1]
  pidx <- match(tr_edges$id %/% 2, nodes$id)
  tr_edges[, `:=`(px = nodes$x[pidx], py = nodes$y[pidx])]
  tr_edges[, `:=`(lab = ifelse(id %% 2 == 0, "yes", "no"),
                  lx  = (px + x) / 2 + ifelse(id %% 2 == 0, -0.12, 0.12),
                  ly  = (py + y) / 2)]
  
  p_tree <- ggplot() +
    geom_segment(data = tr_edges, aes(x = px, y = py, xend = x, yend = y),
                 colour = "grey55", linewidth = 0.4) +
    geom_text(data = tr_edges, aes(x = lx, y = ly, label = lab),
              size = 2.8, colour = "grey40", family = fam) +
    geom_label(data = nodes, aes(x = x, y = y, label = text, fill = fill, colour = txtcol),
               size = 3, family = fam, lineheight = 0.95) +
    scale_fill_identity() + scale_colour_identity() +
    scale_x_continuous(expand = expansion(add = 0.7)) +
    scale_y_continuous(expand = expansion(add = 0.4)) +
    labs(title = "Classification tree predicting fitted cluster") +
    theme_void(base_family = fam) + title_theme +
    theme(plot.background = element_rect(fill = bg, colour = NA),
          plot.margin = margin(8, 10, 8, 8))
  
  # 5. summaries by cluster ----------------------------------------------------------
  # Width: two boxes per cluster, before recalibration (light) and after (DRF-PI, dark), if the
  # fit was recalibrated (res from method = "widen"); bias and ESS: one box per cluster.
  p   <- cs$points
  mts <- c("Width", "Base model bias", "ESS")
  both <- !is.null(p$width_recal)
  long <- rbindlist(list(
    data.table(metric = "Width", cluster = p$cluster, value = p$width, phase = "before"),
    if (both) data.table(metric = "Width", cluster = p$cluster, value = p$width_recal, phase = "after"),
    data.table(metric = "Base model bias", cluster = p$cluster, value = p$bias, phase = "one"),
    data.table(metric = "ESS",             cluster = p$cluster, value = p$ess,  phase = "one")))
  long[, `:=`(metric = factor(metric, levels = mts),
              phase  = factor(phase, levels = c("before", "after", "one")))]
  ref  <- data.table(metric = factor("Base model bias", levels = mts), value = 0)
  dodge <- 0.36                                          # distance between the before and after boxes
  p_sum <- ggplot() +
    geom_hline(data = ref, aes(yintercept = value), linetype = "dashed",
               colour = "grey40", linewidth = 0.3) +
    geom_boxplot(data = long[phase == "one" | !both],
                 aes(cluster, value, fill = cluster),
                 outlier.size = 0.4, linewidth = 0.3, width = 0.6) +
    (if (both) geom_boxplot(data = long[phase != "one"],
                            aes(cluster, value, fill = cluster, alpha = phase,
                                group = interaction(cluster, phase)),
                            position = position_dodge(width = dodge),
                            outlier.size = 0.3, linewidth = 0.3, width = 0.32)) +
    scale_fill_manual(values = cc, guide = "none") +
    scale_alpha_manual(values = c(before = 0.35, after = 1), guide = "none") +
    scale_x_discrete(labels = paste0(seq_len(k), "\nn = ", tabulate(cl, k))) +
    facet_wrap(~ metric, scales = "free_y", nrow = 1, drop = FALSE) +
    labs(title = if (summary_only) NULL else "Summaries by fitted cluster (out-of-bag, calibration points)",
         x = "Fitted cluster", y = NULL,
         caption = if (both) "Widths shown for each cluster before and after recalibration") +
    base_theme +
    theme(strip.text = element_text(face = "bold", hjust = 0, size = font_size + 1),
          axis.text = element_text(colour = "grey30", size = font_size),
          panel.spacing = unit(1, "lines"),
          plot.caption = element_text(hjust = 0, size = 0.85 * font_size, colour = "grey30",
                                      margin = margin(t = 2)),
          plot.caption.position = "plot")
  
  # 6. assemble ----------------------------------------------------------------------
  if (summary_only) {
    fig <- p_sum
  } else {
    p_left <- if (left == "scatter") p_scat else p_heat
    top <- (p_left | p_tree) + plot_layout(widths = c(1.15, 1))
    fig <- (top / p_sum) + plot_layout(heights = c(1.3, 1)) +
      plot_annotation(theme = theme(plot.background = element_rect(fill = bg, colour = NA)))
  }
  if (!is.null(file)) ggsave(file, fig, width = fig_width, height = fig_height, bg = bg)
  fig
}

# ---- clustering settings: used by both the numbers and the figure below ----
k_cl    <- 3      # number of clusters: the eigenvalues (plot(decomp)) level off after the third
seed_cl <- 1      # spectral clustering uses k-means, so the seed matters

decomp <- drf_pi_weight_decomp(res)      # OOB weights between calibration points
set.seed(seed_cl)
cl <- spectral_clusters(decomp, k_cl)    # one cluster label per calibration point
cs <- cluster_summary(decomp, cl)        # cs$points: width, bias, ESS per point; cs$rules: tree rules


# numbers for the text: clustering example
cat("\n== 'Further uses of the DRF weights', clustering example: agreement with the true groups,",
    "tree rules, and median width and ESS by cluster ==\n")
tab_cl <- table(cluster = cl, group = cal$group)
print(tab_cl)
# each cluster is matched to the true group most of its points belong to (works for any k)
cat(sprintf("Agreement of clusters with the true groups: %.1f%%\n",
            100 * sum(apply(tab_cl, 1, max)) / length(cl)))
cat("Classification tree rules for the clusters:\n")
print(cs$rules)
print(as.data.table(cs$points)[, .(n = .N, share = round(.N / length(cl), 2),
                                   median_width = round(median(width), 2),
                                   median_bias  = round(median(bias), 2),
                                   median_ess   = round(median(ess))), by = cluster][order(cluster)])

# Figure 4 (same k and seed, so the same clusters as the numbers above)
# saved at the printed width (\linewidth, about 6.5 in), so font_size is the printed size in pt
fig4 <- make_cluster_figure(res, k = k_cl, seed = seed_cl, font_size = 10.5)
print(fig4)
ggsave("figures/clusters_example.pdf", fig4, width = 6.5, height = 6.5 * 2.6 / 8, bg = "white")   # same shape as the old 8 x 2.6


# =============================================================================
# Figure 2: DRF weights, and the width and coverage of the interval after each step of DRF-PI
# (Step 1: initial interval; Step 2: final interval), with 300 calibration points as in Figures 1 and 3

make_weights_figure <- function(
    n_show        = 300,    # test points drawn (evenly spaced in X1 rank)
    cov_window    = 400,    # local coverage uses this many test points around each drawn row
    width_window  = cov_window,   # local median width over this many test points; 1 for each point's own width
    level         = 0.9,
    n_train       = 1000,
    n_cal         = 300,     # as in Figures 1 and 3
    n_test        = 10000,
    p             = 10,
    num_trees     = 2000,
    min_node_size = 5,
    sample_fraction = 0.8,  # share of the data each tree sees, as in the other figures
    seed          = 1,
    heat_option   = "magma",   # viridis palette for the weights
    col_init      = method_cols[["DRF-PI"]],    # line of the initial interval (Step 1), as in Figure 3
    col_final     = method_cols[["DRF-PI+"]],   # line of the final interval (Step 2); also the band between the two
    shade_col     = "grey85",  # fill from 0 to the initial width
    ink           = "#2B2B2B",
    font_family   = "sans",    # used if google_font is NULL
    google_font   = "Source Sans 3",   # as in the other figures; needs showtext + internet. NULL for font_family
    file          = NULL,      # e.g. "weights_example.pdf"
    show_residuals = FALSE,    # TRUE adds a panel (a): calibration residuals vs X1
    fig_width     = if (show_residuals) 11 else 9,   # intro figure is 8 in wide
    fig_height    = 3.6) {
  
  # 1. data and base model (same order of random draws as the intro figure) ---
  set.seed(seed)
  train <- sim_two_group(n_train, p)
  cal   <- sim_two_group(n_cal, p)
  test  <- sim_two_group(n_test, p)
  
  fit      <- lm(y ~ ., data = data.frame(y = train$y, train$X))
  yhat_cal <- as.numeric(predict(fit, newdata = data.frame(cal$X)))
  yhat_te  <- as.numeric(predict(fit, newdata = data.frame(test$X)))
  
  # 2. test points to draw: evenly spaced in X1 rank (no random numbers used) ---
  o_te <- order(test$X[, 1])
  idx  <- o_te[round(seq(1, n_test, length.out = n_show))]
  
  # 3. both intervals at those points: res$basic (Step 1) and res$intervals (Step 2) ---
  # all test points (needed for coverage); only n_show rows are drawn in the heatmap
  res <- drf_pi(cal$X, cal$y, yhat_cal, test$X, yhat_te, method = "widen",
                level = level, honesty = TRUE,
                num.trees = num_trees, min.node.size = min_node_size,
                sample.fraction = sample_fraction, ci.group.size = 1)
  
  o_cal <- order(cal$X[, 1])
  W     <- res$W_te[idx, o_cal]                      # n_show x n_cal, both sorted by X1
  g_te  <- test$group[idx]
  g_cal <- cal$group[o_cal]
  
  # the two intervals: after Step 1 (res$basic) and after Step 2 (res$intervals)
  ints <- list(init = res$basic, final = res$intervals)
  m_te <- ifelse(test$group == 1, rowSums(test$X[, 1:(p / 2)]), rowSums(test$X[, (p / 2 + 1):p]))
  pos  <- match(idx, o_te)                           # rank of each drawn point in X1
  # value at each drawn row: `fun` of v over the `window` test points (in X1 order) centred on it
  local_stat <- function(v, window, fun) {
    if (window <= 1) return(v[idx])
    h  <- round(window / 2)
    vs <- v[o_te]
    vapply(pos, function(k) fun(vs[max(1, k - h):min(n_test, k + h)]), numeric(1))
  }
  # exact conditional coverage P(lo <= Y <= hi | X = x) and width, at every test point
  cc_all  <- lapply(ints, function(I) pnorm((I[, 2] - m_te) / 0.5) - pnorm((I[, 1] - m_te) / 0.5))
  wid_all <- lapply(ints, function(I) I[, 2] - I[, 1])
  loc_cov <- lapply(cc_all,  local_stat, window = cov_window,   fun = mean)     # local coverage
  loc_wid <- lapply(wid_all, local_stat, window = width_window, fun = median)   # local median width
  
  cat(sprintf("\n== Figure 2 (weights_example.pdf, %s calibration points): after Step 1 and after Step 2 ==\n",
              format(n_cal, big.mark = ",")))
  step_lab <- c(init = "Step 1 (initial interval)", final = "Step 2 (final interval)")
  for (s in names(ints)) {
    cat(sprintf("%s: coverage over all test points: majority %.3f, minority %.3f\n", step_lab[[s]],
                mean(cc_all[[s]][test$group == 1]), mean(cc_all[[s]][test$group == 2])))
    cat(sprintf("%s: mean width over all test points: majority %.2f, minority %.2f\n", step_lab[[s]],
                mean(wid_all[[s]][test$group == 1]), mean(wid_all[[s]][test$group == 2])))
    cat(sprintf("%s: lowest local coverage in the right panel: %.3f, at x1 = %.2f\n", step_lab[[s]],
                min(loc_cov[[s]]), test$X[idx[which.min(loc_cov[[s]])], 1]))
  }
  
  # share of weight on same-group calibration points, by group (for the text)
  same <- c(mean(rowSums(W[g_te == 1, g_cal == 1, drop = FALSE])),
            mean(rowSums(W[g_te == 2, g_cal == 2, drop = FALSE])))
  cat(sprintf("Share of weight on same-group calibration points: majority %.0f%%, minority %.0f%%\n",
              100 * same[1], 100 * same[2]))
  
  # block boundaries and midpoints (in sorted positions)
  nb_cal <- sum(g_cal == 1);  nb_te <- sum(g_te == 1)
  mids_x <- c(nb_cal / 2, nb_cal + (n_cal - nb_cal) / 2)
  mids_y <- c(nb_te / 2,  nb_te + (n_show - nb_te) / 2)
  grp_lab <- c("Majority", "Minority")
  
  if (!is.null(google_font)) {      # note: showtext_auto() stays on for the R session
    sysfonts::font_add_google(google_font, "paperfont")
    showtext::showtext_auto()
    showtext::showtext_opts(dpi = 300)
    font_family <- "paperfont"
  }
  
  # theme of the other figures: bold left-aligned titles, no grid
  base_theme <- theme_minimal(base_size = 9, base_family = font_family) +
    theme(text             = element_text(colour = ink),
          axis.text        = element_text(colour = "grey30"),
          panel.grid       = element_blank(),
          plot.background  = element_rect(fill = "white", colour = NA),
          plot.title       = element_text(face = "bold", size = 10, hjust = 0, margin = margin(b = 6)),
          plot.margin      = margin(4, 8, 4, 4),
          legend.position  = "bottom")
  border <- theme(panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.4))
  
  ylim_rows <- c(n_show + 0.5, 0.5)
  # "majority" at the top row and "minority" at the bottom row of a side panel
  grp_text <- function(x, hjust_top, hjust_bottom = hjust_top) list(
    annotate("text", x = x[1], y = 1,      label = "majority", hjust = hjust_top,    vjust = 1.6,
             size = 2.8, colour = "grey40", family = font_family),
    annotate("text", x = x[2], y = n_show, label = "minority", hjust = hjust_bottom, vjust = -0.8,
             size = 2.8, colour = "grey40", family = font_family))
  
  # left: heatmap of the weights ------------------------------------------------
  dW <- data.table(i = rep(seq_len(n_show), times = n_cal),
                   j = rep(seq_len(n_cal),  each  = n_show),
                   w = as.vector(W))
  
  p_heat <- ggplot(dW, aes(j, i, fill = w)) +
    geom_raster() +
    geom_vline(xintercept = nb_cal + 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_hline(yintercept = nb_te  + 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    scale_fill_viridis_c(option = heat_option, direction = -1, trans = "sqrt",
                         breaks = c(0, 0.01, 0.02, 0.04),
                         name = expression(hat(w)[j](x))) +
    guides(fill = guide_colorbar(barwidth = unit(5, "cm"), barheight = unit(0.3, "cm"))) +
    scale_x_continuous(limits = c(0.5, n_cal + 0.5), expand = c(0, 0),
                       breaks = mids_x, labels = grp_lab) +
    scale_y_reverse(limits = ylim_rows, expand = c(0, 0),
                    breaks = mids_y, labels = grp_lab) +
    labs(title = "DRF weights from the test to the calibration set",
         x = expression("Calibration points (sorted by " * X[1] * ")"),
         y = expression("Test points (sorted by " * X[1] * ")")) +
    base_theme +
    theme(axis.text.y = element_text(angle = 90, hjust = 0.5))
  
  # side panels: both intervals at the same rows -- after Step 1 (initial) and after Step 2 (final).
  # The band between the two lines is the change made by Step 2. Colours and names as in Figure 3.
  step_keys  <- c(init = "DRF-PI", final = "DRF-PI+")       # keys of R/palette.R
  step_scale <- scale_colour_manual(values = setNames(c(col_init, col_final), step_keys),
                                    breaks = unname(step_keys), labels = method_label, name = NULL)
  side_dt <- function(v) rbindlist(lapply(names(step_keys), function(s)
    data.table(i = seq_len(n_show), step = step_keys[[s]], value = v[[s]], g = g_te)))
  band_dt <- function(v) data.table(i = seq_len(n_show),
                                    lo = pmin(v$init, v$final), hi = pmax(v$init, v$final))
  
  # middle: interval width at the same rows; grey from 0 to the initial width -------
  dwid <- side_dt(loc_wid)
  dw0  <- data.table(i = seq_len(n_show), w0 = loc_wid$init)
  
  p_wid <- ggplot(dwid, aes(y = i)) +
    geom_ribbon(data = dw0, aes(xmin = 0, xmax = w0), fill = shade_col, orientation = "y") +
    geom_ribbon(data = band_dt(loc_wid), aes(xmin = lo, xmax = hi), fill = col_final, alpha = 0.25,
                orientation = "y") +
    geom_hline(yintercept = nb_te + 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_path(aes(x = value, colour = step, group = interaction(step, g)), linewidth = 0.4) +
    step_scale +
    grp_text(c(Inf, 0), hjust_top = 1.1, hjust_bottom = -0.1) +
    scale_y_reverse(limits = ylim_rows, expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(title = "Width", x = if (width_window > 1) "Median width" else "Width", y = NULL) +
    base_theme + border +
    theme(axis.text.y = element_blank())
  
  # right: local coverage of both intervals at the same rows, with the target -------
  dcov    <- side_dt(loc_cov)
  cov_lim <- c(min(0.8, unlist(loc_cov)), 1)
  
  p_cov <- ggplot(dcov, aes(y = i)) +
    geom_ribbon(data = band_dt(loc_cov), aes(xmin = lo, xmax = hi), fill = col_final, alpha = 0.25,
                orientation = "y") +
    geom_hline(yintercept = nb_te + 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_vline(xintercept = level, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
    geom_path(aes(x = value, colour = step, group = interaction(step, g)), linewidth = 0.4) +
    step_scale +
    grp_text(c(cov_lim[1], cov_lim[1]), hjust_top = -0.1) +
    annotate("text", x = level - 0.05, y = n_show * 0.45, label = "90%\ntarget", lineheight = 0.9,
             size = 2.8, colour = "grey30", family = font_family) +
    annotate("segment", x = level - 0.025, xend = level - 0.003, y = n_show * 0.45, yend = n_show * 0.45,
             colour = "grey30", linewidth = 0.3, arrow = arrow(length = unit(0.1, "cm"), type = "closed")) +
    scale_y_reverse(limits = ylim_rows, expand = c(0, 0)) +
    scale_x_continuous(limits = cov_lim, breaks = c(0.8, 0.9, 1), expand = expansion(mult = c(0, 0.05))) +
    labs(title = "Coverage", x = "Coverage", y = NULL) +
    base_theme + border +
    theme(axis.text.y = element_blank())
  
  # (a) calibration residuals vs X1 (Steps 1-2) ----------------------------------
  d_res <- data.table(x1 = cal$X[, 1], r = res$r)
  p_res <- ggplot(d_res, aes(x1, r)) +
    annotate("rect", xmin = 1, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
    geom_point(size = 0.7, alpha = 0.6, colour = "grey25") +
    annotate("text", x = 1, y = -Inf, label = "majority", hjust = 1.2,  vjust = -0.8,
             size = 3.5, colour = "grey40") +
    annotate("text", x = 1, y = -Inf, label = "minority", hjust = -0.2, vjust = -0.8,
             size = 3.5, colour = "grey40") +
    labs(title = "Calibration residuals", x = expression(X[1]), y = expression(r[i])) +
    base_theme + border
  
  fig <- if (show_residuals) {
    (p_res | p_heat | p_wid | p_cov) + plot_layout(widths = c(2.2, 3, 1, 1), guides = "collect")
  } else {
    (p_heat | p_wid | p_cov) + plot_layout(widths = c(3, 1, 1), guides = "collect")
  }
  fig <- fig & theme(legend.position = "bottom", legend.justification = "left",
                     legend.title.position = "left", legend.title = element_text(margin = margin(r = 8)))
  if (!is.null(file)) ggsave(file, fig, width = fig_width, height = fig_height, bg = "white")
  fig
}

fig2 <- make_weights_figure()   # defaults: seed 1, n_train = 1000, n_cal = 300, n_test = 10000, 2000 trees
print(fig2)
if (extra_layouts) ggsave("figures/weights_example.pdf", fig2, width = 9, height = 3.6, bg = "white")

# Options:
# make_weights_figure(n_show = 500)               # more test points
# make_weights_figure(heat_option = "viridis")    # other palette
# make_weights_figure(width_window = 1)           # each point's own width, not the local median
# make_weights_figure(n_cal = 1000)               # the earlier 1,000-point setting

########################################

########################################
# New Figure 1:

n_show <- 300                                     # test points drawn, evenly spaced in X1 rank
o_te   <- order(test$X[, 1])
idx    <- o_te[round(seq(1, nrow(test$X), length.out = n_show))]
o_cal  <- order(cal$X[, 1])
W      <- res$W_te[idx, o_cal]                    # n_show x n_cal, both sorted by X1
g_te   <- test$group[idx]
g_cal  <- cal$group[o_cal]

# numbers for the caption: weight on same-group calibration points (all test points)
same_grp <- c(majority = mean(rowSums(res$W_te[test$group == 1, cal$group == 1, drop = FALSE])),
              minority = mean(rowSums(res$W_te[test$group == 2, cal$group == 2, drop = FALSE])))
cat("\n== Figure 1(c): average share of weight on same-group calibration points ==\n")
print(round(100 * same_grp, 1))

nb_cal <- sum(g_cal == 1); nb_te <- sum(g_te == 1)
mids_x <- c(nb_cal / 2, nb_cal + (length(o_cal) - nb_cal) / 2)
mids_y <- c(nb_te / 2,  nb_te + (n_show - nb_te) / 2)
grp_lab <- c("Majority", "Minority")

dW <- data.table(i = rep(seq_len(n_show), times = ncol(W)),
                 j = rep(seq_len(ncol(W)), each = n_show),
                 w = as.vector(W))

p_heat1 <- ggplot(dW, aes(j, i, fill = w)) +
  geom_raster() +
  geom_vline(xintercept = nb_cal + 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  geom_hline(yintercept = nb_te  + 0.5, linetype = "dashed", colour = "grey40", linewidth = 0.3) +
  scale_fill_viridis_c(option = "magma", direction = -1, trans = "sqrt",
                       breaks = c(0, 0.01, 0.02, 0.04), name = expression(hat(w)[j](x))) +
  guides(fill = guide_colorbar(barwidth = unit(0.25, "cm"), barheight = unit(2, "cm"))) +
  scale_x_continuous(limits = c(0.5, ncol(W) + 0.5), expand = c(0, 0),
                     breaks = mids_x, labels = grp_lab) +
  scale_y_reverse(limits = c(n_show + 0.5, 0.5), expand = c(0, 0),
                  breaks = mids_y, labels = grp_lab) +
  labs(title = "DRF weights",
       x = expression("Calibration points (sorted by " * X[1] * ")"),
       y = expression("Test points (sorted by " * X[1] * ")")) +
  base_theme +
  theme(panel.grid = element_blank(),
        axis.text.y = element_text(angle = 90, hjust = 0.5),
        legend.position = "right")

no_leg <- theme(legend.position = "none")
fig <- (pcov + labs(title = "Coverage") + no_leg |
          pwid + labs(title = "Width") + no_leg |
          p_heat1) +
  plot_layout(widths = c(1, 1, 1.15)) +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")",
                  theme = theme(plot.background = element_rect(fill = "white", colour = NA)))
print(fig)
if (extra_layouts) ggsave("figures/motivating_example_width.pdf", fig, width = 10, height = 3, bg = "white")

sink()   # end of numbers/section2.txt
cat("Wrote numbers/section2.txt\n")

# p_heat_b <- p_heat1 +
#   scale_fill_viridis_c(option = "magma", direction = -1, trans = "sqrt",
#                        breaks = range(dW$w), labels = c("low", "high"),
#                        name = "Weight") +
#   guides(fill = guide_colorbar(barwidth = unit(2.5, "cm"), barheight = unit(0.2, "cm"),
#                                title.position = "left", title.vjust = 0.9,
#                                ticks = FALSE)) +
#   theme(legend.position = "bottom", legend.margin = margin(t = -4))

p_heat_b <- p_heat1 +
  scale_fill_viridis_c(option = "magma", direction = -1, trans = "sqrt",
                       breaks = range(dW$w), labels = c("low", "high"),
                       name = "Weight") +
  guides(fill = guide_colorbar(barwidth = unit(0.2, "cm"), barheight = unit(2.5, "cm"),
                               title.position = "top", ticks = FALSE)) +
  theme(legend.position = "right", legend.margin = margin(l = -2))

no_leg <- theme(legend.position = "none")
pa <- pcov + labs(title = NULL, x = NULL) + no_leg +
  theme(axis.text.x = element_blank(), plot.margin = margin(4, 10, 2, 8))
pb <- pwid + labs(title = NULL, x = NULL) + no_leg +
  theme(axis.text.x = element_blank(), plot.margin = margin(2, 10, 2, 8))
# under (b): % of RLCP intervals that are infinite in each bin (as in the simulation and OpenML figures)
pb_inf <- ggplot(dt_bin[method == "RLCP"], aes(x1, pinf)) +
  shade[1:2] +                      # the grey minority region, without the group labels
  geom_vline(xintercept = 1, colour = "#666666", linetype = "dashed") +
  geom_segment(aes(xend = x1, y = 0, yend = pinf), colour = cols_m[["RLCP"]], linewidth = 1.6, lineend = "butt") +
  coord_cartesian(xlim = range(dt_bin$x1)) +
  scale_y_continuous(limits = c(0, NA), breaks = function(l) { p <- pretty(c(0, l[2]), n = 3); c(0, max(p[p <= l[2]])) },
                     labels = function(v) paste0(v, "%"), expand = expansion(mult = c(0, 0.12))) +
  labs(x = expression(X[1]), y = "RLCP\ninfinite") +
  base_theme + theme(plot.margin = margin(2, 10, 8, 8))

tags <- plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")",
                        theme = theme(plot.background = element_rect(fill = "white", colour = NA)))


fig_grid <- ((pa / pb / pb_inf + plot_layout(heights = c(2, 1, 0.22))) | p_heat_b) +
  # plot_layout(widths = c(1, 1.4)) +
  plot_layout(widths = c(1.2, 1)) +
  plot_annotation(tag_levels = list(c("(a)", "(b)", "", "(c)")),
                  theme = theme(plot.background = element_rect(fill = "white", colour = NA)))
ggsave("figures/motivating_example_grid.pdf", fig_grid, width = 6.5, height = 3.0, bg = "white")

print(fig_grid)
