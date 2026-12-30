########################################
# Interval methods, shared by simulations/03_simulations.R, openml/04_openml.R and the TCGA notebooks.
#
#   method_split           split conformal, |y - mu(x)| scores                       (Lei et al. 2018)
#   method_local_grf       locally weighted split conformal; scale model = grf regression forest
#                          on |D_train residuals|
#   method_cqr_grf         CQR with a grf quantile forest on (X, y) of D_train         (Romano et al. 2019)
#   method_rlcp            RLCP (Hore and Barber 2025), the authors' RLCP() pinned below;
#                          Gaussian kernel on standardized X, scores |y - mu(x)|
#   method_tabpfn          TabPFN fitted to the D_cal residuals; its alpha/2 and 1 - alpha/2
#                          quantiles added to mu(x) (no conformal step)
#   method_drf_both        DRF-PI, DRF-PI+ and DRF-PI-oob from one DRF on all of D_cal (also returns the fit)
#   oob_conformalize       the out-of-bag conformal step behind DRF-PI-oob
#   method_drf_conf        DRF-PI conformalized on a split of D_cal (DRF on half A, CQR step on half B)
#   method_drf_conf_extra  DRF-PI conformalized on n extra points (simulations only)
#
# Every method returns list(intervals = <n_test x 2 matrix>, point_pred = <n_test vector>).
# Every forest uses the settings in `forest` (set by the calling script), e.g.
#   forest <- list(num.trees = 2000, min.node.size = 5, honesty = TRUE,
#                  sample.fraction = 0.8, ci.group.size = 1)
# Each forest function gets the entries it accepts (grf's quantile_forest has no ci.group.size).
# Needs grf, drfpi (drf_pi, wq_rows; R/load_drfpi.R), mvtnorm (for RLCP) and, for TabPFN,
# reticulate with tabpfn.
#
# RLCP: call method_rlcp_neff(), which chooses the bandwidth h with rlcp_bandwidth() and then
# runs method_rlcp(). Target: effective sample size sqrt(n_train) on the D_train covariates.
# For thousands of covariates (TCGA), pass rlcp_fun = method_rlcp_iso.
########################################

# ============================================================
# RLCP code: the authors' utils/methods.R 
# ============================================================
rlcp_commit <- "89dd18becb1d5120534cbdc92da18487a65fbf95"
if (!exists("rlcp_file")) rlcp_file <- "external/RLCP_methods.R"   # set it first when not run from the root (TCGA)
if (!file.exists(rlcp_file)) {
  dir.create("external", showWarnings = FALSE)
  download.file(sprintf("https://raw.githubusercontent.com/rohanhore/RLCP/%s/utils/methods.R",
                        rlcp_commit), rlcp_file)
}
library(mvtnorm)                                # their code calls rmvnorm/dmvnorm
rlcp_env <- new.env()
sys.source(rlcp_file, envir = rlcp_env)

# Faster smoothed_weighted_quantile for RLCP (on unless rlcp_fast is FALSE before this file is
# sourced; tested match the authors' version on 8 OpenML splits, 5,713 test points). 
# The authors' version computes each p-value as sum(w_tilde[i:(n-1)]), a fresh sum of the
# tail for every i: O(n_cal^2) per test point. This copy is the same function line for line, except
# that those tail sums come from one reverse cumulative sum (O(n_cal)). 
rlcp_smoothed_weighted_quantile_fast <- function(v, alpha, w, indices) {
  w = w / sum(w)
  U = runif(1, min = 0, max = 1)
  v_tilde = v
  w_tilde = rep(0, length(v))
  for (i in 1:length(v)) {
    w_tilde[i] = sum(w[indices[[i]]])
  }
  n = length(v_tilde)
  p_values = rep(0, n)
  if (n > 1) p_values[1:(n - 1)] = rev(cumsum(rev(w_tilde[1:(n - 1)]))) + U * (tail(w_tilde, 1))
  p_values[n] = U * (tail(w_tilde, 1))
  if (sum((p_values > alpha)) > 0) {
    id = max(which(p_values > alpha))
    quantile = v_tilde[id]
    if (id < n - 1) { closed = (sum(w_tilde[(id + 1):(n - 1)]) + U * (w_tilde[id] + tail(w_tilde, 1)) > alpha) }
    if (id == n) { closed = FALSE }
    if (id == n - 1) { closed = (U * (w_tilde[id] + tail(w_tilde, 1)) > alpha) }
  } else { quantile = -Inf; closed = FALSE }
  return(c(quantile, closed))
}
rlcp_smoothed_weighted_quantile_orig <- rlcp_env$smoothed_weighted_quantile
rlcp_use_fast <- function(on = TRUE)
  assign("smoothed_weighted_quantile",
         if (on) rlcp_smoothed_weighted_quantile_fast else rlcp_smoothed_weighted_quantile_orig,
         envir = rlcp_env)
if (!exists("rlcp_fast")) rlcp_fast <- TRUE    # FALSE: the authors' original (same intervals, slower)
rlcp_use_fast(isTRUE(rlcp_fast))

# ============================================================
# Helpers
# ============================================================
# split conformal quantile of the scores s: the ceiling((1 - alpha)(n + 1))-th smallest;
# Inf if there are too few scores for that
conf_q <- function(s, alpha) {
  k <- ceiling((1 - alpha) * (length(s) + 1))
  if (k > length(s)) Inf else sort(s)[k]
}

# CQR score: how far y falls outside [lo, hi] (negative inside)
cqr_score <- function(int, y) pmax(int[, 1] - y, y - int[, 2])

# CQR step: move both ends of the test intervals out by Q, the conformal quantile of
# the scores on the cf points. Returns both versions:
#   conf        Q as is (negative Q shrinks the intervals)
#   conf_widen  max(Q, 0): never narrower than the input intervals
conformalize <- function(int_cf, y_cf, int_te, alpha) {
  Q <- conf_q(cqr_score(int_cf, y_cf), alpha)
  out <- function(Q) cbind(int_te[, 1] - Q, int_te[, 2] + Q)
  list(conf = out(Q), conf_widen = out(max(0, Q)))
}

# TRUE for the test points inside their interval
covered_of <- function(r, y) {
  if (!is.null(r$covered)) return(as.logical(r$covered))
  y >= r$intervals[, 1] & y <= r$intervals[, 2]
}

# the entries of `forest` that the forest function fn accepts
forest_args <- function(fn) forest[names(forest) %in% names(formals(fn))]

# effective sample size of each row of a weight matrix whose rows sum to 1
ess_rows <- function(W) 1 / rowSums(W^2)

# returns a function that standardizes covariates with the column means/sds of X
# (constant columns are left unscaled)
standardize_with <- function(X) {
  m <- colMeans(X); s <- apply(X, 2, sd); s[!is.finite(s) | s == 0] <- 1
  function(Z) sweep(sweep(as.matrix(Z), 2, m), 2, s, "/")
}

# ============================================================
# Split, Local, CQR
# ============================================================
method_split <- function(mu_ca, y_ca, mu_te, alpha) {
  Q <- conf_q(abs(y_ca - mu_ca), alpha)
  list(intervals = cbind(mu_te - Q, mu_te + Q), point_pred = mu_te)
}

# Locally weighted split conformal: scale model = grf regression forest on |D_train residuals|
method_local_grf <- function(X_tr, y_tr, mu_tr, X_ca, y_ca, mu_ca, X_te, mu_te, alpha) {
  rf <- do.call(grf::regression_forest, c(list(X_tr, abs(y_tr - mu_tr)), forest_args(grf::regression_forest)))
  s_ca <- predict(rf, X_ca)$predictions
  s_te <- predict(rf, X_te)$predictions
  Q <- conf_q(abs(y_ca - mu_ca) / s_ca, alpha)
  list(intervals = cbind(mu_te - Q * s_te, mu_te + Q * s_te), point_pred = mu_te)
}

# CQR (Romano et al. 2019): grf quantile forest on D_train, conformalized on D_cal
method_cqr_grf <- function(X_tr, y_tr, X_ca, y_ca, X_te, alpha) {
  qs <- c(alpha / 2, 1 - alpha / 2)
  qf <- do.call(grf::quantile_forest, c(list(X_tr, y_tr, quantiles = qs), forest_args(grf::quantile_forest)))
  q_ca <- predict(qf, X_ca, quantiles = qs)$predictions
  q_te <- predict(qf, X_te, quantiles = qs)$predictions
  Q <- conf_q(pmax(q_ca[, 1] - y_ca, y_ca - q_ca[, 2]), alpha)
  list(intervals = cbind(q_te[, 1] - Q, q_te[, 2] + Q), point_pred = rowMeans(q_te))
}

# ============================================================
# RLCP (Hore and Barber 2025)
# ============================================================
# Interval mu(x) +/- q(x), with q(x) from the authors' RLCP() (rlcp_env, loaded above).
# Covariates are standardized with D_cal means/sds; h is the bandwidth on that scale.
# q(x) is Inf when the test point's own kernel weight dominates (infinite interval);
# count these rather than dropping them. RLCP() draws random numbers: set a seed per run.
method_rlcp <- function(X_ca, y_ca, mu_ca, X_te, mu_te, alpha, h) {
  sc  <- standardize_with(X_ca)
  # RLCP() also scores coverage from test scores; we compute coverage from the intervals
  # like every other method, so its test scores are placeholders
  res <- rlcp_env$RLCP(sc(X_ca), abs(y_ca - mu_ca), sc(X_te), rep(0, nrow(X_te)),
                       "gaussian", h, alpha)
  q <- res[, "score_threshold"]
  list(intervals = cbind(mu_te - q, mu_te + q), point_pred = mu_te)
}

# RLCP for thousands of covariates (TCGA): the same method as method_rlcp with the Gaussian kernel,
# written for that kernel. The authors' RLCP() draws each centre with rmvnorm and weights with dmvnorm,
# both with a d x d covariance per test point, and normalizes densities that underflow to 0 when d is
# large. Here the center is x~ = x + h e (e standard normal), the weights are exp(-|x_j - x~|^2 / 2h^2)
# computed on the log scale, and the threshold comes from their smoothed_weighted_quantile, so the
# intervals have the same distribution as RLCP()'s. The random draws differ, so a given seed gives
# different intervals than method_rlcp.
method_rlcp_iso <- function(X_ca, y_ca, mu_ca, X_te, mu_te, alpha, h) {
  sc <- standardize_with(X_ca)
  s  <- abs(y_ca - mu_ca); o <- order(s)
  Z  <- sc(X_ca)[o, , drop = FALSE]
  v  <- c(s[o], Inf)                                   # sorted scores, then the test point's
  u  <- unique(v); idx <- unname(split(seq_along(v), match(v, u)))   # as RLCP() groups ties
  E  <- matrix(rnorm(nrow(X_te) * ncol(Z)), nrow(X_te))
  Xt <- sc(X_te) + h * E                               # random centres
  D2 <- pmax(outer(rowSums(Xt^2), rowSums(Z^2), "+") - 2 * tcrossprod(Xt, Z), 0)
  L  <- -cbind(D2, h^2 * rowSums(E^2)) / (2 * h^2)     # log weights; last column: the test point
  q  <- vapply(seq_len(nrow(L)), function(i)
    rlcp_env$smoothed_weighted_quantile(u, alpha, exp(L[i, ] - max(L[i, ])), idx)[1], numeric(1))
  list(intervals = cbind(mu_te - q, mu_te + q), point_pred = mu_te)
}

# RLCP bandwidth as the authors' own code chooses it (optimum_RLCP_h in their utils/methods.R): 
rlcp_neff_authors <- function(Z, seed = 271828) {
  had_seed <- exists(".Random.seed", envir = globalenv())
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
  set.seed(seed)
  E <- matrix(rnorm(length(Z)), nrow(Z), ncol(Z))
  if (had_seed) assign(".Random.seed", old_seed, envir = globalenv()) else rm(".Random.seed", envir = globalenv())
  sq <- rowSums(Z^2); ze <- rowSums(Z * E); ee <- rowSums(E^2)
  G  <- tcrossprod(Z); EZ <- tcrossprod(E, Z)                        # Z Z' and E Z'
  rm(E)
  function(h) {
    D2 <- pmax(outer(sq + 2 * h * ze + h^2 * ee, sq, "+") - 2 * (G + h * EZ), 0)   # |Z~_i - Z_j|^2
    L  <- -D2 / (2 * h^2)
    W  <- exp(L - apply(L, 1, max)); W <- W / rowSums(W)             # rows sum to 1
    nrow(Z) / sum(W^2) - 1
  }
}
rlcp_h_for_neff_authors <- function(Z, target = 50, lo = 0.01, hi = 100, ..., neff = rlcp_neff_authors(Z, ...)) {
  f <- function(lh) neff(exp(lh)) - target
  f_lo <- f(log(lo)); f_hi <- f(log(hi))
  if (f_lo * f_hi > 0) {
    h <- if (abs(f_lo) < abs(f_hi)) lo else hi
    warning(sprintf("n_eff target %.0f not bracketed by h in [%g, %g]; using h = %g (n_eff = %.1f)",
                    target, lo, hi, h, neff(h)))
    return(h)
  }
  exp(uniroot(f, c(log(lo), log(hi)), f.lower = f_lo, f.upper = f_hi, tol = 1e-3)$root)
}

# mean over finite values (RLCP can return infinite intervals)
fmean <- function(v) mean(v[is.finite(v)])

# RLCP as a baseline in the experiments (simulations, OpenML).
# rlcp_bandwidth: the covariate columns RLCP uses (zero variance in D_train or D_cal dropped) and the
#   bandwidth h with the authors' n_eff(h) = neff_target (default sqrt(n_train)) on the D_train covariates, standardized with the
#   D_cal means/sds as in method_rlcp. 
# method_rlcp_neff: runs method_rlcp with that bandwidth under set.seed(seed), then puts R's
#   random-number state back as it was
rlcp_bandwidth <- function(X_tr, X_ca, neff_target = sqrt(nrow(X_tr)), context = "") {
  X_tr <- as.matrix(X_tr); X_ca <- as.matrix(X_ca)
  keep <- apply(X_tr, 2, sd) > 0 & apply(X_ca, 2, sd) > 0
  keep[is.na(keep)] <- FALSE
  sc <- standardize_with(X_ca[, keep, drop = FALSE])
  Z  <- sc(X_tr[, keep, drop = FALSE])
  reached <- TRUE
  nf <- rlcp_neff_authors(Z)
  h <- withCallingHandlers(
    rlcp_h_for_neff_authors(Z, target = neff_target, neff = nf),
    warning = function(w) {
      reached <<- FALSE
      message(sprintf("RLCP %s (d = %d, n_train = %d): %s", context, ncol(Z), nrow(Z), conditionMessage(w)))
    })
  list(keep = keep, h = h, neff = nf(h), target = neff_target, reached = reached,
       d = sum(keep), beyond_grid = h > 6)
}
method_rlcp_neff <- function(X_tr, X_ca, y_ca, mu_ca, X_te, mu_te, alpha, seed,
                             neff_target = sqrt(nrow(X_tr)), context = "", bw = NULL, rlcp_fun = method_rlcp) {
  had_seed <- exists(".Random.seed", envir = globalenv())
  if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
          else if (exists(".Random.seed", envir = globalenv())) rm(".Random.seed", envir = globalenv()))
  if (is.null(bw)) bw <- rlcp_bandwidth(X_tr, X_ca, neff_target, context)
  k <- bw$keep
  set.seed(seed)
  res <- rlcp_fun(as.matrix(X_ca)[, k, drop = FALSE], y_ca, mu_ca,
                     as.matrix(X_te)[, k, drop = FALSE], mu_te, alpha, bw$h)
  res$rlcp <- bw[c("h", "neff", "target", "reached", "d", "beyond_grid")]
  res
}

# ============================================================
# TabPFN (through reticulate)
# ============================================================
# TabPFN as a base model: fit on (X, y), predict the mean
tabpfn_fit <- function(X, y, device) {
  model <- reticulate::import("tabpfn")$TabPFNRegressor(device = device)
  model$fit(as.matrix(X), as.numeric(y))
  model
}
tabpfn_mean <- function(model, X) as.numeric(model$predict(as.matrix(X), output_type = "mean"))

# TabPFN interval: TabPFN fitted to the D_cal residuals r = y - mu; interval mu(x) + its
# alpha/2 and 1 - alpha/2 quantiles of r given x
method_tabpfn <- function(X_ca, y_ca, mu_ca, X_te, mu_te, alpha, device = "cpu") {
  r <- y_ca - mu_ca
  tabpfn <- reticulate::import("tabpfn")
  model  <- tabpfn$TabPFNRegressor(device = device)
  model$fit(as.matrix(X_ca), as.numeric(r))
  
  q <- model$predict(as.matrix(X_te), output_type = "quantiles",
                     quantiles = c(alpha / 2, 1 - alpha / 2))
  mean_r <- as.numeric(model$predict(as.matrix(X_te), output_type = "mean"))
  list(intervals  = cbind(mu_te + as.numeric(q[[1]]), mu_te + as.numeric(q[[2]])),
       point_pred = mu_te + mean_r)
}

# ============================================================
# DRF-PI and its conformalized versions
# ============================================================
# DRF-PI, DRF-PI+ and DRF-PI-oob from one forest on all of D_cal
method_drf_both <- function(X_ca, y_ca, mu_ca, X_te, mu_te, alpha) {
  fit <- do.call(drf_pi, c(list(X_ca, y_ca, mu_ca, X_te, mu_te, level = 1 - alpha, method = "widen"),
                           forest))      # drf_pi passes the entries it does not name on to drf::drf
  list("DRF-PI"     = list(intervals = fit$basic,     point_pred = fit$point_pred),
       "DRF-PI+"    = list(intervals = fit$intervals, point_pred = fit$point_pred),
       "DRF-PI-oob" = list(intervals = oob_conformalize(fit, alpha), point_pred = fit$point_pred),
       fit = fit)
}

# DRF-PI conformalized as in CQR, but with n extra points
method_drf_conf_extra <- function(fit, X_x, y_x, mu_x, alpha) {
  qs    <- c(alpha / 2, 1 - alpha / 2)
  W_x   <- as.matrix(predict(fit$drf_obj, newdata = X_x)$weights)
  int_x <- mu_x + cbind(wq_rows(W_x, fit$r, qs[1]), wq_rows(W_x, fit$r, qs[2]))
  list(intervals  = conformalize(int_x, y_x, fit$basic, alpha)$conf,
       point_pred = fit$point_pred)
}

# DRF-PI conformalized as in CQR with out-of-bag scores, so without splitting D_cal
oob_conformalize <- function(fit, alpha) {
  qs    <- c(alpha / 2, 1 - alpha / 2)
  W_oob <- as.matrix(predict(fit$drf_obj)$weights)              # calibration x calibration, out-of-bag
  int_oob <- cbind(wq_rows(W_oob, fit$r, qs[1]), wq_rows(W_oob, fit$r, qs[2]))   # residual scale
  Q <- conf_q(cqr_score(int_oob, fit$r), alpha)                 # r_i inside [lo, hi] <=> y_i inside
  cbind(fit$basic[, 1] - Q, fit$basic[, 2] + Q)
}

# DRF-PI conformalized as in CQR: DRF on half A of D_cal; on half B, score how far y falls
# outside its DRF-PI interval, take the conformal quantile Q, and move every test interval
# out (or in, if Q < 0) by Q. h: TRUE for the points of D_cal in half A.
method_drf_conf <- function(X_ca, y_ca, mu_ca, X_te, mu_te, alpha, h) {
  fit <- do.call(drf_pi, c(list(X_ca[h, , drop = FALSE], y_ca[h], mu_ca[h],
                                rbind(X_ca[!h, , drop = FALSE], X_te), c(mu_ca[!h], mu_te),
                                level = 1 - alpha, method = "basic"), forest))
  in_b <- seq_len(nrow(fit$basic)) <= sum(!h)        # rows for half B; the rest are test points
  int  <- conformalize(fit$basic[in_b, ], y_ca[!h], fit$basic[!in_b, ], alpha)$conf
  list(intervals = int, point_pred = fit$point_pred[!in_b])
}