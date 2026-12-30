#' Spectral decomposition of the calibration points' DRF weights
#'
#' First step of [cluster_summary()]. The out-of-bag DRF weights are
#' similarities between calibration points; spectral clustering finds groups
#' whose weight stays mostly within the group. Plot the result to see the
#' eigenvalues: a large drop after the k-th suggests k clusters.
#'
#' @param fit A `drf_pi` object.
#' @return An object of class `"drf_pi_decomp"`, a list with `fit`, the OOB weight
#'   matrix `W_oob` (n x n), the symmetrised weights `S`, and the eigenvalues
#'   `values` of the row-normalised symmetrised weights D^-1 S.
#' @export
drf_pi_weight_decomp <- function(fit) {
  stopifnot(inherits(fit, "drf_pi"), !is.null(fit$level))
  W_oob <- as.matrix(stats::predict(fit$drf_obj)$weights)
  
  # DRF weights are not symmetric: w_j(x_i) is normalized by the size of x_i's leaf,
  # and OOB weights are computed using different trees.
  # W[i, j] uses trees that are OOB for x_i;
  # W[j, i] uses trees that are OOB for x_j.
  # So we average.
  S <- (W_oob + t(W_oob)) / 2
  
  d <- rowSums(S)
  
  # Ideally want eigenvalues of D^-1 S (S normalized so rows sum to 1).
  # But this isn't symmetric.
  # D^-1/2 S D^-1/2 is symmetric and has the same eigenvalues.
  e <- eigen(S / sqrt(outer(d, d)), symmetric = TRUE, only.values = TRUE)
  
  structure(list(fit = fit,
                 W_oob = W_oob,
                 S = S,
                 values = e$values),
            class = "drf_pi_decomp")
}


#' Plot the eigenvalues of the weight decomposition
#'
#' This can be used to help choose the number of clusters.
#' A rule of thumb is that a large vertical drop after the k-th eigenvalue
#' suggests k clusters; use it to choose `k` for [spectral_clusters()].
#'
#' @param x A `drf_pi_decomp` object from [drf_pi_weight_decomp()].
#' @param kmax Number of eigenvalues to show.
#' @param ... Unused.
#' @return A ggplot.
#' @export
plot.drf_pi_decomp <- function(x, kmax = 10, ...) {
  ggplot2::ggplot(data.frame(k = seq_len(kmax), value = x$values[seq_len(kmax)]),
                  ggplot2::aes(.data$k, .data$value)) +
    ggplot2::geom_line() +
    ggplot2::geom_point() +
    ggplot2::scale_x_continuous(breaks = seq_len(kmax)) +
    ggplot2::labs(x = "k", y = "Eigenvalue") +
    ggplot2::theme_minimal()
}


#' Spectral clusters of the calibration points
#'
#' Spectral clustering ([kernlab::specc()]) of the symmetrised OOB weights.
#' Clusters are numbered from largest to smallest. Uses k-means internally, so
#' set a seed for reproducible labels.
#'
#' @param decomp A `drf_pi_decomp` object from [drf_pi_weight_decomp()].
#' @param k Number of clusters. Choose it from `plot(decomp)`.
#' @return An integer vector with one cluster label per calibration point.
#' @export
spectral_clusters <- function(decomp, k) {
  stopifnot(inherits(decomp, "drf_pi_decomp"), length(k) == 1, k >= 1)
  cl <- as.vector(kernlab::specc(kernlab::as.kernelMatrix(decomp$S), centers = k))
  match(cl, order(tabulate(cl, k), decreasing = TRUE))   # 1 = largest
}


#' Summarise clusters of calibration points
#'
#' Reports, for each cluster of calibration points (for example from
#' [spectral_clusters()]), quantities that help decide where more data would help:
#' * effective sample size (ESS): few residuals behind the interval suggests
#'   more calibration data is needed there;
#' * interval width: wide intervals with good coverage and ESS reflect noise;
#' * bias, the weighted mean residual: a systematic error in the base predictor;
#' * coverage of OOB basic intervals, and the share of test points in the cluster;
#' * rules describing each cluster, from a classification tree (CART) fit to
#'   the cluster labels.
#'
#' Coverage and width use OOB weights, so a point's own residual never enters its
#' interval, and the basic intervals only, regardless of `fit`'s method. If `fit`
#' used `method = "recal"` or `"widen"`, `width_recal` and `width_ratio` show how
#' much widen-only recalibration (DRF-PI+) changes the width. They are computed
#' from the OOB weights and OOB PIT values, so they are approximate: the PIT value
#' of a neighbour comes from trees that also used the point itself.
#'
#' The rules describe the clusters, not the forest: check `rule_accuracy` before
#' reading them. With correlated features, the tree may pick one of them somewhat
#' arbitrarily.
#'
#' @param decomp A `drf_pi_decomp` object from [drf_pi_weight_decomp()].
#' @param cl Cluster labels, one per calibration point, as integers 1, ..., k,
#'   for example from [spectral_clusters()].
#' @param maxdepth Maximum depth of the classification tree behind `rules`.
#' @param max_features With more features than this (e.g. gene expression), the
#'   tree only sees the `max_features` that best separate the clusters (largest
#'   one-way ANOVA F). The tree is descriptive, so this only limits which
#'   features its rules can name.
#' @return An object of class `"drf_clusters"`, a list with:
#'   * `points`: one row per calibration point: `cluster`, `ess`, `width`,
#'     `bias` and `covered`, and `width_recal`, the width after widen-only
#'     recalibration (only if `fit` was recalibrated).
#'   * `clusters`: one row per cluster: `n_cal`, `coverage`, `leak`,
#'     `test_share` and, if `fit` was recalibrated, `width_ratio`. `leak` is the
#'     average share of a point's OOB weight that falls outside its cluster
#'     (0 = separate residual pools); `test_share` is the share of test points
#'     whose DRF weight falls mostly in the cluster; `width_ratio` is the mean
#'     `width_recal` over the mean `width` (near 1 = recalibration does little
#'     here, 2 = it doubles the intervals).
#'   * `W`: the n x n OOB weight matrix, used by the plots.
#'   * `rules`: one row per leaf of a classification tree predicting the cluster
#'     from the calibration features: the `rule` leading to the leaf, the number
#'     of calibration points `n`, the majority `cluster` and its share `purity`.
#'   * `rule_accuracy`: share of calibration points whose cluster the tree
#'     predicts correctly; `rule_tree`, the `rpart` fit.
#'   * `cluster_test`: cluster assigned to each test point.
#'   * `level`: the interval level.
#' @export
cluster_summary <- function(decomp, cl, maxdepth = 4, max_features = 1000) {
  stopifnot(inherits(decomp, "drf_pi_decomp"), length(cl) == nrow(decomp$W_oob))
  fit   <- decomp$fit
  W_oob <- decomp$W_oob
  k  <- max(cl)
  r  <- fit$r
  qs <- c((1 - fit$level) / 2, (1 + fit$level) / 2)
  
  lo <- wq_rows(W_oob, r, qs[1])
  hi <- wq_rows(W_oob, r, qs[2])
  points <- data.frame(cluster = factor(cl, levels = seq_len(k)),
                       ess     = 1 / rowSums(W_oob^2),
                       width   = hi - lo,
                       bias    = as.vector(W_oob %*% r),
                       covered = r >= lo & r <= hi)
  
  # widen-only recalibration at each calibration point, as drf_pi() does for test points
  recal <- !is.null(fit$u)
  if (recal) {
    lo2 <- pmin(lo, wq_rows(W_oob, r, wq_rows(W_oob, fit$u, qs[1])))
    hi2 <- pmax(hi, wq_rows(W_oob, r, wq_rows(W_oob, fit$u, qs[2])))
    points$width_recal <- hi2 - lo2
  }
  
  # each test point goes to the cluster holding most of its weight
  cl_test <- max.col(fit$W_te %*% outer(cl, seq_len(k), "=="), ties.method = "first")
  
  clusters <- data.frame(cluster    = factor(seq_len(k)),
                         n_cal      = tabulate(cl, k),
                         coverage   = as.vector(tapply(points$covered, points$cluster, mean)),
                         leak       = as.vector(tapply(rowSums(W_oob * outer(cl, cl, "!=")), cl, mean)),
                         test_share = tabulate(cl_test, k) / length(cl_test))
  if (recal)
    clusters$width_ratio <- as.vector(tapply(points$width_recal, points$cluster, mean) /
                                        tapply(points$width, points$cluster, mean))
  
  X <- fit$drf_obj$X.orig
  if (ncol(X) > max_features) {
    if (is.null(colnames(X))) colnames(X) <- paste0("X", seq_len(ncol(X)))
    g  <- factor(cl, levels = seq_len(k))
    mu <- rowsum(X, g) / tabulate(cl, k)                       # k x p cluster means
    between <- colSums(tabulate(cl, k) * sweep(mu, 2, colMeans(X))^2) / (k - 1)
    within  <- colSums((X - mu[cl, , drop = FALSE])^2) / (nrow(X) - k)
    X <- X[, order(-between / pmax(within, 1e-12))[seq_len(max_features)], drop = FALSE]
  }
  
  # CART describing the clusters as rules on the features
  df <- data.frame(.cluster = factor(cl, levels = seq_len(k)), X, check.names = TRUE)
  rt <- rpart::rpart(.cluster ~ ., data = df, method = "class",
                     control = rpart::rpart.control(maxdepth = maxdepth, xval = 0))
  leaf  <- factor(rt$where)                                  # frame row of each point's leaf
  nodes <- as.numeric(rownames(rt$frame))[as.integer(levels(leaf))]
  paths <- rpart::path.rpart(rt, nodes, print.it = FALSE)
  tab   <- table(leaf, df$.cluster)
  rules <- data.frame(
    rule    = vapply(paths, function(p) if (length(p) > 1) paste(p[-1], collapse = " & ") else "all",
                     character(1)),
    n       = as.vector(rowSums(tab)),
    cluster = factor(max.col(tab, ties.method = "first"), levels = seq_len(k)),
    purity  = apply(tab, 1, max) / rowSums(tab)
  )
  rules <- rules[order(rules$cluster, -rules$n), ]
  rownames(rules) <- NULL
  
  structure(
    list(points = points, clusters = clusters, W = W_oob,
         rules = rules,
         rule_accuracy = mean(stats::predict(rt, type = "class") == df$.cluster),
         rule_tree = rt,
         cluster_test = factor(cl_test, levels = seq_len(k)),
         level = fit$level),
    class = "drf_clusters"
  )
}


#' Print a cluster summary
#'
#' Shows the per-cluster table and the rules. The per-point values, feature
#' summaries and rule tree are in the object's elements.
#'
#' @param x A `drf_clusters` object from [cluster_summary()].
#' @param digits Digits to print.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.drf_clusters <- function(x, digits = 3, ...) {
  cat(sprintf("%d clusters of %d calibration points; OOB basic intervals, level %g\n\n",
              nrow(x$clusters), nrow(x$points), x$level))
  print(x$clusters, digits = digits, row.names = FALSE)
  cat(sprintf("\nRules (accuracy %.3f):\n", x$rule_accuracy))
  print(x$rules, digits = digits, row.names = FALSE)
  cat("\nAlso: $points, $rule_tree, $cluster_test\n")
  invisible(x)
}


#' Plot a cluster summary
#'
#' Boxplots of ESS (log10), interval width, the width ratio (widened over basic
#' width, if `fit` was recalibrated) and bias per calibration point, by cluster,
#' plus each cluster's OOB coverage. Dashed lines mark the target level, a width
#' ratio of 1 and zero bias.
#'
#' @param x A `drf_clusters` object from [cluster_summary()].
#' @param ... Unused.
#' @return A ggplot.
#' @export
plot.drf_clusters <- function(x, ...) {
  p <- x$points
  vals <- list("log10 ESS" = log10(p$ess), "Width" = p$width)
  if (!is.null(p$width_recal)) vals[["Width ratio"]] <- p$width_recal / p$width
  vals[["Bias"]] <- p$bias
  metrics <- c("Coverage", names(vals))
  long <- data.frame(cluster = rep(p$cluster, length(vals)),
                     metric  = factor(rep(names(vals), each = nrow(p)), levels = metrics),
                     value   = unname(unlist(vals)))
  cov  <- data.frame(cluster = x$clusters$cluster,
                     metric  = factor("Coverage", levels = metrics),
                     value   = x$clusters$coverage)
  ref  <- c(Coverage = x$level, "Width ratio" = 1, Bias = 0)
  ref  <- ref[names(ref) %in% metrics]
  ref  <- data.frame(metric = factor(names(ref), levels = metrics), value = unname(ref))
  
  ggplot2::ggplot(long, ggplot2::aes(.data$cluster, .data$value, fill = .data$cluster)) +
    ggplot2::geom_hline(data = ref, ggplot2::aes(yintercept = .data$value), linetype = "dashed") +
    ggplot2::geom_boxplot(outlier.size = 0.5) +
    ggplot2::geom_point(data = cov, ggplot2::aes(colour = .data$cluster), size = 3) +
    ggplot2::facet_wrap(~ metric, scales = "free_y", nrow = 1, drop = FALSE) +
    ggplot2::labs(x = "Cluster", y = NULL, fill = "Cluster", colour = "Cluster") +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.spacing = ggplot2::unit(1, "lines"))
}