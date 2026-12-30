#' Weighted PIT curves per test point
#'
#' For each test point, the weighted ECDF of the training PIT values u,
#' using that point's DRF weights. Curves near the diagonal are calibrated;
#' S-shapes mean intervals were too narrow there.
#'
#' @param fit A `drf_pi` object fit with `method = "recal"` or `"widen"`.
#' @param colour Optional vector (one per test point) to colour lines by: a
#'   known group (discrete), or a covariate (numeric, continuous scale). By
#'   default, lines are shaded by effective sample size 1/sum(w^2).
#' @param detrend If `TRUE`, plot the ECDF minus u, so calibrated curves are flat at 0.
#' @param grid Values at which to evaluate the ECDFs.
#' @return A ggplot.
#' @importFrom ggplot2 .data
#' @export
plot_pit <- function(fit, colour = NULL, detrend = FALSE, grid = seq(0, 1, length.out = 101)) {
  if (is.null(fit$u)) stop("Refit with method = \"recal\" or \"widen\".")
  stopifnot(is.null(colour) || length(colour) == nrow(fit$W_te))
  G   <- fit$W_te %*% outer(fit$u, grid, "<=")
  if (detrend) G <- sweep(G, 2, grid)
  col <- if (is.null(colour)) 1 / rowSums(fit$W_te^2) else if (is.numeric(colour)) colour else factor(colour)
  df  <- data.frame(id  = rep(seq_len(nrow(G)), ncol(G)),
                    s   = rep(grid, each = nrow(G)),
                    G   = as.vector(G),
                    col = rep(col, ncol(G)))
  
  ggplot2::ggplot(df, ggplot2::aes(.data$s, .data$G, group = .data$id, colour = .data$col)) +
    (if (detrend) ggplot2::geom_hline(yintercept = 0, linetype = "dashed")
     else ggplot2::geom_abline(linetype = "dashed")) +
    ggplot2::geom_line(alpha = 0.3) +
    (if (is.null(colour)) ggplot2::scale_colour_gradient(low = "grey85", high = "black", name = "ESS")
     else if (is.numeric(colour)) ggplot2::scale_colour_viridis_c()) +
    (if (!detrend) ggplot2::coord_equal()) +
    ggplot2::labs(x = "u", y = if (detrend) "Weighted ECDF of u, minus u" else "Weighted ECDF of u",
                  colour = if (is.null(colour)) "ESS" else NULL,
                  subtitle = "Dashed: perfectly calibrated") +
    ggplot2::theme_minimal()
}

#' Heatmap of DRF weights
#'
#' Test points (rows) by calibration points (columns), each ordered by
#' hierarchical clustering (Ward linkage) of their square-root weight vectors.
#' Known groups, if given, are shown as rugs along the axes.
#'
#' @param fit A `drf_pi` object.
#' @param group_test,group_train Optional known groups for test and calibration
#'   points (discrete), or a covariate such as `X[, 1]` (numeric, continuous scale).
#' @param heat_option Viridis palette for the weights (as in the paper's figures).
#' @return A ggplot.
#' @export
plot_weights <- function(fit, group_test = NULL, group_train = NULL, heat_option = "magma") {
  W <- fit$W_te
  stopifnot(is.null(group_test)  || length(group_test)  == nrow(W),
            is.null(group_train) || length(group_train) == ncol(W))
  # distances between square-root weights: Hellinger for rows; without the sqrt,
  # concentrated (sparse-region) weight vectors dominate the clustering. Ward
  # linkage gives compact blocks; complete linkage chains noise into long runs.
  ot <- stats::hclust(stats::dist(sqrt(W)),    method = "ward.D2")$order
  oc <- stats::hclust(stats::dist(t(sqrt(W))), method = "ward.D2")$order
  df <- data.frame(test  = rep(seq_along(ot), length(oc)),
                   train = rep(seq_along(oc), each = length(ot)),
                   w     = as.vector(W[ot, oc]))

  grp <- function(v) if (is.numeric(v)) v else factor(v)   # covariates stay continuous

  p <- ggplot2::ggplot(df, ggplot2::aes(.data$train, .data$test, fill = .data$w)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_viridis_c(option = heat_option, direction = -1, transform = "sqrt",
                                  name = "Weight") +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::scale_y_reverse(expand = c(0, 0)) +
    ggplot2::labs(x = "Calibration point (clustered)", y = "Test point (clustered)",
                  subtitle = "DRF weights, test -> calibration") +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text = ggplot2::element_blank(), panel.grid = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 15)),
                   axis.title.y = ggplot2::element_text(margin = ggplot2::margin(r = 15)))
  
  if (!is.null(group_train))
    p <- p + ggplot2::geom_rug(data = data.frame(x = seq_along(oc), g = grp(group_train[oc])),
                               ggplot2::aes(x = .data$x, colour = .data$g),
                               sides = "b", outside = TRUE, inherit.aes = FALSE)
  if (!is.null(group_test))
    p <- p + ggplot2::geom_rug(data = data.frame(y = seq_along(ot), g = grp(group_test[ot])),
                               ggplot2::aes(y = .data$y, colour = .data$g),
                               sides = "l", outside = TRUE, inherit.aes = FALSE)
  if (!is.null(group_test) || !is.null(group_train)) p <- p + ggplot2::labs(colour = "Group")
  if (is.numeric(c(group_test, group_train))) p <- p + ggplot2::scale_colour_viridis_c()
  p
}

#' Heatmap of calibration-point DRF weights
#'
#' Row i shows the out-of-bag weights $w_j(x_i)$ that calibration point i puts
#' on each calibration point j. Points are ordered by cluster, with lines at the
#' cluster boundaries. Dark blocks on the diagonal are clusters that draw on their
#' own residuals; dark mass off the diagonal is weight shared between clusters.
#'
#' @param x A `drf_clusters` object from [cluster_summary()].
#' @return A ggplot.
#' @export
plot_heatmap <- function(x) {
  o <- order(x$points$cluster)
  n <- length(o)
  df <- data.frame(i = rep(seq_len(n), n), j = rep(seq_len(n), each = n),
                   w = as.vector(x$W[o, o]))
  b <- utils::head(cumsum(x$clusters$n_cal), -1) + 0.5
  
  ggplot2::ggplot(df, ggplot2::aes(.data$j, .data$i, fill = .data$w)) +
    ggplot2::geom_raster() +
    ggplot2::geom_vline(xintercept = b, colour = "red", linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = b, colour = "red", linewidth = 0.3) +
    ggplot2::scale_fill_gradient(low = "white", high = "black", transform = "sqrt", name = "Weight") +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::scale_y_reverse(expand = c(0, 0)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(x = "Calibration point j", y = "Calibration point i") +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text = ggplot2::element_blank(), panel.grid = ggplot2::element_blank())
}