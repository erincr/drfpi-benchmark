#' Simulate two-group data
#'
#' Features X are iid standard normal. 
#'   Observations with `X[, 1] <= 1` are in group 1, where y depends on the first `p/2` features; 
#'   the rest are in group 2, where y depends on the last `p/2` features. Noise is N(0, 0.25).
#'
#' @param n Number of observations.
#' @param p Number of features (has to be even).
#' @return A list with `X` (n x p), `y` (length n) and `group` (1 or 2).
#' @export
sim_two_group <- function(n = 200, p = 10) {
  X <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
  group <- ifelse(X[, 1] <= 1, 1, 2)

  beta1 <- c(rep(1, p / 2), rep(0, p / 2))
  beta2 <- c(rep(0, p / 2), rep(1, p / 2))

  y <- numeric(n)
  y[group == 1] <- (X %*% beta1)[group == 1]
  y[group == 2] <- (X %*% beta2)[group == 2]
  y <- y + stats::rnorm(n) / 2

  list(X = X, y = y, group = group)
}