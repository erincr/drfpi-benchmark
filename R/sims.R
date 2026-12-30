########################################
# Simulation designs. Each returns X (n x p), y, and where relevant the
# true group or latent variable z used to bin test points.
########################################

# X1 <= 1 (about 84%): y depends on the first half of the features;
# otherwise on the second half.
sim_two_group <- function(n = 200, p = 10) {
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  group <- ifelse(X[, 1] <= 1, 1, 2)

  beta1 <- c(rep(1, p / 2), rep(0, p / 2))
  beta2 <- c(rep(0, p / 2), rep(1, p / 2))

  y <- numeric(n)
  y[group == 1] <- (X %*% beta1)[group == 1]
  y[group == 2] <- (X %*% beta2)[group == 2]
  y <- y + rnorm(n) / 2

  list(X = X, y = y, group = group)
}

sim_heteroscedastic <- function(n = 200, p = 10) {
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  f_true <- 2 * X[, 1] + X[, 2]^2
  sigma <- 0.5 + abs(X[, 1])
  y <- f_true + rnorm(n) * sigma

  list(X = X, y = y, group = NULL)
}

sim_nonlinear <- function(n = 200, p = 10) {
  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  f_true <- sin(2 * X[, 1]) + X[, 2]^2 + X[, 1] * X[, 2]
  y <- f_true + rnorm(n) * 0.5

  list(X = X, y = y, group = NULL)
}

# A quarter of the points have z in (-1, 0), the rest z in (0, 1). The
# coefficients move from features 3-4 to features 1-2 as z increases, and z
# also shifts X1 and X2.
sim_latent_gradient <- function(n = 200, p = 10) {
  n_low <- round(n / 4)   # n / 4 in the original, which breaks unless 4 divides n
  z <- c(runif(n_low, -1, 0), runif(n - n_low, 0, 1))
  w <- (z + 1) / 2

  beta_0 <- c(3, 3, 0, 0, rep(0, p - 4))
  beta_1 <- c(0, 0, 3, 3, rep(0, p - 4))

  X <- matrix(rnorm(n * p), nrow = n, ncol = p)
  X[, 1:2] <- X[, 1:2] + z

  y <- numeric(n)
  for (i in 1:n) {
    beta_i <- w[i] * beta_0 + (1 - w[i]) * beta_1
    y[i] <- sum(X[i, ] * beta_i)
  }
  y <- y + rnorm(n) * 0.5

  list(X = X, y = y, group = NULL, z = z)
}
