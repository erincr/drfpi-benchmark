#' Row-wise weighted quantile
#'
#' @param W Weight matrix; each row sums to 1.
#' @param v Values (length ncol(W)).
#' @param tau Quantile level: a scalar, or one per row of W.
#' @return Vector of length nrow(W): smallest v with weighted cdf >= tau.
#' @noRd
wq_rows <- function(W, v, tau) {
  o  <- order(v)
  cw <- matrixStats::rowCumsums(W[, o, drop = FALSE])
  v[o][pmin(rowSums(cw < tau - 1e-12) + 1, length(v))]
}


#' Prediction intervals from DRF on residuals
#'
#' @param X,y,yhat Calibration features (X), response (y) and point predictions (yhat).
#' @param X_test,yhat_test Test features (X_test) and point predictions (yhat_test).
#' @param level Interval level. Common choices are level = 0.9 or level = 0.95.
#' @param method Interval type: `"basic"` uses weighted quantiles of the residuals; 
#'   `"recal"` recalibrates the quantile levels using out-of-bag PIT values; 
#'   `"widen"` takes the wider of the two at each end, and never narrows intervals.  
#' @param ... Other named arguments to drf::drf.
#' @param num.trees,honesty,min.node.size Passed to drf::drf.
#' @return An object of class `"drf_pi"`, a list with:
#'   * `intervals`: n_test x 2 prediction intervals for the chosen `method`.
#'   * `point_pred`: point predictions, `yhat_test` plus the DRF-weighted mean residual.
#'   * `basic`: the basic intervals, always computed.
#'   * `recal`: the recalibrated intervals (`NULL` if `method = "basic"`).
#'     For `"widen"`, `intervals` takes the lower of the two lower bounds and
#'     the higher of the two upper bounds.
#'   * `r`: calibration residuals `y - yhat`.
#'   * `u`: OOB PIT values of the calibration residuals (`NULL` if `method = "basic"`).
#'   * `W_te`: n_test x n DRF weights.
#'   * `yhat_test`: test point predictions.
#'   * `level`: the interval level.
#'   * `drf_obj`: the fitted drf object.
#' @examples
#' if (requireNamespace("glmnet", quietly = TRUE)) {
#'   set.seed(1)
#'   trn <- sim_two_group(500)
#'   cal <- sim_two_group(500)
#'   tst <- sim_two_group(500)
#'
#'   base     <- glmnet::cv.glmnet(trn$X, trn$y)
#'   yhat.cal <- as.vector(predict(base, cal$X, s = "lambda.min"))
#'   yhat.tst <- as.vector(predict(base, tst$X, s = "lambda.min"))
#'
#'   res <- drf_pi(cal$X, cal$y, yhat.cal, tst$X, yhat.tst,
#'                 level = 0.9, method = "widen")
#'
#'   # Coverage by group
#'   covered <- tst$y >= res$intervals[, 1] & tst$y <= res$intervals[, 2]
#'   tapply(covered, tst$group, mean)
#'
#'   # Test MSE: glmnet vs. glmnet + one DRF boosting step
#'   c(base = mean((tst$y - yhat.tst)^2),
#'     drf  = mean((tst$y - res$point_pred)^2))
#' }
#' @export
drf_pi <- function(X, y, yhat, X_test, yhat_test, level = 0.9,
                   method = c("basic", "recal", "widen"),
                   ..., 
                   num.trees = 2000, honesty = TRUE, min.node.size = 5) {
  
  # Housekeeping
  method <- match.arg(method)
  stopifnot(length(level) == 1,
            level > 0, 
            level < 1,
            "num.trees must be at least 30" = num.trees >= 30,
            "y, yhat and yhat_test must be numeric vectors" =
              all(sapply(list(y, yhat, yhat_test), function(v) is.numeric(v) && is.null(dim(v)))),
            "X and X_test must be matrices or data frames" =
              all(sapply(list(X, X_test), function(v) is.matrix(v) || is.data.frame(v))),
            nrow(X) == length(y), 
            length(y) == length(yhat),
            nrow(X_test) == length(yhat_test), 
            ncol(X) == ncol(X_test)
  )
  
  # ... must be named drf::drf arguments (other than X, Y)
  dots <- list(...)
  if (length(dots) && (is.null(names(dots)) || any(names(dots) == ""))){
    stop("All arguments in ... must be named.")
  }
  bad <- setdiff(names(dots), setdiff(names(formals(drf::drf)), c("X", "Y")))
  if (length(bad)) stop("Not drf::drf arguments: ", paste(bad, collapse = ", "))
  
  # Now the method. First get residuals
  r <- y - yhat
  qs <- c( (1-level)/2, (1+level)/2 )
  
  # fit drf r ~ X 
  drf_fit <- drf::drf(X, r, num.trees = num.trees, honesty = honesty, min.node.size = min.node.size, ...)
  
  # weights test -> train
  W_te  <- as.matrix(stats::predict(drf_fit, newdata = X_test)$weights)
  
  # NOTE:
  # This is a very slight departure from DRF that is unlikely to matter except in 
  # cases where few residuals have weight at a test point.
  # Our theory defines basic quantiles: Q(p) = smallest residual with weighted cdf >= p .
  # drf's predict() instead interpolates linearly between adjacent residuals.
  # Here is a pathological example:
  # v <- c(0, 10); w <- c(0.5, 0.5)
  # drf:::weighted.quantile(v, w, 0.95)   # 9
  # wq_rows(matrix(w, 1), v, 0.95)        # 10
  lower <- wq_rows(W_te, r, qs[1])
  upper <- wq_rows(W_te, r, qs[2])
  
  basic_lo <- lower; basic_hi <- upper

  if (method != "basic") {
    
    # Now we want to compute "u", the OOB PIT value of each training residual: 
    # the OOB-weighted cdf of r at r_i, i.e. weight on residuals below r_i plus half the weight on ties.
    # If the forest is well calibrated, u is roughly Uniform(0, 1) near every x.
    
    # OOB PIT values: u_i = sum_j w_oob_ij 1{r_j < r_i} (+ half of ties)
    W_oob <- as.matrix(stats::predict(drf_fit)$weights)
    
    # Expensive with the "outers"
    # u <- rowSums(W_oob * outer(r, r, ">")) + 0.5 * rowSums(W_oob * outer(r, r, "=="))
    
    # A second attempt
    cw <- matrixStats::rowCumsums(W_oob[, order(r), drop = FALSE])
    at <- function(k) cw[cbind(seq_along(r), pmax(k, 1))] * (k > 0)  # weight on the k smallest residuals
    u  <- (at(rank(r, ties.method = "min") - 1) + at(rank(r, ties.method = "max"))) / 2
    
    # recalibrated levels g, then residual quantiles at those levels
    q_lo <- wq_rows(W_te, r, wq_rows(W_te, u, qs[1]))
    q_hi <- wq_rows(W_te, r, wq_rows(W_te, u, qs[2]))
    
    if (method == "recal"){
      lower <- q_lo 
      upper <- q_hi
    }
    if (method == "widen") {
      lower <- pmin(q_lo, lower) 
      upper <- pmax(q_hi, upper)
    }
  }
  
  # One gradient boosting step the user can use if wanted.
  # I think this is faster than calling drf again because we've already computed the weights.
  # Just one more matrix operation.
  mean_res   <- as.vector(W_te %*% r) 
  
  structure(
    list(
      intervals  = cbind(lower, upper) + yhat_test,
      point_pred = yhat_test + mean_res,
      basic      = cbind(lower = basic_lo, upper = basic_hi) + yhat_test,
      recal      = if (method != "basic") cbind(lower = q_lo, upper = q_hi) + yhat_test,
      r = r, u = if (method != "basic") u, W_te = W_te, yhat_test = yhat_test,
      level = level,
      drf_obj = drf_fit
    ),
    class = "drf_pi"
  )
}