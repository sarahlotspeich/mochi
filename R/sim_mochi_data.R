#' Simulate data to test moment-based measurement error correction for the concentration index
#' 
#' This function returns a dataframe with all columns needed to apply the \code{mochi} function.
#'
#' @param var_exposure scalar for the variance of the exposure. Default is \code{var_exposure = 0.6}. 
#' @param var_error scalar for the variance of the errors in the exposure. Default is \code{var_error = 1}. 
#' @param skew_exposure_shape optional, if right-skewed disadvantage is desired, scalar for the shape of the gamma distribution. Default is \code{skew_exposure_shape = NULL} (symmetric disadvantage).
#' @param one_sided error logical for whether the measurement error should only underestimate the exposure. Default is \code{one_sided_error = FALSE} (both over- and underestimation). 
#' @param diff_exposure_error logical for whether the measurement error should have its mean based on the exposure. Default is \code{diff_exposure_error = FALSE} (independence, classical measurement error).
#' @param diff_exposure_error_mult optional, if \code{diff_exposure_error = TRUE}, scalar for the multiplier in the mean of the errors. Default is \code{diff_exposure_error_mult = 1}, which centers the measurement errors at the exposure. 
#' @param approx_disparity scalar for the approximate concentration index underlying the error-free exposure and outcome. Default is \code{approx_disparity = -0.5}.
#' @param n scalar for total sample size generated. Default is \code{n = 1000}. 
#' @param val_prop scalar for proportion of \code{n} to be sampled for the validation study (via simple random sampling). Default is \code{val_prop = 0.1}. 
#' @return a dataframe
#' @export
#' @importFrom truncnorm rtruncnorm
#' 
sim_mochi_data <- function(var_error = 1, var_exposure = 0.6, skew_exposure_shape = NULL, one_sided_error = FALSE, diff_exposure_error = FALSE, diff_exposure_error_mult = 1, approx_disparity = -0.5, n = 1000, val_prop = 0.1) {
  # Get beta0/beta1 params from approx_disparity 
  if (!is.null(skew_exposure_shape)) {
    beta0 <- 0
    if (approx_disparity == -0.5) {
      beta1 <- -3.6
    } else if (approx_disparity == 0) {
      beta1 <- 0
    } else if (approx_disparity == 0.5) {
      beta1 <- 3.6
    }
    # Simulate error-free disadvantage
    X <- rgamma(n = n, 
                shape = skew_exposure_shape, 
                scale = 5)
  } else {
    # Choose beta0/beta1 based on approx_disparity
    if (approx_disparity == -0.5) {
      beta0 <- 2.5
      beta1 <- -3
    } else if (approx_disparity == 0) {
      beta0 <- 3
      beta1 <- 0
    } else if (approx_disparity == 0.5) {
      beta0 <- -0.5
      beta1 <- 3
    }
    # Simulate error-free disadvantage
    X <- rnorm(n = n, 
               mean = 1.8, 
               sd = sqrt(var_exposure)) 
  }
  
  # Simulate measurement error for disadvantage
  if (one_sided_error) {
    U <- rtruncnorm(n = n, 
                    a = -X, 
                    b = 0, 
                    mean = as.numeric(diff_exposure_error) * (- diff_exposure_error_mult * X), 
                    sd = sqrt(var_error - as.numeric(diff_exposure_error) * (diff_exposure_error_mult ^ 2 * var_exposure)))
    
  } else {
    U <- rnorm(n = n, 
               mean = as.numeric(diff_exposure_error) * (- diff_exposure_error_mult * X), 
               sd = sqrt(var_error - as.numeric(diff_exposure_error) * (diff_exposure_error_mult ^ 2 * var_exposure)))  
  }
  
  # Error-free fractional rank
  R <- (rank(X) - 1) / n + 1 / (2 * n)
  
  # Health outcome | Fractional rank of true proximity
  Y <- rlnorm(n = n, meanlog = beta0 + beta1 * R, sdlog = 1)
  
  # Error-prone disadvantage
  Xstar <- X + U
  
  # Error-prone fractional rank
  Rstar <- (rank(Xstar) - 1) / n + 1 / (2 * n)
  W <- Rstar - R
  
  dat <- data.frame(Y, X, R, U, Xstar, Rstar, W)
  
  # Partially validate (SRS)
  V <- as.numeric(seq(1, n) %in% 
                    sample(x = seq(1, n), size = val_prop * n, replace = F))
  V <- as.logical(V) ## coerce from 0/1 --> FALSE/TRUE 
  Xval <- dat$X ## initialize Xval = X 
  Xval[!V] <- NA ## but then redact Xval if V = FALSE (unvalidated)
  Wval <- dat$W ## initialize Wval = w 
  Wval[!V] <- NA ## but then redact Xval if V = FALSE (unvalidated)
  
  # Calculate ranks based on X in the validation subsample
  nv <- sum(V) ## sample size validated
  Rval <- NA ## initialize as NA
  Rval[V] <- (rank(Xval[V]) - 1) / nv + 1 / (2 * nv)
  
  # Return complete dataset, including mean of Y
  return(data.frame(Y, X, R, U, Xstar, Rstar, W, Xval, Wval, Rval))
}