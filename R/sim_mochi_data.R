#' Simulate data to test moment-based measurement error correction for the concentration index
#' 
#' This function returns a dataframe with all columns needed to apply the \code{mochi} function.
#'
#' @param var_exposure scalar for the variance of the exposure. Default is \code{var_exposure = 0.6}. 
#' @param var_error scalar for the variance of the additive errors in the exposure. Default is \code{var_error = 1}. 
#' @param skew_exposure_shape optional, if right-skewed exposure is desired, scalar for the shape of the gamma distribution. Default is \code{skew_exposure_shape = NULL} (symmetric exposure).
#' @param one_sided error logical for whether the measurement error should only underestimate the exposure. Default is \code{one_sided_error = FALSE} (both over- and underestimation). 
#' @param mult_error_interval vector for the minimum and maximum of the multiplicative errors in the exposure. Default is \code{mult_error_interval = NULL} (additive errors). 
#' @param approx_disparity scalar for the approximate concentration index underlying the error-free exposure and outcome. 
#' @param beta0 optional, scalar for the intercept in the outcome model. Can be specified along with \code{beta1} instead of \code{approx_disparity}.
#' @param beta1 optional, scalar for the slope on fractional rank in the outcome model. Can be specified along with \code{beta0} instead of \code{approx_disparity}.
#' @param n scalar for total sample size generated. Default is \code{n = 1000}. 
#' @param val_prop scalar for proportion of \code{n} to be sampled for the validation study (via simple random sampling). Default is \code{val_prop = 0.1}. 
#' @param dist_outcome string for the assumed distribution of the health outcome. Default is \code{dist_outcome = "normal"}.
#' @param var_outcome scalar for the conditional variance of the health outcome given the fractional ranks. Default is \code{var_outcome = 0.01}.
#' @return a dataframe
#' @export
#' @importFrom truncnorm rtruncnorm
#' 
sim_mochi_data <- function(var_error = 1, var_exposure = 0.6, skew_exposure_shape = NULL, one_sided_error = FALSE, mult_error_interval = NULL, approx_disparity = NULL, beta0 = NULL, beta1 = NULL, n = 1000, val_prop = 0.1, dist_outcome = "normal", var_outcome = 0.01) {
  # Get beta0/beta1 params from approx_disparity 
  if (!is.null(approx_disparity)) {
    beta1 <- 6 * approx_disparity
    beta0 <- 1 - beta1 / 2
  }
  
  # Simulate error-free disadvantage
  ## From a gamma, if skewed
  if (!is.null(skew_exposure_shape)) {
    X <- rgamma(n = n, 
                shape = skew_exposure_shape, 
                scale = 5)
  } else { # From a normal, if not
    X <- rnorm(n = n, 
               mean = 4, 
               sd = sqrt(var_exposure)) 
  }
  
  # Error-free fractional rank
  R <- (rank(X) - 1) / n + 1 / (2 * n)
  
  # Health outcome | Fractional rank of true proximity
  if (dist_outcome == "normal") {
    Y <- rnorm(n = n,
               mean = beta0 + beta1 * R,
               sd = sqrt(var_outcome))
  } 
  
  # Error-prone disadvantage
  if (!is.null(mult_error_interval)) {
    ## Simulate measurement error for disadvantage
    U <- runif(n = n, 
               min = mult_error_interval[1], 
               max = mult_error_interval[2])
    ## Multiply error into true disadvantage 
    Xstar <- X * U 
  } else {
    ## Simulate measurement error for disadvantage
    if (one_sided_error) {
      U <- rtruncnorm(n = n, 
                      a = -X, 
                      b = 0, 
                      mean = 0, 
                      sd = sqrt(var_error))
      
    } else {
      U <- rnorm(n = n, 
                 mean = 0, 
                 sd = sqrt(var_error))  
    }
    ## Add error to true disadvantage 
    Xstar <- X + U  
  }
  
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