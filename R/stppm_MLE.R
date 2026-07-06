
#' @importFrom stats optim
NULL


# Internal MLE fitting function for stppm.
# Called by stppm() after validation and preparation.
# All inputs are already validated. Parameters follow internal convention:
# a = k (branching ratio), b = alpha (temporal decay), sig_variance = sigma^2.

.stppm_MLE <- function(t, x, y,
                       t_region, s_region,
                       initval_internal,
                       max_iter,
                       verbose,
                       MLE_optimization_method,
                       MLE_reltol) {

  ###---/// Log-likelihood wrapper ///---####
  # Compute a reference log-likelihood value to set a dynamic upper bound for the
  # optimizer when parameters are invalid.
  some_valid_loglik <- .log_likelihood( # "valid" in that it satisfies: mu>0, a>=0, b>=0, sig_variance>0, and a<1.
    t, x, y, t_region, s_region,
    mu = 1, a = 0.5, b = 1, sig_variance = 0.001
  )
  large_upper_bound <- 10e10 * abs(some_valid_loglik)

  fn <- function(params) {
    mu           <- params[1]
    a            <- params[2]
    b            <- params[3]
    sig_variance <- params[4] # This sigma is the variance

    # Return large penalty for invalid parameter values
    if (mu <= 0 || a < 0 || b < 0 || sig_variance <= 0 || a >= 1) {
      return(max(10e10, large_upper_bound))
      # some optimization algorithms don't like Inf or .Machine$double.xmax
    }

    lik <- .log_likelihood(t, x, y, t_region, s_region,
                           mu, a, b, sig_variance)

    if (verbose) {
      cat(sprintf("mu=%.4f  k=%.4f  alpha=%.4f  sigma=%.4f  loglik=%.4f\n",
                  mu, a, b, sqrt(sig_variance), lik))
    }

    return(-lik)
  }

  ###---/// Optimisation ///---####

  if (MLE_optimization_method == "fletcher_powell") {
    temp_fp <- fletcher_powell(
      x0      = initval_internal,
      f       = fn,
      g       = NULL,
      maxiter = max_iter,
      tol     = .Machine$double.eps^(2/3)
    )
    temp <- list(par = temp_fp$xmin, value = temp_fp$fmin)
  } else {
    temp <- optim(
      par     = initval_internal,
      fn      = fn,
      method  = MLE_optimization_method,
      control = list(trace = FALSE, maxit = max_iter, reltol = MLE_reltol)
    )
  }

  ###---/// Return results (internal convention) ///---####

  return(list(
    mu     = temp$par[1],
    a      = temp$par[2],
    b      = temp$par[3],
    sig    = sqrt(temp$par[4]),  # convert variance to std for output
    loglik = -temp$value
  ))
}
