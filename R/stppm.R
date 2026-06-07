
#' @rdname stppm.sth
#' @export
stppm <- function(pattern, ...) UseMethod("stppm")


#' Fit spatio-temporal Hawkes point pattern
#'
#' Estimates the parameters of a spatio-temporal Hawkes model from an observed \code{sth}
#' point pattern using maximum likelihood estimation (MLE) or the Expectation-Maximisation
#' algorithm (EM).
#'
#' @param pattern An object of class \code{sth}.
#' @param method Estimation method: \code{"MLE"} (default) or \code{"EM"}.
#'   \code{"INLA"} is planned for a future release.
#' @param kernel An optional character vector that overrides \code{pattern}'s \code{kernel}
#'   attribute. Currently only supports \code{c("exponential", "gaussian")}. If
#'   \code{NULL}, defaults to the attribute of the \code{pattern}.
#' @param initval Optional named numeric vector of initial parameter values:
#'   \code{c(mu, k, alpha, sigma)}. If \code{NULL}, defaults are used.
#' @param max_iter Maximum number of iterations for the optimization loops. Default
#'   is \code{10000}.
#' @param MLE_optimization_method Numerical optimization method used for MLE.
#'   Default is \code{"Nelder-Mead"}. Ignored when \code{method = "EM"}.
#' @param verbose Logical. If \code{TRUE} (default), prints progress during fitting.
#' @param ... Additional arguments passed to the fitting method. For
#'   \code{"EM"}: \code{tol}, \code{uniroot_tolerance},
#'   \code{optimize_tolerance}.
#'
#' @return A list containing estimated parameters, their log-likelihood (\code{loglik}),
#'  and fitting diagnostics.
#'
#' @seealso \code{\link{rsthawkes}} for simulation,
#'   \code{\link{plot.sth}}, \code{\link{print.sth}}, and \code{\link{summary.sth}}
#'   for a summary of the input data.
#'
#' @references
#' Bernabeu, A., Zhuang, J., and Mateu, J. (2025). Spatio-temporal Hawkes point
#' processes: A review. \emph{Journal of Agricultural, Biological and
#' Environmental Statistics}, 30(1), 89--119.
#' \url{https://doi.org/10.1007/s13253-024-00653-7}
#'
#' @export
stppm.sth <- function(pattern, method = c("MLE", "EM", "INLA"),
                      kernel = NULL,
                      initval = NULL,
                      max_iter = 10000,
                      MLE_optimization_method = "Nelder-Mead",
                      verbose = TRUE, ...) {

  ###---/// Input validation ///---####

  if (!is.sth(pattern)) stop("'pattern' must be an object of class 'sth'.")

  t_region <- attr(pattern, "t_region")
  s_region <- attr(pattern, "s_region")

  method <- match.arg(method)

  # kernel: explicit argument overrides attribute, attribute overrides default
  if (is.null(kernel)) {
    kernel <- attr(pattern, "kernel")
  }
  if (is.null(kernel)) {
    warning("No kernel specified or found in attributes. Defaulting to c(\"exponential\", \"gaussian\").")
    kernel <- c("exponential", "gaussian")
  }

  if (!identical(kernel, c("exponential", "gaussian"))) {
    stop("stppm currently only supports kernel = c(\"exponential\", \"gaussian\").")
  }

  # Ensure s_region is an axis-aligned rectangle
  if (inherits(s_region, "owin")) {
    is_rect <- spatstat.geom::is.rectangle(s_region)
    if (method == "EM") {
      bound_X1 <- s_region$xrange[1]; bound_X2 <- s_region$xrange[2]
      bound_Y1 <- s_region$yrange[1]; bound_Y2 <- s_region$yrange[2]
    }
  } else {
    # If it's a manual matrix/poly, check if it forms an axis-aligned rectangle
    # An axis-aligned rectangle has exactly 2 unique X and 2 unique Y values
    is_rect <- (length(unique(s_region[, 1])) == 2 &&
                  length(unique(s_region[, 2])) == 2)
    if (method == "EM") {
      bound_X1 <- range(s_region[, 1])[1]; bound_X2 <- range(s_region[, 1])[2]
      bound_Y1 <- range(s_region[, 2])[1]; bound_Y2 <- range(s_region[, 2])[2]
    }
  }
  if (!is_rect) {
    stop("stppm currently only supports axis-aligned rectangular 's_region'.")
  }

  if (method == "EM" && !missing(MLE_optimization_method)) {
    warning("'MLE_optimization_method' is ignored when method = \"EM\".")
  } else if (method == "MLE") {
    valid_mle_methods <- c("Nelder-Mead", "BFGS", "CG", "L-BFGS-B",
                           "SANN", "Brent", "fletcher_powell")
    if (!MLE_optimization_method %in% valid_mle_methods) {
      stop(paste0("'MLE_optimization_method' must be one of: ",
                  paste(valid_mle_methods, collapse = ", ")))
    }
  }

  ###---/// Initial values ///---####

  # Internal convention: (mu, a, b, sig_variance)
  # where a = k, b = alpha, sig_variance = sigma^2
  # User-facing convention: (mu, k, alpha, sigma)

  if (is.null(initval)) {
    initval_internal <- c(
      mu          = length(pattern$t) / st_volume(pattern) / 2,
      a           = 0.5,
      b           = 1,
      sig_variance = 0.1^2
    )
  } else {
    if (length(initval) != 4 || is.null(names(initval)) ||
        !all(c("mu", "k", "alpha", "sigma") %in% names(initval))) {
      stop("'initval' must be a named vector with names: mu, k, alpha, sigma.")
    }
    initval_internal <- c(
      mu           = initval[["mu"]],
      a            = initval[["k"]],
      b            = initval[["alpha"]],
      sig_variance = initval[["sigma"]]^2
    )
  }

  ###---/// MLE, EM, INLA ///---####

  result_internal <- switch(method,
                            "MLE"  = .stppm_MLE(t        = pattern$t,
                                                x        = pattern$x,
                                                y        = pattern$y,
                                                t_region = t_region,
                                                s_region = s_region,
                                                initval_internal = initval_internal,
                                                max_iter = max_iter,
                                                verbose  = verbose,
                                                optimization_method = MLE_optimization_method,
                                                ...),
                            "EM"   = .stppm_EM(t        = pattern$t,
                                               x        = pattern$x,
                                               y        = pattern$y,
                                               t_region = t_region,
                                               s_region = s_region,
                                               bound_X1 = bound_X1, bound_X2 = bound_X2,
                                               bound_Y1 = bound_Y1, bound_Y2 = bound_Y2,
                                               initval_internal = initval_internal,
                                               max_iter = max_iter,
                                               verbose  = verbose,
                                               ...),
                            "INLA" = stop("INLA is not yet implemented.")
  )

  ###---/// Convert output to user-facing names ///---####

  # Internal: a = k, b = alpha, sig = sqrt(sig_variance) = sigma

  result <- list(
    mu       = result_internal$mu,
    k        = result_internal$a,
    alpha    = result_internal$b,
    sigma    = result_internal$sig,  # already converted to std in internal functions
    loglik   = result_internal$loglik,
    method   = method,
    kernel   = kernel
  )

  if (method == "MLE") {
    result$MLE_optimization_method <- MLE_optimization_method
  }

  if (method == "EM") {
    result$iterations <- result_internal$iterations
    result$P_matrix   <- result_internal$P_matrix
  }

  return(invisible(result))
}


