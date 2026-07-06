

#' @title stppm
#' @description Generic function for \code{\link{stppm.sth}}.
#' @param pattern An object of class \code{sth}.
#' @param ... Arguments passed to \code{\link{stppm.sth}}.
#' @export
stppm <- function(pattern, ...) UseMethod("stppm")


#' Fit spatio-temporal Hawkes point pattern
#'
#' Estimates the parameters of a spatio-temporal Hawkes model from an observed \code{sth}
#' point pattern using maximum likelihood estimation (MLE) or the Expectation-Maximisation
#' algorithm (EM).
#'
#' @param pattern An object of class \code{sth}. Its \code{s_region}
#'   attribute must be an axis-aligned rectangle (see Details).
#' @param method Estimation method: \code{"MLE"} (default) or \code{"EM"}.
#'   \code{"INLA"} is planned for a future release.
#' @param kernel An optional character vector that overrides \code{pattern}'s \code{kernel}
#'   attribute. Currently only supports \code{c("exponential", "gaussian")}. If
#'   \code{NULL}, defaults to the attribute of the \code{pattern}.
#' @param initval Optional named numeric vector of initial parameter values:
#'   \code{c(mu, k, alpha, sigma)}. If \code{NULL}, defaults are used.
#' @param max_iter Maximum number of iterations for the optimization loops. Default
#'   is \code{10000}.
#' @param verbose Logical. If \code{TRUE} (default), prints progress during fitting.
#' @param MLE_optimization_method Numerical optimization method used for MLE.
#'   Default is \code{"Nelder-Mead"}. Available options: \code{"Nelder-Mead"},
#'   \code{"BFGS"}, \code{"CG"}, \code{"L-BFGS-B"}, \code{"SANN"},
#'   \code{"Brent"}, and \code{"fletcher_powell"} (see \code{\link{fletcher_powell}}).
#'   The first six are passed to \code{\link[stats]{optim}}; see its documentation
#'   for details on each method. Ignored when \code{method = "EM"}.
#' @param MLE_reltol Relative convergence tolerance for the log-likelihood optimizer,
#'   passed as \code{reltol} to \code{\link[stats]{optim}}. Only used when
#'   \code{MLE_optimization_method} is not \code{"fletcher_powell"}. Default is
#'   \code{sqrt(.Machine$double.eps)}. Ignored when \code{method = "EM"}.
#' @param EM_reltol Relative convergence tolerance for the outer EM loop,
#'   measured as the maximum relative change in parameters between iterations.
#'   Default is \code{1e-5}. Ignored when \code{method = "MLE"}.
#' @param uniroot_tolerance Tolerance for the root-finding step in the EM
#'   M-step (used to update \code{alpha}). Default is \code{1e-5}. Ignored
#'   when \code{method = "MLE"}.
#' @param optimize_tolerance Tolerance for the scalar optimisation step in the
#'   EM M-step (used to update \code{sigma}). Default is \code{1e-5}. Ignored
#'   when \code{method = "MLE"}.
#' @param ... Not used directly at the moment. Required for S3 method compatibility
#'   with the \code{stppm} generic. All valid arguments are explicitly declared
#'   above; passing unrecognized arguments will produce an error.
#'
#' @details
#' \code{stppm} currently only supports an axis-aligned rectangular
#' \code{s_region} (either a rectangular \code{spatstat.geom::owin} object,
#' or a 2-column matrix forming an axis-aligned rectangle). Non-rectangular
#' or polygonal observation windows are not yet supported for parameter
#' estimation, even though they are supported for simulation via
#' \code{\link{rsthawkes}}.
#'
#' When \code{MLE_optimization_method = "fletcher_powell"}, the internal
#' convergence tolerance is fixed at \code{.Machine$double.eps^(2/3)} and
#' cannot be controlled via \code{MLE_reltol}.
#'
#' @return A list containing estimated parameters, their log-likelihood (\code{loglik}),
#'  and fitting diagnostics.
#'
#' @seealso \code{\link{rsthawkes}} for simulation, \cr
#'   \code{\link{plot.sth}}, \code{\link{print.sth}}, \code{\link{summary.sth}}
#'   for visualisation and summary of the input data.
#'
#' @references
#' Bernabeu, A., Zhuang, J., and Mateu, J. (2025). Spatio-temporal Hawkes point
#' processes: A review. \emph{Journal of Agricultural, Biological and
#' Environmental Statistics}, 30(1), 89--119.
#' \url{https://doi.org/10.1007/s13253-024-00653-7}
#'
#' @examples
#' library(spatstat.geom)
#'
#' # Simulation
#' sim <- rsthawkes(
#'   mu = 0.15,
#'   params = list(k = 0.5, alpha = 1, sigma = 0.1),
#'   t_region = c(0, 10),
#'   s_region = owin(xrange = c(-3, 3), yrange = c(-3, 3))
#' )
#'
#' # Initial values
#' initval <- c(mu = (length(sim$t)/st_volume(sim))/2,
#'              k = 0.5,
#'              alpha = 0.2,
#'              sigma = 0.2)
#' \donttest{
#' # Fitting
#' fit_mle <- stppm(sim, method = "MLE", initval = initval)
#' fit_em  <- stppm(sim, method = "EM", initval = initval)
#' }
#' @export
stppm.sth <- function(pattern, method = c("MLE", "EM", "INLA"),
                      kernel = NULL,
                      initval = NULL,
                      max_iter = 10000,
                      verbose = TRUE,
                      MLE_optimization_method = c("Nelder-Mead", "BFGS", "CG",
                                                  "L-BFGS-B", "SANN", "Brent",
                                                  "fletcher_powell"),
                      MLE_reltol = sqrt(.Machine$double.eps),
                      EM_reltol = 1e-5,
                      uniroot_tolerance = 1e-5,
                      optimize_tolerance = 1e-5,
                      ...) {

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

  if (method == "MLE") {
    MLE_optimization_method <- match.arg(MLE_optimization_method)
  }

  # Warning if MLE-specific args are passed to EM or if EM-specific args are passed to MLE:
  MLE_only_args <- c("MLE_optimization_method", "MLE_reltol")
  EM_only_args <- c("EM_reltol", "uniroot_tolerance", "optimize_tolerance")

  if (method == "MLE") {
    passed_EM_args <- EM_only_args[!c(
      missing(EM_reltol),
      missing(uniroot_tolerance),
      missing(optimize_tolerance)
    )]
    if (length(passed_EM_args) > 0) {
      warning(paste0("The following arguments are ignored when method = \"MLE\": ",
                     paste(passed_EM_args, collapse = ", ")))
    }
  }
  if (method == "EM") {
    passed_MLE_args <- MLE_only_args[!c(
      missing(MLE_optimization_method),
      missing(MLE_reltol)
    )]
    if (length(passed_MLE_args) > 0) {
      warning(paste0("The following arguments are ignored when method = \"EM\": ",
                     paste(passed_MLE_args, collapse = ", ")))
    }
  }

  # Warning if MLE_reltol is set but MLE_optimization_method is fletcher_powell:
  if (method == "MLE" && MLE_optimization_method == "fletcher_powell" && !missing(MLE_reltol)) {
    warning("'MLE_reltol' is ignored when MLE_optimization_method = \"fletcher_powell\". ",
            "Its convergence tolerance is fixed at .Machine$double.eps^(2/3).")
  }

  # Catch any unexpected arguments passed via '...'
  # '...' is required by R's S3 dispatch system for stppm.sth to receive
  # arguments passed to the generic stppm(). However, all valid arguments
  # are explicitly declared above, so any extra arguments are caught here.
  dots <- list(...)
  if (length(dots) > 0) {
    stop(paste0("unused arguments: ", paste(names(dots), collapse = ", ")))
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
                                                MLE_optimization_method = MLE_optimization_method,
                                                MLE_reltol = MLE_reltol),
                            "EM"   = .stppm_EM(t        = pattern$t,
                                               x        = pattern$x,
                                               y        = pattern$y,
                                               t_region = t_region,
                                               s_region = s_region,
                                               bound_X1 = bound_X1, bound_X2 = bound_X2,
                                               bound_Y1 = bound_Y1, bound_Y2 = bound_Y2,
                                               initval_internal = initval_internal,
                                               max_iter = max_iter,
                                               verbose = verbose,
                                               EM_reltol = EM_reltol,
                                               uniroot_tolerance = uniroot_tolerance,
                                               optimize_tolerance = optimize_tolerance),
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


