#' Generate spatio-temporal Hawkes point pattern.
#'
#' Generates a realisation of a spatio-temporal Hawkes point process using
#' either the Parents-and-Offspring or Acceptance-Rejection methods.
#'
#' @param mu Background intensity: a positive constant or a positive function of
#'   space \code{mu(x, y)}.
#' @param kernel Triggering kernel: character vector of length 2 specifying the
#'   temporal and spatial kernel. Currently only \code{c("exponential", "gaussian")}
#'   is supported.
#' @param params Named list or named vector of parameters for the chosen kernel.
#'   For \code{c("exponential", "gaussian")}: \code{k} (branching ratio,
#'   in [0,1)), \code{alpha} (temporal decay rate), \code{sigma} (spatial standard
#'   deviation).
#' @param t_region Temporal range as \code{c(start, end)}.
#' @param s_region Spatial region: a \code{spatstat.geom::owin} object or a
#'   2-column matrix of polygon vertices.
#' @param method Simulation method: either \code{"PO"} (the Parents-and-Offspring
#'   method, default) or \code{"AR"} (Acceptance-Rejection, a.k.a. Ogata's thinning
#'   algorithm).
#' @param past_points Optional history of previous events: data.frame with columns
#'   \code{t}, \code{x}, \code{y} of prior events (all with \code{t} strictly less
#'   than the start of \code{t_region}). Can also be used to mitigate temporal edge
#'   effects as it adds a temporal buffer at the start of \code{t_region}.
#' @param mu_max Upper bound on \code{mu}: positive constant. Useful for \code{method = "AR"},
#'   and for non-constant \code{mu} in both \code{"PO"} and \code{"AR"}. If \code{NULL},
#'   an upper bound is estimated when necessary with a 20x20 grid search followed
#'   by an optimization using the "L-BFGS-B" option of \code{optim}.
#'
#' @details
#' Two simulation methods are available. The Parents-and-Offspring method
#' (\code{"PO"}) simulates the process by explicitly constructing the
#' branching structure, and records the generation of each event. It is
#' generally faster, especially for large branching ratios. The
#' Acceptance-Rejection method (\code{"AR"}) uses Ogata's modified thinning
#' algorithm (Ogata, 1981) and does not track generations.
#'
#' To mitigate spatial edge effects, both methods simulate events in a region
#' slightly larger than \code{s_region} (expanded by \code{4 * sigma} in each
#' direction), retaining only events that fall inside \code{s_region} in the
#' final output. Temporal edge effects can be mitigated manually via
#' \code{past_points}.
#'
#' @return An object of class \code{sth} (a data frame with additional
#' attributes) with columns \code{t}, \code{x}, \code{y}, and
#' \code{generation} (the latter is \code{NA} for method \code{"AR"}).
#' Attributes include \code{t_region}, \code{s_region}, \code{kernel},
#' \code{params}, and \code{mu}.
#'
#' @references
#' Bernabeu, A., Zhuang, J., and Mateu, J. (2025). Spatio-temporal Hawkes point
#' processes: A review. \emph{Journal of Agricultural, Biological and
#' Environmental Statistics}, 30(1), 89--119.
#' \url{https://doi.org/10.1007/s13253-024-00653-7}
#'
#' Ogata, Y. (1981). On Lewis' simulation method for point processes.
#' \emph{IEEE Transactions on Information Theory}, 27(1), 23--31.
#' \url{https://doi.org/10.1109/TIT.1981.1056305}
#'
#' @seealso
#' \code{\link{stppm.sth}} for parameter estimation. \cr
#' \code{\link{plot.sth}},
#' \code{\link{print.sth}}, \code{\link{summary.sth}} for visualisation and
#' summary of the output.
#'
#' @examples
#' library(spatstat.geom)
#'
#' # Constant background intensity, rectangular region, PO method:
#' sim <- rsthawkes(
#'   mu = 0.3,
#'   kernel = c("exponential", "gaussian"),
#'   params = list(k = 0.7, alpha = 1.0, sigma = 0.05),
#'   t_region = c(0, 10),
#'   s_region = owin(xrange = c(-3, 3), yrange = c(-3, 3)),
#'   method = "PO"
#' )
#'
#' # Spatially varying background intensity, polygonal region:
#' mu_fn <- function(x, y) {
#'   5 * (exp(-(x^2 + y^2) / 0.3) +
#'        exp(-((x - 1)^2 + (y - sqrt(3))^2) / 0.3) +
#'        exp(-((x + 1)^2 + (y - sqrt(3))^2) / 0.3))
#' }
#' poly <- matrix(c(
#'   4,    0,
#'   2,    3.46,
#'   -2,    3.46,
#'   -4,    0,
#'   -2,   -3.46,
#'   2,   -3.46
#' ), ncol = 2, byrow = TRUE)
#' past_points <- data.frame(
#'   t = rep(-0.5, 50),
#'   x = seq(-2, 2, length.out = 50),
#'   y = rep(-2, 50)
#' )
#' sim <- rsthawkes(
#'   mu = mu_fn,
#'   kernel = c("exponential", "gaussian"),
#'   params = list(k = 0.5, alpha = 1.0, sigma = 0.05),
#'   t_region = c(0, 10),
#'   s_region = poly,
#'   method = "PO",
#'   past_points = past_points
#' )
#'
#' @importFrom spatstat.geom vertices is.rectangle area.owin owin
#' @importFrom Rcpp sourceCpp
#' @export
rsthawkes <- function(mu, kernel = c("exponential", "gaussian"), params,
                      t_region = NULL, s_region = NULL,
                      method = c("PO", "AR"),
                      past_points = NULL, mu_max = NULL) {

  ###---/// Preliminaries ///---####

  method <- match.arg(method) # Match against allowed values. Defaults to the first option.

  params <- as.list(params) # Force params to be a list

  if (length(kernel) != 2)
    stop("Kernel must be a vector of length 2: c(temporal_part, spatial_part). Example: c(\"exponential\", \"gaussian\").")

  if (kernel[1] == "exponential" && kernel[2] == "gaussian") {
    req_names <- c("k", "alpha", "sigma") # Check for required names

    if (is.null(names(params)) || !all(req_names %in% names(params))) {
      stop(paste0(
        "Invalid 'params' argument. For this kernel, you must provide a named list.\n",
        "Expected names: ", paste(req_names, collapse = ", "), "\n",
        "Example: params = list(k=0.5, alpha=1, sigma=0.05)"
      ))
    }
    if (length(params) != 3) stop("The exponential-temporal and gaussian-spatial kernel requires 3 params: k, alpha, sigma.")
    if (params$alpha <= 0) stop("'alpha' must be positive.")
    if (params$sigma <= 0) stop("'sigma' must be positive.")
    if (params$k < 0) stop("'k' must be in [0, 1).")
    if (params$k >= 1) stop("The branching ratio 'k' must be smaller than 1 to ensure stability of the process.'k' must be in [0, 1).")

    buffer <- 4 * params$sigma # a buffer of 4*sigma used later in spatial buffering
  } else {
    # stop("Kernel '", kernel, "' not recognized. Available options:
    # c(\"exponential\", \"gaussian\").")
    stop("Kernel ", paste0("c(", paste(dQuote(kernel), collapse = ", "), ")"), " not recognized.")
  }

  if (!is.function(mu)) {
    if (mu <= 0) stop("'mu' must be positive.")
    if (!is.null(mu_max)) {
      if (mu_max <= 0) stop("'mu_max' must be positive.")
      if (mu_max != mu) {
        if (method == "AR") {
          warning("When mu is constant, mu_max is expected to equal mu! Overriding mu_max with mu.")
        } else {
          warning("When mu is constant, mu_max is expected to equal mu!")
        }
      }
    }
  }
  if (is.function(mu)) {
    # Check if function takes two arguments (x, y)
    if (length(formals(mu)) != 2) {
      stop("'mu' must be a function of space only, taking exactly two arguments: 'x' and 'y'.")
    }
  }

  if (is.null(s_region)) {
    stop("You must provide 's_region' (either a spatstat.geom::owin object or a 2-column matrix of vertices).")
  }
  if (inherits(s_region, "owin")) {
    v <- spatstat.geom::vertices(s_region)
    poly <- cbind(v$x, v$y) # poly stands for polygon
    poly_is_rectangle <- spatstat.geom::is.rectangle(s_region) # helpful later for optimization purposes
  } else if (is.matrix(s_region) && ncol(s_region) == 2) {
    poly <- s_region # poly stands for polygon
    # If it's a manual matrix/poly, check if it forms an axis-aligned rectangle
    # An axis-aligned rectangle has exactly 2 unique X and 2 unique Y values
    poly_is_rectangle <- (length(unique(s_region[,1])) == 2 && length(unique(s_region[,2])) == 2)
  } else {
    stop("'s_region' must be a spatstat.geom::owin object or a 2-column matrix of vertices.")
  }

  if (!is.matrix(poly) || ncol(poly) != 2) {
    stop("'poly' must be a matrix with 2 columns (x, y).")
  }
  # Remove duplicate last row if the polygon is closed
  if (nrow(poly) > 1 && all(poly[1, ] == poly[nrow(poly), ])) {
    poly <- poly[-nrow(poly), , drop = FALSE]
  }

  if (is.null(t_region)) {
    stop("You must provide 't_region' as a vector: c(start, end).")
  }
  if (length(t_region) != 2) {
    stop("'t_region' must be a vector of length 2: c(start, end).")
  }
  if (t_region[1] >= t_region[2]) {
    stop("'t_region' must be a vector c(start, end), where 'start' is strictly less than 'end'.")
  }

  if (!is.null(past_points)) {
    if (!all(c("t", "x", "y") %in% names(past_points))) {
      stop("past_points must be a data.frame containing columns 't', 'x', and 'y'.")
    }
    if (any(past_points$t >= t_region[1])) {
      stop("All points in 'past_points' must have a time 't' strictly less than the start of 't_region'.")
    }
    if (!"generation" %in% names(past_points)) {
      past_points$generation <- -1
    }
  }

  ###---/// Spatial buffering ///---####
  # Edge effect mitigation: we simulate in a larger region than the input polygon,
  # as some points falling outside the polygon can generate offspring falling back
  # inside the polygon. Points outside the polygon are only removed in the final
  # output.
  # We use 4*sigma as a heuristic for spatial extension.
  xrange <- range(poly[,1])
  yrange <- range(poly[,2])

  buffer_xmin <- xrange[1] - buffer
  buffer_xmax <- xrange[2] + buffer
  buffer_ymin <- yrange[1] - buffer
  buffer_ymax <- yrange[2] + buffer

  area_of_buffered_region <- (buffer_xmax - buffer_xmin) * (buffer_ymax - buffer_ymin)
  t_duration <- t_region[2] - t_region[1]

  ###---/// PO & AR ///---####
  output_df <- NULL
  if (method=="PO") {
    ###---/// PO ///---####

    # Estimate mu_max if needed:
    if (is.function(mu) && is.null(mu_max)) {
      mu_max <- .estimate_mu_max(mu, buffer_xmin, buffer_xmax, buffer_ymin, buffer_ymax)
    }

    # Generate Background on buffered region
    background_mat <- .simulate_background_st_hawkes(mu, mu_max,
                                                     buffer_xmin, buffer_xmax,
                                                     buffer_ymin, buffer_ymax,
                                                     t_region)

    if (nrow(background_mat) == 0) {
      # Early exit if empty
      output_df <- data.frame(t=numeric(0), x=numeric(0), y=numeric(0), generation=integer(0))
    } else {
      # Run Rcpp PO simulation
      params_vec <- c(params$k, params$alpha, params$sigma)
      output <- cpp_po_algorithm(background_mat, kernel, params_vec,
                                 poly, t_region,
                                 poly_is_rectangle,
                                 past_points)

      output_df <- as.data.frame(output)
    }

  } else if (method=="AR") {
    ###---/// AR ///---####

    # Intensity Bounding
    if (is.function(mu) && is.null(mu_max)) { # Estimate mu_max if needed:
      mu_max <- .estimate_mu_max(mu, buffer_xmin, buffer_xmax, buffer_ymin, buffer_ymax)
    } else if (!is.function(mu)) {
      mu_max <- mu
    }

    # Prepare to call the C++ code of the Ogata's Modified Thinning algorithm
    is_mu_func <- is.function(mu)
    mu_fn <- if (is_mu_func) mu else function(x, y) { return(mu) }
    mu_constant <- if (!is_mu_func) mu else 0.0
    params_vec <- c(params$k, params$alpha, params$sigma)
    past_t <- if(!is.null(past_points)) past_points$t else numeric(0)
    past_x <- if(!is.null(past_points)) past_points$x else numeric(0)
    past_y <- if(!is.null(past_points)) past_points$y else numeric(0)

    # Call Ogata's Modified Thinning algorithm
    res <- cpp_ar_algorithm(mu_constant, is_mu_func, mu_fn, mu_max,
                            kernel, params_vec,
                            poly, t_region,
                            poly_is_rectangle,
                            buffer_xmin, buffer_xmax,
                            buffer_ymin, buffer_ymax,
                            past_t, past_x, past_y)

    output_df <- data.frame(t = res$t, x = res$x, y = res$y, generation = NA)
    # The 'generation = NA' ensures structure matches PO output
  }

  ###---/// Final Formatting ///---####

  # Sort if there are points
  if (nrow(output_df) > 0) {
    output_df <- output_df[order(output_df$t), ]
  }

  rownames(output_df) <- NULL # Clean row names

  ###---/// Class Assignment ///---####

  class(output_df) <- c("sth", "data.frame")

  # Required attributes:
  attr(output_df, "s_region") <- s_region
  attr(output_df, "t_region") <- t_region

  # Other optional attributes:
  attr(output_df, "kernel") <- kernel
  attr(output_df, "params") <- params
  attr(output_df, "mu") <- mu
  attr(output_df, "simulation_method") <- method
  attr(output_df, "call")   <- match.call()
  # Capture the seed if .Random.seed exists
  if (exists(".Random.seed")) attr(output_df, "seed") <- .Random.seed

  check_sth(output_df)
  return(output_df)
}


