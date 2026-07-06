
##########################.
# Imports and globals ----
##########################.


#' @importFrom ggplot2 ggplot aes geom_point geom_polygon scale_color_gradient
#'   scale_color_viridis_d theme_minimal labs facet_wrap coord_equal
#' @importFrom spatstat.geom vertices is.rectangle area.owin owin area
#' @importFrom utils head
NULL


utils::globalVariables(c("y", "generation_f"))


#############################################################.
# sth class: constructor + main documentation ----
#############################################################.


#' The \code{sth} class
#'
#' Core utilities for creating and validating objects of class \code{sth}
#' (spatio-temporal Hawkes point pattern). \code{as.sth} is the constructor
#' for importing external data into an \code{sth} object (see also
#' \code{\link{rsthawkes}} for simulation-based construction).
#' \code{is.sth} performs a lightweight O(1) structural check and returns
#' \code{TRUE} or \code{FALSE}. \code{check_sth} performs a full O(n)
#' validation including temporal sorting, temporal and spatial containment,
#' and attribute format checks, throwing an informative error if any check
#' fails. \code{print.sth} displays a concise human-readable overview of an
#' \code{sth} object. \code{summary.sth} computes summary statistics of an
#' \code{sth} object, returning an object of class \code{summary.sth}.
#' \code{print.summary.sth} displays the summary in a human-readable format.
#'
#' @param x An \code{sth} object, or for \code{as.sth}, any object coercible to
#'   a data frame. Must contain columns \code{t}, \code{x}, \code{y}, and
#'   \code{generation} to pass validation.
#' @param t_region Temporal range as \code{c(start, end)}.
#' @param s_region Spatial region: a \code{spatstat.geom::owin} object or a
#'   2-column matrix of polygon vertices.
#' @param kernel Optional character vector of length 2 specifying the temporal
#'   and spatial kernel, e.g. \code{c("exponential", "gaussian")}.
#' @param params Optional named list or named vector of kernel parameters,
#'   e.g. \code{list(k = 0.5, alpha = 1, sigma = 0.1)}.
#' @param mu Optional background intensity: a positive constant or a positive function
#'   of space \code{mu(x, y)}.
#' @param simulation_method Optional name of simulation method used to generate
#'   the data. For example \code{"PO"} or \code{"AR"}. Stored as an attribute without
#'   validation.
#' @param object An \code{sth} object (used in \code{summary.sth}).
#' @param ... Additional arguments passed to underlying print methods.
#'
#' @name sth-class
#' @rdname sth-class
#' @examples
#' library(spatstat.geom)
#'
#' # Construct an sth object from a data frame
#' df <- data.frame(t = c(0.5, 1.2, 3.4), x = c(0, 1, -1), y = c(0, 1, -1), generation = c(0, 1, 1))
#' obj <- as.sth(df,
#'               t_region = c(0, 5),
#'               s_region = owin(xrange = c(-3, 3), yrange = c(-3, 3)))
#'
#' # Test and validate
#' is.sth(obj)
#' check_sth(obj)
#'
#' # Print and summarise
#' print(obj)
#' summary(obj)
#' @return \code{as.sth}: an object of class \code{sth}.
#'
#' @seealso
#' \code{\link{plot.sth}} for visualisation. \cr
#' \code{\link{st_volume}} for the spatio-temporal volume. \cr
#' \code{\link{rsthawkes}} for simulation. \cr
#' \code{\link{stppm.sth}} for parameter estimation. \cr
#'
#' @export
as.sth <- function(x, t_region, s_region, kernel = NULL, params = NULL, mu = NULL, simulation_method = NULL) {

  if (!is.data.frame(x)) {
    x <- as.data.frame(x)
  }

  class(x) <- c("sth", "data.frame")

  # Mandatory attributes
  attr(x, "s_region") <- s_region
  attr(x, "t_region") <- t_region

  # Optional attributes
  attr(x, "kernel") <- kernel
  attr(x, "params") <- params
  attr(x, "mu")     <- mu
  attr(x, "simulation_method") <- simulation_method

  check_sth(x)

  return(x)
}


################################################.
# sth class: validators ----
################################################.


#' @rdname sth-class
#' @return \code{is.sth}: \code{TRUE} or \code{FALSE}.
#' @export
is.sth <- function(x) {
  inherits(x, "sth") &&
    is.data.frame(x) &&
    all(c("t", "x", "y", "generation") %in% names(x)) &&
    !is.null(attr(x, "s_region")) &&
    !is.null(attr(x, "t_region"))
}


#' @rdname sth-class
#' @return \code{check_sth}: \code{invisible(TRUE)} if all checks pass,
#'   otherwise an informative error is thrown.
#' @export
check_sth <- function(x) {

  if (!inherits(x, "sth")) {
    stop("Object is not of class 'sth'.")
  }
  if (!is.data.frame(x)) {
    stop("Invalid 'sth' object: must inherit from data.frame.")
  }

  # Check required columns
  required_cols <- c("t", "x", "y", "generation")
  if (!all(required_cols %in% names(x))) {
    stop("Invalid 'sth' object: Missing required columns: ",
         paste(setdiff(required_cols, names(x)), collapse = ", "))
  }

  # Check that all columns have the same length
  if (length(unique(sapply(x, length))) > 1) {
    stop("Invalid 'sth' object: All columns must have identical lengths.")
  }

  # Check for required attributes
  if (is.null(attr(x, "s_region")) || is.null(attr(x, "t_region"))) {
    stop("Invalid 'sth' object: Missing required attributes 's_region' or 't_region'.")
  }

  # Check t_region format
  t_region <- attr(x, "t_region")
  if (!is.numeric(t_region) || length(t_region) != 2) {
    stop("Attribute 't_region' must be a numeric vector of length 2: c(start, end).")
  }
  if (t_region[1] >= t_region[2]) {
    stop("Attribute 't_region' must be c(start, end) with start < end.")
  }

  # Check s_region format
  s_region <- attr(x, "s_region")
  is_owin <- inherits(s_region, "owin")
  is_matrix <- (is.matrix(s_region) && ncol(s_region) == 2)
  if (!is_owin && !is_matrix) {
    stop("Attribute 's_region' must be an 'owin' object or a 2-column matrix of vertices.")
  }

  # Check for temporal sorting
  if (is.unsorted(x$t)) {
    stop("Invalid 'sth' object: Data must be sorted chronologically by 't'.")
  }

  # Check that all points fall within the defined temporal region
  if (nrow(x) > 0) {
    if (any(x$t < t_region[1]) || any(x$t > t_region[2])) {
      stop("Some points in the 'sth' object fall outside the defined 't_region'.")
    }
  }

  # Check that all points fall within the defined spatial region
  s_region <- attr(x, "s_region")
  # Prepare to call cpp_are_points_in_poly:
  if (inherits(s_region, "owin")) {
    v <- spatstat.geom::vertices(s_region)
    poly_mat <- cbind(v$x, v$y)
    is_rect <- spatstat.geom::is.rectangle(s_region)
  } else {
    poly_mat <- s_region
    # Check if matrix is an axis-aligned rectangle
    # An axis-aligned rectangle has exactly 2 unique X and 2 unique Y values
    is_rect <- (length(unique(s_region[,1])) == 2 && length(unique(s_region[,2])) == 2)
  }
  is_inside <- cpp_are_points_in_poly(x$x, x$y, poly_mat, is_rect)
  if (!all(is_inside)) {
    stop("Some points fall outside the defined 's_region'.")
  }

  return(invisible(TRUE))
}


####################################.
# sth class: print and summary ----
####################################.


#' @rdname sth-class
#' @return \code{print.sth}: the \code{sth} object \code{x}, invisibly.
#' @export
print.sth <- function(x, ...) {

  if (!is.sth(x)) stop("Object is not of class 'sth'.")

  cat("Object of class 'sth' (Spatio-Temporal Hawkes Pattern)\n")
  cat("------------------------------------------------------\n")
  cat("Number of events: ", nrow(x), "\n")

  t_region <- attr(x, "t_region")
  s_region <- attr(x, "s_region")

  if (!is.null(t_region)) {
    cat("Temporal range:    [", t_region[1], ", ", t_region[2], "]\n", sep = "")
  }

  if (!is.null(s_region)) {
    if (inherits(s_region, "owin")) {
      area_val <- round(spatstat.geom::area.owin(s_region), 2)
      if (s_region$type == "rectangle") {
        xr <- s_region$xrange; yr <- s_region$yrange
        cat("Spatial region:    [", xr[1], ", ", xr[2], "] x [", yr[1], ", ", yr[2], "] (area: ", area_val, ")\n", sep = "")
      } else {
        cat("Spatial region:    ", s_region$type, " (area: ", area_val, ")\n", sep = "")
      }
    } else if (is.matrix(s_region)) {
      # Check if matrix is an axis-aligned rectangle
      # An axis-aligned rectangle has exactly 2 unique X and 2 unique Y values
      is_rect <- (length(unique(s_region[,1])) == 2 && length(unique(s_region[,2])) == 2)

      if (is_rect) {
        xr <- range(s_region[,1])
        yr <- range(s_region[,2])
        area_val <- round(diff(xr) * diff(yr), 2)
        cat("Spatial region:    [", xr[1], ", ", xr[2], "] x [", yr[1], ", ", yr[2], "] (area: ", area_val, ")\n", sep = "")
      } else {
        # Fallback for polygons
        cat("Spatial region:    Polygon\n")
      }
    } else {
      stop("'s_region' must be an 'owin' object or a 2-column matrix of vertices.")
    }
  }

  mu_val <- attr(x, "mu")
  if (!is.null(mu_val)) {
    # If it's a function, just print "function", otherwise print the value
    mu_display <- if (is.function(mu_val)) "<function>" else mu_val
    cat("Mu:               ", mu_display, "\n")
  }

  k_val <- attr(x, "kernel")
  if (!is.null(k_val)) {
    cat("Temporal Kernel:  ", k_val[1], "\n")
    cat("Spatial Kernel:   ", k_val[2], "\n")
  }

  p_val <- attr(x, "params")
  if (!is.null(p_val)) {
    formatted_params <- paste(names(p_val), p_val, sep = "=", collapse = ", ")
    cat("Parameters:       ", formatted_params, "\n")
  }

  m_val <- attr(x, "simulation_method")
  sm_display <- if (is.null(m_val)) "unknown"
           else if (m_val == "PO") "PO (Parents-and-Offspring)"
           else if (m_val == "AR") "AR (Acceptance-Rejection)"
           else m_val
  cat("Simulation method:", sm_display, "\n")

  # Preview of Data
  cat("\nPreview (first 6 rows):\n")
  print.data.frame(head(x, ...))
  # Note: print(head(x, ...)) would cause infinite recursion since head() preserves the 'sth' class.

  # Return the object invisibly
  invisible(x)
}


#' @rdname sth-class
#' @return \code{summary.sth}: an object of class \code{summary.sth}, a named
#'   list containing summary statistics of the \code{sth} object.
#' @export
summary.sth <- function(object, ...) {

  if (!is.sth(object)) stop("Object is not of class 'sth'.")

  s <- list(
    n_events          = nrow(object),
    t_region          = attr(object, "t_region"),
    s_region          = attr(object, "s_region"),
    mu                = attr(object, "mu"),
    kernel            = attr(object, "kernel"),
    params            = attr(object, "params"),
    simulation_method = attr(object, "simulation_method"),
    emp_intensity     = nrow(object) / st_volume(object),
    max_generation    = if (all(is.na(object$generation))) NA else max(object$generation, na.rm = TRUE),
    gen_table         = if (all(is.na(object$generation))) NULL else {
      max_gen <- max(object$generation, na.rm = TRUE)
      table(factor(object$generation, levels = 0:max_gen))
    }
  )

  class(s) <- "summary.sth"
  return(s)
}


#' @rdname sth-class
#' @return \code{print.summary.sth}: the \code{summary.sth} object \code{x},
#'   invisibly.
#' @export
print.summary.sth <- function(x, ...) {

  cat("Summary of 'sth' object (Spatio-Temporal Hawkes Pattern)\n")
  cat("--------------------------------------------------------\n")
  cat("Number of events:     ", x$n_events, "\n")

  if (!is.null(x$t_region)) {
    cat("Temporal range:        [", x$t_region[1], ", ", x$t_region[2], "]\n", sep = "")
  }

  if (!is.null(x$s_region)) {
    if (inherits(x$s_region, "owin")) {
      area_val <- round(spatstat.geom::area.owin(x$s_region), 2)
      if (x$s_region$type == "rectangle") {
        xr <- x$s_region$xrange; yr <- x$s_region$yrange
        cat("Spatial region:        [", xr[1], ", ", xr[2], "] x [", yr[1], ", ", yr[2], "] (area: ", area_val, ")\n", sep = "")
      } else {
        cat("Spatial region:        ", x$s_region$type, " (area: ", area_val, ")\n", sep = "")
      }
    } else if (is.matrix(x$s_region)) {
      # Check if matrix is an axis-aligned rectangle
      # An axis-aligned rectangle has exactly 2 unique X and 2 unique Y values
      is_rect <- (length(unique(x$s_region[,1])) == 2 && length(unique(x$s_region[,2])) == 2)
      if (is_rect) {
        xr <- range(x$s_region[,1])
        yr <- range(x$s_region[,2])
        area_val <- round(diff(xr) * diff(yr), 2)
        cat("Spatial region:        [", xr[1], ", ", xr[2], "] x [", yr[1], ", ", yr[2], "] (area: ", area_val, ")\n", sep = "")
      } else {
        # Fallback for polygons
        cat("Spatial region:        Polygon\n")
      }
    } else {
      stop("'s_region' must be an 'owin' object or a 2-column matrix of vertices.")
    }
  }

  cat("\n")

  cat("Empirical intensity:  ", round(x$emp_intensity, 4), "\n")

  if (!is.null(x$mu)) {
    mu_display <- if (is.function(x$mu)) "<function>" else x$mu
    cat("Mu:                   ", mu_display, "\n")
  }

  if (!is.null(x$kernel)) {
    cat("Temporal kernel:      ", x$kernel[1], "\n")
    cat("Spatial kernel:       ", x$kernel[2], "\n")
  }

  if (!is.null(x$params)) {
    formatted_params <- paste(names(x$params), x$params, sep = "=", collapse = ", ")
    cat("Parameters:           ", formatted_params, "\n")
  }

  m_val <- x$simulation_method
  sm_display <- if (is.null(m_val)) "unknown"
           else if (m_val == "PO") "PO (Parents-and-Offspring)"
           else if (m_val == "AR") "AR (Acceptance-Rejection)"
           else m_val
  cat("Simulation method:    ", sm_display, "\n")

  if (!is.na(x$max_generation)) {
    cat("\n")
    cat("Generation distribution:\n")
    gen_counts <- as.integer(x$gen_table)
    gen_names  <- as.integer(names(x$gen_table))
    total      <- sum(gen_counts)
    for (i in seq_along(gen_names)) {
      gen  <- gen_names[i]
      cnt  <- gen_counts[i]
      pct  <- round(100 * cnt / total, 1)
      label <- if (gen == 0) "  Gen 0 (background):" else paste0("  Gen ", gen, ":")
      cat(formatC(label, width = 22, flag = "-"), cnt, paste0("events (", pct, "%)\n"))
    }
  }

  invisible(x)
}


######################.
# sth class: plot ----
######################.


#' Plot an \code{sth} object
#'
#' Plots a spatio-temporal Hawkes point pattern, with events coloured by time
#' or by generation.
#'
#' @param x An object of class \code{sth}.
#' @param generations Logical. If \code{FALSE} (default), events are coloured
#'   by time. If \code{TRUE}, events are coloured by generation.
#' @param facet Logical. If \code{TRUE}, the plot is faceted by generation.
#'   Only used when \code{generations = TRUE}. Default is \code{FALSE}.
#' @param main Plot title.
#' @param sub Plot subtitle.
#' @param xlab x-axis label.
#' @param ylab y-axis label.
#' @param legend_title Legend title. Defaults to \code{"Time"} when
#'   \code{generations = FALSE} and \code{"Generation"} when
#'   \code{generations = TRUE}.
#' @param ... Additional arguments passed to \code{\link[ggplot2]{geom_point}},
#'   such as \code{size} or \code{shape}.
#'
#' @examples
#' library(spatstat.geom)
#'
#' sim <- rsthawkes(
#'   mu = 0.3,
#'   kernel = c("exponential", "gaussian"),
#'   params = list(k = 0.5, alpha = 1.0, sigma = 0.05),
#'   t_region = c(0, 10),
#'   s_region = owin(xrange = c(-3, 3), yrange = c(-3, 3)),
#'   method = "PO"
#' )
#'
#' # Colour by time
#' plot(sim)
#'
#' # Colour by generation
#' plot(sim, generations = TRUE)
#'
#' # Facet by generation
#' plot(sim, generations = TRUE, facet = TRUE)
#'
#' @return A \code{ggplot} object.
#'
#' @seealso \code{\link{print.sth}} for a text summary and \code{\link{summary.sth}}
#' for summary statistics.
#'
#' @export
plot.sth <- function(x, generations = FALSE, facet = FALSE,
                     main = NULL, sub = NULL, xlab = NULL, ylab = NULL,
                     legend_title = NULL, ...) {

  if (!is.sth(x)) stop("Object is not of class 'sth'.")

  if (facet && !generations) {
    warning("'facet = TRUE' is only used when 'generations = TRUE'. Ignoring.")
  }

  t_region <- attr(x, "t_region")
  s_region <- attr(x, "s_region")

  # Precompute boundary if it exists
  boundary_layer <- NULL
  if (!is.null(s_region)) {
    # Extract vertices as a data frame
    if (inherits(s_region, "owin")) {
      boundary_df <- as.data.frame(spatstat.geom::vertices(s_region))
    } else if (is.matrix(s_region)) {
      boundary_df <- data.frame(x = s_region[, 1], y = s_region[, 2])
    } else {
      stop("'s_region' must be an 'owin' object or a 2-column matrix of vertices.")
    }
    boundary_layer <- geom_polygon(
      data = boundary_df,
      aes(x = x, y = y),
      fill = NA,
      color = "black",
      linetype = "dashed",
      inherit.aes = FALSE # Prevents the polygon from trying to use x/y/color aesthetics from 'x'
    )
  }

  if (generations) {

    # Check if generation data actually exists
    if (all(is.na(x$generation))) {
      warning(
        "This 'sth' object has no 'generation' data.\n",
        "This happens if it was simulated using the 'AR' method (Ogata's Thinning), ",
        "which does not track generational branching, or if data was imported without ",
        "generation labels."
      )
    }

    # Standardize missing values: convert NaN to NA so ggplot treats them the same
    if (any(is.nan(x$generation))) {
      x$generation[is.nan(x$generation)] <- NA
    }

    # Ensure generation is treated as a discrete factor for color mapping,
    # with explicit levels 0:max_gen. Missing generations appear as empty levels
    max_gen <- max(x$generation, na.rm = TRUE)
    x$generation_f <- factor(x$generation, levels = 0:max_gen)

    # Plot
    p <- ggplot(x, aes(x = x, y = y, color = generation_f)) +
      boundary_layer + # we add boundary first so points appear on top
      geom_point(alpha = 0.7, ...) +
      scale_color_viridis_d(
        name = if (!is.null(legend_title)) legend_title else "Generation",
        na.value = "grey50",
        drop = FALSE
        ) +
      theme_minimal() +
      coord_equal() +
      labs(title = main, subtitle = sub, x = xlab, y = ylab)

    # Add faceting if requested
    if (facet) {
      p <- p + facet_wrap(~generation_f, drop = FALSE)
    }

  } else {

    if (is.null(t_region)) stop("'sth' object is missing 't_region' attribute.")

    # Plot
    p <- ggplot(x, aes(x = x, y = y, color = t)) +
      boundary_layer + # we add boundary first so points appear on top
      geom_point(alpha = 0.7, ...) +
      scale_color_gradient(
        name = if (!is.null(legend_title)) legend_title else "Time",
        low = "#132B43",
        high = "#56B1F7",
        limits = t_region
      ) +
      theme_minimal() +
      coord_equal() +
      labs(title = main, subtitle = sub, x = xlab, y = ylab)
  }

  return(p)
}


###########################.
# sth class: st_volume ----
###########################.


#' Spatio-temporal volume of an \code{sth} object
#'
#' Computes the spatio-temporal volume of the observation window, defined as
#' the product of the temporal duration and the spatial area:
#' \deqn{(t_{end} - t_{start}) \times \text{area}(S)}
#'
#' @param x An object of class \code{sth}.
#'
#' @examples
#' library(spatstat.geom)
#'
#' sim <- rsthawkes(
#'   mu = 0.3,
#'   kernel = c("exponential", "gaussian"),
#'   params = list(k = 0.5, alpha = 1.0, sigma = 0.05),
#'   t_region = c(0, 10),
#'   s_region = owin(xrange = c(-3, 3), yrange = c(-3, 3)),
#'   method = "PO"
#' )
#'
#' st_volume(sim)
#'
#' @return A positive numeric value.
#'
#' @seealso \code{\link{print.sth}} for a text summary, \code{\link{plot.sth}}
#'   for visualisation.
#'
#' @export
st_volume <- function(x) {
  # Spatio-temporal volume

  if (!is.sth(x)) stop("Object is not of class 'sth'.")

  # Temporal duration
  t_region <- attr(x, "t_region")
  t_duration <- t_region[2] - t_region[1]

  # Spatial area
  s_region <- attr(x, "s_region")
  if (inherits(s_region, "owin")) {
    s_area <- spatstat.geom::area.owin(s_region)
  } else if (is.matrix(s_region)) {
    tmp_owin <- spatstat.geom::owin(poly = list(x = s_region[,1], y = s_region[,2]))
    s_area <- spatstat.geom::area.owin(tmp_owin)
  } else {
    stop("'s_region' must be an 'owin' object or a 2-column matrix of vertices.")
  }

  return(t_duration * s_area)
}




