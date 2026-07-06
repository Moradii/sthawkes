

# grad() function (for use in fletcher_powell).
# Copied from the pracma R package (GPL >= 3) by Hans W. Borchers.
# https://cran.r-project.org/package=pracma
# https://www.rdocumentation.org/packages/pracma/versions/1.8.8/topics/grad
.grad <- function (f, x0, heps = .Machine$double.eps^(1/3), ...) {
  if (!is.numeric(x0))
    stop("Argument 'x0' must be a numeric value.")
  fun <- match.fun(f)
  f <- function(x) fun(x, ...)
  if (length(f(x0)) != 1)
    stop("Function 'f' must be a univariate function of 2 variables.")
  n <- length(x0)
  hh <- rep(0, n)
  gr <- numeric(n)
  for (i in 1:n) {
    hh[i] <- heps
    gr[i] <- (f(x0 + hh) - f(x0 - hh))/(2 * heps)
    hh[i] <- 0
  }
  return(gr)
}



# Fletcher-Powell optimisation algorithm.
# Adapted from the pracma R package (GPL >= 3) by Hans W. Borchers.
# https://cran.r-project.org/package=pracma
# https://www.rdocumentation.org/packages/pracma/versions/1.8.8/topics/fletcher-powell
# Modification: added NaN check in Hessian update (if (any(is.nan(Hnew))) Hnew <- H)
# to improve numerical stability.

#' Fletcher-Powell optimisation
#'
#' Minimises a multivariate function using the Fletcher-Powell variable
#' metric (quasi-Newton) method. This implementation is adapted from the
#' \pkg{pracma} package, with an added numerical safeguard against
#' non-finite updates to the approximate Hessian.
#'
#' @param x0 Numeric vector of starting values. Must have length greater
#'   than 1 (the method is not defined for univariate functions).
#' @param f The function to be minimised, called as \code{f(x)}.
#' @param g Optional gradient function, called as \code{g(x)}. If
#'   \code{NULL} (default), the gradient is approximated numerically via
#'   central finite differences.
#' @param maxiter Maximum number of iterations. Default is \code{1000}.
#' @param tol Convergence tolerance on the step size. Default is
#'   \code{.Machine$double.eps^(2/3)}.
#'
#' @return A list with components:
#'   \describe{
#'     \item{\code{xmin}}{The estimated minimiser.}
#'     \item{\code{fmin}}{The function value at \code{xmin}.}
#'     \item{\code{niter}}{The number of iterations performed.}
#'   }
#'
#' @details
#' This function and its internal gradient helper are adapted from the
#' \pkg{pracma} package (GPL >= 3) by Hans W. Borchers, with a numerical fix: if
#' the updated Hessian approximation contains non-finite values, the
#' previous Hessian estimate is retained instead. This can be used as an
#' alternative to \code{\link[stats]{optim}} for maximum likelihood
#' estimation in \code{\link{stppm}}.
#'
#' @references
#' Borchers, H.W. \pkg{pracma}: Practical Numerical Math Functions.
#' \url{https://cran.r-project.org/package=pracma}
#'
#' @seealso
#' \code{\link{stppm.sth}} for parameter estimation.
#'
#' @examples
#' f <- function(x) (x[1] - 2)^2 + (x[2] - 3)^2
#' res <- fletcher_powell(x0 = c(0, 0), f = f)
#' res$xmin
#'
#' @export
fletcher_powell <- function (x0, f, g = NULL, maxiter = 1000, tol = .Machine$double.eps^(2/3)) {
  eps <- .Machine$double.eps
  if (tol < eps)
    tol <- eps
  if (!is.numeric(maxiter) || length(maxiter) > 1 || maxiter <
      1)
    stop("Argument 'maxiter' must be a positive integer.")
  maxiter <- floor(maxiter)
  if (!is.numeric(x0))
    stop("Argument 'x0' must be a numeric vector.")
  n <- length(x0)
  if (n == 1)
    stop("Function 'f' is univariate; use some other optimization method.")
  f <- match.fun(f)
  if (!is.null(g)) {
    g <- match.fun(g)
  }
  else {
    g <- function(x) .grad(f, x)
  }
  x <- x0
  H <- diag(1, n, n)
  f0 <- f(x)
  g0 <- g(x)
  for (k in 1:maxiter) {
    s <- -H %*% as.matrix(g0)
    f1 <- f0
    z <- sqrt(sum(s^2))
    if (z == 0)
      return(list(xmin = x, fmin = f1, niter = k)) # was ninter
    s <- c(s/z)
    a1 <- 0 # unused, kept for consistency with original algorithm notation from pracma
    a3 <- 1
    f3 <- f(x + a3 * s)
    while (f3 >= f1) {
      a3 <- a3/2
      f3 <- f(x + a3 * s)
      if (a3 < tol/2)
        return(list(xmin = x, fmin = f1, niter = k))
    }
    a2 <- a3/2
    f2 <- f(x + a2 * s)
    h1 <- (f2 - f1)/a2
    h2 <- (f3 - f2)/(a3 - a2)
    h3 <- (h2 - h1)/a3
    a0 <- 0.5 * (a2 - h1/h3)
    f0 <- f(x + a0 * s)
    if (f0 < f3)
      a <- a0
    else a <- a3
    d <- a * s
    dp <- as.matrix(d)
    xnew <- x + d
    fnew <- f(xnew)
    gnew <- g(xnew)
    y <- gnew - g0
    yp <- as.matrix(y)
    A <- (dp %*% d)/sum(d * y)
    B <- (H %*% yp) %*% t(H %*% yp)/c(y %*% H %*% yp)
    Hnew <- H + A - B

    if (any(is.nan(Hnew))) {
      Hnew <- H
    }

    if (max(abs(d)) < tol)
      break
    H <- Hnew
    f0 <- fnew
    g0 <- gnew
    x <- xnew
  }
  if (k == maxiter)
    warning("Max. number of iterations reached -- may not converge.")
  return(list(xmin = x, fmin = f(x), niter = k))
}




