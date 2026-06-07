
#' @importFrom stats optimize uniroot
NULL



# Internal EM fitting function for stppm.
# Called by stppm() after validation and preparation.
# All inputs are already validated. Parameters follow internal convention:
# a = k (branching ratio), b = alpha (temporal decay), sig_variance = sigma^2.

.stppm_EM <- function(t, x, y,
                      t_region, s_region,
                      bound_X1, bound_X2,
                      bound_Y1, bound_Y2,
                      initval_internal,
                      max_iter = 10000,
                      verbose = TRUE,
                      tol = 1e-5,
                      uniroot_tolerance = 1e-5,
                      optimize_tolerance = 1e-5) {

  n <- length(t)

  ###---/// Initialise parameters ///---####

  mu_m           <- initval_internal[["mu"]]
  a_m            <- initval_internal[["a"]]
  b_m            <- initval_internal[["b"]]
  sig_variance_m <- initval_internal[["sig_variance"]]

  log_lik_m <- .log_likelihood(t, x, y, t_region, s_region,
                               mu_m, a_m, b_m, sig_variance_m)

  params_old <- c(mu_m, a_m, b_m, sig_variance_m)

  # P_matrix[j, i] = probability that j triggered i
  # P_matrix[i, i] = probability that i is a background event
  P_matrix <- matrix(0, nrow = n, ncol = n)

  ###---/// EM loop ///---####

  for (m in seq_len(max_iter)) {

    if (verbose) {
      cat(sprintf(
        "Iteration: %d | mu=%.4f  k=%.4f  alpha=%.4f  sigma=%.4f  loglik=%.4f\n",
        m, mu_m, a_m, b_m, sqrt(sig_variance_m), log_lik_m
      ))
    }

    ###---/// E-step: Calculate P_ji matrix ///---####

    P_matrix <- cpp_calculate_P_ji(t, x, y, mu_m, a_m, b_m, sig_variance_m)

    if (any(!is.finite(P_matrix))) {
      stop(sprintf("Iteration %d: P_matrix contains NaNs or Infs. Stopping.", m))
    }

    ###---/// M-step: Update parameters ///---####

    # Pre-compute terms that are independent of b and sigma,
    # avoiding redundant computation inside the root-finding and
    # optimisation loops.
    precomputed_values <- cpp_precompute_for_EM(
      P_matrix,
      ti_all  = t,
      xi_all  = x,
      yi_all  = y,
      t_end   = t_region[2],
      bound_X1, bound_X2,
      bound_Y1, bound_Y2,
      sig_m   = sig_variance_m
    )

    #### mu-update ####
    mu_m <- cpp_update_mu(
      P_matrix,
      T_area = t_region[2] - t_region[1],
      X_area = bound_X2 - bound_X1,
      Y_area = bound_Y2 - bound_Y1
    )
    if (!is.finite(mu_m)) stop(sprintf("Iteration %d: mu_m was NaN, NA, or infinite.", m))
    if (mu_m < 0)         stop(sprintf("Iteration %d: mu_m was < 0.", m))

    #### a(k)-update ####
    a_m <- cpp_update_a(
      precomputed_values$sum_sum_P,
      precomputed_values$G_sigma,
      precomputed_values$t_end_t_j,
      b_m = b_m
    )
    if (is.nan(a_m) || is.na(a_m)) stop(sprintf("Iteration %d: k was NaN or NA.", m))
    if (a_m < 0)                   stop(sprintf("Iteration %d: k was < 0.", m))
    if (a_m == Inf)                a_m <- .Machine$double.xmax

    #### b(alpha)-update (root-finding problem) ####
    b_objective_R_wrapper <- function(b_val_for_optim) {
      res <- cpp_b_update_objective(
        b_val_for_optim,
        precomputed_values$sum_sum_P,
        precomputed_values$sum_sum_P_ti_tj,
        precomputed_values$G_sigma,
        precomputed_values$t_end_t_j,
        a_m = a_m
      )
      if (res ==  Inf) return( .Machine$double.xmax)
      if (res == -Inf) return(-.Machine$double.xmax)
      return(res)
    }

    # b_lower_bound <- .Machine$double.xmin # This value is > 0
    b_lower_bound <- 1e-7 # suggestion
    # b_upper_bound <- .Machine$double.xmax # uniroot doesn't like b_upper_bound=Inf
    b_upper_bound <- 1000 # suggestion

    # Check if the objective function has different signs at the bounds
    # This is a prerequisite for uniroot
    val_at_lower <- try(b_objective_R_wrapper(b_lower_bound), silent = TRUE)
    val_at_upper <- try(b_objective_R_wrapper(b_upper_bound), silent = TRUE)

    if (!inherits(val_at_lower, "try-error") && !inherits(val_at_upper, "try-error") &&
        is.finite(val_at_lower) && is.finite(val_at_upper)) {
      if (sign(val_at_lower) * sign(val_at_upper) <= 0) { # Check if signs are different or one is zero
        root_result <- try(uniroot(b_objective_R_wrapper,
                                   interval = c(b_lower_bound, b_upper_bound),
                                   tol = uniroot_tolerance, maxiter=100000),
                           silent = TRUE)
        if (!inherits(root_result, "try-error")) {
          b_m <- root_result$root
        } else {
          stop(paste("Iteration", m,
                     ": uniroot failed to find a root for alpha. Error:",
                     as.character(root_result)))
        }
      } else {
        stop(paste("Iteration", m,
                   ": Objective function for alpha does not have different signs at bounds [",
                   b_lower_bound, ",", b_upper_bound, "]. Values:",
                   val_at_lower, ",", val_at_upper, "."))
      }
    } else {
      stop(paste("Iteration", m,
                 ": Could not evaluate objective function for alpha at bounds."))
    }
    if (!is.finite(b_m)) {
      stop(paste("Iteration", m, ": alpha_m was NaN, NA, or infinite."))
    }
    if (b_m <= 0) {
      stop(paste("Iteration", m, ": alpha_m was <= 0."))
    }

    #### sigma-update (Numerical optimization) ####

    sigma_objective_R_wrapper <- function(sig_variance_for_optim) {
      cpp_sigma_update_objective(
        sig_variance_for_optim,
        precomputed_values$sum_sum_P,
        precomputed_values$sum_sum_P_xij_yij,
        precomputed_values$t_end_t_j,
        xi_all   = x,
        yi_all   = y,
        bound_X1, bound_X2,
        bound_Y1, bound_Y2,
        a_m = a_m,
        b_m = b_m
      )
    }
    # sig_lower_bound <- .Machine$double.xmin
    sig_variance_lower_bound <- 1e-7 # suggestion
    # sig_upper_bound <- .Machine$double.xmax
    sig_variance_upper_bound <- 1000 # (or some heuristic) # suggestion

    opt_result <- optimize(sigma_objective_R_wrapper,
                           interval = c(sig_variance_lower_bound, sig_variance_upper_bound),
                           tol = optimize_tolerance)
    sig_variance_m <- opt_result$minimum

    if (!is.finite(sig_variance_m)) {
      stop(sprintf("Iteration %d: sigma_m was NaN, NA, or infinite.", m))
    }
    if (sig_variance_m <= 0) {
      stop(sprintf("Iteration %d: sigma_m was <= 0.", m))
    }

    #### stability warning ####

    if (a_m >= 1) {
      warning("Branching ratio k reached or exceeded 1. The process may be super-critical.")
    }

    ##---/// Convergence check ///---##

    params_new <- c(mu_m, a_m, b_m, sig_variance_m)
    log_lik_m  <- .log_likelihood(t, x, y, t_region, s_region,
                                  mu_m, a_m, b_m, sig_variance_m)

    # Check for convergence: relative change in parameters
    delta_params <- abs(params_new - params_old)
    relative_delta_params <- ifelse(delta_params == 0, 0, delta_params / abs(params_old))
    # The usage of ifelse here is to prevent getting NaNs resulting from 0/0.

    if (all(relative_delta_params < tol)) {
      if (verbose) cat(sprintf("Converged at iteration %d.\n", m))
      break
    }

    if (m == max_iter) {
      warning(sprintf("Maximum iterations (%d) reached without convergence.", max_iter))
    }

    params_old <- params_new
  }

  ##---/// Return results (internal convention) ///---##

  return(list(
    mu         = mu_m,
    a          = a_m,
    b          = b_m,
    sig        = sqrt(sig_variance_m),  # convert variance to std for output
    loglik     = log_lik_m,
    iterations = m,
    P_matrix   = P_matrix
  ))
}
