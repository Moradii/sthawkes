

// [[Rcpp::depends(RcppEigen)]]

#include <RcppEigen.h>
#include <cmath>
#include "MLE.h"



// [[Rcpp::export]]
Eigen::MatrixXd cpp_calculate_P_ji(
    const Eigen::VectorXd& ti_all, // All event t coordinates (assumed sorted)
    const Eigen::VectorXd& xi_all, // All event x coordinates
    const Eigen::VectorXd& yi_all, // All event y coordinates
    double mu_m, double a_m, double b_m, double sig_m) {

  int n = xi_all.size();
  Eigen::MatrixXd P_ji_matrix = Eigen::MatrixXd::Zero(n, n); // P_ji where row is j, col is i

  // --- Part 1: Pre-calculate all lambdas (lambda_i) ---

  Eigen::VectorXd all_lambdas(n);
  for (int i = 0; i < n; ++i) {
    Eigen::VectorXd current_t(1); current_t(0) = ti_all(i);
    Eigen::VectorXd current_x(1); current_x(0) = xi_all(i);
    Eigen::VectorXd current_y(1); current_y(0) = yi_all(i);

    // Define history H_{t_i} - events j such that t_j < t_i
    // Since data is sorted by time, history for event i are events 0 to i-1
    int hist_count = i; // Number of events strictly before event i
    Eigen::VectorXd hist_t_i;
    Eigen::VectorXd hist_x_i;
    Eigen::VectorXd hist_y_i;

    if (hist_count > 0) {
      hist_t_i = ti_all.head(hist_count);
      hist_x_i = xi_all.head(hist_count);
      hist_y_i = yi_all.head(hist_count);
    }
    // For the first event, hist_t_i, hist_x_i, hist_y_i will be empty
    // cpp_intensity_vect handles n_hist == 0

    Eigen::VectorXd lambda_i_vec = cpp_intensity_vect(
      current_t, current_x, current_y,
      hist_t_i, hist_x_i, hist_y_i,
      mu_m, a_m, b_m, sig_m
    );

    if (lambda_i_vec.size() > 0) {
      all_lambdas(i) = lambda_i_vec(0);
    } else { // Should not happen if cpp_intensity_vect is coded correctly
      Rcpp::stop("Lambda calculation returned empty vector for event i");
    }

    if (all_lambdas(i) <= 0) {
      Rcpp::stop("Lambda_i <= 0 for event i = " + std::to_string(i) +
        ", lambda = " + std::to_string(all_lambdas(i)));
    }
  }

  // --- Part 2: Vectorized calculation of P_ji matrix ---

  // Set the diagonal elements P_ii first
  P_ji_matrix.diagonal() = mu_m / all_lambdas.array();

  // Process the off-diagonal elements P_ji (j < i) one column at a time
  for (int i = 1; i < n; ++i) { // Start from i=1 since the first event has no parents
    int hist_count = i;

    // History consists of points 0 to i-1
    const Eigen::VectorXd& hist_t = ti_all.head(hist_count);
    const Eigen::VectorXd& hist_x = xi_all.head(hist_count);
    const Eigen::VectorXd& hist_y = yi_all.head(hist_count);

    // Create vectors of differences between current point 'i' and all history points 'j'
    Eigen::VectorXd t_diff_vec = ti_all(i) - hist_t.array();
    Eigen::VectorXd x_diff_vec = xi_all(i) - hist_x.array();
    Eigen::VectorXd y_diff_vec = yi_all(i) - hist_y.array();

    // Calculate all h and g terms for this column in one vectorized shot
    // Note: cpp_h_matrix and cpp_g_matrix need MatrixXd inputs.
    Eigen::MatrixXd h_terms = cpp_h_matrix(t_diff_vec.matrix(), b_m);
    Eigen::MatrixXd g_terms = cpp_g_matrix(x_diff_vec.matrix(), y_diff_vec.matrix(), sig_m);

    // Calculate the numerators for the i-th column
    Eigen::VectorXd numerators = (a_m * h_terms.array() * g_terms.array()).matrix();

    // Assign the probabilities to the i-th column of the P matrix
    // P_ji = numerator_j / lambda_i
    P_ji_matrix.col(i).head(hist_count) = numerators / all_lambdas(i);
  }

  return P_ji_matrix;
}



// [[Rcpp::export]]
Rcpp::List cpp_precompute_for_EM(
    const Eigen::MatrixXd& P_matrix,
    const Eigen::VectorXd& ti_all, // All event t coordinates
    const Eigen::VectorXd& xi_all, // All event x coordinates
    const Eigen::VectorXd& yi_all, // All event y coordinates
    double t_end, // End of the observation time window T=[t_start, t_end]
    double bound_X1, double bound_X2, // Spatial integration bounds
    double bound_Y1, double bound_Y2, // Spatial integration bounds
    double sig_m) {
  // This function is used to pre-compute costly constant values that are used
  // multiple times later in the code, so we only need to compute them once for
  // efficiency. For instance, cpp_b_update_objective and cpp_sigma_update_objective
  // are each called repeatedly with varying b and sigma, respectively, but some
  // computations do not depend on b or sigma, like sum_sum_P which stays constant
  // at every call.

  if (t_end < ti_all(ti_all.size() - 1)) {
    Rcpp::stop("cpp_precompute_for_EM: t_end must be larger than all element in ti_all");
  }

  int n = ti_all.size();

  // --- 1. Pre-compute sum_{i} sum_{j<i} P_ji ---
  // (used in: a-update, b-update, sigma-update)

  // Since sum{j} P_ji = 1, and P is a triangular matrix, we have that
  // sum_{i} sum_{j<i} P_ji
  // = sum{i} (1-P_ii)
  // = n - sum{i} P_ii
  double sum_sum_P = n - P_matrix.diagonal().sum();

  // --- 2. Pre-compute sum_sum_P_ti_tj = sum_{i} sum_{j<i} P_ji (ti - tj)
  // (used in: b-update)

  Eigen::MatrixXd t_col_rep = ti_all.replicate(1, n);
  Eigen::MatrixXd t_row_rep = ti_all.transpose().replicate(n, 1);
  // t_diff_ji(j,i) = (ti - tj).
  Eigen::ArrayXXd t_diff_ji = (t_col_rep - t_row_rep).array().transpose();
  double sum_sum_P_ti_tj = (P_matrix.array() * t_diff_ji).sum();

  // --- 3. pre-compute sum_{i} sum_{j<i} P_ji ((xi-xj)^2 + (yi-yj)^2)
  // (used in: sigma-update)

  // Create the matrix of all pairwise squared distances:
  // dist_sq_ji(j, i) = (xi-xj)^2 + (yi-yj)^2
  Eigen::MatrixXd x_col_rep = xi_all.replicate(1, n);
  Eigen::MatrixXd x_row_rep = xi_all.transpose().replicate(n, 1);
  Eigen::MatrixXd y_col_rep = yi_all.replicate(1, n);
  Eigen::MatrixXd y_row_rep = yi_all.transpose().replicate(n, 1);
  Eigen::ArrayXXd dist_sq_ji = (
    (x_col_rep - x_row_rep).array().square() +
      (y_col_rep - y_row_rep).array().square()
  ).transpose();

  // Since P_matrix is triangular and the diagonal of dist_sq_ji is
  // zero, this element-wise product followed by a sum correctly gives
  // sum_{i} sum_{j<i} P_ji * dist_sq_ji.
  double sum_sum_P_xij_yij = (P_matrix.array() * dist_sq_ji).sum();

  // --- 4. Pre-compute spatial integral G_sigma for all j (vectorized with respect to j) ---
  // (used in: a-update, b-update)

  Eigen::VectorXd G_sigma = cpp_double_integral_of_g_vect(
    bound_X1, bound_X2, bound_Y1, bound_Y2, xi_all, yi_all, sig_m
  ).matrix(); // Ensure it's a VectorXd for the list

  // --- 5. Pre-compute (t_end - tj) for every j ---
  // (used in: a-update, b-update, sigma-update)

  Eigen::VectorXd t_end_t_j = (t_end - ti_all.array()).matrix();

  // --- 6. Return everything in a single named list ---

  return Rcpp::List::create(
    Rcpp::Named("sum_sum_P") = sum_sum_P, // for a-update, b-update, sigma-update
    Rcpp::Named("sum_sum_P_ti_tj") = sum_sum_P_ti_tj, // for b-update
    Rcpp::Named("sum_sum_P_xij_yij") = sum_sum_P_xij_yij, // for sigma-update
    Rcpp::Named("G_sigma") = G_sigma, // for a-update, b-update
    Rcpp::Named("t_end_t_j") = t_end_t_j // for a-update, b-update, sigma-update
  );
}



// [[Rcpp::export]]
double cpp_update_mu(
    const Eigen::MatrixXd& P_matrix,
    double T_area, double X_area, double Y_area) {
  if (T_area <= 0 || X_area <= 0 || Y_area <= 0) {
    Rcpp::stop("cpp_update_mu: X, Y, and T areas must all be positive.");
  }
  double sum_P_ii = P_matrix.diagonal().sum();
  return sum_P_ii / (T_area * X_area * Y_area);
}



// [[Rcpp::export]]
double cpp_update_a(
    double sum_sum_P,                 // Pre-computed
    const Eigen::VectorXd& G_sigma,   // Pre-computed
    const Eigen::VectorXd& t_end_t_j, // Pre-computed
    double b_m) {

  if (b_m <= 0) {
    Rcpp::stop("cpp_update_a: b_m and sig_m must be positive");
  }

  // if (sum_sum_P==0) {
  //   return 0.0;
  // }
  if (sum_sum_P < 1e-9) { // suggestion
    return 0.0;
  }

  // --- Denominator calculation ---

  // Calculation of the temporal component: 1 - exp(-b_m * (t_end - t_j))
  // (vectoized with respect to j)
  Eigen::ArrayXd temporal_component = (t_end_t_j.array() > 1e-9).select(1.0 - (-b_m * t_end_t_j.array()).exp(), 0.0);
  // Eigen::ArrayXd temporal_component = 1.0 - (-b_m * t_end_t_j).exp();
  // suggestion

  double denominator = temporal_component.matrix().dot(G_sigma);

  if (denominator < 1e-16) { // suggestion
    // if (denominator == 0) { // Avoid division by zero

    // This might happen if b_m is very large, or sig_m makes g integrate to near zero,
    // or if all events are at t_end.
    Rcpp::Rcout << "Warning: Denominator in cpp_update_a is zero."
                << " It could be that its actual value was too small."
                << " Returning Inf." << std::endl;
    return R_PosInf;
  }

  return sum_sum_P / denominator;
}



// [[Rcpp::export]]
double cpp_b_update_objective(
    double b_candidate,
    double sum_sum_P,                 // Pre-computed
    double sum_sum_P_ti_tj,           // Pre-computed
    const Eigen::VectorXd& G_sigma,   // Pre-computed
    const Eigen::VectorXd& t_end_t_j, // Pre-computed
    double a_m) {

  if (a_m < 0) {
    Rcpp::stop("cpp_b_update_objective: a_m must be non-negative");
  }

  // if (b_candidate <= 0) {
  //   return Inf;
  // }

  // suggestion:
  if (b_candidate <= 1e-9) { // b must be positive and not too close to zero for 1/b
    // uniroot might try values near zero. Return a very large number to push it away.
    // The sign depends on which side of the root it's approaching from.
    // Consider the behavior of terms as b -> 0 for a more robust response.
    // 1/b term dominates. If sum P_ji (1/b) is positive, f(b) -> +Inf.
    return 1.0 / (1e-9); // A large positive number
  }

  // --- term_1: (1/b) sum_{i} sum_{j<i} P_ji ---
  double term_1 = (sum_sum_P / b_candidate);

  // --- term_2: sum_{i} sum_{j<i} P_ji (ti - tj) ---
  double term_2 = sum_sum_P_ti_tj; // (pre-computed)

  // --- term_3: a sum_{j} (t_end - t_j) * exp(-b * (t_end - t_j)) * G_sigma_j

  // Calculation of temporal_component: (t_end - t_j) * exp(-b * (t_end - t_j))
  // (vectorized with respect to j)

  // suggestion
  Eigen::ArrayXd temporal_component = (t_end_t_j.array() > 1e-9).select(t_end_t_j.array() * (-b_candidate * t_end_t_j.array()).exp(), 0.0);

  // Note: G_sigma is VectorXd, temporal_component is ArrayXd
  // The dot product is an efficient way to get sum(vector1 * vector2)
  double term_3 = a_m * (temporal_component.matrix().dot(G_sigma));

  return term_1 - term_2 - term_3;
}



// [[Rcpp::export]]
double cpp_sigma_update_objective(
    double sig_candidate,
    double sum_sum_P,                 // Pre-computed
    double sum_sum_P_xij_yij,         // Pre-computed
    const Eigen::VectorXd& t_end_t_j, // Pre-computed
    const Eigen::VectorXd& xi_all, // All event x coordinates
    const Eigen::VectorXd& yi_all, // All event y coordinates
    double bound_X1, double bound_X2, // Spatial integration bounds
    double bound_Y1, double bound_Y2, // Spatial integration bounds
    double a_m, double b_m) {

  if (b_m <= 0) {
    Rcpp::stop("cpp_sigma_update_objective: b_m must be positive");
  }
  if (a_m < 0) {
    Rcpp::stop("cpp_sigma_update_objective: a_m must be nonnegative");
  }

  // if (sig_candidate <= 0) {
  if (sig_candidate <= 1e-9) { // suggestion
    return 1.0 / (1e-18); // A large positive number
  }

  const double log_2_pi = std::log(2.0 * M_PI); // The reason we declare log_2_pi
  // as a constant without sigma, even though log_2_pi will only be used later with
  // sigma in log(2 pi sigma), is for a minor optimization. The C++ compiler could
  // compute log_2_pi once even if it calls cpp_sigma_update_objective many times
  // (Compile-Time Evaluation). This is called `Constant Folding`, and it's not
  // possible with sig_candidate as its value changes with every call.

  // --- Term 1: log(2 pi sigma) sum_{i} sum_{j<i} P_ji

  double term_1 =  (log_2_pi + std::log(sig_candidate)) * sum_sum_P;

  // --- Term 2: 1/(2 sigma) sum_{i} sum_{j<i} P_ji ((xi-xj)^2 + (yi-yj)^2)

  double term_2 = sum_sum_P_xij_yij / (2.0 * sig_candidate);

  // --- Term 3: a sum_{j} (1 - exp(-b_m * (t_end - t_j))) * G_sigma_j

  // Calculation of the temporal component: 1 - exp(-b_m * (t_end - t_j))
  // (vectoized with respect to j)
  Eigen::ArrayXd temporal_component = (t_end_t_j.array() > 1e-9).select(1.0 - (-b_m * t_end_t_j.array()).exp(),0.0); // sugestion
  // Calculation of spatial integral G_sigma for all j
  // (vectorized with respect to j)
  Eigen::ArrayXd G_sigma = cpp_double_integral_of_g_vect(
    bound_X1, bound_X2, bound_Y1, bound_Y2, xi_all, yi_all, sig_candidate
  );

  // if (t_diff_j > 1e-9) { // suggestion
  //   temporal_component_j = 1.0 - std::exp(-b_m * t_diff_j);
  // }

  double term_3 = a_m * (temporal_component * G_sigma).sum();

  // We add a minus sign at the beginning because the optimizer minimizes while
  // we want to maximize the objective function.
  // return - (- term_1 - term_2 - term_3);
  return term_1 + term_2 + term_3;
}


