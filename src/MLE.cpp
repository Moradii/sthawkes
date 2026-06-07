

// [[Rcpp::depends(RcppEigen)]]

#include <RcppEigen.h>
#include <cmath>
#include <functional>
#include <vector>
#include "MLE.h"

// [[Rcpp::export]]
Eigen::MatrixXd cpp_g_matrix(const Eigen::MatrixXd& x, const Eigen::MatrixXd& y, double sig) {
  if (sig <= 0) {
    Rcpp::stop("cpp_g_matrix: sigma must be positive");
  }
  const double factor = 1.0 / (2.0 * M_PI * sig);
  Eigen::MatrixXd exponent = -(x.array().square() + y.array().square()) / (2.0 * sig);
  return factor * exponent.array().exp();
}



// [[Rcpp::export]]
Eigen::MatrixXd cpp_h_matrix(const Eigen::MatrixXd& t, double b) {
  if (b <= 0) {
    // R code returns 0 if b <= 0. Return a zero matrix of the same size.
    return Eigen::MatrixXd::Zero(t.rows(), t.cols());
  }
  // Equivalent to ifelse(t >= 0, b * exp(-b * t), 0)
  Eigen::ArrayXXd t_array = t.array();
  Eigen::ArrayXXd value_if_true = b * (-b * t_array).exp();
  Eigen::ArrayXXd value_if_false = Eigen::ArrayXXd::Zero(t.rows(), t.cols());
  // Use Eigen's select for element-wise conditional assignment
  Eigen::ArrayXXd result = (t_array >= 0.0).select(value_if_true, value_if_false);

  return result.matrix();  // convert ArrayXXd back to MatrixXd
}



// [[Rcpp::export]]
Eigen::VectorXd cpp_intensity_vect(
    const Eigen::VectorXd& t, // Can be scalar (size 1) or vector
    const Eigen::VectorXd& x, // Can be scalar (size 1) or vector
    const Eigen::VectorXd& y, // Can be scalar (size 1) or vector
    const Eigen::VectorXd& hist_t,
    const Eigen::VectorXd& hist_x,
    const Eigen::VectorXd& hist_y,
    double mu, double a, double b, double sig) {

  int n_points = x.size();
  int n_hist = hist_t.size();

  if (n_hist == 0) {
    return Eigen::VectorXd::Constant(n_points, mu);
  }

  if (n_hist > 0 && t.size() > 0) {
    if (hist_t.maxCoeff() > t.minCoeff()) {
      Rcpp::stop("history should be from the past only!");
    }
  }

  // Creates an n_points x n_hist matrix where entry (i,j) is t(i) - hist_t(j)
  // Replicate R's outer(t, history$t, "-") using Eigen broadcasting/replication
  Eigen::MatrixXd t_diff = t.replicate(1, n_hist).array() -
    hist_t.transpose().replicate(n_points, 1).array();

  // Replicate R's outer(x, history$x, "-")
  Eigen::MatrixXd x_diff = x.replicate(1, n_hist).array() -
    hist_x.transpose().replicate(n_points, 1).array();

  // Replicate R's outer(y, history$y, "-")
  Eigen::MatrixXd y_diff = y.replicate(1, n_hist).array() -
    hist_y.transpose().replicate(n_points, 1).array();


  // Calculate h and g terms over the difference matrices
  Eigen::MatrixXd h_term_mat = cpp_h_matrix(t_diff, b);
  Eigen::MatrixXd g_term_mat = cpp_g_matrix(x_diff, y_diff, sig);

  // Element-wise multiplication and row sums
  // Equivalent to rowSums(h_term * g_term) in R
  Eigen::VectorXd sum_t = (h_term_mat.array() * g_term_mat.array()).matrix().rowwise().sum();

  // Calculate final lambda: mu + a * sum_t
  Eigen::VectorXd lambda = mu + a * sum_t.array();

  return lambda;
}



// [[Rcpp::export]]
Eigen::ArrayXd cpp_double_integral_of_g_vect(
    double bound_X1, double bound_X2, // Spatial integration bounds
    double bound_Y1, double bound_Y2, // Spatial integration bounds
    const Eigen::VectorXd& xstar, // Vector
    const Eigen::VectorXd& ystar, // Vector
    double sig) {
  // this function efficiently calculates the integral:
  // \int_{X_1}^{X_2} \int_{Y_1}^{Y_2} g(x - xstar, y - ystar; \sigma) dy dx.
  // It's also vectorized with respect to xstar and ystar.

  if (sig <= 0) {
    Rcpp::stop("cpp_double_integral_of_g_vect: sigma must be positive.");
  }
  if (xstar.size() != ystar.size()) {
    Rcpp::stop("cpp_double_integral_of_g_vect: xstar and ystar must have the same length.");
  }
  if (bound_X1 > bound_X2) {
    Rcpp::stop("cpp_double_integral_of_g_vect: bound_X1 must not be greater than bound_X2.");
  }
  if (bound_Y1 > bound_Y2) {
    Rcpp::stop("cpp_double_integral_of_g_vect: bound_Y1 must not be greater than bound_Y2.");
  }

  const double sqrt_2sig = std::sqrt(2.0 * sig);

  const Eigen::ArrayXd& xstar_arr = xstar.array();
  const Eigen::ArrayXd& ystar_arr = ystar.array();

  // Calculate arguments for erf
  Eigen::ArrayXd arg_X1 = (bound_X1 - xstar_arr) / sqrt_2sig;
  Eigen::ArrayXd arg_X2 = (bound_X2 - xstar_arr) / sqrt_2sig;
  Eigen::ArrayXd arg_Y1 = (bound_Y1 - ystar_arr) / sqrt_2sig;
  Eigen::ArrayXd arg_Y2 = (bound_Y2 - ystar_arr) / sqrt_2sig;

  // Apply erf element-wise using unaryExpr with a C++11 lambda function.
  auto erf_op = [](double val) { return std::erf(val); };

  Eigen::ArrayXd erf_diff_x = arg_X2.unaryExpr(erf_op) - arg_X1.unaryExpr(erf_op);
  Eigen::ArrayXd erf_diff_y = arg_Y2.unaryExpr(erf_op) - arg_Y1.unaryExpr(erf_op);

  return 0.25 * erf_diff_x * erf_diff_y;
}



// [[Rcpp::export]]
double cpp_log_likelihood(
    const Rcpp::NumericVector& t,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericVector& y,
    const Rcpp::NumericVector& t_region,
    const Rcpp::NumericVector& xrange,
    const Rcpp::NumericVector& yrange,
    double mu, double a, double b, double sig) {

  // Convert inputs to Eigen types
  Eigen::Map<const Eigen::VectorXd> t_cpp(t.begin(), t.length());
  Eigen::Map<const Eigen::VectorXd> x_cpp(x.begin(), x.length());
  Eigen::Map<const Eigen::VectorXd> y_cpp(y.begin(), y.length());

  // Extract time boundaries
  double t_start = t_region[0];
  double t_end = t_region[1];

  // Extract window boundaries
  double xmin = xrange[0], xmax = xrange[1];
  double ymin = yrange[0], ymax = yrange[1];

  int n = x_cpp.size();
  if (t_cpp.size() != n || y_cpp.size() != n) {
    Rcpp::stop("cpp_log_likelihood: t, x, y must have the same length.");
  }
  if (n == 0) {
    Rcpp::warning("cpp_log_likelihood: No data points provided. Returning log-likelihood of empty process.");
    // Integral of mu over the whole domain
    return -mu * (t_end - t_start) * (xmax - xmin) * (ymax - ymin);
  }

  // --- Pre-allocate history vectors to potentially reuse memory ---
  // --- Although Eigen slicing creates copies/views, explicit vectors help clarity ---
  Eigen::VectorXd history_t_i, history_x_i, history_y_i;

  // --- Part 1: Calculate log(lambda(t_i, x_i, y_i | H_{i})) for every i ---

  double sum_log_lambda = 0.0;
  for (int i = 0; i < n; ++i) {
    // Define history H_{i} (points strictly before t_i)
    // Note: R code assumes no simultaneous events. If times can be equal,
    // this history definition might need adjustment (e.g., use indices < i).
    if (i > 0) {
      history_t_i = t_cpp.head(i); // Elements 0 to i-1
      history_x_i = x_cpp.head(i);
      history_y_i = y_cpp.head(i);
    } else {
      // No history for the first point
      history_t_i.resize(0);
      history_x_i.resize(0);
      history_y_i.resize(0);
    }

    // Evaluate lambda at the current point (t_i, x_i, y_i)
    // Need to pass current point as vectors of size 1
    Eigen::VectorXd t_i_vec(1); t_i_vec << t_cpp[i];
    Eigen::VectorXd x_i_vec(1); x_i_vec << x_cpp[i];
    Eigen::VectorXd y_i_vec(1); y_i_vec << y_cpp[i];

    Eigen::VectorXd lambda_i_vec = cpp_intensity_vect(t_i_vec, x_i_vec, y_i_vec,
                                                      history_t_i, history_x_i, history_y_i,
                                                      mu, a, b, sig);
    double lambda_i = lambda_i_vec[0]; // Result is a vector of size 1

    if (lambda_i <= 0) {
      Rcpp::warning("Lambda <= 0 encountered at point %d (t=%.4f). Log-likelihood will be -Inf.", i + 1, t_cpp[i]);
      // R's log(0) is -Inf. R's log(negative) is NaN. Return -Inf to match R's log(0).
      return -std::numeric_limits<double>::infinity();
    }
    sum_log_lambda += std::log(lambda_i);
  }

  // --- Part 2: Calculate T_X_Y_mu ---

  double T_X_Y_mu = (t_end - t_start) * (xmax - xmin) * (ymax - ymin) * mu;

  // --- Part 3: Calculate a_sum_stuff_G ---

  // This calculates the term: a * sum_{j=1 to n} [ (1 - exp(b*(t_j-t_end))) * G_sigma(x_j, y_j) ]
  Eigen::ArrayXd t_diff = t_cpp.array() - t_end;
  Eigen::ArrayXd temporal_component = 1.0 - (b * t_diff).exp();
  Eigen::ArrayXd G_sigma = cpp_double_integral_of_g_vect(
    xmin, xmax, ymin, ymax, x_cpp, y_cpp, sig
  );
  double sum_of_products = (temporal_component * G_sigma).sum();
  double a_sum_stuff_G = a * sum_of_products;

  // --- Part 4: Return final result ---

  return sum_log_lambda - T_X_Y_mu - a_sum_stuff_G;
}

