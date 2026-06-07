#ifndef MLE_H
#define MLE_H

// [[Rcpp::depends(RcppEigen)]]
#include <RcppEigen.h>
#include <cmath>
#include <functional>
#include <vector>


Eigen::MatrixXd cpp_g_matrix(
    const Eigen::MatrixXd& x,
    const Eigen::MatrixXd& y,
    double sig);

Eigen::MatrixXd cpp_h_matrix(
    const Eigen::MatrixXd& t,
    double b);

Eigen::VectorXd cpp_intensity_vect(
    const Eigen::VectorXd& t,
    const Eigen::VectorXd& x,
    const Eigen::VectorXd& y,
    const Eigen::VectorXd& hist_t,
    const Eigen::VectorXd& hist_x,
    const Eigen::VectorXd& hist_y,
    double mu, double a, double b, double sig);

Eigen::ArrayXd cpp_double_integral_of_g_vect(
    double bound_X1, double bound_X2,
    double bound_Y1, double bound_Y2,
    const Eigen::VectorXd& xstar,
    const Eigen::VectorXd& ystar,
    double sig);

double cpp_log_likelihood(
    const Rcpp::NumericVector& t,
    const Rcpp::NumericVector& x,
    const Rcpp::NumericVector& y,
    const Rcpp::NumericVector& t_region,
    const Rcpp::NumericVector& xrange,
    const Rcpp::NumericVector& yrange,
    double mu, double a, double b, double sig);

#endif
