#ifndef UTILS_H
#define UTILS_H

#include <Rcpp.h>
#include <string>

using namespace Rcpp;


bool cpp_is_point_in_poly(double x, double y, NumericMatrix poly, bool is_rect);


LogicalVector cpp_are_points_in_poly(NumericVector x, NumericVector y, NumericMatrix poly, bool is_rect);
  

enum KernelType { EXP_GAUSS, UNKNOWN }; // Add more kernels

KernelType cpp_get_kernel_type(std::vector<std::string> kernel);


#endif