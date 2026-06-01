#include <Rcpp.h>
#include "utils.h"

using namespace Rcpp;


// [[Rcpp::export]]
bool cpp_is_point_in_poly(double x, double y, NumericMatrix poly, bool is_rect) {
  if (is_rect) { // If the polygon is an axis-aligned rectangle
    // Optimization: Bounding box check (O(1))
    double xmin = Rcpp::min(poly(_, 0));
    double xmax = Rcpp::max(poly(_, 0));
    double ymin = Rcpp::min(poly(_, 1));
    double ymax = Rcpp::max(poly(_, 1));
    return (x >= xmin && x <= xmax && y >= ymin && y <= ymax);
  }
  // Ray-casting algorithm (O(N))
  int n = poly.nrow();
  bool inside = false;
  for (int i = 0, j = n - 1; i < n; j = i++) {
    if (((poly(i,1) > y) != (poly(j,1) > y)) &&
        (x < (poly(j,0) - poly(i,0)) * (y - poly(i,1)) / (poly(j,1) - poly(i,1)) + poly(i,0))) {
      inside = !inside;
    }
  }
  return inside;
}


// [[Rcpp::export]]
LogicalVector cpp_are_points_in_poly(NumericVector x, NumericVector y, NumericMatrix poly, bool is_rect) {
  // Vectorized version of cpp_is_point_in_poly
  
  int n_points = x.size();
  int n_vertices = poly.nrow();
  LogicalVector results(n_points);
  
  if (is_rect) { // If the polygon is an axis-aligned rectangle, perform bounding box check (O(1))
    // Calculate bounding box once, not for every point
    double xmin = Rcpp::min(poly(_, 0));
    double xmax = Rcpp::max(poly(_, 0));
    double ymin = Rcpp::min(poly(_, 1));
    double ymax = Rcpp::max(poly(_, 1));
    
    for (int i = 0; i < n_points; ++i) {
      results[i] = (x[i] >= xmin && x[i] <= xmax && y[i] >= ymin && y[i] <= ymax);
    }
  } else {
    // Ray-casting algorithm (O(N)), for all points
    for (int k = 0; k < n_points; ++k) {
      bool inside = false;
      double px = x[k];
      double py = y[k];
      for (int i = 0, j = n_vertices - 1; i < n_vertices; j = i++) {
        if (((poly(i,1) > py) != (poly(j,1) > py)) &&
            (px < (poly(j,0) - poly(i,0)) * (py - poly(i,1)) / (poly(j,1) - poly(i,1)) + poly(i,0))) {
          inside = !inside;
        }
      }
      results[k] = inside;
    }
  }
  return results;
}



KernelType cpp_get_kernel_type(std::vector<std::string> kernel) {
  // Helper to map string to enum for efficiency, as string comparisons are significantly
  // more expensive than enum comparisons.
  if (kernel[0] == "exponential" && kernel[1] == "gaussian") return EXP_GAUSS;
  return UNKNOWN;
}

