#include <Rcpp.h>
#include "kernel_choices.h"
#include "utils.h"

using namespace Rcpp;


// [[Rcpp::export]]
List cpp_ar_algorithm(double mu_constant, bool is_mu_function, Function mu_fn, 
                      double mu_max, std::vector<std::string> kernel, NumericVector params,
                      NumericMatrix poly, NumericVector t_region,
                      bool poly_is_rectangle,
                      double buffer_xmin, double buffer_xmax, 
                      double buffer_ymin, double buffer_ymax,
                      NumericVector past_t, NumericVector past_x, NumericVector past_y) {
  // Ogata's Modified Thinning algorithm (1981)
  
  std::vector<double> res_t, res_x, res_y; // All points (for intensity calculations)
  std::vector<double> out_t, out_x, out_y; // Points inside the polygon (final output)
  double t = t_region[0];
  double area = (buffer_xmax - buffer_xmin) * (buffer_ymax - buffer_ymin);
  KernelType kernel_type = cpp_get_kernel_type(kernel);
  
  
  // Little optimization in case poly is an axis-aligned rectangle: store edge coordinates for later
  double poly_xmin = NAN; 
  double poly_xmax = NAN;
  double poly_ymin = NAN;
  double poly_ymax = NAN;
  if (poly_is_rectangle) {
    poly_xmin = Rcpp::min(poly(_, 0));
    poly_xmax = Rcpp::max(poly(_, 0));
    poly_ymin = Rcpp::min(poly(_, 1));
    poly_ymax = Rcpp::max(poly(_, 1));
  }
  
  //***** main loop *****//
  
  while (true) {
    
    // Calculate the local intensity_max
    double safer_mu_max = mu_max * 1.05; // 5% safety margin
    double safer_intensity_max = safer_mu_max;

    // Compute intensity_max by kernel type:
    switch(kernel_type) {
      case EXP_GAUSS: {
        for (int i = 0; i < res_t.size(); ++i) {
          // When the kernel nu(dt, dx, dy) is monotonically decreasing in dt, dx, and 
          // dy, its maximum is at dt=current, dx=0, dy=0.
          safer_intensity_max += cpp_compute_kernel(t - res_t[i], 
                                                    0.0, 0.0, 
                                                    kernel_type, params);
        }
        // Also sum over past history if provided
        for (size_t i = 0; i < past_t.size(); ++i) {
          safer_intensity_max += cpp_compute_kernel(t - past_t[i], 
                                                    0.0, 0.0, 
                                                    kernel_type, params);
        }
        break;
      }
        
      ////////////////////////////////////////////
      // Add instructions for a new kernel here:
      ////////////////////////////////////////////
      // If, unlike "exp_gauss", a new kernel is not monotonically decreasing, we 
      // must use its theoretical peak value instead of evaluating it at the current 
      // time 't'.
        
    default: {
        std::string kernel_name = kernel[0] + "_" + kernel[1];
        stop("Algorithm logic not implemented for kernel: " + kernel_name);
      }
    }

    // Generate next candidate time using Exp(intensity_max * area). This is the 
    // standard homogeneous Poisson process sampling.
    double u1 = R::runif(0.0, 1.0);
    double dt_jump = -log(u1) / (safer_intensity_max * area);
    t += dt_jump;
    
    // End condition
    if (t > t_region[1]) break;
    
    // Generate spatial coordinates uniformly in the bounding box
    double x = R::runif(buffer_xmin, buffer_xmax);
    double y = R::runif(buffer_ymin, buffer_ymax);
    
    // Calculate mu(x, y)
    double mu_val = mu_constant;
    if (is_mu_function) {
      mu_val = as<double>(mu_fn(x, y));
    }
    
    // Calculate exact total intensity at the candidate point (t, x, y)
    double intensity_t = mu_val;
    for (size_t i = 0; i < res_t.size(); ++i) {
      intensity_t += cpp_compute_kernel(t - res_t[i],
                                        x - res_x[i],
                                        y - res_y[i],
                                        kernel_type, params);
    }
    for (size_t i = 0; i < past_t.size(); ++i) {
      intensity_t += cpp_compute_kernel(t - past_t[i],
                                        x - past_x[i],
                                        y - past_y[i],
                                        kernel_type, params);
    }

    // Acceptance-Rejection Step
    if (R::runif(0, 1) < (intensity_t / safer_intensity_max)) {
      res_t.push_back(t);
      res_x.push_back(x);
      res_y.push_back(y);
      
      // Store in output only if inside polygon
      bool is_in_poly;
      if (poly_is_rectangle) {
        is_in_poly = (x >= poly_xmin && x <= poly_xmax && 
                      y >= poly_ymin && y <= poly_ymax);
      } else {
        is_in_poly = cpp_is_point_in_poly(x, y, poly, false);
      }
      if (is_in_poly) {
        out_t.push_back(t);
        out_x.push_back(x);
        out_y.push_back(y);
      }
    }
  }
  
  return List::create(
    _["t"] = out_t, 
    _["x"] = out_x, 
    _["y"] = out_y
  );
}


