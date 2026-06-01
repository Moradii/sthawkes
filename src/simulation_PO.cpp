#include <Rcpp.h>
#include "utils.h"

using namespace Rcpp;


// [[Rcpp::export]]
List cpp_po_algorithm(NumericMatrix background,
                      std::vector<std::string> kernel, NumericVector params, 
                      NumericMatrix poly, NumericVector t_region,
                      bool poly_is_rectangle,
                      Nullable<DataFrame> past_points = R_NilValue) {
  
  // Catalogs: 'res' for observed points, 'queue' for all points (including those outside the polygon)
  std::vector<double> res_t, res_x, res_y;
  std::vector<int> res_gen;
  
  std::vector<double> q_t, q_x, q_y;
  std::vector<int> q_gen;
  
  // Pre-allocate memory for the background points
  int n_background = background.nrow();
  double expected_nb_total = n_background * 3; // Heuristic initialization. vector grows dynamically if needed
  KernelType kernel_type = cpp_get_kernel_type(kernel);
  if (kernel_type==EXP_GAUSS){
    double k = params[0];
    // We now calculate the expected number of offspring, which is given by 
    // n_background * (1+k+k^2+k^3+...) = n_background * sum of geometric sequence:
    expected_nb_total = n_background / (1.0 - k); 
  }
  int expected_vec_size = (int)expected_nb_total;
  q_t.reserve(expected_vec_size * 1.5); // Reserve extra space for expected offspring
  q_x.reserve(expected_vec_size * 1.5);
  q_y.reserve(expected_vec_size * 1.5);
  q_gen.reserve(expected_vec_size * 1.5);
  
  // Load background
  for(int i = 0; i < background.nrow(); ++i) {
    q_t.push_back(background(i, 0));
    q_x.push_back(background(i, 1));
    q_y.push_back(background(i, 2));
    q_gen.push_back(0);
  }
  
  // Load past_points
  if (past_points.isNotNull()) {
    DataFrame pp(past_points);
    NumericVector p_t = pp["t"];
    NumericVector p_x = pp["x"];
    NumericVector p_y = pp["y"];
    IntegerVector p_g = pp["generation"];
    for(int i = 0; i < p_t.size(); ++i) {
      q_t.push_back(p_t[i]);
      q_x.push_back(p_x[i]);
      q_y.push_back(p_y[i]);
      q_gen.push_back(p_g[i]);
    }
  }
  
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
  
  size_t head = 0;
  while(head < q_x.size()) { // This iterates over all points, including those outside the polygon
    double parent_t = q_t[head];
    double parent_x = q_x[head];
    double parent_y = q_y[head];
    int pg = q_gen[head];
    
    // If parent is inside the study area (Time & Space), record it
    bool is_in_poly;
    if (poly_is_rectangle) {
      is_in_poly = (parent_x >= poly_xmin && parent_x <= poly_xmax &&
                    parent_y >= poly_ymin && parent_y <= poly_ymax);
    } else {
      is_in_poly = cpp_is_point_in_poly(parent_x, parent_y, poly, false);
    }
    if (parent_t >= t_region[0] && parent_t <= t_region[1] && is_in_poly) {
      res_t.push_back(parent_t);
      res_x.push_back(parent_x);
      res_y.push_back(parent_y);
      res_gen.push_back(pg);
    }
    
    switch(kernel_type) {
      case EXP_GAUSS: {
        double k     = params[0];
        double alpha = params[1];
        double sigma = params[2];
        
        int n_offspring = R::rpois(k); 
        for(int i = 0; i < n_offspring; ++i) {
          // Sample from Exponential(alpha) and Gaussian(sigma)
          double offspring_t = parent_t + R::rexp(1.0/alpha);
          double offspring_x = parent_x + R::rnorm(0, sigma);
          double offspring_y = parent_y + R::rnorm(0, sigma);
          
          // Only queue offspring if they are within the time horizon
          // We keep them even if outside the polygon to allow 'branching back'
          if(offspring_t <= t_region[1]) {
            q_t.push_back(offspring_t);
            q_x.push_back(offspring_x);
            q_y.push_back(offspring_y);
            q_gen.push_back(pg + 1);
          }
        }
        break;
      }
        
      ////////////////////////////////////////////
      // Add instructions for a new kernel here:
      ////////////////////////////////////////////
        
      default: {
        std::string kernel_name = kernel[0] + "_" + kernel[1];
        stop("Branching logic not implemented for kernel: " + kernel_name);
      }
    }
    head++;
  }
  
  return List::create(
    _["t"] = res_t,
    _["x"] = res_x,
    _["y"] = res_y,
    _["generation"] = res_gen
  );
}

