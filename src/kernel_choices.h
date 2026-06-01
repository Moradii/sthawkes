#ifndef KERNEL_CHOICES_H
#define KERNEL_CHOICES_H

#include <Rcpp.h>
#include <cmath>
#include "utils.h"

using namespace Rcpp;


inline double cpp_compute_kernel(double dt, double dx, double dy, KernelType kernel_type, NumericVector p) {
  // Compute nu(dt, dx, dy)
  
  switch(kernel_type) {
    case EXP_GAUSS: {
      double k = p[0];
      double alpha = p[1];
      double sigma = p[2];
      double temporal_term = k * alpha * exp(-alpha * dt);
      double spatial_term = (1.0 / (2.0 * M_PI * sigma * sigma)) * exp(-(dx*dx + dy*dy) / (2.0 * sigma * sigma));
      return temporal_term * spatial_term;
    }
      
    ///////////////////////////////////////////////////////////
    // Placeholder to add more kernels:
    // if (kernel_type == "powerlaw-gauss") { ... } etc.
    ///////////////////////////////////////////////////////////
      
    default:
    return 0.0;
  }
}



#endif
