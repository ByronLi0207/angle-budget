# Calibration helpers for a fixed design and independent, centered Gaussian target features.
# Load R/angle-budget.R first.

target_risk_upper <- function(terms, degrees, residual_op) {
  scalar_in_range(residual_op, "residual_op", 0)
  angle_risk(terms, degrees) + residual_op * terms$total
}

# Largest angle whose corrected envelope stays within the cap.
target_angle_budget <- function(terms, cap, residual_op) {
  scalar_in_range(cap, "cap", 0)
  if (cap < target_risk_upper(terms, 0, residual_op)) return(NA_real_)
  if (cap >= target_risk_upper(terms, 90, residual_op)) return(90)
  crossing_angle(terms, max(terms$aligned, cap - residual_op * terms$total))
}

# sample_complement is C' S C for the uncentered second moment S, where C
# spans the fixed reference complement. The model levels and residual bound
# are supplied before observing the sample.
gaussian_angle_upper <- function(sample_complement, draws, low, high, residual_op,
                                 alpha = 0.025) {
  finite_matrix(sample_complement, "sample_complement")
  scalar_in_range(draws, "draws", 1)
  scalar_in_range(low, "low", 0)
  scalar_in_range(high, "high", low)
  scalar_in_range(residual_op, "residual_op", 0)
  scalar_in_range(alpha, "alpha", 0, 1)
  if (draws != floor(draws) || nrow(sample_complement) != ncol(sample_complement) ||
      !isSymmetric(sample_complement) || high <= low || alpha == 0 || alpha == 1) {
    stop("need an integer draw count, a symmetric complement matrix, high > low, and 0 < alpha < 1",
         call. = FALSE)
  }

  moment_scale <- max(abs(sample_complement))
  sample_peak <- 0
  if (moment_scale != 0) {
    eigenvalues <- eigen(sample_complement / moment_scale, symmetric = TRUE,
                         only.values = TRUE)$values
    tolerance <- 64 * nrow(sample_complement) * .Machine$double.eps * max(1, eigenvalues[1L])
    if (tail(eigenvalues, 1L) < -tolerance) {
      stop("sample_complement must be positive semidefinite", call. = FALSE)
    }
    sample_peak <- moment_scale * max(0, eigenvalues[1L])
  }

  # Gaussian lower singular value bound. Use the two-sided theorem's
  # probability factor for this one-sided application.
  factor <- 1 - sqrt(nrow(sample_complement) / draws) - sqrt(2 * (log(2) - log(alpha)) / draws)
  if (factor <= 0) return(90)
  upper_peak <- sample_peak / factor^2
  sine_squared <- (upper_peak - low + residual_op) / (high - low)
  asin(sqrt(max(0, min(1, sine_squared)))) * 180 / pi
}

# For centered Gaussian rows, N times each projected second moment divided
# by its population variance is chi-square with N degrees of freedom.
# Bonferroni combines the intervals even when directions are correlated.
gaussian_risk_interval <- function(features, factor, alpha) {
  finite_matrix(features, "features")
  finite_matrix(factor, "factor")
  scalar_in_range(alpha, "alpha", 0, 1)
  if (ncol(features) != nrow(factor) || alpha == 0 || alpha == 1) {
    stop("need matching feature dimensions and 0 < alpha < 1", call. = FALSE)
  }
  draws <- nrow(features)
  tail <- alpha / (2 * ncol(factor))
  energy <- sum((features %*% factor)^2)
  c(lower = energy / qchisq(tail, draws, lower.tail = FALSE),
    upper = energy / qchisq(tail, draws))
}

# Conditional target risk of a linear estimator. fit maps training responses to
# coefficients, and training noise has unit variance.
linear_fit_risk_parts <- function(fit, x, beta, covariance) {
  bias_vector <- drop(fit %*% (x %*% beta)) - beta
  bias <- sum(bias_vector * (covariance %*% bias_vector))
  variance <- sum(covariance * tcrossprod(fit))
  c(bias = bias, variance = variance, total = bias + variance)
}
