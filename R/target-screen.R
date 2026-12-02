# Calibration helpers for a fixed design and independent, centered Gaussian target features.
# Load R/angle-budget.R first.

target_risk_upper <- function(terms, degrees, residual_op) {
  scalar_in_range(residual_op, "residual_op", 0)
  angle_risk(terms, degrees) + scaled_total_risk(terms, residual_op)
}

# Largest angle whose corrected envelope stays within the cap.
target_angle_budget <- function(terms, cap, residual_op) {
  scalar_in_range(cap, "cap", 0)
  if (cap < target_risk_upper(terms, 0, residual_op)) return(NA_real_)
  if (cap >= target_risk_upper(terms, 90, residual_op)) return(90)
  crossing_angle(terms, max(terms$aligned, cap - scaled_total_risk(terms, residual_op)))
}

# sample_complement is C' S C for an uncentered Gaussian second moment S.
# C spans the fixed orthogonal complement of the reference plane within H.
# The geometric step requires the target plane to lie in H. Bounding an
# ambient angle would require the full orthogonal complement and does not
# establish the retained-space assumption for the risk envelope.
# The nominal levels and the residual bound are specified before calibration.
gaussian_angle_upper <- function(sample_complement, draws, low, high, residual_op,
                                 alpha = 0.025, bound = c("chi-square", "singular-value")) {
  bound <- match.arg(bound)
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

  if (bound == "chi-square") {
    # The sample maximum dominates the Rayleigh quotient along the fixed
    # population top eigenvector, whose Gaussian pivot has draws degrees
    # of freedom. The population vector never needs to be estimated.
    factor_squared <- qchisq(alpha, draws) / draws
  } else {
    # Reference comparison using the two-sided singular-value bound.
    factor <- 1 - sqrt(nrow(sample_complement) / draws) -
      sqrt(2 * (log(2) - log(alpha)) / draws)
    factor_squared <- max(0, factor)^2
  }
  if (factor_squared <= 0) return(90)
  upper_peak <- sample_peak / factor_squared
  sine_squared <- (upper_peak - low + residual_op) / (high - low)
  asin(sqrt(max(0, min(1, sine_squared)))) * 180 / pi
}

# For centered Gaussian rows, each projected energy divided by its population
# variance is chi-square. Bonferroni permits dependent fixed projections.
gaussian_risk_interval <- function(features, factor, alpha) {
  finite_matrix(features, "features")
  finite_matrix(factor, "factor")
  scalar_in_range(alpha, "alpha", 0, 1)
  if (ncol(features) != nrow(factor) || alpha == 0 || alpha == 1) {
    stop("need matching feature dimensions and 0 < alpha < 1", call. = FALSE)
  }
  projected <- features %*% factor
  draws <- nrow(features)
  log_tail <- log(alpha) - log(2 * ncol(factor))
  lower_pivot <- qchisq(log_tail, draws, log.p = TRUE, lower.tail = FALSE)
  upper_pivot <- qchisq(log_tail, draws, log.p = TRUE)
  upper <- if (upper_pivot > 0) scaled_sum_squares(projected, upper_pivot) else Inf
  c(lower = scaled_sum_squares(projected, lower_pivot), upper = upper)
}

# Direct one-sided trace comparator on the same Gaussian sample moment and
# error budget. The columns of factor are fixed before seeing target data.
gaussian_risk_upper <- function(sample_moment, factor, draws, alpha) {
  finite_matrix(sample_moment, "sample_moment")
  finite_matrix(factor, "factor")
  scalar_in_range(draws, "draws", 1)
  scalar_in_range(alpha, "alpha", 0, 1)
  if (!all(dim(sample_moment) == nrow(factor)) || draws != floor(draws) ||
      alpha == 0 || alpha == 1) {
    stop("need matching feature dimensions, an integer draw count, and 0 < alpha < 1",
         call. = FALSE)
  }
  projected <- crossprod(covariance_factor(sample_moment), factor)
  log_tail <- log(alpha) - log(ncol(factor))
  pivot <- qchisq(log_tail, draws, log.p = TRUE) / draws
  if (pivot <= 0) return(Inf)
  scaled_sum_squares(projected, pivot)
}

# Conditional target risk of a linear estimator. fit maps training responses to
# coefficients, and training noise has unit variance.
linear_fit_risk_parts <- function(fit, x, beta, covariance) {
  finite_matrix(fit, "fit")
  finite_matrix(x, "x")
  finite_matrix(covariance, "covariance")
  if (nrow(fit) != ncol(x) || ncol(fit) != nrow(x) ||
      !all(dim(covariance) == nrow(fit)) || !is.numeric(beta) || is.complex(beta) ||
      length(beta) != nrow(fit) || any(!is.finite(beta))) {
    stop("fit, design, signal, and covariance must have matching dimensions and finite entries",
         call. = FALSE)
  }
  root <- covariance_factor(covariance)
  bias_vector <- drop(fit %*% (x %*% beta)) - beta
  bias <- scaled_sum_squares(crossprod(root, bias_vector))
  variance <- scaled_sum_squares(crossprod(root, fit))
  c(bias = bias, variance = variance, total = bias + variance)
}
