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
  if (nrow(sample_complement) != ncol(sample_complement) || !isSymmetric(sample_complement)) {
    stop("need a symmetric complement matrix", call. = FALSE)
  }
  sample_sd <- complement_peak_sd(sample_complement)
  gaussian_angle_from_sd(sample_sd, nrow(sample_complement), draws, low, high,
                         residual_op, alpha, bound)
}

complement_peak_sd <- function(moment) {
  scale <- max(abs(moment))
  if (scale == 0) return(0)
  eigenvalues <- eigen(moment / scale, symmetric = TRUE, only.values = TRUE)$values
  tolerance <- 64 * nrow(moment) * .Machine$double.eps * max(1, eigenvalues[1L])
  if (tail(eigenvalues, 1L) < -tolerance) {
    stop("sample_complement must be positive semidefinite", call. = FALSE)
  }
  sqrt(scale) * sqrt(max(0, eigenvalues[1L]))
}

gaussian_angle_from_sd <- function(sample_sd, dimension, draws, low, high, residual_op,
                                   alpha, bound) {
  scalar_in_range(draws, "draws", 1)
  scalar_in_range(low, "low", 0)
  scalar_in_range(high, "high", low)
  scalar_in_range(residual_op, "residual_op", 0)
  scalar_in_range(alpha, "alpha", 0, 1)
  if (draws != floor(draws) || high <= low || alpha == 0 || alpha == 1) {
    stop("need an integer draw count, high > low, and 0 < alpha < 1", call. = FALSE)
  }
  if (bound == "chi-square") {
    # The sample maximum dominates the Rayleigh quotient along the fixed
    # population top eigenvector, whose Gaussian pivot has draws degrees
    # of freedom. The population vector never needs to be estimated.
    factor <- sqrt(qchisq(alpha, draws)) / sqrt(draws)
  } else {
    # Reference comparison using the two-sided singular-value bound.
    factor <- 1 - sqrt(dimension / draws) - sqrt(2 * (log(2) - log(alpha)) / draws)
  }
  if (factor <= 0) return(90)
  upper_sd <- sample_sd / factor
  if (upper_sd >= sqrt(high)) return(90)

  # Work in square-root units. Factor the difference of squares and apply
  # the residual afterward so it survives even when upper variance equals low.
  low_sd <- sqrt(low)
  delta_sd <- sqrt(abs(upper_sd - low_sd)) * sqrt(upper_sd + low_sd)
  residual_sd <- sqrt(residual_op)
  if (upper_sd < low_sd) {
    if (residual_sd <= delta_sd) return(0)
    excess_sd <- sqrt(residual_sd - delta_sd) * sqrt(residual_sd + delta_sd)
  } else {
    scale <- max(delta_sd, residual_sd)
    if (scale == 0) return(0)
    excess_sd <- scale * sqrt((delta_sd / scale)^2 + (residual_sd / scale)^2)
  }
  asin(min(1, excess_sd / sqrt(high - low))) * 180 / pi
}

# The centered Gaussian model requires the zero mean to be known. All
# geometry and noise scales are taken from the fixed retained design.
gaussian_target_screen <- function(features, design, k, low, residual_op, cap,
                                   known_zero_mean, high = NULL, alpha = 0.025,
                                   plane_in_retained_space = FALSE,
                                   bound = c("chi-square", "singular-value")) {
  bound <- match.arg(bound)
  finite_matrix(features, "features")
  scalar_in_range(cap, "cap", 0)
  if (!isTRUE(known_zero_mean)) {
    stop("Gaussian target features must have known zero mean", call. = FALSE)
  }
  if (ncol(features) != design$p) {
    stop("target features and training design must share the feature dimension", call. = FALSE)
  }
  if (design$rank < design$p && !isTRUE(plane_in_retained_space)) {
    stop("the nominal target plane must be in the retained training space", call. = FALSE)
  }
  terms <- risk_components(design, k, low, high)
  complement <- design$v[, -seq_len(k), drop = FALSE]
  projected <- project_target_features(features, complement)
  draws <- nrow(projected)
  scale <- max(abs(projected))
  sample_sd <- 0
  if (scale != 0) {
    moment <- crossprod((projected / scale) / sqrt(draws))
    sample_sd <- scale * complement_peak_sd(moment)
  }
  upper_angle <- gaussian_angle_from_sd(sample_sd, ncol(projected), draws, terms$low,
                                        terms$high, residual_op, alpha, bound)
  upper_risk <- target_risk_upper(terms, upper_angle, residual_op)
  list(upper_angle = upper_angle, upper_risk = upper_risk,
       angle_budget = target_angle_budget(terms, cap, residual_op),
       clear = upper_risk <= cap)
}

project_target_features <- function(features, factor) {
  finite_matrix(features, "features")
  finite_matrix(factor, "factor")
  if (ncol(features) != nrow(factor)) {
    stop("target features and factor must share the feature dimension", call. = FALSE)
  }
  projected <- features %*% factor
  finite_matrix(projected, "projected features")
  projected
}

# For centered Gaussian rows, each projected energy divided by its population
# variance is chi-square. Bonferroni permits dependent fixed projections.
gaussian_risk_interval <- function(features, factor, alpha) {
  scalar_in_range(alpha, "alpha", 0, 1)
  if (alpha == 0 || alpha == 1) stop("need 0 < alpha < 1", call. = FALSE)
  projected <- project_target_features(features, factor)
  draws <- nrow(projected)
  log_tail <- log(alpha) - log(2 * ncol(projected))
  lower_pivot <- qchisq(log_tail, draws, log.p = TRUE, lower.tail = FALSE)
  upper_pivot <- qchisq(log_tail, draws, log.p = TRUE)
  upper <- if (upper_pivot > 0) scaled_sum_squares(projected, upper_pivot) else Inf
  c(lower = scaled_sum_squares(projected, lower_pivot), upper = upper)
}

projected_gaussian_risk_upper <- function(projected, alpha, bound) {
  scalar_in_range(alpha, "alpha", 0, 1)
  if (alpha == 0 || alpha == 1) stop("need 0 < alpha < 1", call. = FALSE)
  draws <- nrow(projected)
  if (bound == "weighted-chi-square" && draws > 2L) {
    # The rank-one weights majorize the unknown covariance weights. The
    # gamma lower-tail comparison is valid strictly below N - 2.
    cap <- (draws - 2) * (1 - .Machine$double.eps)
    pivot <- min(qchisq(alpha, draws), cap)
  } else {
    log_tail <- log(alpha) - log(ncol(projected))
    pivot <- qchisq(log_tail, draws, log.p = TRUE)
  }
  if (pivot <= 0) return(Inf)
  scaled_sum_squares(projected, pivot)
}

# One-sided trace bound from raw centered Gaussian features. Project first:
# a rounded feature-space covariance can erase weak but important directions.
# For unit noise, factor is the fixed coefficient map L; otherwise supply
# sqrt(noise_variance) * L. Both choices target E||factor' z||^2.
gaussian_risk_upper <- function(features, factor, alpha,
                                bound = c("bonferroni", "weighted-chi-square")) {
  bound <- match.arg(bound)
  projected <- project_target_features(features, factor)
  projected_gaussian_risk_upper(projected, alpha, bound)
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
