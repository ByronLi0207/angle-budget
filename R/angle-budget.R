# Conditional noise risk for a fixed design and two-level test covariance.

scalar_in_range <- function(value, name, lower, upper = Inf) {
  if (!is.numeric(value) || is.complex(value) || length(value) != 1L ||
      !is.finite(value) || value < lower || value > upper) {
    stop(name, " must be a finite real number in [", lower, ", ", upper, "]",
         call. = FALSE)
  }
}

finite_matrix <- function(x, name) {
  if (!is.matrix(x) || !is.numeric(x) || is.complex(x) ||
      any(dim(x) == 0L) || any(!is.finite(x))) {
    stop(name, " must be a nonempty finite real matrix", call. = FALSE)
  }
}

design_spectrum <- function(x, noise_variance = 1, rank_tolerance = NULL) {
  finite_matrix(x, "x")
  scalar_in_range(noise_variance, "noise_variance", 0)
  decomp <- svd(x)
  if (is.null(rank_tolerance)) {
    rank_tolerance <- (max(dim(x)) * .Machine$double.eps) * decomp$d[1L]
  }
  scalar_in_range(rank_tolerance, "rank_tolerance", 0)
  retained <- decomp$d > rank_tolerance
  singular_values <- decomp$d[retained]
  weights <- (sqrt(noise_variance) / singular_values)^2
  if (any(!is.finite(weights)) || !is.finite(sum(weights))) {
    stop("noise risk exceeds the floating-point range at this rank tolerance",
         call. = FALSE)
  }
  list(
    n = nrow(x), p = ncol(x), rank = sum(retained), noise_variance = noise_variance,
    rank_tolerance = rank_tolerance, singular_values = singular_values,
    u = decomp$u[, retained, drop = FALSE], v = decomp$v[, retained, drop = FALSE],
    weights = weights
  )
}

minimum_norm_operator <- function(design) {
  if (design$rank == 0L) return(matrix(0, design$p, design$n))
  sweep(design$v, 2L, design$singular_values, `/`) %*% t(design$u)
}

prediction_noise_risk <- function(design, covariance) {
  finite_matrix(covariance, "covariance")
  if (!all(dim(covariance) == design$p)) {
    stop("covariance must have one row and column per feature", call. = FALSE)
  }
  if (design$rank == 0L) return(0)
  sum(design$weights * colSums(design$v * (covariance %*% design$v)))
}

check_subspace_rank <- function(design, k) {
  scalar_in_range(k, "k", 1)
  if (k != floor(k) || 2 * k > design$rank) {
    stop("k must be an integer with 2 * k <= retained rank", call. = FALSE)
  }
}

risk_components <- function(design, k, low, high = NULL) {
  check_subspace_rank(design, k)
  scalar_in_range(low, "low", 0)
  if (is.null(high)) {
    # Hold the test covariance trace at p when the high level is omitted.
    scalar_in_range(low, "low for the unit-trace-per-feature model", 0, 1)
    high <- (design$p - (design$p - k) * low) / k
  }
  scalar_in_range(high, "high", low)
  total <- sum(design$weights)
  strong <- sum(head(design$weights, k))
  weak <- sum(tail(design$weights, k))
  difference <- high - low
  aligned <- low * total + difference * strong
  gain <- difference * (weak - strong)
  if (!is.finite(aligned + gain)) {
    stop("noise risk exceeds the floating-point range at this test spectrum",
         call. = FALSE)
  }
  list(
    p = design$p, k = k, low = low, high = high, total = total, strong = strong,
    weak = weak, aligned = aligned, gain = gain,
    isotropic = (low + difference * (k / design$p)) * total
  )
}

angle_risk <- function(components, degrees) {
  scalar_in_range(degrees, "degrees", 0, 90)
  components$aligned + components$gain * sin(degrees * pi / 180)^2
}

crossing_angle <- function(components, target, max_degrees = 90) {
  scalar_in_range(target, "target", 0)
  scalar_in_range(max_degrees, "max_degrees", 0, 90)
  if (target <= components$aligned) return(0)
  if (components$gain == 0 || max_degrees == 0) return(NA_real_)
  at_cap <- angle_risk(components, max_degrees)
  if (target > at_cap) return(NA_real_)
  if (target == at_cap) return(max_degrees)
  fraction <- min(1, (target - components$aligned) / components$gain)
  min(max_degrees, asin(sqrt(fraction)) * 180 / pi)
}

paired_rotation <- function(design, k, degrees) {
  check_subspace_rank(design, k)
  scalar_in_range(degrees, "degrees", 0, 90)
  strong <- design$v[, seq_len(k), drop = FALSE]
  weak <- design$v[, design$rank + 1L - seq_len(k), drop = FALSE]
  if (degrees == 90) return(weak)
  theta <- degrees * pi / 180
  cos(theta) * strong + sin(theta) * weak
}

check_basis <- function(basis, name) {
  finite_matrix(basis, name)
  if (ncol(basis) > nrow(basis) ||
      max(abs(crossprod(basis) - diag(ncol(basis)))) > 100 * .Machine$double.eps * nrow(basis)) {
    stop(name, " must have orthonormal columns", call. = FALSE)
  }
}

stress_covariance <- function(basis, low, high) {
  check_basis(basis, "basis")
  scalar_in_range(low, "low", 0)
  scalar_in_range(high, "high", low)
  low * diag(nrow(basis)) + (high - low) * tcrossprod(basis)
}

principal_angles <- function(reference, basis) {
  check_basis(reference, "reference")
  check_basis(basis, "basis")
  if (!identical(dim(reference), dim(basis))) {
    stop("reference and basis must have matching dimensions", call. = FALSE)
  }
  overlap <- crossprod(reference, basis)
  cosines <- svd(overlap, nu = 0, nv = 0)$d
  residual <- basis - reference %*% overlap
  sines <- rev(svd(residual, nu = 0, nv = 0)$d)
  atan2(sines, cosines) * 180 / pi
}
