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
  # The cutoff is absolute in singular-value units. Zero keeps all
  # numerically positive singular values returned by the SVD.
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
    weights = weights,
    square_design = if (nrow(x) == ncol(x) && all(retained)) x else NULL
  )
}

minimum_norm_operator <- function(design) {
  if (design$rank == 0L) return(matrix(0, design$p, design$n))
  sweep(design$v, 2L, design$singular_values, `/`) %*% t(design$u)
}

# Near the rank boundary, use binary equilibration and pivoted LDL^T.
# This avoids inserting division by rounded square roots into the Schur
# complements. In particular, an exact zero pivot need not become positive.
balanced_psd_factor <- function(block) {
  dimension <- nrow(block)
  scale <- 2^floor(log2(sqrt(diag(block))))
  remaining <- (block / outer(scale, scale, pmin)) / outer(scale, scale, pmax)
  remaining <- (remaining + t(remaining)) / 2
  remaining_rows <- seq_len(dimension)
  factor <- matrix(0, dimension, dimension)
  rank <- 0L
  for (column in seq_len(dimension)) {
    pivot <- which.max(diag(remaining))
    diagonal <- remaining[pivot, pivot]
    if (diagonal <= 0) break
    pivot_column <- remaining[, pivot]
    multipliers <- pivot_column / diagonal
    factor[remaining_rows, column] <- multipliers * sqrt(diagonal)
    rank <- column
    keep <- seq_along(remaining_rows)[-pivot]
    if (length(keep) == 0L) break
    remaining <- remaining[keep, keep, drop = FALSE] -
      tcrossprod(pivot_column[keep], multipliers[keep])
    remaining <- (remaining + t(remaining)) / 2
    remaining_rows <- remaining_rows[keep]
  }
  sweep(factor[, seq_len(rank), drop = FALSE], 1L, scale, "*")
}

# Returns a p-by-r factor B with covariance approximately B B^T.
covariance_factor <- function(covariance) {
  finite_matrix(covariance, "covariance")
  if (nrow(covariance) != ncol(covariance)) {
    stop("covariance must be square", call. = FALSE)
  }
  variances <- diag(covariance)
  zero <- variances == 0
  if (any(variances < 0) || any(covariance[zero, , drop = FALSE] != 0) ||
      any(covariance[, zero, drop = FALSE] != 0)) {
    stop("covariance must be positive semidefinite", call. = FALSE)
  }
  if (all(zero)) return(matrix(0, nrow(covariance), 0L))

  active <- which(!zero)
  scale <- sqrt(variances[active])
  block <- covariance[active, active, drop = FALSE]
  # Check symmetry and definiteness in correlation units. Dividing by the
  # smaller standard deviation first preserves small cross-covariances.
  correlation <- (block / outer(scale, scale, pmin)) / outer(scale, scale, pmax)
  tolerance <- 64 * length(scale) * .Machine$double.eps
  if (any(!is.finite(correlation))) {
    stop("covariance must be positive semidefinite", call. = FALSE)
  }
  if (max(abs(correlation - t(correlation))) > tolerance) {
    stop("covariance must be symmetric", call. = FALSE)
  }
  if (max(abs(correlation)) > 1 + tolerance) {
    stop("covariance must be positive semidefinite", call. = FALSE)
  }
  symmetric <- (correlation + t(correlation)) / 2
  diag(symmetric) <- 1
  # A standard pivoted Cholesky factor is sufficient away from the rank
  # boundary. Close to it, check indefiniteness and factor the original
  # covariance in exactly rescaled binary units.
  cholesky <- suppressWarnings(chol(symmetric, pivot = TRUE, tol = 0))
  rank <- attr(cholesky, "rank")
  if (rank < length(active) || any(diag(cholesky)^2 <= tolerance)) {
    eigenvalues <- eigen(symmetric, symmetric = TRUE, only.values = TRUE)$values
    if (min(eigenvalues) < -tolerance * max(1, eigenvalues[1L])) {
      stop("covariance must be positive semidefinite", call. = FALSE)
    }
    active_factor <- balanced_psd_factor(block)
  } else {
    unpivoted <- t(cholesky[, order(attr(cholesky, "pivot")), drop = FALSE])
    active_factor <- sweep(unpivoted, 1L, scale, "*")
  }
  factor <- matrix(0, nrow(covariance), ncol(active_factor))
  factor[active, ] <- active_factor
  factor
}

scaled_sum_squares <- function(values, divisor = 1) {
  if (length(values) == 0L) return(0)
  magnitude <- max(abs(values))
  if (magnitude == 0 || !is.finite(magnitude)) return(magnitude)
  normalized <- sqrt(sum((values / magnitude)^2))
  ((magnitude / sqrt(divisor)) * normalized)^2
}

prediction_noise_risk <- function(design, covariance) {
  finite_matrix(covariance, "covariance")
  if (!all(dim(covariance) == design$p)) {
    stop("covariance must have one row and column per feature", call. = FALSE)
  }
  factor <- covariance_factor(covariance)
  if (design$rank == 0L || design$noise_variance == 0 || ncol(factor) == 0L) return(0)

  noise_sd <- sqrt(design$noise_variance)
  entries <- NULL
  if (!is.null(design$square_design)) {
    # For an untruncated square fit, compute X^{-T} B by applying a pivoted
    # solve to the factor itself. Forming the right singular vector projection
    # first can amplify its rounding residue in a weak direction.
    prescale <- min(1, noise_sd)
    solved <- tryCatch(solve(t(design$square_design), factor * prescale, tol = 0),
                       error = function(error) NULL)
    if (!is.null(solved) && all(is.finite(solved))) {
      entries <- solved * (noise_sd / prescale)
    }
  }
  if (is.null(entries)) {
    coeff_sd <- noise_sd / design$singular_values
    entries <- sweep(crossprod(design$v, factor), 1L, coeff_sd, "*")
  }
  risk <- scaled_sum_squares(entries)
  if (!is.finite(risk)) stop("prediction noise risk exceeds the floating-point range", call. = FALSE)
  risk
}

check_subspace_rank <- function(design, k) {
  scalar_in_range(k, "k", 1)
  if (k != floor(k) || 2 * k > design$rank) {
    stop("k must be an integer with 2 * k <= retained rank", call. = FALSE)
  }
}

scaled_total_risk <- function(components, level) {
  if (is.null(components$subnormal_sd)) return(level * components$total)
  scaled_sum_squares(sqrt(level) * components$subnormal_sd)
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
  strong_step <- difference * strong
  gain <- difference * (weak - strong)
  subnormal_sd <- NULL
  if (design$noise_variance > 0 && any(design$weights < .Machine$double.xmin)) {
    # Rescale before squaring when unweighted inverse-square moments are
    # below the normal range but test covariance makes the risk representable.
    subnormal_sd <- sqrt(design$noise_variance) / design$singular_values
    scaled_step <- sqrt(difference) * subnormal_sd
    strong_step <- scaled_sum_squares(head(scaled_step, k))
    gain <- scaled_sum_squares(tail(scaled_step, k)) - strong_step
  }
  totals <- list(total = total, subnormal_sd = subnormal_sd)
  aligned <- scaled_total_risk(totals, low) + strong_step
  isotropic_level <- low + difference * (k / design$p)
  isotropic <- scaled_total_risk(totals, isotropic_level)
  if (!is.finite(aligned + gain)) {
    stop("noise risk exceeds the floating-point range at this test spectrum",
         call. = FALSE)
  }
  list(
    p = design$p, k = k, low = low, high = high, total = total, strong = strong,
    weak = weak, aligned = aligned, gain = gain,
    isotropic = isotropic, subnormal_sd = subnormal_sd
  )
}

angle_risk <- function(components, degrees) {
  scalar_in_range(degrees, "degrees", 0, 90)
  sine <- sin(degrees * pi / 180)
  mass <- sine^2
  increase <- if (mass < .Machine$double.xmin) {
    (sqrt(components$gain) * sine)^2
  } else {
    components$gain * mass
  }
  components$aligned + increase
}

crossing_angle <- function(components, target, max_degrees = 90) {
  scalar_in_range(target, "target", 0)
  scalar_in_range(max_degrees, "max_degrees", 0, 90)
  if (target <= components$aligned) return(0)
  if (components$gain == 0 || max_degrees == 0) return(NA_real_)
  at_cap <- angle_risk(components, max_degrees)
  if (target > at_cap) return(NA_real_)
  if (target == at_cap) return(max_degrees)
  gap <- target - components$aligned
  fraction <- min(1, gap / components$gain)
  sine <- if (fraction < .Machine$double.xmin) sqrt(gap) / sqrt(components$gain) else sqrt(fraction)
  min(max_degrees, asin(min(1, sine)) * 180 / pi)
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
