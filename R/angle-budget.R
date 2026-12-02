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
  square <- nrow(x) == ncol(x)
  full_rank <- all(retained)
  list(
    n = nrow(x), p = ncol(x), rank = sum(retained), noise_variance = noise_variance,
    rank_tolerance = rank_tolerance, singular_values = singular_values,
    u = decomp$u[, retained, drop = FALSE], v = decomp$v[, retained, drop = FALSE],
    weights = weights,
    square_design = if (square && full_rank) x else NULL,
    rectangular_design = if (!square && full_rank && needs_refinement(singular_values)) x else NULL
  )
}

minimum_norm_operator <- function(design) {
  if (design$rank == 0L) return(matrix(0, design$p, design$n))
  sweep(design$v, 2L, design$singular_values, `/`) %*% t(design$u)
}

# Error term of an IEEE binary64 product in the balanced LDL factorization.
# The 2^27 + 1 splitter separates each operand into two shorter significands.
product_roundoff <- function(x, y, product, multiply = `*`) {
  x_split <- (2^27 + 1) * x
  y_split <- (2^27 + 1) * y
  x_high <- x_split - (x_split - x)
  y_high <- y_split - (y_split - y)
  x_low <- x - x_high
  y_low <- y - y_high
  ((multiply(x_high, y_high) - product) +
    multiply(x_high, y_low) + multiply(x_low, y_high)) + multiply(x_low, y_low)
}

# The rounded sum and the part lost in that rounding.
sum_parts <- function(x, y) {
  value <- x + y
  y_rounded <- value - x
  list(value = value, correction = (x - (value - y_rounded)) + (y - y_rounded))
}

quotient_parts <- function(x, y, x_correction, y_correction) {
  value <- x / y
  product <- value * y
  residual <- (x - product) - product_roundoff(value, y, product) +
    x_correction - value * y_correction
  sum_parts(value, residual / y)
}

# Binary equilibration keeps the pivots in sensible units. Carry a separate
# roundoff term for the Schur matrix so elimination preserves weak residuals.
balanced_psd_factor <- function(block) {
  dimension <- nrow(block)
  scale <- 2^floor(log2(sqrt(diag(block))))
  remaining <- (block / outer(scale, scale, pmin)) / outer(scale, scale, pmax)
  remaining <- (remaining + t(remaining)) / 2
  correction <- matrix(0, dimension, dimension)
  remaining_rows <- seq_len(dimension)
  factor <- matrix(0, dimension, dimension)
  rank <- 0L
  for (column in seq_len(dimension)) {
    pivot <- which.max(diag(remaining))
    diagonal <- remaining[pivot, pivot]
    if (diagonal <= 0) break

    pivot_column <- remaining[, pivot]
    pivot_correction <- correction[, pivot]
    root <- sqrt(diagonal + pivot_correction[pivot])
    square <- root^2
    root_correction <- ((diagonal - square) - product_roundoff(root, root, square) +
      pivot_correction[pivot]) / (2 * root)
    loadings <- quotient_parts(pivot_column, root, pivot_correction, root_correction)
    factor[remaining_rows, column] <- loadings$value + loadings$correction
    rank <- column
    keep <- seq_along(remaining_rows)[-pivot]
    if (length(keep) == 0L) break

    # Compute (S_ij S_kk - S_ik S_jk) / S_kk with a compensated
    # numerator. Equal products of exactly rank-one entries cancel before
    # division. Rescale the pivot block first to keep tiny products normal.
    unit <- 2^floor(log2(diagonal))
    pivot_value <- diagonal / unit
    pivot_low <- pivot_correction[pivot] / unit
    block_value <- remaining[keep, keep, drop = FALSE] / unit
    block_low <- correction[keep, keep, drop = FALSE] / unit
    col_value <- pivot_column[keep] / unit
    col_low <- pivot_correction[keep] / unit
    first <- block_value * pivot_value
    first_low <- product_roundoff(block_value, pivot_value, first) +
      block_low * pivot_value + block_value * pivot_low
    second <- tcrossprod(col_value)
    second_low <- product_roundoff(col_value, col_value, second, tcrossprod) +
      tcrossprod(col_low, col_value) + tcrossprod(col_value, col_low)
    difference <- sum_parts(first, -second)
    numerator <- sum_parts(difference$value, difference$correction + first_low - second_low)
    adjusted <- quotient_parts(numerator$value, pivot_value, numerator$correction, pivot_low)

    # The exact Schur complement is symmetric. Copy the computed triangle
    # without averaging the two stored terms at the rounding boundary.
    remaining <- adjusted$value * unit
    correction <- adjusted$correction * unit
    lower <- lower.tri(remaining)
    remaining[lower] <- t(remaining)[lower]
    correction[lower] <- t(correction)[lower]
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

# Compute B - A Y with compensated products and summation. Keep the low
# term available if a large least-squares residual will be projected again.
compensated_residual <- function(matrix, solution, right, keep_correction = FALSE) {
  residual <- right
  correction <- right * 0
  for (column in seq_len(ncol(matrix))) {
    lhs <- matrix[, column]
    rhs <- solution[column, ]
    product <- tcrossprod(lhs, rhs)
    difference <- sum_parts(residual, -product)
    updated <- sum_parts(difference$value, difference$correction + correction -
      product_roundoff(lhs, rhs, product, tcrossprod))
    residual <- updated$value
    correction <- updated$correction
  }
  if (keep_correction) list(value = residual, correction = correction) else residual + correction
}

needs_refinement <- function(singular_values) {
  tail(singular_values, 1L) / singular_values[1L] < sqrt(.Machine$double.eps)
}

# Leave room for the binary64 splitter and keep the solve in the same units
# as the compensated products. Only the solution scale needs to be undone.
balance_residual <- function(matrix, right, solved) {
  matrix_scale <- 2^floor(log2(max(abs(matrix))))
  solution_scale <- 2^max(0, floor(log2(max(abs(solved)))) - 256)
  unit <- matrix_scale * solution_scale
  list(matrix = matrix / matrix_scale,
       right = if (is.finite(unit)) right / unit else (right / matrix_scale) / solution_scale,
       solved = solved / solution_scale, solution_scale = solution_scale)
}

# One residual-checked refinement step for a pivoted square solve.
pivoted_solve <- function(matrix, right, refine) {
  solved <- solve(matrix, right, tol = 0)
  if (!refine || any(!is.finite(solved))) return(solved)
  balanced <- balance_residual(matrix, right, solved)
  if (any(!is.finite(balanced$right))) return(solved)
  residual <- compensated_residual(balanced$matrix, balanced$solved, balanced$right)
  step <- tryCatch(solve(balanced$matrix, residual, tol = 0), error = function(error) NULL)
  if (is.null(step) || any(!is.finite(step))) return(solved)
  candidate <- balanced$solved + step
  updated <- candidate * balanced$solution_scale
  if (all(is.finite(updated)) &&
      max(abs(compensated_residual(balanced$matrix, candidate, balanced$right))) <=
      max(abs(residual))) {
    return(updated)
  }
  solved
}

# A pivoted square minor C expresses all columns of the short matrix as
# C[I,G]. Pivoting on equilibrated columns can resolve a weak candidate that
# the first QR loses while comparing very different column norms.
rectangular_coordinates <- function(short, pivot) {
  inside <- seq_len(nrow(short))
  core <- short[, pivot[inside], drop = FALSE]
  extra <- short[, pivot[-inside], drop = FALSE]
  relation <- pivoted_solve(core, extra, refine = TRUE)
  list(core = core, extra = extra, relation = relation,
       gram = diag(length(inside)) + tcrossprod(relation), pivot = pivot)
}

rectangular_risk_entries <- function(x, right) {
  tall <- nrow(x) > ncol(x)
  unit <- 2^floor(log2(max(abs(x))))
  short <- (if (tall) t(x) else x) / unit
  coordinates <- tryCatch(rectangular_coordinates(short, qr(short, LAPACK = TRUE)$pivot),
                          error = function(error) NULL)
  growth <- if (is.null(coordinates)) Inf else max(abs(coordinates$relation))
  if (growth > 4) {
    norms <- apply(abs(short), 2L, max)
    scales <- ifelse(norms > 0, 2^floor(log2(norms)), 1)
    equilibrated_pivot <- qr(sweep(short, 2L, scales, "/"), LAPACK = TRUE)$pivot
    alternative <- tryCatch(rectangular_coordinates(short, equilibrated_pivot),
                            error = function(error) NULL)
    if (!is.null(alternative) && max(abs(alternative$relation)) < growth) {
      coordinates <- alternative
    }
  }
  if (is.null(coordinates)) return(NULL)
  core <- coordinates$core
  relation <- coordinates$relation
  gram <- coordinates$gram
  if (tall) {
    # For C[I,G] Y=B, the squared minimum norm is
    # ||chol(I+GG^T)^{-T} C^{-1} B||_F^2.
    reduced <- pivoted_solve(core, right, refine = TRUE)
    return(forwardsolve(t(chol(gram)), reduced) / unit)
  }

  # In the wide design, X^T=[I;G^T] C^T after row pivoting. The
  # least-squares coordinates solve (I+GG^T) Z=[I,G] B, then C^T Y=Z.
  # Preserve low terms in G and in B-X^T Y before projecting. A large
  # orthogonal residual can hide entire weak coordinates in ordinary precision.
  relation_low <- pivoted_solve(core, compensated_residual(core, relation, coordinates$extra),
                                refine = TRUE)
  inside <- seq_len(nrow(short))
  project <- function(b) {
    extra <- b[-inside, , drop = FALSE]
    compensated_residual(-relation, extra, b[inside, , drop = FALSE]) + relation_low %*% extra
  }
  core_t <- t(core)
  ordered_right <- right[coordinates$pivot, , drop = FALSE]
  reduced <- pivoted_solve(gram, project(ordered_right), refine = TRUE)
  solved <- pivoted_solve(core_t, reduced, refine = TRUE)
  matrix <- t(short[, coordinates$pivot, drop = FALSE])
  balance <- balance_residual(matrix, ordered_right, solved)
  residual <- compensated_residual(balance$matrix, balance$solved, balance$right,
                                   keep_correction = TRUE)
  projected <- project(residual$value) + project(residual$correction)
  reduced_step <- pivoted_solve(gram, projected, refine = TRUE)
  step <- pivoted_solve(balance$matrix[inside, , drop = FALSE], reduced_step, refine = TRUE)
  (balance$solved + step) * balance$solution_scale / unit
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
  if (!is.null(design$square_design) || !is.null(design$rectangular_design)) {
    # Apply the solve to B itself. Forming the singular vector projection
    # first can amplify its rounding residue in a weak direction.
    # Keep the nonzero right-hand side entries out of premature subnormal
    # rounding. An exact binary prescale can still reduce solve overflow.
    smallest_entry <- min(abs(factor[factor != 0]))
    normal_shift <- log2(.Machine$double.xmin) - floor(log2(smallest_entry))
    prescale <- 2^min(0, max(floor(log2(noise_sd)), normal_shift))
    right <- factor * prescale
    solved <- tryCatch(
      if (is.null(design$square_design)) rectangular_risk_entries(design$rectangular_design, right) else
        pivoted_solve(t(design$square_design), right, needs_refinement(design$singular_values)),
      error = function(error) NULL
    )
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
