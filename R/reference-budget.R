# Bounds around any orthonormal reference plane in the retained training space.
# Load R/angle-budget.R first. Angles supplied by the caller are in degrees.

reference_envelope <- function(design, reference, low, high, degrees) {
  check_basis(reference, "reference")
  scalar_in_range(degrees, "degrees", 0, 90)
  k <- ncol(reference)
  levels <- risk_components(design, k, low, high)
  if (nrow(reference) != design$p) {
    stop("reference must have one row per feature", call. = FALSE)
  }
  origin <- crossprod(design$v, reference)
  if (max(abs(reference - design$v %*% origin)) > 100 * design$p * .Machine$double.eps) {
    stop("reference must lie in the retained training space", call. = FALSE)
  }
  complement <- qr.Q(qr(origin), complete = TRUE)[, -seq_len(k), drop = FALSE]
  # Combine the covariance gap with the inverse singular-value scales
  # before forming the eigenvalues of the weighted retained operator.
  delta <- levels$high - levels$low
  scaled_sd <- sqrt(delta) * (sqrt(design$noise_variance) / design$singular_values)
  weights <- scaled_sd^2
  fixed <- scaled_total_risk(levels, low)
  weighted_origin <- sweep(origin, 1L, scaled_sd, "*")
  reference_mass <- scaled_sum_squares(weighted_origin)
  base <- fixed + reference_mass
  spread <- max(weights) - min(weights)
  coupling <- crossprod(complement, sweep(origin, 1L, weights, "*"))
  polar <- svd(coupling)
  rotation <- polar$u %*% t(polar$v)
  direction <- complement %*% rotation
  cross_strength <- sum(polar$d)

  theta <- degrees * pi / 180
  q <- min(theta, pi / 4)
  weighted_direction <- sweep(direction, 1L, scaled_sd, "*")
  feasible_risk <- fixed + scaled_sum_squares(
    cos(q) * weighted_origin + sin(q) * weighted_direction
  )
  candidate <- reference * cos(q) + (design$v %*% direction) * sin(q)
  # Apply the spectral scale before squaring a tiny angular displacement.
  diagonal_gain <- (sin(theta) * sqrt(spread) * sqrt(k))^2
  block_upper <- base + sin(2 * q) * cross_strength + diagonal_gain
  projector_upper <- base + (sin(theta) * spread) * k
  global_upper <- angle_risk(levels, 90)

  list(baseline = base, lower = max(base, feasible_risk),
       upper = min(block_upper, projector_upper, global_upper),
       derivative_per_radian = 2 * cross_strength, candidate = candidate,
       candidate_risk = feasible_risk, block_upper = block_upper,
       projector_upper = projector_upper, global_upper = global_upper)
}
