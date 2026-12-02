# Generate independent target-domain examples and validate the local bound.
# Run from the repository root: Rscript --vanilla scripts/target-case.R
source("R/angle-budget.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

degrees_to_radians <- function(degrees) degrees * pi / 180
qtiles <- function(x) as.numeric(quantile(x, c(.1, .5, .9), type = 7))
trace_product <- function(a, b) sum(a * b)

p <- n <- 48L
k <- 2L
low <- 0.02
high <- (p - (p - k) * low) / k
calibration_size <- 2048L
bootstrap_reps <- 250L
holdout_reps <- 50000L
lambda <- 0.1
domain_angles <- c(stable = 0, shifted = 20)
target_vectors <- list()
eye <- diag(p)

# Declare both population covariances before drawing the source design.
# The low eigenvalues vary symmetrically about the nominal floor.
spectrum <- c(rep(high, k), low + seq(-0.001, 0.001, length.out = p - k))
for (scenario in names(domain_angles)) {
  theta <- degrees_to_radians(domain_angles[[scenario]])
  rotation <- eye
  rotation[c(1L, 3L), c(1L, 3L)] <- matrix(c(cos(theta), sin(theta),
                                           -sin(theta), cos(theta)), 2)
  rotation[c(2L, 4L), c(2L, 4L)] <- rotation[c(1L, 3L), c(1L, 3L)]
  target_vectors[[scenario]] <- rotation
}
stopifnot(abs(sum(spectrum) - p) < 1e-12)

set.seed(20261203)
x <- sweep(matrix(rnorm(n * p), n, p), 2L, c(80, 80, rep(1, p - k)), "*")
design <- design_spectrum(x)
stopifnot(design$rank == p)
strong_basis <- design$v[, seq_len(k), drop = FALSE]
terms <- risk_components(design, k, low)
fitter <- function(weights) sweep(design$v, 2L, weights, "*") %*% t(design$u)
minimum <- minimum_norm_operator(design)
ridge <- fitter(design$singular_values / (design$singular_values^2 + lambda))
m <- tcrossprod(minimum)
m_ridge <- tcrossprod(ridge)
risk_cap <- 2 * angle_risk(terms, 0)
budget <- crossing_angle(terms, risk_cap)
stopifnot(is.finite(budget))

largest_angle <- function(reference, candidate) max(principal_angles(reference, candidate))

rotate <- function(basis, values, sample_size) {
  z <- matrix(rnorm(nrow(basis) * sample_size), nrow(basis))
  basis %*% (sqrt(values) * z)
}

summarize_target <- function(scenario, seed) {
  set.seed(seed)
  population_basis <- target_vectors[[scenario]]
  covariance <- tcrossprod(sweep(population_basis, 2L, sqrt(spectrum), "*"))
  top <- population_basis[, seq_len(k), drop = FALSE]
  model_covariance <- low * eye + (high - low) * tcrossprod(top)
  epsilon <- max(abs(spectrum - c(rep(high, k), rep(low, p - k))))
  ideal <- trace_product(model_covariance, m)
  residual_allowance <- epsilon * sum(diag(m))
  population_angle <- largest_angle(strong_basis, top)
  adjusted_risk <- angle_risk(terms, population_angle) + residual_allowance
  stopifnot(abs(trace_product(covariance, m) - ideal) <= residual_allowance + 1e-12)
  stopifnot(trace_product(covariance, m) <= adjusted_risk + 1e-12)

  calibration <- t(rotate(population_basis, spectrum, calibration_size))
  eig <- eigen(cov(calibration), symmetric = TRUE)
  estimated_basis <- eig$vectors[, seq_len(k), drop = FALSE]
  estimated_angle <- largest_angle(strong_basis, estimated_basis)
  bootstrap <- replicate(bootstrap_reps, {
    indices <- sample.int(calibration_size, replace = TRUE)
    v <- eigen(cov(calibration[indices, , drop = FALSE]), symmetric = TRUE)$vectors
    largest_angle(strong_basis, v[, seq_len(k), drop = FALSE])
  })
  angle_quantiles <- qtiles(bootstrap)
  fitted_low <- mean(eig$values[-seq_len(k)])
  fitted_high <- mean(eig$values[seq_len(k)])
  fitted_residual <- eig$values - rep(c(fitted_high, fitted_low), c(k, p - k))

  # Independent training label noise and independent target features in each pair.
  # Estimators share each pair to estimate the risk difference precisely.
  target_x <- rotate(population_basis, spectrum, holdout_reps)
  noise <- matrix(rnorm(n * holdout_reps), n)
  loss_min <- colSums(target_x * (minimum %*% noise))^2
  loss_ridge <- colSums(target_x * (ridge %*% noise))^2
  loss_diff <- loss_min - loss_ridge
  mcse <- function(loss) sd(loss) / sqrt(length(loss))

  exact_min <- trace_product(covariance, m)
  exact_ridge <- trace_product(covariance, m_ridge)
  errors <- c(abs(mean(loss_min) - exact_min) / mcse(loss_min),
              abs(mean(loss_ridge) - exact_ridge) / mcse(loss_ridge),
              abs(mean(loss_diff) - (exact_min - exact_ridge)) / mcse(loss_diff))
  stopifnot(all(errors < 4.8))
  exceeds <- angle_quantiles[3L] > budget
  confirm <- mean(loss_min) - 1.96 * mcse(loss_min) > risk_cap &&
    mean(loss_ridge) + 1.96 * mcse(loss_ridge) < risk_cap &&
    mean(loss_diff) - 1.96 * mcse(loss_diff) > 0
  screen <- if (!exceeds) "within nominal budget" else "compare on holdout"
  decision <- if (!exceeds) "keep minimum norm" else if (confirm) "select ridge" else "inconclusive"
  stats <- data.frame(
    scenario, seed, n, p, k, source_leading_sd = 80, low, high,
    target_rotation_deg = domain_angles[[scenario]],
    population_angle_deg = population_angle,
    estimated_angle_deg = estimated_angle,
    bootstrap_p10_deg = angle_quantiles[1L], bootstrap_median_deg = angle_quantiles[2L],
    bootstrap_p90_deg = angle_quantiles[3L], calibration_size, bootstrap_reps,
    nominal_cap = risk_cap, angular_budget_deg = budget,
    model_envelope_at_estimate = angle_risk(terms, estimated_angle),
    ridge_lambda = lambda, holdout_reps, minimum_exact = exact_min,
    minimum_mc = mean(loss_min), minimum_mcse = mcse(loss_min),
    ridge_exact = exact_ridge, ridge_mc = mean(loss_ridge), ridge_mcse = mcse(loss_ridge),
    paired_difference = mean(loss_diff), paired_mcse = mcse(loss_diff),
    two_level_population_residual_op = epsilon,
    model_residual_risk_allowance = residual_allowance,
    oracle_envelope_with_residual_allowance = adjusted_risk,
    calibrated_low = fitted_low, calibrated_high = fitted_high,
    calibration_spectral_residual_op = max(abs(fitted_residual)),
    two_level_population_risk = ideal, screen, decision
  )
  list(stats = stats, reference = estimated_basis,
       complement = eig$vectors[, -seq_len(k), drop = FALSE])
}

stable <- summarize_target("stable", 20261204)
shifted <- summarize_target("shifted", 20261205)
decisions <- rbind(stable$stats, shifted$stats)

# A non-invariant reference: top eigenspace estimated on the shifted calibration set.
set.seed(20261206)
b <- shifted$reference
c <- shifted$complement
cross_block <- crossprod(c, m %*% b)
polar <- svd(cross_block)
q <- polar$u %*% t(polar$v)
gradient_norm <- sum(polar$d)
spread <- max(design$weights) - min(design$weights)
delta <- high - low
slope <- 2 * delta * gradient_norm
base <- trace_product(low * eye + delta * tcrossprod(b), m)
local_checks <- lapply(c(0, 0.002, 0.02, 0.2, 2, 10, 30, 60, 90), function(degrees) {
  theta <- degrees_to_radians(degrees)
  alpha <- min(theta, pi / 4)
  candidate <- b * cos(alpha) + (c %*% q) * sin(alpha)
  candidate_risk <- trace_product(low * eye + delta * tcrossprod(candidate), m)
  candidate_delta <- delta * (sin(2 * alpha) * gradient_norm +
    sin(alpha)^2 * (sum((c %*% q) * (m %*% (c %*% q))) - sum(b * (m %*% b))))
  allowance <- delta * k * spread
  upper <- base + delta * sin(2 * alpha) * gradient_norm + allowance * sin(theta)^2
  stopifnot(abs((candidate_risk - base) - candidate_delta) < 1e-9)
  stopifnot(abs(largest_angle(b, candidate) - alpha * 180 / pi) < 2e-6)
  stopifnot(candidate_risk <= upper + 1e-9)
  samples <- replicate(128, {
    top_rotation <- qr.Q(qr(matrix(rnorm(k^2), k, k)))
    bottom_rotation <- qr.Q(qr(matrix(rnorm((p - k) * k), p - k, k)))
    angles <- runif(k, 0, theta)
    v <- sweep(b %*% top_rotation, 2L, cos(angles), "*") +
      sweep(c %*% bottom_rotation, 2L, sin(angles), "*")
    risk <- trace_product(low * eye + delta * tcrossprod(v), m)
    stopifnot(largest_angle(b, v) <= degrees + 2e-6, risk <= upper + 1e-9)
    risk
  })
  data.frame(degrees, base, upper, candidate_risk,
    largest_sampled_risk = max(samples), draws = length(samples),
    predicted_derivative_per_radian = slope,
    candidate_secant_per_radian = if (theta > 0) candidate_delta / theta else NA_real_,
    candidate_gap = upper - candidate_risk)
})
local_checks <- do.call(rbind, local_checks)
stopifnot(abs(local_checks$candidate_secant_per_radian[2L] / slope - 1) < 0.001)
write.csv(decisions, "validation/target-case.csv", row.names = FALSE)
write.csv(local_checks, "validation/off-axis.csv", row.names = FALSE)

for (i in seq_len(nrow(decisions))) {
  s <- decisions[i, ]
  cat(sprintf(paste0("%s: angle %.2f deg (bootstrap p10-p90 %.2f-%.2f), budget %.2f deg; ",
                     "cap %.3f; held-out minimum norm %.3f +/- %.3f SE, ridge %.3f +/- %.3f SE; %s\n"),
    s$scenario, s$estimated_angle_deg, s$bootstrap_p10_deg, s$bootstrap_p90_deg,
    s$angular_budget_deg, s$nominal_cap, s$minimum_mc, s$minimum_mcse, s$ridge_mc,
    s$ridge_mcse, s$decision))
}
cat(sprintf("Off-axis derivative %.6f per radian; %d admissible random rotations checked.\n",
            slope, sum(local_checks$draws)))
