# Generate independent target-domain examples and validate the local bound.
# Run from the repository root: Rscript --vanilla scripts/target-case.R
source("R/angle-budget.R")
source("R/target-screen.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

degrees_to_radians <- function(degrees) degrees * pi / 180
qtiles <- function(x) as.numeric(quantile(x, c(.1, .5, .9), type = 7))
trace_product <- function(a, b) sum(a * b)

p <- n <- 48L
k <- 2L
low <- 0.02
high <- (p - (p - k) * low) / k
calibration_size <- 2048L
certificate_size <- 4096L
angle_alpha <- .025
holdout_alpha <- .025
residual_limit <- 0.001
bootstrap_reps <- 250L
holdout_reps <- 50000L
lambda <- 0.1
weak_signal_norm <- 40
domain_angles <- c(stable = 0, shifted = 20)
target_vectors <- list()
eye <- diag(p)

# Declare both population covariances before drawing the source design.
# The low eigenvalues vary symmetrically about the nominal floor.
spectrum <- c(rep(high, k), low + seq(-residual_limit, residual_limit, length.out = p - k))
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
source_complement <- design$v[, -seq_len(k), drop = FALSE]
terms <- risk_components(design, k, low)
fitter <- function(weights) sweep(design$v, 2L, weights, "*") %*% t(design$u)
minimum <- minimum_norm_operator(design)
ridge <- fitter(design$singular_values / (design$singular_values^2 + lambda))
m <- tcrossprod(minimum)
m_ridge <- tcrossprod(ridge)
# The fixed nonzero signal depends only on the source design.
beta <- weak_signal_norm * design$v[, p]
bias_min <- drop(minimum %*% (x %*% beta)) - beta
bias_ridge <- drop(ridge %*% (x %*% beta)) - beta
risk_cap <- 2 * angle_risk(terms, 0)
budget <- crossing_angle(terms, risk_cap)
corrected_budget <- target_angle_budget(terms, risk_cap, residual_limit)
stopifnot(is.finite(budget), is.finite(corrected_budget), corrected_budget < budget)

largest_angle <- function(reference, candidate) max(principal_angles(reference, candidate))
mcse <- function(loss) sd(loss) / sqrt(length(loss))
calibration_certificates <- function(features) {
  draws <- nrow(features)
  projected <- features %*% source_complement
  moment <- crossprod(projected / sqrt(draws))
  angles <- c(
    gaussian_singular_value = gaussian_angle_upper(
      moment, draws, low, high, residual_limit, angle_alpha, bound = "singular-value"),
    gaussian_chi_square = gaussian_angle_upper(
      moment, draws, low, high, residual_limit, angle_alpha)
  )
  risks <- vapply(angles, function(a) target_risk_upper(terms, a, residual_limit), numeric(1L))
  prediction_features <- project_target_features(features, minimum)
  risks <- c(risks,
             direct_bonferroni = projected_gaussian_risk_upper(
               prediction_features, angle_alpha, "bonferroni"),
             direct_weighted_chi_square = projected_gaussian_risk_upper(
               prediction_features, angle_alpha, "weighted-chi-square"))
  list(angles = angles, risks = risks)
}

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
  stopifnot(epsilon <= residual_limit + 1e-15)
  residual_allowance <- residual_limit * sum(diag(m))
  population_angle <- largest_angle(strong_basis, top)
  adjusted_risk <- target_risk_upper(terms, population_angle, residual_limit)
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
  error_min <- colSums(target_x * (minimum %*% noise))
  error_ridge <- colSums(target_x * (ridge %*% noise))
  loss_min <- error_min^2
  loss_ridge <- error_ridge^2
  loss_diff <- loss_min - loss_ridge

  # Augment calibration after preserving the initial examples' descriptive and holdout draws.
  extra <- t(rotate(population_basis, spectrum, certificate_size - calibration_size))
  certificate_samples <- rbind(calibration, extra)
  certificates <- calibration_certificates(certificate_samples)
  certificate <- gaussian_target_screen(certificate_samples, design, k, low,
                                        residual_limit, risk_cap, known_zero_mean = TRUE,
                                        high = high, alpha = angle_alpha)
  upper_angle <- certificate$upper_angle
  upper_risk <- certificate$upper_risk
  stopifnot(isTRUE(all.equal(upper_risk, unname(certificates$risks["gaussian_chi_square"]))))
  min_interval <- gaussian_risk_interval(t(target_x), minimum, holdout_alpha / 2)
  ridge_interval <- gaussian_risk_interval(t(target_x), ridge, holdout_alpha / 2)

  exact_min <- trace_product(covariance, m)
  exact_ridge <- trace_product(covariance, m_ridge)
  errors <- c(abs(mean(loss_min) - exact_min) / mcse(loss_min),
              abs(mean(loss_ridge) - exact_ridge) / mcse(loss_ridge),
              abs(mean(loss_diff) - (exact_min - exact_ridge)) / mcse(loss_diff))
  stopifnot(all(errors < 4.8))
  cleared <- certificate$clear
  ridge_confirmed <- min_interval["lower"] > risk_cap && ridge_interval["upper"] <= risk_cap
  min_confirmed <- min_interval["upper"] <= risk_cap
  screen <- if (cleared) "certified within cap" else "compare on holdout"
  decision <- if (cleared || min_confirmed) "keep minimum norm" else if (ridge_confirmed) {
    "select ridge"
  } else {
    "inconclusive"
  }
  stats <- data.frame(
    scenario, seed, n, p, k, source_leading_sd = 80, low, high,
    target_rotation_deg = domain_angles[[scenario]],
    population_angle_deg = population_angle,
    estimated_angle_deg = estimated_angle,
    bootstrap_p10_deg = angle_quantiles[1L], bootstrap_median_deg = angle_quantiles[2L],
    bootstrap_p90_deg = angle_quantiles[3L], calibration_size, bootstrap_reps,
    nominal_cap = risk_cap, angular_budget_deg = budget, corrected_budget_deg = corrected_budget,
    model_envelope_at_estimate = angle_risk(terms, estimated_angle),
    certificate_size, angle_alpha, holdout_alpha,
    gaussian_angle_upper_deg = upper_angle,
    gaussian_envelope_upper = upper_risk,
    singular_angle_upper_deg = unname(certificates$angles["gaussian_singular_value"]),
    singular_envelope_upper = unname(certificates$risks["gaussian_singular_value"]),
    direct_bonferroni_upper = unname(certificates$risks["direct_bonferroni"]),
    direct_weighted_chi_square_upper = unname(certificates$risks["direct_weighted_chi_square"]),
    assumed_residual_op = residual_limit,
    ridge_lambda = lambda, holdout_reps, minimum_exact = exact_min,
    minimum_mc = mean(loss_min), minimum_mcse = mcse(loss_min),
    minimum_holdout_lower = unname(min_interval["lower"]),
    minimum_holdout_upper = unname(min_interval["upper"]),
    ridge_exact = exact_ridge, ridge_mc = mean(loss_ridge), ridge_mcse = mcse(loss_ridge),
    ridge_holdout_lower = unname(ridge_interval["lower"]),
    ridge_holdout_upper = unname(ridge_interval["upper"]),
    paired_difference = mean(loss_diff), paired_mcse = mcse(loss_diff),
    two_level_population_residual_op = epsilon,
    model_residual_risk_allowance = residual_allowance,
    oracle_envelope_with_residual_allowance = adjusted_risk,
    calibrated_low = fitted_low, calibrated_high = fitted_high,
    calibration_spectral_residual_op = max(abs(fitted_residual)),
    two_level_population_risk = ideal, screen, decision
  )
  fit_min <- linear_fit_risk_parts(minimum, x, beta, covariance)
  fit_ridge <- linear_fit_risk_parts(ridge, x, beta, covariance)
  total_min <- (error_min + drop(crossprod(bias_min, target_x)))^2
  total_ridge <- (error_ridge + drop(crossprod(bias_ridge, target_x)))^2
  total_difference <- total_min - total_ridge
  exact_difference <- unname(fit_min["total"] - fit_ridge["total"])
  stopifnot(abs(mean(total_difference) - exact_difference) < 4.8 * mcse(total_difference))
  signal <- data.frame(scenario, signal = "weakest training direction", signal_norm = weak_signal_norm,
    minimum_bias = unname(fit_min["bias"]), minimum_variance = unname(fit_min["variance"]),
    minimum_exact = unname(fit_min["total"]), minimum_mc = mean(total_min),
    minimum_mcse = mcse(total_min),
    ridge_bias = unname(fit_ridge["bias"]), ridge_variance = unname(fit_ridge["variance"]),
    ridge_exact = unname(fit_ridge["total"]), ridge_mc = mean(total_ridge),
    ridge_mcse = mcse(total_ridge), paired_exact_difference = exact_difference,
    paired_mc_difference = mean(total_difference), paired_mcse = mcse(total_difference),
    ridge_lambda = lambda, holdout_reps)
  list(stats = stats, signal = signal, reference = estimated_basis,
       complement = eig$vectors[, -seq_len(k), drop = FALSE])
}

stable <- summarize_target("stable", 20261204)
shifted <- summarize_target("shifted", 20261205)
decisions <- rbind(stable$stats, shifted$stats)
signals <- rbind(stable$signal, shifted$signal)
stopifnot(all(signals$minimum_bias < 1e-20),
          all(signals$ridge_variance < signals$minimum_variance),
          all(signals$ridge_exact > signals$minimum_exact))

# Conditional stress configurations around the boundary. Their population
# orientations are chosen using X, unlike the two independent examples.
near_boundary <- function(degrees, repetitions) {
  theta <- degrees_to_radians(degrees)
  weak_basis <- design$v[, p + 1L - seq_len(k), drop = FALSE]
  basis <- sweep(strong_basis, 2L, cos(theta), "*") +
    sweep(weak_basis, 2L, sin(theta), "*")
  complementary <- qr.Q(qr(basis), complete = TRUE)[, -seq_len(k), drop = FALSE]
  axes <- complementary %*% eigen(crossprod(complementary, m %*% complementary),
                                   symmetric = TRUE)$vectors
  perturbations <- rep(c(residual_limit, -residual_limit), each = (p - k) / 2)
  population_basis <- cbind(basis, axes)
  population_values <- c(rep(high, k), low + perturbations)
  covariance <- tcrossprod(sweep(population_basis, 2L, sqrt(population_values), "*"))
  true_risk <- trace_product(covariance, m)
  true_angle <- largest_angle(strong_basis, basis)

  # Each method receives the same raw rows. The two direct trace methods
  # project those rows on the fixed prediction map before any squaring.
  assessments <- lapply(seq_len(repetitions), function(i) {
    features <- t(rotate(population_basis, population_values, certificate_size))
    sample_moment <- crossprod(features) / certificate_size
    v <- eigen(sample_moment, symmetric = TRUE)$vectors[, seq_len(k), drop = FALSE]
    estimate <- largest_angle(strong_basis, v)
    certificates <- calibration_certificates(features)
    list(angles = c(nominal_plugin = estimate, adjusted_plugin = estimate,
                    certificates$angles, direct_bonferroni = NA_real_,
                    direct_weighted_chi_square = NA_real_),
         risks = c(nominal_plugin = angle_risk(terms, estimate),
                   adjusted_plugin = target_risk_upper(terms, estimate, residual_limit),
                   certificates$risks))
  })
  risk_uppers <- do.call(cbind, lapply(assessments, "[[", "risks"))
  angle_uppers <- do.call(cbind, lapply(assessments, "[[", "angles"))
  methods <- rownames(risk_uppers)
  stopifnot(identical(methods, rownames(angle_uppers)))
  counts <- rowSums(risk_uppers <= risk_cap)
  interval <- function(events) unname(binom.test(events, repetitions)$conf.int)
  clear_ci <- t(vapply(counts, interval, numeric(2L)))
  false_counts <- if (true_risk > risk_cap) counts else rep(NA_integer_, length(counts))
  data.frame(angle_deg = max(degrees), angle_1_deg = degrees[1L], angle_2_deg = degrees[2L],
    cap = risk_cap, nominal_budget_deg = budget,
    corrected_budget_deg = corrected_budget, true_risk,
    nominal_population_envelope = angle_risk(terms, true_angle),
    corrected_population_envelope = target_risk_upper(terms, true_angle, residual_limit),
    assumed_residual_op = residual_limit, repetitions, certificate_size, angle_alpha,
    method = methods, clear_count = unname(counts), clear_rate = unname(counts) / repetitions,
    clear_mcse = sqrt(unname(counts) / repetitions * (1 - unname(counts) / repetitions) / repetitions),
    clear_ci_lower = clear_ci[, 1L], clear_ci_upper = clear_ci[, 2L],
    false_clear_count = unname(false_counts),
    angle_undercoverage_count = unname(rowSums(angle_uppers < true_angle)),
    risk_undercoverage_count = unname(rowSums(risk_uppers < true_risk)))
}
set.seed(20261207)
equal_angles <- lapply(budget + c(-0.55, -0.08, -0.05, -0.035, -0.01, 0.01),
                       rep, times = k)
unequal_angles <- list(c(1, 0.5) * (budget + 0.025), c(0.5, 1) * (budget + 0.18))
boundary_settings <- c(equal_angles, unequal_angles)
boundary <- do.call(rbind, lapply(boundary_settings, near_boundary, repetitions = 400L))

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
  projector_upper <- base + allowance * sin(theta)
  global_upper <- low * sum(diag(m)) + delta * sum(tail(design$weights, k))
  best_upper <- min(upper, projector_upper, global_upper)
  stopifnot(abs((candidate_risk - base) - candidate_delta) < 1e-9)
  stopifnot(abs(largest_angle(b, candidate) - alpha * 180 / pi) < 2e-6)
  stopifnot(candidate_risk <= best_upper + 1e-9)
  samples <- replicate(128, {
    top_rotation <- qr.Q(qr(matrix(rnorm(k^2), k, k)))
    bottom_rotation <- qr.Q(qr(matrix(rnorm((p - k) * k), p - k, k)))
    angles <- runif(k, 0, theta)
    v <- sweep(b %*% top_rotation, 2L, cos(angles), "*") +
      sweep(c %*% bottom_rotation, 2L, sin(angles), "*")
    risk <- trace_product(low * eye + delta * tcrossprod(v), m)
    stopifnot(largest_angle(b, v) <= degrees + 2e-6, risk <= best_upper + 1e-9)
    risk
  })
  data.frame(degrees, base, upper, projector_upper, global_upper, best_upper, candidate_risk,
    largest_sampled_risk = max(samples), draws = length(samples),
    predicted_derivative_per_radian = slope,
    candidate_secant_per_radian = if (theta > 0) candidate_delta / theta else NA_real_,
    candidate_gap = upper - candidate_risk)
})
local_checks <- do.call(rbind, local_checks)
stopifnot(abs(local_checks$candidate_secant_per_radian[2L] / slope - 1) < 0.001)
write.csv(decisions, "validation/target-case.csv", row.names = FALSE)
write.csv(local_checks, "validation/off-axis.csv", row.names = FALSE)
write.csv(boundary, "validation/target-boundary.csv", row.names = FALSE)
write.csv(signals, "validation/target-signal.csv", row.names = FALSE)

for (i in seq_len(nrow(decisions))) {
  s <- decisions[i, ]
  cat(sprintf(paste0("%s: angle %.2f deg, certified upper angle %.2f deg, corrected budget %.2f deg, ",
                     "upper risk %.3f against cap %.3f; held-out minimum norm %.3f +/- %.3f SE, ",
                     "ridge %.3f +/- %.3f SE; %s\n"),
    s$scenario, s$estimated_angle_deg, s$gaussian_angle_upper_deg, s$corrected_budget_deg,
    s$gaussian_envelope_upper, s$nominal_cap, s$minimum_mc, s$minimum_mcse, s$ridge_mc,
    s$ridge_mcse, s$decision))
}
cat(sprintf("Off-axis derivative %.6f per radian; %d admissible random rotations checked.\n",
            slope, sum(local_checks$draws)))
cat(sprintf("Near-cap reruns: %d configurations, %d draws per configuration and the same %.3f calibration error budget.\n",
            length(boundary_settings), boundary$repetitions[1L], angle_alpha))
print(boundary[, c("angle_deg", "true_risk", "method", "clear_count", "risk_undercoverage_count")],
      row.names = FALSE, digits = 5)
cat(sprintf("With a weak-direction signal, stable risks are %.3f (minimum norm) and %.3f (ridge).\n",
            stable$signal$minimum_exact, stable$signal$ridge_exact))
