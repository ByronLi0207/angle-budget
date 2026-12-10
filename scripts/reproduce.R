# All observations, test covariates, and noise here are generated from Gaussian
# distributions. There are no input downloads or third-party data.
output_dir <- commandArgs(trailingOnly = TRUE)
if (length(output_dir) != 1L || !dir.exists(output_dir)) {
  stop("Supply an existing output directory. Run make reproduce to create it.", call. = FALSE)
}
source("R/angle-budget.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

seed <- 20261202L
n <- 48L
k <- 2L
widths <- 20L:100L
default_floor <- 0.002
default_degrees <- 5
demo_cap <- 24
repetitions <- 100L
random_draws <- 256L
monte_carlo_reps <- 50000L
fixture_floors <- c(default_floor, 0.02, 0.1, 0.8, 1)
floors <- sort(c(fixture_floors, 0.95))
check_degrees <- c(0, 5, 17, 45, 90)

set.seed(seed)
training <- matrix(rnorm(n * max(widths)), n)
reference_designs <- lapply(widths, function(p) {
  design_spectrum(training[, seq_len(p), drop = FALSE])
})
names(reference_designs) <- widths

# Preserve the pilot's RNG order through the paired checks, conditional Monte
# Carlo experiment, and independent n=48 designs.
paired_checks <- list()
monte_carlo <- list()
fit_abs_errors <- numeric()
for (p in c(33L, n, 72L)) {
  x <- training[, seq_len(p), drop = FALSE]
  design <- reference_designs[[as.character(p)]]
  regime <- if (p < n) "underparameterized" else if (p == n) "square" else "overparameterized"
  terms <- risk_components(design, k, default_floor)
  gram_fit <- if (p < n) solve(crossprod(x), t(x)) else t(solve(tcrossprod(x), x))
  gram_covariance <- tcrossprod(gram_fit)
  svd_fit <- minimum_norm_operator(design)
  top <- design$v[, seq_len(k), drop = FALSE]
  complement <- design$v[, (k + 1L):design$rank, drop = FALSE]
  expected_eigenvalues <- c(rep(terms$high, k), rep(terms$low, p - k))

  for (degrees in check_degrees) {
    theta <- degrees * pi / 180
    basis <- paired_rotation(design, k, degrees)
    covariance <- stress_covariance(basis, terms$low, terms$high)
    exact <- angle_risk(terms, degrees)
    gram <- sum(covariance * gram_covariance)
    direct_risk <- prediction_noise_risk(design, covariance)
    observed_degrees <- max(principal_angles(top, basis))
    actual_eigenvalues <- eigen(covariance, symmetric = TRUE, only.values = TRUE)$values
    gram_relative <- abs(exact - gram) / exact
    direct_relative <- abs(exact - direct_risk) / exact
    eigen_absolute <- max(abs(actual_eigenvalues - expected_eigenvalues))
    trace_absolute <- abs(sum(diag(covariance)) - p)

    feasible_count <- 0L
    largest_random_angle <- 0
    maximum_random_risk <- 0
    for (draw in seq_len(24L)) {
      top_rotation <- qr.Q(qr(matrix(rnorm(k^2), ncol = k)))
      complement_rotation <- qr.Q(qr(matrix(rnorm(ncol(complement) * k), ncol = k)))
      angles <- runif(k, 0, theta)
      admissible <- sweep(top %*% top_rotation, 2L, cos(angles), `*`) +
        sweep(complement %*% complement_rotation, 2L, sin(angles), `*`)
      measured <- max(principal_angles(top, admissible))
      random_risk <- sum(stress_covariance(admissible, terms$low, terms$high) * gram_covariance)
      stopifnot(
        measured <= degrees + 1e-10,
        random_risk >= terms$aligned * (1 - 1e-8),
        random_risk <= exact * (1 + 1e-8)
      )
      feasible_count <- feasible_count + 1L
      largest_random_angle <- max(largest_random_angle, measured)
      maximum_random_risk <- max(maximum_random_risk, random_risk)
    }

    stopifnot(gram_relative < 1e-8, direct_relative < 1e-12, eigen_absolute < 1e-10,
              trace_absolute < 1e-10, abs(observed_degrees - degrees) < 1e-10)
    paired_checks[[length(paired_checks) + 1L]] <- data.frame(
      n, p, regime, degrees, exact, gram, direct_risk, gram_relative, direct_relative,
      eigen_absolute, trace_absolute, observed_degrees, feasible_count,
      largest_random_angle, maximum_random_risk
    )
  }

  # Independent pairs of training labels and test covariates, conditional on X.
  for (degrees in c(0, 5, 30)) {
    basis <- paired_rotation(design, k, degrees)
    training_noise <- matrix(rnorm(n * monte_carlo_reps), nrow = n)
    coefficients <- gram_fit %*% training_noise
    low_draws <- matrix(rnorm(p * monte_carlo_reps, sd = sqrt(terms$low)), nrow = p)
    excess_draws <- matrix(
      rnorm(k * monte_carlo_reps, sd = sqrt(terms$high - terms$low)), nrow = k
    )
    test_x <- low_draws + basis %*% excess_draws
    if (p >= n) {
      test_y <- matrix(rnorm(n * 4L), nrow = n)
      fit_error <- max(abs(x %*% (gram_fit %*% test_y) - test_y),
                       abs(x %*% (svd_fit %*% test_y) - test_y))
      stopifnot(fit_error < 1e-7)
      fit_abs_errors <- c(fit_abs_errors, fit_error)
    } else {
      test_y <- training_noise[, seq_len(4L), drop = FALSE]
      residual <- x %*% (svd_fit %*% test_y) - test_y
      stopifnot(max(abs(crossprod(x, residual))) < 1e-10)
    }
    squared_prediction <- colSums(test_x * coefficients)^2
    exact <- angle_risk(terms, degrees)
    simulation <- mean(squared_prediction)
    mcse <- sd(squared_prediction) / sqrt(monte_carlo_reps)
    error <- simulation - exact
    standardized <- error / mcse
    stopifnot(abs(standardized) < 4.8)
    monte_carlo[[length(monte_carlo) + 1L]] <- data.frame(
      n, p, regime, degrees, reps = monte_carlo_reps, exact, simulation, error,
      mcse, standardized
    )
  }
}
paired_checks <- do.call(rbind, paired_checks)
monte_carlo <- do.call(rbind, monte_carlo)

# Invert the binomial count below a population quantile. Angle intervals
# use the known [0, 90] support when a rank falls outside the sample.
order_interval <- function(draws, prob, bounds = c(-Inf, Inf), alpha = 0.05) {
  size <- length(draws)
  if (!size) return(c(NA_real_, NA_real_))
  ranks <- qbinom(c(alpha / 2, 1 - alpha / 2), size, prob) + c(0L, 1L)
  sorted <- c(bounds[1L], sort(draws), bounds[2L])
  stopifnot(diff(pbinom(ranks - 1L, size, prob)) >= 1 - alpha - 1e-12)
  sorted[ranks + 1L]
}

high_levels <- function(size) (size - (size - k) * floors) / k

repeated_design_angles <- function(size) {
  normalized_high <- high_levels(size)
  common_high <- high_levels(n)
  evaluate <- function(design, high) {
    vapply(seq_along(floors), function(i) {
      terms <- risk_components(design, k, floors[i], high[i])
      crossing_angle(terms, 2 * terms$aligned)
    }, numeric(1L))
  }
  results <- replicate(repetitions, {
    design <- design_spectrum(matrix(rnorm(size^2), size))
    terms <- risk_components(design, k, default_floor)
    at_five <- angle_risk(terms, default_degrees)
    c(evaluate(design, normalized_high), evaluate(design, common_high),
      aligned = terms$aligned, risk_5 = at_five, multiplier_5 = at_five / terms$aligned,
      condition = max(design$singular_values) / min(design$singular_values))
  })
  rows <- seq_along(floors)
  list(normalized = results[rows, , drop = FALSE],
       fixed = results[rows + length(floors), , drop = FALSE],
       square = as.data.frame(t(results[2 * length(floors) + seq_len(4L), , drop = FALSE])))
}

# Verify the historical pilot stream at its original point in the RNG sequence.
legacy_angles <- repeated_design_angles(n)$normalized[1L, ]
pilot_percentiles <- quantile(legacy_angles, c(0.1, 0.5, 0.9))
stopifnot(max(abs(pilot_percentiles - c(0.5369, 0.7620, 1.2776))) < 0.00005)

# The main comparison starts each size on a dedicated seed. Changes to
# earlier checks or simulation sizes cannot change these draws.
repeat_sizes <- c(32L, n, 96L)
repeat_seeds <- setNames(seed + repeat_sizes, repeat_sizes)
repeat_draws <- setNames(lapply(repeat_sizes, function(size) {
  set.seed(repeat_seeds[[as.character(size)]])
  repeated_design_angles(size)
}), repeat_sizes)
draws_32 <- repeat_draws[["32"]]
draws_48 <- repeat_draws[[as.character(n)]]
draws_96 <- repeat_draws[["96"]]
stopifnot(identical(draws_48$normalized, draws_48$fixed))

square_risk_draws <- do.call(rbind, lapply(repeat_sizes, function(size) {
  key <- as.character(size)
  data.frame(n = size, seed = unname(repeat_seeds[key]), draw = seq_len(repetitions),
             repeat_draws[[key]]$square)
}))
summarize_square_risk <- function(size) {
  sample <- square_risk_draws[square_risk_draws$n == size, ]
  measures <- c("aligned", "risk_5", "multiplier_5", "condition")
  do.call(rbind, lapply(measures, function(measure) {
    values <- sample[[measure]]
    do.call(rbind, lapply(c(0.1, 0.5, 0.9), function(prob) {
      interval <- order_interval(values, prob)
      data.frame(n = size, measure, probability = prob, designs = length(values),
                 estimate = unname(quantile(values, prob)),
                 ci_low = interval[1L], ci_high = interval[2L])
    }))
  }))
}
square_risk_quantiles <- do.call(rbind, lapply(repeat_sizes, summarize_square_risk))

summarize_repeated <- function(size, angles, high) {
  do.call(rbind, lapply(seq_along(floors), function(i) {
    low <- floors[i]
    available <- angles[i, !is.na(angles[i, ])]
    probs <- c(0.1, 0.5, 0.9)
    quantiles <- if (length(available)) quantile(available, probs) else rep(NA_real_, 3L)
    intervals <- vapply(probs, function(prob) order_interval(available, prob, c(0, 90)), numeric(2L))
    difference <- high[i] - low
    lower_bound <- if (difference > 0 && low <= difference) {
      asin(sqrt(low / difference)) * 180 / pi
    } else {
      NA_real_
    }
    stopifnot(all(available >= lower_bound - 1e-10))
    data.frame(
      n = size, low, high = high[i], designs = repetitions,
      reachable_90 = length(available), unreachable_90 = repetitions - length(available),
      unreachable_24 = sum(is.na(angles[i, ]) | angles[i, ] > demo_cap),
      p10_deg = quantiles[1L], median_deg = quantiles[2L], p90_deg = quantiles[3L],
      p10_lo_deg = intervals[1L, 1L], p10_hi_deg = intervals[2L, 1L],
      median_lo_deg = intervals[1L, 2L], median_hi_deg = intervals[2L, 2L],
      p90_lo_deg = intervals[1L, 3L], p90_hi_deg = intervals[2L, 3L],
      lower_bound_deg = lower_bound, row.names = NULL
    )
  }))
}
repeated <- rbind(
  summarize_repeated(32L, draws_32$normalized, high_levels(32L)),
  summarize_repeated(n, draws_48$normalized, high_levels(n)),
  summarize_repeated(96L, draws_96$normalized, high_levels(96L))
)
fixed <- rbind(
  summarize_repeated(32L, draws_32$fixed, high_levels(n)),
  summarize_repeated(n, draws_48$fixed, high_levels(n)),
  summarize_repeated(96L, draws_96$fixed, high_levels(n))
)
stopifnot(all(vapply(split(fixed$high, fixed$low), function(h) length(unique(h)) == 1L, logical(1L))))
record_repeated_draws <- function(size, angles) {
  do.call(rbind, lapply(seq_along(floors), function(i) {
    data.frame(n = size, low = floors[i], draw = seq_len(repetitions),
               doubling_deg = angles$normalized[i, ], fixed_spectrum_deg = angles$fixed[i, ])
  }))
}
repeated_draws <- rbind(record_repeated_draws(32L, draws_32), record_repeated_draws(n, draws_48),
                        record_repeated_draws(96L, draws_96))


# Rotate each strong direction through the full angle toward a frame from a
# Gaussian QR draw in the retained orthogonal complement. The complement's
# span has the rotation-invariant uniform measure on k-planes. At a common
# angle the top-block trace is fixed, so the quantiles of the complement trace
# transform exactly to risk quantiles at any test floor/angle in the browser.
set.seed(seed + 5L)
width_table <- do.call(rbind, lapply(reference_designs, function(design) {
  terms <- risk_components(design, k, default_floor)
  complement_weights <- tail(design$weights, design$rank - k)
  random_increments <- replicate(random_draws, {
    frame <- qr.Q(qr(matrix(rnorm(length(complement_weights) * k), ncol = k)))
    sum(complement_weights * rowSums(frame^2)) - terms$strong
  })
  stopifnot(all(random_increments >= -1e-12),
            all(random_increments <= terms$weak - terms$strong + 1e-12))
  increments <- unname(quantile(random_increments, c(0.5, 0.9)))
  rescale <- (terms$high - terms$low) * sin(default_degrees * pi / 180)^2
  random_risks <- terms$aligned + rescale * increments
  median_interval <- terms$aligned + rescale * order_interval(random_increments, 0.5)
  p90_interval <- terms$aligned + rescale * order_interval(random_increments, 0.9)
  data.frame(
    p = design$p, n, total = terms$total, strong = terms$strong, weak = terms$weak,
    condition = max(design$singular_values) / min(design$singular_values),
    aligned = terms$aligned, risk_5 = angle_risk(terms, default_degrees),
    isotropic = terms$isotropic, random_5_p50 = random_risks[1L],
    random_5_p90 = random_risks[2L],
    random_5_p50_lo = median_interval[1L], random_5_p50_hi = median_interval[2L],
    random_5_p90_lo = p90_interval[1L], random_5_p90_hi = p90_interval[2L],
    random_increment_p50 = increments[1L],
    random_increment_p90 = increments[2L]
  )
}))

at_square <- reference_designs[[as.character(n)]]
reference <- risk_components(at_square, k, default_floor)
doubling <- crossing_angle(reference, 2 * reference$aligned)
isotropic_crossing <- crossing_angle(reference, reference$isotropic)
stopifnot(
  abs(angle_risk(reference, doubling) - 2 * reference$aligned) < 1e-10,
  abs(angle_risk(reference, isotropic_crossing) - reference$isotropic) < 1e-10
)
focal_count <- sum(draws_48$normalized[1L, ] <= doubling, na.rm = TRUE)
focal_interval <- binom.test(focal_count, repetitions)$conf.int
focal_risk_count <- sum(draws_48$square$risk_5 <= angle_risk(reference, default_degrees))
focal_risk_interval <- binom.test(focal_risk_count, repetitions)$conf.int
focal <- data.frame(
  n, p = n, k, low = default_floor, high = reference$high, aligned = reference$aligned,
  risk_1 = angle_risk(reference, 1), risk_5 = angle_risk(reference, default_degrees),
  risk_90 = angle_risk(reference, 90), isotropic = reference$isotropic,
  doubling_deg = doubling, isotropic_deg = isotropic_crossing,
  multiplier_5 = angle_risk(reference, default_degrees) / reference$aligned,
  condition = max(at_square$singular_values) / min(at_square$singular_values),
  design_percentile = 100 * focal_count / repetitions,
  design_percentile_lo = 100 * focal_interval[1L], design_percentile_hi = 100 * focal_interval[2L],
  risk_5_percentile = 100 * focal_risk_count / repetitions,
  risk_5_percentile_lo = 100 * focal_risk_interval[1L],
  risk_5_percentile_hi = 100 * focal_risk_interval[2L]
)

fixture_settings <- expand.grid(
  p = c(33L, n, 72L), low = c(0, fixture_floors), degrees = c(0, 0.01, 1, 5, 15, 24, 90),
  max_degrees = c(0, demo_cap, 90), target_factor = c(1, 2, 10)
)
fixtures <- do.call(rbind, lapply(seq_len(nrow(fixture_settings)), function(i) {
  setting <- fixture_settings[i, ]
  terms <- risk_components(reference_designs[[as.character(setting$p)]], k, setting$low)
  target <- terms$aligned * setting$target_factor
  data.frame(
    setting, target, aligned = terms$aligned, risk = angle_risk(terms, setting$degrees),
    doubling_deg = crossing_angle(terms, 2 * terms$aligned, setting$max_degrees),
    target_deg = crossing_angle(terms, target, setting$max_degrees)
  )
}))

write_result <- function(table, name) {
  # Preserve double precision for the browser comparisons and cross-tool use.
  printable <- lapply(table, function(column) {
    if (is.numeric(column)) sprintf("%.17g", column) else column
  })
  write.csv(as.data.frame(printable), file.path(output_dir, name),
            row.names = FALSE, quote = FALSE)
}
write_result(width_table, "widths.csv")
write_result(focal, "focal.csv")
write_result(repeated, "repeated-designs.csv")
write_result(fixed, "repeated-fixed-spectrum.csv")
write_result(repeated_draws, "repeated-design-draws.csv")
write_result(square_risk_draws, "square-risk-draws.csv")
write_result(square_risk_quantiles, "square-risk-quantiles.csv")
write_result(paired_checks, "paired-checks.csv")
write_result(monte_carlo, "monte-carlo.csv")
write_result(fixtures, "browser-fixtures.csv")

checks <- c(
  maxGramRelative = max(paired_checks$gram_relative),
  maxDirectRelative = max(paired_checks$direct_relative),
  maxSpectrumAbsolute = max(paired_checks$eigen_absolute),
  maxFitAbsolute = max(fit_abs_errors),
  feasibleCount = sum(paired_checks$feasible_count),
  maxMonteCarloZ = max(abs(monte_carlo$standardized)),
  monteCarloReps = monte_carlo_reps, randomDraws = random_draws
)

json_number <- function(value) {
  if (is.na(value)) "null" else sprintf("%.17g", value)
}
json_object <- function(row) {
  fields <- paste0('"', names(row), '":', vapply(row, json_number, character(1L)))
  paste0("{", paste(fields, collapse = ","), "}")
}
json_array <- function(table) {
  rows <- vapply(seq_len(nrow(table)), function(i) json_object(table[i, ]), character(1L))
  paste0("[\n    ", paste(rows, collapse = ",\n    "), "\n  ]")
}
writeLines(c(
  "// Generated by scripts/reproduce.R.",
  "globalThis.AngleBudgetData = {",
  sprintf('  "n": %d, "k": %d, "defaultFloor": %s, "defaultDegrees": %s,',
          n, k, json_number(default_floor), json_number(default_degrees)),
  paste0('  "designs": ', json_array(width_table), ","),
  paste0('  "focal": ', json_object(focal), ","),
  paste0('  "repeated": ', json_array(repeated), ","),
  paste0('  "checks": ', json_object(checks)),
  "};"
), file.path(output_dir, "data.js"))

cat("Fixed-design excess prediction risk\n")
cat(sprintf("R %s | base packages | Gaussian seed %d\n", getRversion(), seed))
cat(sprintf("n=%d | widths=%d to %d | leading test rank=%d | eigenvalue floor=%g\n",
            n, min(widths), max(widths), k, default_floor))
cat(sprintf("At p=n: aligned %.8f | risk at 5 degrees %.8f | doubling angle %.8f degrees\n",
            focal$aligned, focal$risk_5, focal$doubling_deg))
cat(sprintf("At p=n: isotropic %.8f | isotropic crossing %.8f degrees | 5-degree multiplier %.8f\n",
            focal$isotropic, focal$isotropic_deg, focal$multiplier_5))
cat(sprintf("At p=n: test eigenvalues %.8f (x%d), %.8f (x%d) | design condition number %.8f\n",
            focal$high, k, focal$low, n - k, focal$condition))
cat(sprintf("At p=n: %.0f%% of %d independent designs have a doubling angle no greater\n",
            focal$design_percentile, repetitions))
cat(sprintf("Exact 95%% binomial interval for that share: %.2f%% to %.2f%%\n",
            focal$design_percentile_lo, focal$design_percentile_hi))
cat(sprintf("Maximum relative error against Gram solves: %.6g\n", checks[["maxGramRelative"]]))
cat(sprintf("Maximum relative error against direct factor trace: %.6g\n", checks[["maxDirectRelative"]]))
cat(sprintf("Maximum absolute deviation of test eigenvalues: %.6g\n", checks[["maxSpectrumAbsolute"]]))
cat(sprintf("Maximum interpolation residual: %.6g\n", checks[["maxFitAbsolute"]]))
cat(sprintf("%d random admissible subspaces inside exact envelopes\n", checks[["feasibleCount"]]))
cat(sprintf("All %d Monte Carlo scenarios (%d pairs each): maximum |error|/MCSE %.6g\n",
            nrow(monte_carlo), monte_carlo_reps, checks[["maxMonteCarloZ"]]))
cat(sprintf("Historical pilot angles (p10, median, p90): %s degrees\n",
            paste(sprintf("%.4f", pilot_percentiles), collapse = ", ")))
cat(sprintf("Dedicated repeated-design seeds (sizes 32, 48, 96): %s\n",
            paste(repeat_seeds, collapse = ", ")))
cat(sprintf("At p=n: %.0f%% of %d independent designs have worst-at-5-degree risk no greater\n",
            focal$risk_5_percentile, repetitions))
cat(sprintf("%d full-budget random weak frames per width | %d browser fixtures\n",
            random_draws, nrow(fixtures)))
cat("All R validation assertions passed.\n")
