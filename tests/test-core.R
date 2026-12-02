source("R/angle-budget.R")

test_count <- 0L
test <- function(label, run) {
  run()
  test_count <<- test_count + 1L
  cat("PASS ", label, "\n", sep = "")
}
assert_close <- function(actual, expected, tolerance = 1e-12) {
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance)))
}
expect_error <- function(operation, message) {
  error <- tryCatch(operation(), error = identity)
  stopifnot(inherits(error, "error"), grepl(message, conditionMessage(error), fixed = TRUE))
}

example <- diag(c(5, 4, 2, 1))
design <- design_spectrum(example)
terms <- risk_components(design, k = 2, low = 0.2)
top <- paired_rotation(design, 2, 0)

test("known diagonal design matches its analytic risk", function() {
  assert_close(design$weights, c(1 / 25, 1 / 16, 1 / 4, 1))
  assert_close(terms$high, 1.8)
  assert_close(terms$aligned, 0.2 * 1.3525 + 1.6 * 0.1025)
  assert_close(terms$gain, 1.6 * (1.25 - 0.1025))
  assert_close(terms$isotropic, sum(design$weights))
})

test("paired rotations attain the envelope and preserve the test spectrum", function() {
  for (degrees in c(0, 1e-8, 20, 47, 89.999999, 90)) {
    tilted <- paired_rotation(design, 2, degrees)
    covariance <- stress_covariance(tilted, terms$low, terms$high)
    assert_close(principal_angles(top, tilted), rep(degrees, 2))
    assert_close(diag(crossprod(tilted)), c(1, 1))
    assert_close(eigen(covariance, symmetric = TRUE, only.values = TRUE)$values,
                 c(1.8, 1.8, 0.2, 0.2))
    assert_close(prediction_noise_risk(design, covariance), angle_risk(terms, degrees))
  }
})

test("unequal principal angles are recovered in ascending order", function() {
  base <- diag(4)[, 1:2]
  rest <- diag(4)[, 3:4]
  angles <- c(2e-9, 89.999999) * pi / 180
  rotated <- sweep(base, 2, cos(angles), `*`) + sweep(rest, 2, sin(angles), `*`)
  co_rotation <- matrix(c(cos(0.2), sin(0.2), -sin(0.2), cos(0.2)), 2)
  measured <- principal_angles(base, rotated %*% co_rotation)
  stopifnot(abs(measured[1L] - 2e-9) < 1e-14)
  assert_close(measured, angles * 180 / pi)
})

test("inverse handles the baseline, interior, cap endpoint, and unreachable targets", function() {
  stopifnot(crossing_angle(terms, 0) == 0,
            crossing_angle(terms, terms$aligned, max_degrees = 0) == 0,
            is.na(crossing_angle(terms, 2 * terms$aligned, max_degrees = 0)))
  for (degrees in c(0.001, 0.5, 5, 24, 67)) {
    target <- angle_risk(terms, degrees)
    assert_close(crossing_angle(terms, target), degrees, tolerance = 1e-7)
    stopifnot(crossing_angle(terms, target, max_degrees = degrees) == degrees)
    stopifnot(is.na(crossing_angle(terms, target * (1 + 4 * .Machine$double.eps),
                                  max_degrees = degrees)))
  }
  stopifnot(crossing_angle(terms, angle_risk(terms, 90)) == 90,
            is.na(crossing_angle(terms, angle_risk(terms, 90) + 1)))
})

test("zero gain covers a flat test spectrum, a tied training spectrum, and zero noise", function() {
  const_cases <- list(
    risk_components(design, 2, 1),
    risk_components(design_spectrum(diag(4)), 2, 0.2),
    risk_components(design_spectrum(example, noise_variance = 0), 2, 0.2)
  )
  for (constant in const_cases) {
    stopifnot(constant$gain == 0, angle_risk(constant, 90) == constant$aligned,
              crossing_angle(constant, constant$aligned) == 0,
              is.na(crossing_angle(constant, constant$aligned + 1)))
  }
})

test("explicit covariance levels and noise variance retain their own scales", function() {
  scaled_design <- design_spectrum(example, noise_variance = 3)
  scaled <- risk_components(scaled_design, 2, low = 2, high = 4)
  assert_close(scaled$isotropic, 9 * terms$total)
  basis <- paired_rotation(scaled_design, 2, 20)
  covariance <- stress_covariance(basis, low = 2, high = 4)
  fit <- minimum_norm_operator(scaled_design)
  assert_close(angle_risk(scaled, 20), 3 * sum(covariance * tcrossprod(fit)))
})

test("rectangular and rank-deficient designs use the retained pseudoinverse", function() {
  # The right null vector is outside the admissible subspace family.
  x <- cbind(example, c(0, 0, 0, 0))
  wide <- design_spectrum(x)
  fit <- minimum_norm_operator(wide)
  stopifnot(wide$rank == 4L, all(fit[5L, ] == 0))
  assert_close(x %*% fit, diag(nrow(x)))
  assert_close(angle_risk(risk_components(wide, 2, 0.1, 2), 40),
               prediction_noise_risk(wide, stress_covariance(paired_rotation(wide, 2, 40), 0.1, 2)))
  tall <- rbind(example, c(0, 0, 0, 0))
  assert_close(minimum_norm_operator(design_spectrum(tall)) %*% tall, diag(4))
  deficient <- design_spectrum(diag(c(5, 4, 1, 0)))
  stopifnot(deficient$rank == 3L)
  expect_error(function() risk_components(deficient, 2, 0.2), "retained rank")
})

test("rank cutoff discards unresolved singular values", function() {
  nearly_singular <- diag(c(5, 4, 2, 1, 1e-20))
  implicit <- design_spectrum(nearly_singular)
  explicit <- design_spectrum(nearly_singular, rank_tolerance = 1)
  stopifnot(implicit$rank == 4L, explicit$rank == 3L)
  assert_close(minimum_norm_operator(implicit), diag(c(1 / 5, 1 / 4, 1 / 2, 1, 0)))
  default_cutoff <- design_spectrum(diag(c(1, 1, 1e-20)))
  zero_cutoff <- design_spectrum(diag(c(1, 1, 1e-20)), rank_tolerance = 0)
  stopifnot(default_cutoff$rank == 2L, zero_cutoff$rank == 3L)
  assert_close(prediction_noise_risk(default_cutoff, diag(3)), 2)
  assert_close(prediction_noise_risk(zero_cutoff, diag(3)), 1e40)
  zero <- design_spectrum(matrix(0, 2, 3))
  stopifnot(zero$rank == 0L, all(minimum_norm_operator(zero) == 0),
            prediction_noise_risk(zero, diag(3)) == 0)
})

test("prediction noise risk rejects invalid covariances", function() {
  expect_error(function() prediction_noise_risk(design, -diag(4)), "positive semidefinite")
  asymmetric <- diag(4)
  asymmetric[1, 2] <- 0.5
  expect_error(function() prediction_noise_risk(design, asymmetric), "symmetric")
  indefinite <- diag(4)
  indefinite[1, 2] <- indefinite[2, 1] <- 1.2
  expect_error(function() prediction_noise_risk(design, indefinite), "positive semidefinite")
  indefinite[1, 1] <- 0
  expect_error(function() prediction_noise_risk(design, indefinite), "positive semidefinite")
  no_modes <- design_spectrum(matrix(0, 4, 4))
  expect_error(function() prediction_noise_risk(no_modes, -diag(4)), "positive semidefinite")
})

test("prediction noise risk accepts singular covariances", function() {
  rank_one <- tcrossprod(c(1, -2, 0, 3))
  assert_close(prediction_noise_risk(design, rank_one), 1 / 25 + 4 / 16 + 9)
  near_boundary <- matrix(1 + 2 * .Machine$double.eps, 4, 4)
  diag(near_boundary) <- 1
  assert_close(prediction_noise_risk(design, near_boundary), sum(design$weights))
})

test("prediction noise risk is scaled before squaring or summing", function() {
  huge <- design_spectrum(matrix(1e154, 1, 4))
  assert_close(prediction_noise_risk(huge, matrix(1e308, 4, 4)), 1)

  tiny_weight <- design_spectrum(matrix(1e180, 1, 1))
  stopifnot(abs(prediction_noise_risk(tiny_weight, matrix(1e308, 1, 1)) / 1e-52 - 1) < 1e-12)

  mixed <- design_spectrum(diag(c(1e150, 1e-150)), rank_tolerance = 0)
  assert_close(prediction_noise_risk(mixed, diag(c(1e300, 1e-300))), 2)
})

test("rank-one covariance preserves exact cancellation in weak training modes", function() {
  hadamard <- rbind(c(1, 1, 1, 1), c(1, -1, 1, -1),
                    c(1, 1, -1, -1), c(1, -1, -1, 1)) / 2
  null_in_rectangular <- design_spectrum(rbind(c(0, 0, 1), c(2, -1, 0) * 1e-8))
  near_machine_cutoff <- design_spectrum(rbind(c(1, 1), c(6e-16, -6e-16)))
  repeated_weak_modes <- design_spectrum(diag(c(1, rep(1e-8, 3))) %*% hadamard)
  results <- c(
    prediction_noise_risk(null_in_rectangular, tcrossprod(c(1, 2, 1))),
    prediction_noise_risk(near_machine_cutoff, matrix(1, 2, 2)),
    prediction_noise_risk(repeated_weak_modes, matrix(1, 4, 4))
  )
  assert_close(results, c(1, 1, 4))
})

test("an exact zero covariance pivot stays zero and a positive pivot is kept", function() {
  factor <- rbind(c(1, 0), c(1, 0), c(0, 1), c(1, 1))
  x <- rbind(t(factor), c(1, -1, 0, 0) * 1e-8, c(1, 0, 1, -1) * 1e-8)
  assert_close(prediction_noise_risk(design_spectrum(x), tcrossprod(factor)), 2)

  eps <- .Machine$double.eps / 2
  covariance <- matrix(c(1, 1 - eps, 1 - eps, 1), 2)
  design <- design_spectrum(rbind(c(1, 1), c(1e-8, -1e-8)))
  expected <- (2 - eps) / 2 + eps / (2 * 1e-16)
  assert_close(prediction_noise_risk(design, covariance), expected)
})

test("compensated covariance pivots preserve weak positive energy", function() {
  factor <- rbind(c(1, 2), c(1, 0), c(0, 1))
  x <- rbind(t(factor), c(1, -1, -2) * 2^-30)
  covariance <- tcrossprod(factor)
  covariance[2, 2] <- covariance[2, 2] + 2^-52
  assert_close(prediction_noise_risk(design_spectrum(x), covariance), 82 / 9)

  u <- c(1, 7)
  x <- rbind(u, c(7, -1) * 2^-29)
  covariance <- tcrossprod(u)
  covariance[2, 2] <- covariance[2, 2] + 2^-47
  expected <- 1 + (49 + 2^58) / 2500 * 2^-47
  assert_close(prediction_noise_risk(design_spectrum(x), covariance), expected)
})

test("compensated covariance pivots preserve an exact nonbinary rank-one case", function() {
  u <- c(11, 15)
  x <- rbind(u, c(15, -11) * 2^-28)
  assert_close(prediction_noise_risk(design_spectrum(x), tcrossprod(u)), 1)
})

test("the Schur complement retains exact rank under strong amplification", function() {
  u <- c(18, 23)
  x <- rbind(u, c(23, -18) * 2^-48)
  covariance <- tcrossprod(u)
  stopifnot(ncol(covariance_factor(covariance)) == 1L)
  assert_close(prediction_noise_risk(design_spectrum(x), covariance), 1)
})

test("a compensated residual corrects an ill-conditioned square solve", function() {
  u <- c(35, 37)
  x <- rbind(u, c(37, -35) * 2^-48)
  assert_close(prediction_noise_risk(design_spectrum(x), tcrossprod(u)), 1)
})

test("a full-rank rectangular solve preserves cancellation near the rank cutoff", function() {
  u <- c(579, 555)
  square <- rbind(u, c(555, -579) * 2^-50)
  tall <- design_spectrum(rbind(square, 0))
  stopifnot(tall$rank == 2L)
  assert_close(prediction_noise_risk(tall, tcrossprod(u)), 1)
  tall_duplicate <- design_spectrum(rbind(square, 2 * u), rank_tolerance = 0)
  assert_close(prediction_noise_risk(tall_duplicate, tcrossprod(u)), 1 / 5)

  u <- c(97, 148, 134)
  weak <- c(183, 249, 159)
  null <- c(-9834, 9099, -2931)
  x <- rbind(u, weak * 2^-48)
  wide <- design_spectrum(x, rank_tolerance = 0)
  # X^T e_1 plus a vector in the nullspace of X gives the same risk.
  stopifnot(wide$rank == 2L, all(x %*% null == 0))
  assert_close(prediction_noise_risk(wide, tcrossprod(u)), 1)
  assert_close(prediction_noise_risk(wide, tcrossprod(u + null)), 1)
})

test("the square solve avoids premature rounding of a subnormal energy scale", function() {
  noise <- .Machine$double.xmin * .Machine$double.eps
  level <- 2 * noise
  x <- diag(c(2, 1) * 1e-300)
  design <- design_spectrum(x, noise_variance = noise, rank_tolerance = 0)
  expected <- sum((sqrt(noise) / diag(x) * sqrt(level))^2)
  actual <- prediction_noise_risk(design, diag(level, 2))
  stopifnot(expected > 0, abs(actual / expected - 1) < 1e-12)
})

test("envelope combines covariance scale before inverse weights square to zero", function() {
  design <- design_spectrum(diag(c(2, 1) * 1e170))
  terms <- risk_components(design, 1, 0, 1e300)
  expected <- c(2.5e-41, 6.25e-41, 1e-40)
  risks <- vapply(c(0, 45, 90), function(angle) angle_risk(terms, angle), numeric(1L))
  stopifnot(all(abs(risks / expected - 1) < 1e-12))
  stopifnot(abs(scaled_total_risk(terms, 1e300) / 1.25e-40 - 1) < 1e-12)
  assert_close(crossing_angle(terms, expected[2L]), 45)
  direct <- prediction_noise_risk(design, stress_covariance(paired_rotation(design, 1, 90), 0, 1e300))
  stopifnot(abs(direct / risks[3L] - 1) < 1e-12)

  # A small but positive eigenvalue in a diagonal covariance needs to survive.
  tiny_pd <- diag(c(1, 1e-32))
  assert_close(prediction_noise_risk(design_spectrum(diag(c(1, 1e-16)), rank_tolerance = 0),
                                     tiny_pd), 2)
})

test("the inverse and forward envelope retain a small representable crossing", function() {
  terms <- list(aligned = 0, gain = 1e300)
  degrees <- 1e-170
  risk <- angle_risk(terms, degrees)
  stopifnot(abs(risk / ((pi / 180)^2 * 1e-40) - 1) < 1e-12)
  stopifnot(abs(crossing_angle(terms, risk) / degrees - 1) < 1e-12)
})

test("invalid angles, test levels, ranks, matrices, and bases are rejected", function() {
  expect_error(function() angle_risk(terms, -1), "degrees")
  expect_error(function() crossing_angle(terms, terms$aligned, max_degrees = 91), "max_degrees")
  expect_error(function() crossing_angle(terms, Inf), "target")
  expect_error(function() risk_components(design, 2, -0.2), "low")
  expect_error(function() risk_components(design, 2, 1.2), "unit-trace-per-feature")
  expect_error(function() risk_components(design, 2, 1, 0.9), "high")
  expect_error(function() paired_rotation(design, 1.5, 5), "k must be an integer")
  expect_error(function() stress_covariance(cbind(c(1, 0), c(1, 0)), 0.1, 1),
               "orthonormal columns")
  expect_error(function() principal_angles(diag(2), diag(3)), "matching dimensions")
  expect_error(function() prediction_noise_risk(design, diag(3)), "one row and column per feature")
  expect_error(function() design_spectrum(matrix(c(1, NA), 1)), "finite real matrix")
  expect_error(function() design_spectrum(example, noise_variance = -1), "noise_variance")
  expect_error(function() design_spectrum(example, rank_tolerance = -1), "rank_tolerance")
})

cat(sprintf("All %d core test groups passed.\n", test_count))
