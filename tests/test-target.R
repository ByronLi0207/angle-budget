source("R/angle-budget.R")
source("R/target-screen.R")

test_count <- 0L
test <- function(label, run) {
  run()
  test_count <<- test_count + 1L
  cat("PASS ", label, "\n", sep = "")
}
assert_close <- function(actual, expected, tolerance = 1e-12) {
  stopifnot(isTRUE(all.equal(actual, expected, tolerance = tolerance)))
}

test("trace-preserving spectral misspecification blocks a nominal false clear", function() {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(20261203)
  p <- 48L
  k <- 2L
  x <- sweep(matrix(rnorm(p^2), p, p), 2, c(80, 80, rep(1, p - k)), "*")
  design <- design_spectrum(x)
  terms <- risk_components(design, k, 0.02)
  cap <- 2 * terms$aligned
  nominal_budget <- crossing_angle(terms, cap)
  angle <- nominal_budget - 0.01
  basis <- paired_rotation(design, k, angle)
  complement <- qr.Q(qr(basis), complete = TRUE)[, -(1:k)]
  m <- tcrossprod(minimum_norm_operator(design))
  axes <- complement %*% eigen(crossprod(complement, m %*% complement),
                               symmetric = TRUE)$vectors
  residual_op <- 0.001
  residual <- sweep(axes, 2, rep(c(residual_op, -residual_op), each = 23), "*") %*% t(axes)
  actual_cov <- stress_covariance(basis, terms$low, terms$high) + residual
  actual_risk <- sum(actual_cov * m)
  assert_close(sum(diag(actual_cov)), p)
  stopifnot(angle < nominal_budget, angle_risk(terms, angle) < cap, actual_risk > cap)
  revised_upper <- target_risk_upper(terms, angle, residual_op)
  stopifnot(revised_upper >= actual_risk - 1e-11, revised_upper > cap)
})

test("a residual-adjusted budget handles all, none, equality, and interior", function() {
  design <- design_spectrum(diag(c(5, 4, 2, 1)))
  terms <- risk_components(design, 1L, 0.2)
  allowance <- 0.05 * terms$total
  stopifnot(is.na(target_angle_budget(terms, terms$aligned, 0.05)),
            target_angle_budget(terms, terms$aligned + allowance, 0.05) == 0,
            target_angle_budget(terms, angle_risk(terms, 90) + allowance, 0.05) == 90)
  angle <- 23
  assert_close(target_angle_budget(terms, target_risk_upper(terms, angle, 0.05), 0.05), angle)
})

test("the target residual allowance is applied before inverse-square underflow", function() {
  design <- design_spectrum(diag(c(2, 1) * 1e170))
  terms <- risk_components(design, 1L, 0, 1e300)
  residual_op <- 1e300
  cap <- target_risk_upper(terms, 30, residual_op)
  assert_close(cap / 1e-40, 1.25 + 0.25 + 0.75 * 0.25)
  assert_close(target_angle_budget(terms, cap, residual_op), 30)
})

test("singular-value angle baseline conservatively inflates the complement variance", function() {
  theta <- 11
  low <- 0.02
  high <- 1
  eps <- 0.002
  draws <- 4096L
  alpha <- .025
  scale <- (1 - sqrt(3 / draws) - sqrt(2 * log(2 / alpha) / draws))^2
  true_peak <- low + (high - low) * sin(theta * pi / 180)^2 - eps
  observed <- diag(scale * c(true_peak, low, low))
  angle <- gaussian_angle_upper(observed, draws, low, high, eps, alpha, bound = "singular-value")
  assert_close(angle, theta)
  stopifnot(gaussian_angle_upper(observed, 3L, low, high, eps, alpha,
                                  bound = "singular-value") == 90)
})

test("projected chi-square angle bound uses a fixed population Rayleigh direction", function() {
  theta <- 11
  low <- 0.02
  high <- 1
  residual_op <- 0.002
  draws <- 4096L
  alpha <- 0.025
  pivot <- qchisq(alpha, draws) / draws
  true_peak <- low + (high - low) * sin(theta * pi / 180)^2 - residual_op
  sample_moment <- diag(pivot * c(true_peak, low, low))
  assert_close(gaussian_angle_upper(sample_moment, draws, low, high, residual_op, alpha),
               theta)
  stopifnot(gaussian_angle_upper(sample_moment, draws, low, high, residual_op, alpha,
                                  bound = "singular-value") > theta)
  small_moment <- diag(c(0.001, 0, 0))
  stopifnot(gaussian_angle_upper(small_moment, 2L, low, high, residual_op, alpha) < 90)
})

test("omitting the training nullspace requires a retained target plane", function() {
  basis <- diag(3)
  reference <- basis[, 1L, drop = FALSE]
  outside <- basis[, 3L, drop = FALSE]
  sigma <- diag(c(0.02, 0.02, 1))
  retained_complement <- basis[, 2L, drop = FALSE]
  full_complement <- basis[, 2:3, drop = FALSE]
  moment <- function(c) crossprod(c, sigma %*% c)
  within <- basis[, 2L, drop = FALSE]
  stopifnot(max(principal_angles(reference, outside)) == 90,
            max(principal_angles(reference, within)) == 90)
  stopifnot(gaussian_angle_upper(moment(retained_complement), 4096L, 0.02, 1, 0) < 10,
            gaussian_angle_upper(moment(full_complement), 4096L, 0.02, 1, 0) == 90)
})

test("Gaussian angle bound rejects an indefinite sample moment", function() {
  bad <- matrix(c(1, 2, 2, 1), 2)
  result <- tryCatch(gaussian_angle_upper(bad, 4096L, 0.02, 1, 0.001),
                     error = conditionMessage)
  stopifnot(is.character(result), grepl("positive semidefinite", result))
})

test("Gaussian held-out risk bounds use the projected chi-square pivots", function() {
  features <- rbind(c(2, 0), c(0, 1), c(1, 0), c(1, 1))
  factor <- diag(c(1, 2))
  alpha <- 0.05
  ci <- gaussian_risk_interval(features, factor, alpha)
  numerator <- sum((features %*% factor)^2)
  assert_close(ci, c(lower = numerator / qchisq(1 - alpha / 4, 4),
                     upper = numerator / qchisq(alpha / 4, 4)))
  zero <- gaussian_risk_interval(features, matrix(0, 2, 1), alpha)
  stopifnot(all(zero == 0))
})

test("Gaussian risk intervals preserve finite endpoints when raw energy overflows", function() {
  features <- matrix(1e154, nrow = 100L, ncol = 1L)
  fit <- matrix(1)
  alpha <- 0.05
  interval <- gaussian_risk_interval(features, fit, alpha)
  expected <- c(lower = 1e308 * (100 / qchisq(alpha / 2, 100, lower.tail = FALSE)),
                upper = 1e308 * (100 / qchisq(alpha / 2, 100)))
  stopifnot(all(is.finite(interval)))
  assert_close(interval / 1e308, expected / 1e308)
})

test("direct trace upper bound uses the same moment, draws, and alpha", function() {
  features <- rbind(c(2, 0), c(0, 1), c(1, 0), c(1, 1))
  fit <- diag(c(1, 2))
  alpha <- 0.025
  draws <- nrow(features)
  sample_moment <- crossprod(features) / draws
  expected <- sum((features %*% fit)^2) / qchisq(alpha / ncol(fit), draws)
  assert_close(gaussian_risk_upper(sample_moment, fit, draws, alpha), expected)
  assert_close(gaussian_risk_upper(sample_moment, matrix(0, 2, 1), draws, alpha), 0)
})

test("linear fit risk rejects invalid covariance and rescales large factors", function() {
  result <- tryCatch(linear_fit_risk_parts(diag(2), diag(2), c(0, 0), -diag(2)),
                     error = conditionMessage)
  stopifnot(is.character(result), grepl("positive semidefinite", result))
  scaled <- linear_fit_risk_parts(matrix(1e155), matrix(0), 0, matrix(1e-310))
  assert_close(scaled, c(bias = 0, variance = 1, total = 1))
})

test("ridge bias can reverse variance dominance in a fixed nonzero signal", function() {
  x <- diag(c(5, 0.5))
  sigma <- diag(c(1, .5))
  beta <- c(0, 10)
  penalty <- .1
  xplus <- diag(c(1 / 5, 2))
  ridge <- solve(crossprod(x) + penalty * diag(2), t(x))
  minimum_parts <- linear_fit_risk_parts(xplus, x, beta, sigma)
  ridge_parts <- linear_fit_risk_parts(ridge, x, beta, sigma)
  assert_close(minimum_parts, c(bias = 0, variance = 2.04, total = 2.04))
  assert_close(unname(ridge_parts["bias"]), .5 * (10 * penalty / (.5^2 + penalty))^2)
  stopifnot(ridge_parts["variance"] < minimum_parts["variance"],
            ridge_parts["total"] > minimum_parts["total"])
})

cat(sprintf("All %d target-screen test groups passed.\n", test_count))
