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

test("the angle bound takes the square root before a tiny sine ratio underflows", function() {
  design <- design_spectrum(diag(c(1e170, 1)), rank_tolerance = 0)
  terms <- risk_components(design, 1, 0, 1e300)
  pivot <- qchisq(0.025, 4096) / 4096
  expected <- asin(sqrt(1e-40 / pivot) / sqrt(1e300)) * 180 / pi
  upper <- gaussian_angle_upper(matrix(1e-40), 4096L, 0, 1e300, 0)
  assert_close(upper / expected, 1)
  truth <- angle_risk(terms, asin(1e-170) * 180 / pi)
  stopifnot(target_risk_upper(terms, upper, 0) >= truth)
})

test("a small residual remains when the corrected moment meets the floor", function() {
  draws <- 4096L
  pivot <- qchisq(0.025, draws) / draws
  upper <- gaussian_angle_upper(matrix(pivot), draws, 1, 2, 1e-20)
  assert_close(upper / (asin(1e-10) * 180 / pi), 1)
})

test("direct trace bounds use raw target rows and match the Gaussian pivots", function() {
  features <- rbind(c(2, 0), c(0, 1), c(1, 0), c(1, 1))
  fit <- diag(c(1, 2))
  alpha <- 0.025
  draws <- nrow(features)
  projected_energy <- sum((features %*% fit)^2)
  expected <- projected_energy / qchisq(alpha / ncol(fit), draws)
  assert_close(gaussian_risk_upper(features, fit, alpha), expected)
  assert_close(gaussian_risk_upper(features, matrix(0, 2, 1), alpha), 0)
  assert_close(gaussian_risk_upper(features, fit, alpha, bound = "weighted-chi-square"),
               projected_energy / qchisq(alpha, draws))
  old_call <- tryCatch(gaussian_risk_upper(crossprod(features) / draws, fit, draws, alpha),
                       error = conditionMessage)
  stopifnot(is.character(old_call))
})

test("weighted trace upper bound stays inside the guaranteed lower-tail regime", function() {
  features <- rbind(c(2, 0), c(0, 1), c(1, 0), c(1, 1))
  factor <- diag(2)
  alpha <- 0.99
  weighted <- gaussian_risk_upper(features, factor, alpha, bound = "weighted-chi-square")
  stopifnot(sum(features^2) / weighted < nrow(features) - 2)
  short <- features[1:2, ]
  assert_close(gaussian_risk_upper(short, factor, alpha, bound = "weighted-chi-square"),
               gaussian_risk_upper(short, factor, alpha))
})

test("projecting before squaring retains the weak target direction across repeated batches", function() {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(350)
  loadings <- rbind(c(1, 2), c(1, 0), c(0, 1))
  x <- rbind(t(loadings), c(1, -1, -2) * 2^-30)
  fit <- solve(x, tol = 0)
  draws <- 4096L
  alpha <- 0.025
  bounds <- replicate(200, {
    features <- matrix(rnorm(2 * draws), draws, 2) %*% t(loadings)
    features[, 2L] <- features[, 2L] + 2^-26 * rnorm(draws)
    gaussian_risk_upper(features, fit, alpha)
  })
  stopifnot(all(is.finite(bounds)), sum(bounds < 82 / 9) == 0L)
})

test("Gaussian target screen binds design, spectrum, cap, and centering assumptions", function() {
  x <- diag(c(4, 2, 1, .5))
  design <- design_spectrum(x, noise_variance = 4)
  features <- rbind(diag(c(2, .2, .2, .2)), -diag(c(2, .2, .2, .2)))
  terms <- risk_components(design, 1L, .03, 2)
  result <- gaussian_target_screen(features, design, 1L, .03, .005, 8,
                                   known_zero_mean = TRUE, high = 2)
  z <- features %*% design$v[, -1L, drop = FALSE]
  angle <- gaussian_angle_upper(crossprod(z) / nrow(z), nrow(z), terms$low, terms$high, .005)
  assert_close(result$upper_angle, angle)
  assert_close(result$upper_risk, target_risk_upper(terms, angle, .005))
  assert_close(result$angle_budget, target_angle_budget(terms, 8, .005))
  stopifnot(identical(result$clear, result$upper_risk <= 8))
  no_mean <- tryCatch(gaussian_target_screen(features, design, 1L, .03, .005, 8,
                                              known_zero_mean = FALSE),
                      error = conditionMessage)
  stopifnot(is.character(no_mean), grepl("known zero mean", no_mean))
  truncated <- design_spectrum(x, rank_tolerance = .6)
  no_plane <- tryCatch(gaussian_target_screen(features, truncated, 1L, .03, .005, 8,
                                               known_zero_mean = TRUE),
                       error = conditionMessage)
  stopifnot(is.character(no_plane), grepl("retained", no_plane))
  stopifnot(is.finite(gaussian_target_screen(features, truncated, 1L, .03, .005, 8,
                                            known_zero_mean = TRUE,
                                            plane_in_retained_space = TRUE)$upper_risk))
})

test("a subnormal spectral gap preserves a 30-degree target rotation", function() {
  set.seed(42)
  draws <- 4096L
  design <- design_spectrum(diag(c(2, 1)) * 1e-154)
  high <- .Machine$double.xmin * .Machine$double.eps
  scores <- rnorm(draws)
  features <- tcrossprod(scores * sqrt(high), c(sqrt(3) / 2, 1 / 2))
  cap <- 1.698351e-16
  truth <- (sqrt(high) / 1e-154)^2 * (3 / 16 + 1 / 4)
  chi_square <- qchisq(0.025, draws)
  singular_value <- draws * (1 - sqrt(1 / draws) - sqrt(2 * log(2 / 0.025) / draws))^2
  for (bound in c("chi-square", "singular-value")) {
    pivot <- if (bound == "chi-square") chi_square else singular_value
    expected_sine <- sqrt(sum(scores^2) / pivot) / 2
    result <- gaussian_target_screen(features, design, 1L, 0, 0, cap, TRUE, high, bound = bound)
    assert_close(result$upper_angle, asin(expected_sine) * 180 / pi)
    stopifnot(truth > cap, result$upper_risk >= truth, !result$clear)
  }
})

test("a subnormal complement moment cannot clear an exceeded risk cap", function() {
  set.seed(19)
  draws <- 4096L
  design <- design_spectrum(diag(c(1, 1e-12)))
  high <- 1e-300
  cap <- 1.5e-300
  theta <- 1e-12
  basis <- c(cos(theta), sin(theta))
  pivot <- qchisq(0.025, draws)
  false_clears <- replicate(50, {
    scores <- rnorm(draws)
    features <- tcrossprod(scores * sqrt(high), basis)
    expected_sine <- sin(theta) * sqrt(sum(scores^2) / pivot)
    expected_risk <- high * (1 + (1e12 * expected_sine)^2)
    result <- gaussian_target_screen(features, design, 1L, 0, 0, cap, TRUE, high)
    assert_close(result$upper_risk / expected_risk, 1)
    result$clear
  })
  stopifnot(!any(false_clears))
})

test("the target screen retains tiny sine contributions to finite risk", function() {
  set.seed(2403)
  draws <- 4096L
  design <- design_spectrum(diag(c(1e150, 1e-150)), rank_tolerance = 0)
  theta <- 1e-161
  scores <- rnorm(draws)
  features <- tcrossprod(scores, sqrt(2) * c(cos(theta), sin(theta)))
  cap <- 1e-22
  sine <- sin(theta) * sqrt(sum(scores^2) / qchisq(0.025, draws))
  result <- gaussian_target_screen(features, design, 1L, 0, 0, cap, TRUE)
  assert_close(result$upper_angle / (asin(sine) * 180 / pi), 1)
  assert_close(result$upper_risk / (2 * (1e150 * sine)^2), 1)
  stopifnot(!result$clear)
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
