# Conditional Gaussian certificate comparison across source and target spectra.
output_dir <- commandArgs(trailingOnly = TRUE)
if (length(output_dir) != 1L || !dir.exists(output_dir)) {
  stop("Supply an existing output directory. Run make reproduce to create it.", call. = FALSE)
}
source("R/angle-budget.R")
source("R/target-screen.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

p <- 12L
k <- 2L
low <- 0.02
high <- (p - (p - k) * low) / k
eta <- 0.002
alpha <- 0.025
repetitions <- 100L
calibration_cap_deg <- 5
source_spectra <- list(
  mild = seq(4, 0.75, length.out = p),
  two_weak = c(10, 8, seq(3, 1, length.out = p - 4L), 0.35, 0.30),
  one_weak = c(10, 8, seq(3, 1, length.out = p - 4L), 0.7, 0.08)
)
grid <- expand.grid(source = names(source_spectra), draws = c(1024L, 4096L),
                    residual = c("diffuse", "concentrated"), angle_deg = c(3.75, 4.8, 6),
                    stringsAsFactors = FALSE)
nominal_spectrum <- c(rep(high, k), rep(low, p - k))

# Two-sided Gaussian singular-value bound on the whitening matrix gives
# simultaneous multiplicative intervals on the ordered covariance spectrum.
# The nominal model uses these same population eigendirections.
spectral_residual_limit <- function(features, error) {
  n <- nrow(features)
  width <- sqrt(ncol(features) / n) + sqrt(2 * log(2 / error) / n)
  stopifnot(width < 1)
  estimate <- eigen(crossprod(features) / n, symmetric = TRUE, only.values = TRUE)$values
  max(abs(estimate / (1 + width)^2 - nominal_spectrum),
      abs(estimate / (1 - width)^2 - nominal_spectrum))
}

run_configuration <- function(id) {
  setting <- grid[id, ]
  seed <- 20261300L + id
  set.seed(seed)
  draws <- setting$draws
  spectrum <- source_spectra[[setting$source]]
  design <- design_spectrum(diag(spectrum))
  minimum <- minimum_norm_operator(design)
  risk_operator <- tcrossprod(minimum)
  terms <- risk_components(design, k, low, high)
  cap <- target_risk_upper(terms, calibration_cap_deg, eta)

  # Strong-to-weak extreme rotations, with trace-zero departures from the
  # nominal low eigenvalue. Align the positive departures to higher risk.
  theta <- setting$angle_deg * pi / 180
  basis <- cos(theta) * design$v[, seq_len(k), drop = FALSE] +
    sin(theta) * design$v[, p + 1L - seq_len(k), drop = FALSE]
  complement <- qr.Q(qr(basis), complete = TRUE)[, -seq_len(k), drop = FALSE]
  axes <- complement %*% eigen(crossprod(complement, risk_operator %*% complement),
                              symmetric = TRUE)$vectors
  perturbation <- if (setting$residual == "concentrated") {
    c(eta, rep(0, p - k - 2L), -eta)
  } else {
    rep(c(eta, -eta), each = (p - k) / 2L)
  }
  values <- nominal_spectrum + c(rep(0, k), perturbation)
  root <- sweep(cbind(basis, axes), 2L, sqrt(values), "*")
  covariance <- tcrossprod(root)
  truth <- sum(covariance * risk_operator)
  oracle_envelope <- target_risk_upper(terms, setting$angle_deg, eta)
  stopifnot(truth <= oracle_envelope * (1 + 1e-12))

  sample_features <- function() matrix(rnorm(draws * p), draws, p) %*% t(root)
  outcomes <- replicate(repetitions, {
    features <- sample_features()
    residual_sample <- sample_features()
    estimated_limit <- spectral_residual_limit(residual_sample, alpha / 2)
    screen <- function(residual, error, bound) {
      gaussian_target_screen(features, design, k, low, residual, cap,
                             known_zero_mean = TRUE, high = high, alpha = error,
                             bound = bound)$upper_risk
    }
    c(angle_chi_square = screen(eta, alpha, "chi-square"),
      angle_singular_value = screen(eta, alpha, "singular-value"),
      direct_bonferroni = gaussian_risk_upper(features, minimum, alpha, "bonferroni"),
      direct_weighted = gaussian_risk_upper(features, minimum, alpha, "weighted-chi-square"),
      angle_with_split_residual = screen(estimated_limit, alpha / 2, "chi-square"),
      residual_limit = estimated_limit)
  })
  limits <- outcomes[rownames(outcomes) != "residual_limit", , drop = FALSE]
  residual_limits <- outcomes["residual_limit", ]
  clears <- rowSums(limits <= cap)
  intervals <- t(vapply(clears, function(x) unname(binom.test(x, repetitions)$conf.int), numeric(2L)))
  data.frame(setting, seed, condition = max(spectrum) / min(spectrum),
    cap, true_risk = truth, oracle_envelope, true_residual = eta,
    alpha, repetitions, method = rownames(limits),
    independent_residual_draws = ifelse(rownames(limits) == "angle_with_split_residual", draws, 0L),
    median_split_residual = median(residual_limits),
    split_residual_undercoverage = sum(residual_limits < eta),
    clear_count = unname(clears), clear_rate = unname(clears) / repetitions,
    clear_mcse = sqrt(unname(clears) * (repetitions - unname(clears)) / repetitions^3),
    clear_ci_lower = intervals[, 1L], clear_ci_upper = intervals[, 2L],
    false_clear_count = if (truth > cap) unname(clears) else NA_integer_,
    risk_undercoverage_count = unname(rowSums(limits < truth)), row.names = NULL)
}

results <- do.call(rbind, lapply(seq_len(nrow(grid)), run_configuration))
write.csv(results, file.path(output_dir, "target-power.csv"), row.names = FALSE)
cat(sprintf("Gaussian power grid: %d configurations x %d batches, %d methods.\n",
            nrow(grid), repetitions, length(unique(results$method))))
print(aggregate(cbind(clear_count, risk_undercoverage_count) ~ draws + method,
                data = results, sum), row.names = FALSE)
