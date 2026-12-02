# Fixed-design noise-risk validation on measured predictors.
# Run from the repository root: Rscript --vanilla scripts/measured-shift.R
source("R/angle-budget.R")
source("R/reference-budget.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

read_domain <- function(name) {
  csv <- file.path("data", paste0("winequality-", name, ".csv"))
  file <- read.csv2(csv, check.names = FALSE, dec = ".")
  as.matrix(unique(file[, names(file) != "quality", drop = FALSE]))
}
red <- read_domain("red")
white <- read_domain("white")
p <- ncol(red)
stopifnot(identical(colnames(red), colnames(white)), p == 11L,
          all(is.finite(red)), all(is.finite(white)))

seed <- 20261253L
calibration_size <- holdout_size <- 400L
preprocessing_size <- 128L
repetitions <- 100L
k <- 2L
ridge_penalty <- 0.1
cap_ratio <- 2

# Use feature-only preprocessing from disjoint red rows. Then freeze the
# transform, sample size and noise-only risk cap rule for both domains.
set.seed(seed)
red_order <- sample.int(nrow(red))
white_order <- sample.int(nrow(white))
preprocess <- red[head(red_order, preprocessing_size), , drop = FALSE]
means <- colMeans(preprocess)
sds <- apply(preprocess, 2L, sd)
stopifnot(all(sds > 0))
standardize <- function(rows) sweep(sweep(rows, 2L, means, "-"), 2L, sds, "/")
red <- standardize(red[red_order, , drop = FALSE])
white <- standardize(white[white_order, , drop = FALSE])
take_domains <- function(rows, offset) {
  list(calibration = rows[offset + seq_len(calibration_size), , drop = FALSE],
       holdout = rows[offset + calibration_size + seq_len(holdout_size), , drop = FALSE])
}
red_parts <- take_domains(red, preprocessing_size)
white_parts <- take_domains(white, 0L)
source_pool <- red[-seq_len(preprocessing_size + calibration_size + holdout_size), , drop = FALSE]
stopifnot(nrow(source_pool) >= p)

moment <- function(x) crossprod(x) / nrow(x)
op_norm <- function(x) max(abs(eigen(x, symmetric = TRUE, only.values = TRUE)$values))
fit_nominal <- function(parts) {
  estimate <- moment(parts$calibration)
  ee <- eigen(estimate, symmetric = TRUE)
  # The midranges minimize the spectral-norm error among the two levels
  # with these leading eigendirections.
  high <- mean(range(ee$values[seq_len(k)]))
  low <- mean(range(ee$values[-seq_len(k)]))
  plane <- ee$vectors[, seq_len(k), drop = FALSE]
  nominal <- stress_covariance(plane, low, high)
  list(plane = plane, low = low, high = high, nominal = nominal,
       residual_calibration = op_norm(estimate - nominal),
       residual_holdout = op_norm(moment(parts$holdout) - nominal),
       calibration = parts$calibration, holdout = parts$holdout)
}
targets <- list(red = fit_nominal(red_parts), white = fit_nominal(white_parts))
empirical_risk <- function(features, fit) mean(rowSums((features %*% fit)^2))
largest_angle <- function(a, b) max(principal_angles(a, b))
between_angle <- largest_angle(targets$red$plane, targets$white$plane)

designs <- lapply(seq_len(repetitions), function(draw) {
  x <- source_pool[sample.int(nrow(source_pool), p), , drop = FALSE]
  design <- design_spectrum(x)
  stopifnot(design$rank == p)
  minimum <- minimum_norm_operator(design)
  ridge <- solve(crossprod(x) + ridge_penalty * diag(p), t(x))
  cap <- cap_ratio * empirical_risk(targets$red$calibration, minimum)
  strong <- design$v[, seq_len(k), drop = FALSE]
  off_axis <- reference_envelope(design, targets$red$plane, targets$red$low,
                                 targets$red$high, between_angle)
  white_same_spectrum <- stress_covariance(targets$white$plane, targets$red$low, targets$red$high)
  white_same_risk <- prediction_noise_risk(design, white_same_spectrum)
  stopifnot(white_same_risk <= off_axis$upper * (1 + 1e-10))
  do.call(rbind, lapply(names(targets), function(domain) {
    t <- targets[[domain]]
    angle <- largest_angle(strong, t$plane)
    terms <- risk_components(design, k, t$low, t$high)
    angular_calibration <- angle_risk(terms, angle) + t$residual_calibration * terms$total
    angular_holdout_oracle <- angle_risk(terms, angle) + t$residual_holdout * terms$total
    direct_calibration <- empirical_risk(t$calibration, minimum)
    direct_holdout <- empirical_risk(t$holdout, minimum)
    ridge_holdout <- empirical_risk(t$holdout, ridge)
    stopifnot(direct_calibration <= angular_calibration * (1 + 1e-10),
              direct_holdout <= angular_holdout_oracle * (1 + 1e-10))
    data.frame(draw, domain, source_rows = p, calibration_size, holdout_size,
      cap, angle, between_angle, low = t$low, high = t$high,
      residual_calibration = t$residual_calibration, residual_holdout = t$residual_holdout,
      angular_calibration, angular_holdout_oracle, direct_calibration, direct_holdout, ridge_holdout,
      angle_clear = angular_calibration <= cap, direct_clear = direct_calibration <= cap,
      holdout_within_cap = direct_holdout <= cap, white_same_risk,
      white_same_upper = off_axis$upper)
  }))
})
rows <- do.call(rbind, designs)
summary <- do.call(rbind, lapply(names(targets), function(domain) {
  r <- rows[rows$domain == domain, ]
  data.frame(domain, seed, repeats = nrow(r), source_rows = p, preprocessing_size,
    calibration_size, holdout_size, distinct_red = nrow(red), distinct_white = nrow(white),
    ridge_penalty, cap_ratio, red_white_largest_angle = between_angle,
    median_angle_to_source = median(r$angle), low = r$low[1L], high = r$high[1L],
    residual_calibration = r$residual_calibration[1L], residual_holdout = r$residual_holdout[1L],
    angular_clears = sum(r$angle_clear), direct_clears = sum(r$direct_clear),
    heldout_within = sum(r$holdout_within_cap), ridge_heldout_within = sum(r$ridge_holdout <= r$cap),
    angular_clear_above_holdout = sum(r$angle_clear & !r$holdout_within_cap),
    direct_clear_above_holdout = sum(r$direct_clear & !r$holdout_within_cap),
    median_holdout_relative_to_cap = median(r$direct_holdout / r$cap),
    median_ridge_relative_to_cap = median(r$ridge_holdout / r$cap))
}))
write.csv(rows, "validation/measured-shift-draws.csv", row.names = FALSE)
write.csv(summary, "validation/measured-shift.csv", row.names = FALSE)
print(summary, row.names = FALSE)
cat(sprintf("All %d empirical residual inequalities and %d arbitrary-reference bounds verified.\n",
            2L * nrow(rows), repetitions))
