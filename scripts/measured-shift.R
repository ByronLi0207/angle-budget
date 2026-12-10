# Fixed-design noise-risk validation across repeated measured-covariate splits.
output_dir <- commandArgs(trailingOnly = TRUE)
if (length(output_dir) != 1L || !dir.exists(output_dir)) {
  stop("Supply an existing output directory. Run make reproduce to create it.", call. = FALSE)
}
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
splits <- 30L
fits_per_split <- 40L
nominal_size <- residual_size <- holdout_size <- 300L
preprocessing_size <- 128L
k <- 2L
ridge_penalty <- 0.1
cap_ratio <- 2

moment <- function(x) crossprod(x) / nrow(x)
op_norm <- function(x) max(abs(eigen(x, symmetric = TRUE, only.values = TRUE)$values))
empirical_risk <- function(features, fit) mean(rowSums((features %*% fit)^2))
largest_angle <- function(a, b) max(principal_angles(a, b))

fit_nominal <- function(features, order, offset, standardize) {
  nominal_rows <- order[offset + seq_len(nominal_size)]
  residual_rows <- order[offset + nominal_size + seq_len(residual_size)]
  holdout_rows <- order[offset + nominal_size + residual_size + seq_len(holdout_size)]
  stopifnot(!anyDuplicated(c(nominal_rows, residual_rows, holdout_rows)))
  nominal_features <- standardize(features[nominal_rows, , drop = FALSE])
  residual_features <- standardize(features[residual_rows, , drop = FALSE])
  holdout_features <- standardize(features[holdout_rows, , drop = FALSE])
  ee <- eigen(moment(nominal_features), symmetric = TRUE)
  # Midranges minimize the spectral-norm fit error at fixed eigendirections.
  high <- mean(range(ee$values[seq_len(k)]))
  low <- mean(range(ee$values[-seq_len(k)]))
  plane <- ee$vectors[, seq_len(k), drop = FALSE]
  nominal <- stress_covariance(plane, low, high)
  list(plane = plane, low = low, high = high, nominal = nominal_features,
       residual = residual_features, holdout = holdout_features,
       residual_calibration = op_norm(moment(residual_features) - nominal),
       residual_holdout = op_norm(moment(holdout_features) - nominal))
}

run_split <- function(split) {
  split_seed <- seed + split - 1L
  set.seed(split_seed)
  red_order <- sample.int(nrow(red))
  white_order <- sample.int(nrow(white))
  preprocess <- red[head(red_order, preprocessing_size), , drop = FALSE]
  means <- colMeans(preprocess)
  sds <- apply(preprocess, 2L, sd)
  stopifnot(all(sds > 0))
  standardize <- function(rows) sweep(sweep(rows, 2L, means, "-"), 2L, sds, "/")
  source_rows <- red_order[-seq_len(preprocessing_size + nominal_size + residual_size + holdout_size)]
  source_pool <- standardize(red[source_rows, , drop = FALSE])
  stopifnot(nrow(source_pool) >= p)
  targets <- list(red = fit_nominal(red, red_order, preprocessing_size, standardize),
                  white = fit_nominal(white, white_order, 0L, standardize))
  between_angle <- largest_angle(targets$red$plane, targets$white$plane)
  # At the red spectrum, the comparison isolates the change in eigendirections.
  white_same_spectrum <- stress_covariance(targets$white$plane, targets$red$low, targets$red$high)

  designs <- lapply(seq_len(fits_per_split), function(draw) {
    x <- source_pool[sample.int(nrow(source_pool), p), , drop = FALSE]
    design <- design_spectrum(x)
    stopifnot(design$rank == p)
    minimum <- minimum_norm_operator(design)
    ridge <- solve(crossprod(x) + ridge_penalty * diag(p), t(x))
    cap <- cap_ratio * empirical_risk(targets$red$nominal, minimum)
    strong <- design$v[, seq_len(k), drop = FALSE]
    off_axis <- reference_envelope(design, targets$red$plane, targets$red$low,
                                   targets$red$high, between_angle)
    white_same_risk <- prediction_noise_risk(design, white_same_spectrum)
    stopifnot(white_same_risk <= off_axis$upper * (1 + 1e-10))

    do.call(rbind, lapply(names(targets), function(domain) {
      t <- targets[[domain]]
      angle <- largest_angle(strong, t$plane)
      terms <- risk_components(design, k, t$low, t$high)
      angular_baseline <- angle_risk(terms, angle)
      angular_calibration <- angular_baseline + t$residual_calibration * terms$total
      angular_holdout_oracle <- angular_baseline + t$residual_holdout * terms$total
      direct_calibration <- empirical_risk(t$residual, minimum)
      direct_holdout <- empirical_risk(t$holdout, minimum)
      ridge_holdout <- empirical_risk(t$holdout, ridge)
      stopifnot(direct_calibration <= angular_calibration * (1 + 1e-10),
                direct_holdout <= angular_holdout_oracle * (1 + 1e-10))
      data.frame(split, split_seed, draw, domain, source_rows = p, cap, angle, between_angle,
        low = t$low, high = t$high, residual_calibration = t$residual_calibration,
        residual_holdout = t$residual_holdout, angular_calibration, angular_holdout_oracle,
        direct_calibration, direct_holdout, ridge_holdout,
        angle_clear = angular_calibration <= cap, direct_clear = direct_calibration <= cap,
        holdout_within_cap = direct_holdout <= cap, white_same_risk,
        white_same_upper = off_axis$upper, white_global_upper = off_axis$global_upper)
    }))
  })
  do.call(rbind, designs)
}

rows <- do.call(rbind, lapply(seq_len(splits), run_split))
summarize_decisions <- function(r) {
  data.frame(fits = nrow(r), angular_clears = sum(r$angle_clear), direct_clears = sum(r$direct_clear),
    heldout_within = sum(r$holdout_within_cap), ridge_heldout_within = sum(r$ridge_holdout <= r$cap),
    angular_clear_above_holdout = sum(r$angle_clear & !r$holdout_within_cap),
    direct_clear_above_holdout = sum(r$direct_clear & !r$holdout_within_cap),
    median_holdout_relative_to_cap = median(r$direct_holdout / r$cap),
    median_ridge_relative_to_cap = median(r$ridge_holdout / r$cap))
}
summarize_split <- function(r) {
  data.frame(split = r$split[1L], split_seed = r$split_seed[1L], domain = r$domain[1L],
    red_white_largest_angle = r$between_angle[1L], median_angle_to_source = median(r$angle),
    low = r$low[1L], high = r$high[1L], residual_calibration = r$residual_calibration[1L],
    residual_holdout = r$residual_holdout[1L], summarize_decisions(r),
    common_spectrum_global_only = sum(r$white_same_upper == r$white_global_upper))
}
split_summaries <- do.call(rbind, lapply(split(rows, list(rows$split, rows$domain)), summarize_split))
summary <- do.call(rbind, lapply(c("red", "white"), function(domain) {
  r <- rows[rows$domain == domain, ]
  s <- split_summaries[split_summaries$domain == domain, ]
  data.frame(domain, seed, splits, fits_per_split, source_rows = p, preprocessing_size,
    nominal_size, residual_size, holdout_size, distinct_red = nrow(red), distinct_white = nrow(white),
    ridge_penalty, cap_ratio, median_red_white_angle = median(s$red_white_largest_angle),
    median_angle_to_source = median(r$angle), median_residual_calibration = median(s$residual_calibration),
    median_residual_holdout = median(s$residual_holdout), summarize_decisions(r),
    direct_clears_per_split_min = min(s$direct_clears),
    direct_clears_per_split_median = median(s$direct_clears),
    direct_clears_per_split_max = max(s$direct_clears),
    common_spectrum_global_only = sum(s$common_spectrum_global_only))
}))
write.csv(rows, file.path(output_dir, "measured-shift-draws.csv"), row.names = FALSE)
write.csv(split_summaries, file.path(output_dir, "measured-shift-splits.csv"), row.names = FALSE)
write.csv(summary, file.path(output_dir, "measured-shift.csv"), row.names = FALSE)
print(summary, row.names = FALSE)
cat(sprintf("Verified %d empirical residual inequalities and %d common-spectrum bounds.\n",
            2L * nrow(rows), fits_per_split * splits))
