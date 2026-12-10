# Report the training-noise risk on a held-out feature matrix.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script, mustWork = TRUE))
source(file.path(script_dir, "..", "R", "angle-budget.R"))
source(file.path(script_dir, "feature-csv.R"))

leading_gap <- function(values, k, dimension) {
  values[k] - values[k + 1L] > dimension * .Machine$double.eps * values[1L]
}

assess_shift <- function(training, holdout, k, noise_variance) {
  design <- design_spectrum(training, noise_variance)
  check_subspace_rank(design, k)

  # Null-space coordinates contribute zero to the estimator's noise risk.
  projected <- (holdout %*% design$v) / sqrt(nrow(holdout))
  finite_matrix(projected, "projected holdout features")
  spectrum <- svd(projected, nu = 0L, nv = min(k, nrow(projected)))
  target_values <- c(spectrum$d, rep(0, max(0, k + 1L - length(spectrum$d))))

  # The leading plane with lambda_1 inside it and lambda_(k+1) outside
  # dominates the held-out second moment in positive semidefinite order.
  target_sd <- target_values[c(1L, k + 1L)]
  levels <- target_sd^2
  if (any(!is.finite(levels) | (target_sd > 0 & levels < .Machine$double.xmin))) {
    stop("holdout second-moment levels are outside the supported floating-point range", call. = FALSE)
  }
  terms <- risk_components(design, k, low = levels[2L], high = levels[1L])

  degrees <- NA_real_
  if (leading_gap(design$singular_values, k, max(dim(training))) &&
      leading_gap(target_values, k, max(dim(projected)))) {
    reference <- rbind(diag(k), matrix(0, design$rank - k, k))
    degrees <- max(principal_angles(reference, spectrum$v))
  }

  noise_sd <- sqrt(noise_variance) / design$singular_values
  empirical <- scaled_sum_squares(sweep(projected, 2L, noise_sd, "*"))
  scalar_in_range(empirical, "empirical noise risk", 0)
  upper <- angle_risk(terms, if (is.na(degrees)) 90 else degrees)
  # Keep the reported upper bound above the direct result at roundoff ties.
  c(retained_rank = design$rank, max_angle_degrees = degrees, empirical_noise_risk = empirical,
    empirical_noise_risk_upper = max(empirical, upper))
}

main <- function(args) {
  if (length(args) < 3L || length(args) > 4L) {
    stop("usage: Rscript assess-shift.R TRAIN.csv HOLDOUT.csv K [NOISE_VARIANCE]", call. = FALSE)
  }
  k <- suppressWarnings(as.numeric(args[3L]))
  noise_variance <- if (length(args) == 4L) suppressWarnings(as.numeric(args[4L])) else 1
  training <- read_feature_csv(args[1L])
  holdout <- read_feature_csv(args[2L], expected = colnames(training))
  result <- c(training_rows = nrow(training), holdout_rows = nrow(holdout),
              features = ncol(training), leading_directions = k, noise_variance = noise_variance,
              assess_shift(training, holdout, k, noise_variance))
  cat(sprintf("%s=%.12g\n", names(result), result), sep = "")
}

tryCatch(main(commandArgs(trailingOnly = TRUE)), error = function(error) {
  message("Error: ", conditionMessage(error))
  quit(status = 1L)
})
