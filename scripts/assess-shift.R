# Report the training-noise risk on a held-out feature matrix.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script, mustWork = TRUE))
source(file.path(script_dir, "..", "R", "angle-budget.R"))
source(file.path(script_dir, "feature-csv.R"))

leading_gap <- function(values, k, dimension) {
  values[k] - values[k + 1L] > dimension * .Machine$double.eps * values[1L]
}

assess_shift_in_units <- function(training, holdout, k, noise_variance) {
  design <- design_spectrum(training, noise_variance)
  max_k <- design$rank %/% 2L
  if (max_k < 1L) {
    stop("retained rank is ", design$rank,
         ". Supply training features with at least two independent directions.", call. = FALSE)
  }
  if (k > max_k) {
    stop("k must be an integer with 2 * k <= retained rank. The retained rank is ",
         design$rank, ". Use k <= ", max_k, ".", call. = FALSE)
  }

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

  entries <- NULL
  if (noise_variance > 0 && needs_refinement(design$singular_values)) {
    # A refined solve against the original rows preserves cancellations
    # that are otherwise lost when projecting onto weak singular vectors.
    entries <- tryCatch(
      if (!is.null(design$square_design)) {
        pivoted_solve(t(design$square_design), t(holdout), refine = TRUE)
      } else if (!is.null(design$rectangular_design)) {
        rectangular_risk_entries(design$rectangular_design, t(holdout))
      },
      error = function(error) NULL
    )
  }
  noise_sd <- sqrt(noise_variance)
  empirical <- if (!is.null(entries) && all(is.finite(entries))) {
    scaled_sum_squares(entries * noise_sd, nrow(holdout))
  } else {
    scaled_sum_squares(sweep(projected, 2L, noise_sd / design$singular_values, "*"))
  }
  scalar_in_range(empirical, "empirical noise risk", 0)
  upper <- angle_risk(terms, if (is.na(degrees)) 90 else degrees)
  # Keep the reported upper bound above the direct result at roundoff ties.
  c(retained_rank = design$rank, max_angle_degrees = degrees, empirical_noise_risk = empirical,
    empirical_noise_risk_upper = max(empirical, upper))
}

assess_shift <- function(training, holdout, k, noise_variance) {
  original <- tryCatch(assess_shift_in_units(training, holdout, k, noise_variance),
                       error = identity)
  if (!inherits(original, "error")) return(original)
  if (!grepl("floating-point range|rank_tolerance|projected holdout features",
             conditionMessage(original))) stop(original)

  # A shared change of units leaves the angle and risk invariant. Retry
  # with an exact power-of-two scale when intermediate values go out of range.
  magnitude <- max(max(training), -min(training), max(holdout), -min(holdout))
  small <- sqrt(.Machine$double.xmin) / .Machine$double.eps
  if (magnitude == 0 || (magnitude >= small && magnitude <= 1 / small)) stop(original)
  unit <- 2^min(.Machine$double.max.exp - 1L, floor(log2(magnitude)))
  scaled_training <- training / unit
  scaled_holdout <- holdout / unit
  if (unit > 1 && (!all(scaled_training * unit == training) ||
                  !all(scaled_holdout * unit == holdout))) stop(original)
  tryCatch(assess_shift_in_units(scaled_training, scaled_holdout, k, noise_variance),
           error = function(error) stop(original))
}

main <- function(args) {
  if (length(args) < 3L || length(args) > 4L) {
    stop("usage: Rscript --vanilla scripts/assess-shift.R TRAIN.csv HOLDOUT.csv K [NOISE_VARIANCE]",
         call. = FALSE)
  }
  k <- suppressWarnings(as.numeric(args[3L]))
  if (!is.finite(k) || k < 1 || k != floor(k)) {
    stop("third argument k must be a positive integer. Received ",
         encodeString(args[3L], quote = "'"), call. = FALSE)
  }
  noise_variance <- 1
  if (length(args) == 4L) {
    variance_text <- trimws(args[4L], whitespace = "[[:space:]]")
    noise_variance <- suppressWarnings(as.numeric(variance_text))
    if (!is.finite(noise_variance) || noise_variance < 0) {
      stop("fourth argument (noise variance) must be a finite nonnegative number. Received ",
           encodeString(args[4L], quote = "'"), call. = FALSE)
    }
    if (noise_variance == 0 && nonzero_numeric_literal(variance_text)) {
      stop("fourth argument (noise variance) is too small to represent. ",
           "Use 0 for zero noise or a representable variance.",
           call. = FALSE)
    }
  }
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
