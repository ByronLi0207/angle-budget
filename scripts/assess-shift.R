# Report the training-noise risk on a held-out feature matrix.
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script, mustWork = TRUE))
source(file.path(script_dir, "..", "R", "angle-budget.R"))
source(file.path(script_dir, "feature-csv.R"))

leading_gap <- function(values, k, dimension) {
  values[k] - values[k + 1L] > dimension * .Machine$double.eps * values[1L]
}

check_retained_risk <- function(training, design, training_file) {
  if (design$noise_variance == 0 || design$rank == 0L ||
      design$rank == min(dim(training)) || !needs_refinement(design$singular_values)) {
    return(invisible(NULL))
  }

  # For unit noise the mean risk on the training rows equals rank / n:
  # X V / s has orthonormal columns. Check the projection against that
  # identity. Agreement alone cannot validate a new batch or an angle bound.
  unit <- 2^min(.Machine$double.max.exp - 1L, floor(log2(max(abs(training)))))
  scores <- sweep((training / unit) %*% design$v, 2L, design$singular_values / unit, "/")
  self_risk <- sum(scores^2) / nrow(training)
  check <- if (!isTRUE(all.equal(self_risk, design$rank / nrow(training)))) {
    " The training-row risk check disagrees with the retained rank."
  } else ""
  stop(encodeString(training_file), ": training data rows, feature columns 1 to ", ncol(training),
       ": retained directions are nearly dependent after the singular-value cutoff.", check,
       " The risk, upper bound and limit decision are unavailable. Check near-dependent feature ",
       "columns against the fitted design and re-export at higher precision.", call. = FALSE)
}

empirical_holdout_risk <- function(design, holdout, projected, stable_mean = FALSE, per_row = FALSE) {
  noise_variance <- design$noise_variance
  if (design$rank == 0L || noise_variance == 0) {
    return(if (per_row) numeric(nrow(holdout)) else 0)
  }
  entries <- NULL
  if (needs_refinement(design$singular_values)) {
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
  refined <- !is.null(entries) && all(is.finite(entries))
  if (refined) {
    weighted <- entries * noise_sd
    divisor <- nrow(holdout)
  } else {
    weights <- noise_sd / design$singular_values
    weighted <- sweep(projected, 2L, weights, "*")
    tiny <- weights < .Machine$double.xmin
    if (any(tiny)) {
      # Divide the projected feature before applying noise when the
      # coefficient alone is too small to preserve in double precision.
      weighted[, tiny] <- sweep(projected[, tiny, drop = FALSE], 2L,
                                design$singular_values[tiny], "/") * noise_sd
    }
    divisor <- if (stable_mean) nrow(holdout) else 1
  }
  if (per_row) {
    risks <- apply(weighted, if (refined) 2L else 1L, scaled_sum_squares)
    if (any(!is.finite(risks))) {
      stop("row prediction variance is outside the floating-point range. Check feature units and noise variance.",
           call. = FALSE)
    }
    return(risks)
  }
  empirical <- if (stable_mean) {
    magnitude <- max(abs(weighted))
    if (magnitude == 0 || !is.finite(magnitude)) magnitude else
      magnitude * (magnitude * (sum((weighted / magnitude)^2) / divisor))
  } else {
    scaled_sum_squares(weighted, divisor)
  }
  scalar_in_range(empirical, "empirical noise risk", 0)
  empirical
}

assess_shift_in_units <- function(training, holdout, k, noise_variance, training_file) {
  design <- design_spectrum(training, noise_variance)
  max_k <- design$rank %/% 2L
  if (max_k < 1L) {
    stop("retained rank is ", design$rank,
         ". The angle calculation needs at least two independent directions after the singular-value cutoff.",
         call. = FALSE)
  }
  if (k > max_k) {
    stop("k must be an integer with 2 * k <= retained rank. The retained rank is ",
         design$rank, ". Use k <= ", max_k, ".", call. = FALSE)
  }
  check_retained_risk(training, design, training_file)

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

  empirical <- empirical_holdout_risk(design, holdout, projected)
  upper <- angle_risk(terms, if (is.na(degrees)) 90 else degrees)
  # Keep the reported upper bound above the direct result at roundoff ties.
  c(retained_rank = design$rank, max_angle_degrees = degrees, empirical_noise_risk = empirical,
    empirical_noise_risk_upper = max(empirical, upper))
}

assess_shift <- function(training, holdout, k, noise_variance, training_file) {
  original <- tryCatch(assess_shift_in_units(training, holdout, k, noise_variance, training_file),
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
  tryCatch(assess_shift_in_units(scaled_training, scaled_holdout, k, noise_variance, training_file),
           error = function(error) stop(original))
}

outside_energy_fraction <- function(features, design) {
  magnitude <- max(abs(features))
  if (magnitude == 0) return(NA_real_)
  if (design$rank == design$p) return(0)
  if (design$rank == 0L) return(1)
  normalized <- features / magnitude
  residual <- normalized - tcrossprod(normalized %*% design$v, design$v)
  min(1, sum(residual^2) / sum(normalized^2))
}

compare_batches <- function(training, holdout, baseline, noise_variance, limit, training_file,
                            row_report = FALSE) {
  # Keep the common SVD and projections in range with a lossless change of units.
  magnitude <- max(abs(training), abs(holdout), abs(baseline))
  small <- sqrt(.Machine$double.xmin) / .Machine$double.eps
  if (magnitude > 0 && (magnitude < small || magnitude > 1 / small)) {
    unit <- 2^min(.Machine$double.max.exp - 1L, floor(log2(magnitude)))
    scaled <- lapply(list(training, holdout, baseline), `/`, unit)
    if (unit <= 1 || (all(scaled[[1L]] * unit == training) &&
                      all(scaled[[2L]] * unit == holdout) &&
                      all(scaled[[3L]] * unit == baseline))) {
      training <- scaled[[1L]]
      holdout <- scaled[[2L]]
      baseline <- scaled[[3L]]
    }
  }
  # The direct comparison does not need the spectral risk weights for an angle bound.
  design <- design_spectrum(training, noise_variance = 0)
  design$noise_variance <- noise_variance
  check_retained_risk(training, design, training_file)
  risk <- function(features, stable_mean = FALSE, per_row = FALSE) {
    projected <- if (stable_mean || per_row) features else features / sqrt(nrow(features))
    empirical_holdout_risk(design, features, projected %*% design$v, stable_mean, per_row)
  }
  holdout_risk <- risk(holdout)
  baseline_risk <- risk(baseline)
  near_limit <- function(value) {
    !is.na(limit) && min(value, limit) > 0 &&
      abs(value - limit) / max(value, limit) <= max(8, 2 * design$rank) * .Machine$double.eps
  }
  exceeds_limit <- holdout_risk > limit
  if (near_limit(holdout_risk)) {
    # Recompute near a decision boundary, dividing the sum of squares by
    # the row count directly. Leave the usual estimates intact elsewhere.
    holdout_risk <- risk(holdout, stable_mean = TRUE)
    baseline_risk <- risk(baseline, stable_mean = TRUE)
    exceeds_limit <- if (holdout_risk != limit && near_limit(holdout_risk)) NA else
      holdout_risk > limit
  }
  ratio <- if (baseline_risk > 0) holdout_risk / baseline_risk else NA_real_
  result <- list(holdout_noise_risk = holdout_risk, baseline_noise_risk = baseline_risk,
       noise_risk_difference = holdout_risk - baseline_risk,
       noise_risk_ratio = if (is.finite(ratio)) ratio else NA_real_,
       limit = limit, exceeds_limit = exceeds_limit,
       holdout_outside_energy_fraction = outside_energy_fraction(holdout, design),
       baseline_outside_energy_fraction = outside_energy_fraction(baseline, design),
       retained_rank = design$rank, training_rows = nrow(training),
       holdout_rows = nrow(holdout), baseline_rows = nrow(baseline), features = ncol(training),
       noise_variance = noise_variance)
  if (row_report) {
    attr(result, "row_variances") <- c(risk(holdout, per_row = TRUE), risk(baseline, per_row = TRUE))
  }
  result
}

nonnegative_argument <- function(text, label, underflow_fix) {
  trimmed <- trimws(text, whitespace = "[[:space:]]")
  value <- suppressWarnings(as.numeric(trimmed))
  if (!is.finite(value) || value < 0) {
    stop(label, " must be a finite nonnegative number. Received ",
         encodeString(text, quote = "'"), call. = FALSE)
  }
  if (value == 0 && nonzero_numeric_literal(trimmed)) {
    stop(label, " is too small to represent. ", underflow_fix, call. = FALSE)
  }
  value
}

print_comparison <- function(result, json, details, units, row_path, row_summary) {
  holdout_risk <- sprintf("%.12g", result$holdout_noise_risk)
  limit <- sprintf("%.12g", result$limit)
  rounded_to_same <- !is.na(result$limit) && result$holdout_noise_risk != result$limit &&
    holdout_risk == limit
  if (rounded_to_same) {
    holdout_risk <- sprintf("%.17g", result$holdout_noise_risk)
    limit <- sprintf("%.17g", result$limit)
  }
  if (json || details) {
    values <- vapply(result, function(value) {
      if (is.na(value)) return(if (json) "null" else "NA")
      if (is.logical(value)) return(if (value) "true" else "false")
      trimws(formatC(value, digits = if (json) 17L else 12L, format = "g", decimal.mark = "."))
    }, "")
    if (json) {
      cat("{", paste(sprintf('"%s":%s', names(result), values), collapse = ","), "}\n", sep = "")
    } else {
      if (rounded_to_same) values[c("holdout_noise_risk", "limit")] <- c(holdout_risk, limit)
      cat(sprintf("%s=%s\n", names(result), values), sep = "")
    }
    return(invisible(NULL))
  }
  ratio <- if (is.na(result$noise_risk_ratio)) "unavailable" else sprintf("%.12g", result$noise_risk_ratio)
  cat(sprintf(paste("Average prediction variance from training noise is %s on the holdout",
                    "and %.12g on the baseline (difference %.12g in %s, ratio %s).\n"),
              holdout_risk, result$baseline_noise_risk, result$noise_risk_difference, units, ratio))
  if (!is.na(result$limit) && is.na(result$exceeds_limit)) {
    cat(sprintf("Holdout training-noise risk is too close to the limit of %s to decide. Review the comparison.\n",
                limit))
  } else if (!is.na(result$limit)) {
    outcome <- if (result$exceeds_limit) "exceeds" else "is at or below"
    cat(sprintf("Holdout training-noise risk %s the limit of %s.\n", outcome, limit))
  }
  if (!is.null(row_path)) {
    cat("Wrote row report to ", encodeString(row_path), ".\n", row_summary, "\n", sep = "")
    return(invisible(NULL))
  }
  outside <- result$holdout_outside_energy_fraction
  cat(if (is.na(outside)) "The holdout has zero feature energy.\n" else
    sprintf("Holdout feature energy outside the retained training space is %.12g%%.\n", 100 * outside))
  cat(sprintf("Row counts are %d for training, %d for holdout, and %d for baseline.\n",
              result$training_rows, result$holdout_rows, result$baseline_rows))
}

row_report_fields <- c("Comparison group", "Prediction variance from training noise",
                       "Variance units")

write_row_report <- function(rows, path, format, run_summary) {
  path <- path.expand(path)
  temporary <- tempfile(".row-report-", tmpdir = dirname(path))
  on.exit(unlink(temporary))
  units <- rows[["Variance units"]][1L]
  if (format == "md") rows[["Variance units"]] <- NULL
  columns <- lapply(rows, function(values) {
    if (is.character(values)) values else
      trimws(formatC(values, digits = 12L, format = "g", decimal.mark = "."))
  })
  if (format == "csv") {
    quote_csv <- function(values) paste0('"', gsub('"', '""', values, fixed = TRUE), '"')
    text_columns <- vapply(rows, is.character, FALSE)
    columns[text_columns] <- lapply(columns[text_columns], quote_csv)
    lines <- c(paste(quote_csv(names(rows)), collapse = ","),
               do.call(paste, c(unname(columns), sep = ",")))
  } else {
    escape_cell <- function(values) {
      values <- gsub("&", "&amp;", values, fixed = TRUE)
      values <- gsub("<", "&lt;", values, fixed = TRUE)
      values <- gsub(">", "&gt;", values, fixed = TRUE)
      values <- gsub("\\", "&#92;", values, fixed = TRUE)
      gsub("([][_*~|\x60])", "\\\\\\1", values)
    }
    table_row <- function(columns) {
      paste0("| ", do.call(paste, c(unname(columns), sep = " | ")), " |")
    }
    lines <- c(paste0("Variance units are ", escape_cell(units), ". ", run_summary), "",
               table_row(as.list(escape_cell(names(rows)))),
               table_row(as.list(rep("---", ncol(rows)))),
               table_row(lapply(columns, escape_cell)))
  }
  withCallingHandlers({
    out <- file(temporary, "wb")
    tryCatch({
      if (format == "csv") writeBin(as.raw(c(239L, 187L, 191L)), out)
      writeLines(enc2utf8(lines), out, sep = if (format == "csv") "\r\n" else "\n", useBytes = TRUE)
    }, finally = close(out))
    file.rename(temporary, path)
  }, warning = function(warning) {
    stop("cannot write --rows ", encodeString(path, quote = "'"),
         ". Use a writable output file. ", conditionMessage(warning), call. = FALSE)
  })
}

comparison_main <- function(args, usage) {
  positional <- character()
  options <- list()
  value_options <- c("--baseline", "--limit", "--rows", "--keys", "--response-unit")
  while (length(args)) {
    arg <- args[1L]
    args <- args[-1L]
    if (arg %in% c(value_options, "--json", "--details")) {
      if (!is.null(options[[arg]])) stop(arg, " may only be supplied once.", call. = FALSE)
      options[[arg]] <- TRUE
      if (arg %in% value_options) {
        if (!length(args) || startsWith(args[1L], "--")) {
          stop(arg, " requires ", if (arg %in% c("--baseline", "--rows")) "a FILE." else "a VALUE.",
               call. = FALSE)
        }
        options[[arg]] <- args[1L]
        args <- args[-1L]
      }
    } else if (startsWith(arg, "--")) {
      stop("unknown comparison option ", arg, ". Run with --help.", call. = FALSE)
    } else {
      positional <- c(positional, arg)
    }
  }
  if (isTRUE(options[["--details"]]) && isTRUE(options[["--json"]])) {
    stop("--details and --json cannot be used together. Choose one output format.", call. = FALSE)
  }
  if (length(positional) < 2L || length(positional) > 3L) {
    stop("usage: ", usage, ". Run with --help.", call. = FALSE)
  }
  noise_variance <- if (length(positional) == 3L) {
    nonnegative_argument(positional[3L], "third argument (noise variance)",
                         "Use 0 for zero noise or a representable variance.")
  } else 1
  limit <- if (is.null(options[["--limit"]])) NA_real_ else
    nonnegative_argument(options[["--limit"]], "--limit", "Use 0 or a representable limit.")
  row_path <- options[["--rows"]]
  row_keys <- options[["--keys"]]
  response_unit <- options[["--response-unit"]]
  if (!is.null(row_path)) {
    row_format <- tolower(tools::file_ext(row_path))
    if (!row_format %in% c("csv", "md")) {
      stop("--rows requires an output path ending in .csv or .md.", call. = FALSE)
    }
    if (is.null(row_keys)) stop("--rows requires --keys with the column names to keep.", call. = FALSE)
    row_keys <- trimws(strsplit(paste0(row_keys, ","), ",", fixed = TRUE)[[1L]])
    if (any(!nzchar(row_keys)) || anyDuplicated(tolower(row_keys))) {
      stop("--keys needs distinct, nonempty column names separated by commas.", call. = FALSE)
    }
    reserved <- row_keys[tolower(row_keys) %in% tolower(row_report_fields)]
    if (length(reserved)) {
      stop("--keys name ", encodeString(reserved[1L], quote = "'"),
           " is reserved in the row report. Rename the input key column.", call. = FALSE)
    }
    if (!is.null(response_unit)) {
      response_unit <- trimws(response_unit)
      if (!nzchar(response_unit) || grepl("[\r\n]", response_unit)) {
        stop("--response-unit needs a unit on one line, such as packs.", call. = FALSE)
      }
    }
    inputs <- c(positional[1:2], options[["--baseline"]])
    if (normalizePath(row_path, mustWork = FALSE) %in% normalizePath(inputs, mustWork = FALSE)) {
      stop("--rows would overwrite an input file. Choose a different output path.", call. = FALSE)
    }
  } else if (!is.null(row_keys) || !is.null(response_unit)) {
    stop("--keys and --response-unit are used with --rows.", call. = FALSE)
  }
  training <- read_feature_csv(positional[1L])
  holdout <- read_feature_csv(positional[2L], colnames(training), allow_extra = TRUE, row_keys = row_keys)
  baseline <- read_feature_csv(options[["--baseline"]], colnames(training), allow_extra = TRUE, row_keys = row_keys)
  result <- compare_batches(training, holdout, baseline, noise_variance, limit, positional[1L],
                            row_report = !is.null(row_path))
  units <- if (is.null(response_unit)) "squared response units" else paste0("(", response_unit, ")^2")
  row_summary <- NULL
  if (!is.null(row_path)) {
    keys <- rbind(attr(holdout, "row_keys"), attr(baseline, "row_keys"))
    fields <- list(rep(c("holdout", "baseline"), c(nrow(holdout), nrow(baseline))),
                   attr(result, "row_variances"), units)
    rows <- data.frame(keys, setNames(fields, row_report_fields), check.names = FALSE)
    row_summary <- sprintf("Training noise variance is %.12g. Retained rank is %d.",
                           noise_variance, result$retained_rank)
    write_row_report(rows, row_path, row_format, row_summary)
  }
  json <- isTRUE(options[["--json"]])
  details <- isTRUE(options[["--details"]])
  print_comparison(result, json, details, units, row_path, row_summary)
}

main <- function(args) {
  command <- "Rscript --vanilla scripts/assess-shift.R"
  usage <- paste(command, "TRAIN.csv HOLDOUT.csv K [NOISE_VARIANCE] [--details]")
  comparison_usage <- paste(command,
    "TRAIN.csv HOLDOUT.csv [NOISE_VARIANCE] --baseline FILE [--limit VALUE] [--details | --json]")
  if (any(args %in% c("-h", "--help"))) {
    writeLines(c(
      "Estimate prediction variance from training noise on holdout features.",
      "",
      paste("Usage:", usage),
      paste("Compare:", comparison_usage),
      paste("Weekly report:", command, "--weekly-report ROWS.csv OUTCOMES.csv REPORT.md [--top N]"),
      paste("Example:", command, "examples/line-training.csv examples/line-holdout.csv 1"),
      "",
      "Supply the actual numeric design matrices as UTF-8 CSVs with headers.",
      "Use the units, centering, scaling and encoding from training in both files,",
      "and include the intercept column if the model uses one.",
      'Use decimal points and quote numbers with thousands commas, such as "1,024.5".',
      "",
      "This calculation uses minimum-norm least squares with the default",
      "singular-value cutoff. Ridge and a different cutoff can give different risk.",
      "Use K = 1 to compare the strongest direction in each file. Use a larger K",
      "to compare more leading directions.",
      "K must be a positive integer and 2 * K cannot exceed the retained rank.",
      "",
      "NOISE_VARIANCE is finite and nonnegative (default 1) in squared response",
      "units in either mode. Training noise is assumed independent with common variance.",
      "The angle is measured in the retained training space. The upper bound",
      "covers the training-noise risk for the observed holdout second moment.",
      "",
      "Comparison uses the training feature columns in both batches and skips",
      "extra columns in the holdout and baseline. Omit K in comparison mode.",
      "Use --rows FILE.csv or --rows FILE.md with --keys COL1,COL2 to save",
      "per-row variances with the listed key columns from both batches.",
      "Use --response-unit UNIT to label squared units (for example, packs).",
      "--weekly-report joins saved row variances to forecasts and actuals in packs.",
      "Use .md for a summary and rankings or .csv for all matched rows.",
      "--top sets the size of each Markdown ranking (default 10).",
      "--limit compares the holdout risk to a finite nonnegative variance.",
      "--json prints one comparison record with all fields.",
      "",
      "Use --details for key=value diagnostics. See README.md for limits."
    ))
    return(invisible(NULL))
  }
  if (identical(args[1L], "--weekly-report")) {
    source(file.path(script_dir, "weekly-report.R"), local = TRUE)
    return(weekly_report_main(args[-1L]))
  }
  if ("--baseline" %in% args) return(comparison_main(args, comparison_usage))
  if (any(args %in% c("--rows", "--keys", "--response-unit"))) {
    stop("--rows, --keys and --response-unit require comparison mode with --baseline.", call. = FALSE)
  }
  details <- "--details" %in% args
  args <- args[args != "--details"]
  if (length(args) < 3L || length(args) > 4L) {
    stop("usage: ", usage, ". Run with --help for an example.", call. = FALSE)
  }
  k <- suppressWarnings(as.numeric(args[3L]))
  if (!is.finite(k) || k < 1 || k != floor(k)) {
    stop("third argument k must be a positive integer. Received ",
         encodeString(args[3L], quote = "'"), call. = FALSE)
  }
  noise_variance <- 1
  if (length(args) == 4L) {
    noise_variance <- nonnegative_argument(args[4L], "fourth argument (noise variance)",
                                           "Use 0 for zero noise or a representable variance.")
  }
  training <- read_feature_csv(args[1L])
  holdout <- read_feature_csv(args[2L], expected = colnames(training))
  result <- c(training_rows = nrow(training), holdout_rows = nrow(holdout),
              features = ncol(training), leading_directions = k, noise_variance = noise_variance,
              assess_shift(training, holdout, k, noise_variance, args[1L]))
  if (details) {
    cat(sprintf("%s=%.12g\n", names(result), result), sep = "")
    return(invisible(NULL))
  }
  degrees <- result[["max_angle_degrees"]]
  angle <- if (is.na(degrees)) {
    paste("The leading directions are unresolved in the retained training space.",
          "The bound allows up to 90 degrees.")
  } else {
    sprintf("The largest angle between leading directions in the retained training space is %.12g degrees.",
            degrees)
  }
  cat(sprintf("Average prediction variance from training noise is %.12g on these holdout rows (squared response units).",
              result[["empirical_noise_risk"]]),
      sprintf("The upper bound for that training-noise contribution on these rows is %.12g in squared response units.",
              result[["empirical_noise_risk_upper"]]),
      angle,
      "See README.md for how to interpret these results. Use --details for all fields.", sep = "\n")
}

tryCatch(main(commandArgs(trailingOnly = TRUE)), error = function(error) {
  message("Error: ", conditionMessage(error))
  quit(status = 1L)
})
