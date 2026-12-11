# Assess mean-response uncertainty directly from a saved lm or glm fit.
read_batch_fit <- function(path) {
  fit <- tryCatch(readRDS(path), error = function(error) {
    stop(encodeString(path), ": cannot read the fitted model. Use saveRDS(fit, file). ",
         conditionMessage(error), call. = FALSE)
  })
  if (!inherits(fit, "lm") || inherits(fit, "mlm")) {
    stop(encodeString(path), ": use a saved lm or glm fit with one response.", call. = FALSE)
  }
  if (is.null(fit$qr) || is.null(fit$terms) || fit$rank < 1L ||
      fit$rank != length(fit$coefficients) || any(!is.finite(fit$coefficients))) {
    stop(encodeString(path), ": use a full-rank fit with its QR decomposition saved.", call. = FALSE)
  }
  if (inherits(fit, "glm") && !isTRUE(fit$converged)) {
    stop(encodeString(path), ": the glm did not converge. Check the fit before predicting.", call. = FALSE)
  }
  fit
}

score_fit_batch <- function(path, fit, keys, decimal_comma = FALSE, separator = ",") {
  batch <- read_fit_batch(path, fit, keys, decimal_comma, separator)
  positions <- batch$predictor_positions
  columns <- sprintf("%d (%s)", positions, encodeString(batch$columns[names(positions)], quote = "'"))
  invalid_prediction <- function(reason, row = NULL) {
    location <- c(if (length(row)) paste("line", batch$lines[row]),
                  if (length(columns)) {
                    paste(if (length(columns) == 1L) "column" else "columns", paste(columns, collapse = ", "))
                  })
    if (length(location)) reason <- paste0(paste(location, collapse = ", "), ": ", reason)
    stop(encodeString(path), ": ", reason, call. = FALSE)
  }
  prediction_warning <- NULL
  prediction <- tryCatch(withCallingHandlers(
    stats::predict(fit, newdata = batch$data, type = "response", se.fit = TRUE),
    warning = function(warning) {
      if (is.null(prediction_warning)) prediction_warning <<- conditionMessage(warning)
      invokeRestart("muffleWarning")
    }),
    error = function(error) {
      row <- if (nrow(batch$data) == 1L) 1L else NULL
      invalid_prediction(paste("cannot predict with the saved fit. Check the formula and fitted units.",
                               conditionMessage(error)), row)
    }
  )
  batch$mean <- as.numeric(prediction$fit)
  batch$se <- as.numeric(prediction$se.fit)
  batch$variance <- batch$se^2
  if (length(batch$mean) != nrow(batch$data) || length(batch$variance) != nrow(batch$data)) {
    invalid_prediction("the saved fit did not return one mean and standard error for each input row.")
  }
  bad <- which(!is.finite(batch$mean) | !is.finite(batch$variance) |
                 (batch$se != 0 & batch$variance == 0))
  if (length(bad)) {
    reason <- paste("the predicted mean or variance is unavailable.",
                    "Use input values within the range used by the fitted formula and check the fitted units.")
    if (!is.null(prediction_warning)) reason <- paste0(reason, " R reported: ", prediction_warning, ".")
    invalid_prediction(reason, head(bad, 1L))
  }
  if (!is.null(prediction_warning)) {
    row <- if (nrow(batch$data) == 1L) 1L else NULL
    invalid_prediction(paste("check the fit and prediction inputs.", prediction_warning), row)
  }
  batch
}

fit_batch_comparison <- function(variance, regular, limit) {
  if (is.null(regular)) {
    headline <- sprintf("Batch mean prediction variance is %s.", report_number(mean(variance)))
  } else {
    promotion_mean <- mean(variance)
    regular_mean <- mean(regular)
    ratio <- promotion_mean / regular_mean
    headline <- if (regular_mean == 0) {
      "Regular mean variance is zero, so the batch variance ratio is unavailable."
    } else if (!is.finite(ratio)) {
      "The batch variance ratio exceeds the supported numeric range."
    } else if (ratio == 0 && promotion_mean > 0) {
      "The batch variance ratio is below the supported positive numeric range."
    } else {
      sprintf("Promotion batch variance is %sx regular.", report_number(ratio))
    }
  }
  if (is.null(limit) && is.null(regular)) return(list(headline = headline))
  source <- if (is.null(limit)) "regular maximum" else "specified limit"
  if (is.null(limit)) limit <- max(regular)
  # Identical rows in different batches can round differently in predict().
  above_limit <- variance > limit
  higher <- variance[above_limit]
  above_limit[above_limit] <- (higher - limit) / higher > 8 * .Machine$double.eps
  threshold <- report_number(limit)
  if (any(report_number(variance[above_limit]) == threshold)) {
    threshold <- model_input_number(limit)
  }
  group <- if (is.null(regular)) "" else " promotion"
  headline <- paste(headline, sprintf("Flag %d of %d%s rows above %s (%s).",
                                      sum(above_limit), length(variance), group, threshold, source))
  list(headline = headline, above_limit = above_limit)
}

fit_batch_main <- function(args) {
  paths <- character()
  options <- list()
  switches <- c("--decimal-comma", "--include-mean", "--include-flags", "--semicolon")
  while (length(args)) {
    arg <- args[1L]
    args <- args[-1L]
    if (arg %in% c("--baseline", "--limit", "--keys", "--rows", switches)) {
      if (!is.null(options[[arg]])) stop(arg, " may only be supplied once.", call. = FALSE)
      if (arg %in% switches) {
        options[[arg]] <- TRUE
        next
      }
      if (!length(args) || !nzchar(args[1L]) || startsWith(args[1L], "--")) {
        stop(arg, " needs a value.", call. = FALSE)
      }
      options[[arg]] <- args[1L]
      args <- args[-1L]
    } else if (startsWith(arg, "--")) {
      stop("unknown saved fit option ", arg, ". Run with --help.", call. = FALSE)
    } else {
      paths <- c(paths, arg)
    }
  }
  if (length(paths) != 2L || any(!nzchar(paths))) {
    stop("--fit needs FIT.rds and BATCH.csv. Run with --help.", call. = FALSE)
  }
  row_path <- options[["--rows"]]
  if (!is.null(row_path)) {
    row_path <- path.expand(row_path)
    if (tolower(tools::file_ext(row_path)) != "csv") {
      stop("--fit --rows needs an output path ending in .csv.", call. = FALSE)
    }
    inputs <- path.expand(c(paths, options[["--baseline"]]))
    if (normalizePath(row_path, mustWork = FALSE) %in% normalizePath(inputs, mustWork = FALSE)) {
      stop("--rows would overwrite an input file. Choose a different output path.", call. = FALSE)
    }
  }
  limit <- options[["--limit"]]
  if (!is.null(limit)) {
    limit <- nonnegative_argument(limit, "--limit", "Use 0 or a representable limit.")
  }
  keys <- character()
  include_mean <- isTRUE(options[["--include-mean"]])
  include_flags <- isTRUE(options[["--include-flags"]])
  if (include_flags && is.null(limit) && is.null(options[["--baseline"]])) {
    stop("--include-flags needs --baseline or --limit to set the variance threshold.", call. = FALSE)
  }
  fields <- c("Row", "Prediction variance", "predict() se.fit")
  if (include_mean) fields <- c(fields, "Predicted mean")
  if (include_flags) fields <- c(fields, "Above variance limit")
  if (!is.null(options[["--keys"]])) {
    keys <- trimws(strsplit(paste0(options[["--keys"]], ","), ",", fixed = TRUE)[[1L]])
    if (!length(keys) || any(!nzchar(keys)) || anyDuplicated(tolower(keys)) ||
        any(grepl("[\r\n]", keys))) {
      stop("--keys needs distinct, nonempty column names separated by commas.", call. = FALSE)
    }
    if (any(tolower(keys) %in% tolower(fields))) {
      stop("--keys cannot use a name reserved for the saved fit report.", call. = FALSE)
    }
  }
  fit <- read_batch_fit(path.expand(paths[1L]))
  decimal_comma <- isTRUE(options[["--decimal-comma"]])
  separator <- if (isTRUE(options[["--semicolon"]])) ";" else ","
  batch <- score_fit_batch(path.expand(paths[2L]), fit, keys, decimal_comma, separator)
  regular <- if (is.null(options[["--baseline"]])) NULL else
    score_fit_batch(path.expand(options[["--baseline"]]), fit, character(), decimal_comma, separator)

  used_columns <- function(label, columns) {
    mapping <- if (length(columns)) {
      paste(names(columns), "<-", encodeString(unname(columns), quote = "'"), collapse = ", ")
    } else "none (intercept-only fit)"
    paste0(label, " columns used: ", mapping, ".")
  }
  rows <- data.frame(Row = seq_along(batch$variance), batch$keys, check.names = FALSE)
  rows[[fields[2L]]] <- batch$variance
  rows[[fields[3L]]] <- batch$se
  if (include_mean) rows[["Predicted mean"]] <- batch$mean
  comparison <- fit_batch_comparison(batch$variance, regular$variance, limit)
  if (include_flags) rows[["Above variance limit"]] <- ifelse(comparison$above_limit, "Yes", "No")
  mappings <- if (is.null(regular)) used_columns("Batch", batch$columns) else
    c(used_columns("Promotion", batch$columns), used_columns("Regular", regular$columns))
  output <- c(comparison$headline, paste(mappings, collapse = " "), "",
              markdown_table_lines(rows, model_input_number))
  if (!is.null(row_path)) {
    cannot_write <- function(reason = "") {
      stop("cannot write --rows ", encodeString(row_path, quote = "'"),
           ". Use a writable output file.", reason, call. = FALSE)
    }
    lines <- report_csv_lines(rows, model_input_number)
    if (!write_report_file(row_path, "csv", lines, ".fit-rows-", cannot_write)) cannot_write()
    output <- c(output, paste0("Wrote saved fit row report to ", row_path, "."))
  }
  # Keep UTF-8 identifiers intact when the console uses another encoding.
  writeLines(enc2utf8(output), useBytes = TRUE)
}
