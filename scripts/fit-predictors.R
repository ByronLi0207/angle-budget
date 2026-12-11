fit_header_names <- function(headers) {
  tolower(gsub("[_.[:space:]-]+", "", headers))
}

fit_promotion_headers <- c("promo", "promotion", "promoflag", "promotionflag", "ispromo", "ispromotion")

match_fit_columns <- function(headers, fields, invalid) {
  normalized <- fit_header_names(headers)
  requested <- fit_header_names(fields)
  aliases <- list(fit_promotion_headers,
                  c("temp", "temperature"), c("tempc", "temperaturec"), c("tempf", "temperaturef"))
  positions <- match(fields, headers)
  for (field in fields[!is.na(positions)]) {
    if (sum(headers == field) > 1L) invalid(field, "this header appears more than once.")
  }
  # Reserve all exact matches before looking for aliases.
  available <- setdiff(seq_along(headers), positions)
  for (i in which(is.na(positions))) {
    equivalents <- aliases[vapply(aliases, function(group) requested[i] %in% group, logical(1L))]
    matches <- available[normalized[available] %in% c(requested[i], unlist(equivalents))]
    if (!length(matches)) invalid(fields[i], "missing required column.")
    if (length(matches) > 1L) {
      invalid(fields[i], paste0("ambiguous headers ", paste(encodeString(headers[matches], quote = "'"),
                                                            collapse = ", "),
                                ". Use the exact column name."))
    }
    positions[i] <- matches
  }
  duplicate <- anyDuplicated(positions)
  if (duplicate) {
    invalid(fields[duplicate], paste0("the header ", encodeString(headers[positions[duplicate]], quote = "'"),
                                      " also matches another required column. Use the exact column names."))
  }
  setNames(positions, fields)
}

fit_boolean <- function(values) {
  lookup <- c(true = 1, t = 1, yes = 1, pass = 1, false = 0, f = 0, no = 0, fail = 0)
  flags <- unname(lookup[tolower(trimws(values))])
  missing <- is.na(flags)
  numeric <- fit_numeric(values[missing])
  numeric[!numeric %in% c(0, 1)] <- NA_real_
  flags[missing] <- numeric
  flags
}

fit_numeric <- function(values) {
  values <- trimws(values)
  percent <- endsWith(values, "%")
  values[percent] <- trimws(sub("%$", "", values[percent]))
  integer <- "(?:[1-9][0-9]{0,2}(?:,[0-9]{3})+|[0-9]+)"
  number <- paste0("^[-+]?(?:", integer, "(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][-+]?[0-9]+)?$")
  valid <- grepl(number, values, perl = TRUE)
  parsed <- rep(NA_real_, length(values))
  parsed[valid] <- as.numeric(gsub(",", "", values[valid], fixed = TRUE))
  # A percent sign specifies a fraction in the fitted units.
  parsed[percent] <- parsed[percent] / 100
  nonzero <- grepl("^[-+]?[0-9,.]*[1-9]", values)
  parsed[!is.na(parsed) & parsed == 0 & nonzero] <- NA_real_
  parsed
}

read_fit_batch <- function(path, fit, keys = character()) {
  invalid <- function(column, reason, row = NULL) {
    where <- if (is.null(row)) "" else paste0("row ", row, ", ")
    stop(encodeString(path), ": ", where, "column ", encodeString(column, quote = "'"),
         ": ", reason, call. = FALSE)
  }
  csv <- tryCatch(withCallingHandlers({
    lines <- readLines(path, encoding = "UTF-8")
    if (!length(lines) || !all(validUTF8(lines))) stop("use a nonempty UTF-8 CSV.", call. = FALSE)
    if (startsWith(lines[1L], "\ufeff")) lines[1L] <- substring(lines[1L], 2L)
    read_records <- function(skip_blank) {
      read.csv(text = lines, header = FALSE, fill = FALSE, colClasses = "character",
               encoding = "UTF-8", na.strings = character(), blank.lines.skip = skip_blank)
    }
    records <- read_records(TRUE)
    # An empty record after a one-column header is a missing field.
    if (ncol(records) == 1L && any(trimws(lines) %in% c("", '""'))) {
      first <- match(TRUE, nzchar(trimws(lines)))
      lines <- lines[seq.int(first, length(lines))]
      records <- read_records(FALSE)
    }
    records
  }, warning = function(warning) {
    reason <- conditionMessage(warning)
    if (startsWith(reason, "incomplete final line found on")) invokeRestart("muffleWarning")
    stop(reason, call. = FALSE)
  }), error = function(error) {
    invalid("CSV", conditionMessage(error))
  })
  if (nrow(csv) < 2L) invalid("CSV", "add at least one data row after the header.")
  headers <- unname(vapply(csv, `[`, character(1L), 1L))
  csv <- csv[-1L, , drop = FALSE]
  rownames(csv) <- NULL

  terms <- stats::delete.response(stats::terms(fit))
  predictors <- union(all.vars(terms), all.vars(fit$call$offset))
  positions <- match_fit_columns(headers, union(predictors, keys), invalid)
  columns <- setNames(headers[positions], names(positions))
  data <- csv[, positions[predictors], drop = FALSE]
  names(data) <- predictors
  key_data <- csv[, positions[keys], drop = FALSE]
  names(key_data) <- keys

  for (key in keys) {
    bad <- match(TRUE, !nzchar(trimws(key_data[[key]])))
    if (!is.na(bad)) invalid(columns[[key]], "supply a nonempty row key.", bad)
  }
  classes <- attr(terms, "dataClasses")
  for (predictor in predictors) {
    values <- data[[predictor]]
    levels <- fit$xlevels[[predictor]]
    fitted_class <- unname(classes[predictor])
    if (!is.null(levels)) {
      labels <- levels[match(values, levels)]
      missing <- is.na(labels)
      labels[missing] <- levels[match(trimws(values[missing]), levels)]
      level_boolean <- fit_boolean(levels)
      if (length(levels) == 2L && setequal(level_boolean, c(0, 1))) {
        missing <- is.na(labels)
        labels[missing] <- levels[match(fit_boolean(values[missing]), level_boolean)]
      }
      bad <- match(TRUE, is.na(labels))
      if (!is.na(bad)) {
        invalid(columns[[predictor]],
                paste("unknown or missing fitted level", encodeString(values[bad], quote = "'")), bad)
      }
      data[[predictor]] <- factor(labels, levels = levels, ordered = identical(fitted_class, "ordered"))
    } else if (identical(fitted_class, "logical")) {
      logical_values <- fit_boolean(values)
      bad <- match(TRUE, is.na(logical_values))
      if (!is.na(bad)) invalid(columns[[predictor]], "use TRUE/FALSE, pass/fail or 1/0.", bad)
      data[[predictor]] <- as.logical(logical_values)
    } else if (!identical(fitted_class, "character")) {
      numbers <- fit_numeric(values)
      training <- fit[["model"]][[predictor]]
      if (is.null(training) && identical(fitted_class, "numeric") &&
          predictor %in% colnames(fit[["x"]])) {
        training <- fit[["x"]][, predictor]
      }
      binary <- is.numeric(training) && length(training) && all(training %in% c(0, 1))
      if (binary || fit_header_names(predictor) %in% fit_promotion_headers) {
        missing <- is.na(numbers)
        numbers[missing] <- fit_boolean(values[missing])
      }
      bad <- match(FALSE, is.finite(numbers))
      if (!is.na(bad)) invalid(columns[[predictor]], "use a finite number in the fitted units.", bad)
      data[[predictor]] <- numbers
    }
  }
  list(data = data, keys = key_data, columns = columns)
}
