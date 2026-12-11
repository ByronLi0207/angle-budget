fit_header_names <- function(headers) {
  tolower(gsub("(*UCP)[_.[:space:]-]+", "", headers, perl = TRUE))
}

fit_promotion_headers <- c("promo", "promotion", "promoflag", "promotionflag", "ispromo", "ispromotion")

match_fit_columns <- function(headers, fields, invalid, assigned = integer()) {
  normalized <- fit_header_names(headers)
  requested <- fit_header_names(fields)
  aliases <- list(fit_promotion_headers,
                  c("temp", "temperature"), c("tempc", "temperaturec"), c("tempf", "temperaturef"))
  positions <- match(fields, headers)
  shared <- fields %in% names(assigned)
  positions[shared] <- assigned[fields[shared]]
  for (field in fields[!is.na(positions)]) {
    duplicates <- which(headers == field)
    if (length(duplicates) > 1L) {
      invalid(csv_column_label(headers, duplicates[2L]), "duplicate exact header. Keep one column or rename the others.")
    }
  }
  # Reserve all exact matches before looking for aliases.
  available <- setdiff(seq_along(headers), positions)
  for (i in which(is.na(positions))) {
    equivalents <- aliases[vapply(aliases, function(group) requested[i] %in% group, logical(1L))]
    matches <- available[normalized[available] %in% c(requested[i], unlist(equivalents))]
    field <- encodeString(fields[i], quote = "'")
    if (!length(matches)) {
      invalid(field, paste0("missing required column. Add a column named ", field, " to the export."))
    }
    if (length(matches) > 1L) {
      candidates <- csv_column_label(headers, matches)
      invalid(candidates[1L], paste0("ambiguous headers for ", field, " in columns ",
                                     paste(candidates, collapse = ", "),
                                     ". Use the exact column name for the intended column or remove the extra aliases."))
    }
    positions[i] <- matches
  }
  duplicate <- anyDuplicated(positions)
  if (duplicate) {
    position <- positions[duplicate]
    requested <- encodeString(fields[positions == position], quote = "'")
    invalid(csv_column_label(headers, position),
            paste0("this header matches more than one required column (", paste(requested, collapse = ", "),
                   "). Provide separate columns with those exact names."))
  }
  setNames(positions, fields)
}

fit_boolean <- function(values, decimal_comma = FALSE) {
  lookup <- c(true = 1, t = 1, yes = 1, pass = 1, false = 0, f = 0, no = 0, fail = 0)
  flags <- unname(lookup[tolower(trimws(values))])
  missing <- is.na(flags)
  numeric <- fit_numeric(values[missing], decimal_comma)
  numeric[!numeric %in% c(0, 1)] <- NA_real_
  flags[missing] <- numeric
  flags
}

fit_numeric <- function(values, decimal_comma = FALSE) {
  values <- trimws(values)
  percent <- endsWith(values, "%")
  values[percent] <- trimws(sub("%$", "", values[percent]))
  mantissa <- if (decimal_comma) {
    "(?:[0-9]+(?:,[0-9]+)?|,[0-9]+)"
  } else {
    "(?:(?:[1-9][0-9]{0,2}(?:,[0-9]{3})+|[0-9]+)(?:\\.[0-9]*)?|\\.[0-9]+)"
  }
  number <- paste0("^[-+]?", mantissa, "(?:[Ee][-+]?[0-9]+)?$")
  valid <- grepl(number, values, perl = TRUE)
  parsed <- rep(NA_real_, length(values))
  parsed[valid] <- as.numeric(gsub(",", if (decimal_comma) "." else "", values[valid], fixed = TRUE))
  # A percent sign specifies a fraction in the fitted units.
  parsed[percent] <- parsed[percent] / 100
  nonzero <- grepl("^[-+]?[0-9,.]*[1-9]", values)
  parsed[!is.na(parsed) & parsed == 0 & nonzero] <- NA_real_
  parsed
}

fit_timestamps <- function(values) {
  timestamps <- trimws(values)
  time_pattern <- "^[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}"
  zone_pattern <- "(Z|[+-]([01][0-9]|2[0-3]):[0-5][0-9])"
  valid_format <- grepl(paste0(time_pattern, "(\\.[0-9]+)?", zone_pattern, "$"), timestamps)
  timestamps[!valid_format] <- NA_character_

  whole_seconds <- substr(timestamps, 1L, 19L)
  time_format <- "%Y-%m-%dT%H:%M:%S"
  parsed <- as.POSIXct(whole_seconds, format = time_format, tz = "UTC")
  # Validate the local calendar and clock before applying the offset.
  rolled_over <- which(format(parsed, time_format, tz = "UTC") != whole_seconds)
  parsed[rolled_over] <- NA

  suffix <- substring(timestamps, 20L)
  zone <- sub("^\\.[0-9]+", "", suffix)
  zone[which(zone == "Z")] <- "+00:00"
  offset_sign <- ifelse(startsWith(zone, "-"), -1, 1)
  offset_hours <- as.integer(substr(zone, 2L, 3L))
  offset_minutes <- as.integer(substr(zone, 5L, 6L))
  offset_seconds <- offset_sign * (3600 * offset_hours + 60 * offset_minutes)
  fraction <- sub("[Z+-].*$", "", suffix)
  fraction[which(fraction == "")] <- "0"
  parsed - offset_seconds + as.numeric(fraction)
}

read_fit_batch <- function(path, fit, keys = character(), decimal_comma = FALSE, separator = ",") {
  invalid_csv <- function(line, column, reason) {
    stop(sprintf("%s: line %d, column %s: %s", encodeString(path), line, column, reason),
         call. = FALSE)
  }
  lines <- read_csv_lines(path, invalid_csv, separator)
  nonblank <- which(nzchar(trimws(lines)))
  if (!length(nonblank)) invalid_csv(1L, 1L, "missing CSV header. Add a row with column names.")
  read_record <- function(line) {
    end <- line
    text <- lines[line]
    repeat {
      fields <- parse_csv_record(text, line, invalid_csv, keep_spaces = TRUE,
                                 allow_incomplete = end < length(lines), separator = separator)
      if (!is.null(fields)) return(list(fields = fields, end = end))
      end <- end + 1L
      text <- paste(text, lines[end], sep = "\n")
    }
  }
  header_line <- nonblank[1L]
  header <- read_record(header_line)
  headers <- header$fields
  candidates <- nonblank[nonblank > header$end]
  # In a one-column export a blank record is a missing field.
  if (length(headers) == 1L && header$end < length(lines)) {
    candidates <- seq.int(header$end + 1L, length(lines))
  }
  if (!length(candidates)) invalid_csv(header$end + 1L, 1L, "add at least one data row after the header.")
  records <- vector("list", length(candidates))
  data_lines <- integer(length(candidates))
  count <- 0L
  end <- header$end
  for (line in candidates) {
    if (line <= end) next
    record <- read_record(line)
    check_csv_width(record$fields, headers, line, invalid_csv, separator)
    count <- count + 1L
    records[[count]] <- record$fields
    data_lines[count] <- line
    end <- record$end
  }
  data_lines <- data_lines[seq_len(count)]
  csv <- as.data.frame(do.call(rbind, records[seq_len(count)]), stringsAsFactors = FALSE)
  invalid <- function(column, reason, row) {
    invalid_csv(data_lines[row], csv_column_label(headers, match(column, headers)), reason)
  }

  terms <- stats::delete.response(stats::terms(fit))
  predictors <- union(all.vars(terms), all.vars(fit$call$offset))
  invalid_header <- function(column, reason) invalid_csv(header_line, column, reason)
  # A reporting key must not change which column feeds the model.
  predictor_positions <- match_fit_columns(headers, predictors, invalid_header)
  key_positions <- match_fit_columns(headers, keys, invalid_header, assigned = predictor_positions)
  positions <- c(predictor_positions, key_positions[!names(key_positions) %in% predictors])
  columns <- setNames(headers[positions], names(positions))
  data <- csv[, predictor_positions, drop = FALSE]
  names(data) <- predictors
  key_data <- csv[, key_positions, drop = FALSE]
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
    training <- fit[["model"]][[predictor]]
    if (!is.null(levels)) {
      labels <- levels[match(values, levels)]
      missing <- is.na(labels)
      labels[missing] <- levels[match(trimws(values[missing]), levels)]
      level_boolean <- fit_boolean(levels)
      if (length(levels) == 2L && setequal(level_boolean, c(0, 1))) {
        missing <- is.na(labels)
        labels[missing] <- levels[match(fit_boolean(values[missing], decimal_comma), level_boolean)]
      }
      bad <- match(TRUE, is.na(labels))
      if (!is.na(bad)) {
        invalid(columns[[predictor]],
                paste0("unknown or missing fitted level ", encodeString(values[bad], quote = "'"),
                       ". Use a fitted level such as ", encodeString(levels[1L], quote = "'"), "."), bad)
      }
      data[[predictor]] <- factor(labels, levels = levels, ordered = identical(fitted_class, "ordered"))
    } else if (identical(fitted_class, "logical")) {
      logical_values <- fit_boolean(values, decimal_comma)
      bad <- match(TRUE, is.na(logical_values))
      if (!is.na(bad)) invalid(columns[[predictor]], "use TRUE/FALSE, pass/fail or 1/0.", bad)
      data[[predictor]] <- as.logical(logical_values)
    } else if (inherits(training, "Date")) {
      dates <- trimws(values)
      valid_format <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", dates)
      dates[!valid_format] <- NA_character_
      parsed_dates <- as.Date(dates, format = "%Y-%m-%d")
      bad <- match(TRUE, is.na(parsed_dates))
      if (!is.na(bad)) {
        invalid(columns[[predictor]], "use a valid calendar date in YYYY-MM-DD format, such as 2026-06-07.", bad)
      }
      data[[predictor]] <- parsed_dates
    } else if (inherits(training, "POSIXct")) {
      parsed_times <- fit_timestamps(values)
      bad <- match(TRUE, is.na(parsed_times))
      if (!is.na(bad)) {
        invalid(columns[[predictor]],
                paste("use a valid timestamp in YYYY-MM-DDTHH:MM:SSZ format or with a signed HH:MM offset.",
                      "Fractional seconds are allowed, as in 2026-12-08T00:07:30.500-08:00."), bad)
      }
      attr(parsed_times, "tzone") <- attr(training, "tzone")
      data[[predictor]] <- parsed_times
    } else if (!identical(fitted_class, "character")) {
      numbers <- fit_numeric(values, decimal_comma)
      if (is.null(training) && identical(fitted_class, "numeric") &&
          predictor %in% colnames(fit[["x"]])) {
        training <- fit[["x"]][, predictor]
      }
      binary <- is.numeric(training) && length(training) && all(training %in% c(0, 1))
      if (binary) {
        missing <- is.na(numbers)
        numbers[missing] <- fit_boolean(values[missing], decimal_comma)
      }
      bad <- match(FALSE, is.finite(numbers))
      if (!is.na(bad)) {
        field <- trimws(values[bad])
        reason <- if (tolower(field) %in% c("", "na", "n/a")) {
          "missing value. Supply the original number or remove the incomplete row."
        } else if (decimal_comma) {
          paste('use a finite decimal such as "12,5", with no grouping.',
                "Quote fields that contain a comma and include digits after the decimal mark.")
        } else if (grepl(",", field, fixed = TRUE)) {
          paste("use a decimal point, such as 12.5. If a comma groups thousands,",
                'write groups of three digits and quote the field, such as "1,024.5".')
        } else if (binary) {
          "use a finite number in the fitted units or a binary label such as TRUE/FALSE."
        } else {
          "use a finite number in the fitted units with a decimal point, such as 12.5."
        }
        invalid(columns[[predictor]], reason, bad)
      }
      data[[predictor]] <- numbers
    }
  }
  list(data = data, keys = key_data, columns = columns, lines = data_lines,
       predictor_positions = predictor_positions)
}
