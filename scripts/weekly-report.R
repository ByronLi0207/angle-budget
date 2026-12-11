# Export row variances and join them to a retail forecast export in packs.
weekly_key_columns <- c("week_start", "store_id", "sku")
weekly_variance_column <- "Prediction variance from training noise"
weekly_column_aliases <- c(week_start = "week start", store_id = "store id",
                           forecast_packs = "forecast packs", actual_packs = "actual packs")
weekly_group_labels <- c(holdout = "Holdout", baseline = "Baseline")
weekly_reserved_columns <- c(weekly_key_columns, "Group", "forecast_packs", "actual_packs", "error_packs",
                             "Training-noise variance", "Variance units", "Signed error")

weekly_dates <- function(values, day_first = FALSE) {
  values <- trimws(values)
  dates <- rep(as.Date(NA), length(values))
  iso <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", values)
  year_first <- grepl("^[0-9]{4}/[0-9]{2}/[0-9]{2}$", values)
  year_last <- grepl("^[0-9]{1,2}/[0-9]{1,2}/[0-9]{4}$", values)
  dates[iso] <- as.Date(values[iso], "%Y-%m-%d")
  dates[year_first] <- as.Date(values[year_first], "%Y/%m/%d")
  dates[year_last] <- as.Date(values[year_last], if (day_first) "%d/%m/%Y" else "%m/%d/%Y")
  format(dates, "%Y-%m-%d")
}

read_weekly_csv <- function(path, numbers, labels = character(), text_columns = character(),
                            day_first = FALSE) {
  values <- read_feature_csv(path, numbers, allow_extra = TRUE,
                            row_keys = c(weekly_key_columns, labels), report_input = TRUE,
                            text_columns = text_columns, column_aliases = weekly_column_aliases)
  keys <- attr(values, "row_keys")
  lines <- attr(values, "data_lines")
  invalid <- function(row, column, reason) {
    stop(sprintf("%s: line %d, column %s: %s", encodeString(path), lines[row], column, reason),
         call. = FALSE)
  }
  week <- weekly_dates(keys$week_start, day_first)
  bad_date <- match(TRUE, is.na(week))
  if (!is.na(bad_date)) {
    date <- encodeString(trimws(keys$week_start[bad_date]), quote = "'")
    guidance <- if (day_first) {
      "Use YYYY-MM-DD, YYYY/MM/DD, or D/M/YYYY (day first)."
    } else {
      "Use YYYY-MM-DD, YYYY/MM/DD, or M/D/YYYY (month first). Convert day-first dates to YYYY-MM-DD."
    }
    invalid(bad_date, "'week_start'", paste("invalid date", paste0(date, "."), guidance))
  }
  store <- enc2utf8(trimws(keys$store_id))
  sku <- enc2utf8(trimws(keys$sku))
  # The store length keeps the composite key unique even when a key contains a separator.
  join_key <- paste0(week, ":", nchar(store, type = "bytes"), ":", store, sku)
  duplicate <- anyDuplicated(join_key)
  if (duplicate > 0L) {
    first <- match(join_key[duplicate], join_key)
    invalid(duplicate, "'week_start, store_id, sku'",
            sprintf("duplicate key first seen on line %d. Keep one row per week, store, and SKU.", lines[first]))
  }
  list(values = values, keys = keys, join_key = join_key, week = week, invalid = invalid)
}

populated_columns <- function(columns) {
  columns[vapply(columns, function(values) any(nzchar(trimws(values))), FALSE)]
}

weekly_review <- function(rows_path, outcomes_path, keep, group_by, labels, outcomes_day_first = FALSE,
                          outcomes_subset = FALSE) {
  rows <- read_weekly_csv(rows_path, weekly_variance_column, c("Comparison group", "Variance units"))
  outcomes <- read_weekly_csv(outcomes_path, c("forecast_packs", "actual_packs"),
                              text_columns = names(keep), day_first = outcomes_day_first)
  group_order <- match(tolower(trimws(rows$keys[["Comparison group"]])), names(labels))
  bad_group <- match(TRUE, is.na(group_order))
  if (!is.na(bad_group)) {
    rows$invalid(bad_group, "'Comparison group'", "invalid group. Use holdout or baseline from the row report.")
  }
  bad_unit <- match(FALSE, trimws(rows$keys[["Variance units"]]) == "(packs)^2")
  if (!is.na(bad_unit)) {
    rows$invalid(bad_unit, "'Variance units'", "expected (packs)^2. Regenerate the row CSV with --response-unit packs.")
  }
  variance <- rows$values[, weekly_variance_column]
  negative <- match(TRUE, variance < 0)
  if (!is.na(negative)) {
    rows$invalid(negative, encodeString(weekly_variance_column, quote = "'"),
                 "negative variance. Regenerate the row CSV from the original design files.")
  }

  linked <- match(rows$join_key, outcomes$join_key)
  unmatched <- function(source, row, other_path) {
    store <- encodeString(trimws(source$keys$store_id[row]), quote = "'")
    sku <- encodeString(trimws(source$keys$sku[row]), quote = "'")
    guidance <- if (outcomes_day_first) {
      "Check the date order in each export."
    } else {
      "Convert day-first dates to YYYY-MM-DD."
    }
    source$invalid(row, "'week_start, store_id, sku'", sprintf(
      "no matching key in %s for week %s, store %s, and SKU %s. Match all three keys in both CSVs. %s",
      encodeString(other_path), source$week[row], store, sku, guidance
    ))
  }
  included <- !is.na(linked)
  missing_outcome <- match(FALSE, included)
  if (!outcomes_subset && !is.na(missing_outcome)) unmatched(rows, missing_outcome, outcomes_path)
  missing_row <- match(FALSE, seq_along(outcomes$join_key) %in% linked)
  if (!is.na(missing_row)) unmatched(outcomes, missing_row, rows_path)
  linked <- linked[included]
  forecast <- outcomes$values[linked, "forecast_packs"]
  actual <- outcomes$values[linked, "actual_packs"]
  signed_error <- forecast - actual
  overflow <- match(FALSE, is.finite(signed_error))
  if (!is.na(overflow)) {
    outcomes$invalid(linked[overflow], "'forecast_packs, actual_packs'",
                     "absolute error is too large. Check that both counts are in packs.")
  }

  detail <- data.frame(rows$keys[included, weekly_key_columns, drop = FALSE],
                       Group = unname(labels[group_order[included]]),
                       forecast_packs = forecast, actual_packs = actual, error_packs = signed_error,
                       check.names = FALSE)
  detail[["Training-noise variance"]] <- variance[included]
  detail[["Variance units"]] <- "(packs)^2"
  breakdown <- NULL
  if (length(keep)) {
    selected <- attr(outcomes$values, "text_columns")[linked, , drop = FALSE]
    if (!is.null(group_by)) {
      breakdown <- trimws(selected[[group_by]])
      blank <- match("", breakdown)
      if (!is.na(blank)) {
        outcomes$invalid(linked[blank], encodeString(group_by, quote = "'"),
                         "empty group. Fill in a group value, such as Unknown, or choose another --group-by column.")
      }
      selected[[group_by]] <- breakdown
    }
    names(selected) <- unname(keep)
    selected <- populated_columns(selected)
    detail[names(selected)] <- selected
  }
  coverage <- if (outcomes_subset) {
    sprintf("Matched %d of %d row report keys. Excluded %d without outcomes.",
            length(linked), length(included), sum(!included))
  }
  list(detail = detail, week = rows$week[included], group_order = group_order[included],
       breakdown = breakdown, coverage = coverage)
}

weekly_summary <- function(review, breakdown_label = NULL) {
  rows <- review$detail
  week_groups <- unname(split(seq_len(nrow(rows)), paste(review$week, review$group_order)))
  if (!is.null(breakdown_label)) {
    week_groups <- unlist(lapply(week_groups, function(index) {
      values <- review$breakdown[index]
      split(index, match(values, unique(values)))
    }), recursive = FALSE, use.names = FALSE)
  }
  first <- vapply(week_groups, `[`, 1L, 1L)
  absolute_error <- abs(rows$error_packs)
  rmse <- function(index) {
    peak <- max(absolute_error[index])
    if (peak == 0) return(0)
    peak * sqrt(mean((absolute_error[index] / peak)^2))
  }
  error_percentages <- function(index) {
    errors <- rows$error_packs[index]
    actuals <- rows$actual_packs[index]
    # Scale both totals by the same amount to avoid overflow in the sums.
    scale <- max(abs(errors), abs(actuals))
    if (scale == 0) return(c(NA_real_, NA_real_))
    errors <- errors / scale
    total_actual <- sum(actuals / scale)
    net_error <- 100 * (sum(errors) / total_actual)
    wape <- if (total_actual > 0) 100 * (sum(abs(errors)) / total_actual) else NA_real_
    percentages <- c(net_error, wape)
    percentages[!is.finite(percentages)] <- NA_real_
    percentages
  }
  summary <- data.frame(week_start = review$week[first], Group = rows$Group[first], check.names = FALSE)
  if (!is.null(breakdown_label)) {
    names(summary)[1L] <- "Week"
    summary[[breakdown_label]] <- review$breakdown[first]
  }
  summary$Rows <- lengths(week_groups)
  if (is.null(breakdown_label)) {
    variance <- rows[["Training-noise variance"]]
    summary[["Average training-noise variance"]] <- vapply(week_groups, function(i) mean(variance[i]), 0)
  }
  summary$RMSE <- vapply(week_groups, rmse, 0)
  percentages <- vapply(week_groups, error_percentages, numeric(2L))
  if (is.null(breakdown_label)) summary[["Net error (%)"]] <- percentages[1L, ]
  summary[["WAPE (%)"]] <- percentages[2L, ]
  summary
}

weekly_rankings <- function(rows, top, extra_columns) {
  keys <- rows[c("week_start", "Group", "store_id", "sku")]
  ranked <- function(scores, values, label) {
    index <- head(order(scores, decreasing = TRUE, method = "radix"), top)
    table <- keys[index, , drop = FALSE]
    table[[label]] <- values[index]
    selected <- populated_columns(rows[index, extra_columns, drop = FALSE])
    table[names(selected)] <- selected
    table
  }
  variance <- rows[["Training-noise variance"]]
  list("Largest errors" = ranked(abs(rows$error_packs), rows$error_packs, "Signed error"),
       "Largest variances" = ranked(variance, variance, "Training-noise variance"))
}

report_number <- function(values) {
  trimws(formatC(values, digits = 12L, format = "g", decimal.mark = "."))
}

report_csv_lines <- function(rows, format_number = report_number) {
  quote_csv <- function(values) paste0('"', gsub('"', '""', values, fixed = TRUE), '"')
  columns <- lapply(rows, function(values) if (is.character(values)) quote_csv(values) else format_number(values))
  c(paste(quote_csv(names(rows)), collapse = ","), do.call(paste, c(unname(columns), sep = ",")))
}

escape_markdown_cell <- function(values) {
  values <- gsub("&", "&amp;", values, fixed = TRUE)
  values <- gsub("<", "&lt;", values, fixed = TRUE)
  values <- gsub(">", "&gt;", values, fixed = TRUE)
  values <- gsub("\\", "&#92;", values, fixed = TRUE)
  values <- gsub("\n", "&#10;", values, fixed = TRUE)
  gsub("([][_*~|\x60])", "\\\\\\1", values)
}

markdown_table_lines <- function(rows, format_number = report_number) {
  table_row <- function(columns) {
    paste0("| ", do.call(paste, c(unname(columns), sep = " | ")), " |")
  }
  columns <- lapply(rows, function(values) {
    if (is.character(values)) escape_markdown_cell(values) else format_number(values)
  })
  c(table_row(as.list(escape_markdown_cell(names(rows)))),
    table_row(as.list(rep("---", ncol(rows)))), table_row(columns))
}

weekly_markdown_lines <- function(tables, rows_path, outcomes_path, top, labels, coverage) {
  format_number <- function(values) {
    rounded <- round(values, digits = 1L)
    rounded[rounded == 0] <- 0  # Avoid displaying negative zero.
    report_number(rounded)
  }
  lines <- c("# Weekly forecast report", "",
             sprintf("Inputs are %s and %s.", escape_markdown_cell(basename(rows_path)),
                     escape_markdown_cell(basename(outcomes_path))), "",
             if (length(coverage)) c(coverage, ""),
             "Errors are in packs. Variances are in (packs)^2.",
             "Signed error is forecast minus actual. The error list ranks rows by absolute error.",
             "Net error is 100 times the total signed error divided by total actuals for each week and group.",
             "WAPE is 100 times the total absolute error divided by total actuals when total actuals are positive.",
             "With positive total actuals, positive net error means overforecasting. NA marks an undefined percentage.",
             sprintf("Each list shows up to %d rows.", top))
  if (!identical(labels, weekly_group_labels)) {
    lines <- c(lines, sprintf("Batch labels are %s for holdout and %s for baseline.",
                              escape_markdown_cell(labels[1L]), escape_markdown_cell(labels[2L])))
  }
  for (section in names(tables)) {
    lines <- c(lines, "", paste("##", section), "",
               markdown_table_lines(tables[[section]], format_number))
  }
  lines
}

write_report_file <- function(path, format, lines, prefix, cannot_write) {
  temporary <- tempfile(prefix, tmpdir = dirname(path))
  on.exit(unlink(temporary))
  withCallingHandlers({
    out <- file(temporary, "wb")
    tryCatch({
      if (format == "csv") writeBin(as.raw(c(239L, 187L, 191L)), out)
      writeLines(enc2utf8(lines), out, sep = if (format == "csv") "\r\n" else "\n", useBytes = TRUE)
    }, finally = close(out))
    file.rename(temporary, path)
  }, warning = function(warning) cannot_write(paste0(" ", conditionMessage(warning))))
}

write_row_report <- function(rows, path, format, run_summary) {
  path <- path.expand(path)
  lines <- if (format == "csv") report_csv_lines(rows) else {
    units <- rows[["Variance units"]][1L]
    rows[["Variance units"]] <- NULL
    c(paste0("Variance units are ", escape_markdown_cell(units), ". ", run_summary), "",
      markdown_table_lines(rows))
  }
  write_report_file(path, format, lines, ".row-report-", function(reason) {
    stop("cannot write --rows ", encodeString(path, quote = "'"),
         ". Use a writable output file.", reason, call. = FALSE)
  })
}

write_weekly_report <- function(path, format, lines) {
  cannot_write <- function(reason = "") {
    stop("cannot write weekly report to ", encodeString(path, quote = "'"),
         ". Use a writable output file.", reason, call. = FALSE)
  }
  written <- write_report_file(path, format, lines, ".weekly-report-", cannot_write)
  if (!written) cannot_write()
}

weekly_column_label <- function(columns) {
  labels <- tolower(trimws(gsub("[_[:space:]]+", " ", columns)))
  labels <- paste0(toupper(substr(labels, 1L, 1L)), substring(labels, 2L))
  labels[labels == "Forecast run id"] <- "Forecast run ID"
  labels
}

weekly_keep_columns <- function(value) {
  columns <- trimws(strsplit(paste0(value, ","), ",", fixed = TRUE)[[1L]])
  labels <- weekly_column_label(columns)
  if (any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("--keep-columns needs distinct, nonempty column names separated by commas.", call. = FALSE)
  }
  collision <- match(TRUE, labels %in% weekly_column_label(weekly_reserved_columns))
  if (!is.na(collision)) {
    stop("--keep-columns name ", encodeString(columns[collision], quote = "'"),
         " is reserved in the weekly report. Choose a different outcomes column.", call. = FALSE)
  }
  setNames(labels, columns)
}

weekly_report_main <- function(args) {
  if (length(args) < 3L || any(startsWith(args[1:3], "--"))) {
    stop("use --weekly-report ROWS.csv OUTCOMES.csv REPORT.md [OPTIONS] or REPORT.csv [--summary] [OPTIONS]. Run with --help.",
         call. = FALSE)
  }
  options <- list()
  flags <- args[-(1:3)]
  switches <- c("--summary", "--outcomes-day-first", "--outcomes-subset")
  while (length(flags)) {
    flag <- flags[1L]
    if (!flag %in% c(switches, "--top", "--keep-columns", "--group-by",
                     "--holdout-label", "--baseline-label")) {
      stop("unknown weekly report option ", flag, ". Run with --help.", call. = FALSE)
    }
    if (!is.null(options[[flag]])) stop(flag, " may only be supplied once.", call. = FALSE)
    if (flag %in% switches) {
      options[[flag]] <- TRUE
      flags <- flags[-1L]
      next
    }
    if (length(flags) < 2L || startsWith(flags[2L], "--")) {
      stop(flag, " requires a value. Run with --help.", call. = FALSE)
    }
    options[[flag]] <- flags[2L]
    flags <- flags[-(1:2)]
  }
  summary_csv <- isTRUE(options[["--summary"]])
  top <- 10L
  if (!is.null(options[["--top"]])) {
    value <- options[["--top"]]
    top <- suppressWarnings(as.integer(value))
    if (!grepl("^[0-9]+$", value) || is.na(top) || top < 1L) {
      stop("--top must be a positive integer. Use a list size such as 10.", call. = FALSE)
    }
  }
  keep <- if (is.null(options[["--keep-columns"]])) character() else weekly_keep_columns(options[["--keep-columns"]])
  for (flag in intersect(c("--group-by", "--holdout-label", "--baseline-label"), names(options))) {
    value <- options[[flag]]
    if (validUTF8(value)) Encoding(value) <- "UTF-8"
    value <- trimws(value)
    if (!nzchar(value) || grepl("[\r\n]", value)) {
      stop(flag, " needs a nonempty value on one line.", call. = FALSE)
    }
    options[[flag]] <- value
  }
  labels <- weekly_group_labels
  label_flags <- paste0("--", names(labels), "-label")
  supplied <- label_flags %in% names(options)
  labels[supplied] <- unlist(options[label_flags[supplied]], use.names = FALSE)
  if (anyDuplicated(tolower(labels))) {
    stop("--holdout-label and --baseline-label must give the two batches distinct names.", call. = FALSE)
  }
  group_by <- options[["--group-by"]]
  breakdown_label <- NULL
  if (!is.null(group_by)) {
    selected <- match(tolower(group_by), tolower(names(keep)))
    if (!is.na(selected)) group_by <- names(keep)[selected]
    breakdown_label <- weekly_column_label(group_by)
    if (!nzchar(breakdown_label)) breakdown_label <- "Outcome group"
    reserved <- c(weekly_reserved_columns, "Week", "Rows", "RMSE", "WAPE (%)")
    if (summary_csv) reserved <- c(reserved, "Batch", "RMSE (packs)")
    if (breakdown_label %in% weekly_column_label(reserved)) {
      breakdown_label <- paste("Outcome", tolower(breakdown_label))
    }
    keep[group_by] <- breakdown_label
    if (anyDuplicated(unname(keep))) {
      stop("--group-by and --keep-columns select columns with the same report heading. Rename one in the outcomes CSV.",
           call. = FALSE)
    }
  }
  path <- path.expand(args[3L])
  format <- tolower(tools::file_ext(path))
  if (summary_csv && format != "csv") {
    stop("--summary needs an output path ending in .csv.", call. = FALSE)
  }
  if (!(format %in% c("csv", "md"))) {
    stop("weekly report needs an output path ending in .csv or .md.", call. = FALSE)
  }
  if (normalizePath(path, mustWork = FALSE) %in% normalizePath(args[1:2], mustWork = FALSE)) {
    stop("weekly report would overwrite an input file. Choose a different output path.", call. = FALSE)
  }
  review <- weekly_review(args[1L], args[2L], keep, group_by, labels,
                          outcomes_day_first = isTRUE(options[["--outcomes-day-first"]]),
                          outcomes_subset = isTRUE(options[["--outcomes-subset"]]))
  summary <- weekly_summary(review, if (summary_csv) breakdown_label)
  lines <- if (summary_csv) {
    table <- summary[c(names(summary)[1L], "Group", breakdown_label, "Rows", "RMSE", "WAPE (%)")]
    names(table)[c(1L, 2L, ncol(table) - 1L)] <- c("Week", "Batch", "RMSE (packs)")
    report_csv_lines(table)
  } else if (format == "csv") report_csv_lines(review$detail) else {
    tables <- list("Weekly summary" = summary)
    if (!is.null(breakdown_label)) {
      section <- paste("Weekly summary by", escape_markdown_cell(breakdown_label))
      tables[[section]] <- weekly_summary(review, breakdown_label)
    }
    extra_columns <- intersect(unname(keep), names(review$detail))
    tables <- c(tables, weekly_rankings(review$detail, top, extra_columns))
    weekly_markdown_lines(tables, args[1L], args[2L], top, labels, review$coverage)
  }
  write_weekly_report(path, format, lines)
  worst <- which.max(summary$RMSE)
  conclusion <- if (summary_csv) {
    level <- if (is.null(breakdown_label)) " and batch" else paste0(", batch, and ", breakdown_label)
    subgroup <- if (!is.null(breakdown_label)) summary[[breakdown_label]][worst]
    group <- paste(c(summary$Group[worst], subgroup), collapse = ", ")
    sprintf("Highest RMSE by week%s is %s packs (%s, %s), based on %d of %d matched rows.",
            level, report_number(summary$RMSE[worst]), group, summary[[1L]][worst], summary$Rows[worst],
            sum(summary$Rows))
  } else {
    sprintf("Highest RMSE is %s packs (%s, %s) across %d matched rows.",
            report_number(summary$RMSE[worst]), summary$Group[worst], summary$week_start[worst],
            sum(summary$Rows))
  }
  writeLines(enc2utf8(c(conclusion, review$coverage)), useBytes = TRUE)
  cat(if (summary_csv) "Wrote weekly summary to " else "Wrote weekly report to ",
      encodeString(args[3L]), ".\n", sep = "")
}
