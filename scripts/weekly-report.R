# Join saved row variances to a retail forecast export in packs.
weekly_key_columns <- c("week_start", "store_id", "sku")
weekly_variance_column <- "Prediction variance from training noise"

weekly_dates <- function(values) {
  values <- trimws(values)
  dates <- rep(as.Date(NA), length(values))
  iso <- grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", values)
  year_first <- grepl("^[0-9]{4}/[0-9]{2}/[0-9]{2}$", values)
  month_first <- grepl("^[0-9]{1,2}/[0-9]{1,2}/[0-9]{4}$", values)
  dates[iso] <- as.Date(values[iso], "%Y-%m-%d")
  dates[year_first] <- as.Date(values[year_first], "%Y/%m/%d")
  dates[month_first] <- as.Date(values[month_first], "%m/%d/%Y")
  format(dates, "%Y-%m-%d")
}

read_weekly_csv <- function(path, numbers, labels = character()) {
  values <- read_feature_csv(path, numbers, allow_extra = TRUE,
                            row_keys = c(weekly_key_columns, labels), report_input = TRUE)
  keys <- attr(values, "row_keys")
  lines <- attr(values, "data_lines")
  invalid <- function(row, column, reason) {
    stop(sprintf("%s: line %d, column %s: %s", encodeString(path), lines[row], column, reason),
         call. = FALSE)
  }
  week <- weekly_dates(keys$week_start)
  bad_date <- match(TRUE, is.na(week))
  if (!is.na(bad_date)) {
    invalid(bad_date, "'week_start'",
            "invalid date. Use a calendar date as YYYY-MM-DD, YYYY/MM/DD, or M/D/YYYY (month first).")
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

weekly_review <- function(rows_path, outcomes_path, top) {
  rows <- read_weekly_csv(rows_path, weekly_variance_column, c("Comparison group", "Variance units"))
  outcomes <- read_weekly_csv(outcomes_path, c("forecast_packs", "actual_packs"))
  groups <- c(holdout = "Promotion", baseline = "Regular")
  group <- unname(groups[tolower(trimws(rows$keys[["Comparison group"]]))])
  bad_group <- match(TRUE, is.na(group))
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
  missing_outcome <- match(TRUE, is.na(linked))
  join_columns <- "'week_start, store_id, sku'"
  if (!is.na(missing_outcome)) {
    rows$invalid(missing_outcome, join_columns,
                 paste0("no matching key in ", encodeString(outcomes_path), ". Match all three keys in both CSVs."))
  }
  missing_row <- match(FALSE, seq_along(outcomes$join_key) %in% linked)
  if (!is.na(missing_row)) {
    outcomes$invalid(missing_row, join_columns,
                     paste0("no matching key in ", encodeString(rows_path), ". Match all three keys in both CSVs."))
  }
  error <- abs(outcomes$values[linked, "forecast_packs"] - outcomes$values[linked, "actual_packs"])
  overflow <- match(FALSE, is.finite(error))
  if (!is.na(overflow)) {
    outcomes$invalid(linked[overflow], "'forecast_packs, actual_packs'",
                     "absolute error is too large. Check that both counts are in packs.")
  }

  week_groups <- unname(split(seq_along(group), paste(rows$week, group)))
  first <- vapply(week_groups, `[`, 1L, 1L)
  rmse <- function(index) {
    peak <- max(error[index])
    if (peak == 0) return(0)
    peak * sqrt(mean((error[index] / peak)^2))
  }
  summary <- data.frame(week_start = rows$week[first], Group = group[first],
                        Rows = lengths(week_groups), check.names = FALSE)
  summary[["Average training-noise variance"]] <- vapply(week_groups, function(i) mean(variance[i]), 0)
  summary$RMSE <- vapply(week_groups, rmse, 0)

  keys <- rows$keys[weekly_key_columns]
  keys$Group <- group
  keys <- keys[c("week_start", "Group", "store_id", "sku")]
  ranked <- function(values, label) {
    index <- head(order(values, decreasing = TRUE, method = "radix"), top)
    table <- keys[index, , drop = FALSE]
    table[[label]] <- values[index]
    table
  }
  list("Weekly summary" = summary, "Largest errors" = ranked(error, "Absolute error"),
       "Largest variances" = ranked(variance, "Training-noise variance"))
}

weekly_number <- function(values) {
  trimws(formatC(values, digits = 12L, format = "g", decimal.mark = "."))
}

weekly_csv_lines <- function(tables, details) {
  columns <- c("Section", "week_start", "Group", "store_id", "sku", "Measure", "Value")
  metadata <- cbind("Report details", "", "", "", "", names(details), unname(details))
  records <- list(metadata)
  for (section in names(tables)) {
    table <- tables[[section]]
    numbers <- table[vapply(table, is.numeric, FALSE)]
    values <- as.vector(t(do.call(cbind, lapply(numbers, weekly_number))))
    index <- rep(seq_len(nrow(table)), each = length(numbers))
    store <- if (is.null(table$store_id)) "" else table$store_id[index]
    sku <- if (is.null(table$sku)) "" else table$sku[index]
    records[[length(records) + 1L]] <- cbind(section, table$week_start[index], table$Group[index],
                                             store, sku, rep(names(numbers), nrow(table)), values)
  }
  quote_csv <- function(values) paste0('"', gsub('"', '""', values, fixed = TRUE), '"')
  fields <- rbind(columns, do.call(rbind, records))
  do.call(paste, c(lapply(as.data.frame(fields), quote_csv), sep = ","))
}

weekly_markdown_lines <- function(tables, details) {
  escape <- function(values) {
    values <- gsub("&", "&amp;", values, fixed = TRUE)
    values <- gsub("<", "&lt;", values, fixed = TRUE)
    values <- gsub(">", "&gt;", values, fixed = TRUE)
    values <- gsub("\\", "&#92;", values, fixed = TRUE)
    gsub("([][_*~|\x60])", "\\\\\\1", values)
  }
  table_row <- function(columns) {
    paste0("| ", do.call(paste, c(unname(columns), sep = " | ")), " |")
  }
  lines <- c("# Weekly forecast report", "",
             sprintf("Inputs are %s and %s.", escape(details[["Row report"]]),
                     escape(details[["Forecast and actuals"]])), "",
             sprintf("Errors are in %s. Variances are in %s. Each list shows up to %s rows.",
                     details[["Response unit"]], details[["Variance unit"]], details[["Top rows per list"]]))
  for (section in names(tables)) {
    table <- tables[[section]]
    columns <- lapply(table, function(values) if (is.numeric(values)) weekly_number(values) else escape(values))
    lines <- c(lines, "", paste("##", section), "", table_row(as.list(escape(names(table)))),
               table_row(as.list(rep("---", ncol(table)))), table_row(columns))
  }
  lines
}

write_weekly_report <- function(path, format, lines) {
  temporary <- tempfile(".weekly-report-", tmpdir = dirname(path))
  on.exit(unlink(temporary))
  cannot_write <- function(reason = "") {
    stop("cannot write weekly report to ", encodeString(path, quote = "'"),
         ". Use a writable output file.", reason, call. = FALSE)
  }
  written <- withCallingHandlers({
    out <- file(temporary, "wb")
    tryCatch({
      if (format == "csv") writeBin(as.raw(c(239L, 187L, 191L)), out)
      writeLines(enc2utf8(lines), out, sep = if (format == "csv") "\r\n" else "\n", useBytes = TRUE)
    }, finally = close(out))
    file.rename(temporary, path)
  }, warning = function(warning) cannot_write(paste0(" ", conditionMessage(warning))))
  if (!written) cannot_write()
}

weekly_report_main <- function(args) {
  if (!(length(args) %in% c(3L, 5L)) || any(startsWith(args[1:3], "--")) ||
      (length(args) == 5L && args[4L] != "--top")) {
    stop("use --weekly-report ROWS.csv OUTCOMES.csv REPORT.md [--top N]. Run with --help.", call. = FALSE)
  }
  top <- 10L
  if (length(args) == 5L) {
    top <- suppressWarnings(as.integer(args[5L]))
    if (!grepl("^[0-9]+$", args[5L]) || is.na(top) || top < 1L) {
      stop("--top must be a positive integer. Use a list size such as 10.", call. = FALSE)
    }
  }
  path <- path.expand(args[3L])
  format <- tolower(tools::file_ext(path))
  if (!(format %in% c("csv", "md"))) {
    stop("weekly report needs an output path ending in .csv or .md.", call. = FALSE)
  }
  if (normalizePath(path, mustWork = FALSE) %in% normalizePath(args[1:2], mustWork = FALSE)) {
    stop("weekly report would overwrite an input file. Choose a different output path.", call. = FALSE)
  }
  tables <- weekly_review(args[1L], args[2L], top)
  details <- c("Row report" = basename(args[1L]), "Forecast and actuals" = basename(args[2L]),
               "Response unit" = "packs", "Variance unit" = "(packs)^2", "Top rows per list" = top)
  lines <- if (format == "csv") weekly_csv_lines(tables, details) else
    weekly_markdown_lines(tables, details)
  write_weekly_report(path, format, lines)
  summary <- tables[["Weekly summary"]]
  worst <- which.max(summary$RMSE)
  cat(sprintf("Highest RMSE is %s packs (%s, %s) across %d matched rows.\n",
              weekly_number(summary$RMSE[worst]), summary$Group[worst], summary$week_start[worst],
              sum(summary$Rows)))
  cat("Wrote weekly report to ", encodeString(args[3L]), ".\n", sep = "")
}
