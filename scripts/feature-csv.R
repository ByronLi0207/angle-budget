read_feature_csv <- function(path, expected = NULL) {
  file_label <- encodeString(path)
  invalid <- function(line, column, reason) {
    stop(sprintf("%s: line %d, column %s: %s", file_label, line, column, reason),
         call. = FALSE)
  }
  lines <- withCallingHandlers(
    readLines(path, encoding = "UTF-8"),
    warning = function(warning) {
      message <- conditionMessage(warning)
      if (startsWith(message, "incomplete final line")) invokeRestart("muffleWarning")
      stop(file_label, ": ", message, call. = FALSE)
    }
  )
  bad_encoding <- match(FALSE, validUTF8(lines))
  if (!is.na(bad_encoding)) invalid(bad_encoding, 1L, "invalid UTF-8")
  records <- which(nzchar(trimws(lines)))
  if (!length(records)) invalid(1L, 1L, "missing CSV header")

  parse_record <- function(line) {
    # A leading comma and the contiguous match anchor give each field a
    # delimiter, including empty and trailing fields.
    record <- paste0(",", lines[line])
    pattern <- '\\G,[ \t]*(?:"(?:[^"]|"")*"|[^",]*)[ \t]*(?=,|\\z)'
    fields <- regmatches(record, gregexpr(pattern, record, perl = TRUE))[[1L]]
    if (sum(nchar(fields)) != nchar(record)) {
      invalid(line, length(fields) + 1L, "invalid CSV quoting. Use one line per record.")
    }
    fields <- trimws(substring(fields, 2L))
    quoted <- startsWith(fields, '"')
    contents <- substring(fields[quoted], 2L, nchar(fields[quoted]) - 1L)
    fields[quoted] <- gsub('""', '"', contents, fixed = TRUE)
    trimws(fields)
  }

  header_line <- records[1L]
  header <- parse_record(header_line)
  column_label <- function(index) {
    sprintf("%d (%s)", index, encodeString(header[index], quote = "'"))
  }
  blank <- match("", header)
  if (!is.na(blank)) invalid(header_line, blank, "missing feature name")
  keys <- tolower(header)
  duplicate <- anyDuplicated(keys)
  if (duplicate > 0L) invalid(header_line, column_label(duplicate), "duplicate feature name")

  if (is.null(expected)) expected <- header
  positions <- match(tolower(expected), keys)
  missing <- match(TRUE, is.na(positions))
  if (!is.na(missing)) {
    invalid(header_line, encodeString(expected[missing], quote = "'"), "missing required feature")
  }
  extra <- match(FALSE, seq_along(header) %in% positions)
  if (!is.na(extra)) invalid(header_line, column_label(extra), "unexpected feature")

  data_lines <- records[-1L]
  if (!length(data_lines)) invalid(header_line + 1L, 1L, "missing feature rows")
  result <- matrix(0, length(data_lines), length(expected), dimnames = list(NULL, expected))
  number <- paste0(
    "\\A[+-]?(?:(?:[0-9]{1,3}(?:,[0-9]{3})+|[0-9]+)(?:\\.[0-9]*)?|\\.[0-9]+)",
    "(?:[Ee][+-]?[0-9]+)?\\z"
  )
  for (row in seq_along(data_lines)) {
    line <- data_lines[row]
    fields <- parse_record(line)
    width <- length(fields)
    if (width < length(header)) invalid(line, column_label(width + 1L), "missing value")
    if (width > length(header)) {
      invalid(line, length(header) + 1L, "unexpected field. Quote numbers containing commas.")
    }
    bad_number <- match(FALSE, grepl(number, fields, perl = TRUE))
    if (!is.na(bad_number)) invalid(line, column_label(bad_number), "expected a decimal number")
    values <- as.numeric(gsub(",", "", fields, fixed = TRUE))
    overflow <- match(FALSE, is.finite(values))
    if (!is.na(overflow)) invalid(line, column_label(overflow), "number must be finite")
    result[row, ] <- values[positions]
  }
  result
}
