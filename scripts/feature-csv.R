nonzero_numeric_literal <- function(text) {
  grepl("^[+-]?(?:0[xX][0-9A-Fa-f.]*[1-9A-Fa-f]|[0-9.]*[1-9])", text, perl = TRUE)
}

read_csv_lines <- function(path, invalid, separator = ",") {
  lines <- withCallingHandlers(
    readLines(path, encoding = "UTF-8"),
    warning = function(warning) {
      message <- conditionMessage(warning)
      if (startsWith(message, "incomplete final line")) invokeRestart("muffleWarning")
      stop(encodeString(path), ": ", message, call. = FALSE)
    }
  )
  bad_encoding <- match(FALSE, validUTF8(lines))
  if (!is.na(bad_encoding)) {
    parse_csv_record(lines[bad_encoding], bad_encoding, invalid, use_bytes = TRUE, separator = separator)
  }
  # readLines() can leave the BOM in place in a non-UTF-8 locale.
  if (length(lines) && startsWith(lines[1L], "\ufeff")) lines[1L] <- substring(lines[1L], 2L, nchar(lines[1L]))
  lines
}

parse_csv_record <- function(text, line, invalid, keep_spaces = FALSE, use_bytes = FALSE,
                             allow_incomplete = FALSE, separator = ",") {
  # The leading separator and contiguous match anchor include empty and trailing fields.
  record <- paste0(separator, text)
  pattern <- sprintf('\\G%s[ \t]*(?:"(?:[^"]|"")*"|[^"%s]*)[ \t]*(?=%s|\\z)',
                     separator, separator, separator)
  fields <- regmatches(record, gregexpr(pattern, record, perl = TRUE, useBytes = use_bytes))[[1L]]
  if (use_bytes) {
    column <- match(FALSE, validUTF8(fields), nomatch = length(fields) + 1L)
    invalid(line, column, "invalid UTF-8. Re-export the file as UTF-8 CSV.")
  }
  consumed <- sum(nchar(fields))
  if (consumed != nchar(record)) {
    if (allow_incomplete) {
      rest <- substring(record, consumed + 1L, nchar(record))
      if (grepl(paste0('\\A', separator, '[ \t]*"(?:[^"]|"")*\\z'), rest, perl = TRUE)) return(NULL)
    }
    line <- line + sum(lengths(regmatches(fields, gregexpr("\n", fields, fixed = TRUE))))
    invalid(line, length(fields) + 1L,
            "invalid CSV quoting. Use one line per record, close quoted fields and double literal quotes inside them.")
  }
  raw_fields <- substring(fields, 2L, nchar(fields))
  fields <- trimws(raw_fields)
  quoted <- startsWith(fields, '"')
  contents <- substring(fields[quoted], 2L, nchar(fields[quoted]) - 1L)
  fields[quoted] <- gsub('""', '"', contents, fixed = TRUE)
  if (keep_spaces) {
    fields[!quoted] <- raw_fields[!quoted]
    return(fields)
  }
  trimws(fields)
}

csv_column_label <- function(header, index) {
  sprintf("%d (%s)", index, encodeString(header[index], quote = "'"))
}

check_csv_width <- function(fields, header, line, invalid, separator = ",") {
  width <- length(fields)
  delimiters <- if (separator == ";") "semicolons" else "commas"
  if (width < length(header)) {
    invalid(line, csv_column_label(header, width + 1L),
            sprintf(paste("expected %d fields but found %d. Check the row for a missing value or separator.",
                          "Use %s to keep empty metadata fields in place, including at the end of the row."),
                    length(header), width, delimiters))
  }
  if (width > length(header)) {
    reason <- if (separator == ";") {
      "unexpected field. Match the header width and quote fields containing semicolons."
    } else "unexpected field. Match the header width and quote numbers containing commas."
    invalid(line, length(header) + 1L, reason)
  }
}

read_feature_csv <- function(path, expected = NULL, allow_extra = FALSE, row_keys = NULL,
                             report_input = FALSE, text_columns = character(), allow_empty = FALSE,
                             column_aliases = character()) {
  file_label <- encodeString(path)
  invalid <- function(line, column, reason) {
    stop(sprintf("%s: line %d, column %s: %s", file_label, line, column, reason),
         call. = FALSE)
  }
  lines <- read_csv_lines(path, invalid)
  records <- which(nzchar(trimws(lines)))
  if (!length(records)) invalid(1L, 1L, "missing CSV header. Add a row with feature names.")
  header_line <- records[1L]
  header <- parse_csv_record(lines[header_line], header_line, invalid)
  column_label <- function(index) csv_column_label(header, index)
  named <- which(nzchar(header))
  unnamed <- which(!nzchar(header))
  if (!length(named) || (length(unnamed) && unnamed[1L] < tail(named, 1L))) {
    invalid(header_line, unnamed[1L], "missing column name. Name this column or remove it from the CSV.")
  }
  keys <- tolower(header[named])
  duplicate <- anyDuplicated(keys)
  if (duplicate > 0L) {
    invalid(header_line, column_label(duplicate), "duplicate feature name. Use a unique name for each feature.")
  }

  if (is.null(expected)) expected <- header[named]
  match_columns <- function(columns) {
    columns <- tolower(columns)
    positions <- match(columns, keys)
    unmatched <- is.na(positions)
    positions[unmatched] <- match(column_aliases[columns[unmatched]], keys)
    positions
  }
  positions <- match_columns(expected)
  missing <- match(TRUE, is.na(positions))
  if (!is.na(missing)) {
    reason <- if (report_input) "missing required column. Add it to the CSV export." else
      "missing required feature. Use the same feature names in both files."
    invalid(header_line, encodeString(expected[missing], quote = "'"), reason)
  }
  extra <- match(FALSE, named %in% positions)
  if (!allow_extra && !is.na(extra)) {
    invalid(header_line, column_label(extra),
            "unexpected feature. Remove metadata or include the numeric feature in both files.")
  }
  text_names <- c(row_keys, text_columns)
  text_positions <- c(match_columns(row_keys), match(tolower(text_columns), keys))
  missing_text <- match(TRUE, is.na(text_positions))
  if (!is.na(missing_text)) {
    reason <- if (missing_text > length(row_keys)) {
      "missing selected column. Add it to the CSV export or check the column name in your command."
    } else if (report_input) {
      "missing row key or label. Add this column to the CSV export."
    } else {
      "missing row key. Add this column to both batch files or revise --keys."
    }
    invalid(header_line, encodeString(text_names[missing_text], quote = "'"), reason)
  }
  columns <- sort(positions)
  output_order <- match(positions, columns)

  data_lines <- records[-1L]
  if (length(header) == 1L && header_line < length(lines)) {
    # A blank one-column record can be a missing value from an export.
    data_lines <- seq.int(header_line + 1L, length(lines))
  }
  if (!length(data_lines) && !allow_empty) {
    invalid(header_line + 1L, 1L, "missing feature rows. Add data after the header.")
  }
  result <- matrix(0, length(data_lines), length(expected), dimnames = list(NULL, expected))
  text_values <- matrix("", length(data_lines), length(text_names), dimnames = list(NULL, text_names))
  integer <- "(?:[1-9][0-9]{0,2}(?:,[0-9]{3})+|[0-9]+)"
  number <- paste0(
    "\\A[+-]?(?:", integer, "(?:\\.[0-9]*)?|\\.[0-9]+)",
    "(?:[Ee][+-]?[0-9]+)?\\z"
  )
  missing_value <- if (report_input) {
    "missing value. Supply the original value as a decimal number, or remove this key from both weekly CSVs."
  } else {
    "missing value. Supply a decimal number or remove the incomplete row."
  }

  parse_plain <- function(records) {
    # Split ordinary numeric rows together. The appended comma preserves an empty last field.
    # Quoted or invalid batches use the record parser, which pinpoints the first bad field.
    if (any(grepl('"', records, fixed = TRUE))) return(NULL)
    fields <- strsplit(paste0(records, ","), ",", fixed = TRUE)
    if (any(lengths(fields) != length(header))) return(NULL)
    if (length(columns) < length(header)) fields <- lapply(fields, `[`, columns)
    fields <- trimws(unlist(fields, use.names = FALSE))
    if (!all(grepl(number, fields, perl = TRUE))) return(NULL)
    values <- as.numeric(fields)
    if (any(!is.finite(values)) || any(nonzero_numeric_literal(fields[values == 0]))) return(NULL)
    matrix(values, ncol = length(columns), byrow = TRUE)
  }

  # Bound the temporary field vectors even when an export has many columns.
  batch_size <- max(1L, min(4096L, 65536L %/% length(header)))
  starts <- if (length(data_lines)) seq.int(1L, length(data_lines), by = batch_size) else integer()
  for (start in starts) {
    rows <- start:min(start + batch_size - 1L, length(data_lines))
    plain <- if (!length(text_names) && !length(unnamed)) parse_plain(lines[data_lines[rows]])
    if (!is.null(plain)) {
      result[rows, ] <- plain[, output_order, drop = FALSE]
      next
    }
    for (row in rows) {
      line <- data_lines[row]
      fields <- parse_csv_record(lines[line], line, invalid, keep_spaces = length(text_names) > 0L)
      check_csv_width(fields, header, line, invalid)
      populated <- match(TRUE, nzchar(trimws(fields[unnamed])))
      if (!is.na(populated)) {
        invalid(line, unnamed[populated],
                "unnamed trailing column contains data. Name the column in the header or remove it from the CSV.")
      }
      if (length(row_keys)) {
        blank_key <- match("", trimws(fields[text_positions[seq_along(row_keys)]]))
        if (!is.na(blank_key)) {
          invalid(line, column_label(text_positions[blank_key]),
                  "empty row key. Fill in the original key or remove the incomplete row.")
        }
      }
      if (length(text_names)) text_values[row, ] <- fields[text_positions]
      fields <- trimws(fields[columns])
      bad_number <- match(FALSE, grepl(number, fields, perl = TRUE))
      if (!is.na(bad_number)) {
        field <- fields[bad_number]
        reason <- if (tolower(field) %in% c("", "na", "n/a")) {
          missing_value
        } else if (grepl(",", field, fixed = TRUE)) {
          paste("expected a decimal number. Use one to three digits without a leading zero before",
                "the first thousands comma and three digits in each later group.",
                "Re-export with decimal dots and no grouping separators if needed.")
        } else if (report_input) {
          "expected a decimal number. Use a value such as 12.5."
        } else {
          "expected a decimal number. Use a value such as 12.5 or remove metadata columns from both files."
        }
        invalid(line, column_label(columns[bad_number]), reason)
      }
      fields <- gsub(",", "", fields, fixed = TRUE)
      values <- as.numeric(fields)
      overflow <- match(FALSE, is.finite(values))
      if (!is.na(overflow)) invalid(line, column_label(columns[overflow]), "number must be finite. Use a larger unit.")
      zeros <- which(values == 0)
      underflow <- match(TRUE, nonzero_numeric_literal(fields[zeros]))
      if (!is.na(underflow)) {
        invalid(line, column_label(columns[zeros[underflow]]), "number is too small to represent. Use a smaller unit.")
      }
      result[row, ] <- values[output_order]
    }
  }
  if (length(row_keys)) {
    attr(result, "row_keys") <- as.data.frame(text_values[, row_keys, drop = FALSE], optional = TRUE)
  }
  if (length(text_columns)) {
    attr(result, "text_columns") <- as.data.frame(text_values[, text_columns, drop = FALSE], optional = TRUE)
  }
  if (report_input) attr(result, "data_lines") <- data_lines
  result
}
