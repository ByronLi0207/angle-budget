# Export the design from a saved ordinary least-squares fit.
model_input_number <- function(values) {
  values[values == 0] <- 0
  # Add digits only when the shorter decimal reads back as a different value.
  text <- trimws(formatC(values, digits = 15L, format = "g", decimal.mark = "."))
  for (digits in 16:17) {
    more_digits <- which(as.numeric(text) != values)
    if (!length(more_digits)) break
    text[more_digits] <- trimws(formatC(values[more_digits], digits = digits, format = "g", decimal.mark = "."))
  }
  text
}

model_input_error <- function(path, line, column, reason) {
  stop(sprintf("%s: line %d, column %s: %s", encodeString(path), line,
               encodeString(column, quote = "'"), reason), call. = FALSE)
}

read_model_preprocessing <- function(path, numeric_columns) {
  raw <- read_feature_csv(path, c("Center", "Scale"), allow_extra = TRUE,
                          row_keys = "Column", text_columns = "Unit", report_input = TRUE,
                          allow_empty = TRUE)
  input <- trimws(attr(raw, "row_keys")$Column)
  unit <- trimws(attr(raw, "text_columns")$Unit)
  lines <- attr(raw, "data_lines")
  columns <- match(tolower(input), tolower(numeric_columns))
  bad <- match(TRUE, is.na(columns))
  if (!is.na(bad)) {
    model_input_error(path, lines[bad], "Column", paste0(
      encodeString(input[bad], quote = "'"), " is not a numeric input in the fitted formula. Use a fitted numeric input name."))
  }
  duplicate <- anyDuplicated(columns)
  if (duplicate) {
    model_input_error(path, lines[duplicate], "Column", "duplicate input. Save one center and scale per input.")
  }
  bad <- match(TRUE, raw[, "Scale"] <= 0)
  if (!is.na(bad)) model_input_error(path, lines[bad], "Scale", "use a positive training scale.")
  bad <- match("", unit)
  if (!is.na(bad)) model_input_error(path, lines[bad], "Unit", "supply the original unit, such as packs or days.")
  data.frame(Column = numeric_columns[columns], Unit = unit, `Training center` = raw[, "Center"],
             `Training scale` = raw[, "Scale"], check.names = FALSE)
}

read_export_fit <- function(path) {
  invalid <- function(reason) stop(encodeString(path), ": ", reason, call. = FALSE)
  fit <- tryCatch(readRDS(path), error = function(error) {
    invalid(paste("cannot read the fitted model. Use saveRDS(fit, file).", conditionMessage(error)))
  })
  if (!inherits(fit, "lm") || inherits(fit, c("glm", "mlm")) || !is.null(fit[["weights"]])) {
    invalid("use an unweighted lm fit with one numeric response.")
  }
  terms <- fit[["terms"]]
  if (is.null(terms) || (is.null(fit[["x"]]) && is.null(fit[["model"]]))) {
    invalid("the training design is missing. Save the fit with lm(..., model = TRUE) or lm(..., x = TRUE).")
  }
  training <- tryCatch(stats::model.matrix(fit), error = function(error) {
    invalid(paste("cannot rebuild the saved training design. Save the fit with x = TRUE.", conditionMessage(error)))
  })
  if (!is.numeric(training) || !ncol(training) || any(!is.finite(training)) ||
      fit$rank != ncol(training) || design_spectrum(training, noise_variance = 0)$rank != ncol(training)) {
    invalid("the training design must have full column rank. Fit with independent columns and save the model again.")
  }
  if (fit$df.residual <= 0) {
    invalid("the fit has no residual degrees of freedom. Include more training rows than fitted coefficients.")
  }
  variance <- stats::sigma(fit)^2
  if (!is.finite(variance)) invalid("residual variance is outside the supported range. Check the response units.")
  list(training = training, variance = variance, terms = stats::delete.response(terms),
       levels = fit[["xlevels"]], contrasts = fit[["contrasts"]])
}

read_export_batch <- function(path, keys, model, numeric_columns, logical_columns, preprocessing) {
  categorical <- intersect(all.vars(model$terms), names(model$levels))
  raw <- read_feature_csv(path, numeric_columns, allow_extra = TRUE, row_keys = keys,
                          text_columns = c(categorical, logical_columns), report_input = TRUE)
  lines <- attr(raw, "data_lines")
  invalid <- function(row, column, reason) model_input_error(path, lines[row], column, reason)
  batch <- as.data.frame(raw, optional = TRUE)
  for (i in seq_len(nrow(preprocessing))) {
    column <- preprocessing$Column[i]
    values <- (batch[[column]] - preprocessing[["Training center"]][i]) / preprocessing[["Training scale"]][i]
    bad <- match(FALSE, is.finite(values))
    if (!is.na(bad)) invalid(bad, column, "the scaled value is outside the supported range. Check the training units, center, and scale.")
    batch[[column]] <- values
  }
  text <- attr(raw, "text_columns")
  for (column in categorical) {
    values <- trimws(text[[column]])
    levels <- model$levels[[column]]
    bad <- match(FALSE, values %in% levels)
    if (!is.na(bad)) {
      invalid(bad, column, paste0("unknown or missing level ", encodeString(values[bad], quote = "'"),
                                 ". Use a level present in the fitted model."))
    }
    ordered <- identical(unname(attr(model$terms, "dataClasses")[column]), "ordered")
    batch[[column]] <- factor(values, levels = levels, ordered = ordered)
  }
  for (column in logical_columns) {
    values <- tolower(trimws(text[[column]]))
    yes <- values %in% c("true", "t", "1")
    bad <- match(FALSE, yes | values %in% c("false", "f", "0"))
    if (!is.na(bad)) invalid(bad, column, "use TRUE, FALSE, 1, or 0 for this input.")
    batch[[column]] <- yes
  }
  warnings <- character()
  design <- tryCatch(withCallingHandlers({
    frame <- stats::model.frame(model$terms, batch, na.action = stats::na.pass, xlev = model$levels)
    stats::model.matrix(model$terms, frame, contrasts.arg = model$contrasts)
  }, warning = function(warning) {
    warnings <<- c(warnings, conditionMessage(warning))
    invokeRestart("muffleWarning")
  }), error = function(error) {
    invalid(1L, "model inputs", paste("check the fitted formula and input types.", conditionMessage(error)))
  })
  bad <- which(!is.finite(design), arr.ind = TRUE)
  if (nrow(bad)) {
    invalid(bad[1L, 1L], colnames(design)[bad[1L, 2L]],
            "the fitted formula produced a missing or infinite value. Check inputs for this model column.")
  }
  if (length(warnings)) {
    invalid(1L, "model inputs", paste("check the fitted formula and input ranges.", warnings[1L]))
  }
  if (!identical(colnames(design), colnames(model$training)) || nrow(design) != nrow(raw)) {
    invalid(1L, "model inputs", "the design differs from the saved fit. Check the formula, training levels, and input types.")
  }
  data.frame(attr(raw, "row_keys"), as.data.frame(design, optional = TRUE), check.names = FALSE)
}

write_model_bundle <- function(path, training, promotion, regular, notes) {
  invalid <- function(reason = "") {
    stop("cannot write model export to ", encodeString(path, quote = "'"),
         ". Use a writable output file.", reason, call. = FALSE)
  }
  folder <- normalizePath(dirname(path), mustWork = FALSE)
  if (!dir.exists(folder) || dir.exists(path)) invalid()
  path <- file.path(folder, basename(path))
  archive <- tempfile(".model-export-", tmpdir = folder)
  staging <- tempfile(".model-export-")
  if (!dir.create(staging)) invalid()
  previous <- getwd()
  on.exit({
    setwd(previous)
    unlink(staging, recursive = TRUE)
    unlink(archive)
  })
  files <- c(training.csv = list(training), promotion.csv = list(promotion), regular.csv = list(regular))
  for (name in names(files)) {
    lines <- report_csv_lines(files[[name]], format_number = model_input_number)
    if (!write_report_file(file.path(staging, name), "csv", lines, ".matrix-", invalid)) invalid()
  }
  if (!write_report_file(file.path(staging, "fit-summary.md"), "md", notes, ".fit-summary-", invalid)) invalid()
  withCallingHandlers({
    setwd(staging)
    utils::tar(archive, c(names(files), "fit-summary.md"), compression = "gzip", tar = "internal")
    setwd(previous)
    if (!file.rename(archive, path)) invalid()
  }, warning = function(warning) invalid(paste0(" ", conditionMessage(warning))))
}

export_model_main <- function(args) {
  options <- list()
  paths <- character()
  while (length(args)) {
    arg <- args[1L]
    args <- args[-1L]
    if (arg %in% c("--keys", "--response-unit")) {
      if (!is.null(options[[arg]])) stop(arg, " may only be supplied once.", call. = FALSE)
      if (!length(args) || startsWith(args[1L], "--")) stop(arg, " needs a value.", call. = FALSE)
      options[[arg]] <- args[1L]
      args <- args[-1L]
    } else if (startsWith(arg, "--")) {
      stop("unknown model export option ", arg, ". Run with --help.", call. = FALSE)
    } else {
      paths <- c(paths, arg)
    }
  }
  if (length(paths) != 5L || any(!nzchar(paths))) {
    stop("--export-model needs FIT.rds PREPROCESS.csv PROMOTION.csv REGULAR.csv BUNDLE.tar.gz. Run with --help.", call. = FALSE)
  }
  paths <- path.expand(paths)
  if (!endsWith(tolower(paths[5L]), ".tar.gz")) stop("use a .tar.gz output path for --export-model.", call. = FALSE)
  if (normalizePath(paths[5L], mustWork = FALSE) %in% normalizePath(paths[1:4], mustWork = FALSE)) {
    stop("--export-model would overwrite an input file. Choose a different output path.", call. = FALSE)
  }
  keys <- trimws(strsplit(paste0(options[["--keys"]], ","), ",", fixed = TRUE)[[1L]])
  if (!length(keys) || any(!nzchar(keys)) || anyDuplicated(tolower(keys)) || any(grepl("[\r\n]", keys))) {
    stop("--keys needs distinct, nonempty column names separated by commas.", call. = FALSE)
  }
  unit <- trimws(options[["--response-unit"]])
  if (!length(unit) || !nzchar(unit) || grepl("[\r\n]", unit)) {
    stop("--response-unit needs a unit on one line, such as packs.", call. = FALSE)
  }
  model <- read_export_fit(paths[1L])
  design_names <- tolower(trimws(colnames(model$training)))
  if (anyDuplicated(c(design_names, tolower(keys)))) {
    stop("the fitted design and --keys need distinct names after trimming and ignoring case. Rename the clashing column.", call. = FALSE)
  }
  inputs <- all.vars(model$terms)
  logical_columns <- intersect(inputs, names(which(attr(model$terms, "dataClasses") == "logical")))
  numeric_columns <- setdiff(inputs, c(names(model$levels), logical_columns))
  if (anyDuplicated(tolower(inputs))) {
    stop("the fitted formula needs unique input names after ignoring case. Rename the clashing input and save the fit again.", call. = FALSE)
  }
  preprocessing <- read_model_preprocessing(paths[2L], numeric_columns)
  promotion <- read_export_batch(paths[3L], keys, model, numeric_columns, logical_columns, preprocessing)
  regular <- read_export_batch(paths[4L], keys, model, numeric_columns, logical_columns, preprocessing)
  variance <- paste("Residual variance is", model_input_number(model$variance), paste0("(", unit, ")^2."))
  counts <- sprintf("Exported %d training, %d promotion, and %d regular rows with %d model columns.",
                    nrow(model$training), nrow(promotion), nrow(regular), ncol(model$training))
  settings <- if (nrow(preprocessing)) {
    c("Each listed numeric input uses (value minus center) divided by scale.",
      "The table shows up to 12 significant digits. Use the original preprocessing CSV to repeat the scaling.", "",
      markdown_table_lines(preprocessing, function(values) {
        sub("^-0$", "0", report_number(values))
      }))
  } else "The preprocessing file lists no external centering or scaling."
  notes <- c("# Model export", "", escape_markdown_cell(variance), counts, "",
             sprintf("Saved fit is %s. Exported with R %s.", escape_markdown_cell(basename(paths[1L])), getRversion()),
             sprintf("Preprocessing comes from %s. Prediction inputs are %s and %s.",
                     escape_markdown_cell(basename(paths[2L])), escape_markdown_cell(basename(paths[3L])),
                     escape_markdown_cell(basename(paths[4L]))), "",
             "The fitted formula supplies the model column order, intercept, and factor coding.", "",
             settings)
  write_model_bundle(paths[5L], as.data.frame(model$training, optional = TRUE), promotion, regular, notes)
  cat(variance, counts, paste0("Wrote model export to ", encodeString(paths[5L]), "."), sep = "\n")
}
