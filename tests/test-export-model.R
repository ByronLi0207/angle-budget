test_model_export <- function() {
  cli <- normalizePath("scripts/assess-shift.R", mustWork = TRUE)
  examples <- normalizePath("examples", mustWork = TRUE)
  work <- tempfile("model export ")
  dir.create(work)
  previous <- getwd()
  locale <- Sys.getenv("LC_ALL", unset = NA_character_)
  on.exit({
    setwd(previous)
    unlink(work, recursive = TRUE)
    if (is.na(locale)) Sys.unsetenv("LC_ALL") else Sys.setenv(LC_ALL = locale)
  })
  setwd(work)
  dir.create("examples")
  files <- c("fit-demand-model.R", "model-training.csv", "model-promotion.csv", "model-regular.csv")
  stopifnot(all(file.copy(file.path(examples, files), "examples")))
  rscript <- file.path(R.home("bin"), "Rscript")
  run <- function(script, args = character()) {
    suppressWarnings(system2(rscript, shQuote(c("--vanilla", script, args)), stdout = TRUE, stderr = TRUE))
  }
  close_to <- function(actual, expected) {
    stopifnot(isTRUE(all.equal(actual, expected, tolerance = 1e-10, check.attributes = FALSE)))
  }
  utf8_csv <- function(path, classes = NA) {
    lines <- readLines(path, encoding = "UTF-8")
    lines[1L] <- sub("^\ufeff", "", lines[1L])
    read.csv(text = lines, check.names = FALSE, encoding = "UTF-8", colClasses = classes)
  }
  output <- run("examples/fit-demand-model.R")
  stopifnot(is.null(attr(output, "status")))
  fit <- readRDS("demand-fit.rds")
  params <- utf8_csv("demand-preprocessing.csv")

  raw <- readLines("examples/model-promotion.csv", encoding = "UTF-8")
  raw[1L] <- sub("store_id", " STORE_ID ", raw[1L], fixed = TRUE)
  raw[2L] <- sub("OAT-1KG", "CAF\u00c9-1KG", raw[2L], fixed = TRUE)
  raw <- append(raw, "", after = 2L)
  connection <- file("promotion input.csv", "wb")
  writeBin(as.raw(c(239L, 187L, 191L)), connection)
  writeLines(raw, connection, sep = "\r\n", useBytes = TRUE)
  close(connection)

  export <- function(model = "demand-fit.rds", preprocess = "demand-preprocessing.csv",
                     promo = "promotion input.csv", regular = "examples/model-regular.csv",
                     archive = "design bundle.tar.gz", keys = "week_start,store_id,sku") {
    run(cli, c("--export-model", model, preprocess, promo, regular, archive, "--keys", keys,
               "--response-unit", "packs"))
  }
  Sys.setenv(LC_ALL = "C")
  output <- export()
  if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
  variance <- sum(residuals(fit)^2) / df.residual(fit)
  printed_variance <- sub("^Residual variance is (.*) \\(packs\\)\\^2\\.$", "\\1", output[1L])
  close_to(as.numeric(printed_variance), variance)
  stopifnot(identical(output[2L], "Exported 48 training, 12 promotion, and 12 regular rows with 7 model columns."),
            identical(output[3L], "Wrote model export to design bundle.tar.gz."),
            identical(utils::untar("design bundle.tar.gz", list = TRUE, tar = "internal"),
                      c("training.csv", "promotion.csv", "regular.csv", "fit-summary.md")))
  utils::untar("design bundle.tar.gz", exdir = "design", tar = "internal")
  training <- utf8_csv("design/training.csv")
  promo <- utf8_csv("design/promotion.csv", "character")
  regular <- utf8_csv("design/regular.csv", "character")
  keys <- c("week_start", "store_id", "sku")
  stopifnot(identical(names(training), colnames(model.matrix(fit))),
            identical(names(promo), c(keys, names(training))), identical(names(regular), names(promo)),
            identical(unname(unlist(promo[1L, keys])), c("9/21/2026", "002", "CAF\u00c9-1KG")),
            any(grepl("thousands of visits", readLines("design/fit-summary.md"), fixed = TRUE)))
  close_to(as.matrix(training), model.matrix(fit))
  compare <- run(cli, c("design/training.csv", "design/promotion.csv", printed_variance,
                        "--baseline", "design/regular.csv", "--keys", paste(keys, collapse = ","),
                        "--response-unit", "packs", "--rows", "rows.csv"))
  stopifnot(is.null(attr(compare, "status")), file.exists("rows.csv"))
  rows <- utf8_csv("rows.csv", "character")
  native_variance <- function(path) {
    batch <- utf8_csv(path, "character")
    # Prepare the original inputs independently and ask lm for prediction standard errors.
    for (i in seq_len(nrow(params))) {
      field <- params$column[i]
      batches <- as.numeric(gsub(",", "", batch[[field]], fixed = TRUE))
      batch[[field]] <- (batches - params$center[i]) / params$scale[i]
    }
    batch$planned_promo <- as.numeric(batch$planned_promo)
    predict(fit, batch, se.fit = TRUE)$se.fit^2
  }
  expected <- c(native_variance("promotion input.csv"), native_variance("examples/model-regular.csv"))
  close_to(as.numeric(rows[["Prediction variance from training noise"]]), expected)
  stopifnot(identical(rows[keys], rbind(promo[keys], regular[keys])))
  cat("PASS model export preserves original keys and fitted feature order under C locale\n")
  cat("PASS exported design variance agrees row by row with predict.lm\n")

  summary <- readLines("design/fit-summary.md")
  packs_setting <- grep("| packs |", summary, value = TRUE, fixed = TRUE)
  scale <- trimws(strsplit(packs_setting, "|", fixed = TRUE)[[1L]][5L])
  stopifnot("Fit summary displays the scale with at most 12 significant digits" =
              nchar(gsub("[^0-9]", "", scale)) <= 12L)
  close_to(as.numeric(scale), params$scale[params$unit == "packs"])
  cat("PASS model export displays preprocessing settings with up to 12 significant digits\n")

  writeLines(c("column,center,scale,unit", "lag_sales_packs,-0,1,packs", "price_cad,-0.125,1,CAD"),
             "signed centers.csv")
  output <- export(preprocess = "signed centers.csv", archive = "signed centers.tar.gz")
  if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
  utils::untar("signed centers.tar.gz", exdir = "signed centers", tar = "internal")
  summary <- readLines("signed centers/fit-summary.md", encoding = "UTF-8")
  stopifnot("Fit summary writes a negative-zero center as plain zero" =
              any(endsWith(summary, "| packs | 0 | 1 |")),
            "Fit summary preserves a negative nonzero center" =
              any(endsWith(summary, "| CAD | -0.125 | 1 |")))
  cat("PASS model export displays negative-zero preprocessing centers as plain zero\n")

  original <- tools::md5sum("design bundle.tar.gz")
  fails <- function(result, pattern) {
    stopifnot(identical(attr(result, "status"), 1L), any(grepl(pattern, result)),
              identical(tools::md5sum("design bundle.tar.gz"), original))
  }
  writeLines(c("Column,Center,Scale,Unit", "lag_sales_packs,0,0,packs"), "bad params.csv")
  fails(export(preprocess = "bad params.csv"), "bad params.csv: line 2, column 'Scale': use a positive")
  writeLines(c("Column,Center,Scale,Unit", "lag_sales_packs,0,1,packs", "LAG_SALES_PACKS,0,1,packs"),
             "bad params.csv")
  fails(export(preprocess = "bad params.csv"), "bad params.csv: line 3, column 'Column': duplicate")
  bad <- raw
  bad[4L] <- sub("(Chilled|Pantry)$", "Unknown", bad[4L])
  writeLines(bad, "bad promotion.csv", useBytes = TRUE)
  fails(export(promo = "bad promotion.csv"), "bad promotion.csv: line 4, column 'category': unknown")
  bad <- raw
  bad[2L] <- sub('"1,262"', '"12,62"', bad[2L], fixed = TRUE)
  writeLines(bad, "bad promotion.csv", useBytes = TRUE)
  fails(export(promo = "bad promotion.csv"), "bad promotion.csv: line 2, column [0-9]+ \\('lag_sales_packs'\\).*thousands comma")
  saveRDS(lm(mpg ~ wt + I(2 * wt), mtcars), "bad fit.rds")
  fails(export(model = "bad fit.rds"), "bad fit.rds: the training design must have full column rank")
  saveRDS(lm(mpg ~ wt, mtcars, weights = disp), "bad fit.rds")
  fails(export(model = "bad fit.rds"), "bad fit.rds: use an unweighted lm fit")
  fails(export(keys = "week_start,store_id,STORE_ID"), "--keys needs distinct")
  fails(export(archive = "wrong.zip"), "use a .tar.gz output path")
  fails(export(archive = "missing/design.tar.gz"), "cannot write model export to.*design.tar.gz")
  cat("PASS model export diagnoses invalid inputs and leaves a prior archive intact\n")

  fit <- lm(mpg ~ log(wt) * am + disp, data = transform(mtcars, am = am == 1), model = FALSE, x = TRUE)
  saveRDS(fit, "raw fit.rds")
  writeLines("column,center,scale,unit", "raw inputs.csv")
  writeLines(c("asset,wt,am,disp", "001,3.1,1,100", "002,0.5,FALSE,28.7",
               "003,2.2,FALSE,1.0000000000000002"), "raw batch.csv")
  output <- export(model = "raw fit.rds", preprocess = "raw inputs.csv", promo = "raw batch.csv",
                   regular = "raw batch.csv", archive = "raw design.tar.gz", keys = "asset")
  if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
  utils::untar("raw design.tar.gz", exdir = "raw design", tar = "internal")
  raw_design <- utf8_csv("raw design/promotion.csv", "character")
  close_to(apply(raw_design[-1L], 2L, as.numeric),
           cbind(1, log(c(3.1, 0.5, 2.2)), c(1, 0, 0), c(100, 28.7, 1), c(log(3.1), 0, 0)))
  cat("PASS model export reuses a stored design with logical interactions and no external scaling\n")
  stopifnot("Design CSV writes zero without a sign" = identical(raw_design[2L, "log(wt):amTRUE"], "0"),
            "Design CSV keeps a short decimal when it round-trips" = identical(raw_design[2L, "disp"], "28.7"),
            "Design CSV keeps extra digits when needed" =
              identical(as.numeric(raw_design[3L, "disp"]), 1 + .Machine$double.eps))
  cat("PASS model export writes plain zeros and short decimals while preserving design precision\n")
}

test_model_export()
