test_fit_batch <- function() {
  script <- normalizePath("scripts/assess-shift.R", mustWork = TRUE)
  examples <- normalizePath("examples", mustWork = TRUE)
  rscript <- file.path(R.home("bin"), "Rscript")
  work <- tempfile("fit batch test ")
  dir.create(work)
  previous <- getwd()
  setwd(work)
  on.exit({
    setwd(previous)
    unlink(work, recursive = TRUE)
  })

  run_cli <- function(...) {
    args <- c("--vanilla", script, ...)
    suppressWarnings(system2(rscript, shQuote(args), stdout = TRUE, stderr = TRUE))
  }
  run <- function(model, batch, ...) run_cli("--fit", model, batch, ...)
  require_success <- function(output) {
    if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"), call. = FALSE)
  }
  require_error <- function(output, pattern) {
    if (!identical(attr(output, "status"), 1L) || !any(grepl(pattern, output))) {
      stop(paste(c("Expected an error matching", pattern, output), collapse = "\n"), call. = FALSE)
    }
  }
  close_to <- function(actual, expected) {
    stopifnot(isTRUE(all.equal(unname(actual), unname(expected), tolerance = 1e-10)))
  }
  check_rows <- function(output, row_count, keys, variance, se) {
    table <- grep("^\\|", output, value = TRUE)
    fields <- lapply(strsplit(substring(table, 2L), "|", fixed = TRUE), trimws)
    stopifnot(length(fields) == row_count + 2L,
              identical(fields[[1L]], c("Row", names(keys), "Prediction variance", "predict() se.fit")))
    rows <- do.call(rbind, fields[-c(1L, 2L)])
    stopifnot(identical(rows[, 1L], as.character(seq_len(row_count))))
    for (key in names(keys)) {
      stopifnot(identical(rows[, match(key, fields[[1L]])], keys[[key]]))
    }
    close_to(as.numeric(rows[, ncol(rows) - 1L]), variance)
    close_to(as.numeric(rows[, ncol(rows)]), se)
  }

  training <- expand.grid(price = c(8, 12), promo = c(FALSE, TRUE), temp_c = c(14, 19))
  training$sales <- with(training, 50 - price + 6 * promo + temp_c / 2 + sin(seq_len(nrow(training))))
  csv_fit <- lm(sales ~ price + promo + temp_c, training)
  saveRDS(csv_fit, "csv-fit.rds")
  csv_header <- "Week,Store,Price,Promotion,Temperature C"
  csv_row <- "11/27/2026,0024,12.5,true,17"
  run_csv <- function(lines, path = "export.csv") {
    writeLines(lines, path, useBytes = TRUE)
    run("csv-fit.rds", path, "--keys", "week,store")
  }

  tests <- list(
    "saved fit rejects text appended to a quoted number" = function() {
      output <- run_csv(c(csv_header, '11/27/2026,0024,"12".5,true,17'))
      require_error(output, "line 2, column 3.*invalid CSV quoting.*literal quote")
    },
    "saved fit locates an unclosed CSV quote" = function() {
      output <- run_csv(c(csv_header, '11/27/2026,"0024,12.5,true,17'))
      require_error(output, "line 2, column 2.*invalid CSV quoting.*literal quote")
    },
    "saved fit preserves quoted multiline metadata and the rows after it" = function() {
      output <- run_csv(c(paste0(csv_header, ",Note"), paste0(csv_row, ',"picked on'), 'second pass"',
                          "11/28/2026,0025,13.5,false,18,closed"))
      require_success(output)
      stopifnot(any(grepl("| 1 | 11/27/2026 | 0024 |", output, fixed = TRUE)),
                any(grepl("| 2 | 11/28/2026 | 0025 |", output, fixed = TRUE)))
    },
    "saved fit keeps a quoted multiline row key in one report cell" = function() {
      output <- run_csv(c(csv_header, '11/27/2026,"North', 'Annex",12.5,true,17'))
      require_success(output)
      stopifnot(any(grepl("| 1 | 11/27/2026 | North&#10;Annex |", output, fixed = TRUE)))
    },
    "saved fit pinpoints a missing trailing field after a blank line" = function() {
      output <- run_csv(c(paste0(csv_header, ",Note"), paste0(csv_row, ",closed"), "",
                          "11/28/2026,0025,13.5,false,18"))
      require_error(output, "line 4, column 6 \\('Note'\\).*expected 6 fields but found 5.*commas")
    },
    "saved fit locates an unexpected field caused by an unquoted thousands comma" = function() {
      output <- run_csv(c(csv_header, csv_row, "", "11/28/2026,0025,1,250.50,false,18"))
      require_error(output, "line 4, column 6.*unexpected field.*quote numbers containing commas")
    },
    "saved fit reports the physical line and column of a missing feature value" = function() {
      output <- run_csv(c(csv_header, csv_row, "", "11/28/2026,0025,,false,18"))
      require_error(output, "line 4, column 3 \\('Price'\\).*[Ss]upply")
    },
    "saved fit reports both conflicting aliases on the header line" = function() {
      output <- run_csv(c("", "Week,Store,Price,Promotion,Promo Flag,Temperature C",
                          "11/27/2026,0024,12.5,true,false,17"))
      require_error(output, "line 2, column 4 \\('Promotion'\\).*ambiguous.*5 \\('Promo Flag'\\).*exact column name")
    },
    "saved fit does not resolve a predictor ambiguity based on the requested keys" = function() {
      writeLines(c("Week,Store,Price,Promotion,Promo Flag,Temperature C",
                   "11/27/2026,0024,12.5,true,false,17"), "shared-alias.csv")
      output <- run("csv-fit.rds", "shared-alias.csv", "--keys", "week,store,Promotion")
      require_error(output, "line 1, column 4 \\('Promotion'\\).*ambiguous.*5 \\('Promo Flag'\\)")
    },
    "saved fit identifies the duplicated exact header" = function() {
      output <- run_csv(c("Week,Store,price,promo,promo,temp_c", "11/27/2026,0024,12.5,true,false,17"))
      require_error(output, "line 1, column 5 \\('promo'\\).*duplicate exact header.*rename")
    },
    "saved fit ignores padding outside quotes without losing exact header priority" = function() {
      output <- run_csv(c('Week,Store,"price" ,PRICE,Promotion,Temperature C',
                          '11/27/2026,  "0024"  ,12.5,unknown,true,17'))
      require_success(output)
      stopifnot(any(grepl("| 1 | 11/27/2026 | 0024 |", output, fixed = TRUE)))
    },
    "saved fit locates an invalid UTF-8 byte in an export" = function() {
      output <- run_csv(c(csv_header, "11/27/2026,Caf\xe9,12.5,true,17"))
      require_error(output, "line 2, column 2.*invalid UTF-8.*Re-export")
    },
    "saved fit can use one CSV column as a predictor and as a differently spelled key" = function() {
      data <- data.frame(store_id = 1:4, demand = c(5, 7, 12, 13))
      fit <- lm(demand ~ store_id, data = data)
      saveRDS(fit, "key-fit.rds")
      writeLines(c("Store ID,Note", "002,closed"), "shared-key.csv")
      output <- run("key-fit.rds", "shared-key.csv", "--keys", "Store ID")
      require_success(output)
      se <- predict(fit, data.frame(store_id = 2), se.fit = TRUE)$se.fit
      check_rows(output, 1L, list("Store ID" = "002"), se^2, se)
    },
    "saved fit uses the predictor mapping for a key with the same requested name" = function() {
      data <- expand.grid(promo = 0:1, Promotion = c(5, 10))
      data$demand <- c(2, 5, 8, 9)
      fit <- lm(demand ~ promo + Promotion, data = data)
      saveRDS(fit, "two-predictors.rds")
      writeLines(c("Promotion,Promo Flag", "5,pass"), "promotion-key.csv")
      output <- run("two-predictors.rds", "promotion-key.csv", "--keys", "promo")
      require_success(output)
      se <- predict(fit, data.frame(promo = 1, Promotion = 5), se.fit = TRUE)$se.fit
      check_rows(output, 1L, list(promo = "pass"), se^2, se)
    },
    "saved fit normalizes non-breaking spaces in header aliases" = function() {
      output <- run_csv(c(sub("Price", "Price\u00a0", csv_header, fixed = TRUE), csv_row))
      require_success(output)
      stopifnot(identical(grep("^\\| 1 ", output, value = TRUE),
                          grep("^\\| 1 ", run_csv(c(csv_header, csv_row)), value = TRUE)))
    },
    "saved fit skips whitespace-only separators in a multi-column export" = function() {
      output <- run_csv(c(csv_header, csv_row, "  ", "11/28/2026,0025,13.5,false,18"))
      require_success(output)
      stopifnot(any(grepl("| 2 | 11/28/2026 | 0025 |", output, fixed = TRUE)))
    },
    "saved fit preserves UTF-8 row keys from BOM and CRLF exports in the C locale" = function() {
      original <- Sys.getenv("LC_ALL", unset = NA_character_)
      on.exit(if (is.na(original)) Sys.unsetenv("LC_ALL") else Sys.setenv(LC_ALL = original))
      Sys.setenv(LC_ALL = "C")
      store <- "00\u00e97"
      writeBin(charToRaw(paste0('\ufeff" Week "," Store "," PRICE "," Promotion ","Temperature C",Note\r\n',
                                '\r\n11/27/2026,', store, ',"1,250.50",fail,17,"canal, level 2"\r\n')),
               "windows.csv")
      output <- run("csv-fit.rds", "windows.csv", "--keys", "week,store")
      require_success(output)
      stopifnot(any(grepl(paste0("| 1 | 11/27/2026 | ", store, " |"), output, fixed = TRUE, useBytes = TRUE)))
    },
    "saved fit reads raw batch columns and reports row variances beside native standard errors" = function() {
      training <- expand.grid(price = c(8, 10, 12), promo = c(FALSE, TRUE),
                              temperature = c(14, 19), discount_rate = c(0.08, 0.2))
      training$sales <- with(training, 50 - price + 6 * promo + temperature / 2 +
                               3 * discount_rate + sin(seq_len(nrow(training))))
      fit <- lm(sales ~ price + promo + temperature + discount_rate, training)
      saveRDS(fit, "demand fit.rds")
      writeLines(c("Week,Store,Price,Promotion,Temp,Discount Rate,price,Metadata",
                   "2026-08-01,007,ignored,TRUE,26,15%,8.5,keep out",
                   "2026-08-08,009,ignored,fail,21,5%,9.1,keep out",
                   "2026-08-15,002,ignored,pass,25,10%,10,keep out",
                   "2026-08-22,005,ignored,FALSE,22,20%,9.5,keep out"), "raw batch.csv")
      aligned <- data.frame(price = c(8.5, 9.1, 10, 9.5), promo = c(TRUE, FALSE, TRUE, FALSE),
                            temperature = c(26, 21, 25, 22), discount_rate = c(0.15, 0.05, 0.10, 0.20))
      output <- run("demand fit.rds", "raw batch.csv", "--keys", "week,store")
      require_success(output)
      verification <- stats::predict(fit, aligned, se.fit = TRUE)$se.fit
      design <- model.matrix(fit)
      new_design <- model.matrix(delete.response(terms(fit)), aligned)
      covariance <- solve(crossprod(design)) * sum(residuals(fit)^2) / df.residual(fit)
      variance <- rowSums((new_design %*% covariance) * new_design)
      keys <- list(week = paste0("2026-08-", c("01", "08", "15", "22")),
                   store = c("007", "009", "002", "005"))
      check_rows(output, 4L, keys, variance, verification)
      fields <- c("price", "Promotion", "Temp", "Discount Rate", "Week", "Store")
      stopifnot(all(vapply(fields, function(field) any(grepl(paste0("'", field, "'"), output,
                                                            fixed = TRUE)), FALSE)),
                !any(grepl("'Price'|'Metadata'|keep out", output)))

      ambiguous <- sub(",price,", ",PRICE,", readLines("raw batch.csv"), fixed = TRUE)
      writeLines(ambiguous, "ambiguous.csv")
      rejected <- run("demand fit.rds", "ambiguous.csv")
      stopifnot(identical(attr(rejected, "status"), 1L),
                any(grepl("ambiguous", rejected, ignore.case = TRUE)),
                any(grepl("Price", rejected, fixed = TRUE)), any(grepl("PRICE", rejected, fixed = TRUE)))
    },
    "saved fit exports the current batch table as a keyed CSV" = function() {
      writeLines(c(csv_header, "11/27/2026,0042,12.5,true,17",
                   '11/27/2026,"00""43,East",10,false,18'), "current.csv")
      writeLines(c(csv_header, "11/27/2026,0003,8,false,14"), "reference.csv")
      options <- c("--baseline", "reference.csv", "--keys", "Store")
      before <- run("csv-fit.rds", "current.csv", options)
      writeLines("previous report", "meter-review.csv")
      output <- run("csv-fit.rds", "current.csv", options, "--rows", "meter-review.csv")
      require_success(output)
      stopifnot(identical(output, c(before, "Wrote saved fit row report to meter-review.csv.")),
                identical(readBin("meter-review.csv", "raw", n = 3L), as.raw(c(239, 187, 191))))
      csv <- read.csv("meter-review.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM",
                      colClasses = c(Store = "character"))
      se <- predict(csv_fit, data.frame(price = c(12.5, 10), promo = c(TRUE, FALSE),
                                       temp_c = c(17, 18)), se.fit = TRUE)$se.fit
      stopifnot(identical(names(csv), c("Row", "Store", "Prediction variance", "predict() se.fit")),
                identical(csv$Row, 1:2), identical(csv$Store, c("0042", '00"43,East')))
      close_to(csv[["Prediction variance"]], se^2)
      close_to(csv[["predict() se.fit"]], se)

      reference <- readLines("reference.csv")
      require_error(run("csv-fit.rds", "current.csv", options, "--rows", "./reference.csv"),
                    "--rows would overwrite an input file")
      stopifnot(identical(readLines("reference.csv"), reference))
    },
    "saved fit can include the response-scale predicted mean in both row formats" = function() {
      training <- data.frame(event_flag = rep(0:1, each = 3L), boardings = c(18, 20, 22, 32, 35, 38))
      fit <- glm(boardings ~ event_flag, data = training, family = poisson())
      saveRDS(fit, "boarding-fit.rds")
      writeLines(c("Route ID,Event Flag", "007,1", "012,0"), "service.csv")
      output <- run("boarding-fit.rds", "service.csv", "--keys", "Route ID",
                    "--include-mean", "--rows", "service-review.csv")
      require_success(output)
      csv <- read.csv("service-review.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM",
                      colClasses = c("Route ID" = "character"))
      stopifnot(identical(csv[["Route ID"]], c("007", "012")),
                identical(names(csv), c("Row", "Route ID", "Prediction variance",
                                        "predict() se.fit", "Predicted mean")))
      close_to(csv[["Predicted mean"]], c(35, 20))
      table <- grep("^\\|", output, value = TRUE)
      stopifnot(grepl("Predicted mean", table[1L], fixed = TRUE))
      cells <- trimws(vapply(strsplit(table[-c(1L, 2L)], "|", fixed = TRUE), tail, "", n = 1L))
      close_to(as.numeric(cells), c(35, 20))
    },
    "saved fit can include the same per-row threshold decisions as the headline" = function() {
      training <- data.frame(traffic_mbps = c(10, 20, 30, 40), latency_ms = c(19, 20, 25, 34))
      saveRDS(lm(latency_ms ~ traffic_mbps, training), "latency-fit.rds")
      writeLines(c("Cell ID,Traffic Mbps", "0071,30", "0071,40", "0094,50"), "cells.csv")
      writeLines(c("Traffic Mbps", "20", "30"), "reference-cells.csv")
      output <- run("latency-fit.rds", "cells.csv", "--baseline", "reference-cells.csv",
                    "--keys", "Cell ID", "--include-mean", "--include-flags", "--rows", "latency-review.csv")
      require_success(output)
      review <- read.csv("latency-review.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM",
                         colClasses = c("Cell ID" = "character"))
      expected <- c("No", "Yes", "Yes")
      stopifnot(identical(review[["Cell ID"]], c("0071", "0071", "0094")),
                identical(review[["Above variance limit"]], expected),
                grepl("Flag 2 of 3 promotion rows above 2.4 (regular maximum)", output[1L], fixed = TRUE))
      close_to(review[["Predicted mean"]], c(27, 32, 37))
      table <- grep("^\\| [0-9]", output, value = TRUE)
      cells <- trimws(vapply(strsplit(table, "|", fixed = TRUE), tail, "", n = 1L))
      stopifnot(identical(cells, expected))
    },
    "saved fit flags a single BOM and CRLF row at an explicit zero limit using the exact predictor" = function() {
      training <- data.frame(traffic_mbps = c(10, 20, 30, 40), latency_ms = c(19, 20, 25, 34))
      saveRDS(lm(latency_ms ~ traffic_mbps - 1, training), "zero-limit-fit.rds")
      id <- "0071-\u00e9"
      writeBin(charToRaw(enc2utf8(paste0("\ufeffCell ID;Traffic Mbps;traffic_mbps\r\n", id, ";50,0;0,0"))),
               "zero-limit.csv")
      output <- run("zero-limit-fit.rds", "zero-limit.csv", "--keys", "Cell ID", "--semicolon",
                    "--decimal-comma", "--limit", "0", "--include-flags", "--rows", "zero-limit-review.csv")
      require_success(output)
      review <- read.csv("zero-limit-review.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM",
                         encoding = "UTF-8")
      stopifnot(identical(review[["Cell ID"]], id),
                identical(review[["Above variance limit"]], "No"),
                review[["Prediction variance"]] == 0,
                grepl("Flag 0 of 1 rows above 0 (specified limit)", output[1L], fixed = TRUE))
    },
    "saved fit uses an explicit flag limit in place of the baseline maximum" = function() {
      writeLines(c(csv_header, csv_row), "override-batch.csv")
      writeLines(c(csv_header, csv_row), "override-baseline.csv")
      options <- c("--baseline", "override-baseline.csv", "--include-flags")
      reference <- run("csv-fit.rds", "override-batch.csv", options)
      explicit <- run("csv-fit.rds", "override-batch.csv", options, "--limit", "0")
      require_success(reference)
      require_success(explicit)
      stopifnot(grepl("Flag 0 of 1 promotion rows", reference[1L], fixed = TRUE),
                any(endsWith(reference, "| No |")),
                grepl("Flag 1 of 1 promotion rows above 0 (specified limit)", explicit[1L], fixed = TRUE),
                any(endsWith(explicit, "| Yes |")))
    },
    "saved fit flags reject missing thresholds and reserved keys without overwriting a report" = function() {
      writeLines(c(paste0(csv_header, ",Above variance limit"), paste0(csv_row, ",legacy")),
                 "flag-key.csv")
      report <- "flag-key-review.csv"
      output <- run("csv-fit.rds", "flag-key.csv", "--keys", "Above variance limit", "--rows", report)
      require_success(output)
      csv <- read.csv(report, check.names = FALSE, fileEncoding = "UTF-8-BOM")
      stopifnot(identical(csv[["Above variance limit"]], "legacy"))
      previous <- readBin(report, "raw", n = file.size(report))
      flags <- c("--include-flags", "--rows", report)
      require_error(run("csv-fit.rds", "flag-key.csv", flags), "--include-flags needs --baseline or --limit")
      require_error(run("csv-fit.rds", "flag-key.csv", flags, "--limit", "1e-999"), "too small to represent")
      require_error(run("csv-fit.rds", "flag-key.csv", flags, "--limit", "1,5"), "finite nonnegative number")
      require_error(run("csv-fit.rds", "flag-key.csv", flags, "--limit", "0", "--keys", "above variance LIMIT"),
                    "reserved for the saved fit report")
      stopifnot(identical(readBin(report, "raw", n = length(previous) + 1L), previous))
    },
    "saved fit includes a mean for one BOM and CRLF row with a UTF-8 key and an exact predictor" = function() {
      original <- Sys.getenv("LC_ALL", unset = NA_character_)
      on.exit(if (is.na(original)) Sys.unsetenv("LC_ALL") else Sys.setenv(LC_ALL = original))
      Sys.setenv(LC_ALL = "C")
      store <- "00\u00e97"
      writeBin(charToRaw(paste0("\ufeffStore,price,promo,Temperature C,temp_c\r\n",
                                store, ",12.5,true,999,17\r\n")), "mean-windows.csv")
      output <- run("csv-fit.rds", "mean-windows.csv", "--keys", "Store",
                    "--include-mean", "--rows", "mean-windows-report.csv")
      require_success(output)
      stopifnot(any(grepl("temp_c <- 'temp_c'", output, fixed = TRUE, useBytes = TRUE)),
                any(grepl(paste0("| 1 | ", store, " |"), output, fixed = TRUE, useBytes = TRUE)))
      csv <- read.csv("mean-windows-report.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM",
                      colClasses = c(Store = "character"), encoding = "UTF-8")
      expected <- predict(csv_fit, data.frame(price = 12.5, promo = TRUE, temp_c = 17), se.fit = TRUE)
      stopifnot(nrow(csv) == 1L, identical(csv$Store, store))
      close_to(csv[["Predicted mean"]], expected$fit)
      close_to(csv[["Prediction variance"]], expected$se.fit^2)
      close_to(csv[["predict() se.fit"]], expected$se.fit)
    },
    "saved fit reserves the predicted mean heading only when requested and preserves an existing report" = function() {
      writeLines(c("Predicted mean,price,promo,temp_c", "batch-007,12.5,true,17"), "mean-key.csv")
      output <- run("csv-fit.rds", "mean-key.csv", "--keys", "Predicted mean", "--rows", "mean-key-report.csv")
      require_success(output)
      csv <- read.csv("mean-key-report.csv", check.names = FALSE, fileEncoding = "UTF-8-BOM")
      stopifnot(identical(names(csv), c("Row", "Predicted mean", "Prediction variance", "predict() se.fit")),
                identical(csv[["Predicted mean"]], "batch-007"))
      previous <- readBin("mean-key-report.csv", "raw", n = file.size("mean-key-report.csv"))
      require_error(run("csv-fit.rds", "mean-key.csv", "--keys", "predicted MEAN",
                        "--include-mean", "--rows", "mean-key-report.csv"),
                    "--keys cannot use a name reserved for the saved fit report")
      stopifnot(identical(readBin("mean-key-report.csv", "raw", n = length(previous) + 1L), previous))
    },
    "saved fit reports the invalid row without writing a partial predicted mean table" = function() {
      training <- data.frame(rate = c(1, 2, 4, 8), quantity = c(2, 5, 7, 11))
      saveRDS(lm(quantity ~ log(rate), training), "mean-domain-fit.rds")
      writeLines(c("Batch,rate", "007,4", "008,0"), "mean-domain.csv")
      output <- run("mean-domain-fit.rds", "mean-domain.csv", "--include-mean", "--keys", "Batch",
                    "--rows", "mean-domain-report.csv")
      require_error(output, "line 3, column 2 \\('rate'\\).*predicted mean or variance is unavailable")
      stopifnot(!file.exists("mean-domain-report.csv"), !any(grepl("Predicted mean", output, fixed = TRUE)))
    },
    "saved fit comparison leads with the actionable variance threshold" = function() {
      fit <- glm(am ~ wt + hp, data = mtcars, family = binomial())
      saveRDS(fit, "probability.rds")
      regular <- data.frame(wt = c(2.5, 3.2), hp = c(103, 120))
      promotion <- rbind(data.frame(wt = c(1.8, 2.9, 3.6), hp = c(95, 170, 115)), regular)
      write.csv(promotion, "promotion.csv", row.names = FALSE)
      write.csv(regular, "regular.csv", row.names = FALSE)
      output <- run("probability.rds", "promotion.csv", "--baseline", "regular.csv")
      require_success(output)
      response_se <- function(batch) stats::predict(fit, batch, se.fit = TRUE, type = "response")$se.fit
      promotion_variance <- response_se(promotion)^2
      regular_variance <- response_se(regular)^2
      check_headline <- function(line, flagged, limit, source) {
        pattern <- paste0("^Promotion batch variance is ([0-9.e+-]+)x regular\\. ",
                          "Flag ([0-9]+) of ([0-9]+) promotion rows above ([0-9.e+-]+) ",
                          "\\((.*)\\)\\.$")
        fields <- regmatches(line, regexec(pattern, line))[[1L]]
        stopifnot(length(fields) == 6L, identical(as.integer(fields[3:4]), c(flagged, nrow(promotion))),
                  identical(fields[6L], source))
        close_to(as.numeric(fields[2L]), mean(promotion_variance) / mean(regular_variance))
        close_to(as.numeric(fields[5L]), limit)
      }
      # The last two promotion rows duplicate the regular rows exactly.
      # Matrix multiplication may round them differently in batches of different sizes.
      limit <- max(regular_variance)
      flagged <- sum(head(promotion_variance, -nrow(regular)) > limit)
      check_headline(output[1L], flagged, limit, "regular maximum")
      stopifnot(!any(grepl("upper bound", output, ignore.case = TRUE)))
      check_rows(output, nrow(promotion), list(), promotion_variance, response_se(promotion))

      output <- run("probability.rds", "promotion.csv", "--baseline", "regular.csv", "--limit", "0")
      require_success(output)
      check_headline(output[1L], nrow(promotion), 0, "specified limit")

      matrix_output <- run_cli(file.path(examples, "line-training.csv"),
                               file.path(examples, "line-holdout.csv"), "1")
      require_success(matrix_output)
      stopifnot(any(grepl("upper bound", matrix_output, ignore.case = TRUE) &
                      grepl("loose", matrix_output, ignore.case = TRUE)))
    }
  )
  passed <- vapply(names(tests), function(label) {
    tryCatch({
      tests[[label]]()
      cat("PASS ", label, "\n", sep = "")
      TRUE
    }, error = function(error) {
      cat("FAIL ", label, "\n", conditionMessage(error), "\n", sep = "")
      FALSE
    })
  }, FALSE)
  if (!all(passed)) stop("saved fit batch regression tests failed", call. = FALSE)
}

test_fit_batch()
