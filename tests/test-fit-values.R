test_fit_values <- function() {
  script <- normalizePath("scripts/assess-shift.R", mustWork = TRUE)
  rscript <- file.path(R.home("bin"), "Rscript")
  work <- tempfile("fit values test ")
  dir.create(work)
  previous <- getwd()
  setwd(work)
  on.exit({
    setwd(previous)
    unlink(work, recursive = TRUE)
  })

  training <- data.frame(sales = c(1, 3, 2, 5), volume = 1:4,
                         promo = c(0.05, 0.10, 0.11, 0.15),
                         ship_date = as.Date("2026-06-01") + 0:3,
                         depot = factor(c("Ambient", "Cold", "Ambient", "Cold")),
                         promoted = c(TRUE, FALSE, TRUE, FALSE))
  fits <- list(volume = lm(sales ~ volume - 1, training),
               discount = lm(sales ~ promo, training),
               dates = lm(sales ~ ship_date, training),
               depot = lm(sales ~ depot, training),
               flags = lm(sales ~ promoted, training),
               log_volume = lm(sales ~ log(volume), training))
  for (model in names(fits)) saveRDS(fits[[model]], paste0(model, ".rds"))

  run_file <- function(model, filename, ..., keys = "order") {
    args <- c("--vanilla", script, "--fit", paste0(model, ".rds"), filename, "--keys", keys, ...)
    suppressWarnings(system2(rscript, shQuote(args), stdout = TRUE, stderr = TRUE))
  }
  run <- function(model, filename, lines, ...) {
    writeLines(lines, filename)
    run_file(model, filename, ...)
  }
  expect_error <- function(output, fragments) {
    contains <- function(fragment) any(grepl(fragment, output, fixed = TRUE))
    if (!identical(attr(output, "status"), 1L) || !all(vapply(fragments, contains, logical(1L)))) {
      stop("expected an error containing ", paste(fragments, collapse = "; "),
           "\nactual output:\n", paste(output, collapse = "\n"), call. = FALSE)
    }
  }
  one_row <- function(output, key, variance) {
    if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"), call. = FALSE)
    row <- grep("^\\| 1 \\|", output, value = TRUE)
    stopifnot(length(row) == 1L)
    fields <- trimws(strsplit(row, "|", fixed = TRUE)[[1L]])
    stopifnot(identical(charToRaw(fields[3L]), charToRaw(enc2utf8(key))),
              isTRUE(all.equal(as.numeric(fields[4L]), unname(variance))))
  }
  read_utf8_report <- function(path) {
    lines <- readLines(path, encoding = "UTF-8")
    lines[1L] <- sub("^\ufeff", "", lines[1L])
    read.csv(text = lines, check.names = FALSE, colClasses = c(order = "character"), encoding = "UTF-8")
  }

  cases <- list(
    "saved fit accepts ISO calendar dates and rejects ambiguous or invalid dates" = function() {
      output <- run("dates", "dispatch.csv", c("Ship Date,Order", "2026-06-06,0001"))
      date <- data.frame(ship_date = as.Date("2026-06-06"))
      one_row(output, "0001", predict(fits$dates, date, se.fit = TRUE)$se.fit^2)
      for (date in c("06/07/2026", "2026-06-31")) {
        output <- run("dates", "bad-date.csv", c("Ship Date,Order", paste0(date, ",0002")))
        expect_error(output, c("line 2, column 1 ('Ship Date')", "YYYY-MM-DD"))
      }
    },
    "saved fit reads UTC meter timestamps with exact header priority" = function() {
      time <- as.POSIXct("2026-11-26 12:00:00", tz = "UTC") + 0:3 * 86400
      data <- data.frame(timestamp_utc = time, hourly_kwh = c(51, 52, 55, 60))
      saveRDS(lm(hourly_kwh ~ timestamp_utc, data), "meter.rds")
      writeLines(c("Timestamp UTC", "2026-11-27T12:00:00Z", "2026-11-28T12:00:00Z"), "typical.csv")
      output <- run("meter", "current.csv",
                    c("Timestamp UTC,timestamp_utc,Order",
                      "2026-11-27T12:00:00Z,2026-11-30T12:00:00Z,0042"),
                    "--baseline", "typical.csv")
      one_row(output, "0042", 3)
      stopifnot(any(grepl("timestamp_utc <- 'timestamp_utc'", output, fixed = TRUE)),
                any(grepl("timestamp_utc <- 'Timestamp UTC'", output, fixed = TRUE)))
      for (value in c("2026-11-30T12:00:00", "2026-11-30T24:00:00Z", "2026-11-31T12:00:00Z")) {
        output <- run("meter", "bad-time.csv", c("Timestamp UTC,Order", paste0(value, ",0042")))
        expect_error(output, c("line 2, column 1 ('Timestamp UTC')", "YYYY-MM-DDTHH:MM:SSZ"))
      }
    },
    "saved fit scores offset and fractional timestamps while preserving the original keys" = function() {
      start <- as.POSIXct("2026-12-08 07:30:00", tz = "UTC")
      calibration <- data.frame(observed_at = start + 0:3 * 900, drift_c = c(0.1, 0.1, 0.3, 0.7))
      fit <- lm(drift_c ~ observed_at, calibration)
      saveRDS(fit, "drift.rds")
      timestamps <- c("2026-12-07T23:52:30.125-08:00", "2026-12-08T13:22:30.125+05:30",
                      "2026-12-08T07:52:30.125Z", "2026-12-08T08:15:00Z")
      orders <- sprintf("%04d", seq_along(timestamps))
      writeLines(c("Observed At", timestamps[3L]), "drift-reference.csv")
      output <- run("drift", "logger.csv",
                    c("Observed At,observed_at,Order", paste("unused", timestamps, orders, sep = ",")),
                    "--baseline", "drift-reference.csv", "--include-mean", "--include-flags",
                    "--rows", "drift-review.csv", keys = "order,observed_at")
      if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"), call. = FALSE)
      report <- read_utf8_report("drift-review.csv")
      instant <- start + c(rep(1350.125, 3L), 2700)
      expected <- predict(fit, data.frame(observed_at = instant), se.fit = TRUE)
      stopifnot(identical(report$order, orders),
                identical(report$observed_at, timestamps),
                isTRUE(all.equal(report[["Prediction variance"]], unname(expected$se.fit^2), tolerance = 1e-10)),
                isTRUE(all.equal(report[["Predicted mean"]], unname(expected$fit), tolerance = 1e-10)),
                identical(report[["Above variance limit"]], c("No", "No", "No", "Yes")),
                grepl("Flag 1 of 4 promotion rows", output[1L], fixed = TRUE))

      previous <- readLines("drift-review.csv")
      for (value in c("2026-12-08T07:52:30.125", "2026-12-08T07:52:30.+08:00",
                      "2026-12-08T07:52:30+08:60", "2026-12-08T07:52:30+24:00",
                      "2026-12-08T07:52:60.125Z", "2026-02-29T07:52:30.125-08:00")) {
        output <- run("drift", "bad-logger.csv", c("Observed At,Order", paste0(value, ",0042")),
                      "--rows", "drift-review.csv")
        expect_error(output, c("line 2, column 1 ('Observed At')", "valid timestamp"))
        stopifnot(identical(readLines("drift-review.csv"), previous))
      }
    },
    "saved fit rejects boolean labels for a continuous promotion predictor" = function() {
      output <- run("discount", "discount-flags.csv", c("Promotion,Order", "pass,0004"))
      expect_error(output, c("line 2, column 1 ('Promotion')", "decimal point"))
      output <- run("discount", "discount-percent.csv", c("Promotion,Order", "15%,0004"))
      one_row(output, "0004", predict(fits$discount, data.frame(promo = 0.15), se.fit = TRUE)$se.fit^2)
      output <- run("flags", "logical-percent.csv", c("Promoted,Order", "100%,0014"))
      one_row(output, "0014", predict(fits$flags, data.frame(promoted = TRUE), se.fit = TRUE)$se.fit^2)
    },
    "saved fit distinguishes a decimal comma from valid thousands grouping" = function() {
      output <- run("volume", "localized-volume.csv", c("Volume,Order", '"12,50",0005'))
      expect_error(output, c("line 2, column 1 ('Volume')", "decimal point", "12.5"))
      output <- run("volume", "grouped-volume.csv", c("Volume,Order", '"1,024.5",0006'))
      one_row(output, "0006", 0.03 * 1024.5^2)
    },
    "saved fit reads decimal commas in the batch and baseline with an explicit flag" = function() {
      writeLines(c("Volume", '"2,00"'), "comma-baseline.csv")
      output <- run("volume", "localized-volume.csv", c("Volume,Order", '"1,234",0005'),
                    "--decimal-comma", "--baseline", "comma-baseline.csv")
      one_row(output, "0005", 0.03 * 1.234^2)
      stopifnot(grepl("0.380689x regular", output[1L], fixed = TRUE))
    },
    "saved fit reads semicolon exports with decimal commas in both batches" = function() {
      writeLines(c("Volume;Order", "2,00;0004"), "semicolon-baseline.csv")
      output <- run("volume", "semicolon-batch.csv",
                    c("Volume;Order;Notes", '1,234;0005;"Replicate; confirmed"'),
                    "--semicolon", "--decimal-comma", "--baseline", "semicolon-baseline.csv",
                    "--rows", "semicolon-review.csv")
      one_row(output, "0005", 0.03 * 1.234^2)
      stopifnot(grepl("0.380689x regular", output[1L], fixed = TRUE),
                identical(read.csv("semicolon-review.csv", colClasses = c(order = "character"))$order, "0005"))
    },
    "semicolon exports preserve a quoted UTF-8 key and favor the exact predictor header" = function() {
      original <- Sys.getenv("LC_ALL", unset = NA_character_)
      on.exit(if (is.na(original)) Sys.unsetenv("LC_ALL") else Sys.setenv(LC_ALL = original))
      Sys.setenv(LC_ALL = "C")
      key <- 'Caf\u00e9; "north"'
      batch <- paste0("\ufeffVolume;volume;VOLUME;Order;Note\r\n",
                      '999;12.5;888;"Caf\u00e9; ""north""";"Probe; calibrated', '\r\ntwice"')
      writeBin(charToRaw(enc2utf8(batch)), "semicolon-windows.csv")
      output <- run_file("volume", "semicolon-windows.csv", "--semicolon",
                         "--rows", "semicolon-windows-report.csv")
      one_row(output, key, 0.03 * 12.5^2)
      report <- read_utf8_report("semicolon-windows-report.csv")
      stopifnot(identical(report$order, key),
                isTRUE(all.equal(report[["Prediction variance"]], 0.03 * 12.5^2)))
    },
    "semicolon exports reject invalid values and records before replacing a report" = function() {
      previous <- charToRaw("previous report\r\n")
      writeBin(previous, "semicolon-previous.csv")
      reject <- function(lines, expected) {
        output <- run("volume", "bad-semicolon.csv", lines, "--semicolon",
                      "--decimal-comma", "--rows", "semicolon-previous.csv")
        expect_error(output, expected)
        stopifnot(identical(readBin("semicolon-previous.csv", "raw", n = 100L), previous))
      }
      reject(c("Volume;volume;Order", "42,0;;0006"),
             c("line 2, column 2 ('volume')", "missing value"))
      reject(c("Volume;Order", "1.234,56;0006"),
             c("line 2, column 1 ('Volume')", "no grouping"))
      reject(c("Volume;VOLUME;Order", "1,5;2,5;0006"),
             c("line 1, column 1 ('Volume')", "ambiguous headers for 'volume'", "'VOLUME'"))
      reject(c("Volume;Order;Note", '1,5;"0006"x;closed'),
             c("line 2, column 2", "invalid CSV quoting"))
      reject(c("Volume;Order;Note", "1,5;0006"),
             c("line 2, column 3 ('Note')", "expected 3 fields but found 2", "Use semicolons"))
      reject(c("Volume;Order;Note", "1,5;0006;north;annex"),
             c("line 2, column 4", "unexpected field", "quote fields containing semicolons"))

      invalid_utf8 <- c(charToRaw("Volume;Order;Note\n1,5;Caf"), as.raw(0xe9), charToRaw(";closed\n"))
      writeBin(invalid_utf8, "bad-semicolon-encoding.csv")
      output <- run_file("volume", "bad-semicolon-encoding.csv", "--semicolon",
                         "--decimal-comma", "--rows", "semicolon-previous.csv")
      expect_error(output, c("line 2, column 2", "invalid UTF-8"))
      stopifnot(identical(readBin("semicolon-previous.csv", "raw", n = 100L), previous))
    },
    "decimal comma preserves a single UTF-8 row and favors the exact predictor header" = function() {
      key <- "Caf\u00e9-0009"
      writeBin(charToRaw(enc2utf8(paste0('\ufeffVolume,volume,Order\r\n"999,0","1,234",', key, "\r\n"))),
               "decimal-bom.csv")
      args <- c("--vanilla", script, "--fit", "volume.rds", "decimal-bom.csv", "--keys", "order",
                "--decimal-comma", "--include-mean", "--rows", "decimal-report.csv")
      output <- suppressWarnings(system2(rscript, shQuote(args), stdout = TRUE, stderr = TRUE))
      one_row(output, key, 0.03 * 1.234^2)
      report <- read_utf8_report("decimal-report.csv")
      stopifnot(identical(report$order, key),
                isTRUE(all.equal(report[["Predicted mean"]], 1.234 * coef(fits$volume)[[1L]])))
      output <- run("volume", "conflicting-aliases.csv", c("Volume,VOLUME,Order", '"1,234","2,34",0009'),
                    "--decimal-comma")
      expect_error(output, c("ambiguous headers for 'volume'", "'Volume'", "'VOLUME'"))
    },
    "decimal comma rejects incomplete and mixed numeric fields before writing a report" = function() {
      writeLines("previous report", "decimal-previous.csv")
      for (value in c('"1,"', '"1.234,56"', '"1\u202f234,56"', "1.234", "1e-999", "1e999", "")) {
        output <- run("volume", "bad-decimal.csv", c("Volume,Order", paste0(value, ",0010")),
                      "--decimal-comma", "--rows", "decimal-previous.csv")
        reason <- if (nzchar(value)) "no grouping" else "missing value"
        expect_error(output, c("line 2, column 1 ('Volume')", reason))
        stopifnot(identical(readLines("decimal-previous.csv"), "previous report"))
      }
      percent <- run("volume", "decimal-percent.csv", c("Volume,Order", '"1,25e2%",0011'),
                     "--decimal-comma")
      one_row(percent, "0011", 0.03 * 1.25^2)
      flag <- run("flags", "decimal-flag.csv", c("Promoted,Order", '"1,000",0012'), "--decimal-comma")
      one_row(flag, "0012", predict(fits$flags, data.frame(promoted = TRUE), se.fit = TRUE)$se.fit^2)
    },
    "saved fit explains how to correct an empty numeric field" = function() {
      output <- run("volume", "missing-volume.csv", c("Volume,Order", "3,0012", ",0013"))
      expect_error(output, c("line 3, column 1 ('Volume')", "missing value", "remove the incomplete row"))
    },
    "saved fit shows an allowed label when an export contains an unknown fitted level" = function() {
      output <- run("depot", "regional-depot.csv", c("Depot,Order", "Frozen,0015"))
      expect_error(output, c("line 2, column 1 ('Depot')", "Frozen", "Use a fitted level such as 'Ambient'"))
    },
    "saved fit identifies the row and predictor behind a formula domain error" = function() {
      output <- run("log_volume", "log-domain.csv", c("Volume,Order", "2,0010", "", "-1,0011"))
      expect_error(output, c("line 4, column 1 ('Volume')", "range used by the fitted formula"))
    },
    "saved fit identifies the row and predictor behind a variance overflow" = function() {
      output <- run("volume", "out-of-range.csv", c("Volume,Order", "1e200,0009"))
      expect_error(output, c("line 2, column 1 ('Volume')", "range used by the fitted formula"))
    },
    "saved fit keeps a positive underflowing comparison from reporting zero" = function() {
      writeLines(c("Volume,Order", "1e150,0008"), "bulk-reference.csv")
      output <- run("volume", "trace-batch.csv", c("Volume,Order", "1e-150,0007"),
                    "--baseline", "bulk-reference.csv")
      stopifnot(grepl("ratio is below the supported positive numeric range", output[1L], fixed = TRUE))
      one_row(output, "0007", 3e-302)
      row <- grep("^\\| 1 \\|", output, value = TRUE)
      variance <- as.numeric(trimws(strsplit(row, "|", fixed = TRUE)[[1L]])[4L])
      stopifnot(abs(variance / 3e-302 - 1) < 1e-12)
    }
  )
  passed <- vapply(names(cases), function(label) {
    tryCatch({
      cases[[label]]()
      cat("PASS ", label, "\n", sep = "")
      TRUE
    }, error = function(error) {
      cat("FAIL ", label, "\n", conditionMessage(error), "\n", sep = "")
      FALSE
    })
  }, logical(1L))
  if (!all(passed)) stop("saved fit value regression tests failed", call. = FALSE)
}

test_fit_values()
