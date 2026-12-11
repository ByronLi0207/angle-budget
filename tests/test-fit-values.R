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

  run <- function(model, filename, lines, ...) {
    writeLines(lines, filename)
    args <- c("--vanilla", script, "--fit", paste0(model, ".rds"), filename, "--keys", "order", ...)
    suppressWarnings(system2(rscript, shQuote(args), stdout = TRUE, stderr = TRUE))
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
    stopifnot(identical(fields[3L], key),
              isTRUE(all.equal(as.numeric(fields[4L]), unname(variance))))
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
