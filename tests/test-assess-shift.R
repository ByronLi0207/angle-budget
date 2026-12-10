run_tests <- function() {
  script <- normalizePath("scripts/assess-shift.R", mustWork = TRUE)
  rscript <- file.path(R.home("bin"), "Rscript")
  work <- tempfile("shift test ", tmpdir = getwd())
  dir.create(work)
  original_dir <- getwd()
  setwd(work)
  on.exit({
    setwd(original_dir)
    unlink(work, recursive = TRUE)
  })

  write_csv <- function(features, path) {
    write.table(features, path, sep = ",", row.names = FALSE)
  }
  invoke <- function(training = "train.csv", holdout = "holdout.csv", k = "1", variance = NULL) {
    suppressWarnings(system2(rscript, shQuote(c("--vanilla", script, training, holdout, k, variance)),
                             stdout = TRUE, stderr = TRUE))
  }
  report <- function(...) {
    output <- invoke(...)
    if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
    fields <- strsplit(output, "=", fixed = TRUE)
    stopifnot(all(lengths(fields) == 2L))
    values <- type.convert(vapply(fields, `[`, "", 2L), as.is = TRUE)
    stopifnot(is.numeric(values))
    setNames(values, vapply(fields, `[`, "", 1L))
  }
  close_to <- function(actual, expected) {
    stopifnot(isTRUE(all.equal(unname(actual), expected, tolerance = 1e-10)))
  }
  expect_error <- function(pattern, ...) {
    output <- invoke(...)
    stopifnot(identical(attr(output, "status"), 1L), length(output) == 1L,
              grepl(pattern, output, ignore.case = TRUE))
  }

  x <- diag(c(4, 2, 1))
  theta <- pi / 6
  rotation <- matrix(c(cos(theta), sin(theta), 0, -sin(theta), cos(theta), 0, 0, 0, 1), 3)
  z <- sqrt(3) * diag(c(3, 2, 1)) %*% t(rotation)
  colnames(x) <- colnames(z) <- c("Flow", "Current", "Pressure")
  write_csv(x, "train.csv")
  write_csv(z, "holdout.csv")
  result <- report()

  # Direct least squares and a sweep over boundary directions use no risk helpers.
  least_squares <- solve(crossprod(x), t(x))
  direct <- mean(rowSums((z %*% least_squares)^2))
  trace_weights <- tcrossprod(least_squares)
  swept <- vapply(seq(0, 2 * pi, length.out = 361L), function(azimuth) {
    direction <- c(cos(theta), sin(theta) * cos(azimuth), sin(theta) * sin(azimuth))
    covariance <- 4 * diag(3) + 5 * tcrossprod(direction)
    sum(covariance * trace_weights)
  }, 0)
  close_to(result["max_angle_degrees"], 30)
  close_to(result["empirical_noise_risk"], direct)
  close_to(result["empirical_noise_risk_upper"], max(swept))
  stopifnot(result[["empirical_noise_risk"]] < result[["empirical_noise_risk_upper"]])
  doubled <- report(variance = "2")
  risk_fields <- c("empirical_noise_risk", "empirical_noise_risk_upper")
  close_to(doubled[risk_fields], unname(2 * result[risk_fields]))
  cat("PASS shift angle and risk agree with least squares and a rotation sweep\n")

  # The fourth feature carries target energy outside the retained training space.
  write_csv(cbind(x, Offset = 0), "wide train.csv")
  write_csv(cbind(z, Offset = c(1e6, -1e6, 1e6)), "wide holdout.csv")
  wide <- report("wide train.csv", "wide holdout.csv")
  close_to(wide[c("features", "retained_rank")], c(4, 3))
  measures <- c("max_angle_degrees", risk_fields)
  close_to(wide[measures], unname(result[measures]))
  cat("PASS shift ignores holdout energy outside the retained training space\n")

  tied_design <- diag(c(4, 3, 2, 1))
  tied <- diag(c(4, 3, 3, 1))
  colnames(tied_design) <- colnames(tied) <- c(colnames(z), "Offset")
  write_csv(tied_design, "tie train.csv")
  write_csv(tied, "tied.csv")
  tie <- report("tie train.csv", "tied.csv", k = "2")
  stopifnot(is.na(tie[["max_angle_degrees"]]))
  # At 90 degrees the upper bound puts the high levels in the two weakest directions.
  close_to(tie["empirical_noise_risk_upper"], sum(c(9, 9, 16, 16) / (4 * diag(tied_design)^2)))
  cat("PASS shift reports a conservative bound for an unidentified leading plane\n")

  writeLines(c("Flow,Current,Pressure", "1,1024.5,3", "4,-2000,6", "7,8000,10"), "clean.csv")
  exported <- paste0("\ufeff pressure ,FLOW,current\r\n3,1,\"1,024.5\"\r\n \r\n",
                     "6,4,\"-2,000\"\r\n10,7,\"8,000\"")
  writeBin(charToRaw(enc2utf8(exported)), "export.csv")
  stopifnot(identical(report(holdout = "clean.csv"), report(holdout = "export.csv")))
  cat("PASS shift accepts BOM, CRLF, blank lines, reordered headings and quoted thousands\n")

  writeLines(c("", "FLOW,Pressure", "1,3"), "missing.csv")
  expect_error('missing.csv.*line 2, column.*Current.*missing', holdout = "missing.csv")
  writeLines(c("Flow,Current,Pressure", "1,2,3", "", "4,5"), "short.csv")
  expect_error('short.csv.*line 4, column.*Pressure.*missing', holdout = "short.csv")
  writeLines(c("Flow,Current,Pressure", '1,"12,34",3'), "grouping.csv")
  expect_error('grouping.csv.*line 2, column.*Current.*number', holdout = "grouping.csv")
  writeLines(c("Flow,Current,Pressure", '1,"20"oops,3'), "quotes.csv")
  expect_error('quotes.csv.*line 2, column 2.*quot', holdout = "quotes.csv")
  writeLines(c("Flow,Current,Pressure", "1,1e999,3"), "overflow.csv")
  expect_error('overflow.csv.*line 2, column.*Current.*finite', holdout = "overflow.csv")
  writeLines(c("Flow,Current,flow", "1,2,3"), "duplicate.csv")
  expect_error('duplicate.csv.*line 1, column 3.*duplicate', holdout = "duplicate.csv")
  writeLines(c("Flow,Current,Pressure,Extra", "1,2,3,4"), "extra.csv")
  expect_error('extra.csv.*line 1, column 4.*Extra.*unexpected', holdout = "extra.csv")
  expect_error('k must be an integer.*retained rank', k = "2")
  cat("PASS shift rejects invalid data with line and column diagnostics\n")
}

run_tests()
