run_tests <- function() {
  script <- normalizePath("scripts/assess-shift.R", mustWork = TRUE)
  rscript <- file.path(R.home("bin"), "Rscript")
  work <- tempfile("shift test ")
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
  run_cli <- function(args, stderr = TRUE) {
    suppressWarnings(system2(rscript, shQuote(c("--vanilla", script, args)),
                             stdout = TRUE, stderr = stderr))
  }
  invoke <- function(training = "train.csv", holdout = "holdout.csv", k = "1", variance = NULL,
                     flags = NULL) {
    run_cli(c(training, holdout, k, variance, flags))
  }
  report <- function(...) {
    output <- invoke(..., flags = "--details")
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

  help <- run_cli("--help", stderr = "help-stderr.txt")
  stopifnot(is.null(attr(help, "status")), length(readLines("help-stderr.txt")) == 0L,
            any(grepl("TRAIN.csv HOLDOUT.csv K", help, fixed = TRUE)),
            any(grepl("examples/line-holdout.csv", help, fixed = TRUE)),
            identical(run_cli("-h"), help))
  cat("PASS shift help exits successfully and prints usage and an example to stdout\n")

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

  summary <- invoke()
  stopifnot(is.null(attr(summary, "status")),
            grepl(sprintf("%.12g", result[["empirical_noise_risk"]]), summary[1L], fixed = TRUE),
            any(grepl(sprintf("%.12g", result[["empirical_noise_risk_upper"]]), summary, fixed = TRUE)),
            any(grepl("README.md", summary, fixed = TRUE)))
  stopifnot(identical(run_cli(c("--details", "train.csv", "holdout.csv", "1")),
                      invoke(flags = "--details")))

  expect_error('usage: Rscript --vanilla scripts/assess-shift.R', k = NULL)
  expect_error('third argument k.*positive integer.*1.5', training = "absent.csv", k = "1.5")
  expect_error('fourth argument.*noise variance.*nonnegative.*-1', variance = "-1")
  expect_error('fourth argument.*noise variance.*too small', variance = "1e-999")
  expect_error('fourth argument.*noise variance.*too small', variance = "-1e-999")
  expect_error('fourth argument.*noise variance.*too small', variance = "0x1p-9999")
  zero_noise <- report(variance = "0e-100")
  close_to(zero_noise[risk_fields], c(0, 0))
  close_to(report(variance = "0x0p-9999")[risk_fields], c(0, 0))
  cat("PASS shift validates command arguments without silently rounding variance to zero\n")

  expect_error('retained rank is 3.*use k <= 1', k = "2")
  write_csv(x * 0, "zero train.csv")
  expect_error('retained rank is 0.*angle calculation.*at least two independent directions',
               training = "zero train.csv")
  writeLines(c("Flow", "1", "2", "3"), "single train.csv")
  writeLines(c("Flow", "2", "4"), "single holdout.csv")
  expect_error('retained rank is 1.*angle calculation.*at least two independent directions',
               training = "single train.csv", holdout = "single holdout.csv")
  cat("PASS shift explains how to correct an insufficient retained rank\n")

  # The fourth feature carries target energy outside the retained training space.
  write_csv(cbind(x, Offset = 0), "wide train.csv")
  write_csv(cbind(z, Offset = c(1e6, -1e6, 1e6)), "wide holdout.csv")
  wide <- report("wide train.csv", "wide holdout.csv")
  close_to(wide[c("features", "retained_rank")], c(4, 3))
  measures <- c("max_angle_degrees", risk_fields)
  close_to(wide[measures], unname(result[measures]))
  cat("PASS shift ignores holdout energy outside the retained training space\n")

  # The only holdout row is an exact training row. In the square fit its
  # prediction variance is 1. Duplicating that direction at twice its scale
  # in a tall fit reduces the variance to 1 / (1 + 2^2).
  writeLines(c("Flow,Current", "35,37",
               paste(sprintf("%.17g", c(37, -35) * 2^-48), collapse = ",")), "weak.csv")
  writeLines(c("Flow,Current", "35,37"), "aligned.csv")
  close_to(report("weak.csv", "aligned.csv")[["empirical_noise_risk"]], 1)
  writeLines(c(readLines("weak.csv"), "70,74"), "weak tall.csv")
  close_to(report("weak tall.csv", "aligned.csv")[["empirical_noise_risk"]], 1 / 5)
  cat("PASS shift preserves empirical risk along ill-conditioned training directions\n")

  # Rescaling both designs leaves the rank, angle and risk unchanged.
  # With two retained modes and k=1, the upper bound is exact.
  for (unit in c(1, 1e-160, 1e160)) {
    writeLines(c("Flow,Current", paste0(2 * unit, ",0"), paste0("0,", unit)), "scaled.csv")
    writeLines(c("Flow,Current", paste(2 * unit, unit, sep = ",")), "scaled holdout.csv")
    scaled <- report("scaled.csv", "scaled holdout.csv")
    close_to(scaled[c("retained_rank", measures)], c(2, atan(0.5) * 180 / pi, 2, 2))
  }
  writeLines(c("Flow,Current", "0,0"), "zero holdout.csv")
  zero <- report("scaled.csv", "zero holdout.csv")
  stopifnot(is.na(zero[["max_angle_degrees"]]), all(zero[risk_fields] == 0))
  writeLines(c("Flow,Current", "2e140,1e140"), "mixed units.csv")
  mixed <- report("scaled.csv", "mixed units.csv", variance = "1e308")
  close_to(mixed[risk_fields] / 2e268, c(1, 1))
  cat("PASS shift handles small and large common units and an all-zero holdout\n")

  tied_design <- diag(c(4, 3, 2, 1))
  tied <- diag(c(4, 3, 3, 1))
  colnames(tied_design) <- colnames(tied) <- c(colnames(z), "Offset")
  write_csv(tied_design, "tie train.csv")
  write_csv(tied, "tied.csv")
  tie <- report("tie train.csv", "tied.csv", k = "2")
  stopifnot(is.na(tie[["max_angle_degrees"]]))
  # At 90 degrees the upper bound puts the high levels in the two weakest directions.
  close_to(tie["empirical_noise_risk_upper"], sum(c(9, 9, 16, 16) / (4 * diag(tied_design)^2)))
  stopifnot(any(grepl("90 degrees", invoke("tie train.csv", "tied.csv", k = "2"), fixed = TRUE)))
  cat("PASS shift reports a conservative bound for an unidentified leading plane\n")

  writeLines(c("Flow,Current,Pressure", "1,1024.5,3", "4,-2000,6", "7,8000,10",
               "8,1250,11", "9,12480,12", "10,1250.5,13", "11,-1234567,14"), "clean.csv")
  exported <- paste0("\ufeff pressure ,FLOW,current\r\n3,1,\"1,024.5\"\r\n \r\n",
                     "6,4,\"-2,000\"\r\n10,7,\"8,000\"\r\n",
                     "11,8,\"1,250\"\r\n12,9,\"+12,480\"\r\n",
                     "13,10,\"1,250.5\"\r\n14,11,\"-1,234,567\"")
  writeBin(charToRaw(enc2utf8(exported)), "export.csv")
  stopifnot(identical(report(holdout = "clean.csv"), report(holdout = "export.csv")))
  cat("PASS shift accepts BOM, CRLF, blank lines, reordered headings and quoted thousands\n")

  # Three-row groups cross the parser's batch boundary.
  plain_rows <- c(" +.3e1, +1., -0e-400 ", "", "6,4,+2.25E+3", "10,7,-8e3")
  quoted_rows <- c('1,"0",3', '4,"2,250",6', '7,"-8,000",10')
  writeLines(c(" Pressure,flow,Current", rep(plain_rows, 1366L)), "plain.csv")
  writeLines(c("Flow,Current,Pressure", rep(quoted_rows, 1366L)), "quoted.csv")
  stopifnot(identical(report(holdout = "plain.csv"), report(holdout = "quoted.csv")))
  cat("PASS shift reads the same values from plain and quoted numeric exports\n")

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
  expect_error('extra.csv.*line 1, column 4.*Extra.*unexpected.*remove', holdout = "extra.csv")
  writeLines(c("Flow,Current,Pressure,Lot", "1,2,3,A41"), "lot.csv")
  expect_error('lot.csv.*line 2, column 4.*Lot.*decimal.*remove.*metadata', training = "lot.csv")
  writeLines(c("Flow,Current,Pressure", "1,2,3", "", "4, ,6", "7,8"), "empty.csv")
  expect_error('empty.csv.*line 4, column 2.*Current.*missing.*supply', holdout = "empty.csv")
  writeLines(c("Flow,Current,Pressure", "1,2,3", '4,"N/A",6', '7,"8"oops,9'), "na.csv")
  expect_error('na.csv.*line 3, column 2.*Current.*missing.*supply', holdout = "na.csv")
  writeLines(c("Flow,Current,Pressure", "1,-1e-400,3"), "underflow.csv")
  expect_error('underflow.csv.*line 2, column 2.*Current.*too small.*unit', holdout = "underflow.csv")
  writeLines(c("Flow,Current,Pressure", '1,"1,001e-400",3'), "grouped underflow.csv")
  expect_error('line 2, column 2.*Current.*too small', holdout = "grouped underflow.csv")
  writeBin(c(charToRaw('Flow,Current,Pressure\n"1,024",2,'), as.raw(0xff), charToRaw("\n")),
           "encoding.csv")
  expect_error('encoding.csv.*line 2, column 3.*invalid UTF-8.*re-export', holdout = "encoding.csv")
  expect_error('k must be an integer.*retained rank', k = "2")
  cat("PASS shift rejects invalid data with line and column diagnostics\n")

  compare <- function(baseline = "normal.csv", holdout = "check.csv", training = "rank one.csv",
                      variance = NULL, flags = NULL) {
    run_cli(c(training, holdout, variance, "--baseline", baseline, flags))
  }
  compare_details <- function(..., flags = NULL) {
    output <- compare(..., flags = c(flags, "--details"))
    if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
    fields <- strsplit(output, "=", fixed = TRUE)
    stopifnot(all(lengths(fields) == 2L))
    setNames(vapply(fields, `[`, "", 2L), vapply(fields, `[`, "", 1L))
  }
  writeLines(c("Flow,Current", "1,1", "2,2", "3,3"), "rank one.csv")
  writeLines(c("Flow,Current", "1,1", "2,2"), "normal.csv")
  writeLines(c("Flow,Current", "3,1", "3,5"), "check.csv")

  # Ordinary least squares on the identifiable scalar row coordinate a gives
  # variance sigma^2 * a^2 / 14. The check rows have a = 2, 4 and each leaves
  # squared residual 2, with total squared feature energy 10 + 34.
  fields <- c("retained_rank", "holdout_noise_risk", "baseline_noise_risk",
              "noise_risk_difference", "noise_risk_ratio", "holdout_outside_energy_fraction")
  comparison <- compare_details(variance = "2")
  close_to(as.numeric(comparison[fields]), c(1, 10 / 7, 5 / 14, 15 / 14, 4, 1 / 11))
  summary <- compare(flags = c("--limit", "0.5"))
  stopifnot(is.null(attr(summary, "status")), grepl("training noise", summary[1L], fixed = TRUE),
            any(grepl("exceeds", summary, fixed = TRUE)))
  below <- compare(flags = c("--limit", "1", "--json"))
  stopifnot(is.null(attr(below, "status")), length(below) == 1L,
            startsWith(below, "{"), endsWith(below, "}"),
            grepl('"exceeds_limit":false', below, fixed = TRUE))
  writeLines(c("Flow", "1"), "unit row.csv")
  equal <- compare(training = "unit row.csv", holdout = "unit row.csv",
                   baseline = "unit row.csv", flags = c("--limit", "1", "--json"))
  stopifnot(grepl('"exceeds_limit":false', equal, fixed = TRUE))
  cat("PASS comparison agrees with scalar least squares and checks the holdout limit\n")

  writeLines(c("Flow,Current", "3,1"), "one check.csv")
  unequal_batches <- compare(holdout = "one check.csv")
  stopifnot(is.null(attr(unequal_batches, "status")),
            "Row counts are 3 for training, 1 for holdout, and 2 for baseline." %in% unequal_batches)
  cat("PASS comparison shows the row count for each batch in the default report\n")

  near_limit <- c("--limit", "0.9999999999999")
  near <- compare(training = "unit row.csv", holdout = "unit row.csv",
                  baseline = "unit row.csv", flags = near_limit)
  stopifnot(is.null(attr(near, "status")), length(near) == 4L)
  shown_risk <- as.numeric(sub("^.* is ([^ ]+) on the holdout.*$", "\\1", near[1L]))
  shown_limit <- as.numeric(sub("^.* exceeds the limit of (.*)\\.$", "\\1", near[2L]))
  stopifnot(shown_risk == 1, shown_risk > shown_limit)
  near_details <- compare_details(training = "unit row.csv", holdout = "unit row.csv",
                                  baseline = "unit row.csv", flags = near_limit)
  stopifnot(near_details[["exceeds_limit"]] == "true",
            as.numeric(near_details[["holdout_noise_risk"]]) > as.numeric(near_details[["limit"]]))
  cat("PASS comparison displays enough digits to verify a close limit decision\n")

  writeLines(c("x,y,z", "200000000000000,200000000000000,200000000000000",
               "200000000000000,200000000000001,200000000000000"), "near collinear holdout.csv")
  rows <- readLines("near collinear holdout.csv")
  writeLines(c(rows, rows[2L]), "near collinear training.csv")
  # Averaging the two responses at the repeated row gives variance 1/2.
  # The other row has variance 1. Both risk estimates must account for 0.75.
  for (output in list(
    invoke("near collinear training.csv", "near collinear holdout.csv"),
    compare("near collinear holdout.csv", "near collinear holdout.csv",
            "near collinear training.csv", flags = c("--limit", "0.745"))
  )) {
    stopifnot(identical(attr(output, "status"), 1L), length(output) == 1L,
              grepl("near collinear training.csv.*cutoff.*risk, upper bound and limit decision are unavailable",
                    output))
  }
  cat("PASS both modes withhold unreliable risk for a nearly dependent truncated design\n")

  writeLines(c("x,y", "1,0", "0,1"), "identity.csv")
  writeLines(c("x,y", "0,7", "0,7"), "repeated limit.csv")
  writeLines(c("x,y", "0,7"), "single limit.csv")
  repeated_limit <- compare("single limit.csv", "repeated limit.csv", "identity.csv",
                            flags = c("--limit", "49", "--json"))
  stopifnot(is.null(attr(repeated_limit, "status")),
            grepl('"holdout_noise_risk":49,', repeated_limit, fixed = TRUE),
            grepl('"noise_risk_difference":0,', repeated_limit, fixed = TRUE),
            grepl('"exceeds_limit":false', repeated_limit, fixed = TRUE))
  close_limit <- compare("single limit.csv", "repeated limit.csv", "identity.csv",
                         flags = c("--limit", "48.99999999999999", "--json"))
  stopifnot(is.null(attr(close_limit, "status")),
            grepl('"exceeds_limit":null', close_limit, fixed = TRUE))
  cat("PASS repeated rows preserve a tie and unresolved limit differences are reported\n")

  writeLines(c("x,y", "1e200,0", "0,1e199"), "large training.csv")
  writeLines(c("x,y", "1e200,1e-200"), "mixed scale holdout.csv")
  mixed_scale <- compare_details("large training.csv", "mixed scale holdout.csv",
                                 "large training.csv", variance = "1e-300",
                                 flags = c("--limit", "0"))
  # Both averaged, squared prediction weights are 1 to double precision.
  close_to(as.numeric(mixed_scale[c("holdout_noise_risk", "baseline_noise_risk")]) / 1e-300,
           c(1, 1))
  stopifnot(mixed_scale[["exceeds_limit"]] == "true")
  cat("PASS comparison preserves a representable risk when feature scales cannot be shared\n")

  formats <- c("--details", "--json")
  for (flags in list(formats, rev(formats))) {
    output <- compare(flags = flags)
    stopifnot(identical(attr(output, "status"), 1L), length(output) == 1L,
              grepl("--details.*--json.*Choose one output format", output))
  }
  cat("PASS comparison rejects conflicting output formats in either order\n")

  single <- compare_details(training = "single train.csv", holdout = "single holdout.csv",
                            baseline = "single train.csv")
  close_to(as.numeric(single[fields]), c(1, 5 / 7, 1 / 3, 8 / 21, 15 / 7, 0))
  zero <- compare(training = "single train.csv", holdout = "single holdout.csv",
                  baseline = "single train.csv", variance = "0", flags = "--json")
  stopifnot(grepl('"noise_risk_ratio":null', zero, fixed = TRUE),
            grepl('"exceeds_limit":null', zero, fixed = TRUE))
  rank_zero <- compare_details(training = "zero holdout.csv")
  close_to(as.numeric(rank_zero[fields[-5L]]), c(0, 0, 0, 0, 1))
  no_energy <- compare(holdout = "zero holdout.csv", baseline = "zero holdout.csv", flags = "--json")
  stopifnot(grepl('"holdout_outside_energy_fraction":null', no_energy, fixed = TRUE),
            grepl('"noise_risk_ratio":null', no_energy, fixed = TRUE))
  cat("PASS comparison reports rank zero, single features and undefined ratios\n")

  # Directly measuring the residual keeps a small outside energy visible.
  for (unit in c(1, 1e-160, 1e160)) {
    writeLines(c("Flow,Current", paste(2 * unit, 0, sep = ",")), "energy train.csv")
    writeLines(c("Flow,Current", paste(2 * unit, unit * 1e-8, sep = ",")), "energy check.csv")
    energy <- compare_details(training = "energy train.csv", baseline = "energy train.csv",
                              holdout = "energy check.csv")
    close_to(as.numeric(energy[["holdout_noise_risk"]]), 1)
    close_to(as.numeric(energy[["holdout_outside_energy_fraction"]]) / 2.5e-17, 1)
  }
  cat("PASS comparison preserves small outside energy across common units\n")

  writeLines(c("Flow,Current", "2,1024.5", "4,-2000"), "clean normal.csv")
  dirty <- paste0("\ufeff\" lot \" , CURRENT , flow , Note\r\nA41,\"1,024.5\",2,\"started, OK\"\r\n",
                  " \r\nA42,\"-2,000\",4,")
  writeBin(charToRaw(enc2utf8(dirty)), "export normal.csv")
  clean <- compare_details(baseline = "clean normal.csv", holdout = "clean normal.csv")
  exported <- compare_details(baseline = "export normal.csv", holdout = "export normal.csv")
  stopifnot(identical(clean, exported))
  read_in_c_locale <- function() {
    source(file.path(dirname(script), "feature-csv.R"), local = TRUE)
    previous_locale <- Sys.getlocale("LC_CTYPE")
    on.exit(Sys.setlocale("LC_CTYPE", previous_locale))
    stopifnot(Sys.setlocale("LC_CTYPE", "C") == "C")
    expected <- c("Flow", "Current")
    stopifnot(identical(read_feature_csv("export normal.csv", expected, allow_extra = TRUE),
                        read_feature_csv("clean normal.csv", expected)))
  }
  read_in_c_locale()
  writeLines(c("Lot,Current,Flow,Note", "A41,1024.5,2,ok", "A42,-2000,4,"), "plain normal.csv")
  stopifnot(identical(clean, compare_details(baseline = "plain normal.csv", holdout = "plain normal.csv")))
  writeLines(c("Lot,Current,Flow,Note", "A41,1024.5,2,ok", "A42,-2000,4"), "short normal.csv")
  short_baseline <- compare(baseline = "short normal.csv")
  stopifnot(identical(attr(short_baseline, "status"), 1L), length(short_baseline) == 1L,
            grepl("short normal.csv.*line 3, column 4.*Note.*expected 4 fields but found 3.*commas",
                  short_baseline))
  writeLines(c("Flow,Shift,Current,Serial", "2,,4,9002"), "full check.csv")
  writeLines(c("Flow,Shift,Current,Serial", "2,4,9002"), "short check.csv")
  close_to(as.numeric(compare_details(holdout = "full check.csv")[["holdout_noise_risk"]]), 9 / 14)
  short_holdout <- compare(holdout = "short check.csv")
  stopifnot(identical(attr(short_holdout, "status"), 1L), length(short_holdout) == 1L,
            grepl("short check.csv.*line 2, column 4.*Serial.*expected 4 fields but found 3.*commas",
                  short_holdout))
  cat("PASS comparison rejects short rows before metadata can shift feature values\n")
  writeLines(c("Flow,Current,Lot", "1,2,A41", "", '4,"N/A",A42'), "blank normal.csv")
  writeLines(c("Lot,Current,Flow", 'A43,"12,34",7'), "bad check.csv")
  diagnostics <- list(
    list(compare(baseline = "blank normal.csv"),
         "blank normal.csv.*line 4, column 2.*Current.*missing.*Supply a decimal number"),
    list(compare(holdout = "bad check.csv"),
         "bad check.csv.*line 2, column 2.*Current.*decimal number"),
    list(compare(flags = c("--limit", "1e-999")), "--limit.*too small"),
    list(run_cli(c("rank one.csv", "check.csv", "--baseline", "--json")), "--baseline.*FILE")
  )
  for (diagnostic in diagnostics) {
    output <- diagnostic[[1L]]
    stopifnot(identical(attr(output, "status"), 1L), length(output) == 1L,
              grepl(diagnostic[[2L]], output))
  }
  cat("PASS comparison accepts export metadata and locates invalid required fields\n")

  writeLines(c("x", "1", "1"), "single column.csv")
  writeLines(c("x", "1", "", "3"), "blank row.csv")
  missing_row <- compare(training = "single column.csv", holdout = "blank row.csv",
                         baseline = "single column.csv", flags = c("--limit", "3", "--json"))
  stopifnot(identical(attr(missing_row, "status"), 1L), length(missing_row) == 1L,
            grepl("blank row.csv.*line 3, column 1.*x.*missing value.*Supply a decimal number",
                  missing_row))
  cat("PASS comparison locates blank records in one-column exports\n")

  writeLines(c("x,y", "1,0", "0,1"), "identity.csv")
  for (value in c("0,123", "0,125", "01,250", "1,25", "12,34,567", "1,2500")) {
    writeLines(c("x,y", sprintf('"%s",0', value)), "bad grouping.csv")
    invalid_group <- compare(training = "identity.csv", holdout = "bad grouping.csv",
                             baseline = "identity.csv", flags = c("--limit", "1"))
    stopifnot(identical(attr(invalid_group, "status"), 1L), length(invalid_group) == 1L,
              grepl("bad grouping.csv.*line 2, column 1.*x.*leading zero.*Re-export",
                    invalid_group))
  }
  writeLines(c("x,y", "0.123,0"), "decimal dot.csv")
  decimal <- compare_details(training = "identity.csv", holdout = "decimal dot.csv",
                             baseline = "identity.csv", flags = c("--limit", "1"))
  close_to(as.numeric(decimal[["holdout_noise_risk"]]), 0.015129)
  stopifnot(decimal[["exceeds_limit"]] == "false")
  cat("PASS comparison rejects malformed thousands groups in required numeric fields\n")

  writeLines(c(" SKU , current , Store_ID , FLOW , week_start , note",
               'sCrème,1,007,3,2026-10-05,"held, back"', "",
               'B|04,5,008,3,10/12/2026,'),
             "keyed holdout.csv", useBytes = TRUE)
  writeLines(c("Week_Start,Flow,Sku,Current,Store_ID",
               '2026-10-19,"1,250","  C,""03""  ",1250,009',
               '10/26/2026,2,D04,2,010'), "keyed baseline.csv")
  row_flags <- c("--keys", "week_start,store_id,sku", "--response-unit", "packs")
  export <- function(path, holdout = "keyed holdout.csv", baseline = "keyed baseline.csv",
                     training = "rank one.csv", variance = "2", flags = row_flags) {
    compare(baseline = baseline, holdout = holdout, training = training, variance = variance,
            flags = c(flags, "--rows", path))
  }
  csv <- "row report.csv"
  row_summary <- export(csv)
  if (!is.null(attr(row_summary, "status"))) stop(paste(row_summary, collapse = "\n"))
  stopifnot(length(row_summary) == 3L,
            grepl("(packs)^2", row_summary[1L], fixed = TRUE),
            identical(row_summary[2L], "Wrote row report to row report.csv."),
            identical(row_summary[3L], "Training noise variance is 2. Retained rank is 1."),
            identical(readBin(csv, "raw", 3L), as.raw(c(239, 187, 191))))
  report_rows <- read.csv(csv, check.names = FALSE, colClasses = "character", fileEncoding = "UTF-8-BOM")
  stopifnot(identical(names(report_rows), c(
    "week_start", "store_id", "sku", "Comparison group", "Prediction variance from training noise",
    "Variance units"
  )),
    identical(report_rows$week_start, c("2026-10-05", "10/12/2026", "2026-10-19", "10/26/2026")),
    identical(report_rows$store_id, c("007", "008", "009", "010")),
    identical(report_rows$sku, c("sCrème", "B|04", '  C,"03"  ', "D04")),
    identical(report_rows[["Comparison group"]], rep(c("holdout", "baseline"), each = 2L)),
    all(report_rows[["Variance units"]] == "(packs)^2")
  )
  # On the identifiable line, a = (Flow + Current) / 2 and the slope
  # variance is 2 / (1^2 + 2^2 + 3^2), even for points off that line.
  row_values <- as.numeric(report_rows[["Prediction variance from training noise"]])
  close_to(row_values, 2 * c(2, 4, 1250, 2)^2 / 14)
  cat("PASS row CSV preserves keys, batch order and units and agrees with scalar least squares\n")

  markdown <- "row report.md"
  stopifnot(is.null(attr(export(markdown), "status")))
  table_lines <- readLines(markdown, encoding = "UTF-8")
  stopifnot(length(table_lines) == 8L,
            identical(table_lines[1L], "Variance units are (packs)^2. Training noise variance is 2. Retained rank is 1."),
            identical(table_lines[2L], ""),
            identical(table_lines[3L], paste("| week\\_start | store\\_id | sku | Comparison group |",
                                             "Prediction variance from training noise |")),
            identical(table_lines[4L], "| --- | --- | --- | --- | --- |"),
            grepl("| 10/12/2026 | 008 | B\\|04 | holdout |", table_lines[6L], fixed = TRUE))
  zero_summary <- export(csv, variance = "0",
                         flags = c("--keys", "week_start,store_id,sku", "--json"))
  zero_rows <- read.csv(csv, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  stopifnot(length(zero_summary) == 1L, grepl('"holdout_noise_risk":0', zero_summary, fixed = TRUE),
            all(zero_rows[["Prediction variance from training noise"]] == 0),
            all(zero_rows[["Variance units"]] == "squared response units"))
  cat("PASS row report renders a Markdown table and CSV keeps JSON stdout and zero noise intact\n")

  writeLines(c("Batch,Flow,Current", "0009,01,1", "0010,002,2"), "batch keys.csv")
  batch_summary <- export(csv, holdout = "batch keys.csv", baseline = "batch keys.csv",
                          flags = c("--keys", "Batch,Flow"))
  stopifnot(is.null(attr(batch_summary, "status")))
  batch_rows <- read.csv(csv, check.names = FALSE, colClasses = "character", fileEncoding = "UTF-8-BOM")
  stopifnot(identical(batch_rows$Batch, rep(c("0009", "0010"), 2)),
            identical(batch_rows$Flow, rep(c("01", "002"), 2)))
  cat("PASS row report keeps batch codes and numeric keys as original text\n")

  writeLines(c("week_start,store_id,sku,Flow,Current",
               "2026-10-05,001,A01,35,37", "2026-10-05,001,A02,70,74", "2026-10-05,001,A03,0,0"),
             "keyed aligned.csv")
  refined_summary <- export(csv, holdout = "keyed aligned.csv", baseline = "keyed aligned.csv",
                            training = "weak tall.csv", variance = "1")
  stopifnot(is.null(attr(refined_summary, "status")))
  refined_rows <- read.csv(csv, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  close_to(refined_rows[["Prediction variance from training noise"]], rep(c(1, 4, 0) / 5, 2))
  cat("PASS row report keeps distinct variances for nearly dependent full-rank features\n")

  writeLines(c("week_start,store_id,Flow,Current", "2026-10-05,A41,1,2"), "missing key.csv")
  writeLines(c("week_start,store_id,sku,Flow,Current", "", "2026-10-05,A41, ,1,2"),
             "blank key.csv")
  input_before <- readLines("keyed holdout.csv")
  row_errors <- list(
    list(export("invalid.txt"), "--rows.*\\.csv.*\\.md"),
    list(export("invalid.csv", flags = character()), "--rows.*--keys"),
    list(export("invalid.csv", flags = c("--keys", "sku,")), "--keys.*nonempty"),
    list(export("invalid.csv", flags = c("--keys", "sku,SKU")), "--keys.*distinct"),
    list(export("invalid.csv", flags = c("--keys", "Comparison group")), "--keys.*reserved"),
    list(export("invalid.csv", flags = c("--keys", "sku", "--response-unit", " ")),
         "--response-unit.*unit"),
    list(export("invalid.csv", holdout = "missing key.csv"), "missing key.csv.*line 1, column 'sku'.*missing.*key"),
    list(export("invalid.csv", baseline = "blank key.csv"), "blank key.csv.*line 3, column 3.*sku.*key.*Fill"),
    list(export("keyed holdout.csv"), "--rows.*input.*different"),
    list(export("nonexistent/invalid.csv"), "--rows.*nonexistent[/\\\\]+invalid\\.csv.*writable"),
    list(invoke(flags = c("--rows", "invalid.csv")), "--rows.*--baseline")
  )
  for (diagnostic in row_errors) {
    if (!identical(attr(diagnostic[[1L]], "status"), 1L) ||
        !any(grepl(diagnostic[[2L]], diagnostic[[1L]]))) {
      stop("Expected ", diagnostic[[2L]], " but got ", paste(diagnostic[[1L]], collapse = "\n"))
    }
  }
  stopifnot(!file.exists("invalid.csv"), !file.exists("invalid.txt"),
            identical(input_before, readLines("keyed holdout.csv")))
  cat("PASS row report errors locate missing keys and protect input files\n")
}

run_tests()
