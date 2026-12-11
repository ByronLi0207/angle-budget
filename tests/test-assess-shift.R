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
  read_utf8_csv <- function(path, colClasses = "character") {
    lines <- readLines(path, encoding = "UTF-8")
    lines[1L] <- sub("^\ufeff", "", lines[1L])
    read.csv(text = lines, check.names = FALSE, colClasses = colClasses, encoding = "UTF-8")
  }
  run_cli <- function(args, stderr = TRUE) {
    suppressWarnings(system2(rscript, shQuote(c("--vanilla", script, args)),
                             stdout = TRUE, stderr = stderr))
  }
  invoke <- function(training = "train.csv", holdout = "holdout.csv", k = "1", variance = NULL,
                     flags = NULL) {
    run_cli(c(training, holdout, k, variance, flags))
  }
  details_fields <- function(output) {
    if (!is.null(attr(output, "status"))) stop(paste(output, collapse = "\n"))
    fields <- strsplit(output, "=", fixed = TRUE)
    stopifnot(all(lengths(fields) == 2L))
    setNames(vapply(fields, `[`, "", 2L), vapply(fields, `[`, "", 1L))
  }
  report <- function(...) {
    fields <- details_fields(invoke(..., flags = "--details"))
    values <- type.convert(fields, as.is = TRUE)
    stopifnot(is.numeric(values))
    setNames(values, names(fields))
  }
  close_to <- function(actual, expected) {
    stopifnot(isTRUE(all.equal(unname(actual), expected, tolerance = 1e-10)))
  }
  with_c_ctype <- function(code) {
    previous_locale <- Sys.getlocale("LC_CTYPE")
    on.exit(Sys.setlocale("LC_CTYPE", previous_locale))
    stopifnot(Sys.setlocale("LC_CTYPE", "C") == "C")
    force(code)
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

  expect_error('k must be an integer.*retained rank is 3.*use k <= 1', k = "2")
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

  training_tail <- c("\ufeffFlow,Current,,", "2,0,,", "0,1,,")
  holdout_tail <- c('Current,Flow,""', '1,2,""')
  writeLines(training_tail, "training tail.csv", useBytes = TRUE)
  writeLines(holdout_tail, "holdout tail.csv")
  writeLines(c("Flow,Current", "2,0", "0,1"), "training without tail.csv")
  writeLines(c("Current,Flow", "1,2"), "holdout without tail.csv")
  stopifnot(identical(report("training tail.csv", "holdout tail.csv"),
                      report("training without tail.csv", "holdout without tail.csv")))
  writeLines(c(training_tail[1:2], "0,1,,note"), "populated tail.csv", useBytes = TRUE)
  expect_error("populated tail.csv.*line 3, column 4.*unnamed.*name.*remove",
               training = "populated tail.csv", holdout = "holdout tail.csv")
  writeLines(c("Current,,Flow", "1,,2"), "unnamed middle.csv")
  expect_error("unnamed middle.csv.*line 1, column 2.*name.*remove",
               training = "training tail.csv", holdout = "unnamed middle.csv")
  cat("PASS shift ignores blank unnamed tail columns and locates unnamed columns that need repair\n")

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
  cat("PASS shift rejects invalid data with line and column diagnostics\n")

  compare <- function(baseline = "normal.csv", holdout = "check.csv", training = "rank one.csv",
                      variance = NULL, flags = NULL) {
    run_cli(c(training, holdout, variance, "--baseline", baseline, flags))
  }
  compare_details <- function(..., flags = NULL) {
    details_fields(compare(..., flags = c(flags, "--details")))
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
    expected <- c("Flow", "Current")
    with_c_ctype(stopifnot(identical(read_feature_csv("export normal.csv", expected, allow_extra = TRUE),
                                     read_feature_csv("clean normal.csv", expected))))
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

  accented_row_sku <- "sCr\u00e8me"
  writeLines(c(" SKU , current , Store_ID , FLOW , week_start , note",
               paste0(accented_row_sku, ',1,007,3,2026-10-05,"held, back"'), "",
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
  report_rows <- with_c_ctype(read_utf8_csv(csv))
  stopifnot(identical(names(report_rows), c(
    "week_start", "store_id", "sku", "Comparison group", "Prediction variance from training noise",
    "Variance units"
  )),
    identical(report_rows$week_start, c("2026-10-05", "10/12/2026", "2026-10-19", "10/26/2026")),
    identical(report_rows$store_id, c("007", "008", "009", "010")),
    identical(report_rows$sku, c(accented_row_sku, "B|04", '  C,"03"  ', "D04")),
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
  zero_rows <- read_utf8_csv(csv, colClasses = NA)
  stopifnot(length(zero_summary) == 1L, grepl('"holdout_noise_risk":0', zero_summary, fixed = TRUE),
            all(zero_rows[["Prediction variance from training noise"]] == 0),
            all(zero_rows[["Variance units"]] == "squared response units"))
  cat("PASS row report renders a Markdown table and CSV keeps JSON stdout and zero noise intact\n")

  writeLines(c("Batch,Flow,Current", "0009,01,1", "0010,002,2"), "batch keys.csv")
  batch_summary <- export(csv, holdout = "batch keys.csv", baseline = "batch keys.csv",
                          flags = c("--keys", "Batch,Flow"))
  stopifnot(is.null(attr(batch_summary, "status")))
  batch_rows <- read_utf8_csv(csv)
  stopifnot(identical(batch_rows$Batch, rep(c("0009", "0010"), 2)),
            identical(batch_rows$Flow, rep(c("01", "002"), 2)))
  cat("PASS row report keeps batch codes and numeric keys as original text\n")

  writeLines(c("week_start,store_id,sku,Flow,Current",
               "2026-10-05,001,A01,35,37", "2026-10-05,001,A02,70,74", "2026-10-05,001,A03,0,0"),
             "keyed aligned.csv")
  refined_summary <- export(csv, holdout = "keyed aligned.csv", baseline = "keyed aligned.csv",
                            training = "weak tall.csv", variance = "1")
  stopifnot(is.null(attr(refined_summary, "status")))
  refined_rows <- read_utf8_csv(csv, colClasses = NA)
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

  weekly_header <- paste("week_start,store_id,sku,Comparison group,",
                         "Prediction variance from training noise,Variance units", sep = "")
  outcomes_header <- "week_start,store_id,sku,forecast_packs,actual_packs"
  accented_sku <- "Cr\u00e8me|A"
  row_path <- "weekly rows.csv"
  outcomes_path <- "weekly outcomes.csv"
  output_csv <- "weekly.csv"
  output_md <- "weekly.md"
  rows <- c(
    sprintf('10/12/2026," 007 ",%s,holdout,0.25,(packs)^2', accented_sku),
    '2026/10/05,008,B02,baseline,"1,250.5",(packs)^2',
    '2026-10-05,007,C03,holdout,4.5,(packs)^2',
    '2026-10-05,007,D04,holdout,6.75,(packs)^2',
    '10/5/2026,009,E05,baseline,8.5,(packs)^2',
    '2026/10/12,010,F06,baseline,"1,250.5",(packs)^2',
    '2026-10-12,010,G07,holdout,0.5,(packs)^2'
  )
  # Actuals are deliberately shuffled; the first-ranked ties follow the handoff rows.
  outcomes <- c(
    '104, E05 ,2026/10/05,100,009',
    '80,D04,10/5/2026,50,007',
    sprintf('"1,004.5","  %s  ",2026-10-12,"1,034.5",007', accented_sku),
    '16.5,F06,10/12/2026,18,010',
    '12,G07,2026/10/12,12.5,010',
    '9,B02,10/5/2026,10,008',
    '30,C03,2026/10/05,50,007'
  )
  write_export <- function(lines, path) {
    writeBin(charToRaw(enc2utf8(paste0("\ufeff", paste(lines, collapse = "\r\n")))), path)
  }
  write_export(c('" WEEK_START ", Store_ID , SKU ,comparison GROUP, Prediction Variance from Training Noise ,Variance Units',
                 rows[1L], " ", rows[-1L]), row_path)
  write_export(c(' Actual_PACKS , sku ," WEEK_START ", FORECAST_PACKS , store_ID ',
                 outcomes[1L], "", outcomes[-1L]), outcomes_path)
  weekly_report <- function(output = output_csv, handoff = row_path, actuals = outcomes_path,
                            flags = character()) {
    run_cli(c("--weekly-report", handoff, actuals, output, flags))
  }
  check_weekly_output <- function(result, path) {
    if (!is.null(attr(result, "status"))) {
      stop("Weekly report failed: ", paste(result, collapse = "\n"))
    }
    slash_path <- function(value) gsub("[/\\\\]+", "/", value)
    stopifnot(length(result) >= 2L, grepl("RMSE|weekly|week", result[1L], ignore.case = TRUE),
              grepl(slash_path(path), slash_path(result[length(result)]), fixed = TRUE),
              file.exists(path))
  }
  near_report_number <- function(actual, expected) {
    stopifnot(length(actual) == length(expected), all(abs(as.numeric(actual) - expected) < 0.00051))
  }
  top_two <- c("--top", "2")
  csv_result <- weekly_report(flags = top_two)
  check_weekly_output(csv_result, output_csv)
  stopifnot(grepl("(Holdout, 2026-10-05)", csv_result[1L], fixed = TRUE))
  output_bytes <- readBin(output_csv, "raw", file.size(output_csv))
  stopifnot(identical(output_bytes[seq_len(3L)], as.raw(c(239L, 187L, 191L))),
            identical(which(output_bytes == as.raw(13L)) + 1L, which(output_bytes == as.raw(10L))))
  weekly <- read_utf8_csv(output_csv)
  stopifnot(identical(names(weekly), c("week_start", "store_id", "sku", "Group", "forecast_packs",
                                      "actual_packs", "error_packs", "Training-noise variance", "Variance units")),
            identical(weekly$week_start, c("10/12/2026", "2026/10/05", "2026-10-05", "2026-10-05",
                                           "10/5/2026", "2026/10/12", "2026-10-12")),
            identical(weekly$store_id, c(" 007 ", "008", "007", "007", "009", "010", "010")),
            identical(weekly$sku, c(accented_sku, "B02", "C03", "D04", "E05", "F06", "G07")),
            identical(weekly$Group, c("Holdout", "Baseline", "Holdout", "Holdout", "Baseline", "Baseline", "Holdout")),
            identical(weekly[["Variance units"]], rep("(packs)^2", 7L)))
  near_report_number(weekly$forecast_packs, c(1034.5, 10, 50, 50, 100, 18, 12.5))
  near_report_number(weekly$actual_packs, c(1004.5, 9, 30, 80, 104, 16.5, 12))
  near_report_number(weekly$error_packs, c(30, 1, 20, -30, -4, 1.5, 0.5))
  near_report_number(weekly[["Training-noise variance"]], c(0.25, 1250.5, 4.5, 6.75, 8.5, 1250.5, 0.5))
  cat("PASS weekly CSV joins every row in source order with forecasts, actuals and signed errors\n")

  excel_rows <- "Excel row report.csv"
  excel_outcomes <- "Excel outcomes.csv"
  excel_weekly <- "Excel weekly report.csv"
  write_export(c("Week Start,Store ID,SKU,Comparison group,Prediction variance from training noise,Variance units",
                 rows), excel_rows)
  write_export(c("Actual Packs,SKU,Week Start, Forecast Packs ,Store ID,",
                 paste0(outcomes, ",")), excel_outcomes)
  check_weekly_output(weekly_report(excel_weekly, excel_rows, excel_outcomes), excel_weekly)
  stopifnot(identical(read_utf8_csv(excel_weekly), weekly))
  cat("PASS weekly CSV accepts spaced Excel headers and an empty trailing column\n")

  weekly_dates <- rep(c("2026-10-05", "2026-10-12"), each = 2L)
  weekly_groups <- rep(c("Holdout", "Baseline"), 2L)
  summary_measures <- c("Rows", "Average training-noise variance", "RMSE", "Net error (%)", "WAPE (%)")

  markdown_result <- weekly_report(output_md, flags = top_two)
  check_weekly_output(markdown_result, output_md)
  stopifnot(grepl("(Holdout, 2026-10-05)", markdown_result[1L], fixed = TRUE))
  weekly_markdown <- readLines(output_md, encoding = "UTF-8")
  markdown_table <- function(column_names, size, lines = weekly_markdown) {
    table_lines <- grep("^\\|", lines, value = TRUE)
    fields <- strsplit(table_lines, "(?<!\\\\)\\|", perl = TRUE)
    fields <- lapply(fields, function(row) trimws(row[-1L]))
    headings <- lapply(fields, gsub, pattern = "\\_", replacement = "_", fixed = TRUE)
    header <- which(vapply(headings, identical, FALSE, column_names))
    stopifnot(length(header) == 1L)
    do.call(rbind, fields[header + 1L + seq_len(size)])
  }
  summary_table <- markdown_table(c("week_start", "Group", summary_measures), 4L)
  stopifnot(identical(summary_table[, 1L], weekly_dates), identical(summary_table[, 2L], weekly_groups),
            sum(grepl("(packs)^2", weekly_markdown, fixed = TRUE)) == 1L,
            any(grepl("Largest errors", weekly_markdown, fixed = TRUE)),
            any(grepl("Largest variances", weekly_markdown, fixed = TRUE)))
  # The four week/group pairs have errors (20, -30), (1, -4), (30, 0.5), and (1.5).
  stopifnot(identical(summary_table[, 3L], c("2", "2", "2", "1")),
            identical(summary_table[, 4L], c("5.6", "629.5", "0.4", "1250.5")),
            identical(summary_table[, 5L], c("25.5", "2.9", "21.2", "1.5")),
            identical(summary_table[, 6L], c("-9.1", "-2.7", "3", "9.1")))
  # Absolute errors sum to 50, 5, 30.5 and 1.5. Total actuals are 110, 113, 1016.5 and 16.5.
  expected_wape <- 100 * c(50 / 110, 5 / 113, 30.5 / 1016.5, 1.5 / 16.5)
  stopifnot(all(abs(as.numeric(summary_table[, 7L]) - expected_wape) < 0.05))
  error_columns <- c("week_start", "Group", "store_id", "sku", "Signed error")
  variance_columns <- c("week_start", "Group", "store_id", "sku", "Training-noise variance")
  error_table <- markdown_table(error_columns, 2L)
  variance_table <- markdown_table(variance_columns, 2L)
  stopifnot(identical(unname(error_table[, 1:4]),
                      cbind(c("10/12/2026", "2026-10-05"), rep("Holdout", 2L),
                            rep("007", 2L), c("Cr\u00e8me\\|A", "D04"))),
            identical(unname(variance_table[, 1:4]),
                      cbind(c("2026/10/05", "2026/10/12"), rep("Baseline", 2L),
                            c("008", "010"), c("B02", "F06"))))
  cat("PASS weekly reports use Holdout and Baseline in console, CSV and Markdown\n")
  near_report_number(error_table[, 5L], c(30, -30))
  near_report_number(variance_table[, 5L], c(1250.5, 1250.5))
  report_in_c_locale <- function(path, actuals = outcomes_path, flags = top_two, handoff = row_path) {
    saved_locale <- Sys.getenv("LC_ALL", unset = NA_character_)
    on.exit(if (is.na(saved_locale)) Sys.unsetenv("LC_ALL") else Sys.setenv(LC_ALL = saved_locale))
    Sys.setenv(LC_ALL = "C")
    weekly_report(path, handoff = handoff, actuals = actuals, flags = flags)
  }
  dir.create("weekly reports")
  c_path <- file.path("weekly reports", "weekly C.csv")
  check_weekly_output(report_in_c_locale(c_path), c_path)
  stopifnot(identical(readBin(c_path, "raw", file.size(c_path)), output_bytes))
  cat("PASS weekly Markdown shows signed error and independent WAPE by group, and CSV is byte-identical under C locale\n")

  handoff_actuals <- "outcomes with handoff fields.csv"
  handoff_header <- ' Actual_PACKS , sku ," WEEK_START ", FORECAST_PACKS , store_ID ," STOCKOUT_HOURS ",Forecast_RUN_ID, supplier_note ,unused_detail'
  handoff_values <- c('4,,check shelf label,', '21,"FR-12|freeze",,', '0.5,"0007",," "',
                      ',BATCH-F,,', ',FR-13,,', '" ",BATCH-B,,', ',"FR,""14""",,')
  write_export(c(handoff_header, "", paste(outcomes, handoff_values, sep = ",")), handoff_actuals)
  keep_columns <- c("--keep-columns", " Forecast_run_ID , STOCKOUT_HOURS,supplier_note,unused_detail")
  detail_csv <- "weekly handoff.csv"
  check_weekly_output(weekly_report(detail_csv, actuals = handoff_actuals,
                                    flags = c(keep_columns, top_two)), detail_csv)
  handoff <- read_utf8_csv(detail_csv)
  stopifnot(identical(names(handoff), c(names(weekly), "Forecast run ID", "Stockout hours", "Supplier note")),
            identical(handoff[names(weekly)], weekly),
            identical(handoff[["Forecast run ID"]], c("0007", "BATCH-B", 'FR,"14"', "FR-12|freeze", "", "BATCH-F", "FR-13")),
            identical(handoff[["Stockout hours"]], c("0.5", " ", "", "21", "4", "", "")),
            identical(handoff[["Supplier note"]], c("", "", "", "", "check shelf label", "", "")))
  c_detail <- file.path("weekly reports", "weekly handoff C.csv")
  check_weekly_output(report_in_c_locale(c_detail, actuals = handoff_actuals,
                                        flags = c(top_two, keep_columns)), c_detail)
  stopifnot(identical(readBin(c_detail, "raw", file.size(c_detail)),
                      readBin(detail_csv, "raw", file.size(detail_csv))))
  cat("PASS weekly CSV carries selected fields by key, preserves text under C locale and omits all-empty columns\n")

  handoff_md <- "weekly handoff.md"
  check_weekly_output(weekly_report(handoff_md, actuals = handoff_actuals,
                                    flags = c(top_two, keep_columns)), handoff_md)
  handoff_markdown <- readLines(handoff_md, encoding = "UTF-8")
  handoff_errors <- markdown_table(c(error_columns, "Forecast run ID", "Stockout hours"), 2L, handoff_markdown)
  handoff_variances <- markdown_table(c(variance_columns, "Forecast run ID"), 2L, handoff_markdown)
  stopifnot(identical(handoff_errors[, 6L], c("0007", "FR-12\\|freeze")),
            identical(handoff_errors[, 7L], c("0.5", "21")),
            identical(handoff_variances[, 6L], c("BATCH-B", "BATCH-F")),
            identical(markdown_table(c("week_start", "Group", summary_measures), 4L, handoff_markdown),
                      summary_table))
  cat("PASS weekly Markdown ranks the same rows and omits fields empty within each ranked table\n")

  grouped_rows <- "grouped variances.csv"
  grouped_actuals <- "grouped outcomes.csv"
  grouped_md <- file.path("weekly reports", "availability.md")
  write_export(c(weekly_header, rows, "",
                 "2026-10-05,002,E08,holdout,3,(packs)^2",
                 "10/5/2026,002,H08,baseline,2,(packs)^2"), grouped_rows)
  grouped_header <- ' Actual_PACKS , sku ," WEEK_START ", FORECAST_PACKS , store_ID , " AVAILABILITY "'
  availability <- c("In stock", "Out | low", "In stock", "001", "In stock", "In stock", "In stock")
  write_export(c(grouped_header, "", paste(outcomes, availability, sep = ","),
                 "74,E08,10/5/2026,90,002, Out | low ",
                 "0,H08,2026/10/05,3,002,001"), grouped_actuals)
  promo_label <- if (l10n_info()[["UTF-8"]]) "Caf\u00e9 promo" else "Cafe promo"
  label_flags <- c("--holdout-label", promo_label, "--baseline-label", "Regular")
  group_flags <- c("--group-by", " aVAILABILity ", label_flags, top_two)
  grouped_result <- weekly_report(grouped_md, grouped_rows, grouped_actuals, group_flags)
  Encoding(grouped_result) <- "UTF-8"
  check_weekly_output(grouped_result, grouped_md)
  grouped_markdown <- readLines(grouped_md, encoding = "UTF-8")
  stopifnot(grepl(paste0("(", promo_label, ", 2026-10-05) across 9 matched rows."),
                  grouped_result[1L], fixed = TRUE),
            "## Weekly summary by Availability" %in% grouped_markdown,
            paste("Batch labels are", promo_label, "for holdout and Regular for baseline.") %in% grouped_markdown)
  grouped_summary <- markdown_table(c("Week", "Group", "Availability", "Rows", "RMSE", "WAPE (%)"),
                                    6L, grouped_markdown)
  expected_keys <- c(paste("2026-10-05", promo_label, c("In stock", "Out \\| low")),
                     "2026-10-05 Regular 001", "2026-10-05 Regular In stock",
                     paste("2026-10-12", promo_label, "In stock"), "2026-10-12 Regular 001")
  actual_keys <- paste(grouped_summary[, 1L], grouped_summary[, 2L], grouped_summary[, 3L])
  stopifnot(setequal(actual_keys, expected_keys))
  grouped_summary <- grouped_summary[match(expected_keys, actual_keys), ]
  stopifnot(identical(grouped_summary[, 4L], c("1", "2", "1", "2", "2", "1")))
  # In expected_keys order, the errors are (20), (-30, 16), (3), (1, -4), (30, 0.5), and (1.5).
  expected_rmse <- c(20, sqrt((900 + 256) / 2), 3, sqrt(17 / 2), sqrt(900.25 / 2), 1.5)
  expected_wape <- 100 * c(20 / 30, 46 / 154, NA, 5 / 113, 30.5 / 1016.5, 1.5 / 16.5)
  stopifnot(all(abs(as.numeric(grouped_summary[, 5L]) - expected_rmse) < 0.05),
            grouped_summary[3L, 6L] == "NA",
            all(abs(as.numeric(grouped_summary[-3L, 6L]) - expected_wape[-3L]) < 0.05))
  cat("PASS availability groups stay within the original weeks and batches and agree with hand calculations\n")

  labeled_summary <- markdown_table(c("week_start", "Group", summary_measures), 4L, grouped_markdown)
  grouped_errors <- markdown_table(c(error_columns, "Availability"), 2L, grouped_markdown)
  stopifnot(identical(labeled_summary[, 2L], rep(c(promo_label, "Regular"), 2L)),
            identical(unname(grouped_errors[, c(1L, 2L, 3L, 4L, 6L)]),
                      cbind(c("10/12/2026", "2026-10-05"), rep(promo_label, 2L), rep("007", 2L),
                            c("Cr\u00e8me\\|A", "D04"), c("In stock", "Out \\| low"))))
  grouped_csv <- file.path("weekly reports", "availability.csv")
  group_and_keep <- c(group_flags, "--keep-columns", "Availability")
  check_weekly_output(weekly_report(grouped_csv, grouped_rows, grouped_actuals, group_and_keep), grouped_csv)
  grouped_detail <- with_c_ctype(read_utf8_csv(grouped_csv))
  stopifnot(identical(names(grouped_detail), c(names(weekly), "Availability")),
            identical(grouped_detail[names(weekly)[1:3]][seq_len(7L), ], weekly[names(weekly)[1:3]]),
            identical(grouped_detail$Group, c(promo_label, "Regular", promo_label, promo_label,
                                              "Regular", "Regular", promo_label, promo_label, "Regular")),
            identical(grouped_detail$Availability, c("In stock", "In stock", "In stock", "Out | low", "In stock",
                                                     "001", "In stock", "Out | low", "001")))
  grouped_c_csv <- file.path("weekly reports", "availability C.csv")
  grouped_c_result <- report_in_c_locale(grouped_c_csv, grouped_actuals, group_and_keep, grouped_rows)
  Encoding(grouped_c_result) <- "UTF-8"
  check_weekly_output(grouped_c_result, grouped_c_csv)
  stopifnot(identical(grouped_c_result[1L], grouped_result[1L]),
            identical(readBin(grouped_c_csv, "raw", file.size(grouped_c_csv)),
                      readBin(grouped_csv, "raw", file.size(grouped_csv))))
  labeled_csv <- "labeled weekly.csv"
  check_weekly_output(weekly_report(labeled_csv, flags = c("--baseline-label", "Regular")), labeled_csv)
  labeled_detail <- read_utf8_csv(labeled_csv)
  stopifnot(identical(names(labeled_detail), names(weekly)),
            identical(labeled_detail$Group, sub("Baseline", "Regular", weekly$Group, fixed = TRUE)))
  cat("PASS custom weekly labels and availability carry through rankings and keyed UTF-8 CSV exports\n")

  summary_csv <- file.path("weekly reports", "availability summary.csv")
  summary_flags <- c("--summary", group_flags)
  summary_result <- weekly_report(summary_csv, grouped_rows, grouped_actuals, summary_flags)
  Encoding(summary_result) <- "UTF-8"
  check_weekly_output(summary_result, summary_csv)
  stopifnot(startsWith(summary_result[1L], "Highest RMSE by week, batch, and Availability is "),
            grepl(paste0("(", promo_label, ", Out | low, 2026-10-05), based on 2 of 9 matched rows."),
                  summary_result[1L], fixed = TRUE))
  summary_export <- with_c_ctype(read_utf8_csv(summary_csv))
  stopifnot(identical(names(summary_export), c("Week", "Batch", "Availability", "Rows", "RMSE (packs)", "WAPE (%)")))
  summary_keys <- paste(summary_export$Week, summary_export$Batch, summary_export$Availability)
  expected_csv_keys <- sub("\\", "", expected_keys, fixed = TRUE)
  stopifnot(!anyDuplicated(summary_keys), setequal(summary_keys, expected_csv_keys))
  summary_export <- summary_export[match(expected_csv_keys, summary_keys), ]
  stopifnot(identical(summary_export$Rows, c("1", "2", "1", "2", "2", "1")))
  close_to(as.numeric(summary_export[["RMSE (packs)"]]), expected_rmse)
  close_to(as.numeric(summary_export[["WAPE (%)"]]), expected_wape)
  summary_c_csv <- file.path("weekly reports", "availability summary C.csv")
  check_weekly_output(report_in_c_locale(summary_c_csv, grouped_actuals, summary_flags, grouped_rows), summary_c_csv)
  summary_bytes <- readBin(summary_csv, "raw", file.size(summary_csv))
  stopifnot(identical(summary_bytes[seq_len(3L)], as.raw(c(239L, 187L, 191L))),
            identical(which(summary_bytes == as.raw(13L)) + 1L, which(summary_bytes == as.raw(10L))),
            identical(readBin(summary_c_csv, "raw", file.size(summary_c_csv)), summary_bytes))
  cat("PASS weekly summary CSV agrees with hand calculations and is byte-identical under C locale\n")

  totals_csv <- "batch totals.csv"
  totals_result <- weekly_report(totals_csv, grouped_rows, grouped_actuals, c(label_flags, "--summary"))
  check_weekly_output(totals_result, totals_csv)
  batch_totals <- read_utf8_csv(totals_csv)
  stopifnot(startsWith(totals_result[1L], "Highest RMSE by week and batch is "),
            identical(names(batch_totals), c("Week", "Batch", "Rows", "RMSE (packs)", "WAPE (%)")),
            identical(batch_totals$Rows, c("3", "3", "2", "1")))
  close_to(as.numeric(batch_totals[["RMSE (packs)"]]), sqrt(c((400 + 900 + 256) / 3, (9 + 17) / 3, 900.25 / 2, 2.25)))
  cat("PASS weekly summary CSV totals by week and batch without --group-by\n")

  default_keys <- sprintf("2026-10-05,009,Default%02d", 1:12)
  writeLines(c(weekly_header, paste0(default_keys, ",holdout,", 12:1, ",(packs)^2")), "default rows.csv")
  writeLines(c(outcomes_header, paste0(default_keys, ",", 1:12, ",0")), "default outcomes.csv")
  check_weekly_output(weekly_report("default.md", "default rows.csv", "default outcomes.csv"), "default.md")
  default <- readLines("default.md", encoding = "UTF-8")
  stopifnot(identical(markdown_table(error_columns, 10L, default)[, 4L], sprintf("Default%02d", 12:3)),
            identical(markdown_table(variance_columns, 10L, default)[, 4L], sprintf("Default%02d", 1:10)),
            identical(markdown_table(c("week_start", "Group", summary_measures), 1L, default)[1L, 6:7],
                      c("NA", "NA")),
            sum(grepl("^\\| 2026-10-05 \\|", default)) == 21L)
  cat("PASS weekly report defaults to ten rows per ranking and leaves both percentages undefined for zero actuals\n")

  totals_keys <- c("2026-10-05,009,H01", "2026-10-05,009,H02", "2026-10-12,009,H01")
  writeLines(c(weekly_header, paste0(totals_keys, ",holdout,1,(packs)^2")), "totals rows.csv")
  writeLines(c(outcomes_header, paste0(totals_keys, c(",1.2e308,1.5e308", ",1.2e308,1e308", ",1,-2"))),
             "totals actuals.csv")
  check_weekly_output(weekly_report("totals.md", "totals rows.csv", "totals actuals.csv"), "totals.md")
  totals <- markdown_table(c("week_start", "Group", summary_measures), 2L,
                           readLines("totals.md", encoding = "UTF-8"))
  # In 10^307 packs the first week's absolute errors sum to 3 + 2 against actuals of 15 + 10.
  stopifnot(identical(totals[, 6L], c("-4", "-150")), identical(totals[, 7L], c("20", "NA")))
  cat("PASS WAPE handles totals larger than a double and is undefined for negative total actuals\n")

  failure_csv <- "previous weekly.csv"
  failure_bytes <- charToRaw("Keep the previous report.\r\n")
  writeBin(failure_bytes, failure_csv)
  bad_rows <- "bad weekly rows.csv"
  bad_actuals <- "bad weekly outcomes.csv"
  input_row <- "2026-10-05,001,A01,holdout,4,(packs)^2"
  input_outcome <- "10/5/2026,001,A01,12,9"
  simple_actuals <- "simple weekly outcomes.csv"
  simple_rows <- "simple weekly rows.csv"
  writeLines(c(weekly_header, input_row), simple_rows)
  writeLines(c(outcomes_header, input_outcome), simple_actuals)
  expect_weekly_failure <- function(result, patterns) {
    message <- paste(result, collapse = "\n")
    if (!identical(attr(result, "status"), 1L) ||
        !all(vapply(patterns, grepl, FALSE, x = message, ignore.case = TRUE))) {
      stop("Expected weekly diagnostic for ", paste(patterns, collapse = ", "), " but got ", message)
    }
    stopifnot(identical(readBin(failure_csv, "raw", file.size(failure_csv)), failure_bytes))
  }
  data_failure <- function(path, header, data, line, column, problem) {
    writeLines(c(header, "", data), path)
    files <- if (path == bad_rows) c(bad_rows, simple_actuals) else c(simple_rows, bad_actuals)
    result <- weekly_report(failure_csv, files[1L], files[2L])
    expect_weekly_failure(result, c(path, sprintf("line %d, column", line), column, problem,
      "use |supply |remove |add |correct |fix |keep |set |re-export |include |match |fill |check |change |provide |export |regenerate |format "))
  }
  data_failure(bad_rows, weekly_header,
               c(input_row, "2026/10/05, 001 ,A01,baseline,3,(packs)^2"), 4L, "week_start|key", "duplicat")
  data_failure(bad_actuals, outcomes_header,
               c(input_outcome, "2026-10-05,001, A01 ,14,9"), 4L, "week_start|key", "duplicat")
  data_failure(bad_rows, weekly_header,
               c(input_row, "2026-10-05,001,A02,holdout,4,(packs)^2"), 4L, "week_start|key", "unmatched|no matching|no match")
  data_failure(bad_actuals, outcomes_header,
               c(input_outcome, "2026-10-05,001,a01,13,9"), 4L, "week_start|key", "unmatched|no matching|no match")
  cat("PASS weekly report rejects duplicates and unmatched keys on either side without replacing output\n")

  subset_rows <- "all planned rows.csv"
  subset_outcomes <- "finalized counts.csv"
  subset_output <- "finalized review.csv"
  subset_flag <- "--outcomes-subset"
  writeLines(c(weekly_header, input_row, "2026-10-05,001,A02,holdout,8,(packs)^2",
               "2026-10-05,002,A01,baseline,5,(packs)^2"), subset_rows)
  writeLines(c(outcomes_header, "10/5/2026,002,A01,9,10", input_outcome), subset_outcomes)
  expect_weekly_failure(weekly_report(failure_csv, subset_rows, subset_outcomes),
                        c("no matching key", "A02"))
  subset_run <- weekly_report(subset_output, subset_rows, subset_outcomes, subset_flag)
  check_weekly_output(subset_run, subset_output)
  subset_result <- read_utf8_csv(subset_output)
  stopifnot(any(grepl("Matched 2 of 3 row report keys. Excluded 1 without outcomes.", subset_run, fixed = TRUE)),
            identical(subset_result$store_id, c("001", "002")),
            identical(subset_result$error_packs, c("3", "-1")),
            identical(subset_result[["Training-noise variance"]], c("4", "5")))
  cat("PASS weekly report with finalized outcomes keeps matched rows in variance report order\n")

  subset_edge_rows <- "subset UTF-8 rows.csv"
  subset_edge_outcomes <- "subset UTF-8 outcomes.csv"
  subset_edge_header <- paste0(outcomes_header, ",Week Start,Store ID,Actual Packs,Count status")
  subset_edge_outcome <- sprintf('07/12/2026,007,"%s","1,034.5","1,004.5",2025-12-07,999,7,Closed',
                                 accented_sku)
  write_export(c(weekly_header, "2026-12-07,009,PENDING,baseline,900,(packs)^2",
                 sprintf("2026/12/07,007,%s,holdout,2.75,(packs)^2", accented_sku)), subset_edge_rows)
  write_export(c(subset_edge_header, subset_edge_outcome), subset_edge_outcomes)
  subset_edge_flags <- c(subset_flag, "--outcomes-day-first", "--group-by", "Count status")
  subset_coverage <- "Matched 1 of 2 row report keys. Excluded 1 without outcomes."
  subset_edge_run <- report_in_c_locale(subset_output, subset_edge_outcomes, subset_edge_flags, subset_edge_rows)
  check_weekly_output(subset_edge_run, subset_output)
  subset_exact <- with_c_ctype(read_utf8_csv(subset_output))
  stopifnot(subset_coverage %in% subset_edge_run, identical(subset_exact$week_start, "2026/12/07"),
            identical(subset_exact$store_id, "007"), identical(subset_exact$sku, accented_sku),
            identical(subset_exact$Group, "Holdout"), identical(subset_exact$actual_packs, "1004.5"),
            identical(subset_exact$error_packs, "30"), identical(subset_exact[["Count status"]], "Closed"),
            identical(subset_exact[["Training-noise variance"]], "2.75"))
  subset_md <- "finalized review.md"
  check_weekly_output(weekly_report(subset_md, subset_edge_rows, subset_edge_outcomes, subset_edge_flags), subset_md)
  subset_markdown <- readLines(subset_md, encoding = "UTF-8")
  stopifnot(subset_coverage %in% subset_markdown, !any(grepl("PENDING", subset_markdown, fixed = TRUE)))
  subset_summary_path <- "finalized summary.csv"
  subset_summary_run <- weekly_report(subset_summary_path, subset_edge_rows, subset_edge_outcomes,
                                      c(subset_edge_flags, "--summary"))
  check_weekly_output(subset_summary_run, subset_summary_path)
  subset_summary <- read_utf8_csv(subset_summary_path)
  stopifnot(subset_coverage %in% subset_summary_run, identical(subset_summary$Week, "2026-12-07"),
            identical(subset_summary$Rows, "1"), identical(subset_summary$Batch, "Holdout"),
            identical(subset_summary[["Count status"]], "Closed"))
  close_to(as.numeric(subset_summary[["RMSE (packs)"]]), 30)
  close_to(as.numeric(subset_summary[["WAPE (%)"]]), 100 * 30 / 1004.5)
  cat("PASS one-row weekly subset preserves UTF-8 keys and exact headers and reports coverage in both summaries\n")

  writeLines(c(outcomes_header, input_outcome, "2026-10-05,001,OLD-SKU,15,13"), subset_outcomes)
  expect_weekly_failure(weekly_report(failure_csv, subset_rows, subset_outcomes, subset_flag),
                        c(subset_outcomes, "line 3, column", "no matching key", "OLD-SKU"))
  write_export(c(subset_edge_header, sub('"1,004.5"', '""', subset_edge_outcome, fixed = TRUE)),
               subset_edge_outcomes)
  expect_weekly_failure(weekly_report(failure_csv, subset_edge_rows, subset_edge_outcomes, subset_edge_flags),
                        c(subset_edge_outcomes, "line 2, column 5", "actual_packs", "missing value"))
  write_export(c(subset_edge_header, sub('"1,004.5"', '"1.004,5"', subset_edge_outcome, fixed = TRUE)),
               subset_edge_outcomes)
  expect_weekly_failure(weekly_report(failure_csv, subset_edge_rows, subset_edge_outcomes, subset_edge_flags),
                        c(subset_edge_outcomes, "line 2, column 5", "actual_packs", "expected a decimal number"))
  write_export(c(subset_edge_header, subset_edge_outcome,
                 sub("07/12/2026", "2026-12-07", subset_edge_outcome, fixed = TRUE)), subset_edge_outcomes)
  expect_weekly_failure(weekly_report(failure_csv, subset_edge_rows, subset_edge_outcomes, subset_edge_flags),
                        c(subset_edge_outcomes, "line 3, column", "duplicate key first seen on line 2"))
  cat("PASS weekly subset rejects stale keys, empty or malformed actuals and duplicates without replacing output\n")

  day_first_hint <- "convert day-first dates to YYYY-MM-DD"
  data_failure(bad_rows, weekly_header, sub("2026-10-05", "30/11/2026", input_row),
               3L, "week_start", paste0("30/11/2026.*", day_first_hint))
  cat("PASS weekly report explains how to convert an invalid day-first date\n")

  writeLines(c(weekly_header, sub("2026-10-05", "12/7/2026", input_row)), "UK rows.csv")
  writeLines(c(outcomes_header, sub("10/5/2026", "07/12/2026", input_outcome)), "UK outcomes.csv")
  check_weekly_output(weekly_report("UK review.csv", "UK rows.csv", "UK outcomes.csv",
                                   "--outcomes-day-first"), "UK review.csv")
  uk_review <- read_utf8_csv("UK review.csv")
  stopifnot(identical(uk_review$week_start, "12/7/2026"),
            identical(uk_review$store_id, "001"), identical(uk_review$error_packs, "3"))
  cat("PASS weekly report joins day-first outcomes to a month-first row report\n")

  uk_flag <- "--outcomes-day-first"
  uk_rows <- "UK date-order rows.csv"
  uk_outcomes <- "UK date-order outcomes.csv"
  uk_output <- "UK date-order review.csv"
  writeLines(c(weekly_header, "2026-12-07,001,A01,holdout,4,(packs)^2",
               "2026-07-12,001,A01,baseline,3,(packs)^2"), uk_rows)
  writeLines(c(outcomes_header, "12/07/2026,001,A01,20,22", "07/12/2026,001,A01,20,13"), uk_outcomes)
  check_weekly_output(weekly_report(uk_output, uk_rows, uk_outcomes, uk_flag), uk_output)
  uk_dates <- read_utf8_csv(uk_output)
  stopifnot(identical(uk_dates$week_start, c("2026-12-07", "2026-07-12")),
            identical(uk_dates$actual_packs, c("13", "22")),
            identical(uk_dates$error_packs, c("7", "-2")))
  check_weekly_output(weekly_report(uk_output, uk_rows, uk_outcomes), uk_output)
  stopifnot(identical(read_utf8_csv(uk_output)$error_packs, c("-2", "7")))
  cat("PASS day-first outcomes keep December and July actuals distinct and preserve the default date order\n")

  write_export(c(weekly_header, sprintf("2026/12/07,007,%s,holdout,4,(packs)^2", accented_sku)), uk_rows)
  uk_headers <- paste0(outcomes_header, ",Week Start,Actual Packs")
  uk_single <- sprintf('7/12/2026,007,%s,"1,034.5","1,004.5",07/12/2025,999', accented_sku)
  write_export(c(uk_headers, uk_single), uk_outcomes)
  check_weekly_output(weekly_report(uk_output, uk_rows, uk_outcomes, uk_flag), uk_output)
  uk_exact <- read_utf8_csv(uk_output)
  stopifnot(identical(uk_exact$week_start, "2026/12/07"), identical(uk_exact$store_id, "007"),
            identical(uk_exact$sku, accented_sku), identical(uk_exact$actual_packs, "1004.5"),
            identical(uk_exact$error_packs, "30"))
  cat("PASS one-row BOM and CRLF day-first outcomes preserve UTF-8 keys and prefer exact headers\n")

  write_export(c(uk_headers, sub("7/12/2026", "31/02/2026", uk_single, fixed = TRUE)), uk_outcomes)
  expect_weekly_failure(weekly_report(failure_csv, uk_rows, uk_outcomes, uk_flag),
                        c(uk_outcomes, "line 2, column", "week_start", "31/02/2026", "day first"))
  write_export(c(uk_headers, sub("7/12/2026", "", uk_single, fixed = TRUE)), uk_outcomes)
  expect_weekly_failure(weekly_report(failure_csv, uk_rows, uk_outcomes, uk_flag),
                        c(uk_outcomes, "line 2, column", "week_start", "empty|missing"))
  write_export(c(uk_headers, uk_single, sub("7/12/2026", "2026/12/07", uk_single, fixed = TRUE)), uk_outcomes)
  expect_weekly_failure(weekly_report(failure_csv, uk_rows, uk_outcomes, uk_flag),
                        c(uk_outcomes, "line 3, column", "duplicate key first seen on line 2"))
  cat("PASS day-first outcomes reject invalid, blank and normalized duplicate dates without replacing output\n")

  writeLines(c(weekly_header, sub("2026-10-05", "05/10/2026", input_row)), bad_rows)
  writeLines(c(outcomes_header, input_outcome, sub("10/5/2026", "05/10/2026", input_outcome)), bad_actuals)
  unmatched_date_patterns <- c("no matching key", "week 2026-05-10", "001", "A01", day_first_hint)
  expect_weekly_failure(weekly_report(failure_csv, bad_rows, simple_actuals),
                        c(bad_rows, "line 2, column", simple_actuals, unmatched_date_patterns))
  expect_weekly_failure(weekly_report(failure_csv, simple_rows, bad_actuals),
                        c(bad_actuals, "line 3, column", simple_rows, unmatched_date_patterns))
  cat("PASS weekly unmatched keys show the interpreted date and how to convert day-first exports\n")

  data_failure(bad_rows, weekly_header, "2/29/2025,001,A01,holdout,4,(packs)^2", 3L, "week_start", "date")
  data_failure(bad_actuals, outcomes_header, "2026/04/31,001,A01,12,9", 3L, "week_start", "date")
  data_failure(bad_rows, weekly_header, sub("A01", " ", input_row), 3L, "sku", "missing|empty|blank")
  data_failure(bad_rows, weekly_header, sub("holdout", "promo", input_row), 3L,
               "Comparison group", "holdout|baseline")
  data_failure(bad_rows, weekly_header, sub(",4,", ",-4,", input_row), 3L,
               "Prediction variance from training noise", "nonnegative|negative")
  data_failure(bad_rows, weekly_header, sub("packs", "cases", input_row), 3L,
               "Variance units", "packs")
  data_failure(bad_actuals, outcomes_header, sub(",12,", ',"12,34",', input_outcome), 3L,
               "forecast_packs", "number|decimal|thousands")
  data_failure(bad_actuals, outcomes_header, sub(",9$", ",Inf", input_outcome), 3L,
               "actual_packs", "number|finite|decimal")
  writeLines(c("", sub(",actual_packs", "", outcomes_header), sub(",9$", "", input_outcome)), bad_actuals)
  expect_weekly_failure(weekly_report(failure_csv, simple_rows, bad_actuals),
                        c(bad_actuals, "line 2, column", "actual_packs", "missing|required"))
  cat("PASS weekly report locates invalid calendar dates, missing columns and malformed data\n")

  writeLines(c(outcomes_header, sub(",9$", ",", input_outcome)), bad_actuals)
  expect_weekly_failure(weekly_report(failure_csv, simple_rows, bad_actuals),
                        c(bad_actuals, "line 2, column 5", "actual_packs", "missing value",
                          "original value", "remove this key from both weekly CSVs"))
  cat("PASS weekly missing actuals explain how to preserve the one-to-one join\n")

  stopifnot(any(grepl("--weekly-report", help, fixed = TRUE)))
  stopifnot(any(grepl("--keep-columns", help, fixed = TRUE)))
  stopifnot(any(grepl("--summary", help, fixed = TRUE)))
  expect_weekly_failure(weekly_report("invalid summary.md", flags = "--summary"), c("--summary", "\\.csv"))
  expect_weekly_failure(weekly_report(failure_csv, flags = c("--summary", "--summary")), c("--summary", "once"))
  stopifnot(!file.exists("invalid summary.md"))
  for (top in c("0", "1.5", "not-a-count")) {
    expect_weekly_failure(weekly_report(failure_csv, flags = c("--top", top)), c("--top", "positive integer"))
  }
  expect_weekly_failure(weekly_report(failure_csv, flags = "--top"), "--top")
  expect_weekly_failure(weekly_report(failure_csv, flags = "--details"), "--details|--weekly-report")
  expect_weekly_failure(weekly_report("invalid weekly.txt"), c("\\.csv", "\\.md"))
  missing_dir <- file.path("absent weekly folder", "weekly.csv")
  expect_weekly_failure(weekly_report(missing_dir), c("absent weekly folder", "write|writable"))
  expect_weekly_failure(run_cli(c("--weekly-report", row_path, outcomes_path)), "--weekly-report")
  input_bytes <- readBin(row_path, "raw", file.size(row_path))
  expect_weekly_failure(weekly_report(row_path), c("input|row report", "different|same|overwrite"))
  stopifnot(identical(readBin(row_path, "raw", file.size(row_path)), input_bytes),
            !file.exists("invalid weekly.txt"), !file.exists(missing_dir))
  cat("PASS weekly report documents usage, validates its options and protects input files\n")

  write_export(c("", outcomes_header, input_outcome), bad_actuals)
  expect_weekly_failure(weekly_report(failure_csv, simple_rows, bad_actuals,
                                     c("--keep-columns", "stockout_hours")),
                        c(bad_actuals, "line 2, column", "stockout_hours", "missing|required"))
  for (flags in list("--keep-columns", c("--keep-columns", ""), c("--keep-columns", "stockout_hours,"),
                     c("--keep-columns", "stockout_hours, STOCKOUT_HOURS"),
                     c("--keep-columns", "week_start"), c("--keep-columns", "forecast_packs"),
                     c("--keep-columns", "stockout_hours", "--keep-columns", "forecast_run_id"))) {
    expect_weekly_failure(weekly_report(failure_csv, actuals = handoff_actuals, flags = flags),
                          "--keep-columns")
  }
  writeLines(c(paste0(outcomes_header, ",Group"), paste0(input_outcome, ",Local")), bad_actuals)
  expect_weekly_failure(weekly_report(failure_csv, simple_rows, bad_actuals, c("--keep-columns", "Group")),
                        c("--keep-columns", "Group"))
  cat("PASS weekly field selection rejects missing columns, duplicate options and reserved columns\n")

  fallback_csv <- "outcome group.csv"
  check_weekly_output(weekly_report(fallback_csv, simple_rows, bad_actuals, c("--group-by", "Group")), fallback_csv)
  fallback <- read_utf8_csv(fallback_csv)
  stopifnot(identical(names(fallback), c(names(weekly), "Outcome group")),
            fallback$Group == "Holdout", fallback[["Outcome group"]] == "Local")
  write_export(c(paste0(outcomes_header, ",Batch"), paste0(input_outcome, ",Local")), bad_actuals)
  fallback_summary_csv <- "outcome batch summary.csv"
  check_weekly_output(weekly_report(fallback_summary_csv, simple_rows, bad_actuals,
                                    c("--group-by", "Batch", "--summary")), fallback_summary_csv)
  fallback_summary <- read_utf8_csv(fallback_summary_csv)
  stopifnot(identical(names(fallback_summary), c("Week", "Batch", "Outcome batch", "Rows", "RMSE (packs)", "WAPE (%)")),
            fallback_summary$Batch == "Holdout", fallback_summary[["Outcome batch"]] == "Local")
  for (flag in c("--group-by", "--holdout-label", "--baseline-label")) {
    stopifnot(any(grepl(flag, help, fixed = TRUE)))
    for (flags in list(flag, c(flag, " "), c(flag, "first", flag, "second"))) {
      expect_weekly_failure(weekly_report(failure_csv, grouped_rows, grouped_actuals, flags), flag)
    }
  }
  write_export(c("", outcomes_header, input_outcome), bad_actuals)
  expect_weekly_failure(weekly_report(failure_csv, simple_rows, bad_actuals, c("--group-by", "availability")),
                        c(bad_actuals, "line 2, column", "availability", "add|supply|include|choose"))
  write_export(c(paste0(outcomes_header, ",Availability"), "", paste0(input_outcome, '," "')), bad_actuals)
  expect_weekly_failure(weekly_report(failure_csv, simple_rows, bad_actuals, c("--group-by", "availability")),
                        c(bad_actuals, "line 3, column", "availability", "blank|empty|missing",
                          "add |supply |fill |provide |enter |use "))
  expect_weekly_failure(weekly_report(failure_csv, flags = c("--holdout-label", "regular", "--baseline-label", "Regular")),
                        c("label", "different|distinct"))
  cat("PASS weekly grouping and label options explain invalid values and leave existing reports intact\n")

  example_file <- function(name) file.path(original_dir, "examples", paste0("demand-", name, ".csv"))
  example_rows <- "example rows.csv"
  example_week <- "example weekly.md"
  example_handoff <- run_cli(c(example_file("training"), example_file("promo"), "144", "--baseline",
                              example_file("regular"), "--keys", "week_start,store_id,sku",
                              "--response-unit", "packs", "--rows", example_rows))
  stopifnot(is.null(attr(example_handoff, "status")), file.exists(example_rows))
  check_weekly_output(weekly_report(example_week, example_rows, example_file("outcomes"),
                                    c("--keep-columns", "stockout_hours,forecast_run_id")), example_week)
  example_markdown <- readLines(example_week, encoding = "UTF-8")
  example_summary <- markdown_table(c("week_start", "Group", summary_measures), 4L, example_markdown)
  example_errors <- markdown_table(c(error_columns, "Stockout hours", "Forecast run ID"), 4L, example_markdown)
  stopifnot(all(example_summary[, 3L] == "1"),
            identical(unname(example_errors[1L, ]),
                      c("2026-10-05", "Holdout", "S01", "SKU-02", "27", "18", "RUN-2026-10-02")))
  cat("PASS bundled demand design files and actuals chain to a four-row weekly handoff\n")
}

run_tests()
