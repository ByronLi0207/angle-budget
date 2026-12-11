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

  tests <- list(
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
