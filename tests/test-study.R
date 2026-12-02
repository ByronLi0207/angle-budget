source("R/angle-budget.R")

# Each design-size stream must start at its documented seed, regardless
# of how many random values earlier simulations consume.
draws <- read.csv("validation/square-risk-draws.csv")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
for (size in c(32L, 48L, 96L)) {
  first <- subset(draws, n == size & draw == 1)
  stopifnot(nrow(first) == 1L, first$seed == 20261202L + size)
  set.seed(11L)
  invisible(runif(size))
  set.seed(first$seed)
  x <- matrix(rnorm(size^2), size)
  design <- design_spectrum(x)
  terms <- risk_components(design, 2L, 0.002)
  stopifnot(isTRUE(all.equal(angle_risk(terms, 5), first$risk_5, tolerance = 1e-12)))
}
cat("PASS the square designs start on their dedicated seeds\n")

# Independent reconstruction of the confidence ranks for p10, p50 and p90.
observed <- sort(draws$risk_5[draws$n == 48])
intervals <- subset(read.csv("validation/square-risk-quantiles.csv"),
                    n == 48 & measure == "risk_5")
stopifnot(nrow(intervals) == 3L, identical(intervals$probability, c(0.1, 0.5, 0.9)))
for (index in seq_len(nrow(intervals))) {
  row <- intervals[index, ]
  size <- length(observed)
  low <- qbinom(0.025, size, row$probability)
  high <- qbinom(0.975, size, row$probability) + 1
  stopifnot(pbinom(high - 1, size, row$probability) - pbinom(low - 1, size, row$probability) >= 0.95,
            row$ci_low == observed[low], row$ci_high == observed[high])
}
cat("PASS square risk quantile intervals use the exact binomial ranks\n")
