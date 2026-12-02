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

power <- read.csv("validation/target-power.csv")
settings <- c("source", "draws", "residual", "angle_deg")
stopifnot(nrow(unique(power[settings])) == 36L,
          all(table(interaction(power[settings], drop = TRUE)) == 5L),
          all(power$true_risk <= power$oracle_envelope * (1 + 1e-12)),
          all(power$clear_rate == power$clear_count / power$repetitions),
          all(power$clear_rate >= power$clear_ci_lower & power$clear_rate <= power$clear_ci_upper))
split_method <- power$method == "angle_with_split_residual"
over_cap <- power$true_risk > power$cap
stopifnot(all(power$independent_residual_draws[split_method] == power$draws[split_method]),
          all(power$independent_residual_draws[!split_method] == 0L),
          all(is.na(power$false_clear_count) == !over_cap),
          all(power$false_clear_count[over_cap] == power$clear_count[over_cap]),
          any(over_cap), any(power$oracle_envelope < power$cap))
cat("PASS Gaussian power grid uses matched configurations and reports split calibration sample sizes\n")

measured <- read.csv("validation/measured-shift-draws.csv")
splits <- read.csv("validation/measured-shift-splits.csv")
stopifnot(nrow(splits) == 60L, length(unique(measured$split_seed)) == 30L,
          all(splits$fits == 40L),
          all(measured$direct_calibration <= measured$angular_calibration * (1 + 1e-10)),
          all(measured$direct_holdout <= measured$angular_holdout_oracle * (1 + 1e-10)),
          all(measured$white_same_risk <= measured$white_same_upper * (1 + 1e-10)),
          all(measured$white_same_upper <= measured$white_global_upper * (1 + 1e-10)))
for (i in seq_len(nrow(splits))) {
  s <- splits[i, ]
  rows <- measured[measured$split_seed == s$split_seed & measured$domain == s$domain, ]
  stopifnot(nrow(rows) == s$fits, length(unique(rows$draw)) == s$fits,
            sum(rows$angle_clear) == s$angular_clears, sum(rows$direct_clear) == s$direct_clears,
            sum(rows$direct_clear & !rows$holdout_within_cap) == s$direct_clear_above_holdout)
}
cat("PASS measured-domain decisions reconcile by split and respect each empirical covariance bound\n")
