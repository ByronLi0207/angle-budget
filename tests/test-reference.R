source("R/angle-budget.R")
source("R/reference-budget.R")

design <- design_spectrum(diag(c(4, 2, 1, 0.5)))
b <- matrix(c(cos(pi / 6), 0, 0, sin(pi / 6)), 4)
limits <- reference_envelope(design, b, low = 0.2, high = 2, degrees = 8)
observed <- prediction_noise_risk(design, stress_covariance(limits$candidate, 0.2, 2))
stopifnot(abs(limits$candidate_risk - observed) < 1e-12,
          max(principal_angles(b, limits$candidate)) <= 8 + 1e-12,
          limits$baseline <= limits$lower, limits$lower <= limits$upper,
          abs(limits$derivative_per_radian -
              2 * (2 - .2) * (4 - 1 / 16) * sin(pi / 6) * cos(pi / 6)) < 1e-12)
cat("PASS arbitrary reference bounds have a feasible witness and the correct local derivative\n")

zero <- reference_envelope(design, b, 0.2, 2, 0)
flat <- reference_envelope(design, b, 1, 1, 90)
stopifnot(zero$lower == zero$upper, flat$lower == flat$upper, flat$derivative_per_radian == 0)
wide <- design_spectrum(cbind(diag(4), 0))
error <- tryCatch(reference_envelope(wide, diag(5)[, 5, drop = FALSE], 0.2, 2, 8),
                  error = conditionMessage)
stopifnot(is.character(error), grepl("retained", error))
cat("PASS arbitrary reference bounds handle zero, flat and out-of-space cases\n")
