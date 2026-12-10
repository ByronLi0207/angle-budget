# Angle Budget: method and results

Angle Budget gives the exact worst-case prediction-noise risk for a fixed training design when the leading test directions can rotate within a prescribed angle and the test eigenvalues stay fixed. Open the [local formula demo](index.html) from the cloned folder to change the angle or test spectrum.

![Worst-case prediction-noise risk under a 5-degree rotation, by model width.](../validation/width-risk.png)

In the exploratory 48-by-48 Gaussian design, a worst-case tilt of about 0.54° doubles the aligned risk, and a 5° cap raises it from 4.22 to 359.73. Across 100 independent designs of the same size at the same cap and test spectrum, the median worst-case risk was 34.77 (pointwise 95% interval 24.14–50.88). In that comparison, 86% were at or below 359.73. [Repeated-design results](../validation/README.md#repeated-designs-and-direction-sampling)

## Method

Fix the training design $X$ and take zero signal with independent unit-variance training noise. Let $L=V_r\operatorname{diag}(1/s_i)U_r^\top$ be the pseudoinverse computed over the retained singular modes. For centered independent test features with covariance $\Sigma$, the prediction variance is $\operatorname{tr}(\Sigma M)$ with $M=LL^\top$. The two-level test spectrum is $\Sigma=\ell I+(h-\ell)P$, where $P$ projects onto a $k$-plane in the retained training space and $2k\le r$. The reference plane spans the $k$ strongest retained directions.

By default `design_spectrum()` keeps $s_i>\max(n,p)\,\epsilon_{\rm mach}\,s_1$. Supply an absolute `rank_tolerance` in singular-value units to change the cutoff. Zero keeps all numerically positive modes. The operator equals the mathematical Moore–Penrose pseudoinverse when all positive modes are retained. `prediction_noise_risk()` checks the covariance for symmetry and positive semidefiniteness in correlation units. The trace uses a rank-revealing covariance factor. Near the rank boundary it uses binary equilibration and compensated pivoted $LDL^\top$ on the supplied covariance to retain resolved positive pivots and reduce spurious residuals. An untruncated square fit uses a pivoted solve applied to the covariance factor. For a severely ill-conditioned full-rank rectangular fit, a pivoted square minor and compensated residuals preserve weak coordinates in the factored trace. Ordinary and rank-truncated rectangular fits use the retained SVD. The envelopes apply test-covariance and rotation scales before squaring when needed. Very ill-conditioned inputs remain sensitive to perturbations in the supplied matrices. Retained rank and cutoff are recorded by the design object. The focal and repeated-design tables also record the ratio of largest to smallest retained singular value.

If $\theta$ caps the largest principal angle from that plane, the exact upper envelope is

$$
R_{\max}(\theta)=R_0+G\sin^2\theta,\qquad
G=(h-\ell)(S_{\rm weak}-S_{\rm strong}).
$$

Here $R_0=\ell\operatorname{tr}M+(h-\ell)S_{\rm strong}$. The two sums use inverse squared singular values of the weakest and strongest retained $k$ modes. Pairing these directions and tilting every pair by $\theta$ achieves the envelope. Between the aligned and maximum achievable risks, the inverse is $\arcsin\sqrt{(T-R_0)/G}$. The [technical note](../paper/technical-note.md) includes the complete proof and endpoint behavior. Source [R/reference-budget.R](../R/reference-budget.R) to call `reference_envelope()` with an orthonormal reference basis, a two-level spectrum and a degree budget. It returns the upper and lower risk bounds, a feasible witness and the right derivative per radian.

## Validation

| Check | Observed result |
| --- | --- |
| Attaining rotations below, at and above interpolation | Maximum relative error against Gram solves was $2.66\times10^{-11}$ in [15 cases](../validation/paired-checks.csv). |
| Feasible random rotations | All 360 stayed inside the exact envelope. See the [paired checks](../validation/paired-checks.csv). |
| Conditional Monte Carlo | Nine scenarios used 50,000 independent training-noise and test-feature pairs each. The largest discrepancy was 2.56 Monte Carlo standard errors. See the [scenario table](../validation/monte-carlo.csv). |
| Browser calculation | `make test` reports how the JavaScript implementation compares with the independently generated [R fixtures](../validation/browser-fixtures.csv). |

In the independent square designs of the same size, doubling angles had 10th, 50th and 90th percentiles of 0.54°, 0.70° and 1.20° at the default eigenvalue floor. In that comparison, 15% of designs doubled by the exploratory design's angle (exact 95% binomial interval 8.6%–23.5%). For the exploratory design, the median risk across random rotation directions at a 5° cap was 15.66. The fixed-spectrum comparison isolates the design-size effect. [Repeated designs and random directions](../validation/README.md)

The synthetic target study compares two Gaussian angle bounds and two direct trace bounds on the same raw calibration rows at the same error allowance. A 36-configuration grid varies the source singular spectrum, calibration sample size, residual shape, and true angle. The angle methods can clear safely when the supplied spectral bound is tight. A separate calibration sample gives a valid but much wider residual bound in this grid. For the shifted target, the held-out Monte Carlo estimates were **196.64** for minimum norm and **1.32** for ridge. The report gives their standard errors and analytic counterparts, and shows how a nonzero signal can reverse the ordering. [Target calibration, power comparison and estimator checks](../validation/README.md#independent-target-domains)

### Calibrate a risk limit

Continuing the [diagonal example](usage.md#calculate-risk-in-r), suppose the nominal target plane is in the retained training space, the independent target features are Gaussian with known mean zero, and a spectral residual bound is available independently of those features. The generated example uses a zero residual because its population covariance has exactly the stated levels.

```r
source("R/target-screen.R")
set.seed(37)
target_sample <- function(draws) {
  z <- matrix(rnorm(draws * fit$p), draws, fit$p)
  sds <- sqrt(c(terms$high, rep(terms$low, fit$p - 1L)))
  sweep(z, 2L, sds, "*")
}
calibration <- target_sample(4096L)
risk_cap <- 2 * terms$aligned
screen <- gaussian_target_screen(calibration, fit, k = 1L, low = 0.02,
  residual_op = 0, cap = risk_cap, known_zero_mean = TRUE)
screen$clear
gaussian_risk_upper(calibration, minimum_norm_operator(fit), alpha = 0.025,
                    bound = "weighted-chi-square")

# Use separate target features to compare fixed estimates if the angle screen defers.
holdout <- target_sample(4096L)
fits <- list(minimum_norm = minimum_norm_operator(fit),
             ridge = solve(crossprod(x) + 0.1 * diag(fit$p), t(x)))
bounds <- lapply(fits, function(L) gaussian_risk_interval(holdout, L, alpha = 0.0125))
vapply(bounds, function(ci) ci[["upper"]] <= risk_cap, logical(1L))
```

The angle helper uses Gaussian rows with known zero mean. It rescales the projections before forming a second moment and carries the estimated peak in standard-deviation units through the angle calculation. It takes the noise variance from `design_spectrum()` and uses the same nominal spectrum for the angle and risk calculations. When the design is rank deficient, use `plane_in_retained_space = TRUE` only if that premise is part of the model. The direct functions take raw feature rows and a fixed coefficient map $L$ at unit training-noise variance. For variance $\sigma^2$, supply $\sigma L$. A held-out upper bound below the cap certifies that fixed fit under the holdout assumptions. The paired choice in the target study selects ridge when minimum norm's lower limit is above the cap and ridge's upper limit is below it. [Calibration derivation and decision example](../validation/README.md#independent-target-domains)

### Measured covariate shift

The Wine Quality experiment separates nominal-spectrum fitting, residual calibration, and holdout within each of **30** partitions. Across **1,200** red-trained square fits, the direct white-domain calibration rule cleared **160**, of which **25** exceeded the cap on holdout. The angular rule deferred on all white-domain fits. The number of direct white-domain clearances ranged from **1 to 10** per 40-fit partition. These are descriptive counts for measured predictors under a controlled unit-noise model, with records reused across partitions. [Protocol and results](../validation/README.md#measured-covariate-shift), [data provenance](../data/README.md)

## Scope

The results describe a fixed design and zero-signal variance. A nonzero signal can add bias, especially after truncation, and can change the trade-off with ridge. The attaining rotation depends on the observed design. When the angular risk upper limit exceeds the cap, the screen defers. The realized target risk can be below the cap even if some admissible rotations exceed it. The Gaussian angle certificate needs the nominal high-variance plane to lie in the retained training space, and an independently specified bound on spectral mismatch. Its coverage statements are conditional on that bound and the sampling model. Bootstrap percentiles describe calibration variability in the synthetic example. The measured experiment reports noise-only risk across two recorded predictor sets. The independently measured residual is an empirical comparison, with population guarantees requiring a justified spectral bound and sampling model. The population mean risk at square interpolation can be infinite for an untruncated Gaussian design with a positive test floor, even when the simulated quantiles are finite.
