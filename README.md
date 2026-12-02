# Angle Budget: Exact noise risk under test-direction rotation

![The five-degree envelope by width and a local angle curve showing the doubling threshold at interpolation.](validation/width-risk.png)

*The width sweep uses a 5° cap. Its inset shows the separate local risk curve around the doubling threshold at interpolation.*

Angle Budget gives the exact worst-case prediction-noise risk for a fixed training design when the leading test directions can rotate within a prescribed angle and the test eigenvalues stay fixed. In the illustrated Gaussian design, about **0.54°** of worst-case tilt doubles the aligned risk at interpolation, and **5°** raises it from **4.22 to 359.73**. Open the [interactive article](docs/index.html) to change the angle or the spectrum and solve for the angle at a chosen risk threshold.

## Run locally

1. Use the reference [R](.r-version), [Node](.node-version) and [Python](.python-version) versions with Make and uv. From the repository root, provision the pinned cover-rendering environment once.
2. Run `make all` to regenerate the numerical evidence, plots, and demo data and run the tests. This step works offline after provisioning.
3. Open `docs/index.html` in a browser. The page works offline and can be hosted from the `docs/` directory.

```sh
UV_CACHE_DIR="$PWD/.uv-cache" UV_PYTHON_DOWNLOADS=never uv sync --locked
make all
```

A sourceable base-R example

```r
source("R/angle-budget.R")
x <- diag(c(4, 2, 1, 0.5))
fit <- design_spectrum(x)
terms <- risk_components(fit, k = 1, low = 0.02)
angle_risk(terms, degrees = 5)
crossing_angle(terms, target = 2 * terms$aligned)
```

Functions accept angles in degrees. `crossing_angle()` returns `NA_real_` when the target is unreachable within `max_degrees`. The [core tests](tests/test-core.R) show how to construct an attaining covariance and evaluate its trace directly. Run `make test` to check the core, target screen and browser calculations.

## Method

Fix the training design $X$ and take zero signal with independent unit-variance training noise. Let $L=V_r\operatorname{diag}(1/s_i)U_r^\top$ be the pseudoinverse computed over the retained singular modes. For centered independent test features with covariance $\Sigma$, the prediction variance is $\operatorname{tr}(\Sigma M)$ with $M=LL^\top$. The two-level test spectrum is $\Sigma=\ell I+(h-\ell)P$, where $P$ projects onto a $k$-plane in the retained training space and $2k\le r$. The reference plane spans the $k$ strongest retained directions.

By default `design_spectrum()` keeps $s_i>\max(n,p)\,\epsilon_{\rm mach}\,s_1$. Supply an absolute `rank_tolerance` in singular-value units to change the cutoff. Zero keeps all numerically positive modes. The operator equals the mathematical Moore–Penrose pseudoinverse when all positive modes are retained. `prediction_noise_risk()` checks the covariance for symmetry and positive semidefiniteness in correlation units. The trace uses a rank-revealing covariance factor. Near the rank boundary it uses binary equilibration and compensated pivoted $LDL^\top$ on the supplied covariance to retain resolved positive pivots and reduce spurious residuals. An untruncated square fit uses a pivoted solve applied to the covariance factor. For a severely ill-conditioned full-rank rectangular fit, a pivoted square minor and compensated residuals preserve weak coordinates in the factored trace. Ordinary and rank-truncated rectangular fits use the retained SVD. The envelopes apply test-covariance and rotation scales before squaring when needed. Very ill-conditioned inputs remain sensitive to perturbations in the supplied matrices. Retained rank and cutoff are recorded by the design object. The focal and repeated-design tables also record the ratio of largest to smallest retained singular value.

If $\theta$ caps the largest principal angle from that plane, the exact upper envelope is

$$
R_{\max}(\theta)=R_0+G\sin^2\theta,\qquad
G=(h-\ell)(S_{\rm weak}-S_{\rm strong}).
$$

Here $R_0=\ell\operatorname{tr}M+(h-\ell)S_{\rm strong}$. The two sums use inverse squared singular values of the weakest and strongest retained $k$ modes. Pairing these directions and tilting every pair by $\theta$ achieves the envelope. Between the aligned and maximum achievable risks, the inverse is $\arcsin\sqrt{(T-R_0)/G}$. The [technical note](paper/technical-note.md) includes the complete proof and endpoint behavior. Source [R/reference-budget.R](R/reference-budget.R) to call `reference_envelope()` with an orthonormal reference basis, a two-level spectrum and a degree budget. It returns the upper and lower risk bounds, a feasible witness and the right derivative per radian.

## Validation

| Check | Observed result |
| --- | --- |
| Attaining rotations below, at and above interpolation | Maximum relative error against Gram solves was $2.66\times10^{-11}$ in [15 cases](validation/paired-checks.csv). |
| Feasible random rotations | All 360 stayed inside the exact envelope. See the [reproduction log](validation/run-summary.txt). |
| Conditional Monte Carlo | Nine scenarios used 50,000 independent training-noise and test-feature pairs each. The largest discrepancy was 2.56 Monte Carlo standard errors. See the [scenario table](validation/monte-carlo.csv). |
| Browser calculation | The JavaScript implementation is checked against independently generated R fixtures. See the [parity report](validation/browser-parity.txt). |

In **100** additional square designs of the same size, doubling angles had 10th, 50th and 90th percentiles of **0.54°, 0.70° and 1.20°** at the default eigenvalue floor. The illustration comes from the exploratory run. In the independent comparison, **15%** of designs doubled by its angle (exact 95% binomial interval **8.6%–23.5%**). At the same **5°** cap, random rotation directions gave median risk **15.66** at interpolation, compared with the exact maximum of **359.73**. The fixed-spectrum comparison isolates the design-size effect. Across the independently seeded 48-row square designs, the median worst risk at a 5° cap was **34.77** (pointwise 95% interval **24.14–50.88**), and **86%** had worst risk no greater than the illustration’s **359.73**. [Repeated designs and random directions](validation/README.md)

The synthetic target study compares two Gaussian angle bounds and two direct trace bounds on the same raw calibration rows at the same error allowance. A 36-configuration grid varies the source singular spectrum, calibration sample size, residual shape, and true angle. The angle methods can clear safely when the supplied spectral bound is tight. A separate calibration sample gives a valid but much wider residual bound in this grid. For the shifted target, the held-out Monte Carlo estimates were **196.64** for minimum norm and **1.32** for ridge. The report gives their standard errors and analytic counterparts, and shows how a nonzero signal can reverse the ordering. [Target calibration, power comparison and estimator checks](validation/README.md#independent-target-domains)

### Calibrate a risk limit

Continuing the diagonal example, suppose the nominal target plane is in the retained training space, the independent target features are Gaussian with known mean zero, and a spectral residual bound is available independently of those features. The generated example uses a zero residual because its population covariance has exactly the stated levels.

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

The angle helper uses Gaussian rows with known zero mean. It rescales the projections before forming a second moment and carries the estimated peak in standard-deviation units through the angle calculation. It takes the noise variance from `design_spectrum()` and uses the same nominal spectrum for the angle and risk calculations. When the design is rank deficient, use `plane_in_retained_space = TRUE` only if that premise is part of the model. The direct functions take raw feature rows and a fixed coefficient map $L$ at unit training-noise variance. For variance $\sigma^2$, supply $\sigma L$. A held-out upper bound below the cap certifies that fixed fit under the holdout assumptions. The paired choice in the target study selects ridge when minimum norm's lower limit is above the cap and ridge's upper limit is below it. [Calibration derivation and decision example](validation/README.md#independent-target-domains)

### Measured covariate shift

The Wine Quality experiment separates nominal-spectrum fitting, residual calibration, and holdout within each of **30** partitions. Across **1,200** red-trained square fits, the direct white-domain calibration rule cleared **160**, of which **25** exceeded the cap on holdout. The angular rule deferred on all white-domain fits. The number of direct white-domain clearances ranged from **1 to 10** per 40-fit partition. These are descriptive counts for measured predictors under a controlled unit-noise model, with records reused across partitions. [Protocol and results](validation/README.md#measured-covariate-shift), [data provenance](data/README.md)

## Scope

The results describe a fixed design and zero-signal variance. A nonzero signal can add bias, especially after truncation, and can change the trade-off with ridge. The attaining rotation depends on the observed design. When the angular risk upper limit exceeds the cap, the screen defers. The realized target risk can be below the cap even if some admissible rotations exceed it. The Gaussian angle certificate needs the nominal high-variance plane to lie in the retained training space, and an independently specified bound on spectral mismatch. Its coverage statements are conditional on that bound and the sampling model. Bootstrap percentiles describe calibration variability in the synthetic example. The measured experiment reports noise-only risk across two recorded predictor sets. The independently measured residual is an empirical comparison, with population guarantees requiring a justified spectral bound and sampling model. The population mean risk at square interpolation can be infinite for an untruncated Gaussian design with a positive test floor, even when the simulated quantiles are finite.

## Related work and citation

Rayleigh–Ritz perturbation theory already gives an extremal trace bound that implies the upper bound here. Prior work has demonstrated fixed-spectrum rotation and characterized source-to-target regression risk. This repository uses those ideas to make an attainable conditional risk envelope and its inverse executable. [Knyazev and Argentati](https://doi.org/10.1137/08072574X), [Mel](https://proceedings.iclr.cc/paper_files/paper/2026/hash/ea888178abdb6fc233226d12321d754f-Abstract-Conference.html), [Eyre et al.](https://proceedings.mlr.press/v235/eyre24a.html), [Mallinar et al.](https://proceedings.mlr.press/v235/mallinar24a.html)

General subspace-angle routines provide the geometric measurement. Ridge visualizers explain coefficient shrinkage. Angle Budget combines an observed design's risk spectrum with angle constraints to compute and invert the stress envelope. [SciPy subspace angles](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.subspace_angles.html), [genridge](https://cran.r-project.org/package=genridge)

Cite using [CITATION.cff](CITATION.cff). The original code and synthetic study outputs are [MIT-licensed](LICENSE). The bundled Wine Quality data are [CC BY 4.0](data/README.md).
