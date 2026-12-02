# Numerical validation

## Exact envelope and Monte Carlo

The main experiment fixes a nested Gaussian design with 48 rows. At each width, only the leading test eigenspace rotates. The [focal table](focal.csv) records the square design's spectrum, threshold and risk for the default settings. The [width table](widths.csv) supplies the plotted curves, and the [reproduction log](run-summary.txt) records the executable checks.

- [Paired checks](paired-checks.csv) explicitly construct extremizers at five angles for each of the underparameterized, square and overparameterized fits. The risk is independently evaluated by the explicit covariance trace after a Gram-system solve and by the retained SVD. The table also records the test eigenvalue and trace discrepancies, the measured principal angles, and 360 additional feasible rotations.
- [Monte Carlo](monte-carlo.csv) independently draws training noise and test covariates conditional on the same matrices. Each scenario reports the observed mean squared prediction, its error relative to the analytic value, the Monte Carlo standard error (the sample standard deviation of the squared predictions divided by the square root of the number of pairs), and their ratio. The simulations check for discrepancies between the analytic and empirical risk. The largest standardized absolute discrepancy is 2.56.
- [Core tests](../tests/test-core.R) cover exact and rank-truncated designs, endpoint angles, zero and flat spectra, tied weights, noise scaling, inverse thresholds and invalid inputs. The [browser report](browser-parity.txt) compares the offline JavaScript kernel against the [R fixtures](browser-fixtures.csv), including reachable and unreachable cases and the zero, flat and endpoint settings.

## Repeated designs and direction sampling

![Median and central empirical quantiles of doubling angles across three test eigenvalue floors.](repeated-thresholds.png)

Each of the square sizes 32, 48 and 96 uses 100 independent Gaussian designs. The same draws at a given size are reused across test eigenvalue floors, so the floor comparison is paired. The focal design is the inherited exploratory seed, drawn separately from this study. At size 48 and floor 0.002, 13 of the 100 study designs have a doubling angle no larger than the focal angle. For that floor the theoretical lower bound is 0.524°.

| Size | Test floor | p10 | Median | p90 | Unreachable by 24° | Unreachable by 90° |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 0.002 | 0.68° | 0.93° | 1.71° | 0/100 | 0/100 |
| 48 | 0.002 | 0.54° | 0.76° | 1.28° | 0/100 | 0/100 |
| 96 | 0.002 | 0.37° | 0.47° | 0.67° | 0/100 | 0/100 |
| 48 | 0.020 | 1.68° | 1.81° | 2.24° | 0/100 | 0/100 |
| 48 | 0.100 | 3.91° | 4.07° | 4.62° | 0/100 | 0/100 |
| 48 | 0.800 | 24.15° | 25.01° | 27.88° | 100/100 | 0/100 |
| 48 | 0.950 | 63.03° | 65.90° | 75.98° | 100/100 | 13/100 |
| 48 | 1.000 | — | — | — | 100/100 | 100/100 |

The percentiles in this table are conditional on reachability by 90°. The [summary](repeated-designs.csv) includes all size–floor combinations and [the per-design data](repeated-design-draws.csv) identify every unreachable draw.

![Exact worst-case risk and the median and 90th percentile among random directions at the same five-degree angle.](direction-risk.png)

For the direction experiment, assign both principal angles the full 5° budget. Draw 256 planes per width from the rotation-invariant distribution in the retained complement using Gaussian QR. The median and 90th percentile at interpolation are 15.66 and 36.92, compared with the attainable worst case of 359.73. These are empirical quantiles under this sampling rule, which fixes the size of the tilt and varies only its direction. [Width table](widths.csv)

## Independent target domains

This is a synthetic decision exercise with one square source design. Two population target covariances are specified in feature coordinates before drawing the source design. Both have the same spectrum and mean variance. The low eigenvalues lie within 0.001 of a nominal floor of 0.02. The source distribution has two dominant coordinates to allow a realistic distinction between an angle near alignment and a larger population rotation. Both target data sets are generated independently of source label noise, and target directions are assigned before observing the training design.

For each target, estimate its leading eigenspace on 2,048 independent calibration features. The table reports the largest angle to the strongest source plane and the 10th–90th percentile range from 250 row bootstraps. These percentiles describe sampling variability. Set a nominal risk ceiling of 19.32, twice the aligned risk of the two-level model. Its inverse gives a 1.69° angular budget.

| Target | Est. angle | Bootstrap p10–p90 | Minimum norm ± MCSE | Ridge ± MCSE | Application of the screen |
| --- | ---: | ---: | ---: | ---: | --- |
| Stable | 0.73° | 0.73°–0.81° | 9.49 ± 0.11 | 0.189 ± 0.001 | Keep the current fit |
| Shifted | 20.06° | 20.02°–20.11° | 196.64 ± 2.35 | 1.322 ± 0.013 | Compare on holdout, select ridge |

If the bootstrap p90 exceeds the budget, compare the two estimators on a separate simulation of 50,000 paired draws of label noise and target features. Select the fixed ridge fit when the paired risk difference is positive and the two risks are on opposite sides of the cap, using normal Monte Carlo intervals. The ridge penalty is 0.1 in the unnormalized training Gram matrix. Held-out risk estimates for the stable scenario are shown for reference. Keeping the current fit is a risk-cap decision, and ridge has lower variance here under zero signal. [Full case results and pointwise MCSEs](target-case.csv)

The known population covariance departure contributes at most 0.483 risk units in the example using the operator-norm bound from the technical note. The CSV also reports the residual of a fitted two-level covariance in the independent calibration sample, which includes covariance estimation error. The angular screen uses a nominal spectrum and bootstrap summaries. A statistical guarantee on the population risk would require justified uncertainty bounds on both the angle and the spectrum.

## Rotation about a fitted target subspace

Using the shifted target's calibration estimate as a new reference, the off-diagonal covariance block of the risk operator gives a right derivative of 2,841.00 risk units per radian. The constructed feasible rotation has a secant slope of 2,841.38 at 0.002°. At each tested cap, a direct trace calculation agrees with the polar candidate formula, and all 1,152 sampled feasible rotations lie below the computable upper bound. This example illustrates a first-order effect about a target reference, whereas the aligned training reference has zero first derivative. [Off-axis checks](off-axis.csv), [proof](../paper/technical-note.md#a-certificate-around-an-arbitrary-reference-plane)

## Regenerate

Run `make all` from the repository root. [Data provenance and runtime details](DATA.md)
