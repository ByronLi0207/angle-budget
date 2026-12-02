# Numerical validation

## Exact envelope and Monte Carlo

The main experiment fixes a nested Gaussian design with 48 rows. At each width, only the leading test eigenspace rotates. The [focal table](focal.csv) records the square design's spectrum, threshold and risk for the default settings. The [width table](widths.csv) supplies the plotted curves, and the [reproduction log](run-summary.txt) records the executable checks.

- [Paired checks](paired-checks.csv) explicitly construct extremizers at five angles for each of the underparameterized, square and overparameterized fits. The risk is independently evaluated by the explicit covariance trace after a Gram-system solve and by a covariance factor trace. The factor calculation uses a square solve for untruncated square fits and the retained SVD otherwise. The table also records the test eigenvalue and trace discrepancies, the measured principal angles, and 360 additional feasible rotations.
- [Monte Carlo](monte-carlo.csv) independently draws training noise and test covariates conditional on the same matrices. Each scenario reports the observed mean squared prediction, its error relative to the analytic value, the Monte Carlo standard error (the sample standard deviation of the squared predictions divided by the square root of the number of pairs), and their ratio. The simulations check for discrepancies between the analytic and empirical risk. The largest standardized absolute discrepancy is 2.56.
- [Core tests](../tests/test-core.R) cover exact and rank-truncated designs, endpoint angles, zero and flat spectra, tied weights, noise scaling, inverse thresholds and invalid inputs. They include the reported rank-one covariance cases with analytic risks 1, 1 and 4, and a rescaled envelope whose risk is $10^{-40}$. The [browser report](browser-parity.txt) compares the offline JavaScript kernel against the [R fixtures](browser-fixtures.csv), including reachable and unreachable cases and the zero, flat and endpoint settings.

## Repeated designs and direction sampling

![Median and central empirical quantiles of doubling angles across three test eigenvalue floors.](repeated-thresholds.png)

Each of the square sizes 32, 48 and 96 uses 100 independent Gaussian designs from its own explicit seed. The same draws at a given size are reused across test eigenvalue floors and spectrum settings. The focal design is the inherited exploratory seed and is separate from this study. At size 48 and floor 0.002, 15 of the 100 study designs have a doubling angle no larger than the focal angle. The exact 95% binomial interval for this share is 8.65%–23.53%, and the theoretical lower bound is 0.524°. The historical pilot quantiles are still verified in the [run log](run-summary.txt).

| Size | Test floor | p10 | Median | p90 | Unreachable by 24° | Unreachable by 90° |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 0.002 | 0.68° | 0.93° | 1.71° | 0/100 | 0/100 |
| 48 | 0.002 | 0.54° | 0.70° | 1.20° | 0/100 | 0/100 |
| 96 | 0.002 | 0.37° | 0.47° | 0.67° | 0/100 | 0/100 |
| 48 | 0.020 | 1.68° | 1.78° | 2.18° | 0/100 | 0/100 |
| 48 | 0.100 | 3.91° | 4.04° | 4.50° | 0/100 | 0/100 |
| 48 | 0.800 | 24.13° | 24.83° | 27.39° | 100/100 | 0/100 |
| 48 | 0.950 | 62.98° | 65.77° | 73.45° | 100/100 | 11/100 |
| 48 | 1.000 | — | — | — | 100/100 | 100/100 |

The percentiles are conditional on reachability by 90°. For size 48 at the default floor, the pointwise 95% order-statistic intervals are 0.525°–0.552° for the 10th percentile, 0.661°–0.773° for the median, and 1.024°–1.528° for the 90th percentile. The same binomial inversion supplies the intervals for all size–floor combinations. [Summary](repeated-designs.csv), [per-design data](repeated-design-draws.csv)

Trace normalization sets the leading eigenvalue to $h=(n-(n-k)\ell)/k$ for these square designs. Increasing the design size also increases the spectral gap. The paired comparison reuses every matrix while fixing both test eigenvalue levels across sizes, using the levels for size 48. At floor 0.002 this gives the following results.

| Square size | Leading eigenvalue, trace-normalized | Median, trace-normalized | Median, common spectrum |
| ---: | ---: | ---: | ---: |
| 32 | 15.970 | 0.934° | 0.853° |
| 48 | 23.954 | 0.701° | 0.701° |
| 96 | 47.906 | 0.474° | 0.609° |

The lower bound stays at 0.524° in the common-spectrum column. Under trace normalization it falls from 0.641° at size 32 to 0.370° at size 96. The remaining decrease under a common spectrum is a property of these sampled design sizes. [Common-spectrum summary](repeated-fixed-spectrum.csv)

At the square point of the 48-row study, the median aligned risk is 0.67 and the median worst risk at 5° is 34.77. The latter has pointwise 95% interval 24.14–50.88. Its 90th percentile is 634.18, with the wider interval 255.18–4,990.14. The illustrated risk of 359.73 exceeds or equals that of 86 out of 100 draws (exact 95% binomial interval 77.63%–92.13%). This study measures absolute risk at interpolation. The seed remains illustrative. [Square-risk summary](square-risk-quantiles.csv), [seeded draws](square-risk-draws.csv)

![Exact worst-case risk and the median and 90th percentile among random directions at the same five-degree angle.](direction-risk.png)

For the direction experiment, assign both principal angles the full 5° budget. Draw 256 planes per width from the rotation-invariant distribution in the retained complement using Gaussian QR. The median and 90th percentile at interpolation are 15.66 and 36.92, compared with the attainable worst case of 359.73. The pointwise 95% order-statistic intervals are 13.74–17.28 for the median and 33.43–42.94 for the 90th percentile. They use the binomial count below each population quantile, conditional on this design and the uniform complement sampling rule. [Width table](widths.csv)

## Independent target domains

### Calibration and held-out decisions

Two synthetic population target covariances are specified in feature coordinates before drawing one square source design. They have the same spectrum and mean variance. Their trailing eigenvalues lie within 0.001 of a nominal floor of 0.02. The source population has two dominant coordinates. Both target feature samples are independent of the training label noise.

The descriptive angles below come from 2,048 calibration features and 250 row bootstraps. The risk certificate uses 4,096 calibration features, including those 2,048. The nominal cap is 19.32, twice the aligned variance risk. A prespecified operator-norm residual limit of 0.001 adds 0.483 risk units to the envelope and reduces the budget from 1.689° to 1.647°.

| Target | Est. angle (bootstrap p10–p90) | Chi-square upper angle | Angle-based upper risk | Direct upper risk | Minimum norm MC ± MCSE | Ridge MC ± MCSE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Stable | 0.73° (0.73°–0.81°) | 1.01° | 13.58 | 10.44 | 9.49 ± 0.11 | 0.189 ± 0.001 |
| Shifted | 20.06° (20.02°–20.11°) | 20.69° | 1,398.08 | 207.60 | 196.64 ± 2.35 | 1.322 ± 0.013 |

The calibrated upper angle uses a chi-square bound on the top eigenvalue of the uncentered second moment in the fixed reference complement. Insert it into the exact envelope and add the residual allowance. The nominal target plane must lie in the retained training space. The direct upper limit comes from Gaussian projection variances in the fixed coefficient-map directions with a Bonferroni allocation. Both bounds use the same calibration features and error budget. The displayed decisions use the chi-square angle rule alone. A combined deployment rule would require its own joint error allocation. The stable target is cleared by both limits. The earlier singular-value angle method gives upper risks of 17.69 and 1,861.52, respectively. For the shifted target, independent holdout features give simultaneous Bonferroni chi-square intervals of 193.31–202.45 for minimum norm and 1.292–1.353 for ridge. Their locations relative to the cap support selecting ridge. If neither estimator can be certified by the applicable rule, the screen gives an inconclusive decision.

The angle certificate spends 2.5% error probability and the two holdout intervals share another 2.5%. The resulting joint bound applies under centered Gaussian sampling and the prespecified model discrepancy. The bootstrap ranges describe variability and play no role in the decision. Each paired Monte Carlo comparison uses 50,000 independent training-noise and target-feature pairs. Its standard errors measure simulation noise, distinct from the Gaussian decision intervals. The ridge penalty is 0.1 in the unnormalized Gram matrix. [Case results](target-case.csv), [calibration proof](../paper/technical-note.md#a-gaussian-target-screen-with-a-spectral-allowance)

### Near-cap stress test

Set both principal angles just below the nominal threshold and place a trace-zero ±0.001 perturbation in low-variance directions selected using the fixed source design. At 1.679° the nominal model attains 19.211 below the cap of 19.325. The perturbed risk is 19.693 and the corrected envelope is 19.694. An exact population angle within the nominal budget can therefore accompany excess risk. This deliberately aligned stress scenario differs from the independent population examples above.

For four population angles, draw 400 independent sample moments using their Wishart law at the same 4,096-feature calibration size. All three confidence methods use one-sided error probability 2.5% on each same sample. The direct method applies a Bonferroni trace limit. The two angle methods apply the spectral residual allowance and use either a Gaussian lower singular-value bound or the top-eigenvalue chi-square bound. The point rules have no coverage calibration.

| Population angle | True risk | Nominal point | Adjusted point | Singular-value angle | Chi-square angle | Direct trace |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1.139° | 14.541 | 400/400 | 400/400 | 0/400 | 400/400 | 400/400 |
| 1.639° | 19.244 | 297/400 | 38/400 | 0/400 | 0/400 | 0/400 |
| 1.679° | 19.693 | 55/400 | 1/400 | 0/400 | 0/400 | 0/400 |
| 1.699° | 19.922 | 9/400 | 0/400 | 0/400 | 0/400 | 0/400 |

At 1.679°, the nominal point rule's false-clear rate is 13.75% (exact 95% binomial interval 10.53%–17.52%). Each confidence rule had zero observed false clearances in that scenario (pointwise exact 95% interval 0%–0.92%). The old angle limit also deferred both truly below-cap settings. The chi-square angle and direct trace limits clear the 14.541 setting and still defer the closer below-cap setting. Direct estimation can be tighter because it measures target risk itself and does not need the residual assumption. The angle limit supplies a geometric interpretation and can be expressed as a budget. Coverage depends on the Gaussian model. [Stress data, rates and exact intervals](target-boundary.csv)

### Nonzero signal

With both estimators fixed, add a signal of Euclidean norm 40 along the weakest source singular direction. The full-rank minimum-norm fit remains unbiased. Ridge reduces variance while adding squared bias. In the stable target the analytic total excess risks are 9.64 for minimum norm and 30.68 for ridge, with 30.48 of the latter from bias. In the shifted target the corresponding analytic risks are 197.92 and 659.02. Paired Monte Carlo estimates and standard errors are recorded alongside the decomposition. This constructed signal tests the scope of the variance-only screen. [Signal comparison](target-signal.csv)

## Rotation about a fitted target subspace

Using the shifted target's calibration estimate as a new reference, the off-diagonal covariance block of the risk operator gives a right derivative of 2,841.00 risk units per radian. The constructed feasible rotation has a secant slope of 2,841.38 at 0.002°. At each tested cap, a direct trace calculation agrees with the polar candidate formula, and all 1,152 sampled feasible rotations lie below the computable upper bound. At 10°, the cross-block upper bound is 1,320.64 and the projector-norm comparison is 3,864.82. At 60°, the global Ky Fan ceiling of 11,126.84 is below both. Taking the smallest of the three preserves the sample-free guarantee at each cap. [Off-axis checks](off-axis.csv), [proof](../paper/technical-note.md#a-certificate-around-an-arbitrary-reference-plane)

## Regenerate

Run `make all` from the repository root. [Data provenance and runtime details](DATA.md)
