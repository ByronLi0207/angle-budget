# Numerical validation

## Exact envelope and Monte Carlo

The main experiment fixes a nested Gaussian design with 48 rows. At each width, only the leading test eigenspace rotates. The [focal table](focal.csv) records the square design's spectrum, threshold and risk for the default settings. The [width table](widths.csv) supplies the plotted curves, and the [reproduction log](run-summary.txt) records the executable checks.

- [Paired checks](paired-checks.csv) explicitly construct extremizers at five angles for each of the underparameterized, square and overparameterized fits. The risk is independently evaluated by the explicit covariance trace after a Gram-system solve and by a covariance factor trace. The factor calculation uses a square solve for untruncated square fits, and the retained SVD for these rectangular fits. The table also records the test eigenvalue and trace discrepancies, the measured principal angles, and 360 additional feasible rotations.
- [Monte Carlo](monte-carlo.csv) independently draws training noise and test covariates conditional on the same matrices. Each scenario reports the observed mean squared prediction, its error relative to the analytic value, the Monte Carlo standard error (the sample standard deviation of the squared predictions divided by the square root of the number of pairs), and their ratio. The simulations check for discrepancies between the analytic and empirical risk. The largest standardized absolute discrepancy is 2.56.
- [Core tests](../tests/test-core.R) cover exact and rank-truncated designs, endpoint angles, zero and flat spectra, tied weights, noise scaling, inverse thresholds and invalid inputs. They include the reported rank-one covariance cases with analytic risks 1, 1 and 4, and a rescaled envelope whose risk is $10^{-40}$. The [browser report](browser-parity.txt) compares the offline JavaScript kernel against the [R fixtures](browser-fixtures.csv), including reachable and unreachable cases and the zero, flat and endpoint settings.

### Precision regressions

The core suite checks a positive weak pivot with analytic risk $82/9$, an exact rank-one covariance with analytic risk 1, and a next-to-underflow noise scaling case with risk approximately $6.10\times10^{-47}$. The square-solve path uses binary rescaling and a compensated residual check for severe conditioning. The direct Gaussian risk regression simulates 200 independent calibration batches from a model with a weak projected direction. Feature-space second moments can lose that direction on rounding. The feature-first path has zero observed underbounds in this regression. Inputs are still represented in binary64. [Core tests](../tests/test-core.R), [target tests](../tests/test-target.R)

## Repeated designs and direction sampling

![Median and central empirical quantiles of doubling angles across three test eigenvalue floors.](repeated-thresholds.png)

Each of the square sizes 32, 48 and 96 uses 100 independent Gaussian designs from its own explicit seed. The same draws at a given size are reused across test eigenvalue floors and spectrum settings. The focal design is the inherited exploratory seed and is separate from this study. At size 48 and floor 0.002, 15 of the 100 study designs have a doubling angle no larger than the focal angle. The exact 95% binomial interval for this share is 8.65%–23.53%, and the theoretical lower bound is approximately 0.524°. The historical pilot quantiles are still verified in the [run log](run-summary.txt).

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

The lower bound stays at approximately 0.524° in the common-spectrum column. Under trace normalization it falls from 0.641° at size 32 to 0.370° at size 96. The remaining decrease under a common spectrum is a property of these sampled design sizes. [Common-spectrum summary](repeated-fixed-spectrum.csv)

At the square point of the 48-row study, the median aligned risk is 0.67 and the median worst risk at 5° is 34.77. The latter has pointwise 95% interval 24.14–50.88. Its 90th percentile is 634.18, with the wider interval 255.18–4,990.14. The illustrated risk of 359.73 exceeds or equals that of 86 out of 100 draws (exact 95% binomial interval 77.63%–92.13%). This study measures absolute risk at interpolation. The seed remains illustrative. Under the ideal untruncated square Gaussian model with a positive floor, the population mean of this noise risk is infinite. The quantiles and intervals describe the distribution without relying on that mean. [Derivation](../paper/technical-note.md#conditional-prediction-variance) [Square-risk summary](square-risk-quantiles.csv), [seeded draws](square-risk-draws.csv)

![Exact worst-case risk and the median and 90th percentile among random directions at the same five-degree angle.](direction-risk.png)

For the direction experiment, assign both principal angles the full 5° budget. Draw 256 planes per width from the rotation-invariant distribution in the retained complement using Gaussian QR. The median and 90th percentile at interpolation are 15.66 and 36.92, compared with the attainable worst case of 359.73. The pointwise 95% order-statistic intervals are 13.74–17.28 for the median and 33.43–42.94 for the 90th percentile. They use the binomial count below each population quantile, conditional on this design and the uniform complement sampling rule. [Width table](widths.csv)

## Independent target domains

### Calibration and held-out decisions

Two synthetic population target covariances are specified in feature coordinates before drawing one square source design. They have the same spectrum and mean variance. Their trailing eigenvalues lie within 0.001 of a nominal floor of 0.02. The source population has two dominant coordinates. Both target feature samples are independent of the training label noise.

The descriptive angles below come from 2,048 calibration features and 250 row bootstraps. The risk certificate uses 4,096 calibration features, including those 2,048. The nominal cap is 19.32, twice the aligned variance risk. A prespecified operator-norm residual limit of 0.001 adds 0.483 risk units to the envelope and reduces the budget from 1.689° to 1.647°.

| Target | Est. angle (bootstrap p10–p90) | Chi-square upper angle | Angle-based upper risk | Direct Bonferroni upper | Direct weighted upper | Minimum norm MC ± MCSE | Ridge MC ± MCSE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Stable | 0.73° (0.73°–0.81°) | 1.01° | 13.58 | 10.44 | 10.13 | 9.49 ± 0.11 | 0.189 ± 0.001 |
| Shifted | 20.06° (20.02°–20.11°) | 20.69° | 1,398.08 | 207.60 | 201.52 | 196.64 ± 2.35 | 1.322 ± 0.013 |

The calibrated upper angle uses a chi-square bound on the top eigenvalue of the uncentered second moment in the fixed reference complement. Insert it into the exact envelope and add the residual allowance. The nominal target plane must lie in the retained training space. Both direct limits first project the raw Gaussian rows into fixed coefficient-map directions. One applies a Bonferroni allocation and the other a weighted chi-square lower-tail comparison. The methods use the same calibration features and error budget. The displayed decisions use the chi-square angle rule alone. A combined deployment rule would require its own joint error allocation. All three of these limits clear the stable target. The earlier singular-value angle method gives upper risks of 17.69 and 1,861.52, respectively. For the shifted target, independent holdout features give simultaneous Bonferroni chi-square intervals of 193.31–202.45 for minimum norm and 1.292–1.353 for ridge. Their locations relative to the cap support selecting ridge. If neither estimator can be certified by the applicable rule, the screen gives an inconclusive decision.

The angle certificate spends 2.5% error probability and the two holdout intervals share another 2.5%. The resulting joint bound applies under centered Gaussian sampling and the prespecified model discrepancy. The bootstrap ranges describe variability and play no role in the decision. Each paired Monte Carlo comparison uses 50,000 independent training-noise and target-feature pairs. Its standard errors measure simulation noise, distinct from the Gaussian decision intervals. The ridge penalty is 0.1 in the unnormalized Gram matrix. [Case results](target-case.csv), [calibration proof](../paper/technical-note.md#a-gaussian-target-screen-with-a-spectral-allowance)

### Near-cap stress test

Set both principal angles just below the nominal threshold and place a trace-zero ±0.001 perturbation in low-variance directions selected using the fixed source design. At 1.679° the nominal model attains 19.211 below the cap of 19.325. The perturbed risk is 19.693 and the corrected envelope is 19.694. An exact population angle within the nominal budget can therefore accompany excess risk. This deliberately aligned stress scenario differs from the independent population examples above.

For eight angle pairs, including unequal rotations, generate 400 calibration batches of 4,096 raw Gaussian feature rows per configuration. The same rows go to all four methods with the same 2.5% one-sided error budget. The direct trace calculations project before squaring. The two angle methods apply the spectral residual allowance and use either the lower singular-value inequality or the top-eigenvalue chi-square bound. The weighted direct method uses the rank-one lower-tail comparison proved in the technical note.

| Principal angles | True risk | Singular-value angle | Chi-square angle | Direct Bonferroni | Direct weighted |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1.139°, 1.139° | 14.541 | 0/400 | 400/400 | 400/400 | 400/400 |
| 1.609°, 1.609° | 18.914 | 0/400 | 0/400 | 2/400 | 56/400 |
| 1.639°, 1.639° | 19.244 | 0/400 | 0/400 | 0/400 | 11/400 |
| 1.654°, 1.654° | 19.411 | 0/400 | 0/400 | 0/400 | 2/400 |
| 1.679°, 1.679° | 19.693 | 0/400 | 0/400 | 0/400 | 1/400 |
| 1.699°, 1.699° | 19.922 | 0/400 | 0/400 | 0/400 | 0/400 |
| 1.714°, 0.857° | 19.720 | 0/400 | 0/400 | 0/400 | 0/400 |
| 0.935°, 1.869° | 13.549 | 0/400 | 0/400 | 400/400 | 400/400 |

At 1.639°, the weighted method clears 11/400 (2.75%, exact 95% binomial interval 1.38%–4.87%). Across the two above-cap scenarios where that method cleared, the observed false-clear counts were 2/400 and 1/400. These are separate simulation outcomes. The 13.549 case has a large tilt assigned to the less influential direction. Both direct methods clear it while the angular methods defer. At 1.609° the corrected population envelope is 18.915, below the cap of 19.325, yet both angular methods defer in all 400 batches. Estimating the angle from finite data adds uncertainty beyond the population envelope. The direct comparison uses observed direction-specific risk. The geometric limit describes the risk across an entire angular budget. [Raw-row stress data, point-rule counts and exact intervals](target-boundary.csv)

### Calibration power across spectra

Use three fixed 12-dimensional training spectra, from a mild condition number of 5.33 to condition numbers of 33.33 and 125 with two and one dominant inverse-square modes, respectively. Cross these spectra with 1,024 or 4,096 calibration features, a diffuse or concentrated trace-zero covariance residual, and a population rotation of 3.75°, 4.8°, or 6°. The 36 configurations use 100 independent calibration batches each. In each configuration the cap is the corrected envelope at 5° with the prescribed residual of 0.002. The 6° configurations all exceed the cap in true risk.

Four methods receive the same calibration rows and a 2.5% error budget. A fifth angular method uses a disjoint Gaussian batch of the same size to estimate the operator-norm residual. It spends 1.25% error probability on that estimate and 1.25% on the angle. All five use the same cap. The independent spectral bound uses simultaneous intervals on the population eigenvalues. [Calibration proof](../paper/technical-note.md#estimating-the-spectral-allowance-on-a-separate-sample)

| Rotation | Angle rows | Chi-square angle | Singular-value angle | Direct Bonferroni | Direct weighted | Angle with split residual |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3.75° | 1,024 | 600/600 | 0/600 | 402/600 | 415/600 | 0/600 |
| 3.75° | 4,096 | 600/600 | 600/600 | 452/600 | 553/600 | 0/600 |
| 4.8° | 1,024 | 0/600 | 0/600 | 13/600 | 88/600 | 0/600 |
| 4.8° | 4,096 | 0/600 | 0/600 | 113/600 | 276/600 | 0/600 |
| 6° | 1,024 | 0/600 | 0/600 | 0/600 | 0/600 | 0/600 |
| 6° | 4,096 | 0/600 | 0/600 | 0/600 | 0/600 | 0/600 |

Each row sums six configurations. Configuration-level counts, false clearances, undercoverage counts, Monte Carlo standard errors and exact binomial intervals are recorded separately. At 4.8° with concentrated residuals and 4,096 features, the weighted direct rule cleared 3/100, 82/100 and 64/100 for the mild, two-weak and one-weak spectra, respectively. At 3.75° the chi-square angle rule with the supplied residual cleared all batches, while the separately estimated residual produced median limits between 1.56 and 3.92 across configurations. The independent calibration shows how costly it can be to learn a tight enough spectral bound even when the true misspecification is small. [Power results and seeds](target-power.csv)

### Nonzero signal

With both estimators fixed, add a signal of Euclidean norm 40 along the weakest source singular direction. The full-rank minimum-norm fit remains unbiased. Ridge reduces variance while adding squared bias. In the stable target the analytic total excess risks are 9.64 for minimum norm and 30.68 for ridge, with 30.48 of the latter from bias. In the shifted target the corresponding analytic risks are 197.92 and 659.02. Paired Monte Carlo estimates and standard errors are recorded alongside the decomposition. This constructed signal tests the scope of the variance-only screen. [Signal comparison](target-signal.csv)

## Measured covariate shift

The Wine Quality data provide recorded red- and white-wine chemical measurements. Deduplication leaves 1,359 red and 3,961 white predictor rows, each with eleven features. Each of 30 seeded partitions uses 128 red rows for scaling and three disjoint 300-row subsets per domain for the nominal spectrum, residual calibration, and holdout. Forty square source fits use eleven red rows at a time from the remaining training pool. Fits within a partition share its target subsets, and records may recur across partitions. The risk is variance induced by hypothetical unit-variance training label noise. The recorded wine scores are excluded. [Data source and license](../data/README.md)

For each domain, the two-level model is fit on the nominal subset. Its spectrum uses the leading two-dimensional eigenspace and the midrange eigenvalue in each spectral band. To estimate the residual, compare this frozen model to the separate residual subset's empirical second moment in operator norm. The holdout residual and risk use the untouched holdout subset. Second moments are in the red preprocessing coordinates and include any target mean shift.

| Target | Median calibration residual | Median holdout residual | Angular clears | Direct clears | Minimum norm within cap on holdout | Ridge within cap on holdout |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Red | 1.353 | 1.243 | 0/1,200 | 1,191/1,200 | 1,196/1,200 | 1,200/1,200 |
| White | 12.849 | 13.133 | 0/1,200 | 160/1,200 | 154/1,200 | 1,131/1,200 |

For each fit, the cap is twice the direct risk on the red nominal subset. Both methods evaluate the residual subset under the same cap. The direct rule averages squared projected features. The angular rule adds the independent residual estimate times the risk-operator trace to its angular envelope. Across white-domain partitions, 1 to 10 of the 40 fits cleared by the direct method (median 5). Of the 160 white-domain direct clearances, 25 exceeded the cap on holdout. Both angular comparisons, one for each domain, always deferred. The empirical residual is exact for its own subset. It provides no guaranteed bound on the next subset or on a population. [Aggregate results](measured-shift.csv), [partition results](measured-shift-splits.csv), [fit-level data](measured-shift-draws.csv)

For the common-spectrum counterfactual, the median angle between the fitted red and white principal planes was 72.55°. All 1,200 white-plane risks satisfied the arbitrary-reference upper bound centered on the red plane. In every fit, the best of the three bounds equaled the global spectral ceiling. These shifts are too large for the local bound to improve the global one on these designs. The synthetic off-axis study below shows how it can tighten the bound at smaller angles. [Arbitrary-reference R interface](../R/reference-budget.R)

## Rotation about a fitted target subspace

Using the shifted target's calibration estimate as a new reference, the off-diagonal covariance block of the risk operator gives a right derivative of 2,841.00 risk units per radian. The constructed feasible rotation has a secant slope of 2,841.38 at 0.002°. At each tested cap, a direct trace calculation agrees with the candidate returned by `reference_envelope()`. The same public interface supplies the upper bounds tested against all 1,152 sampled feasible rotations. At 10°, the cross-block upper bound is 1,320.64 and the projector-norm comparison is 3,864.82. At 60°, the global Ky Fan ceiling of 11,126.84 is below both. Taking the smallest of the three preserves the sample-free guarantee at each cap. [Off-axis checks](off-axis.csv), [proof](../paper/technical-note.md#a-certificate-around-an-arbitrary-reference-plane)

## Regenerate

Run `make all` from the repository root after provisioning the pinned cover environment. [Setup and data provenance](DATA.md)
