# Angle Budget: Exact noise risk under test-direction rotation

![Noise risk peaks at interpolation for the exact five-degree envelope. A much smaller tilt can double the aligned risk in this design.](validation/width-risk.png)

*Each curve conditions on the training matrix at its width. The isotropic reference uses a separate test spectrum.*

Angle Budget gives the exact worst-case prediction-noise risk for a fixed training design when the leading test directions can rotate within a prescribed angle and the test eigenvalues stay fixed. In the illustrated Gaussian design, about **0.54°** of worst-case tilt doubles the aligned risk at interpolation, and **5°** raises it from **4.22 to 359.73**. Open the [interactive article](docs/index.html) to change the angle or the spectrum and solve for the angle at a chosen risk threshold.

## Run locally

1. Use the reference R and Node versions in [.r-version](.r-version) and [.node-version](.node-version), plus Make. The analysis uses included libraries only.
2. From the repository root, regenerate the numerical evidence, figures and demo data with the command below, which also runs the tests.
3. Open `docs/index.html` in a browser. The page works offline and can be hosted from the `docs/` directory.

```sh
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

Fix the training design $X$ and take zero signal with independent unit-variance training noise. Let $L=V_r\operatorname{diag}(1/s_i)U_r^\top$ be the pseudoinverse computed over the retained singular modes. For centered independent test features with covariance $\Sigma$, the prediction variance is $\operatorname{tr}(\Sigma M)$ with $M=LL^\top$. The two-level test spectrum is $\Sigma=\ell I+(h-\ell)P$, where $P$ projects onto a $k$-plane and $2k\le r$. The reference plane spans the $k$ strongest retained directions.

By default `design_spectrum()` keeps $s_i>\max(n,p)\,\epsilon_{\rm mach}\,s_1$. Supply an absolute `rank_tolerance` in singular-value units to change the cutoff. Zero keeps all numerically positive modes. The operator equals the mathematical Moore–Penrose pseudoinverse when all positive modes are retained. `prediction_noise_risk()` checks the covariance for symmetry and positive semidefiniteness in correlation units, allowing floating-point error near the boundary and clipping tolerated negative eigenvalues before a square-root trace calculation.

If $\theta$ caps the largest principal angle from that plane, the exact upper envelope is

$$
R_{\max}(\theta)=R_0+G\sin^2\theta,\qquad
G=(h-\ell)(S_{\rm weak}-S_{\rm strong}).
$$

Here $R_0=\ell\operatorname{tr}M+(h-\ell)S_{\rm strong}$. The two sums use inverse squared singular values of the weakest and strongest retained $k$ modes. Pairing these directions and tilting every pair by $\theta$ achieves the envelope. Between the aligned and maximum achievable risks, the inverse is $\arcsin\sqrt{(T-R_0)/G}$. The [technical note](paper/technical-note.md) includes the complete proof, endpoint behavior, and a first-order sensitivity result for a non-invariant reference plane.

## Validation

| Check | Observed result |
| --- | --- |
| Attaining rotations below, at and above interpolation | Maximum relative error against Gram solves was $2.66\times10^{-11}$ in [15 cases](validation/paired-checks.csv). |
| Feasible random rotations | All 360 stayed inside the exact envelope. See the [reproduction log](validation/run-summary.txt). |
| Conditional Monte Carlo | Nine scenarios used 50,000 independent training-noise and test-feature pairs each. The largest discrepancy was 2.56 Monte Carlo standard errors. See the [scenario table](validation/monte-carlo.csv). |
| Browser calculation | The JavaScript implementation is checked against independently generated R fixtures. See the [parity report](validation/browser-parity.txt). |

In **100** additional square designs of the same size, doubling angles had 10th, 50th and 90th percentiles of **0.54°, 0.76° and 1.28°** at the default eigenvalue floor. The illustration comes from the exploratory run. In the independent comparison, **13%** of designs doubled by its angle (exact 95% binomial interval **7.1%–21.2%**). At the same **5°** cap, random rotation directions gave median risk **15.66** at interpolation, compared with the exact maximum of **359.73**. The comparison across sample sizes also holds both test eigenvalues fixed to isolate the design-size effect. [Repeated designs and random directions](validation/README.md)

The synthetic target study adds a Gaussian calibration bound and an explicit spectral allowance to the angular screen. It reproduces a near-threshold false clearance by a nominal angle rule and tests the revised rule with independent calibration samples. For the shifted target, the held-out Monte Carlo estimates were **196.64** for minimum norm and **1.32** for ridge. The report gives their standard errors and analytic counterparts, and shows how a nonzero signal can reverse the ordering. [Target calibration, near-threshold checks and estimator comparisons](validation/README.md#independent-target-domains)

## Scope

The results describe a fixed design and zero-signal variance. A nonzero signal can add bias, especially after truncation, and can change the trade-off with ridge. The attaining rotation depends on the observed design. An angular screen above budget indicates that the worst case crosses the threshold, while observed target risk also depends on the actual direction of rotation. The Gaussian target certificate needs an independently specified bound on spectral mismatch. Its coverage statements are conditional on that bound and the sampling model. Bootstrap percentiles describe calibration variability in the synthetic example. Real target-domain performance remains untested.

## Related work and citation

Rayleigh–Ritz perturbation theory already gives an extremal trace bound that implies the upper bound here. Prior work has demonstrated fixed-spectrum rotation and characterized source-to-target regression risk. This repository uses those ideas to make an attainable conditional risk envelope and its inverse executable. [Knyazev and Argentati](https://doi.org/10.1137/08072574X), [Mel](https://proceedings.iclr.cc/paper_files/paper/2026/hash/ea888178abdb6fc233226d12321d754f-Abstract-Conference.html), [Eyre et al.](https://proceedings.mlr.press/v235/eyre24a.html), [Mallinar et al.](https://proceedings.mlr.press/v235/mallinar24a.html)

General subspace-angle routines provide the geometric measurement. Ridge visualizers explain coefficient shrinkage. Angle Budget combines an observed design's risk spectrum with angle constraints to compute and invert the stress envelope. [SciPy subspace angles](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.subspace_angles.html), [genridge](https://cran.r-project.org/package=genridge)

Cite using [CITATION.cff](CITATION.cff). The code and generated data are [MIT-licensed](LICENSE).
