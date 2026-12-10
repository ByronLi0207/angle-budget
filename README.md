# angle-budget

How much worse can a linear model's predictions get when the directions that matter at test time are slightly rotated away from the ones in the training data?

For a fixed training design, this code gives the exact worst case of the noise part of the prediction risk when the leading test directions may rotate by up to a chosen angle. It also gives the angle at which the risk reaches a level you name, for example twice the aligned risk. Near interpolation that angle can be well under one degree.

```r
source("R/angle-budget.R")

x <- diag(c(4, 2, 1, 0.5))                  # training design
fit <- design_spectrum(x)
terms <- risk_components(fit, k = 1, low = 0.02)

terms$aligned                                # 0.35125  risk when test and training directions agree
angle_risk(terms, degrees = 5)               # 0.4684962  worst case within 5 degrees
crossing_angle(terms, target = 2 * terms$aligned)   # 8.67638  degrees at which the risk has doubled
```

`k` is the number of leading test directions that carry most of the variance and `low` is the variance of the others. Angles are in degrees. `crossing_angle()` returns `NA` if the target cannot be reached.

![Worst-case risk under a 5-degree rotation, by model width, with the risk curve near the interpolation threshold.](validation/width-risk.png)

In the Gaussian design of the figure, a tilt of about 0.54 degrees doubles the risk at the interpolation threshold, and 5 degrees raises it from 4.22 to 359.73.

## Using the code

The functions are plain R in `R/`, with no packages beyond base R. Clone the repository and `source()` the file you need.

| File | What it has |
| --- | --- |
| `R/angle-budget.R` | the risk under rotation and the crossing angle, as above |
| `R/reference-budget.R` | risk bounds for rotations around a reference set of directions |
| `R/target-screen.R` | an upper bound on the risk estimated from unlabeled target features |

[docs/index.html](docs/index.html) is a page where the angle, width and noise floor can be changed. It runs from a local copy.

## Assessing a held-out feature file

Pass two UTF-8 CSVs of model-ready numeric features with one record per line. Holdout headers can differ in order and case. Numbers with thousands separators must be quoted.

```sh
Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 1
```

```text
training_rows=12
holdout_rows=8
features=3
leading_directions=1
noise_variance=1
retained_rank=3
max_angle_degrees=47.1960163095
empirical_noise_risk=0.381136960095
empirical_noise_risk_upper=1.19326712004
```

The last argument above is `k` and requires `2 * k <= retained_rank`. An optional fourth argument sets the training-noise variance (default `1`).
The angle is measured in the retained training space and is `NA` at a tied leading cutoff. The two-level upper bound applies to training-noise risk on the supplied holdout second moment.

## Limits

- The result is for the noise term of the risk with a fixed training design and fixed test eigenvalues. Bias from a misspecified model is separate.
- It is a worst case over rotations within the angle. A typical rotation of the same size does less harm.
- The angle limit has to come from somewhere. The repository shows one way to choose it from data, on the UCI wine quality data.

The method, the proofs and the validation runs are in [docs/results.md](docs/results.md) and [paper/technical-note.md](paper/technical-note.md).

## Tests

```sh
make test
```

This needs R and Node.js. MIT license. The wine data have their own terms in [data/README.md](data/README.md).

Developed with AI coding assistants under the author's direction.
