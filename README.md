# angle-budget

If you use minimum-norm linear regression, this tool shows how much training noise affects predictions on a new batch and how a change in the main feature directions can raise that variance.

## Install

Install R and run these commands from a terminal.

```sh
git clone https://github.com/ByronLi0207/angle-budget
cd angle-budget
```

## Assess a held-out feature file

```sh
Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 1
```

```text
Average prediction variance from training noise is 0.381136960095 on these holdout rows (squared response units).
The upper bound for that training-noise contribution on these rows is 1.19326712004 in squared response units.
The largest angle between leading directions in the retained training space is 47.1960163095 degrees.
See README.md for how to interpret these results. Use --details for all fields.
```

The first line gives the average variance from training noise on the supplied rows.
The second gives a conservative bound in the same units.
The angle measures how far the leading holdout direction tilts from the leading
training direction within the retained training space.

## More commands

Run the shell commands from the cloned folder. The R expressions follow the
setup in the [R example](docs/usage.md#calculate-risk-in-r).

| Task | Command | How to use it |
| --- | --- | --- |
| Show the numbers behind the holdout summary | `Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 1 --details` | [Read the fields](docs/usage.md#read-the-holdout-fields) |
| Choose the direction count and noise variance | `Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 1 2` | [Set the angle inputs](docs/usage.md#choose-the-direction-count-and-noise-variance) |
| Compare a holdout with a normal batch and check a limit | `Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv --baseline examples/line-baseline.csv --limit 0.3` | [Compare batches](docs/usage.md#compare-a-holdout-with-a-normal-batch) |
| Set the noise variance for a batch comparison | `Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 2 --baseline examples/line-baseline.csv` | [Set comparison inputs](docs/usage.md#set-the-noise-variance-for-a-comparison) |
| Show comparison fields as key-value pairs | `Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv --baseline examples/line-baseline.csv --limit 0.3 --details` | [Read key-value output](docs/usage.md#read-the-comparison-fields) |
| Read the comparison in another program | `Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv --baseline examples/line-baseline.csv --limit 0.3 --json` | [Read JSON output](docs/usage.md#read-the-comparison-fields) |
| See command help | `Rscript --vanilla scripts/assess-shift.R --help` or `Rscript --vanilla scripts/assess-shift.R -h` | [Get help](docs/usage.md#get-command-help) |
| Try the formula in a browser | Open `docs/index.html` | [Use the local demo](docs/usage.md#try-the-formula-in-a-browser) |
| Set up the rotation calculation in R | `R --vanilla`, then `source("R/angle-budget.R")`, `x <- diag(c(4, 2, 1, 0.5))`, `fit <- design_spectrum(x)` and `terms <- risk_components(fit, k = 1, low = 0.02)` | [Set up the R example](docs/usage.md#calculate-risk-in-r) |
| Read the risk with no rotation | `terms$aligned` | [Read the aligned risk](docs/usage.md#calculate-risk-in-r) |
| Find the risk at a given angle | `angle_risk(terms, degrees = 5)` | [Calculate the risk](docs/usage.md#calculate-risk-in-r) |
| Find the angle that reaches a risk target | `crossing_angle(terms, target = 2 * terms$aligned)` | [Find the crossing angle](docs/usage.md#calculate-risk-in-r) |
| Run the tests | `make test` | [Check the prerequisites](docs/usage.md#run-tests-and-rebuild-the-study) |
| Rebuild the study tables and figures | `make reproduce` | [Reproduce the study](docs/usage.md#run-tests-and-rebuild-the-study) |

## Input format

- Supply the numeric design matrices as UTF-8 CSVs with headers and one record per line.
- Use the training units, centering, scaling, and encoding for all batches.
- Include the same intercept column if the model used one.
- Match feature names after trimming spaces and ignoring case. Column order can differ.
- Resolve missing values and quote numbers with thousands separators, such as `"1,024.5"`.

## Limits and assumptions

- The tool uses the minimum-norm fit and its default singular-value cutoff.
- Training errors are independent with a common variance. The default variance is `1`.
- Choose a positive integer `k` for the angle. At least `2 * k` directions must survive the cutoff.
- The angle covers the retained training space. Unresolved directions allow angles up to 90 degrees in the bound.
- The two-level bound applies to training-noise variance on the supplied holdout rows.
  Use measured prediction errors to make decisions about future batches and total error.

See [CSV preparation](docs/usage.md#prepare-the-feature-csvs) and [batch comparison](docs/usage.md#compare-a-holdout-with-a-normal-batch) for column rules in both modes.

## Tests

Tests need R, Node.js and Make.

```sh
make test
```

The code is MIT licensed. UCI Wine Quality data (DOI `10.24432/C56S3T`) are licensed CC BY 4.0. [Data source, citation and license](data/README.md)

Developed with AI coding assistants under the author's direction.
