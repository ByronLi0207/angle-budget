# angle-budget

If you use minimum-norm linear regression, this tool shows how much training noise affects predictions on a new batch and how a change in the main feature directions can raise that variance.

[Open the formula demo](https://byronli0207.github.io/angle-budget/).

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

The `1` after the two CSV paths selects one leading direction (`K`). The optional fourth argument sets the training-noise variance, which defaults to `1`. With `--baseline`, an optional number after the two CSV paths sets the training-noise variance, as `144` does in the row-report command below.

```text
Average prediction variance from training noise is 0.381136960095 on these holdout rows (squared response units).
The upper bound for that training-noise contribution on these rows is 1.19326712004 in squared response units.
The largest angle between leading directions in the retained training space is 47.1960163095 degrees.
See README.md for how to interpret these results. Use --details for all fields.
```

See [how to read the holdout report](docs/usage.md#read-the-holdout-fields).

## More commands

Run these from the cloned repository root.

| Task | Command |
| --- | --- |
| [Compare batches](docs/usage.md#compare-a-holdout-with-a-normal-batch) | `Rscript scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv --baseline examples/line-baseline.csv` |
| [Compare bike-share weather batches](docs/case-bike-sharing.md#run-the-comparison) | `Rscript scripts/assess-shift.R examples/bikes-training.csv examples/bikes-adverse.csv --baseline examples/bikes-clear.csv` |
| [Save a row report](docs/usage.md#save-a-row-report) | `Rscript --vanilla scripts/assess-shift.R examples/demand-training.csv examples/demand-promo.csv 144 --baseline examples/demand-regular.csv --keys week_start,store_id,sku --response-unit packs --rows row-review.csv` |
| [Build a weekly forecast report](docs/usage.md#build-a-weekly-forecast-report) | `Rscript scripts/assess-shift.R --weekly-report examples/weekly-rows.csv examples/weekly-outcomes.csv weekly.md` |
| [Read the holdout fields](docs/usage.md#read-the-holdout-fields) | `Rscript scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 1 --details` |

The bundled row and weekly examples use different keys. For your own data, see [how to join a row report to forecasts and actuals and export a CSV for Excel](docs/usage.md#build-a-weekly-forecast-report), [run both steps with one set of files](docs/usage.md#run-the-weekly-handoff-from-start-to-finish), [split weekly errors by availability](docs/usage.md#split-weekly-errors-by-availability), or [export model matrices from a saved R fit](docs/usage.md#export-model-matrices-from-a-saved-r-fit).

See the [usage guide](docs/usage.md) for full commands and sample output.

## Input format

See [how to prepare the feature CSVs](docs/usage.md#prepare-the-feature-csvs).

## Limits and assumptions

See the [assumptions for the angle and risk bound](docs/usage.md#choose-the-direction-count-and-noise-variance).

## Tests

Tests need R, Node.js and Make.

```sh
make test
```

The code is MIT licensed. UCI Wine Quality data (DOI `10.24432/C56S3T`) are licensed CC BY 4.0. [Data source, citation and license](data/README.md)

Developed with AI coding assistants under the author's direction.
