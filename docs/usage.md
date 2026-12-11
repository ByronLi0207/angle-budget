# Use angle-budget

Follow the [installation steps](../README.md#install) and run the commands from the cloned folder. The [holdout example](../README.md#assess-a-held-out-feature-file) shows the default report.

## Prepare the feature CSVs

- Use the actual numeric design matrices from the model. Apply the training units, centering, scaling and encoding to each file. Include the same intercept column if the model used one.
- Keep only numeric feature columns in the training file. The holdout and any baseline must contain the same features. Feature names match after trimming spaces and ignoring case. Column order can differ.
- Without `--baseline`, remove metadata from the holdout file. With `--baseline`, the holdout and baseline may keep extra columns. Use `--rows` and `--keys` to include selected metadata in the row report.
- Use UTF-8 CSVs with headers and one record per line. Match each row's field count to the header, including empty fields at the end. The reader ignores unnamed trailing columns whose values are all blank. Resolve missing feature values. A blank data line in a one-column CSV is a missing value.
- Use decimal points and quote numbers with thousands commas, such as `"1,024.5"`.

## Check a batch with a saved R fit

Save a full-rank `lm` or `glm` with `saveRDS()`, then pass it and the original batch CSV to `--fit`. Use a fit you trust, supply the units used by its formula, and fit text categories as named columns. The reader uses exact headers first, then unambiguous aliases such as `Promotion` for `promo`. It reports the selected columns, skips extra fields, reads `TRUE`/`FALSE` and `pass`/`fail` as 1/0 for binary predictors, and reads `15%` as `0.15` for numeric predictors. For a named `Date` predictor, keep the fit's model frame and export dates as `YYYY-MM-DD`.

With `--baseline`, the first line compares mean fitted-response variances and counts promotion rows above the largest regular row variance, or above your `--limit`. Values that differ only by floating-point roundoff count as ties. The table pairs each row's variance with its response-scale `predict(..., se.fit = TRUE)` standard error.

```sh
Rscript --vanilla -e 'd <- read.csv("examples/model-training.csv"); saveRDS(lm(sales_packs ~ lag_sales_packs + price_cad + endcap_days + store_traffic_k + planned_promo + category, data = d), "raw-fit.rds")'
Rscript --vanilla scripts/assess-shift.R --fit raw-fit.rds examples/model-promotion.csv --baseline examples/model-regular.csv --keys store_id,sku
```

```text
Promotion batch variance is 0.844691642882x regular. Flag 1 of 12 promotion rows above 198.622794711 (regular maximum).
```

The first table row is store `002`, SKU `OAT-1KG`, with variance `214.0327927502719` and standard error `14.62985962852248`.

Add `--include-mean` to show `Predicted mean` in the table and in the CSV from `--rows`. This value is in the response units, such as boardings for a Poisson model.

```sh
work=$(mktemp -d)
Rscript --vanilla -e 'd <- data.frame(event_flag = rep(0:1, each = 3), boardings = c(18, 20, 22, 32, 35, 38)); saveRDS(glm(boardings ~ event_flag, data = d, family = poisson()), commandArgs(TRUE)[1L])' "$work/boarding-fit.rds"
printf '%s\n' 'Route ID,Event Flag' '007,1' > "$work/service.csv"
Rscript --vanilla scripts/assess-shift.R --fit "$work/boarding-fit.rds" "$work/service.csv" --keys 'Route ID' --include-mean --rows "$work/service-review.csv"
```

Route `007` has a predicted mean of about 35 boardings.

Add `--include-flags` with `--baseline` or `--limit` to show `Above variance limit` in the table and CSV. The Yes/No values use the same threshold and tie rule as the headline count.

```sh
work=$(mktemp -d)
Rscript --vanilla -e 'd <- data.frame(traffic_mbps = c(10, 20, 30, 40), latency_ms = c(19, 20, 25, 34)); saveRDS(lm(latency_ms ~ traffic_mbps, d), commandArgs(TRUE)[1L])' "$work/latency-fit.rds"
printf '%s\n' 'Cell ID,Traffic Mbps' '0071,30' '0094,50' > "$work/current.csv"
printf '%s\n' 'Traffic Mbps' '20' '30' > "$work/reference.csv"
Rscript --vanilla scripts/assess-shift.R --fit "$work/latency-fit.rds" "$work/current.csv" --baseline "$work/reference.csv" --keys 'Cell ID' --include-flags --rows "$work/latency-review.csv"
```

At the reference maximum of `2.4` square milliseconds, cell `0071` is marked `No` and cell `0094` is marked `Yes`.

For comma-delimited measurement exports with decimal commas, add `--decimal-comma` for both saved-fit batches. Quote values that contain commas, as in `"1,234"` for `1.234`, include digits after the decimal comma, and export without thousands separators.

```sh
work=$(mktemp -d)
Rscript --vanilla -e 'd <- data.frame(probe_reading = 1:4, measured_mm = c(13, 13, 15, 19)); saveRDS(lm(measured_mm ~ probe_reading, d), commandArgs(TRUE)[1L])' "$work/inspection-fit.rds"
printf '%s\n' 'Lot ID,Probe Reading' '0008,"1,234"' > "$work/inspection.csv"
Rscript --vanilla scripts/assess-shift.R --fit "$work/inspection-fit.rds" "$work/inspection.csv" --keys 'Lot ID' --decimal-comma
```

The batch mean prediction variance is `1.1411024` square millimeters for lot `0008`.

For semicolon-delimited exports, add `--semicolon` for both saved-fit batch files. Combine it with `--decimal-comma` for comma decimals and quote text fields that contain semicolons. The output from `--rows` uses commas.

```sh
work=$(mktemp -d)
Rscript --vanilla -e 'd <- data.frame(probe_signal = 1:4, reference_ntu = c(4, 4, 6, 10)); saveRDS(lm(reference_ntu ~ probe_signal, d), commandArgs(TRUE)[1L])' "$work/turbidity.rds"
printf '%s\n' 'Sample ID;Probe Signal;Note' '0042;4,25;"Dilution checked; replicate passed"' > "$work/turbidity.csv"
Rscript --vanilla scripts/assess-shift.R --fit "$work/turbidity.rds" "$work/turbidity.csv" --keys 'Sample ID' --semicolon --decimal-comma --include-mean
```

Sample `0042` has a predicted mean of `9.5` NTU and a mean-response variance of `1.725` square NTU.

For a named `POSIXct` predictor, keep the fit's model frame and use timestamps with `Z` or a signed `HH:MM` offset, with optional fractional seconds. A timestamp selected with `--keys` keeps its original text in the report.
Add `--rows FILE.csv` to save the displayed batch rows with their keys, variances, and standard errors. Import identifier and timestamp columns as Text to preserve their spelling.

This probe logger records local time and the reference file records the same instant in UTC.

```sh
work=$(mktemp -d)
Rscript --vanilla - "$work" <<'RS'
folder <- commandArgs(TRUE)[1L]
start <- as.POSIXct("2026-12-08 07:30:00", tz = "UTC")
calibration <- data.frame(observed_at = start + 0:3 * 900, drift_c = c(0.1, 0.1, 0.3, 0.7))
saveRDS(lm(drift_c ~ observed_at, calibration), file.path(folder, "drift-fit.rds"))
writeLines(c("Probe ID,Observed At", "0042,2026-12-08T00:07:30.500-08:00"), file.path(folder, "logger.csv"))
writeLines(c("observed_at", "2026-12-08T08:07:30.500Z"), file.path(folder, "reference.csv"))
RS
Rscript --vanilla scripts/assess-shift.R --fit "$work/drift-fit.rds" "$work/logger.csv" --baseline "$work/reference.csv" --keys 'Probe ID,Observed At' --include-mean --include-flags --rows "$work/drift-review.csv"
```

```csv
"Row","Probe ID","Observed At","Prediction variance","predict() se.fit","Predicted mean","Above variance limit"
1,"0042","2026-12-08T00:07:30.500-08:00",0.009004445678167298,0.094891757693528353,0.5001111111397524,"No"
```

## Export model matrices from a saved R fit

Use a saved full-rank, unweighted `lm` with one numeric response and residual degrees of freedom. Save it with `saveRDS(fit, "demand-fit.rds")`. Keep the fitted model frame (the `lm` default) or set `x = TRUE` when fitting. Use the same formula and factor levels for both batches, with factors as named input columns. Built-in formula terms such as interactions and `poly()` reuse the information from the fit. Use a fit from a source you trust.

Save the training settings as a CSV with `column,center,scale,unit`. Each listed predictor uses `(value - center) / scale`. Use one row per numeric predictor you centered or scaled before fitting. To record the original unit of an unscaled predictor, use center `0` and scale `1`. A file with just the header works when the fit needs no preprocessing outside its formula. Keep the raw predictor names in both batch CSVs. Put the original identifiers in `--keys`. Key values, including dates and leading zeros, travel as text.

The bundled synthetic grocery example has 48 training rows and two 12-row batches. Sales are in packs, prices are in CAD, display time is in days and traffic is in thousands of visits. The first command fits the example and saves its training settings. Run both commands from the repository root.

```sh
Rscript --vanilla examples/fit-demand-model.R
Rscript --vanilla scripts/assess-shift.R --export-model demand-fit.rds demand-preprocessing.csv examples/model-promotion.csv examples/model-regular.csv demand-design.tar.gz --keys week_start,store_id,sku --response-unit packs
```

```text
Residual variance is 188.7790372549626 (packs)^2.
Exported 48 training, 12 promotion, and 12 regular rows with 7 model columns.
Wrote model export to demand-design.tar.gz.
```

The bundle contains `training.csv`, `promotion.csv`, `regular.csv`, and `fit-summary.md`. The summary records the source files, units, training settings, and residual variance. Each CSV keeps the fitted model column order. The promotion and regular CSVs also keep the selected keys. Import the key columns as Text in Excel to preserve their spelling.

The design CSVs and printed residual variance use up to 17 significant digits as needed to preserve values for the row report. The preprocessing table shows up to 12 significant digits. Use the original preprocessing CSV to repeat the scaling.

Extract the bundle and pass the printed variance to the row report. Use the value printed for your own fit.

```sh
mkdir -p demand-design
tar -xzf demand-design.tar.gz -C demand-design
Rscript --vanilla scripts/assess-shift.R demand-design/training.csv demand-design/promotion.csv 188.7790372549626 --baseline demand-design/regular.csv --keys week_start,store_id,sku --response-unit packs --rows demand-variances.csv
```

The first promotion row in `demand-variances.csv` has `9/21/2026`, `002`, and `OAT-1KG`, with a training-noise variance of `214.03279275` packs squared.

## Choose the direction count and noise variance

- The third argument, `k`, is the positive integer number of leading directions to compare. Start with `1` for one main direction. The tool needs at least `2 * k` singular directions above its default SVD cutoff.
- The fourth argument is the training-noise variance in squared response units. It must be finite and nonnegative and defaults to `1`. The calculation assumes independent training errors with the same variance.
- The tool uses the minimum-norm fit with its default singular-value cutoff. Ridge and fits using a different cutoff can have different risks.
- The retained training space is the set of feature directions the fit keeps after applying its singular-value cutoff. The angle measures changes only within that space. It can be zero even when the holdout shifts in directions outside that space. In the [batch comparison](#compare-a-holdout-with-a-normal-batch), "feature energy outside the retained training space" means the share of squared feature values outside that space.
- If the last selected direction and the next one are nearly tied in strength in either the training or holdout data, the bound allows angles up to 90 degrees.
- The upper value is a conservative bound on prediction variance from training noise on these holdout rows. It uses two levels of average squared feature values, one for the leading directions and one for the rest. Both risk values are in squared response units. Use measured prediction errors to judge total error or performance on future batches.
- Both modes stop when nearly dependent training directions make the retained space after the cutoff too uncertain to report risk.

Keep one leading direction and set the training-noise variance to 2.

```sh
Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 1 2
```

```text
Average prediction variance from training noise is 0.762273920191 on these holdout rows (squared response units).
The upper bound can be loose. It is 2.38653424008 squared response units on these rows.
The largest angle between leading directions in the retained training space is 47.1960163095 degrees.
See README.md for how to interpret these results. Use --details for all fields.
```

## Read the holdout fields

The default report gives the average prediction variance from training noise on the holdout rows. The second line gives a conservative bound in the same units. The angle measures the tilt between the leading training and holdout directions within the retained training space.

Use `--details` to print each field on its own `name=value` line.

```sh
Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 1 --details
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

## Compare a holdout with a normal batch

The example uses a synthetic normal batch. The [Bike Sharing case](case-bike-sharing.md#run-the-comparison) compares real weather batches.

```sh
Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv --baseline examples/line-baseline.csv --limit 0.3
```

```text
Average prediction variance from training noise is 0.381136960095 on the holdout and 0.223298848815 on the baseline (difference 0.15783811128 in squared response units, ratio 1.70684695473).
Holdout training-noise risk exceeds the limit of 0.3.
Holdout feature energy outside the retained training space is 0%.
Row counts are 12 for training, 8 for holdout, and 8 for baseline.
```

The first two paths are the training and holdout CSVs. After them, you can give the noise variance (default `1`). Omit `k` in this mode.

`--limit` compares holdout risk to a limit in squared response units. An equal risk is reported as at or below the limit. If a small difference is within rounding error, the comparison reports that it cannot decide. The comparison still exits with status 0.

### Set the noise variance for a comparison

Set the training-noise variance to 2 and leave the limit unset.

```sh
Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 2 --baseline examples/line-baseline.csv
```

```text
Average prediction variance from training noise is 0.762273920191 on the holdout and 0.44659769763 on the baseline (difference 0.315676222561 in squared response units, ratio 1.70684695473).
Holdout feature energy outside the retained training space is 0%.
Row counts are 12 for training, 8 for holdout, and 8 for baseline.
```

### Read the comparison fields

Choose either `--details` for key-value diagnostics or `--json` for one record with both risks, holdout minus baseline, holdout divided by baseline, the limit result and both outside-energy fractions. The fractions use the model's feature units and range from 0 to 1. JSON uses `null` for a zero-energy batch's fraction, an unavailable ratio, an unset limit and an unavailable verdict. The key-value format uses `NA` for the same fields. A zero baseline risk makes the ratio unavailable.

```sh
Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv --baseline examples/line-baseline.csv --limit 0.3 --details
```

```text
holdout_noise_risk=0.381136960095
baseline_noise_risk=0.223298848815
noise_risk_difference=0.15783811128
noise_risk_ratio=1.70684695473
limit=0.3
exceeds_limit=true
holdout_outside_energy_fraction=0
baseline_outside_energy_fraction=0
retained_rank=3
training_rows=12
holdout_rows=8
baseline_rows=8
features=3
noise_variance=1
```

```sh
Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv --baseline examples/line-baseline.csv --limit 0.3 --json
```

```text
{"holdout_noise_risk":0.38113696009549025,"baseline_noise_risk":0.2232988488151634,"noise_risk_difference":0.15783811128032685,"noise_risk_ratio":1.7068469547327494,"limit":0.29999999999999999,"exceeds_limit":true,"holdout_outside_energy_fraction":0,"baseline_outside_energy_fraction":0,"retained_rank":3,"training_rows":12,"holdout_rows":8,"baseline_rows":8,"features":3,"noise_variance":1}
```

## Save a row report

Use the bundled `examples/demand-*.csv` files for this example. They model weekly pack sales. The lag is in packs, and the planned promotion flag is 0 or 1. This example supplies a training-noise variance of 144 packs squared.

```sh
Rscript --vanilla scripts/assess-shift.R examples/demand-training.csv examples/demand-promo.csv 144 --baseline examples/demand-regular.csv --keys week_start,store_id,sku --response-unit packs --rows row-review.csv
```

```text
Average prediction variance from training noise is 62.568 on the holdout and 37.8 on the baseline (difference 24.768 in (packs)^2, ratio 1.65523809524).
Wrote row report to row-review.csv.
Training noise variance is 144. Retained rank is 3.
```

The CSV keeps the units with the row values for sharing or joining. Its first two lines look like this.

```csv
"week_start","store_id","sku","Comparison group","Prediction variance from training noise","Variance units"
"2026-10-05","S01","SKU-02","holdout",56.736,"(packs)^2"
```

Change the output path to `row-review.md` for a table you can paste into a note.

Variance units are (packs)^2. Training noise variance is 144. Retained rank is 3.

| week\_start | store\_id | sku | Comparison group | Prediction variance from training noise |
| --- | --- | --- | --- | --- |
| 2026-10-05 | S01 | SKU-02 | holdout | 56.736 |
| 2026-10-12 | S03 | SKU-04 | holdout | 68.4 |
| 2026-10-05 | S02 | SKU-02 | baseline | 37.296 |
| 10/12/2026 | S03 | SKU-05 | baseline | 38.304 |

- List the key columns in `--keys` in the order you want them in the report. Keep those columns in both batch files. Header matching ignores case and surrounding spaces. Key values stay as text, including the original date spellings and any leading zeros.
- Here `holdout` means promotion and `baseline` means regular. The report lists holdout rows first and keeps input order within each batch. Join on the original keys to look up actual sales or forecast errors.
- The variance uses the default minimum-norm cutoff. Without `--response-unit`, the unit label is `squared response units`. Add `--details` to see the batch counts and outside-energy fractions.
- CSV uses UTF-8 with a byte order mark. When importing into a spreadsheet, set the keys to Text to keep their exact spelling.

### Build a weekly forecast report

Use the bundled `examples/weekly-rows.csv` and `examples/weekly-outcomes.csv` together. The demand example above uses a separate set of keys. The weekly files cover 72 synthetic rows across two weeks, six stores, and six SKUs. The rows file is a saved row report. The outcomes file has forecasts and actual sales in packs.

```sh
Rscript --vanilla scripts/assess-shift.R --weekly-report examples/weekly-rows.csv examples/weekly-outcomes.csv weekly-review.md
```

```text
Highest RMSE is 47.5955179963 packs (Baseline, 2026-11-30) across 72 matched rows.
Wrote weekly report to weekly-review.md.
```

The `Group` column shows `Holdout` for the batch being checked and `Baseline` for the reference batch supplied with `--baseline`.

The report lists the input files, units, and list size above the tables. Markdown tables show up to one decimal place. RMSE is in packs and average training-noise variance is in packs squared. Net error is 100 times the total signed error divided by total actuals for each week and group. With positive total actuals, positive net error means overforecasting. WAPE is 100 times the sum of absolute errors divided by total actuals for that week and group. WAPE needs positive total actuals. `NA` marks an undefined percentage.

| week\_start | Group | Rows | Average training-noise variance | RMSE | Net error (%) | WAPE (%) |
| --- | --- | --- | --- | --- | --- | --- |
| 2026-11-23 | Holdout | 18 | 29.7 | 27.3 | -0.3 | 1.7 |
| 2026-11-23 | Baseline | 18 | 6.4 | 36.3 | -0.6 | 3.1 |
| 2026-11-30 | Holdout | 18 | 34.1 | 18.6 | -0.1 | 1.5 |
| 2026-11-30 | Baseline | 18 | 6 | 47.6 | 0.8 | 4.2 |

**Largest errors** ranks by absolute error and shows forecast minus actual. The first row is `2026-11-30`, `002`, `SKU-COFFEE-340G` at +132 packs. The first row under **Largest variances** is `11/30/2026`, `019`, `SKU-PASTA-500G` at 69 packs squared. Each list covers the full export, with up to 10 rows. Add `--top N` to change the size. Ties follow the order in the row report.

- For your own data, make the first CSV with `--rows row-review.csv --keys week_start,store_id,sku --response-unit packs` in the batch comparison above. Use the actual batch headers in `--keys`, for example `--keys 'Week Start,Store ID,SKU'`. Export `forecast_packs` and `actual_packs` for the same keys in the second CSV. Keep one row per key in each file. Restore missing forecasts or actuals from the source, or omit that key from both CSVs.
- Headers can differ in case and surrounding spaces. Weekly inputs also accept `Week Start`, `Store ID`, `Forecast Packs`, and `Actual Packs`. Dates can use `YYYY-MM-DD`, `YYYY/MM/DD`, or month-first `M/D/YYYY`. Use `--outcomes-day-first` when the outcomes export uses `D/M/YYYY`, so `07/12/2026` means December 7. Use year-first dates for any mix of month-first and day-first source dates in the same file. Store and SKU codes match as case-sensitive text after trimming outer spaces. The lists keep the original keys from the row report.

Use a `.csv` output path for an Excel import. Each matched key has one row with its group, forecast, actual, signed error, variance, and variance units. The CSV keeps the row report order and includes every match. Import the three key columns as Text to preserve leading zeros and date spellings.

```sh
Rscript --vanilla scripts/assess-shift.R --weekly-report examples/weekly-rows.csv examples/weekly-outcomes.csv weekly-review.csv
```

```csv
"week_start","store_id","sku","Group","forecast_packs","actual_packs","error_packs","Training-noise variance","Variance units"
"11/23/2026","002","SKU-COFFEE-340G","Holdout",678,653,25,27.4530682675,"(packs)^2"
```

To try a day-first outcomes export with the same rows, rewrite the two month-first dates in the bundled outcomes.

```sh
work=$(mktemp -d)
sed -e 's/^"11\/23\/2026"/"23\/11\/2026"/' -e 's/^"11\/30\/2026"/"30\/11\/2026"/' examples/weekly-outcomes.csv > "$work/uk-outcomes.csv"
Rscript --vanilla scripts/assess-shift.R --weekly-report examples/weekly-rows.csv "$work/uk-outcomes.csv" "$work/uk-review.csv" --outcomes-day-first
```

The report matches 72 rows. The highest RMSE is 47.6 packs (Baseline, 2026-11-30), rounded to one decimal place.

When a finalized-count export contains only part of the row report, add `--outcomes-subset` to report those keys and show coverage in the terminal and Markdown. Every outcome must still match a unique row report key and provide both counts.

```sh
work=$(mktemp -d)
Rscript --vanilla scripts/assess-shift.R examples/demand-training.csv examples/demand-promo.csv 144 --baseline examples/demand-regular.csv --keys week_start,store_id,sku --response-unit packs --rows "$work/rows.csv"
head -n 2 examples/demand-outcomes.csv > "$work/finalized-counts.csv"
Rscript --vanilla scripts/assess-shift.R --weekly-report "$work/rows.csv" "$work/finalized-counts.csv" "$work/finalized-review.md" --outcomes-subset
```

The example reports `Matched 1 of 4 row report keys. Excluded 3 without outcomes.`

### Run the weekly handoff from start to finish

These four `examples/demand-*.csv` files are synthetic. The design files use the same features as the row report example. `examples/demand-outcomes.csv` adds forecasts and actual sales in packs, stockout hours, and forecast run IDs for those four keys.

```sh
Rscript --vanilla scripts/assess-shift.R examples/demand-training.csv examples/demand-promo.csv 144 --baseline examples/demand-regular.csv --keys week_start,store_id,sku --response-unit packs --rows row-review.csv
Rscript --vanilla scripts/assess-shift.R --weekly-report row-review.csv examples/demand-outcomes.csv weekly.md --keep-columns stockout_hours,forecast_run_id
```

```text
Average prediction variance from training noise is 62.568 on the holdout and 37.8 on the baseline (difference 24.768 in (packs)^2, ratio 1.65523809524).
Wrote row report to row-review.csv.
Training noise variance is 144. Retained rank is 3.
Highest RMSE is 27 packs (Holdout, 2026-10-05) across 4 matched rows.
Wrote weekly report to weekly.md.
```

The largest error was 27 packs on a holdout row with 18 stockout hours. The first row in **Largest errors** shows the keys and forecast run.

| week\_start | Group | store\_id | sku | Signed error | Stockout hours | Forecast run ID |
| --- | --- | --- | --- | --- | --- | --- |
| 2026-10-05 | Holdout | S01 | SKU-02 | 27 | 18 | RUN-2026-10-02 |

For a handoff with every row, use a CSV path in the second command.

```sh
Rscript --vanilla scripts/assess-shift.R --weekly-report row-review.csv examples/demand-outcomes.csv weekly.csv --keep-columns stockout_hours,forecast_run_id
```

```csv
"week_start","store_id","sku","Group","forecast_packs","actual_packs","error_packs","Training-noise variance","Variance units","Stockout hours","Forecast run ID"
"2026-10-05","S01","SKU-02","Holdout",178,151,27,56.736,"(packs)^2","18","RUN-2026-10-02"
```

List the outcomes columns to keep in `--keep-columns`, separated by commas. Names match after trimming spaces and ignoring case. The report copies their values as text in the order you list them. A selected column is omitted from a table when every value in that table is blank. For Excel, import keys and run IDs as Text to preserve leading zeros.

### Split weekly errors by availability

This example pairs the saved variance rows in `examples/weekly-rows.csv` with 72 synthetic grocery forecasts in `examples/synthetic-availability-outcomes.csv`. Sales are in packs. The outcomes file also has availability, hours out of stock, and the forecast run ID.

```sh
Rscript --vanilla scripts/assess-shift.R --weekly-report examples/weekly-rows.csv examples/synthetic-availability-outcomes.csv availability-review.md --group-by availability --holdout-label Promotion --baseline-label Regular --keep-columns stockout_hours,forecast_run_id
```

```text
Highest RMSE is 147.619631335 packs (Promotion, 2026-11-30) across 72 matched rows.
Wrote weekly report to availability-review.md.
```

The weekly breakdown shows one row for each availability value within a week and batch. These are the two promotion rows for the week of November 30. RMSE is in packs.

| Week | Group | Availability | Rows | RMSE | WAPE (%) |
| --- | --- | --- | --- | --- | --- |
| 2026-11-30 | Promotion | Stockout | 4 | 311.4 | 31.8 |
| 2026-11-30 | Promotion | In stock | 14 | 17.9 | 1.5 |

Start with the stockout rows. The first ranked error keeps the original date, store, and SKU along with the stockout hours and forecast run.

| week\_start | Group | store\_id | sku | Signed error | Stockout hours | Forecast run ID | Availability |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 11/30/2026 | Promotion | 002 | SKU-OAT-1KG | 367 | 34 | RUN-2026-11-27 | Stockout |

- Set `--group-by` to one column from the outcomes CSV. Quote the name if it contains spaces. Values are treated as case-sensitive text after trimming outer spaces. Fill blank values with a category such as `Unknown`. WAPE is `NA` when total actual sales for that subgroup are zero or negative.
- Use `--holdout-label` and `--baseline-label` to name the batches in the report and terminal output. Quote labels that contain spaces.
- Use a `.csv` output path for a UTF-8 Excel handoff with the selected column and batch labels on each matched row. Import the original keys as Text to preserve leading zeros and date spellings.

### Save the weekly summary for Excel

Add `--summary` to write weekly totals as CSV. With `--group-by availability`, each row covers one week, batch, and availability value. Without `--group-by`, each row covers a week and batch. The terminal names the level used to find the highest RMSE.

```sh
Rscript --vanilla scripts/assess-shift.R --weekly-report examples/weekly-rows.csv examples/synthetic-availability-outcomes.csv weekly-summary.csv --group-by availability --holdout-label Promotion --baseline-label Regular --summary
```

```text
Highest RMSE by week, batch, and Availability is 311.359117419 packs (Promotion, Stockout, 2026-11-30), based on 4 of 72 matched rows.
Wrote weekly summary to weekly-summary.csv.
```

```csv
"Week","Batch","Availability","Rows","RMSE (packs)","WAPE (%)"
"2026-11-30","Promotion","Stockout",4,311.359117419,31.8251928021
```

The CSV orders weeks and batches, then lists each week's subgroup values in their first matched order. WAPE is `NA` when the total actuals for a row are zero or negative.

## Get command help

Both commands print the usage below and exit with status 0. Invalid arguments or data exit with status 1.

```sh
Rscript --vanilla scripts/assess-shift.R --help
Rscript --vanilla scripts/assess-shift.R -h
```

```text
Estimate prediction variance from training noise on holdout features.

Usage: Rscript --vanilla scripts/assess-shift.R TRAIN.csv HOLDOUT.csv K [NOISE_VARIANCE] [--details]
Compare: Rscript --vanilla scripts/assess-shift.R TRAIN.csv HOLDOUT.csv [NOISE_VARIANCE] --baseline FILE [--limit VALUE] [--details | --json]
Check a saved fit: Rscript --vanilla scripts/assess-shift.R --fit FIT.rds BATCH.csv [--baseline REGULAR.csv] [--limit VALUE] [--keys COL1,COL2]
Export a saved fit: Rscript --vanilla scripts/assess-shift.R --export-model FIT.rds PREPROCESS.csv PROMOTION.csv REGULAR.csv BUNDLE.tar.gz --keys COL1,COL2 --response-unit UNIT
Weekly report: Rscript --vanilla scripts/assess-shift.R --weekly-report ROWS.csv OUTCOMES.csv REPORT [OPTIONS]
Example: Rscript --vanilla scripts/assess-shift.R examples/line-training.csv examples/line-holdout.csv 1

Supply the actual numeric design matrices as UTF-8 CSVs with headers.
Use the units, centering, scaling and encoding from training in both files,
and include the intercept column if the model uses one.
Use decimal points and quote numbers with thousands commas, such as "1,024.5".

This calculation uses minimum-norm least squares with the default
singular-value cutoff. Ridge and a different cutoff can give different risk.
Use K = 1 to compare the strongest direction in each file. Use a larger K
to compare more leading directions.
K must be a positive integer and 2 * K cannot exceed the retained rank.

NOISE_VARIANCE is finite and nonnegative (default 1) in squared response
units in either mode. Training noise is assumed independent with common variance.
The angle is measured in the retained training space. The upper bound
covers the training-noise risk for the observed holdout second moment.

Comparison uses the training feature columns in both batches and skips
extra columns in the holdout and baseline. Omit K in comparison mode.
Use --rows FILE.csv or --rows FILE.md with --keys COL1,COL2 to save
per-row variances with the listed key columns from both batches.
Use --response-unit UNIT to label squared units (for example, packs).
--fit reads a saved lm or glm and raw predictors in the units used to fit it.
With --baseline, it flags rows above the highest regular variance unless --limit is set.
--export-model saves three design CSVs and residual variance in one bundle.
See the usage guide for the saved fit and preprocessing file.
--weekly-report joins saved row variances to forecasts and actuals in packs.
Use .md for a summary and rankings or .csv for all matched rows.
Add --summary for weekly totals by batch in a CSV, split by --group-by if set.
--top sets the size of each Markdown ranking (default 10).
--keep-columns adds selected outcomes columns to the CSV or rankings.
--group-by COLUMN adds a weekly breakdown by an outcomes column to Markdown.
CSV keeps that column on each matched row.
--holdout-label LABEL and --baseline-label LABEL name the two batches.
The default labels are Holdout and Baseline.
--limit compares the holdout risk to a finite nonnegative variance.
--json prints one comparison record with all fields.

Use --details for key=value diagnostics. See README.md for limits.
```

## Try the formula in a browser

Open [docs/index.html](index.html) in a browser. On macOS, run this from the cloned repository root.

```sh
open docs/index.html
```

The default plot shows this readout.

```text
At p = n and a cap of 5.00°, worst-case risk is 359.73, or 85.29× the aligned risk of 4.22.
```

Change the angle and test eigenvalue floor or compare risk across model widths.

Open **Use your own training and test values** to enter the singular values retained by your fit. Give the number of leading directions, the eigenvalue for those directions, and the eigenvalue for the rest. Enter the angle cap and the training-noise variance. The result is in squared response units. For example, singular values `4 2`, one leading direction, eigenvalues `3` and `0.5`, a cap of `30` degrees, and noise variance `9` give a worst-case risk of `3.8671875` and an aligned risk of `2.8125`.

## Calculate risk in R

The R functions can also find the worst-case training-noise risk at a chosen angle and the angle that reaches a risk target. Start R from the repository root with `R --vanilla`.

```r
source("R/angle-budget.R")

x <- diag(c(4, 2, 1, 0.5))
fit <- design_spectrum(x)
terms <- risk_components(fit, k = 1, low = 0.02)

terms$aligned
angle_risk(terms, degrees = 5)
crossing_angle(terms, target = 2 * terms$aligned)
```

```text
[1] 0.35125
[1] 0.4684962
[1] 8.67638
```

Here `low` sets the variance in the other test directions. `crossing_angle()` returns `NA` if the target cannot be reached. The envelope holds the test eigenvalues fixed while rotating the test directions.

| File | What it has |
| --- | --- |
| `R/angle-budget.R` | Risk under rotation and the crossing angle |
| `R/reference-budget.R` | Risk bounds around a reference set of directions |
| `R/target-screen.R` | Risk bounds estimated from unlabeled target features |

See the [method and results](results.md) for the exploratory figure and its comparison across designs. The [technical note](../paper/technical-note.md) has the proofs.

## Run tests and rebuild the study

```sh
make test
```

Tests need R, Node.js and Make. Run `make reproduce` to regenerate the research outputs under `build/`. [Reproduction instructions](../validation/DATA.md)

See the [research results](results.md#measured-covariate-shift) for the Wine Quality calibration study.
