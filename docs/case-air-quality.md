# New York air quality by month

An air-quality analyst who fits ozone on weather in early summer can ask whether the fit is less stable in later months.
The `airquality` data in base R hold daily ozone (parts per billion, ppb) and weather readings in New York from May to September 1973.
The ozone readings came from the New York State Department of Conservation and the weather readings from the National Weather Service. Checked on 2026-12-11 with R 4.5.2. [Dataset page](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/airquality.html). The data ship with R under GPL-2 or GPL-3.

## Prepare the inputs

Drop days with missing values. Train on May to July, use August as the baseline and September as the holdout.
Use an intercept, solar radiation (langleys), wind (mph) and temperature (degrees F) on their original scales. No download is needed. Start in the cloned folder.

```sh
mkdir air-case && cd air-case
Rscript --vanilla - <<'RS'
d <- na.omit(airquality)
x <- data.frame(intercept = 1, d[c("Solar.R", "Wind", "Temp")])
write.csv(x[d$Month %in% 5:7, ], "air-training.csv", row.names = FALSE, quote = FALSE)
write.csv(x[d$Month == 8, ], "air-august.csv", row.names = FALSE, quote = FALSE)
write.csv(x[d$Month == 9, ], "air-september.csv", row.names = FALSE, quote = FALSE)
RS
```

## Run the comparison

This command fits ozone on the same columns for May to July. It prints the residual variance in ppb squared, then the month, day count and observed RMSE in ppb.
```sh
Rscript --vanilla -e 'd <- na.omit(airquality); f <- lm(Ozone ~ Solar.R + Wind + Temp, d, subset = Month %in% 5:7); cat(sigma(f)^2, "\n"); for (m in 8:9) { b <- d[d$Month == m, ]; cat(m, nrow(b), round(sqrt(mean((b$Ozone - predict(f, b))^2)), 2), "\n") }'
```

```text
416.2577
8 23 28.46
9 29 16.52
```

Pass the residual variance as the training-noise variance.
```sh
Rscript --vanilla ../scripts/assess-shift.R air-training.csv air-september.csv 416.257674 --baseline air-august.csv
```

```text
Average prediction variance from training noise is 24.2059438806 on the holdout and 27.190912715 on the baseline (difference -2.98496883447 in squared response units, ratio 0.890221822792).
Holdout feature energy outside the retained training space is 0%.
Row counts are 59 for training, 29 for holdout, and 23 for baseline.
```

September has slightly lower training-noise variance than August under the same fit. The training-noise part is about 5 ppb in both months, while the observed RMSE is 28 ppb in August and 17 ppb in September. Most of the August error is ozone the weather model does not explain.

```sh
Rscript --vanilla ../scripts/assess-shift.R air-training.csv air-september.csv 1 416.257674
```

```text
Average prediction variance from training noise is 24.2059438806 on these holdout rows (squared response units).
The upper bound for that training-noise contribution on these rows is 836129.428771 in squared response units.
The largest angle between leading directions in the retained training space is 3.37804078572 degrees.
See README.md for how to interpret these results. Use --details for all fields.
```

The leading direction barely turns. The bound is far above the direct value, so read the direct value first. The tool does not explain the August error, test whether ozone depends on weather differently in autumn, or fill the many missing ozone readings.
