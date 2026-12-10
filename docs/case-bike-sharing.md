# Bike Sharing weather batches

A bike-share analyst using a minimum-norm linear model for daily rentals can ask a practical question.
Does training noise contribute more to predictions on adverse days than on clear days?
Bike Sharing records daily Capital Bikeshare rentals and weather in 2011 and 2012.
Downloaded on 2026-12-10. [Source and creator credit](https://archive.ics.uci.edu/dataset/275/bike+sharing+dataset), [DOI](https://doi.org/10.24432/C5W894), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Prepare the inputs

Use 2011 for training and split 2012 by the published weather categories.
The baseline covers clear or partly cloudy days. The holdout covers the category for light snow or rain, including rain with thunderstorms. Mist and cloudy days are outside this comparison.
Use an intercept, the working-day flag, and the published normalized temperature, humidity, and wind speed. Use the year and weather category to split rows before exporting the model columns.
The prepared CSVs are in [examples](../examples/). To rebuild them, start in the cloned folder.

```sh
mkdir bike-case && cd bike-case
curl -fL -o bike-sharing.zip 'https://archive.ics.uci.edu/static/public/275/bike+sharing+dataset.zip'
unzip -p bike-sharing.zip day.csv > day.csv
Rscript --vanilla - <<'RS'
d <- read.csv("day.csv")
x <- data.frame(intercept = 1, d[c("workingday", "temp", "hum", "windspeed")])
write.csv(x[d$yr == 0, ], "bikes-training.csv", row.names = FALSE, quote = FALSE)
write.csv(x[d$yr == 1 & d$weathersit == 1, ], "bikes-clear.csv", row.names = FALSE, quote = FALSE)
write.csv(x[d$yr == 1 & d$weathersit == 3, ], "bikes-adverse.csv", row.names = FALSE, quote = FALSE)
RS
```

## Run the comparison

Use the default unit training-noise variance to compare the designs.

```sh
Rscript --vanilla ../scripts/assess-shift.R bikes-training.csv bikes-adverse.csv --baseline bikes-clear.csv
```

```text
Average prediction variance from training noise is 0.0218385150011 on the holdout and 0.0131341519144 on the baseline (difference 0.00870436308666 in squared response units, ratio 1.66272745613).
Holdout feature energy outside the retained training space is 0%.
Row counts are 365 for training, 6 for holdout, and 237 for baseline.
```

The adverse days have a higher average training-noise variance under the same fit.
The counts matter because the adverse average uses just 6 days.

```sh
Rscript --vanilla ../scripts/assess-shift.R bikes-training.csv bikes-adverse.csv 1
```

```text
Average prediction variance from training noise is 0.0218385150011 on these holdout rows (squared response units).
The upper bound for that training-noise contribution on these rows is 0.21858434745 in squared response units.
The largest angle between leading directions in the retained training space is 11.0056766248 degrees.
See README.md for how to interpret these results. Use --details for all fields.
```

The angle describes a change in the leading feature direction. The upper bound is much larger than the direct calculation for these rows.
The calculation assumes independent training errors with equal variance. Total forecast error, uncertainty on future adverse days, and the effect of weather on demand require other analyses.
