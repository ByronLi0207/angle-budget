# Mauna Loa carbon dioxide, near and far ahead

A climate data analyst fits monthly carbon dioxide (CO2) with a straight trend and a yearly cycle.
How much more does training noise move predictions ten years out than one or two years out?
The NOAA Global Monitoring Laboratory publishes monthly mean CO2 at Mauna Loa, Hawaii, in parts per million (ppm).
Downloaded on 2026-12-11. NOAA makes the data freely available and asks users to credit the laboratory. [Data page](https://gml.noaa.gov/ccgg/trends/data.html), [monthly CSV](https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_mm_mlo.csv).

## Prepare the inputs

Train on 2005 to 2014. Use 2015 and 2016 as the baseline and 2024 and 2025 as the holdout.
Use an intercept, years since 2000, and the sine and cosine of the yearly cycle. The 2024 and 2025 months come after the Mauna Loa measurements resumed in July 2023.
The prepared CSVs are in [examples](../examples/). To rebuild them, start in the cloned folder.

```sh
mkdir co2-case && cd co2-case
curl -fsL -o co2_mm_mlo.csv https://gml.noaa.gov/webdata/ccgg/trends/co2/co2_mm_mlo.csv
Rscript --vanilla - <<'RS'
d <- read.csv("co2_mm_mlo.csv", comment.char = "#")
t <- round(d$decimal.date - 2000, 4)
x <- data.frame(intercept = 1, years = t, sin = sin(2 * pi * t), cos = cos(2 * pi * t))
write.csv(x[d$year %in% 2005:2014, ], "co2-training.csv", row.names = FALSE, quote = FALSE)
write.csv(x[d$year %in% 2015:2016, ], "co2-near.csv", row.names = FALSE, quote = FALSE)
write.csv(x[d$year %in% 2024:2025, ], "co2-far.csv", row.names = FALSE, quote = FALSE)
RS
```

## Run the comparison

This command fits CO2 on the same columns for 2005 to 2014. It prints the residual variance in ppm squared, then the first year, month count and observed RMSE in ppm.

```sh
Rscript --vanilla -e 'd <- read.csv("co2_mm_mlo.csv", comment.char = "#"); d$t <- round(d$decimal.date - 2000, 4); f <- lm(average ~ t + sin(2 * pi * t) + cos(2 * pi * t), d, subset = year %in% 2005:2014); cat(sigma(f)^2, "\n"); for (y in list(2015:2016, 2024:2025)) { b <- d[d$year %in% y, ]; cat(min(y), nrow(b), round(sqrt(mean((b$average - predict(f, b))^2)), 2), "\n") }'
```

```text
0.5101385 
2015 24 1.57 
2024 24 5.7 
```

Pass the residual variance as the training-noise variance.

```sh
Rscript --vanilla ../scripts/assess-shift.R co2-training.csv co2-far.csv 0.510138 --baseline co2-near.csv
```

```text
Average prediction variance from training noise is 0.12840536005 on the holdout and 0.0313788916194 on the baseline (difference 0.0970264684308 in squared response units, ratio 4.09209355154).
Holdout feature energy outside the retained training space is 0%.
Row counts are 120 for training, 24 for holdout, and 24 for baseline.
```

Training noise moves the far predictions about four times as much in variance. In ppm that is about 0.36 against 0.18.
The observed RMSE is 1.57 ppm near and 5.7 ppm far. Almost all of the far error comes from the straight trend, because CO2 rose faster after 2014: the fitted slope is 2.08 ppm per year, while a straight line through 2015 to 2025 gives 2.50.

```sh
Rscript --vanilla ../scripts/assess-shift.R co2-training.csv co2-far.csv 1 0.510138
```

The leading direction turns by about 3 degrees, and the upper bound, 0.156 ppm squared, stays close to the direct value. The tool does not pick a better trend shape, test for acceleration, or account for monthly errors that are correlated in time.
