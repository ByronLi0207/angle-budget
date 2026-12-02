# Wine Quality data

This directory contains the two original UCI Machine Learning Repository CSVs for **Wine Quality** by Paulo Cortez, A. Cerdeira, F. Almeida, T. Matos and J. Reis (2009), DOI [10.24432/C56S3T](https://doi.org/10.24432/C56S3T). The data are licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The repository's MIT license covers the analysis code.

The source archive was retrieved on 2 December 2026 from the [dataset record](https://archive.ics.uci.edu/dataset/186/wine+quality). The two extracted CSVs are bundled unchanged for an offline build. Their digests are in [SHA256SUMS](SHA256SUMS). To download the source archive and check the extracted CSVs, run these commands from the repository root.

```sh
curl --fail --location 'https://archive.ics.uci.edu/static/public/186/wine+quality.zip' -o data/wine-quality-source.zip
unzip -p data/wine-quality-source.zip winequality-red.csv > data/winequality-red.csv
unzip -p data/wine-quality-source.zip winequality-white.csv > data/winequality-white.csv
shasum -a 256 -c data/SHA256SUMS
```

The analysis reads the measured chemical predictors and drops the recorded quality score. It removes exact duplicates in predictor vectors within each domain, samples disjoint rows, and scales all data using a red-wine preprocessing split. The processed matrices are generated in memory. [Study script](../scripts/measured-shift.R)
