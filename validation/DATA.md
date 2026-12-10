# Data provenance and environment

The main Gaussian studies generate all observations using base R and fixed seeds. The measured-predictor study uses two unchanged public UCI Wine Quality CSVs bundled for offline use. Those files are CC BY 4.0, with its attribution, source and digest in [data/](../data/README.md). The original code and synthetic study outputs are covered by the repository's MIT license.

The reference runtime versions are listed in [the R version file](../.r-version) and [the Node version file](../.node-version). Both use only their standard libraries. Run the checks from the repository root.

```sh
make test
```

Run the research reproduction separately. It works offline with the bundled data and writes tables, figures and demo data under `build/` by default. Set `OUTPUT_DIR` to choose another directory.

```sh
make reproduce
make reproduce OUTPUT_DIR=build/recheck
```

The local formula demo opens with the bundled `docs/data.js`. The regenerated `data.js` is written next to the other new outputs for comparison.
