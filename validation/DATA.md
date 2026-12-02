# Data provenance and environment

The main Gaussian studies generate all observations using base R and fixed seeds. The measured-predictor study uses two unchanged public UCI Wine Quality CSVs bundled for offline use. Those files are CC BY 4.0, with its attribution, source and digest in [data/](../data/README.md). The original code and synthetic study outputs are covered by the repository's MIT license.

The reference runtime versions are listed in [the R version file](../.r-version), [the Node version file](../.node-version), and [the Python version file](../.python-version). R and Node use only their standard libraries. Python is needed for the cover generator, with the full matplotlib environment pinned in [uv.lock](../uv.lock). Provision it with the following command from the repository root. Subsequent `make all` runs use the local lock and can run offline.

```sh
UV_CACHE_DIR="$PWD/.uv-cache" UV_PYTHON_DOWNLOADS=never uv sync --locked
make all
```
