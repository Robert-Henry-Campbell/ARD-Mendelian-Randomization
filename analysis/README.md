# analysis/

Study-specific run material. This folder is excluded from the package build
(see `.Rbuildignore`), so none of it is installed with `ardmr`.

## 19batch/

Phenome-wide MR runs for 19 batches of exposures, driven by
`run_ieugwasr_ard_compare()`.

- `exposures/`: one exposure CSV per batch.
- `scripts/run_batch_NN.R`: runs one batch. Each script calls
  `devtools::load_all()`, so it must run from a source checkout of this
  repository.
- `scripts/launch_all_19.sh`: runs batch 08 first to fill the cache, then
  the other 18 batches at the same time.
- `scripts/launch_all_19_parallel.sh`: runs all 19 batches at the same time.
  Fill the cache first with `inst/templates/setup_download.R`.

Both launch scripts need three environment variables:

```bash
export ARDMR_PKG_PATH=/path/to/ARD-Mendelian-Randomization
export ARDMR_CACHE_DIR=/path/to/cache
export OPENGWAS_JWT=...   # OpenGWAS API token
```

Per-batch logs and result files are written to `$ARDMR_CACHE_DIR/logs_19batch/`.
