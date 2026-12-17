# ardmr 0.1.0

First public release.

## Exposure preprocessing

- Every input mode (`snps_only`, `snps_vcf`, `vcf_only`, `ieugwasr`,
  `snps_id`) passes its instruments through one pipeline,
  `preprocess_exposure_snps()`, in this order: p-value filter -> rsid check
  and de-duplication -> indel drop -> MAF filter -> INFO filter ->
  palindrome drop -> LD clumping -> F-statistic filter. Data-quality filters
  run before clumping, so a lead SNP that fails one of them does not cost the
  whole locus. Per-step counts are written to `run_manifest.json`
  (`preprocessing_steps`), together with the merged options
  (`clump_opts_resolved`).
- Defaults: `p_backoff = c(5e-8)` (genome-wide significance, no
  relaxation), `maf_min = 0.01`, `info_min = NULL`, `drop_indels = TRUE`,
  `drop_palindromic = FALSE`, `f_threshold = 10`, `r2 = 0.001`,
  `kb = 10000`. The full list is documented under `clump_opts` in
  `?run_phenome_mr`.
- A relaxed p-value ladder is opt-in: pass
  `clump_opts$p_backoff = c(5e-8, 5e-7, 5e-6)` to `run_phenome_mr()` or
  `ard_compare()`, or `p_backoff = c(5e-8, 5e-7, 5e-6)` to
  `run_ieugwasr_ard_compare()`.
- LD clumping always runs locally against the 1000 Genomes panel for the
  requested ancestry. OpenGWAS server-side clumping is not used, because it
  applies its default (European) panel whatever the ancestry.
  `clump_opts$prefer_server_clump` has been removed.
- The MAF filter is skipped when `eaf.exposure` is missing; rows with a
  missing EAF are kept. Pass `clump_opts = list(maf_min = NULL)` to turn it
  off. Explicit `NULL` values in `clump_opts` now override defaults.
- `drop_palindromic = TRUE` drops only ambiguous palindromes (A/T or C/G
  with EAF between 0.42 and 0.58). Palindromes with an extreme or missing EAF
  are kept for `TwoSampleMR::harmonise_data()` to align.
- The INFO filter looks for an imputation-quality column in the order `SI`,
  `Rsq`, `R2`, `INFO`, `info`. In GWAS-VCF files `INFO` holds the raw VCF
  INFO field, so `SI` is preferred.
- `already_clumped` and `already_p_filtered` passed in `clump_opts` are
  respected: a step is skipped when either the caller or the input mode has
  already done it.
- When preprocessing leaves no instruments, `run_phenome_mr()` logs a
  warning and returns `status = "no_ivs"` with empty results, instead of
  stopping. The run manifest is still written.
- `clump_opts$p_threshold` is deprecated. It is translated to
  `p_backoff = c(p_threshold)` with a warning.

## Bug fixes

- The IV-set hash used only the first instrument, so two IV sets that shared
  it wrote to the same output folder and cache files. The hash now covers
  every instrument.
- `ard_compare()` forwards each group's `exposure_sumstats` to
  `run_phenome_mr()`, so a GWAS-VCF supplied per group enables
  colocalisation.
- `exposure_snp_mapper()` no longer fails with "could not find function
  cur_data" when dplyr is not attached.

## Removed

- `neale_tbi_maker()`, an unimplemented placeholder.

## Upgrading from a development version

Cache keys changed for some runs: the IV-set hash fix changes `iv_hash`, and
`params_hash` now includes `clump_opts` fields that were previously left
implicit. Remove stale cache entries with `ardmr_cache_clean()`, which leaves
raw downloads alone:

```r
for (cat in c("panukb_outcome_snps", "neale_outcome_snps",
              "coloc_exposure", "coloc_outcome", "coloc_meta", "ld_matrix")) {
  ardmr_cache_clean(category = cat, dry_run = FALSE)
}
```
