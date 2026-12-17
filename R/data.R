#' GBD outcome catalogues with age-related disease flags
#'
#' Outcome catalogues read by [Outcome_setup()]. Each row links one ICD-10
#' code to a Global Burden of Disease (GBD) cause; ICD-10 ranges in the GBD
#' cause list are expanded to one row per code (`ICD10_explo`).
#'
#' `bothsex_all`, `male_all` and `female_all` cover every GBD cause with
#' ICD-10 codes and flag age-related diseases (ARDs) in `ARD_selected`.
#' `bothsex_ARD`, `male_ARD` and `female_ARD` hold only the ARD rows and do
#' not have the `ARD_BH` and `ARD_selected` columns.
#'
#' @format Tibbles with the following columns:
#' \describe{
#'   \item{df_name}{GBD cause name.}
#'   \item{MK_Tau_opt, MK_p_value_opt, p_one, q_bh, prop_sig}{Mann-Kendall
#'     trend statistics from the ARD classification.}
#'   \item{_key_GBD}{Lower-case cause name used as a join key.}
#'   \item{Cause Name, Cause ID, Cause Hierarchy Level}{GBD cause name,
#'     identifier and level in the cause hierarchy.}
#'   \item{ICD10, ICD10 Used in Hospital/Claims Analyses, ICD9, ICD9 Used in
#'     Hospital/Claims Analyses}{ICD code lists given by GBD for the cause.}
#'   \item{cause_level_1, cause_level_2, cause_level_3, cause_level_4}{GBD
#'     cause hierarchy, from broadest to most specific.}
#'   \item{ICD10_explo}{A single ICD-10 code.}
#'   \item{ARD_BH}{`_all` tables only. `TRUE` when `q_bh` passes the
#'     Benjamini-Hochberg threshold.}
#'   \item{ARD_selected}{`_all` tables only. `TRUE` when the cause is classed
#'     as an age-related disease; a subset of `ARD_BH`.}
#' }
#'
#' Row counts: `bothsex_all` 4259, `male_all` 3823, `female_all` 4256,
#' `bothsex_ARD` 1636, `male_ARD` 1541, `female_ARD` 1429.
#'
#' @source Built by `data-raw/load_data.R`.
#' @name ard_outcome_tables
#' @docType data
#' @keywords datasets
NULL

#' @rdname ard_outcome_tables
"bothsex_all"

#' @rdname ard_outcome_tables
"male_all"

#' @rdname ard_outcome_tables
"female_all"

#' @rdname ard_outcome_tables
"bothsex_ARD"

#' @rdname ard_outcome_tables
"male_ARD"

#' @rdname ard_outcome_tables
"female_ARD"

#' Pan-UK Biobank phenotype manifest
#'
#' Pan-UK Biobank phenotype manifest, cut down to the 921 ICD-10 phenotypes
#' analysed for both sexes. Used for `sex = "both"` runs. Includes case and
#' control counts per ancestry group, heritability estimates, and the AWS
#' download links for each summary-statistics file and its tabix index
#' (`aws_link`, `aws_link_tabix`).
#'
#' @format A tibble with 921 rows and 87 columns.
#' @source Pan-UK Biobank, <https://pan.ukbb.broadinstitute.org>. Built by
#'   `data-raw/load_data.R`.
#' @keywords datasets
"panukb_pheno_manifest"

#' Neale Lab UK Biobank sex-specific phenotype manifests
#'
#' Phenotype manifests from the Neale Lab UK Biobank GWAS (round 2) for males
#' and females. Used for `sex = "male"` and `sex = "female"` runs.
#'
#' @format Tibbles with columns `phenotype`, `description`, `variable_type`,
#'   `source`, `n_non_missing`, `n_missing`, `n_controls`, `n_cases`,
#'   `PHESANT_transformation` and `notes`. `neale_male_manifest` has 3407
#'   rows; `neale_female_manifest` has 3547 rows.
#' @source Neale Lab, <http://www.nealelab.is/uk-biobank>. Built by
#'   `data-raw/load_data.R`.
#' @name neale_phenotype_manifests
#' @docType data
#' @keywords datasets
NULL

#' @rdname neale_phenotype_manifests
"neale_male_manifest"

#' @rdname neale_phenotype_manifests
"neale_female_manifest"

#' Neale Lab UK Biobank GWAS file manifest
#'
#' File manifest from the Neale Lab UK Biobank GWAS (round 2, release
#' 2018-07-31), cut down to the ICD-10 phenotypes used by the package. Gives
#' the summary-statistics file, download links and MD5 checksum for each
#' phenotype and sex.
#'
#' @format A tibble with 1551 rows and columns `Phenotype Code`,
#'   `Phenotype Description`, `UK Biobank Data Showcase Link`, `Sex`, `File`,
#'   `wget command`, `AWS File`, `Dropbox File` and `md5s`.
#' @source Neale Lab, <http://www.nealelab.is/uk-biobank>. Built by
#'   `data-raw/load_data.R`.
#' @keywords datasets
"neale_file_manifest"
