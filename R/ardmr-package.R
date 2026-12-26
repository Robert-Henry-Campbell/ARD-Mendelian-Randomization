#' @keywords internal
"_PACKAGE"

#' @importFrom rlang :=
#' @importFrom stats na.omit setNames
#' @importFrom utils capture.output head install.packages tail
NULL

# Column names used inside dplyr verbs and ggplot2 aesthetics. Declared here
# so that R CMD check does not report them as undefined global variables.
utils::globalVariables(c(
  ".row_id", "alt", "ancestry", "any_match", "ARD_selected",
  "beta.exposure", "cause_f", "cause_level_2", "center", "chr", "Chr",
  "chrom", "chrpos", "ci_high", "ci_low", "confirm", "delta_beta", "ea",
  "eaf", "eaf.exposure", "effect_allele", "effect_allele.exposure", "end",
  "exposure", "Exposure", "exposure_group", "fill_state", "group_f",
  "ICD10_explo", "id.exposure", "ivw_mean_beta", "label", "low_confidence",
  "mr_keep", "neale_variant", "other_allele", "other_allele.exposure", "p",
  "p_signed", "palindromic", "panukb_chrom", "panukb_pos", "Phenotype",
  "Phenotype Code", "phenoscanner_exclusions", "pos", "Pos", "pref", "pval",
  "pval.exposure", "results_beta_ivw", "results_p_ivw", "results_se_ivw",
  "rsid", "samplesize", "samplesize.exposure", "se", "se.exposure",
  "SES_prot", "SES_risk", "SES_signed", "sex", "signif_label", "SNP",
  "start", "Tg_ses", "variant", "x", "xend", "xmax", "xmin", "y", "yend",
  "yint"
))
