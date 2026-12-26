# R/coloc_business_logic.R
# Colocalization (coloc.abf + coloc.susie) as a robustness check.

#' Run coloc.abf (+ coloc.susie when LD computable) per IV-region.
#'
#' @param hdat_use Harmonised exposure-outcome tibble (post-`harmonise_data`,
#'   `mr_keep` filtered).
#' @param exposure_snps Original exposure SNPs tibble; used as a fallback for
#'   IV positions if `hdat_use` lacks `chr.outcome`/`pos.outcome`.
#' @param exposure_region_fetcher `function(chr, start, end)` returning a
#'   tibble of exposure SNPs with `chr, pos, effect_allele, other_allele,
#'   beta, se, eaf, pval`.
#' @param exposure_metadata `list(N, type, ncase, ncontrol, s)`.
#' @param ancestry Ancestry code (1000G + Pan-UKB style, e.g. `"EUR"`).
#' @param outcome_region_fetcher Same signature as `exposure_region_fetcher`.
#' @param outcome_metadata Same shape as `exposure_metadata`. If it also holds
#'   `beta_scale = "risk_difference"` (linear GWAS of a binary trait), outcome
#'   beta and SE are divided by `s * (1 - s)` to approximate log odds ratios,
#'   the scale of coloc's case-control prior.
#' @param window_kb Half-window around each IV (default 500).
#' @param plot_dir Directory for per-locus artefacts (`""` = off).
#' @param cache_dir Cache directory.
#' @param priors Coloc priors as `list(p1, p2, p12)`.
#' @param skip_mhc Skip loci overlapping chr6:25Mb-35Mb (default `TRUE`).
#' @param susie_always Try coloc.susie whenever LD is computable, regardless
#'   of IV count in the locus (default `TRUE`). SuSiE is skipped when max |z|
#'   < 4 in either trait.
#' @param verbose Logical.
#' @return Tibble (one row per locus) with `locus_id, chr, start, end,
#'   n_ivs_in_locus, n_snps_used, pp_h3_abf, pp_h4_abf, pp_h4_susie_max,
#'   method_passed, coloc_dir, susie_status`. `method_passed` is `"abf"` when
#'   PP.H4 (abf) > PP.H3 (abf), i.e. a shared causal variant is more probable
#'   than confounding by LD, else `"none"`; SuSiE results are diagnostic only.
#'   `susie_status` is
#'   one of `ok`, `no_cs`, `weak_signal` (max |z| < 4 in a trait), `no_ld`,
#'   `not_attempted`, or `error:<message>`.
#' @export
coloc_business_logic <- function(hdat_use,
                                 exposure_snps,
                                 exposure_region_fetcher,
                                 exposure_metadata,
                                 ancestry,
                                 outcome_region_fetcher,
                                 outcome_metadata,
                                 window_kb = 500L,
                                 plot_dir = "",
                                 cache_dir = ardmr_cache_dir(),
                                 priors = list(p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
                                 skip_mhc = TRUE,
                                 susie_always = TRUE,
                                 verbose = TRUE) {
  if (!requireNamespace("coloc", quietly = TRUE)) {
    stop("coloc_business_logic(): requires the coloc package.", call. = FALSE)
  }
  if (verbose) logger::log_info(
    "coloc_business_logic: ENTER (window_kb={window_kb}, plot_dir={plot_dir}, skip_mhc={skip_mhc})"
  )
  on.exit({
    if (verbose) logger::log_info("coloc_business_logic: RETURN")
  }, add = TRUE)
  if (is.null(exposure_region_fetcher) || is.null(exposure_metadata)) {
    if (verbose) logger::log_warn("coloc: exposure fetcher/metadata missing; skipping")
    return(.coloc_empty_result_tbl())
  }

  iv_pos <- .coloc_iv_positions(hdat_use, exposure_snps)
  if (verbose) {
    logger::log_info(
      "coloc: iv_pos rows={nrow(iv_pos)} (hdat_use rows={NROW(hdat_use)}, hdat_use cols={paste(head(names(hdat_use),12), collapse=',')})"
    )
  }
  if (nrow(iv_pos) == 0) {
    if (verbose) logger::log_warn("coloc: no IV positions available; skipping (check hdat_use has chr.outcome/pos.outcome or exposure_snps has Chr/Pos)")
    return(.coloc_empty_result_tbl())
  }

  loci <- .coloc_build_loci(iv_pos, window_kb)
  if (skip_mhc) {
    mhc <- loci$chr == "6" & loci$start <= 35000000L & loci$end >= 25000000L
    n_mhc <- sum(mhc, na.rm = TRUE)
    if (n_mhc) {
      if (verbose) logger::log_info("coloc: skipping {n_mhc} MHC locus/loci (chr6:25-35Mb)")
      loci <- loci[!mhc, , drop = FALSE]
    }
  }
  if (verbose) logger::log_info("coloc: {nrow(loci)} merged loci across {nrow(iv_pos)} IVs (window={window_kb} kb)")
  if (!nrow(loci)) return(.coloc_empty_result_tbl())

  loci$is_lead <- FALSE
  ord <- order(loci$min_pval_exp,
               suppressWarnings(as.integer(loci$chr)),
               loci$start,
               na.last = TRUE)
  loci$is_lead[ord[1]] <- TRUE

  # Pull human-readable trait names from the harmonised data so per-locus
  # sensitivity plots can replace coloc's default "trait 1" / "trait 2".
  exp_name <- if ("exposure" %in% names(hdat_use)) {
    as.character(hdat_use$exposure[1])
  } else if ("Exposure" %in% names(exposure_snps)) {
    as.character(exposure_snps$Exposure[1])
  } else NA_character_
  out_name <- if ("outcome" %in% names(hdat_use)) {
    as.character(hdat_use$outcome[1])
  } else if ("Phenotype" %in% names(hdat_use)) {
    as.character(hdat_use$Phenotype[1])
  } else NA_character_

  exp_meta <- exposure_metadata
  if (is.null(exp_meta$N) || is.na(exp_meta$N)) {
    if ("samplesize.exposure" %in% names(exposure_snps)) {
      n_exp <- suppressWarnings(as.numeric(exposure_snps$samplesize.exposure[1]))
      if (!is.na(n_exp) && n_exp > 0) exp_meta$N <- n_exp
    }
  }
  if (is.null(exp_meta$N) || is.na(exp_meta$N)) {
    if (verbose) logger::log_warn("coloc: exposure N unknown; skipping")
    return(.coloc_empty_result_tbl())
  }

  results <- vector("list", nrow(loci))
  for (i in seq_len(nrow(loci))) {
    res_i <- tryCatch(
      .coloc_run_one_locus(
        locus = loci[i, , drop = FALSE],
        iv_pos = iv_pos,
        exposure_region_fetcher = exposure_region_fetcher,
        exp_meta = exp_meta,
        ancestry = ancestry,
        outcome_region_fetcher = outcome_region_fetcher,
        outcome_metadata = outcome_metadata,
        plot_dir = plot_dir,
        cache_dir = cache_dir,
        priors = priors,
        susie_always = susie_always,
        exp_name = exp_name,
        out_name = out_name,
        is_lead = isTRUE(loci$is_lead[i]),
        verbose = verbose
      ),
      error = function(e) {
        logger::log_warn("coloc: locus {i} failed: {conditionMessage(e)}")
        NULL
      }
    )
    if (!is.null(res_i)) results[[i]] <- res_i
  }
  results <- results[!vapply(results, is.null, logical(1))]
  if (!length(results)) return(.coloc_empty_result_tbl())
  dplyr::bind_rows(results)
}

# Pass rule for coloc.abf: a shared causal variant (H4) is more probable than
# two distinct causal variants (H3), i.e. than confounding by LD.
.coloc_abf_pass <- function(pp_h3, pp_h4) {
  !is.na(pp_h3) & !is.na(pp_h4) & pp_h4 > pp_h3
}

.coloc_empty_result_tbl <- function() {
  tibble::tibble(
    locus_id        = character(),
    chr             = character(),
    start           = integer(),
    end             = integer(),
    n_ivs_in_locus  = integer(),
    n_snps_used     = integer(),
    pp_h3_abf       = double(),
    pp_h4_abf       = double(),
    pp_h4_susie_max = double(),
    method_passed   = character(),
    coloc_dir       = character(),
    susie_status    = character()
  )
}

.coloc_iv_positions <- function(hdat_use, exposure_snps) {
  empty <- tibble::tibble(SNP = character(), chr = character(),
                          pos = integer(), pval = double())
  if (is.null(hdat_use) || NROW(hdat_use) == 0) return(empty)
  pval_all <- if ("pval.exposure" %in% names(hdat_use)) {
    suppressWarnings(as.numeric(hdat_use$pval.exposure))
  } else rep(NA_real_, NROW(hdat_use))
  out <- empty
  if (all(c("chr.outcome", "pos.outcome") %in% names(hdat_use))) {
    out <- tibble::tibble(
      SNP  = as.character(hdat_use$SNP),
      chr  = as.character(hdat_use$chr.outcome),
      pos  = suppressWarnings(as.integer(hdat_use$pos.outcome)),
      pval = pval_all
    )
  } else {
    pcols <- list(c("Chr", "Pos"),
                  c("chr.exposure", "pos.exposure"),
                  c("panukb_chrom", "panukb_pos"))
    for (pc in pcols) {
      if (all(pc %in% names(exposure_snps))) {
        idx <- match(hdat_use$SNP, exposure_snps$SNP)
        ok <- !is.na(idx)
        out <- tibble::tibble(
          SNP  = as.character(hdat_use$SNP[ok]),
          chr  = as.character(exposure_snps[[pc[1]]][idx[ok]]),
          pos  = suppressWarnings(as.integer(exposure_snps[[pc[2]]][idx[ok]])),
          pval = pval_all[ok]
        )
        break
      }
    }
  }
  out <- out[!is.na(out$chr) & nzchar(out$chr) & !is.na(out$pos), , drop = FALSE]
  out$chr <- sub("^chr", "", out$chr)
  out
}

.coloc_build_loci <- function(iv_pos, window_kb) {
  win <- as.integer(window_kb) * 1000L
  iv_pos <- iv_pos[order(iv_pos$chr, iv_pos$pos), , drop = FALSE]
  iv_pos$lo <- pmax(1L, iv_pos$pos - win)
  iv_pos$hi <- iv_pos$pos + win
  if (!"pval" %in% names(iv_pos)) iv_pos$pval <- rep(NA_real_, nrow(iv_pos))

  rows <- list()
  for (ch in unique(iv_pos$chr)) {
    sub <- iv_pos[iv_pos$chr == ch, , drop = FALSE]
    sub <- sub[order(sub$lo), , drop = FALSE]
    cur_lo <- sub$lo[1]; cur_hi <- sub$hi[1]
    cur_ivs <- sub$SNP[1]; cur_p <- sub$pval[1]
    for (k in seq_len(nrow(sub))[-1]) {
      if (sub$lo[k] <= cur_hi) {
        cur_hi <- max(cur_hi, sub$hi[k])
        cur_ivs <- c(cur_ivs, sub$SNP[k])
        cur_p   <- c(cur_p, sub$pval[k])
      } else {
        rows[[length(rows) + 1]] <- tibble::tibble(
          chr = ch, start = cur_lo, end = cur_hi,
          ivs = list(cur_ivs),
          min_pval_exp = suppressWarnings(min(cur_p, na.rm = TRUE))
        )
        cur_lo <- sub$lo[k]; cur_hi <- sub$hi[k]
        cur_ivs <- sub$SNP[k]; cur_p <- sub$pval[k]
      }
    }
    rows[[length(rows) + 1]] <- tibble::tibble(
      chr = ch, start = cur_lo, end = cur_hi,
      ivs = list(cur_ivs),
      min_pval_exp = suppressWarnings(min(cur_p, na.rm = TRUE))
    )
  }
  if (!length(rows)) {
    return(tibble::tibble(chr = character(), start = integer(), end = integer(),
                          ivs = list(), min_pval_exp = double()))
  }
  dplyr::bind_rows(rows)
}

.coloc_harmonise <- function(exp_region, out_region) {
  exp_region$chr <- suppressWarnings(as.integer(sub("^chr", "", as.character(exp_region$chr))))
  out_region$chr <- suppressWarnings(as.integer(sub("^chr", "", as.character(out_region$chr))))
  exp_use <- tibble::tibble(
    chr = exp_region$chr, pos = exp_region$pos, snp_rs = as.character(exp_region$SNP),
    ea_exp = toupper(as.character(exp_region$effect_allele)),
    oa_exp = toupper(as.character(exp_region$other_allele)),
    beta_exp = exp_region$beta, se_exp = exp_region$se, eaf_exp = exp_region$eaf,
    pval_exp = exp_region$pval
  )
  out_use <- tibble::tibble(
    chr = out_region$chr, pos = out_region$pos,
    ea_out = toupper(as.character(out_region$effect_allele)),
    oa_out = toupper(as.character(out_region$other_allele)),
    beta_out = out_region$beta, se_out = out_region$se, eaf_out = out_region$eaf,
    pval_out = out_region$pval
  )
  j <- dplyr::inner_join(exp_use, out_use, by = c("chr", "pos"))
  if (nrow(j) == 0) return(j)

  same <- (j$ea_exp == j$ea_out) & (j$oa_exp == j$oa_out)
  flip <- (j$ea_exp == j$oa_out) & (j$oa_exp == j$ea_out)
  keep <- same | flip
  j <- j[keep, , drop = FALSE]
  flip_kept <- flip[keep]
  if (any(flip_kept)) {
    j$beta_out[flip_kept] <- -j$beta_out[flip_kept]
    if (any(!is.na(j$eaf_out[flip_kept]))) {
      j$eaf_out[flip_kept] <- 1 - j$eaf_out[flip_kept]
    }
  }

  pal <- (j$ea_exp == "A" & j$oa_exp == "T") | (j$ea_exp == "T" & j$oa_exp == "A") |
         (j$ea_exp == "C" & j$oa_exp == "G") | (j$ea_exp == "G" & j$oa_exp == "C")
  ambig <- pal & !is.na(j$eaf_exp) & j$eaf_exp >= 0.42 & j$eaf_exp <= 0.58
  j <- j[!ambig, , drop = FALSE]

  j <- j[which(is.finite(j$beta_exp) & is.finite(j$beta_out) &
               j$se_exp > 0 & j$se_out > 0), , drop = FALSE]

  j <- j[!duplicated(paste(j$chr, j$pos)), , drop = FALSE]
  j
}

.coloc_run_one_locus <- function(locus, iv_pos,
                                 exposure_region_fetcher, exp_meta, ancestry,
                                 outcome_region_fetcher, outcome_metadata,
                                 plot_dir, cache_dir, priors, susie_always,
                                 exp_name = NA_character_, out_name = NA_character_,
                                 is_lead = FALSE,
                                 verbose) {
  locus_label  <- sprintf("chr%s_%d_%d", locus$chr, locus$start, locus$end)
  folder_label <- if (isTRUE(is_lead)) paste0("1-LEAD-", locus_label) else locus_label
  locus_dir    <- if (nzchar(plot_dir)) file.path(plot_dir, folder_label) else ""

  ivs_here <- iv_pos$SNP[
    iv_pos$chr == locus$chr & iv_pos$pos >= locus$start & iv_pos$pos <= locus$end
  ]
  n_ivs_here <- length(ivs_here)

  exp_region <- exposure_region_fetcher(locus$chr, locus$start, locus$end)
  if (is.null(exp_region) || nrow(exp_region) == 0) {
    if (verbose) logger::log_warn("coloc: empty exposure region {locus_label}; skipping")
    return(NULL)
  }
  out_region <- outcome_region_fetcher(locus$chr, locus$start, locus$end)
  if (is.null(out_region) || nrow(out_region) == 0) {
    if (verbose) logger::log_warn("coloc: empty outcome region {locus_label}; skipping")
    return(NULL)
  }

  harm <- .coloc_harmonise(exp_region, out_region)
  if (nrow(harm) < 5) {
    if (verbose) logger::log_warn("coloc: locus {locus_label} has <5 SNPs after harmonisation; skipping")
    return(NULL)
  }

  s_out <- outcome_metadata$s
  if (identical(outcome_metadata$beta_scale, "risk_difference") &&
      length(s_out) == 1L && is.finite(s_out) && s_out > 0 && s_out < 1) {
    harm$beta_out <- harm$beta_out / (s_out * (1 - s_out))
    harm$se_out   <- harm$se_out   / (s_out * (1 - s_out))
  }

  maf_exp <- pmin(harm$eaf_exp, 1 - harm$eaf_exp)
  maf_out <- pmin(harm$eaf_out, 1 - harm$eaf_out)
  maf_exp[is.na(maf_exp) | maf_exp <= 0] <- 0.05
  maf_out[is.na(maf_out) | maf_out <= 0] <- 0.05
  snp_ids <- paste0("chr", harm$chr, "_", harm$pos)

  D1 <- list(beta = harm$beta_exp, varbeta = harm$se_exp^2, MAF = maf_exp,
             N = exp_meta$N, type = exp_meta$type, snp = snp_ids, position = harm$pos)
  if (identical(exp_meta$type, "cc") && !is.na(exp_meta$s)) D1$s <- exp_meta$s
  D2 <- list(beta = harm$beta_out, varbeta = harm$se_out^2, MAF = maf_out,
             N = outcome_metadata$N, type = outcome_metadata$type,
             snp = snp_ids, position = harm$pos)
  if (identical(outcome_metadata$type, "cc") && !is.na(outcome_metadata$s)) {
    D2$s <- outcome_metadata$s
  }

  set.seed(20260501L)
  abf_res <- tryCatch(
    coloc::coloc.abf(D1, D2, p1 = priors$p1, p2 = priors$p2, p12 = priors$p12),
    error = function(e) { logger::log_warn("coloc.abf failed at {locus_label}: {conditionMessage(e)}"); NULL }
  )
  pp_abf <- function(h) if (!is.null(abf_res) && !is.null(abf_res$summary))
    suppressWarnings(as.numeric(abf_res$summary[h])) else NA_real_
  pp_h3_abf <- pp_abf("PP.H3.abf")
  pp_h4_abf <- pp_abf("PP.H4.abf")

  susie_res <- NULL
  pp_h4_susie_max <- NA_real_
  susie_status <- "not_attempted"
  try_susie <- requireNamespace("susieR", quietly = TRUE) &&
               (susie_always || n_ivs_here >= 2)
  z_min <- min(max(abs(harm$beta_exp / harm$se_exp), na.rm = TRUE), max(abs(harm$beta_out / harm$se_out), na.rm = TRUE))
  if (try_susie && z_min < 4) {
    susie_status <- "weak_signal"
  } else if (try_susie) {
    susie_status <- "no_ld"
    ld_obj <- tryCatch(
      .coloc_locus_ld(harm, ancestry, cache_dir, verbose),
      error = function(e) { logger::log_warn("coloc LD failed at {locus_label}: {conditionMessage(e)}"); NULL }
    )
    if (!is.null(ld_obj) && !is.null(ld_obj$matrix) && nrow(ld_obj$matrix) >= 5) {
      ld_canon <- ld_obj$canon  # named character vector: rsid -> chr_pos_id
      common <- intersect(snp_ids, ld_canon)
      if (length(common) >= 5) {
        rs_keep <- names(ld_canon)[ld_canon %in% common]
        ld_sub <- ld_obj$matrix[rs_keep, rs_keep, drop = FALSE]
        canon_keep <- ld_canon[rs_keep]
        order_idx <- match(canon_keep, snp_ids)
        keep_mask <- !is.na(order_idx)
        rs_keep <- rs_keep[keep_mask]
        canon_keep <- canon_keep[keep_mask]
        ld_sub <- ld_sub[rs_keep, rs_keep, drop = FALSE]
        dimnames(ld_sub) <- list(canon_keep, canon_keep)
        sel <- match(canon_keep, snp_ids)
        sub_d <- function(D) {
          dd <- list(beta = D$beta[sel], varbeta = D$varbeta[sel], MAF = D$MAF[sel],
                     N = D$N, type = D$type, snp = D$snp[sel],
                     position = D$position[sel], LD = ld_sub)
          if (!is.null(D[["s"]])) dd$s <- D[["s"]]
          dd
        }
        D1s <- sub_d(D1); D2s <- sub_d(D2)
        set.seed(20260501L)
        susie_status <- "no_cs"
        susie_res <- tryCatch(coloc::coloc.susie(D1s, D2s, p1 = priors$p1, p2 = priors$p2, p12 = priors$p12,
                                                 susie.args = list(repeat_until_convergence = FALSE)),
                              error = function(e) { susie_status <<- paste0("error:", conditionMessage(e)); logger::log_warn("coloc.susie failed at {locus_label}: {conditionMessage(e)}"); NULL })
        if (!is.null(susie_res) && !is.null(susie_res$summary) && NROW(susie_res$summary) > 0) {
          susie_status <- "ok"
          v <-suppressWarnings(as.numeric(susie_res$summary$PP.H4.abf))
          v <- v[is.finite(v)]
          if (length(v)) pp_h4_susie_max <- max(v)
        }
      } else if (verbose) {
        logger::log_warn("coloc.susie at {locus_label}: <5 SNPs overlap with LD panel; skipped")
      }
    }
  }
  if (verbose && susie_status %in% c("weak_signal", "no_ld", "no_cs")) {
    logger::log_info("coloc.susie at {locus_label}: {susie_status} (max |z| in weaker trait = {round(z_min, 2)})")
  }

  if (nzchar(locus_dir)) {
    tryCatch(.coloc_save_locus_artefacts(locus_dir, locus_label, harm, ivs_here,
                                         D1, D2, abf_res, susie_res,
                                         exp_name = exp_name, out_name = out_name),
             error = function(e) logger::log_warn("coloc artefacts failed at {locus_label}: {conditionMessage(e)}"))
  }

  method_passed <- if (.coloc_abf_pass(pp_h3_abf, pp_h4_abf)) "abf" else "none"

  tibble::tibble(
    locus_id        = locus_label,
    chr             = as.character(locus$chr),
    start           = as.integer(locus$start),
    end             = as.integer(locus$end),
    n_ivs_in_locus  = as.integer(n_ivs_here),
    n_snps_used     = as.integer(nrow(harm)),
    pp_h3_abf       = pp_h3_abf,
    pp_h4_abf       = pp_h4_abf,
    pp_h4_susie_max = pp_h4_susie_max,
    method_passed   = method_passed,
    coloc_dir       = if (nzchar(locus_dir)) locus_dir else NA_character_,
    susie_status    = susie_status
  )
}

.coloc_locus_ld <- function(harm, ancestry, cache_dir, verbose) {
  rs <- harm$snp_rs
  has_rs <- grepl("^rs[0-9]+$", rs)
  if (sum(has_rs) < 5) return(NULL)
  exp_for_ld <- tibble::tibble(
    SNP = rs[has_rs],
    id.exposure = "coloc_region",
    beta.exposure = harm$beta_exp[has_rs],
    se.exposure   = harm$se_exp[has_rs],
    pval.exposure = harm$pval_exp[has_rs],
    effect_allele.exposure = harm$ea_exp[has_rs],
    other_allele.exposure  = harm$oa_exp[has_rs]
  )
  ld <- compute_ld_matrix(exposure_snps = exp_for_ld, ancestry = ancestry,
                          cache_dir = cache_dir, confirm = "no",
                          force_refresh = FALSE, verbose = verbose,
                          include_dropped = FALSE)
  if (is.null(ld) || is.null(ld$matrix) || nrow(ld$matrix) == 0) return(NULL)
  used <- rownames(ld$matrix)
  canon_lookup <- paste0("chr", harm$chr[has_rs], "_", harm$pos[has_rs])
  names(canon_lookup) <- exp_for_ld$SNP
  canon <- canon_lookup[used]
  list(matrix = ld$matrix, canon = canon)
}

.coloc_save_locus_artefacts <- function(locus_dir, locus_label, harm, ivs_here,
                                        D1, D2, abf_res, susie_res,
                                        exp_name = NA_character_,
                                        out_name = NA_character_) {
  if (!dir.exists(locus_dir)) dir.create(locus_dir, recursive = TRUE, showWarnings = FALSE)

  exp_tbl <- tibble::tibble(SNP = harm$snp_rs, pos = harm$pos, pval = harm$pval_exp)
  out_tbl <- tibble::tibble(SNP = harm$snp_rs, pos = harm$pos, pval = harm$pval_out)

  stack_p <- tryCatch(
    coloc_stacked_plot(exp_tbl, out_tbl, ivs = ivs_here, title = locus_label),
    error = function(e) NULL
  )
  if (!is.null(stack_p)) {
    .coloc_save_pub_plot(stack_p, file.path(locus_dir, "stacked_manhattan"))
  }

  .coloc_save_base_plot(function() coloc::plot_dataset(D1),
                        file.path(locus_dir, "coloc_dataset_exposure"))
  .coloc_save_base_plot(function() coloc::plot_dataset(D2),
                        file.path(locus_dir, "coloc_dataset_outcome"))

  if (!is.null(abf_res)) {
    s <- as.numeric(abf_res$summary)
    abf_summary <- tibble::tibble(
      locus_id  = locus_label,
      nsnps     = abf_res$summary["nsnps"],
      PP.H0     = unname(abf_res$summary["PP.H0.abf"]),
      PP.H1     = unname(abf_res$summary["PP.H1.abf"]),
      PP.H2     = unname(abf_res$summary["PP.H2.abf"]),
      PP.H3     = unname(abf_res$summary["PP.H3.abf"]),
      PP.H4     = unname(abf_res$summary["PP.H4.abf"])
    )
    if (!is.null(abf_res$results) && "snp" %in% names(abf_res$results)) {
      top <- abf_res$results[order(-abf_res$results$SNP.PP.H4)[1], , drop = FALSE]
      abf_summary$top_snp <- as.character(top$snp)
    }
    utils::write.csv(abf_summary, file.path(locus_dir, "coloc_abf_summary.csv"), row.names = FALSE)
    coloc_plot_sensitivity(
      abf_res,
      basepath  = file.path(locus_dir, "coloc_sensitivity"),
      exp_label = exp_name,
      out_label = out_name
    )
  }

  if (!is.null(susie_res) && !is.null(susie_res$summary) && NROW(susie_res$summary) > 0) {
    susie_tbl <- tibble::as_tibble(susie_res$summary)
    susie_tbl$locus_id <- locus_label
    utils::write.csv(susie_tbl, file.path(locus_dir, "coloc_susie_summary.csv"),
                     row.names = FALSE)
  }

  utils::write.csv(harm, file.path(locus_dir, "coloc_aligned_data.csv"), row.names = FALSE)
  invisible(NULL)
}

.coloc_panukb_outcome_fetcher <- function(rec, ancestry, cache_dir, verbose) {
  function(chr, start, end) {
    coloc_fetch_outcome_panukb_region(
      rec = rec, ancestry = ancestry, chr = chr, start = start, end = end,
      cache_dir = cache_dir, verbose = verbose
    )
  }
}
