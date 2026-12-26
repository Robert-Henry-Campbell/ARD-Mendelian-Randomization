skip_if_not_installed("coloc")
skip_if_not_installed("susieR")

ctd <- local({
  utils::data("coloc_test_data", package = "coloc", envir = environment())
  coloc_test_data
})

QUANT <- function(N) list(N = N, type = "quant", ncase = NA_real_, ncontrol = NA_real_, s = NA_real_)
CC    <- function(N, s = 0.3) list(N = N, type = "cc", ncase = N * s, ncontrol = N * (1 - s), s = s)

region_from <- function(D, beta = D$beta, se = sqrt(D$varbeta)) {
  tibble::tibble(
    SNP = paste0("rs", seq_along(beta)), chr = 1L, pos = seq_along(beta),
    effect_allele = "A", other_allele = "G",
    beta = beta, se = se, eaf = rep_len(D$MAF, length(beta)),
    pval = 2 * stats::pnorm(-abs(beta / se))
  )
}

scale_to_maxz <- function(D, maxz) D$beta * maxz / max(abs(D$beta / sqrt(D$varbeta)))

mock_ld <- function(LD) {
  rs <- paste0("rs", seq_len(nrow(LD)))
  dimnames(LD) <- list(rs, rs)
  function(harm, ...) list(matrix = LD, canon = stats::setNames(paste0("chr1_", seq_len(nrow(LD))), rs))
}

run_locus <- function(exp_region, out_region, exp_meta, out_meta, LD = ctd$D1$LD,
                      priors = list(p1 = 1e-4, p2 = 1e-4, p12 = 1e-5),
                      plot_dir = "", mock_locus_ld = TRUE) {
  if (mock_locus_ld) local_mocked_bindings(.coloc_locus_ld = mock_ld(LD), .package = "ardmr")
  logs <- character()
  prev_thr <- logger::log_threshold()
  logger::log_threshold(logger::TRACE)
  logger::log_appender(function(lines) logs <<- c(logs, lines))
  on.exit({ logger::log_appender(logger::appender_console); logger::log_threshold(prev_thr) }, add = TRUE)
  res <- suppressMessages(suppressWarnings(ardmr:::.coloc_run_one_locus(
    locus = data.frame(chr = "1", start = 1L, end = nrow(exp_region)),
    iv_pos = data.frame(SNP = character(), chr = character(), pos = integer()),
    exposure_region_fetcher = function(...) exp_region, exp_meta = exp_meta, ancestry = "EUR",
    outcome_region_fetcher = function(...) out_region, outcome_metadata = out_meta,
    plot_dir = plot_dir, cache_dir = tempdir(), priors = priors,
    susie_always = TRUE, verbose = TRUE
  )))
  attr(res, "logs") <- logs
  res
}

OLD_COLS <- c("locus_id", "chr", "start", "end", "n_ivs_in_locus", "n_snps_used",
              "pp_h3_abf", "pp_h4_abf", "pp_h4_susie_max", "method_passed", "coloc_dir")

for (combo in list(list("quant/quant", QUANT(1000), QUANT(1000)),
                   list("quant/cc",    QUANT(1000), CC(1000)),
                   list("cc/cc",       CC(1000),    CC(1000)))) {
  test_that(paste0(combo[[1]], ": coloc.susie runs and finds the shared variant"), {
    res <- run_locus(region_from(ctd$D1), region_from(ctd$D2), combo[[2]], combo[[3]])
    expect_false(any(grepl("s must be between", attr(res, "logs"))))
    expect_equal(res$susie_status, "ok")
    expect_gt(res$pp_h4_susie_max, 0.8)
    expect_equal(res$method_passed, "abf")
  })
}

test_that("a high SuSiE PP.H4 does not pass a locus when ABF PP.H4 <= PP.H3", {
  local_mocked_bindings(coloc.abf = function(...) list(summary = c(nsnps = 500, PP.H0.abf = 0, PP.H1.abf = 0,
                                                                   PP.H2.abf = 0, PP.H3.abf = 0.5, PP.H4.abf = 0.5)),
                        .package = "coloc")
  res <- run_locus(region_from(ctd$D1), region_from(ctd$D2), CC(1000), CC(1000))
  expect_equal(res$susie_status, "ok")
  expect_gt(res$pp_h4_susie_max, 0.8)
  expect_equal(res$pp_h4_abf, 0.5)
  expect_equal(res$method_passed, "none")
})

test_that("mr_business_logic passes coloc on ABF only", {
  inp <- make_synthetic_mr_inputs()
  local_mocked_bindings(coloc_business_logic = function(...) tibble::tibble(
    locus_id = c("a", "b"), pp_h3_abf = c(0.5, 0.6), pp_h4_abf = c(0.3, 0.4), pp_h4_susie_max = c(0.99, NA),
    method_passed = "none", coloc_dir = NA_character_, susie_status = c("ok", "no_cs")), .package = "ardmr")
  out <- mr_business_logic(
    MR_df = inp$MR_df[1, ], exposure_snps = inp$exposure_snps,
    sensitivity_enabled = c(SYNTH_SENSITIVITY_ENABLED, "coloc"), sensitivity_pass_min = 4L,
    scatterplot = FALSE, snpforestplot = FALSE, leaveoneoutplot = FALSE, plot_output_dir = "",
    cache_dir = tempdir(), verbose = FALSE,
    coloc_opts = list(exposure_region_fetcher = function(...) NULL, exposure_metadata = list(N = 1e5),
                      outcome_fetcher_factory = function(rec) function(...) NULL,
                      outcome_metadata_fn = function(rec) list(N = 5e4)))
  expect_equal(out$MR_df$results_coloc_n_loci_total[1], 2L)
  expect_equal(out$MR_df$results_coloc_n_loci_pass[1], 0L)
  expect_equal(out$MR_df$results_coloc_max_PPH4[1], 0.4)
  expect_equal(out$MR_df$results_coloc_PPH3[1], 0.6)
  expect_equal(out$MR_df$results_coloc_method[1], "none")
})

test_that("no credible set is reported as no_cs and logged", {
  res <- run_locus(region_from(ctd$D1), region_from(ctd$D2, scale_to_maxz(ctd$D2, 4.5)), CC(1000), CC(1000))
  expect_equal(res$susie_status, "no_cs")
  expect_true(is.na(res$pp_h4_susie_max))
  expect_true(is.finite(res$pp_h4_abf))
  expect_true(any(grepl("coloc.susie at chr1_1_500: no_cs", attr(res, "logs"))))
})

test_that("max |z| < 4 in a trait skips SuSiE before computing LD", {
  n_ld <- 0L
  local_mocked_bindings(.coloc_locus_ld = function(...) { n_ld <<- n_ld + 1L; NULL }, .package = "ardmr")
  res <- run_locus(region_from(ctd$D1), region_from(ctd$D2, scale_to_maxz(ctd$D2, 3.5)),
                   CC(1000), CC(1000), mock_locus_ld = FALSE)
  expect_equal(n_ld, 0L)
  expect_equal(res$susie_status, "weak_signal")
  expect_true(is.na(res$pp_h4_susie_max))
  expect_true(is.finite(res$pp_h4_abf))
})

test_that("a missing se does not drop the locus row", {
  se <- sqrt(ctd$D1$varbeta); se[10] <- NA
  res <- run_locus(region_from(ctd$D1, se = se), region_from(ctd$D2), CC(1000), CC(1000))
  expect_equal(nrow(res), 1L)
  expect_false(is.na(res$susie_status))
  expect_true(is.finite(res$pp_h4_abf))
  expect_equal(res$method_passed, "abf")
})

test_that("an LD failure is logged and reported as no_ld", {
  local_mocked_bindings(compute_ld_matrix = function(...) stop("PLINK boom"), .package = "ardmr")
  res <- run_locus(region_from(ctd$D1), region_from(ctd$D2), CC(1000), CC(1000), mock_locus_ld = FALSE)
  expect_equal(res$susie_status, "no_ld")
  expect_true(any(grepl("PLINK boom", attr(res, "logs"))))
  expect_true(is.finite(res$pp_h4_abf))
})

test_that("susie_status is appended without changing the existing columns", {
  res <- run_locus(region_from(ctd$D1), region_from(ctd$D2), CC(1000), CC(1000))
  expect_equal(names(res), c(OLD_COLS, "susie_status"))
  expect_equal(names(ardmr:::.coloc_empty_result_tbl()), c(OLD_COLS, "susie_status"))
})

test_that("pipeline priors and repeat_until_convergence = FALSE reach coloc.susie", {
  got <- NULL
  local_mocked_bindings(coloc.susie = function(dataset1, dataset2, ...) {
    got <<- list(...)
    data.table::data.table(nsnps = NA)
  }, .package = "coloc")
  res <- run_locus(region_from(ctd$D1), region_from(ctd$D2), QUANT(1000), CC(1000),
                   priors = list(p1 = 2e-4, p2 = 3e-4, p12 = 4e-6))
  expect_equal(got[c("p1", "p2", "p12")], list(p1 = 2e-4, p2 = 3e-4, p12 = 4e-6))
  expect_false(got$susie.args$repeat_until_convergence)
  expect_equal(res$susie_status, "no_cs")
})

test_that("a non-converging SuSiE fit stops instead of escalating", {
  L <- ctd$D1$LD
  L2 <- rbind(cbind(L, L[, 105]), c(L[105, ], 1))
  exp_region <- region_from(ctd$D1, c(ctd$D1$beta, -ctd$D1$beta[105]), sqrt(c(ctd$D1$varbeta, ctd$D1$varbeta[105])))
  out_region <- region_from(ctd$D2, c(ctd$D2$beta, ctd$D2$beta[105]), sqrt(c(ctd$D2$varbeta, ctd$D2$varbeta[105])))
  el <- system.time(res <- run_locus(exp_region, out_region, CC(1000), CC(1000), LD = L2))[["elapsed"]]
  expect_match(res$susie_status, "^error:")
  expect_true(is.na(res$pp_h4_susie_max))
  expect_true(is.finite(res$pp_h4_abf))
  expect_lt(el, 60)
})

test_that("an artefact failure keeps the locus row", {
  local_mocked_bindings(.coloc_save_locus_artefacts = function(...) stop("unable to start device 'cairo_pdf'"),
                        .package = "ardmr")
  res <- run_locus(region_from(ctd$D1), region_from(ctd$D2, scale_to_maxz(ctd$D2, 3.5)), CC(1000), CC(1000),
                   plot_dir = withr::local_tempdir())
  expect_equal(nrow(res), 1L)
  expect_true(is.finite(res$pp_h4_abf))
  expect_true(any(grepl("coloc artefacts failed", attr(res, "logs"))))
})

test_that(".harmonise_ld_signs() flips element-wise and keeps NA local", {
  ld <- matrix(c(1.0,  NA, 0.2,
                 NA,  1.0, 0.3,
                 0.2, 0.3, 1.0), 3, 3)
  out <- ardmr:::.harmonise_ld_signs(
    ld_mat = ld,
    bim_alleles      = list(A1 = c("A", "C", "G"), A2 = c("T", "G", "A")),
    exposure_alleles = list(effect = c("T", "C", "G"), other = c("A", "G", "A")),
    snps = c("rs1", "rs2", "rs3")
  )
  expect_equal(sum(is.na(out$matrix)), 2L)
  expect_equal(out$matrix[1, 3], -0.2)
  expect_equal(out$matrix[2, 3], 0.3)
  expect_equal(diag(out$matrix), c(1, 1, 1))
})

write_plink_fileset <- function(prefix, G, bim) {
  code <- c(`2` = 0L, `1` = 2L, `0` = 3L)
  nb <- ceiling(nrow(G) / 4)
  body <- unlist(lapply(seq_len(ncol(G)), function(j) {
    g <- c(code[as.character(G[, j])], rep(0L, nb * 4 - nrow(G)))
    as.raw(colSums(matrix(g, 4) * c(1L, 4L, 16L, 64L)))
  }))
  writeBin(c(as.raw(c(0x6c, 0x1b, 0x01)), body), paste0(prefix, ".bed"))
  utils::write.table(bim, paste0(prefix, ".bim"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  utils::write.table(data.frame(paste0("f", seq_len(nrow(G))), paste0("i", seq_len(nrow(G))), 0, 0, 1, -9),
                     paste0(prefix, ".fam"), quote = FALSE, row.names = FALSE, col.names = FALSE)
}

test_that("compute_ld_matrix() signs r on the effect allele when the .bim A1 is the major allele", {
  skip_if(is.null(tryCatch(ardmr:::.find_plink_bin(), error = function(e) NULL)), "no PLINK binary")
  d <- withr::local_tempdir()
  set.seed(7)
  x <- stats::rbinom(80, 2, 0.3)
  G <- cbind(rs1 = 2L - x, rs2 = x, rs3 = pmin(2L, x + stats::rbinom(80, 1, 0.3)))
  bim <- data.frame(1, colnames(G), 0, c(1000, 2000, 3000), c("A", "C", "A"), c("G", "T", "C"))
  write_plink_fileset(file.path(d, "EUR"), G, bim)
  local_mocked_bindings(ld_reference_checker = function(...) list(bfile_prefix = file.path(d, "EUR"), present = TRUE,
                                                                  downloaded = FALSE, aborted = FALSE),
                        .package = "ardmr")
  exp <- tibble::tibble(SNP = colnames(G), id.exposure = "x", beta.exposure = 0.1, se.exposure = 0.01,
                        pval.exposure = 1e-8, effect_allele.exposure = bim[[5]], other_allele.exposure = bim[[6]])
  cache <- file.path(d, "cache")
  r1 <- compute_ld_matrix(exp, "EUR", cache_dir = cache, confirm = "no", verbose = FALSE, include_dropped = FALSE)
  expect_equal(unname(r1$matrix), unname(stats::cor(G)), tolerance = 1e-4)
  expect_lt(r1$matrix["rs1", "rs2"], -0.99)

  exp2 <- exp
  exp2$effect_allele.exposure[3] <- bim[3, 6]; exp2$other_allele.exposure[3] <- bim[3, 5]
  r2 <- compute_ld_matrix(exp2, "EUR", cache_dir = cache, confirm = "no", verbose = FALSE, include_dropped = FALSE)
  expect_false(r2$cached)
  s <- c(1, 1, -1)
  expect_equal(unname(r2$matrix), unname(stats::cor(G) * outer(s, s)), tolerance = 1e-4)
})
