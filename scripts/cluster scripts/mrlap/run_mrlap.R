#!/usr/bin/env Rscript

# Run one stringent (P < 5e-8) directed comparison from the all-sources
# TwoSampleMR object. Normalized full-GWAS files are cached for reuse.

library_path <- Sys.getenv(
  "R_LIBS_USER",
  "/vast/palmer/pi/polimanti/ellen_m/immune/renv/library/R-4.2/x86_64-pc-linux-gnu"
)
.libPaths(unique(c(library_path, .libPaths())))

if (!requireNamespace("MRlap", quietly = TRUE)) {
  stop("MRlap is not visible to this R process. R_LIBS_USER=", library_path,
       "; active .libPaths(): ", paste(.libPaths(), collapse = " | "))
}

suppressPackageStartupMessages({
  library(data.table)
  library(MRlap)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: run_mrlap.R <stringent_5e8_index> <cache_dir>")
}
pair_key <- paste0("stringent_5e8_", args[[1L]])
cache_root <- args[[2L]]

project_dir <- Sys.getenv("PROJECT_DIR", "/vast/palmer/project/polimanti/ellen_m/immune")
input_rds <- Sys.getenv(
  "MR_PAIRS_RDS",
  file.path(project_dir, "results/two_sample_mr/bidirectional_all_sources/twosamplemr_all_pair_results.rds")
)
results_dir <- Sys.getenv(
  "MRLAP_RESULTS_DIR",
  file.path(project_dir, "results/two_sample_mr/mrlap_all_sources_5e8_v2")
)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_root, recursive = TRUE, showWarnings = FALSE)

plink <- Sys.getenv("PLINK_BIN", "/vast/palmer/apps/avx2/software/PLINK/1.9b_6.21-x86_64/plink")
bfile <- Sys.getenv("LD_BFILE", "/gpfs/gibbs/pi/polimanti/LDSC_1000G/g1000_eur")
ld_dir <- Sys.getenv("MRLAP_LD_DIR", "/gpfs/gibbs/pi/polimanti/LDSC_files/eur_w_ld_chr/")
hm3 <- Sys.getenv("MRLAP_HM3", "/gpfs/gibbs/pi/polimanti/LDSC_files/eur_w_ld_chr/w_hm3.snplist")

# Update these defaults if your files have moved. Environment variables with
# names MRLAP_FILE_<SAFE_TRAIT_NAME> can override individual input paths.
trait_paths <- c(
  "AoU Loneliness" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/primary_clean/UCLA_loneliness_scale_eur.tsv",
  "PanUKB Loneliness" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/primary_clean/005_Loneliness_isolation_PanUKB_clean.tsv.gz",
  "METAL Loneliness" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/loneliness_metal/Loneliness_PanUKB_AoU_METAL_combined.tsv.gz",
  "Triglycerides" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/metal_ivw/Triglycerides_METAL_combined.tsv.gz",
  "Depression" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/primary_clean/012_Depression_PGC_clean.tsv.gz",
  "Type 2 Diabetes" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/primary_clean/006_Type_2_Diabetes_clean.tsv.gz",
  "Neutrophils" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/metal_ivw/Neutrophils_METAL_combined.tsv.gz"
)
safe_name <- function(x) gsub("[^A-Za-z0-9]+", "_", x)
for (trait in names(trait_paths)) {
  env_name <- paste0("MRLAP_FILE_", safe_name(trait))
  override <- Sys.getenv(env_name, unset = "")
  if (nzchar(override)) trait_paths[[trait]] <- override
}

pair_result <- file.path(results_dir, paste0("mrlap_", pair_key, ".rds"))
pair_status <- file.path(results_dir, paste0("mrlap_", pair_key, ".status.txt"))
reuse_result <- file.exists(pair_result) && file.info(pair_result)$size > 0

if (!file.exists(input_rds)) stop("TwoSampleMR pair object not found: ", input_rds)
if (!file.exists(plink) || !all(file.exists(paste0(bfile, c(".bed", ".bim", ".fam"))))) {
  stop("PLINK executable or reference panel not found; check PLINK_BIN and LD_BFILE.")
}
if (!dir.exists(ld_dir) || !file.exists(hm3)) stop("MRlap LDSC inputs not found; check MRLAP_LD_DIR and MRLAP_HM3.")
if (!requireNamespace("SNPlocs.Hsapiens.dbSNP155.GRCh38", quietly = TRUE)) {
  stop("Install SNPlocs.Hsapiens.dbSNP155.GRCh38 in this R library to map GRCh38 coordinate IDs.")
}

pairs <- readRDS(input_rds)
if (!pair_key %in% names(pairs)) stop("Missing pair key in RDS: ", pair_key)
pair <- pairs[[pair_key]]
status <- pair$status
if (is.null(status) || nrow(status) != 1L ||
    !identical(as.character(status$run_status[[1L]]), "completed") ||
    !isTRUE(all.equal(as.numeric(status$p_threshold[[1L]]), 5e-8))) {
  stop("Refusing to run: source comparison is not a completed 5e-8 analysis: ", pair_key)
}
exposure_name <- as.character(status$exposure[[1L]])
outcome_name <- as.character(status$outcome[[1L]])
needed_traits <- c(exposure_name, outcome_name)
if (any(!needed_traits %in% names(trait_paths))) {
  stop("No configured full-summary-statistics path for: ",
       paste(setdiff(needed_traits, names(trait_paths)), collapse = ", "))
}

norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
find_col <- function(nms, candidates) {
  hit <- match(norm(candidates), norm(nms), nomatch = 0L)
  hit <- hit[hit > 0L]
  if (length(hit)) nms[[hit[[1L]]]] else NULL
}
as_num <- function(x) suppressWarnings(as.numeric(gsub(",", "", as.character(x))))
parse_coord <- function(x) {
  m <- regmatches(as.character(x), regexec("^(?:chr)?([^:]+):([0-9]+)(?::.*)?$", as.character(x),
                                          perl = TRUE, ignore.case = TRUE))
  ok <- lengths(m) >= 3L
  chr <- bp <- rep(NA_character_, length(x))
  if (any(ok)) {
    chr[ok] <- vapply(m[ok], `[[`, character(1), 2L)
    bp[ok] <- vapply(m[ok], `[[`, character(1), 3L)
  }
  list(chr = chr, bp = as_num(bp), ok = ok)
}

dbsnp <- SNPlocs.Hsapiens.dbSNP155.GRCh38::SNPlocs.Hsapiens.dbSNP155.GRCh38
seqnames <- GenomeInfoDb::seqlevels(dbsnp)
iupac <- Biostrings::IUPAC_CODE_MAP
decode <- function(code) {
  if (is.na(code) || !code %in% names(iupac)) return(character())
  strsplit(unname(iupac[code]), "", fixed = TRUE)[[1L]]
}
complement <- function(a) chartr("ACGT", "TGCA", toupper(a))

map_coordinates <- function(x, trait) {
  is_coordinate <- !grepl("^rs[0-9]+$", x$SNP, ignore.case = TRUE)
  rows <- which(is_coordinate)
  if (!length(rows)) return(x)
  chr <- sub("^chr", "", x$CHR[rows], ignore.case = TRUE)
  bp <- as.integer(x$POS[rows])
  seq <- ifelse(chr %in% seqnames, chr, paste0("chr", chr))
  mapped <- rep(NA_character_, length(rows))
  batch_size <- 50000L
  n_batches <- ceiling(length(rows) / batch_size)
  for (batch in seq_len(n_batches)) {
    ii <- seq.int((batch - 1L) * batch_size + 1L, min(batch * batch_size, length(rows)))
    valid <- which(!is.na(bp[ii]) & bp[ii] > 0 & seq[ii] %in% seqnames)
    if (length(valid)) {
      q <- GenomicRanges::GRanges(seq[ii][valid], IRanges::IRanges(bp[ii][valid], bp[ii][valid]))
      hit <- BSgenome::snpsByOverlaps(dbsnp, q)
      if (length(hit)) {
        ov <- GenomicRanges::findOverlaps(q, hit, ignore.strand = TRUE)
        if (length(ov)) {
          meta <- S4Vectors::mcols(hit)
          ids <- as.character(meta$RefSNP_id)
          ids <- ifelse(grepl("^rs", ids, ignore.case = TRUE), ids, paste0("rs", ids))
          alleles <- as.character(meta$alleles_as_ambig)
          by_query <- vector("list", length(ii))
          qh <- S4Vectors::queryHits(ov); sh <- S4Vectors::subjectHits(ov)
          for (k in seq_along(qh)) {
            local <- valid[[qh[[k]]]]
            original <- rows[ii[[local]]]
            db_alleles <- decode(alleles[[sh[[k]]]])
            a <- c(x$ALT[[original]], x$REF[[original]])
            direct <- length(db_alleles) == 2L && identical(sort(db_alleles), sort(a))
            strand <- length(db_alleles) == 2L && identical(sort(db_alleles), sort(complement(a)))
            if (direct || strand) by_query[[local]] <- c(by_query[[local]], ids[[sh[[k]]]])
          }
          for (local in seq_along(by_query)) {
            ids_one <- unique(by_query[[local]])
            if (length(ids_one) == 1L) mapped[ii[[local]]] <- ids_one
          }
        }
      }
    }
    message(trait, " rsID mapping batch ", batch, "/", n_batches,
            ": mapped ", sum(!is.na(mapped[ii])), " of ", length(ii))
  }
  x$SNP[rows] <- mapped
  x <- x[!is.na(SNP) & grepl("^rs[0-9]+$", SNP, ignore.case = TRUE)]
  dup <- x[, .N, by = SNP][N > 1L, SNP]
  if (length(dup)) x <- x[!SNP %chin% dup]
  x
}

normalize_trait <- function(trait) {
  path <- trait_paths[[trait]]
  if (!file.exists(path)) stop("Input file not found for ", trait, ": ", path)
  fi <- file.info(path)
  cache_file <- file.path(cache_root, paste0(safe_name(trait), "__", fi$size, "_", as.numeric(fi$mtime), "_v2.rds"))
  if (file.exists(cache_file)) {
    message("Reusing normalized trait cache: ", cache_file)
    return(readRDS(cache_file))
  }

  header <- names(fread(path, nrows = 0L, showProgress = FALSE, check.names = FALSE))
  aliases <- list(
    SNP = c("SNP", "rsid", "rsids", "MarkerName", "variant_id", "ID"),
    CHR = c("CHR", "CHROM", "CHROMOSOME", "chr", "#chrom"),
    POS = c("BP", "POS", "GENPOS", "base_pair_location", "position"),
    ALT = c("A1", "ALT", "effect_allele", "Allele1", "ALLELE1"),
    REF = c("A2", "REF", "other_allele", "Allele2", "ALLELE0"),
    BETA = c("BETA", "beta", "beta_meta", "Effect"),
    SE = c("SE", "se", "se_meta", "standard_error", "sebeta", "StdErr"),
    N = c("N", "samplesize", "sample_size", "total_n"),
    NCASE = c("Ncase", "N_cases", "Nca", "n_case"),
    NCONTROL = c("Ncontrol", "N_controls", "Nco", "n_control"),
    TEST = c("TEST")
  )
  chosen <- lapply(aliases, function(a) find_col(header, a))
  select <- unique(na.omit(unlist(chosen, use.names = FALSE)))
  if (!length(select)) stop("Could not identify columns in ", path)
  raw <- fread(path, select = select, showProgress = TRUE, check.names = FALSE)
  get <- function(key, default = NA_character_) {
    nm <- chosen[[key]]
    if (is.null(nm)) rep(default, nrow(raw)) else raw[[nm]]
  }
  if (identical(trait, "AoU Loneliness") && !is.null(chosen$TEST)) raw <- raw[get("TEST") == "ADD"]
  if (identical(trait, "AoU Loneliness")) {
    # Refresh selected fields after additive-test filtering.
    get <- function(key, default = NA_character_) {
      nm <- chosen[[key]]
      if (is.null(nm)) rep(default, nrow(raw)) else raw[[nm]]
    }
  }
  snp <- trimws(as.character(get("SNP")))
  cc <- parse_coord(snp)
  chr <- as.character(get("CHR")); pos <- as_num(get("POS"))
  fill <- (is.na(chr) | !nzchar(chr) | is.na(pos)) & cc$ok
  chr[fill] <- cc$chr[fill]; pos[fill] <- cc$bp[fill]
  beta <- as_num(get("BETA")); se <- as_num(get("SE"))
  n <- as_num(get("N"))
  ncase <- as_num(get("NCASE")); ncontrol <- as_num(get("NCONTROL"))
  # For binary traits, MRlap requires total N rather than effective N.
  if (any(is.finite(ncase) & is.finite(ncontrol))) {
    total_case_control_n <- ncase + ncontrol
    use_total <- is.finite(ncase) & is.finite(ncontrol) & total_case_control_n > 0
    n[use_total] <- total_case_control_n[use_total]
  }
  # Use participant counts rather than PanUKB's effective N (243,335).
  # METAL combines these independent samples and has no per-variant N column.
  if (identical(trait, "AoU Loneliness")) n[] <- 171869
  if (identical(trait, "PanUKB Loneliness")) n[] <- 74098 + 339838
  if (identical(trait, "METAL Loneliness")) n[] <- 74098 + 339838 + 171869
  x <- data.table(
    SNP = snp, CHR = chr, POS = pos,
    ALT = toupper(trimws(as.character(get("ALT")))),
    REF = toupper(trimws(as.character(get("REF")))),
    BETA = beta, SE = se, N = n
  )
  x <- x[!is.na(SNP) & nzchar(SNP) & ALT %chin% c("A", "C", "G", "T") &
           REF %chin% c("A", "C", "G", "T") & is.finite(BETA) &
           is.finite(SE) & SE > 0 & is.finite(N) & N > 0]
  x[, SNP := sub("^RS", "rs", SNP, ignore.case = TRUE)]
  x <- map_coordinates(x, trait)
  duplicates <- x[, .N, by = SNP][N > 1L, SNP]
  if (length(duplicates)) x <- x[!SNP %chin% duplicates]
  if (!nrow(x)) stop("No usable rsID variants remain for ", trait)
  if (any(!grepl("^rs[0-9]+$", x$SNP, ignore.case = TRUE))) {
    stop("Non-rsID identifiers remain in normalized input for ", trait)
  }
  saveRDS(x, cache_file, compress = "gzip")
  message("Cached ", trait, ": ", format(nrow(x), big.mark = ","), " variants at ", cache_file)
  x
}

if (reuse_result) {
  message("Reusing completed MRlap result: ", pair_result)
  result <- readRDS(pair_result)
} else {
  message("Running MRlap: ", exposure_name, " -> ", outcome_name, " (", pair_key, ")")
  message("MRlap version: ", as.character(packageVersion("MRlap")))
  exposure <- normalize_trait(exposure_name)
  outcome <- normalize_trait(outcome_name)

  # MRlap needs full GWAS inputs for cross-trait LDSC; it selects and prunes
  # instruments internally. This is why we pass normalized full-trait tables,
  # rather than the already-clumped harmonized TwoSampleMR rows.
  pair_log_dir <- file.path(results_dir, "logs", pair_key)
  dir.create(pair_log_dir, recursive = TRUE, showWarnings = FALSE)
  old_wd <- getwd()
  setwd(pair_log_dir)
  result <- tryCatch(
    MRlap::MRlap(
      exposure = as.data.frame(exposure), exposure_name = safe_name(exposure_name),
      outcome = as.data.frame(outcome), outcome_name = safe_name(outcome_name),
      ld = ld_dir, hm3 = hm3, MR_threshold = 5e-8,
      MR_pruning_dist = 500, MR_pruning_LD = 0.001,
      MR_reverse = 1e-3, MR_plink = plink, MR_bfile = bfile,
      save_logfiles = TRUE, verbose = TRUE
    ), error = function(e) {
      writeLines(paste("FAILED", conditionMessage(e)), pair_status)
      stop(e)
    }, finally = setwd(old_wd)
  )
  saveRDS(result, pair_result, compress = "gzip")
  writeLines("COMPLETED", pair_status)
}

scalar <- function(x, key) {
  v <- x[[key]]
  if (is.null(v) || !length(v)) NA_real_ else suppressWarnings(as.numeric(v[[1L]]))
}
mr <- result$MRcorrection; ldsc <- result$LDSC; arch <- result$GeneticArchitecture
summary_row <- data.table(
  pair_key = pair_key, exposure = exposure_name, outcome = outcome_name,
  threshold = 5e-8, n_instruments = scalar(mr, "m_IVs"),
  observed_effect = scalar(mr, "observed_effect"), observed_se = scalar(mr, "observed_effect_se"),
  observed_p = scalar(mr, "observed_effect_p"),
  corrected_effect = scalar(mr, "corrected_effect"), corrected_se = scalar(mr, "corrected_effect_se"),
  corrected_p = scalar(mr, "corrected_effect_p"),
  p_observed_vs_corrected = scalar(mr, "p_difference"),
  h2_exposure = scalar(ldsc, "h2_exp"), h2_exposure_se = scalar(ldsc, "h2_exp_se"),
  h2_outcome = scalar(ldsc, "h2_out"), h2_outcome_se = scalar(ldsc, "h2_out_se"),
  cross_trait_rg = scalar(ldsc, "rg"), cross_trait_intercept = scalar(ldsc, "int_crosstrait"),
  polygenicity = scalar(arch, "polygenicity"), per_snp_heritability = scalar(arch, "perSNP_heritability")
)
fwrite(summary_row, file.path(results_dir, paste0("mrlap_", pair_key, ".csv")))

# Rewrite the combined table from completed per-pair CSVs. Array concurrency is
# limited to one, so this avoids concurrent writes and supports safe resuming.
part_files <- list.files(results_dir, pattern = "^mrlap_stringent_5e8_[0-9]+\\.csv$", full.names = TRUE)
if (length(part_files)) {
  combined <- rbindlist(lapply(part_files, fread), fill = TRUE, use.names = TRUE)
  setorder(combined, pair_key)
  fwrite(combined, file.path(results_dir, "mrlap_all_pairs_summary.csv"))
}
message("Saved pair result and updated summary under: ", results_dir)
