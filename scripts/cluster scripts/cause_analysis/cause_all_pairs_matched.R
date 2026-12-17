#!/usr/bin/env Rscript

# Run the bidirectional CAUSE network for TG, T2D, Depression, and the three
# separate loneliness GWAS. Coordinate IDs are mapped to dbSNP rsIDs before
# merging. Coordinate mapping is chunked and cached.

suppressPackageStartupMessages({
  library(data.table)
  library(cause)
  library(ieugwasr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 2L) {
  stop("Usage: cause_all_pairs_matched.R <output_dir> [pair_name]")
}
out_dir <- args[[1L]]
requested_pair <- if (length(args) == 2L) args[[2L]] else NULL
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cache_dir <- file.path(out_dir, "build_matched_cache_v2")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
normalized_cache_dir <- Sys.getenv(
  "CAUSE_NORMALIZED_CACHE_DIR",
  file.path(cache_dir, "normalized_inputs")
)
dir.create(normalized_cache_dir, recursive = TRUE, showWarnings = FALSE)

P_THRESHOLD <- 1e-3
CLUMP_KB <- 10000
CLUMP_R2 <- 0.01
PARAM_SAMPLE_N <- 1000000L
MAP_BATCH_SIZE <- 100000L
SEED <- 100L

PLINK_BIN <- "/vast/palmer/apps/avx2/software/PLINK/1.9b_6.21-x86_64/plink"
LD_BFILE <- "/gpfs/gibbs/pi/polimanti/LDSC_1000G/g1000_eur"

# These paths follow the latest supplied/previous workflow. Update any path
# whose source file has moved during the storage migration.
GWAS_PATHS <- c(
  "AoU Loneliness" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/primary_clean/UCLA_loneliness_scale_eur.tsv",
  "PanUKB Loneliness" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/primary_clean/005_Loneliness_isolation_PanUKB_clean.tsv.gz",
  "Loneliness (Metal)" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/loneliness_metal/Loneliness_PanUKB_AoU_METAL_combined.tsv.gz",
  "Triglycerides" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/metal_ivw/Triglycerides_METAL_combined.tsv.gz",
  "T2D" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/primary_clean/006_Type_2_Diabetes_clean.tsv.gz",
  "Depression" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/primary_clean/012_Depression_PGC_clean.tsv.gz",
  "Neutrophils" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/metal_ivw/Neutrophils_METAL_combined.tsv.gz"
)

CORE_TRAITS <- c("Triglycerides", "T2D", "Depression", "Neutrophils")
LONELINESS_TRAITS <- c("AoU Loneliness", "PanUKB Loneliness", "Loneliness (Metal)")
safe_file <- function(x) gsub("[^A-Za-z0-9]+", "_", x)
COORDINATE_BUILDS <- c(
  "AoU Loneliness" = "GRCh38",
  "Loneliness (Metal)" = "GRCh38"
)

loneliness_core_edges <- CJ(
  exposure = LONELINESS_TRAITS,
  outcome = CORE_TRAITS,
  sorted = FALSE
)
core_edges <- as.data.table(t(combn(CORE_TRAITS, 2L)))
setnames(core_edges, c("exposure", "outcome"))
edges <- rbindlist(list(loneliness_core_edges, core_edges), use.names = TRUE)
directed_edges <- rbindlist(list(
  copy(edges), edges[, .(exposure = outcome, outcome = exposure)]
), use.names = TRUE)
pair_specs <- setNames(
  lapply(seq_len(nrow(directed_edges)), function(i) {
    c(directed_edges$exposure[[i]], directed_edges$outcome[[i]])
  }),
  vapply(seq_len(nrow(directed_edges)), function(i) {
    paste(safe_file(directed_edges$exposure[[i]]),
          "to", safe_file(directed_edges$outcome[[i]]), sep = "_")
  }, character(1))
)

if (!is.null(requested_pair) && !requested_pair %in% names(pair_specs)) {
  stop("Unknown pair '", requested_pair, "'. Valid pair names: ",
       paste(names(pair_specs), collapse = ", "))
}
selected_analyses <- if (is.null(requested_pair)) names(pair_specs) else requested_pair
selected_traits <- unique(unlist(pair_specs[selected_analyses], use.names = FALSE))
message("Running only: ", paste(selected_analyses, collapse = ", "))

selected_paths <- GWAS_PATHS[selected_traits]
missing_paths <- selected_paths[!file.exists(selected_paths)]
if (length(missing_paths)) {
  stop("GWAS input file(s) not found: ", paste(missing_paths, collapse = "; "))
}
if (!file.exists(PLINK_BIN)) stop("PLINK executable not found: ", PLINK_BIN)
if (!all(file.exists(paste0(LD_BFILE, c(".bed", ".bim", ".fam"))))) {
  stop("PLINK reference panel is missing .bed/.bim/.fam files: ", LD_BFILE)
}

loo_version <- as.character(packageVersion("loo"))
if (!identical(loo_version, "2.9.0")) {
  stop("This CAUSE setup requires loo 2.9.0; loaded version is ", loo_version)
}

needed_bioc <- c("SNPlocs.Hsapiens.dbSNP155.GRCh38", "BSgenome", "GenomicRanges",
                 "IRanges", "S4Vectors", "Biostrings", "GenomeInfoDb")
missing_bioc <- needed_bioc[
  !vapply(needed_bioc, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_bioc)) {
  stop("Install required GRCh38 mapping package(s) in this R 4.2 library: ",
       paste(missing_bioc, collapse = ", "))
}
suppressPackageStartupMessages(library(SNPlocs.Hsapiens.dbSNP155.GRCh38))

message("CAUSE version: ", as.character(packageVersion("cause")))
message("loo version: ", loo_version)
message("Build match: AoU and METAL coordinate IDs are interpreted as GRCh38.")
message("CAUSE/clumping P threshold: ", format(P_THRESHOLD, scientific = TRUE))

norm <- function(x) gsub("[^a-z0-9]", "", tolower(x))
find_col <- function(headers, choices) {
  idx <- match(norm(choices), norm(headers), nomatch = 0L)
  idx <- idx[idx > 0L]
  if (length(idx)) headers[[idx[[1L]]]] else NULL
}
as_num <- function(x) suppressWarnings(as.numeric(gsub(",", "", as.character(x))))

parse_coordinate_id <- function(ids) {
  mm <- regmatches(
    as.character(ids),
    regexec("^(?:chr)?([^:]+):([0-9]+)(?::.*)?$", as.character(ids),
            perl = TRUE, ignore.case = TRUE)
  )
  ok <- lengths(mm) >= 3L
  chr <- bp <- rep(NA_character_, length(ids))
  if (any(ok)) {
    chr[ok] <- vapply(mm[ok], `[[`, character(1), 2L)
    bp[ok] <- vapply(mm[ok], `[[`, character(1), 3L)
  }
  list(chr = chr, bp = as_num(bp), parsed = ok)
}

dbsnp <- SNPlocs.Hsapiens.dbSNP155.GRCh38
dbsnp_seqnames <- GenomeInfoDb::seqlevels(dbsnp)
iupac <- Biostrings::IUPAC_CODE_MAP
decode_iupac <- function(code) {
  if (is.na(code) || !code %in% names(iupac)) return(character())
  strsplit(unname(iupac[code]), "", fixed = TRUE)[[1L]]
}
complement_alleles <- function(a) chartr("ACGT", "TGCA", toupper(a))

read_canonical <- function(trait, path) {
  headers <- names(fread(path, nrows = 0L, showProgress = FALSE, check.names = FALSE))
  aliases <- list(
    SNP = c("SNP", "rsid", "rsids", "MarkerName", "variant_id", "ID"),
    CHR = c("CHR", "CHROM", "chromosome", "chr", "#chrom"),
    BP = c("BP", "POS", "GENPOS", "base_pair_location", "position"),
    A1 = c("A1", "effect_allele", "Allele1", "ALT"),
    A2 = c("A2", "other_allele", "Allele2", "REF"),
    BETA = c("BETA", "beta", "Effect"),
    SE = c("SE", "standard_error", "sebeta", "StdErr")
  )
  chosen <- lapply(aliases, function(a) find_col(headers, a))
  required <- c("SNP", "A1", "A2", "BETA", "SE")
  missing <- required[vapply(required, function(nm) is.null(chosen[[nm]]), logical(1))]
  if (length(missing)) stop(trait, " lacks required fields: ", paste(missing, collapse = ", "))
  selected <- unname(unique(unlist(chosen[!vapply(chosen, is.null, logical(1))], use.names = FALSE)))
  raw <- fread(path, select = selected, showProgress = TRUE, check.names = FALSE)
  get_col <- function(key, default = NA_character_) {
    nm <- chosen[[key]]
    if (is.null(nm)) rep(default, nrow(raw)) else raw[[nm]]
  }
  x <- data.table(
    SNP = trimws(as.character(get_col("SNP"))),
    CHR = as.character(get_col("CHR")),
    BP = as_num(get_col("BP")),
    A1 = toupper(trimws(as.character(get_col("A1")))),
    A2 = toupper(trimws(as.character(get_col("A2")))),
    BETA = as_num(get_col("BETA")),
    SE = as_num(get_col("SE"))
  )
  parsed <- parse_coordinate_id(x$SNP)
  fill <- (is.na(x$CHR) | !nzchar(x$CHR) | is.na(x$BP)) & parsed$parsed
  if (any(fill)) {
    x$CHR[fill] <- parsed$chr[fill]
    x$BP[fill] <- parsed$bp[fill]
  }
  valid <- !is.na(x$SNP) & nzchar(x$SNP) &
    x$A1 %chin% c("A", "C", "G", "T") & x$A2 %chin% c("A", "C", "G", "T") &
    is.finite(x$BETA) & is.finite(x$SE) & x$SE > 0
  x <- x[valid]
  x[, SNP := sub("^RS", "rs", SNP, ignore.case = TRUE)]
  dup <- x[, .N, by = SNP][N > 1L, SNP]
  if (length(dup)) {
    message(trait, ": excluding all rows for ", length(dup), " duplicated source IDs.")
    x <- x[!SNP %chin% dup]
  }
  x
}

read_aou <- function(trait, path) {
  headers <- names(fread(path, nrows = 0L, showProgress = FALSE, check.names = FALSE))
  required <- c("CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "TEST", "BETA", "SE")
  missing <- setdiff(required, headers)
  if (length(missing)) stop(trait, " is missing AoU fields: ", paste(missing, collapse = ", "))
  x <- fread(path, select = required, showProgress = TRUE, check.names = FALSE)
  x <- x[TEST == "ADD", .(
    SNP = as.character(ID), CHR = as.character(CHROM), BP = as_num(GENPOS),
    A1 = toupper(as.character(ALLELE1)), A2 = toupper(as.character(ALLELE0)),
    BETA = as_num(BETA), SE = as_num(SE)
  )]
  parsed <- parse_coordinate_id(x$SNP)
  fill <- (is.na(x$CHR) | !nzchar(x$CHR) | is.na(x$BP)) & parsed$parsed
  if (any(fill)) {
    x$CHR[fill] <- parsed$chr[fill]
    x$BP[fill] <- parsed$bp[fill]
  }
  valid <- !is.na(x$SNP) & nzchar(x$SNP) &
    x$A1 %chin% c("A", "C", "G", "T") & x$A2 %chin% c("A", "C", "G", "T") &
    is.finite(x$BETA) & is.finite(x$SE) & x$SE > 0
  x <- x[valid]
  dup <- x[, .N, by = SNP][N > 1L, SNP]
  if (length(dup)) {
    message(trait, ": excluding all rows for ", length(dup), " duplicated source IDs.")
    x <- x[!SNP %chin% dup]
  }
  x
}

map_coordinate_batch <- function(x, idx) {
  chr <- sub("^chr", "", as.character(x$CHR[idx]), ignore.case = TRUE)
  bp <- as.integer(x$BP[idx])
  seqname <- ifelse(chr %in% dbsnp_seqnames, chr, paste0("chr", chr))
  valid <- !is.na(bp) & bp > 0L & seqname %in% dbsnp_seqnames
  valid_local <- which(valid)
  if (!length(valid_local)) return(rep(NA_character_, length(idx)))

  query <- GenomicRanges::GRanges(
    seqnames = seqname[valid_local],
    ranges = IRanges::IRanges(start = bp[valid_local], end = bp[valid_local])
  )
  hits <- BSgenome::snpsByOverlaps(dbsnp, query)
  if (!length(hits)) return(rep(NA_character_, length(idx)))
  ov <- GenomicRanges::findOverlaps(query, hits, ignore.strand = TRUE)
  if (!length(ov)) return(rep(NA_character_, length(idx)))

  metadata <- S4Vectors::mcols(hits)
  ids <- as.character(metadata$RefSNP_id)
  ids <- ifelse(grepl("^rs", ids, ignore.case = TRUE), ids, paste0("rs", ids))
  alleles <- as.character(metadata$alleles_as_ambig)
  qh <- S4Vectors::queryHits(ov)
  sh <- S4Vectors::subjectHits(ov)
  matches <- vector("list", length(idx))
  for (k in seq_along(qh)) {
    local_row <- valid_local[[qh[[k]]]]
    record <- idx[[local_row]]
    db_alleles <- decode_iupac(alleles[[sh[[k]]]])
    gwas_alleles <- toupper(c(x$A1[[record]], x$A2[[record]]))
    same <- length(db_alleles) == 2L && identical(sort(db_alleles), sort(gwas_alleles))
    strand_same <- length(db_alleles) == 2L &&
      identical(sort(db_alleles), sort(complement_alleles(gwas_alleles)))
    if (same || strand_same) matches[[local_row]] <- c(matches[[local_row]], ids[[sh[[k]]]])
  }
  out <- rep(NA_character_, length(idx))
  for (i in seq_along(matches)) {
    one <- unique(matches[[i]])
    if (length(one) == 1L) out[[i]] <- one
  }
  out
}

map_coordinate_trait_to_rsid <- function(x, trait) {
  coordinate <- !grepl("^rs[0-9]+$", x$SNP, ignore.case = TRUE)
  idx <- which(coordinate)
  if (!length(idx)) {
    message(trait, " already has rsIDs; no coordinate mapping needed.")
    return(list(data = x, qc = data.table(
      input_rows = nrow(x), coordinate_ids = 0L, mapped_unique = 0L,
      unmapped_or_ambiguous = 0L, duplicate_rsid_rows_removed = 0L,
      usable_rows = nrow(x)
    )))
  }
  if (any(!is.finite(x$BP[idx])) || any(is.na(x$CHR[idx]))) {
    stop(trait, " coordinate IDs could not all be parsed into its declared build CHR/BP.")
  }

  mapped <- rep(NA_character_, nrow(x))
  n_batches <- ceiling(length(idx) / MAP_BATCH_SIZE)
  for (batch in seq_len(n_batches)) {
    lo <- (batch - 1L) * MAP_BATCH_SIZE + 1L
    hi <- min(batch * MAP_BATCH_SIZE, length(idx))
    rows <- idx[lo:hi]
    mapped[rows] <- map_coordinate_batch(x, rows)
    message(trait, " GRCh38 mapping batch ", batch, "/", n_batches,
            ": mapped ", sum(!is.na(mapped[rows])), " of ", length(rows), " rows")
  }
  x$SNP[idx] <- mapped[idx]
  mapped_count <- sum(!is.na(mapped[idx]))
  x <- x[!is.na(SNP) & grepl("^rs[0-9]+$", SNP, ignore.case = TRUE)]
  duplicate_ids <- x[, .N, by = SNP][N > 1L, SNP]
  duplicate_rows <- if (length(duplicate_ids)) x[SNP %chin% duplicate_ids, .N] else 0L
  if (length(duplicate_ids)) x <- x[!SNP %chin% duplicate_ids]
  message(trait, " coordinate matching summary: ", mapped_count, " mapped; ",
          length(idx) - mapped_count, " unmapped/ambiguous; ", duplicate_rows,
          " duplicate-rsID rows removed; ", nrow(x), " usable rows remain.")
  list(data = x, qc = data.table(
    input_rows = length(coordinate),
    coordinate_ids = length(idx), mapped_unique = mapped_count,
    unmapped_or_ambiguous = length(idx) - mapped_count,
    duplicate_rsid_rows_removed = duplicate_rows,
    usable_rows = nrow(x)
  ))
}

trait_cache_path <- function(trait) {
  info <- file.info(GWAS_PATHS[[trait]])
  fingerprint <- paste(info$size, as.numeric(info$mtime), sep = "_")
  file.path(normalized_cache_dir,
            paste0(safe_file(trait), "_", fingerprint, ".rds"))
}
trait_qc_path <- function(trait) sub("\\.rds$", "_qc.rds", trait_cache_path(trait))
load_trait <- function(trait) readRDS(trait_cache_path(trait))

mapping_qc_rows <- list()
for (trait in selected_traits) {
  path <- GWAS_PATHS[[trait]]
  cache_path <- trait_cache_path(trait)
  qc_path <- trait_qc_path(trait)

  if (file.exists(cache_path) && file.exists(qc_path)) {
    message("Reusing normalized input cache for ", trait, ": ", cache_path)
    qc <- readRDS(qc_path)
  } else {
    message("Reading ", trait, ": ", path)
    x <- if (identical(trait, "AoU Loneliness")) {
      read_aou(trait, path)
    } else {
      read_canonical(trait, path)
    }
    input_rows <- nrow(x)
    non_rsid <- !grepl("^rs[0-9]+$", x$SNP, ignore.case = TRUE)

    if (any(non_rsid)) {
      if (!trait %in% names(COORDINATE_BUILDS)) {
        stop(trait, " has coordinate IDs, but its genome build is not declared for coordinate mapping.")
      }
      declared_build <- unname(COORDINATE_BUILDS[[trait]])
      if (!identical(declared_build, "GRCh38")) {
        stop("This pipeline maps coordinates only against GRCh38 dbSNP; ", trait,
             " is marked ", declared_build)
      }
      message(trait, " usable rows before coordinate mapping: ", format(input_rows, big.mark = ","))
      mapped <- map_coordinate_trait_to_rsid(x, trait)
      x <- mapped$data
      qc <- mapped$qc
      qc[, `:=`(trait = trait, declared_build = declared_build)]
      rm(mapped)
    } else {
      message(trait, " usable rsIDs: ", format(nrow(x), big.mark = ","))
      qc <- data.table(
        trait = trait, declared_build = NA_character_,
        input_rows = input_rows, coordinate_ids = 0L, mapped_unique = 0L,
        unmapped_or_ambiguous = 0L, duplicate_rsid_rows_removed = 0L,
        usable_rows = nrow(x)
      )
    }
    saveRDS(x, cache_path, compress = "gzip")
    saveRDS(qc, qc_path)
    rm(x)
    gc(verbose = FALSE)
  }
  mapping_qc_rows[[trait]] <- qc
}
coordinate_mapping_qc <- rbindlist(mapping_qc_rows, fill = TRUE, use.names = TRUE)
qc_file <- if (is.null(requested_pair)) {
  file.path(out_dir, "cause_coordinate_mapping_qc.csv")
} else {
  file.path(out_dir, paste0("cause_coordinate_mapping_qc_", requested_pair, ".csv"))
}
fwrite(coordinate_mapping_qc, qc_file)
print(coordinate_mapping_qc)

bim_ids <- fread(paste0(LD_BFILE, ".bim"), select = 2L, header = FALSE,
                 colClasses = "character", showProgress = FALSE)[[1L]]

make_pair_data <- function(trait1, trait2, analysis) {
  d1 <- load_trait(trait1)
  d2 <- load_trait(trait2)
  direct_ids <- intersect(d1$SNP, d2$SNP)
  matching_diagnostics[[analysis]] <<- list(
    n_shared_rsids_before_allele_qc = length(direct_ids),
    n_shared_usable_after_allele_qc = NA_integer_,
    n_passing_p_threshold = NA_integer_,
    n_in_ld_panel = NA_integer_,
    n_clumped = NA_integer_
  )
  message(analysis, ": shared rsIDs before allele QC = ", format(length(direct_ids), big.mark = ","))
  if (!length(direct_ids)) stop("No shared rsIDs after GRCh38 mapping for ", analysis)

  X <- cause::gwas_merge(
    d1, d2,
    snp_name_cols = c("SNP", "SNP"),
    beta_hat_cols = c("BETA", "BETA"),
    se_cols = c("SE", "SE"),
    A1_cols = c("A1", "A1"),
    A2_cols = c("A2", "A2")
  )
  X <- as.data.table(X)
  required <- c("snp", "beta_hat_1", "seb1", "beta_hat_2", "seb2")
  missing <- setdiff(required, names(X))
  if (length(missing)) stop("CAUSE merged data missing fields: ", paste(missing, collapse = ", "))
  X[, `:=`(
    snp = as.character(snp),
    beta_hat_1 = as_num(beta_hat_1), seb1 = as_num(seb1),
    beta_hat_2 = as_num(beta_hat_2), seb2 = as_num(seb2)
  )]
  # Older installed CAUSE builds do not accept pval_cols/compute_pvals.
  # Compute the exposure p-value directly from its signed Z statistic instead.
  X[, p1 := 2 * stats::pnorm(-abs(beta_hat_1 / seb1))]
  X <- X[
    is.finite(beta_hat_1) & is.finite(seb1) & seb1 > 0 &
      is.finite(beta_hat_2) & is.finite(seb2) & seb2 > 0 &
      is.finite(p1) & p1 >= 0 & p1 <= 1
  ]
  dup <- X[, .N, by = snp][N > 1L, snp]
  if (length(dup)) X <- X[!snp %chin% dup]
  X[, p1 := pmax(p1, .Machine$double.xmin)]
  message(analysis, ": shared rsIDs after CAUSE allele alignment = ", format(nrow(X), big.mark = ","))
  set_matching_diagnostic(analysis, "n_shared_usable_after_allele_qc", nrow(X))
  if (nrow(X) < 5L) {
    stop("Only ", nrow(X), " usable shared SNPs remain after rsID and allele matching for ", analysis,
         ". See the ID/build QC; no CAUSE fit was attempted.")
  }
  # Revalidate and restore the CAUSE class after data.table edits.
  cause::new_cause_data(as.data.frame(X))
}

extract_parameter_summary <- function(qmat, model_name) {
  out <- list()
  for (parameter in c("gamma", "eta", "q")) {
    values <- if (is.matrix(qmat) && parameter %in% colnames(qmat)) {
      as.numeric(qmat[, parameter])
    } else rep(NA_real_, 3L)
    if (length(values) < 3L) values <- rep(NA_real_, 3L)
    out[[paste(model_name, parameter, "median", sep = "_")]] <- values[1]
    out[[paste(model_name, parameter, "ci_low", sep = "_")]] <- values[2]
    out[[paste(model_name, parameter, "ci_high", sep = "_")]] <- values[3]
  }
  out
}

summarise_fit <- function(fit, analysis, trait1, trait2, metadata) {
  s <- summary(fit, ci_size = 0.95, digits = 8)
  q <- s[["quants"]]
  if (!is.list(q) || length(q) < 2L) stop("Unexpected CAUSE quantile summary for ", analysis)
  row <- c(list(
    analysis = analysis, trait1 = trait1, trait2 = trait2,
    p_threshold = P_THRESHOLD,
    n_shared_rsids_before_allele_qc = metadata$n_shared_rsids_before_allele_qc,
    n_shared_usable = metadata$n_shared_usable,
    n_passing_p_threshold = metadata$n_passing_p_threshold,
    n_in_ld_panel = metadata$n_in_ld_panel,
    n_clumped = metadata$n_clumped,
    n_cause_variants = if (!is.null(fit$data)) nrow(fit$data) else NA_integer_,
    model_comparison_z = as.numeric(s[["z"]]),
    model_comparison_p = as.numeric(s[["p"]]),
    causal_model_favored = is.finite(s[["z"]]) && is.finite(s[["p"]]) &&
      s[["z"]] < 0 && s[["p"]] < 0.05,
    run_status = "completed"
  ), extract_parameter_summary(q[[1]], "sharing"),
     extract_parameter_summary(q[[2]], "causal"))
  as.data.table(row)
}

fits <- list()
params_list <- list()
top_vars_list <- list()
metadata_list <- list()
summary_rows <- list()
status_rows <- list()
matching_diagnostics <- list()

set_matching_diagnostic <- function(analysis, field, value) {
  d <- matching_diagnostics[[analysis]]
  d[[field]] <- value
  matching_diagnostics[[analysis]] <<- d
}

for (analysis in selected_analyses) {
  trait_pair <- pair_specs[[analysis]]
  trait1 <- trait_pair[[1L]]
  trait2 <- trait_pair[[2L]]
  message("\n--- ", analysis, ": ", trait1, " -> ", trait2, " ---")
  matching_diagnostics[[analysis]] <- list(
    n_shared_rsids_before_allele_qc = NA_integer_,
    n_shared_usable_after_allele_qc = NA_integer_,
    n_passing_p_threshold = NA_integer_,
    n_in_ld_panel = NA_integer_,
    n_clumped = NA_integer_
  )

  stem <- paste0("cause_", analysis, "_p1e-3")
  fit_path <- file.path(cache_dir, paste0(stem, ".rds"))
  params_path <- file.path(cache_dir, paste0("params_", analysis, "_p1e-3.rds"))
  vars_path <- file.path(cache_dir, paste0("top_vars_", analysis, "_p1e-3.rds"))
  meta_path <- file.path(cache_dir, paste0("metadata_", analysis, "_p1e-3.rds"))

  result <- tryCatch({
    if (file.exists(fit_path)) {
      message("Reusing build-matched CAUSE fit: ", fit_path)
      fit <- readRDS(fit_path)
      metadata <- readRDS(meta_path)
      params <- readRDS(params_path)
      top_vars <- readRDS(vars_path)
      matching_diagnostics[[analysis]] <- list(
        n_shared_rsids_before_allele_qc = metadata$n_shared_rsids_before_allele_qc,
        n_shared_usable_after_allele_qc = metadata$n_shared_usable,
        n_passing_p_threshold = metadata$n_passing_p_threshold,
        n_in_ld_panel = metadata$n_in_ld_panel,
        n_clumped = metadata$n_clumped
      )
    } else {
      X <- make_pair_data(trait1, trait2, analysis)
      message(analysis, ": usable shared variants for CAUSE = ", format(nrow(X), big.mark = ","))

      if (file.exists(params_path)) {
        params <- readRDS(params_path)
        message("Reusing cached nuisance parameter estimates.")
      } else {
        set.seed(SEED)
        n_sample <- min(PARAM_SAMPLE_N, nrow(X))
        varlist <- sample(X$snp, size = n_sample, replace = FALSE)
        message("Estimating CAUSE nuisance parameters from ", format(n_sample, big.mark = ","),
                " shared variants.")
        params <- cause::est_cause_params(X, varlist)
        saveRDS(params, params_path)
      }

      p1 <- as_num(X$p1)
      ld_input <- data.frame(
        rsid = as.character(X$snp),
        pval = p1,
        stringsAsFactors = FALSE
      )
      ld_input <- ld_input[
        !is.na(ld_input$rsid) & grepl("^rs[0-9]+$", ld_input$rsid, ignore.case = TRUE) &
          is.finite(ld_input$pval) & ld_input$pval <= P_THRESHOLD &
          ld_input$rsid %in% bim_ids,
        , drop = FALSE
      ]
      ld_input <- ld_input[!duplicated(ld_input$rsid), , drop = FALSE]
      n_passing <- sum(is.finite(p1) & p1 <= P_THRESHOLD)
      n_in_panel <- nrow(ld_input)
      set_matching_diagnostic(analysis, "n_passing_p_threshold", n_passing)
      set_matching_diagnostic(analysis, "n_in_ld_panel", n_in_panel)
      message(analysis, ": variants passing P threshold = ", format(n_passing, big.mark = ","),
              "; passing variants in PLINK panel = ", format(n_in_panel, big.mark = ","))

      if (file.exists(vars_path)) {
        top_vars <- readRDS(vars_path)
        message("Reusing cached clumped variant list.")
      } else {
        if (!nrow(ld_input)) stop("No P-threshold variants are present in the PLINK BIM IDs for ", analysis)
        clumped <- ieugwasr::ld_clump_local(
          dat = ld_input,
          clump_kb = CLUMP_KB,
          clump_r2 = CLUMP_R2,
          clump_p = P_THRESHOLD,
          bfile = LD_BFILE,
          plink_bin = PLINK_BIN
        )
        top_vars <- unique(as.character(clumped$rsid))
        saveRDS(top_vars, vars_path)
      }
      if (length(top_vars) < 5L) {
        stop("Only ", length(top_vars), " independent variants remain after local clumping for ",
             analysis, " (shared usable=", nrow(X), ", passing threshold=", n_passing,
             ", in LD panel=", n_in_panel, ").")
      }
      set_matching_diagnostic(analysis, "n_clumped", length(top_vars))

      metadata <- list(
        analysis = analysis, trait1 = trait1, trait2 = trait2,
        p_threshold = P_THRESHOLD, clump_kb = CLUMP_KB, clump_r2 = CLUMP_R2,
        n_shared_rsids_before_allele_qc = matching_diagnostics[[analysis]]$n_shared_rsids_before_allele_qc,
        n_shared_usable = nrow(X), n_passing_p_threshold = n_passing,
        n_in_ld_panel = n_in_panel, n_clumped = length(top_vars),
        coordinate_mapping_qc = coordinate_mapping_qc
      )
      saveRDS(metadata, meta_path)

      set.seed(SEED)
      fit <- cause::cause(
        X = X,
        variants = top_vars,
        param_ests = params,
        pval_thresh = P_THRESHOLD
      )
      saveRDS(fit, fit_path)
      rm(X)
      gc(verbose = FALSE)
    }
    list(ok = TRUE, fit = fit, params = params, top_vars = top_vars, metadata = metadata)
  }, error = function(e) {
    message("FAILED ", analysis, ": ", conditionMessage(e))
    list(ok = FALSE, error = conditionMessage(e))
  })

  if (isTRUE(result$ok)) {
    fits[[analysis]] <- result$fit
    params_list[[analysis]] <- result$params
    top_vars_list[[analysis]] <- result$top_vars
    metadata_list[[analysis]] <- result$metadata
    summary_rows[[analysis]] <- summarise_fit(result$fit, analysis, trait1, trait2, result$metadata)
    status_rows[[analysis]] <- data.table(
      analysis = analysis, trait1 = trait1, trait2 = trait2,
      run_status = "completed", error = NA_character_,
      n_shared_rsids_before_allele_qc = matching_diagnostics[[analysis]]$n_shared_rsids_before_allele_qc,
      n_shared_usable_after_allele_qc = matching_diagnostics[[analysis]]$n_shared_usable_after_allele_qc,
      n_passing_p_threshold = matching_diagnostics[[analysis]]$n_passing_p_threshold,
      n_in_ld_panel = matching_diagnostics[[analysis]]$n_in_ld_panel,
      n_clumped = matching_diagnostics[[analysis]]$n_clumped
    )
    message("Completed ", analysis)
  } else {
    summary_rows[[analysis]] <- data.table(
      analysis = analysis, trait1 = trait1, trait2 = trait2,
      p_threshold = P_THRESHOLD, run_status = "failed", error = result$error
    )
    status_rows[[analysis]] <- data.table(
      analysis = analysis, trait1 = trait1, trait2 = trait2,
      run_status = "failed", error = result$error,
      n_shared_rsids_before_allele_qc = matching_diagnostics[[analysis]]$n_shared_rsids_before_allele_qc,
      n_shared_usable_after_allele_qc = matching_diagnostics[[analysis]]$n_shared_usable_after_allele_qc,
      n_passing_p_threshold = matching_diagnostics[[analysis]]$n_passing_p_threshold,
      n_in_ld_panel = matching_diagnostics[[analysis]]$n_in_ld_panel,
      n_clumped = matching_diagnostics[[analysis]]$n_clumped
    )
  }

  cause_summary <- rbindlist(summary_rows, fill = TRUE, use.names = TRUE)
  cause_status <- rbindlist(status_rows, fill = TRUE, use.names = TRUE)
  if (is.null(requested_pair)) {
    fwrite(cause_summary, file.path(out_dir, "cause_all_pairs_matched_summary.csv"))
    fwrite(cause_status, file.path(out_dir, "cause_all_pairs_matched_status.csv"))
    fwrite(cause_status, file.path(out_dir, "cause_all_pairs_matched_matching_counts.csv"))
    save(fits, params_list, top_vars_list, metadata_list, cause_summary, cause_status,
         file = file.path(out_dir, "cause_all_pairs_matched_all_results.RData"))
  } else {
    pair_out_dir <- file.path(out_dir, "pair_results")
    dir.create(pair_out_dir, recursive = TRUE, showWarnings = FALSE)
    fwrite(cause_summary, file.path(pair_out_dir, paste0("cause_", analysis, "_summary.csv")))
    fwrite(cause_status, file.path(pair_out_dir, paste0("cause_", analysis, "_status.csv")))
    saveRDS(fits[[analysis]], file.path(pair_out_dir, paste0("cause_", analysis, ".rds")))
  }
}

message("\nBuild-matched all-pairs CAUSE run finished. Outputs: ", out_dir)
