#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))

# Build an LDSC-munging input from the GRCh38 rsID-mapped CAUSE cache.
# The supplied PanUKB Neff and AoU N are summed as an approximate meta-analysis N.

project_dir <- "/vast/palmer/pi/polimanti/ellen_m/immune"
cause_cache_dir <- file.path(
  project_dir,
  "results/two_sample_mr/cause/all_pairs_build_matched_p1e-3/build_matched_cache_v2/normalized_inputs"
)
output_dir <- file.path(project_dir, "results/two_sample_mr/lcv/metal_loneliness_munge")
output_file <- file.path(output_dir, "Loneliness_METAL_for_LDSC_munge.tsv.gz")

PANUKB_NEFF <- 243335
AOU_N <- 171869
N_METAL_APPROX <- PANUKB_NEFF + AOU_N

if (!dir.exists(cause_cache_dir)) {
  stop("Cannot find the mapped CAUSE cache folder: ", cause_cache_dir,
       "\nSet cause_cache_dir to the build_matched_cache_v2/normalized_inputs folder.")
}

# Reuse the latest mapped cache produced from the METAL loneliness input.
cache_files <- list.files(
  cause_cache_dir,
  pattern = "^Loneliness_Metal_.*\\.rds$",
  full.names = TRUE
)
cache_files <- cache_files[!grepl("_qc\\.rds$", cache_files)]
if (!length(cache_files)) {
  stop("No mapped Loneliness (Metal) RDS cache found in: ", cause_cache_dir)
}
cache_file <- cache_files[which.max(file.info(cache_files)$mtime)]

message("Using mapped cache: ", cache_file)
message("Approximate METAL N: ", N_METAL_APPROX,
        " (PanUKB Neff ", PANUKB_NEFF, " + AoU N ", AOU_N, ")")

x <- as.data.table(readRDS(cache_file))
required <- c("SNP", "A1", "A2", "BETA", "SE")
missing <- setdiff(required, names(x))
if (length(missing)) {
  stop("Mapped cache is missing fields: ", paste(missing, collapse = ", "),
       ". Available fields: ", paste(names(x), collapse = ", "))
}

x[, `:=`(
  SNP = as.character(SNP),
  A1 = toupper(as.character(A1)),
  A2 = toupper(as.character(A2)),
  BETA = suppressWarnings(as.numeric(BETA)),
  SE = suppressWarnings(as.numeric(SE))
)]

# The mapped cache must contain rsIDs; coordinate IDs are not valid LDSC SNP keys.
x <- x[
  !is.na(SNP) & grepl("^rs[0-9]+$", SNP, ignore.case = TRUE) &
    A1 %chin% c("A", "C", "G", "T") &
    A2 %chin% c("A", "C", "G", "T") &
    is.finite(BETA) & is.finite(SE) & SE > 0
]
x[, SNP := sub("^RS", "rs", SNP, ignore.case = TRUE)]

# Keep only unique variants so each rsID contributes once.
duplicate_ids <- x[, .N, by = SNP][N > 1L, SNP]
if (length(duplicate_ids)) {
  message("Removing all rows for ", length(duplicate_ids), " duplicated rsIDs.")
  x <- x[!SNP %chin% duplicate_ids]
}
if (!nrow(x)) stop("No valid mapped variants remain.")

# BETA is oriented to A1 in the METAL output, so Z keeps the same sign.
# This local LDSC munge_sumstats.py also requires P, so derive a two-sided
# normal-approximation P-value from Z and avoid exact zeros from underflow.
# We only need either Beta or Z, so only report Z in output. 
x[, Z := BETA / SE]
x[, P := 2 * stats::pnorm(-abs(Z))]
x[, P := pmax(P, .Machine$double.xmin)]
x[, N := as.numeric(N_METAL_APPROX)]
x <- x[is.finite(Z) & is.finite(P) & is.finite(N) & N > 0,
       .(SNP, A1, A2, P, Z, N)]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(x, output_file, sep = "\t")

message("Prepared ", format(nrow(x), big.mark = ","),
        " unique rsIDs for LDSC munging: ", output_file)
message("Columns: ", paste(names(x), collapse = ", "))