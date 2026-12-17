# neutrophils_precheck.R
# Align alleles, attach European LD scores, filter and order variants
# for the loneliness/Neutrophils pairs and Depression/Neutrophils.

suppressPackageStartupMessages(library(data.table))

gwas_files <- c(
  "AoU Loneliness" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/munged/UCLA_loneliness_scale_eur.sumstats.gz",
  "PanUKB Loneliness" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/munged/Loneliness_isolation_PanUKB.sumstats.gz",
  "METAL Loneliness" = "/vast/palmer/scratch/polimanti/ejm96/metal_ldsc_pipeline/munged/Loneliness_METAL.sumstats.gz",
  "Depression" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/munged/Depression_PGC.sumstats.gz",
  "Neutrophils" = "/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/munged/Neutrophils.sumstats.gz"
)

ld_score_dir <- "/gpfs/gibbs/pi/polimanti/LDSC_files/eur_w_ld_chr"

# A separate output file preserves your existing LCV input RDS.
output_rds <- "/vast/palmer/pi/polimanti/ellen_m/immune/results/two_sample_mr/lcv/lcv_inputs_neutrophils_aligned_ordered.rds"

read_lcv_gwas <- function(trait, path) {
  cat("\n========== ", trait, " ==========\n", sep = "")
  cat("File: ", path, "\n", sep = "")
  
  if (!file.exists(path)) stop("GWAS file not found: ", path)
  
  header <- names(fread(path, nrows = 0, showProgress = FALSE))
  required <- c("SNP", "A1", "A2", "Z", "N")
  missing <- setdiff(required, header)
  if (length(missing)) {
    stop(trait, " is missing required columns: ", paste(missing, collapse = ", "))
  }
  
  x <- fread(path, select = required, showProgress = TRUE)
  x[, `:=`(
    SNP = as.character(SNP),
    A1 = toupper(as.character(A1)),
    A2 = toupper(as.character(A2)),
    Z = suppressWarnings(as.numeric(Z)),
    N = suppressWarnings(as.numeric(N))
  )]
  
  valid <- !is.na(x$SNP) & nzchar(x$SNP) &
    x$A1 %chin% c("A", "C", "G", "T") &
    x$A2 %chin% c("A", "C", "G", "T") &
    is.finite(x$Z) & is.finite(x$N) & x$N > 0
  
  cat(
    "Rows: ", format(nrow(x), big.mark = ","),
    "\nUsable rows: ", format(sum(valid), big.mark = ","),
    "\nExcluded rows: ", format(sum(!valid), big.mark = ","), "\n",
    sep = ""
  )
  
  x <- x[valid]
  
  # Drop every record for duplicated SNP IDs.
  duplicated_ids <- x[, .N, by = SNP][N > 1L, SNP]
  if (length(duplicated_ids)) {
    cat("Removing all records for ", length(duplicated_ids),
        " duplicated SNP IDs.\n", sep = "")
    x <- x[!SNP %chin% duplicated_ids]
  }
  
  if (!nrow(x)) stop("No usable unique SNPs remain for ", trait)
  
  cat("Usable unique SNPs: ", format(nrow(x), big.mark = ","), "\n", sep = "")
  x
}

valid_lcv_rows <- lapply(names(gwas_files), function(trait) {
  read_lcv_gwas(trait, gwas_files[[trait]])
})
names(valid_lcv_rows) <- names(gwas_files)

check_pair_alignment <- function(trait1, trait2) {
  x <- copy(valid_lcv_rows[[trait1]])
  y <- copy(valid_lcv_rows[[trait2]])
  
  pair <- merge(x, y, by = "SNP", suffixes = c("_1", "_2"))
  pair[, allele_match := fcase(
    A1_1 == A1_2 & A2_1 == A2_2, "same",
    A1_1 == A2_2 & A2_1 == A1_2, "swapped",
    default = "different or strand issue"
  )]
  
  cat("\n", trait1, " vs ", trait2,
      "\nOverlapping SNPs: ", format(nrow(pair), big.mark = ","), "\n", sep = "")
  print(pair[, .N, by = allele_match][order(-N)])
  pair
}

align_pair_for_lcv <- function(pair, label) {
  pair <- copy(pair)
  pair <- pair[allele_match %chin% c("same", "swapped")]
  
  n_swapped <- pair[allele_match == "swapped", .N]
  pair[allele_match == "swapped", Z_2 := -Z_2]
  
  cat(label, ": retained ", format(nrow(pair), big.mark = ","),
      " allele-matched SNPs; flipped Z for ",
      format(n_swapped, big.mark = ","), " swapped-allele SNPs.\n", sep = "")
  
  pair[, .(SNP, Z_1, Z_2, N_1, N_2)]
}

# Load the EUR per-SNP LD scores for autosomes 1–22.
ld_files <- file.path(ld_score_dir, paste0(1:22, ".l2.ldscore.gz"))
missing_ld <- ld_files[!file.exists(ld_files)]
if (length(missing_ld)) {
  stop("Missing LD-score files: ", paste(basename(missing_ld), collapse = ", "))
}

ld_scores <- rbindlist(lapply(ld_files, function(path) {
  fread(path, select = c("CHR", "SNP", "BP", "MAF", "L2"),
        showProgress = FALSE)
}))
ld_scores[, `:=`(CHR = as.integer(CHR), BP = as.numeric(BP))]

if (anyDuplicated(ld_scores$SNP)) {
  stop("LD-score reference contains duplicated SNP IDs.")
}

attach_l2_and_order <- function(x, label) {
  x <- merge(
    as.data.table(x),
    ld_scores[, .(SNP, CHR, BP, MAF, L2)],
    by = "SNP",
    all = FALSE,
    sort = FALSE
  )
  
  n_matched <- nrow(x)
  x <- x[
    is.finite(MAF) & MAF > 0.05 &
      !(CHR == 6L & BP >= 25e6 & BP <= 34e6)
  ]
  setorder(x, CHR, BP)
  
  if (!nrow(x)) stop("No variants remain after LD-score matching for ", label)
  if (anyDuplicated(x$SNP)) stop("Duplicate SNPs remain for ", label)
  if (any(!is.finite(x$L2)) || any(x$L2 < 0)) {
    stop("Invalid L2 values remain for ", label)
  }
  
  cat(label, ": matched ", format(n_matched, big.mark = ","),
      "; retained after MAF/MHC filters ",
      format(nrow(x), big.mark = ","), " variants.\n", sep = "")
  x
}

# LCV uses unordered pairs; one orientation is prepared per pair.
pair_specs <- list(
  AoU_Loneliness_to_Neutrophils =
    c("AoU Loneliness", "Neutrophils"),
  PanUKB_Loneliness_to_Neutrophils =
    c("PanUKB Loneliness", "Neutrophils"),
  METAL_Loneliness_to_Neutrophils =
    c("METAL Loneliness", "Neutrophils"),
  Depression_to_Neutrophils =
    c("Depression", "Neutrophils")
)

lcv_inputs <- lapply(names(pair_specs), function(pair_name) {
  traits <- pair_specs[[pair_name]]
  pair <- check_pair_alignment(traits[[1]], traits[[2]])
  aligned <- align_pair_for_lcv(pair, pair_name)
  attach_l2_and_order(aligned, pair_name)
})
names(lcv_inputs) <- names(pair_specs)

dir.create(dirname(output_rds), recursive = TRUE, showWarnings = FALSE)
saveRDS(lcv_inputs, output_rds)

cat("\nSaved Neutrophil LCV inputs to: ", output_rds, "\n", sep = "")
print(lapply(lcv_inputs, names))