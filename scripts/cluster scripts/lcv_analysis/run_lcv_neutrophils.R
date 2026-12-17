#!/usr/bin/env Rscript

# Run the four pre-aligned, position-ordered LCV comparisons involving
# Neutrophils and save the results.

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: run_lcv_neutrophils.R <aligned_inputs.rds> <output_dir> <LCV_R_dir>")
}

input_rds <- args[[1]]
output_dir <- args[[2]]
lcv_r_dir <- args[[3]]

if (!file.exists(input_rds)) stop("Input RDS not found: ", input_rds)
if (!file.exists(file.path(lcv_r_dir, "RunLCV.R"))) {
  stop("RunLCV.R not found in: ", lcv_r_dir)
}
if (!file.exists(file.path(lcv_r_dir, "MomentFunctions.R"))) {
  stop("MomentFunctions.R not found in: ", lcv_r_dir)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
inputs <- readRDS(input_rds)

pair_traits <- list(
  AoU_Loneliness_to_Neutrophils =
    c("AoU Loneliness", "Neutrophils"),
  PanUKB_Loneliness_to_Neutrophils =
    c("PanUKB Loneliness", "Neutrophils"),
  METAL_Loneliness_to_Neutrophils =
    c("METAL Loneliness", "Neutrophils"),
  Depression_to_Neutrophils =
    c("Depression", "Neutrophils")
)

required_pairs <- names(pair_traits)
missing_pairs <- setdiff(required_pairs, names(inputs))
if (length(missing_pairs)) {
  stop("Input RDS is missing pair(s): ", paste(missing_pairs, collapse = ", "))
}

# Input tables must already have aligned alleles and genomic ordering.
run_one_lcv <- function(dat, pair_name, lcv_r_dir) {
  dat <- as.data.table(dat)
  
  # Accept common names for the per-SNP LD score, then standardize to L2.
  ld_candidates <- names(dat)[tolower(names(dat)) %chin% c(
    "l2", "ell", "ldscore", "ld_score", "l2.x", "ell.x",
    "ldscore.x", "ld_score.x"
  )]
  if (!"L2" %in% names(dat) && length(ld_candidates)) {
    setnames(dat, ld_candidates[1], "L2")
  }
  
  required_cols <- c("SNP", "Z_1", "Z_2", "L2", "N_1", "N_2")
  missing_cols <- setdiff(required_cols, names(dat))
  if (length(missing_cols)) {
    stop(pair_name, " is missing columns: ", paste(missing_cols, collapse = ", "),
         ". Available columns: ", paste(names(dat), collapse = ", "))
  }
  if (!nrow(dat)) stop(pair_name, " has no variants.")
  if (anyDuplicated(dat$SNP)) stop(pair_name, " has duplicated SNP IDs.")
  if (any(!is.finite(dat$Z_1)) || any(!is.finite(dat$Z_2)) ||
      any(!is.finite(dat$L2)) || any(dat$L2 < 0)) {
    stop(pair_name, " contains missing/non-finite Z scores or LD scores.")
  }
  
  n1 <- median(as.numeric(dat$N_1), na.rm = TRUE)
  n2 <- median(as.numeric(dat$N_2), na.rm = TRUE)
  if (!is.finite(n1) || !is.finite(n2) || n1 <= 0 || n2 <= 0) {
    stop(pair_name, " has invalid sample-size values.")
  }
  
  message(pair_name, ": ", format(nrow(dat), big.mark = ","),
          " variants; LCV n.1=", round(n1), ", n.2=", round(n2))
  
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(lcv_r_dir)
  source("RunLCV.R", local = .GlobalEnv)
  
  RunLCV(
    ell = dat$L2,
    z.1 = dat$Z_1,
    z.2 = dat$Z_2,
    no.blocks = 100,
    crosstrait.intercept = 1,
    ldsc.intercept = 1,
    n.1 = n1,
    n.2 = n2
  )
}

summarise_lcv <- function(result, pair_name, n_variants) {
  traits <- pair_traits[[pair_name]]
  
  gcp <- as.numeric(result$gcp.pm)
  gcp_se <- as.numeric(result$gcp.pse)
  
  data.table(
    pair_id = pair_name,
    trait1 = traits[1],
    trait2 = traits[2],
    comparison = paste(traits[1], "\u2192", traits[2]),
    n_variants = n_variants,
    GCP = gcp,
    GCP_SE = gcp_se,
    GCP_CI_low_approx = gcp - 1.96 * gcp_se,
    GCP_CI_high_approx = gcp + 1.96 * gcp_se,
    GCP_Z = as.numeric(result$zscore),
    GCP_P = as.numeric(result$pval.gcpzero.2tailed),
    genetic_correlation = as.numeric(result$rho.est),
    genetic_correlation_SE = as.numeric(result$rho.err),
    h2_Z_trait1 = as.numeric(result$h2.zscore[1]),
    h2_Z_trait2 = as.numeric(result$h2.zscore[2]),
    p_fully_causal_trait1_to_trait2 = as.numeric(result$pval.fullycausal[1]),
    p_fully_causal_trait2_to_trait1 = as.numeric(result$pval.fullycausal[2])
  )
}

results <- list()
summary_rows <- list()

for (pair_name in required_pairs) {
  pair_rds <- file.path(output_dir, paste0(pair_name, "_lcv.rds"))
  dat <- as.data.table(inputs[[pair_name]])
  
  if (file.exists(pair_rds)) {
    message("Reusing saved result: ", pair_rds)
    result <- readRDS(pair_rds)
  } else {
    result <- run_one_lcv(dat, pair_name, lcv_r_dir)
    saveRDS(result, pair_rds)
    message("Saved pair result: ", pair_rds)
  }
  
  results[[pair_name]] <- result
  summary_rows[[pair_name]] <- summarise_lcv(result, pair_name, nrow(dat))
}

summary_table <- rbindlist(summary_rows, use.names = TRUE, fill = TRUE)
summary_table[, GCP_P_FDR := p.adjust(GCP_P, method = "BH")]

fwrite(summary_table, file.path(output_dir, "lcv_neutrophils_summary.csv"))
saveRDS(results, file.path(output_dir, "lcv_neutrophils_results.rds"))

print(summary_table)
message("Neutrophil LCV results saved in: ", output_dir)