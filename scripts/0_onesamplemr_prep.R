### 0_OneSampleMR Prep

# This script saves the instruments and prepares for AoU OneSampleMR
# Should be run once for 5e-8 instrument threshold
# Can specify cache to 5e-6 cache for relaxed threshold 
# Should't need to be run again 

library(data.table)

# Load normalized PanUKB loneliness summary statistics
pan_loneliness <- fread("/gpfs/gibbs/scratch/polimanti/ejm96/metal_ldsc_pipeline/primary_clean/005_Loneliness_isolation_PanUKB_clean.tsv.gz")

# Load cached TwoSampleMR instruments
pan_instruments <- readRDS("/vast/palmer/pi/polimanti/ellen_m/immune_data/metal_ldsc_pipeline/twosamplemr_all_sources_cache/instrument_cache/PanUKB_Loneliness__stringent_5e8.rds")

# Inspect cached instruments
str(pan_instruments)
head(pan_instruments)
names(pan_instruments)

# Extract previously clumped instruments
pan_variants <- pan_loneliness[
  SNP %in% pan_instruments$SNP,
  .(SNP, CHR, BP, A1, A2, BETA, SE, P)
]

# Check instrument retention
length(unique(pan_instruments$SNP))
uniqueN(pan_variants$SNP)

# Identify missing instruments
setdiff(pan_instruments$SNP, pan_variants$SNP)

# Check duplicates
pan_variants[duplicated(SNP)]

qc <- merge(
  pan_variants,
  as.data.table(pan_instruments),
  by = "SNP"
)

qc[, allele_match :=
     A1 == effect_allele.exposure &
     A2 == other_allele.exposure]

qc[, allele_flip :=
     A1 == other_allele.exposure &
     A2 == effect_allele.exposure]

table(qc$allele_match, qc$allele_flip)

# Compare allele-aligned betas
qc[, beta_aligned := fifelse(
  allele_match, BETA,
  fifelse(allele_flip, -BETA, NA_real_)
)]

cor(qc$beta_aligned, qc$beta.exposure,
    use = "complete.obs")

qc[, .(
  SNP,
  CHR.clean,
  CHR.cached,
  BP.clean,
  BP.cached,
  position_match = BP.clean == BP.cached
)]

pan_aou <- copy(pan_variants)

# Format chromosome for Hail
pan_aou[, contig := paste0(
  "chr", sub("^chr", "", CHR)
)]

# Construct locus
pan_aou[, locus := paste0(contig, ":", BP)]

# Specify confirmed genome build
pan_aou[, genome_build := "GRCh38"]

# Rename columns
setnames(
  pan_aou,
  c("A1", "A2", "BETA", "SE", "P"),
  c("effect_allele", "other_allele",
    "beta", "se", "pval")
)

# Reorder columns
setcolorder(
  pan_aou,
  c("SNP", "CHR", "BP", "contig", "locus",
    "effect_allele", "other_allele",
    "beta", "se", "pval", "genome_build")
)

print(pan_aou)

dir.create(
  "results/onesample_mr",
  recursive = TRUE,
  showWarnings = FALSE
)

fwrite(
  pan_aou,
  "vast/palmer/pi/polimanti/ellen_m/immune/results/onesample_mr/panukb_loneliness_instruments_GRCh38.tsv",
  sep = "\t"
)

### read in both instruments lists 

pan_loneliness <- fread("results/one_sample_mr/panukb_loneliness_instruments_GRCh38.tsv")
pan_loneliness_relaxed <- fread("results/one_sample_mr/panukb_loneliness_instruments_relaxed_GRCh38.tsv")


# Combine both instrument lists
pan_combined <- unique(
  rbindlist(
    list(pan_loneliness, pan_loneliness_relaxed),
    use.names = TRUE
  )
)

# Flag instrument membership
pan_combined[, stringent :=
               SNP %in% pan_loneliness$SNP
]

pan_combined[, relaxed :=
               SNP %in% pan_loneliness_relaxed$SNP
]

# QC
table(pan_combined$stringent, pan_combined$relaxed)

stopifnot(!anyDuplicated(pan_combined$SNP))

# Instrument counts
cat("Stringent:", sum(pan_combined$stringent), "\n")
cat("Relaxed:", sum(pan_combined$relaxed), "\n")
cat("Total unique:", nrow(pan_combined), "\n")

# Export
fwrite(
  pan_combined,
  "results/one_sample_mr/panukb_loneliness_combined_GRCh38.tsv",
  sep = "\t"
)