# 0_combine_presso.R

# Usage: This script takes the output .rds objects from the cluster job (submit_mrpresso.sh) for the pairs, as well as the output from the recomputed presso, checking for duplicaetes 
# Results are combined into csv showing outlier-corrected MR estimate, distortion test results and outlier test results, which is then read in the main MR metal RMD. 


library(data.table)

old_csv <- "/vast/palmer/pi/polimanti/ellen_m/immune/results/two_sample_mr/presso_all_sources_5e8/mrpresso_all_sources_5e8_summary.csv"

new_csv <- "/vast/palmer/pi/polimanti/ellen_m/immune/results/two_sample_mr/presso_all_sources_5e8_recomputed/mrpresso_all_sources_5e8_summary.csv"

if (!file.exists(old_csv)) stop("Previous summary not found: ", old_csv)
if (!file.exists(new_csv)) stop("Recomputed summary not found: ", new_csv)

old <- fread(old_csv)
new <- fread(new_csv)

# Check for duplicate column names within either input.
if (anyDuplicated(names(old))) {
  stop("Previous summary has duplicate column names: ",
       paste(unique(names(old)[duplicated(names(old))]), collapse = ", "))
}
if (anyDuplicated(names(new))) {
  stop("Recomputed summary has duplicate column names: ",
       paste(unique(names(new)[duplicated(names(new))]), collapse = ", "))
}

if (!"pair_key" %in% names(old) || !"pair_key" %in% names(new)) {
  stop("Both summaries must contain a pair_key column.")
}

old[, pair_key := as.character(pair_key)]
new[, pair_key := as.character(pair_key)]

if (anyNA(old$pair_key) || anyNA(new$pair_key)) {
  stop("Found missing pair_key values.")
}

# If a file contains repeated keys, retain its last row for that key.
old <- old[!duplicated(pair_key, fromLast = TRUE)]
new <- new[!duplicated(pair_key, fromLast = TRUE)]

# Remove old versions of pairs that were recomputed.
old_to_keep <- old[!pair_key %chin% new$pair_key]

# Combine columns by name; any fields present in only one file are retained.
combined <- rbindlist(
  list(old_to_keep, new),
  use.names = TRUE,
  fill = TRUE
)

if (anyDuplicated(combined$pair_key)) {
  stop("Duplicate pair_key values remain after combining.")
}

# Make a timestamped backup before replacing the old summary.
backup_csv <- paste0(
  old_csv,
  ".bak_",
  format(Sys.time(), "%Y%m%d_%H%M%S")
)
if (!file.copy(old_csv, backup_csv)) {
  stop("Could not create backup: ", backup_csv)
}

fwrite(combined, old_csv, na = "")

cat("Updated summary:", old_csv, "\n")
cat("Backup:", backup_csv, "\n")
cat("Rows:", nrow(combined), "\n")
cat("Distinct pair keys:", uniqueN(combined$pair_key), "\n")
cat("Duplicate pair keys:", anyDuplicated(combined$pair_key), "\n")
cat("Duplicate column names:", anyDuplicated(names(combined)), "\n")