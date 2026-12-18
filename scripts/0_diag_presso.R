#diagnose MR presso

library(data.table)

d <- fread("/vast/palmer/pi/polimanti/ellen_m/immune/results/two_sample_mr/presso_all_sources_5e8/mrpresso_all_sources_5e8_summary.csv")

metric_cols <- c(
  "global_rss",
  "n_outlier_snps_p_lt_0_05",
  "min_outlier_test_p",
  "distortion_percent",
  "distortion_p_numeric",
  "raw_ivw_b",
  "raw_ivw_se",
  "raw_ivw_p",
  "outlier_adjusted_ivw_b",
  "outlier_adjusted_ivw_se",
  "outlier_adjusted_ivw_p"
)

duplicate_groups <- d[
  ,
  .(
    n = .N,
    pairs = paste(
      paste(pair_key, exposure, "->", outcome),
      collapse = " | "
    )
  ),
  by = metric_cols
][n > 1]

duplicate_groups

# check underlying RDS for one pair
rds_dir <- "/vast/palmer/pi/polimanti/ellen_m/immune/results/two_sample_mr/presso_all_sources_5e8"

duplicate_pairs <- list(
  c(20, 28),
  c(24, 34),
  c(31, 22),
  c(19, 27),
  c(23, 32),
  c(21, 29),
  c(18, 25)
)

for (pair in duplicate_pairs) {
  a <- readRDS(file.path(
    rds_dir, sprintf("mrpresso_stringent_5e8_%d.rds", pair[1])
  ))
  b <- readRDS(file.path(
    rds_dir, sprintf("mrpresso_stringent_5e8_%d.rds", pair[2])
  ))
  
  cat("\nPair IDs:", pair, "\n")
  cat(
    "Main MR results identical:",
    isTRUE(all.equal(a[["Main MR results"]], b[["Main MR results"]])),
    "\n"
  )
  cat(
    "MR-PRESSO results identical:",
    isTRUE(all.equal(a[["MR-PRESSO results"]], b[["MR-PRESSO results"]])),
    "\n"
  )
}

# check harmonized pairs
library(data.table)

pair_results <- readRDS(
  "/vast/palmer/pi/polimanti/ellen_m/immune/results/two_sample_mr/bidirectional_all_sources/twosamplemr_all_pair_results.rds"
)

get_harmonised <- function(id) {
  key <- paste0("stringent_5e8_", id)
  x <- pair_results[[key]]
  
  if (is.null(x)) stop("Missing pair in source RDS: ", key)
  
  h <- x$harmonised
  if (is.null(h)) h <- x$harmonized
  if (is.null(h)) stop("No harmonized data found for ", key)
  
  as.data.table(h)
}

compare_pair_inputs <- function(id1, id2) {
  a <- get_harmonised(id1)
  b <- get_harmonised(id2)
  
  cols <- intersect(
    c("SNP", "beta.exposure", "beta.outcome",
      "se.exposure", "se.outcome", "mr_keep"),
    intersect(names(a), names(b))
  )
  
  a <- a[, ..cols][order(SNP)]
  b <- b[, ..cols][order(SNP)]
  
  data.table(
    pair1 = id1,
    pair2 = id2,
    n_pair1 = nrow(a),
    n_pair2 = nrow(b),
    same_harmonized_input = isTRUE(all.equal(a, b, check.attributes = FALSE))
  )
}

input_comparisons <- rbindlist(lapply(
  duplicate_pairs,
  function(ids) compare_pair_inputs(ids[1], ids[2])
))

input_comparisons

# check inputs


### Checking after re-runing
library(data.table)

project_dir <- "/vast/palmer/pi/polimanti/ellen_m/immune"

results_dir <- file.path(
  project_dir,
  "results/two_sample_mr/presso_all_sources_5e8_recomputed"
)

source_rds <- file.path(
  project_dir,
  "results/two_sample_mr/bidirectional_all_sources/twosamplemr_all_pair_results.rds"
)

summary_csv <- file.path(results_dir, "mrpresso_all_sources_5e8_summary.csv")
duplicates_csv <- file.path(results_dir, "mrpresso_duplicate_signatures.csv")

if (!dir.exists(results_dir)) stop("Results folder not found: ", results_dir)
if (!file.exists(source_rds)) stop("Source TwoSampleMR RDS not found: ", source_rds)

pair_results <- readRDS(source_rds)

rds_files <- list.files(
  results_dir,
  pattern = "^mrpresso_stringent_5e8_[0-9]+\\.rds$",
  full.names = TRUE
)

if (!length(rds_files)) {
  stop("No per-pair MR-PRESSO RDS files found in: ", results_dir)
}

first_value <- function(x, name) {
  if (is.null(x) || is.null(x[[name]]) || !length(x[[name]])) return(NULL)
  x[[name]][1]
}

p_text <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[1])) return(NA_character_)
  as.character(x[1])
}

p_numeric <- function(x) {
  z <- p_text(x)
  if (is.na(z)) return(NA_real_)
  z <- sub("^\\s*<\\s*", "", z)
  suppressWarnings(as.numeric(z))
}

numeric_value <- function(x) {
  if (is.null(x) || !length(x) || is.na(x[1])) return(NA_real_)
  suppressWarnings(as.numeric(as.character(x[1])))
}

one_summary <- function(path) {
  filename <- basename(path)
  pair_key <- sub("^mrpresso_(.*)\\.rds$", "\\1", filename)
  
  if (!pair_key %in% names(pair_results)) {
    stop("Pair key not found in source TwoSampleMR RDS: ", pair_key)
  }
  
  pair_data <- pair_results[[pair_key]]
  h <- pair_data$harmonized
  if (is.null(h)) h <- pair_data$harmonised
  if (is.null(h)) stop("No harmonized data found for ", pair_key)
  
  status <- pair_data$status
  get_status <- function(name) first_value(status, name)
  
  # Reproduce the usable-SNP filtering used by run_presso.R.
  d <- as.data.table(h)
  if ("mr_keep" %in% names(d)) {
    d <- d[!is.na(mr_keep) & mr_keep]
  }
  
  required <- c(
    "SNP", "beta.exposure", "beta.outcome",
    "se.exposure", "se.outcome"
  )
  missing <- setdiff(required, names(d))
  if (length(missing)) {
    stop(pair_key, " is missing columns: ", paste(missing, collapse = ", "))
  }
  
  d <- d[
    is.finite(beta.exposure) &
      is.finite(beta.outcome) &
      is.finite(se.exposure) & se.exposure > 0 &
      is.finite(se.outcome) & se.outcome > 0
  ]
  d[, SNP := as.character(SNP)]
  d <- d[!is.na(SNP) & nzchar(SNP) & !duplicated(SNP)]
  
  fit <- readRDS(path)
  main <- as.data.table(fit[["Main MR results"]])
  presso <- fit[["MR-PRESSO results"]]
  
  needed_main <- c("MR Analysis", "Causal Estimate", "Sd", "P-value")
  if (is.null(main) || !all(needed_main %in% names(main))) {
    stop("Unexpected Main MR results format in: ", filename)
  }
  
  raw <- main[`MR Analysis` == "Raw"]
  corrected <- main[`MR Analysis` == "Outlier-corrected"]
  
  global <- presso[["Global Test"]]
  distortion <- presso[["Distortion Test"]]
  outliers <- as.data.table(presso[["Outlier Test"]])
  
  outlier_p <- if (!is.null(outliers) && "Pvalue" %in% names(outliers)) {
    vapply(outliers$Pvalue, p_numeric, numeric(1))
  } else {
    numeric()
  }
  valid_outlier_p <- outlier_p[is.finite(outlier_p)]
  
  data.table(
    pair_key = pair_key,
    exposure = as.character(get_status("exposure")),
    outcome = as.character(get_status("outcome")),
    threshold = as.character(get_status("threshold")),
    p_threshold = numeric_value(get_status("p_threshold")),
    n_harmonized = if (!is.null(get_status("n_harmonized"))) {
      as.integer(get_status("n_harmonized"))
    } else {
      nrow(h)
    },
    n_instruments_used = nrow(d),
    global_rss = numeric_value(first_value(global, "RSSobs")),
    global_p = p_text(first_value(global, "Pvalue")),
    global_p_numeric = p_numeric(first_value(global, "Pvalue")),
    n_outlier_snps_p_lt_0_05 = if (length(valid_outlier_p)) {
      sum(valid_outlier_p < 0.05)
    } else {
      NA_integer_
    },
    min_outlier_test_p = if (length(valid_outlier_p)) {
      min(valid_outlier_p)
    } else {
      NA_real_
    },
    distortion_percent =
      numeric_value(first_value(distortion, "Distortion Coefficient")),
    distortion_p = p_text(first_value(distortion, "Pvalue")),
    distortion_p_numeric = p_numeric(first_value(distortion, "Pvalue")),
    raw_ivw_b = if (nrow(raw)) numeric_value(raw[["Causal Estimate"]]) else NA_real_,
    raw_ivw_se = if (nrow(raw)) numeric_value(raw[["Sd"]]) else NA_real_,
    raw_ivw_p = if (nrow(raw)) p_text(raw[["P-value"]]) else NA_character_,
    outlier_adjusted_ivw_b =
      if (nrow(corrected)) numeric_value(corrected[["Causal Estimate"]]) else NA_real_,
    outlier_adjusted_ivw_se =
      if (nrow(corrected)) numeric_value(corrected[["Sd"]]) else NA_real_,
    outlier_adjusted_ivw_p =
      if (nrow(corrected)) p_text(corrected[["P-value"]]) else NA_character_,
    result_file = filename
  )
}

summary <- rbindlist(lapply(rds_files, one_summary), fill = TRUE)
setorder(summary, exposure, outcome)
fwrite(summary, summary_csv, na = "")

cat("Saved summary:", summary_csv, "\n")
cat("Rows:", nrow(summary), "| distinct pair keys:", uniqueN(summary$pair_key), "\n")

# Find exact duplicate signatures among the core results.
metric_cols <- c(
  "global_rss",
  "n_outlier_snps_p_lt_0_05",
  "min_outlier_test_p",
  "distortion_percent",
  "distortion_p_numeric",
  "raw_ivw_b",
  "raw_ivw_se",
  "raw_ivw_p",
  "outlier_adjusted_ivw_b",
  "outlier_adjusted_ivw_se",
  "outlier_adjusted_ivw_p"
)

duplicate_signatures <- summary[
  ,
  .(
    n = .N,
    pairs = paste(
      paste(pair_key, exposure, "->", outcome),
      collapse = " | "
    )
  ),
  by = metric_cols
][n > 1]

fwrite(duplicate_signatures, duplicates_csv, na = "")
cat("Saved duplicate audit:", duplicates_csv, "\n")
print(duplicate_signatures)