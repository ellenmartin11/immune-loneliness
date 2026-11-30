suppressPackageStartupMessages(library(MRPRESSO))

# Run one 5e-8 comparison from the all-sources TwoSampleMR results object.
project_dir <- "/vast/palmer/pi/polimanti/ellen_m/immune"
input_file <- Sys.getenv(
  "MR_PAIRS_RDS",
  unset = file.path(project_dir, "results/two_sample_mr/bidirectional_all_sources/twosamplemr_all_pair_results.rds")
)
results_dir <- Sys.getenv(
  "MRPRESSO_RESULTS_DIR",
  unset = file.path(project_dir, "results/two_sample_mr/presso_all_sources_5e8")
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript run_mrpresso.R <stringent_5e8_index>")
pair_name <- args[[1L]]
if (!grepl("^stringent_5e8_[0-9]+$", pair_name)) {
  stop("Expected a pair key like stringent_5e8_1; received: ", pair_name)
}

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
output_file <- file.path(results_dir, paste0("mrpresso_", pair_name, ".rds"))
status_file <- file.path(results_dir, paste0("mrpresso_", pair_name, ".status.txt"))

# A saved result is the resume marker, so completed tasks are not repeated.
if (file.exists(output_file) && file.info(output_file)$size > 0) {
  message("Already completed; leaving saved result unchanged: ", output_file)
  quit(save = "no", status = 0)
}
if (!file.exists(input_file)) stop("Cannot find all-sources MR results: ", input_file)

pair_results <- readRDS(input_file)
if (!pair_name %in% names(pair_results)) {
  stop("Pair key not found: ", pair_name, ". Available keys: ",
       paste(names(pair_results), collapse = ", "))
}
pair_data <- pair_results[[pair_name]]
if (is.null(pair_data$harmonized)) {
  stop("No harmonized dataset stored in ", pair_name)
}

# Verify the stored threshold in both the pair status and harmonized rows.
status_threshold <- suppressWarnings(as.numeric(pair_data$status$p_threshold[[1L]]))
data_threshold <- if ("p_threshold" %in% names(pair_data$harmonized)) {
  unique(suppressWarnings(as.numeric(pair_data$harmonized$p_threshold)))
} else numeric()
if (length(status_threshold) != 1L || !is.finite(status_threshold) ||
    !isTRUE(all.equal(status_threshold, 5e-8))) {
  stop("Refusing to run ", pair_name, ": status p_threshold is not 5e-8")
}
if (length(data_threshold) != 1L || !is.finite(data_threshold) ||
    !isTRUE(all.equal(data_threshold, 5e-8))) {
  stop("Refusing to run ", pair_name,
       ": harmonized p_threshold is missing, mixed, or not 5e-8")
}
if (!is.null(pair_data$status$run_status) &&
    !identical(as.character(pair_data$status$run_status[[1L]]), "completed")) {
  stop("The source comparison is not marked completed: ", pair_name)
}

run_presso_pair <- function(hdat, nb_distribution = 10000L, seed = 123L) {
  d <- as.data.frame(hdat)
  required <- c("SNP", "beta.exposure", "beta.outcome", "se.exposure", "se.outcome")
  missing <- setdiff(required, names(d))
  if (length(missing)) stop("Harmonized data missing: ", paste(missing, collapse = ", "))

  if ("mr_keep" %in% names(d)) d <- d[!is.na(d$mr_keep) & d$mr_keep, , drop = FALSE]
  d <- d[
    is.finite(d$beta.exposure) & is.finite(d$beta.outcome) &
      is.finite(d$se.exposure) & d$se.exposure > 0 &
      is.finite(d$se.outcome) & d$se.outcome > 0,
    , drop = FALSE
  ]
  d$SNP <- as.character(d$SNP)
  d <- d[!is.na(d$SNP) & nzchar(d$SNP) & !duplicated(d$SNP), , drop = FALSE]
  if (nrow(d) < 4L) stop("MR-PRESSO needs at least 4 usable SNPs; found ", nrow(d))

  # NbDistribution must exceed the number of instruments.
  nb_distribution <- max(as.integer(nb_distribution), nrow(d) + 1L)
  rownames(d) <- d$SNP
  message("Usable SNPs: ", nrow(d), "; simulations: ", nb_distribution)

  MRPRESSO::mr_presso(
    BetaOutcome = "beta.outcome", BetaExposure = "beta.exposure",
    SdOutcome = "se.outcome", SdExposure = "se.exposure", data = d,
    OUTLIERtest = TRUE, DISTORTIONtest = TRUE,
    NbDistribution = nb_distribution, SignifThreshold = 0.05, seed = seed
  )
}

message("Using 5e-8 comparison: ", pair_name, " | ",
        pair_data$status$exposure[[1L]], " -> ", pair_data$status$outcome[[1L]])
message("Input RDS: ", input_file)
result <- tryCatch(
  run_presso_pair(pair_data$harmonized, nb_distribution = 10000L, seed = 123L),
  error = function(e) {
    writeLines(paste("FAILED", conditionMessage(e)), status_file)
    stop(e)
  }
)

saveRDS(result, output_file)
writeLines("COMPLETED", status_file)
message("Saved MR-PRESSO result: ", output_file)
