#!/bin/bash
# Run one MRlap analysis per stringent TwoSampleMR direction.
# The array is limited to one concurrent task because each pair uses large GWAS files.

#SBATCH --partition=day
#SBATCH --job-name=mrlap_neutrophils
#SBATCH --array=4,8,12,15,17,18,22,26,30,33,35,36%1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=mrlap_%A_%a.out
#SBATCH --error=mrlap_%A_%a.err

#################################################
# please DO NOT remove the following two commands
#################################################
module load StdEnv
export SLURM_EXPORT_ENV=ALL
#################################################

set -euo pipefail
module load R/4.2.0-foss-2020b

PROJECT_DIR="${PROJECT_DIR:-/vast/palmer/pi/polimanti/ellen_m/immune}"
SCRIPT="${PROJECT_DIR}/scripts/cluster scripts/mrlap/run_mrlap.R"
RESULTS_DIR="${PROJECT_DIR}/results/two_sample_mr/mrlap_neutrophils_5e8"
CACHE_DIR="${MRLAP_CACHE_DIR:-/vast/palmer/scratch/polimanti/ejm96/metal_ldsc_pipeline/mrlap_all_sources_cache}"
export PROJECT_DIR MRLAP_RESULTS_DIR="${RESULTS_DIR}" MRLAP_CACHE_DIR="${CACHE_DIR}"
export R_LIBS_USER="/vast/palmer/pi/polimanti/ellen_m/immune/renv/library/R-4.2/x86_64-pc-linux-gnu"

module list 2>&1
echo "PATH=${PATH}"
command -v R || true
command -v Rscript || true
command -v Rscript >/dev/null 2>&1 || {
  echo "Rscript unavailable after loading R/4.2.0-foss-2020b" >&2
  exit 1
}
Rscript --version
echo "R_LIBS_USER=${R_LIBS_USER}"
Rscript -e 'cat(".libPaths():\n"); print(.libPaths()); cat("MRlap visible:", requireNamespace("MRlap", quietly=TRUE), "\n"); if (requireNamespace("MRlap", quietly=TRUE)) cat("MRlap version:", as.character(packageVersion("MRlap")), "\n")'

TASK_ID="${SLURM_ARRAY_TASK_ID:?Submit this script as an array job}"
echo "Running stringent_5e8_${TASK_ID}"
echo "MRlap results: ${RESULTS_DIR}"
echo "Reusable normalized trait cache: ${CACHE_DIR}"

if [[ ! -r "${SCRIPT}" ]]; then
  echo "Cannot read R script: ${SCRIPT}" >&2
  exit 1
fi

mkdir -p "${RESULTS_DIR}" "${CACHE_DIR}"
Rscript "${SCRIPT}" "${TASK_ID}" "${CACHE_DIR}"
