#!/bin/bash
#SBATCH --partition=day
#SBATCH --job-name=cause_neut
#SBATCH --array=1-8%1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=cause_neut_%A_%a.out
#SBATCH --error=cause_neut_%A_%a.err

#################################################
# please DO NOT remove the following two commands
#################################################
module load StdEnv
export SLURM_EXPORT_ENV=ALL
#################################################

set -euo pipefail
module load R/4.2.0-foss-2020b

PROJECT_DIR="/vast/palmer/pi/polimanti/ellen_m/immune"
SCRIPT="${PROJECT_DIR}/scripts/cluster scripts/cause_analysis/cause_all_pairs_matched.R"

# Keep these new CAUSE results separate from the existing all-pairs results.
OUT_DIR="${PROJECT_DIR}/results/two_sample_mr/cause/neutrophils_only_p1e-3"

# Reuse the prior normalized GWAS inputs; pair fits and outputs go to OUT_DIR.
export CAUSE_NORMALIZED_CACHE_DIR="${PROJECT_DIR}/results/two_sample_mr/cause/all_pairs_build_matched_p1e-3/build_matched_cache_v2/normalized_inputs"
export R_LIBS_USER="/vast/palmer/pi/polimanti/ellen_m/immune/renv/library/R-4.2/x86_64-pc-linux-gnu"

case "${SLURM_ARRAY_TASK_ID:-}" in
  1)  PAIR_NAME="AoU_Loneliness_to_Neutrophils" ;;
  2)  PAIR_NAME="Neutrophils_to_AoU_Loneliness" ;;
  3)  PAIR_NAME="PanUKB_Loneliness_to_Neutrophils" ;;
  4)  PAIR_NAME="Neutrophils_to_PanUKB_Loneliness" ;;
  5) PAIR_NAME="Loneliness_Metal__to_Neutrophils" ;;
  6) PAIR_NAME="Neutrophils_to_Loneliness_Metal_" ;;
  7)  PAIR_NAME="Depression_to_Neutrophils" ;;
  8) PAIR_NAME="Neutrophils_to_Depression" ;;
  *)
    echo "Unexpected SLURM_ARRAY_TASK_ID: ${SLURM_ARRAY_TASK_ID:-unset}" >&2
    exit 1
    ;;
esac

echo "Running CAUSE pair: ${PAIR_NAME}"
echo "New output directory: ${OUT_DIR}"
echo "Reusing normalized input cache: ${CAUSE_NORMALIZED_CACHE_DIR}"

if [[ ! -r "${SCRIPT}" ]]; then
  echo "Cannot read R script: ${SCRIPT}" >&2
  exit 1
fi

mkdir -p "${OUT_DIR}" "${CAUSE_NORMALIZED_CACHE_DIR}"

Rscript "${SCRIPT}" "${OUT_DIR}" "${PAIR_NAME}"