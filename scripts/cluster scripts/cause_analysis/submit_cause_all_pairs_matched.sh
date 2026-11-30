#!/bin/bash
# Build-match coordinate IDs to rsIDs, then run the full directed CAUSE network.

#SBATCH --partition=day
#SBATCH --job-name=cause_metal_match
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=cause_metal_match_%j.out
#SBATCH --error=cause_metal_match_%j.err

#################################################
# please DO NOT remove the following two commands
#################################################
module load StdEnv
export SLURM_EXPORT_ENV=ALL
#################################################

set -euo pipefail

if [[ "$#" -gt 1 ]]; then
  echo "Usage: sbatch submit_cause_all_pairs_matched.sh [pair_name]" >&2
  exit 1
fi
PAIR_NAME="${1:-}"

# Use the R 4.2 environment containing CAUSE and loo 2.9.0.
module load R/4.2.0-foss-2020b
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

PROJECT_DIR="/vast/palmer/pi/polimanti/ellen_m/immune"
SCRIPT_DIR="${PROJECT_DIR}/scripts/cluster scripts/cause_analysis"
OUT_DIR="${PROJECT_DIR}/results/two_sample_mr/cause/all_pairs_build_matched_p1e-3"

mkdir -p "${OUT_DIR}"
if [[ ! -r "${SCRIPT_DIR}/cause_all_pairs_matched.R" ]]; then
  echo "Cannot read R runner: ${SCRIPT_DIR}/cause_all_pairs_matched.R" >&2
  exit 1
fi

if [[ -n "${PAIR_NAME}" ]]; then
  echo "Running only pair: ${PAIR_NAME}"
  Rscript "${SCRIPT_DIR}/cause_all_pairs_matched.R" "${OUT_DIR}" "${PAIR_NAME}"
else
  echo "Running all directed pairs in one job"
  Rscript "${SCRIPT_DIR}/cause_all_pairs_matched.R" "${OUT_DIR}"
fi
