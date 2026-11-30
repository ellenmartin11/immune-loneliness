#!/bin/bash
# Run each directed comparison as a separate Slurm task (up to four at once).
# The R script reads the all-sources results RDS and selects the 5e-8 harmonized data.
# Resubmitting is safe: it skips pairs with an existing result RDS.
#SBATCH --partition=day
#SBATCH --job-name=mr_presso_all
#SBATCH --array=1-24%4
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=mr_presso_%A_%a.out
#SBATCH --error=mr_presso_%A_%a.err

#################################################
# please DO NOT remove the following two commands
#################################################
module load StdEnv
export SLURM_EXPORT_ENV=ALL
#################################################

set -euo pipefail
module load R/4.2.0-foss-2020b

PROJECT_DIR="/vast/palmer/pi/polimanti/ellen_m/immune"
SCRIPT="${PROJECT_DIR}/scripts/cluster scripts/mr_presso/run_mrpresso.R"
export MR_PAIRS_RDS="${MR_PAIRS_RDS:-${PROJECT_DIR}/results/two_sample_mr/bidirectional_all_sources/twosamplemr_all_pair_results.rds}"

TASK_ID="${SLURM_ARRAY_TASK_ID:?Submit this script as a Slurm array job}"
PAIR_NAME="stringent_5e8_${TASK_ID}"

cd "${PROJECT_DIR}"
echo "Pair: ${PAIR_NAME}"
echo "All-sources MR results: ${MR_PAIRS_RDS}"
echo "Rscript: $(command -v Rscript)"
Rscript --version

if [[ ! -r "${SCRIPT}" ]]; then
  echo "Cannot read R script: ${SCRIPT}" >&2
  exit 1
fi

Rscript "${SCRIPT}" "${PAIR_NAME}"
