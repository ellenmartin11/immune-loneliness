#!/bin/bash

#SBATCH --job-name=prscs_chr22
#SBATCH --account=polimanti
#SBATCH --partition=day
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=prscs_chr22_%j.out
#SBATCH --error=prscs_chr22_%j.err

#################################################
# please DO NOT remove the following two commands
#################################################
module load StdEnv
export SLURM_EXPORT_ENV=ALL
#################################################

set -euo pipefail
set -e

# Activate Python environment
module load miniconda/26.9.4
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate prscs

# Limit threads
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# Define paths
PROJECT="/vast/palmer/pi/polimanti/ellen_m/immune"

PRSCS_SCRIPT="${PROJECT}/PRScs/PRScs.py"

REF_DIR="/vast/palmer/pi/polimanti/ellen_m/immune_data/prs/ldblk_1kg_eur"

BIM_PREFIX="/gpfs/gibbs/pi/polimanti/LDSC_1000G/g1000_eur"

SST_FILE="/vast/palmer/pi/polimanti/ellen_m/immune_data/prs/panukb_loneliness_prscs.txt"

OUT_DIR="${PROJECT}/results/prscs/test"

mkdir -p "$OUT_DIR"

# Run PRS-CS-auto on chromosome 22
python "$PRSCS_SCRIPT" \
--ref_dir="$REF_DIR" \
--bim_prefix="$BIM_PREFIX" \
--sst_file="$SST_FILE" \
--n_gwas=243335 \
--chrom=22 \
--n_iter=1000 \
--n_burnin=500 \
--thin=5 \
--out_dir="${OUT_DIR}/panukb_loneliness" \
--seed=42

echo "PRS-CS chromosome 22 completed."
