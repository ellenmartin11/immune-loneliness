#!/bin/bash
#SBATCH --job-name=prscs_sequential
#SBATCH --account=polimanti
#SBATCH --partition=day
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=prscs_sequential_%j.out
#SBATCH --error=prscs_sequential_%j.err

set -euo pipefail

#################################################
# please DO NOT remove the following two commands
#################################################
module load StdEnv
export SLURM_EXPORT_ENV=ALL
#################################################

# --------------------------------------------------
# Paths
# --------------------------------------------------

PROJECT="/vast/palmer/pi/polimanti/ellen_m/immune"

PRSCS_SCRIPT="${PROJECT}/PRScs/PRScs.py"

REF_DIR="/vast/palmer/pi/polimanti/ellen_m/immune_data/prs/ldblk_1kg_eur/"

BIM_PREFIX="/gpfs/gibbs/pi/polimanti/LDSC_1000G/g1000_eur"

SST_FILE="${PROJECT}/panukb_loneliness_prscs.txt"

OUT_DIR="${PROJECT}/results/prscs/panukb_loneliness"

mkdir -p "$OUT_DIR"
mkdir -p "${OUT_DIR}/logs"

# --------------------------------------------------
# Environment
# --------------------------------------------------

module load miniconda/26.9.4

source "$(conda info --base)/etc/profile.d/conda.sh"

conda activate prscs

# Restrict numerical libraries to one CPU

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

# --------------------------------------------------
# PRS-CS parameters
# --------------------------------------------------

N_GWAS=243335
N_ITER=1000
N_BURNIN=500
THIN=5

# --------------------------------------------------
# Run chromosomes sequentially
# --------------------------------------------------

echo "Starting PRS-CS: $(date)"

for CHR in $(seq 2 21); do

echo "========================================"
echo "Starting chromosome ${CHR}: $(date)"
echo "========================================"

python "$PRSCS_SCRIPT" \
--ref_dir="$REF_DIR" \
--bim_prefix="$BIM_PREFIX" \
--sst_file="$SST_FILE" \
--n_gwas="$N_GWAS" \
--chrom="$CHR" \
--n_iter="$N_ITER" \
--n_burnin="$N_BURNIN" \
--thin="$THIN" \
--out_dir="${OUT_DIR}/panukb_loneliness" \
--seed="$((42 + CHR))" \
> "${OUT_DIR}/logs/chr${CHR}.log" 2>&1

echo "Completed chromosome ${CHR}: $(date)"

done

echo "========================================"
echo "All requested chromosomes completed."
echo "Finished: $(date)"
echo "========================================"