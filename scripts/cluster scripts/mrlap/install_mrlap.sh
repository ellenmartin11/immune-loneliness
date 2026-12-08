#!/bin/bash
# Install MRlap into the R 4.2 library used by the MRlap Slurm jobs.

#SBATCH --partition=day
#SBATCH --job-name=install_mrlap
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=install_mrlap_%j.out
#SBATCH --error=install_mrlap_%j.err

#################################################
# please DO NOT remove the following two commands
#################################################
module load StdEnv
export SLURM_EXPORT_ENV=ALL
#################################################

set -euo pipefail
module load R/4.2.0-foss-2020b

export R_LIBS_USER="/vast/palmer/pi/polimanti/ellen_m/immune/renv/library/R-4.2/x86_64-pc-linux-gnu"
mkdir -p "${R_LIBS_USER}"

module list 2>&1
command -v Rscript
Rscript --version

Rscript -e 'lib <- Sys.getenv("R_LIBS_USER"); if (!requireNamespace("remotes", quietly=TRUE, lib.loc=lib)) install.packages("remotes", lib=lib, repos="https://cloud.r-project.org"); remotes::install_github("n-mounier/MRlap", lib=lib, dependencies=TRUE, upgrade="never"); stopifnot(requireNamespace("MRlap", quietly=TRUE, lib.loc=lib)); cat("MRlap", as.character(utils::packageVersion("MRlap", lib.loc=lib)), "installed in", lib, "\n")'
