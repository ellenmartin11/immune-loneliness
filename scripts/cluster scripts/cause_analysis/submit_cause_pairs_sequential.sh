#!/bin/bash
# Run this helper from a login terminal with bash (do not submit this helper
# itself with sbatch). It queues each pair job in sequence to protect the cache.
set -euo pipefail

if [[ -n "${SLURM_JOB_ID:-}" ]]; then
  echo "Run this helper from a login terminal with bash, not with sbatch." >&2
  exit 1
fi

PROJECT_DIR="/vast/palmer/pi/polimanti/ellen_m/immune"
SBATCH_SCRIPT="${PROJECT_DIR}/scripts/cluster scripts/cause_analysis/submit_cause_all_pairs_matched.sh"
if [[ ! -r "${SBATCH_SCRIPT}" ]]; then
  echo "Cannot read pair-job script: ${SBATCH_SCRIPT}" >&2
  echo "Edit PROJECT_DIR in this helper if the cluster project moved." >&2
  exit 1
fi
PAIRS=(
  AoU_Loneliness_to_Triglycerides
  AoU_Loneliness_to_T2D
  AoU_Loneliness_to_Depression
  PanUKB_Loneliness_to_Triglycerides
  PanUKB_Loneliness_to_T2D
  PanUKB_Loneliness_to_Depression
  Loneliness_Metal__to_Triglycerides
  Loneliness_Metal__to_T2D
  Loneliness_Metal__to_Depression
  Triglycerides_to_T2D
  Triglycerides_to_Depression
  T2D_to_Depression
  Triglycerides_to_AoU_Loneliness
  T2D_to_AoU_Loneliness
  Depression_to_AoU_Loneliness
  Triglycerides_to_PanUKB_Loneliness
  T2D_to_PanUKB_Loneliness
  Depression_to_PanUKB_Loneliness
  Triglycerides_to_Loneliness_Metal_
  T2D_to_Loneliness_Metal_
  Depression_to_Loneliness_Metal_
  T2D_to_Triglycerides
  Depression_to_Triglycerides
  Depression_to_T2D
)

previous_job=""
for pair in "${PAIRS[@]}"; do
  if [[ -n "${previous_job}" ]]; then
    job_id="$(sbatch --parsable --dependency="afterany:${previous_job}" "${SBATCH_SCRIPT}" "${pair}")"
  else
    job_id="$(sbatch --parsable "${SBATCH_SCRIPT}" "${pair}")"
  fi
  previous_job="${job_id%%;*}"
  echo "Queued ${pair}: job ${previous_job}"
done

echo "Queued all ${#PAIRS[@]} CAUSE pair jobs in sequence."
