#!/usr/bin/env bash
#SBATCH --job-name=pah_native_audit
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=pah_native_audit_%j.out
#SBATCH --error=pah_native_audit_%j.err

# Starting resource estimates only. Read live Sherlock policy and select the
# real account/partition before submission. This script submits no other jobs.
# Export HANDOFF_DIR, PREFLIGHT_OUTPUT (a NEW directory), and PYTHON_BIN.
set -euo pipefail
: "${SLURM_JOB_ID:?Run through a Slurm allocation, not a login-node shell}"
: "${HANDOFF_DIR:?Set the absolute docs/pah_fitting_campaign directory}"
: "${PREFLIGHT_OUTPUT:?Set a new absolute output directory outside input files}"
: "${PYTHON_BIN:?Set the Python executable in the chosen reader environment}"
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
exec "$PYTHON_BIN" "$HANDOFF_DIR/scripts/preflight_native.py" \
    --contract "$HANDOFF_DIR/native_data_contract.json" \
    --output "$PREFLIGHT_OUTPUT"
