#!/bin/bash
#SBATCH --job-name=sdx_forcing_vs_julia
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --mail-type=FAIL

# Compare the ERA5.e1 CLIFF forcing cache with the Julia pixel files of
# fluxnetBGI2021.BRK15.HR and fluxnetBGI2021.LTL07.HR. See README.md. Submit from
# the root of the repository clone on the cluster:
#     source slurm_scripts/env.sh
#     sbatch -p "$SDX_PARTITION" \
#         -o "$SDX_ROOT/output/slurm_logs/forcing_vs_julia_%j.log" \
#         validation/cliff_forcing_vs_julia/run.sbatch [out csv] [compare.py options]
# The csv defaults to
# $SDX_ROOT/output/validation/cliff_forcing_vs_julia/compare_<date>.csv.

set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
if [ -n "${SLURM_SUBMIT_DIR:-}" ] && [ -f "$SLURM_SUBMIT_DIR/slurm_scripts/env.sh" ]; then
    here="$SLURM_SUBMIT_DIR/validation/cliff_forcing_vs_julia"
fi
source "$here/../../slurm_scripts/env.sh"
out="${1:-$SDX_ROOT/output/validation/cliff_forcing_vs_julia/compare_$(date +%Y%m%d).csv}"
shift || true

echo "on ${SLURMD_NODENAME:-$(hostname -s)} with ${SLURM_CPUS_PER_TASK:-1} cpus," \
    "started $(date), repository at $(git -C "$SDX_REPO" log -1 --format='%h %s')"
"$SDX_PYTHON" -W ignore "$here/compare.py" --out "$out" \
    --workers "${SLURM_CPUS_PER_TASK:-4}" "$@"
echo "ended $(date)"
