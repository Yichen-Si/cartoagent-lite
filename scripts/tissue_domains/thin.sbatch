#!/bin/bash
#SBATCH -J td_thin
#SBATCH -p short
#SBATCH -c 1
#SBATCH --mem=3500M
#SBATCH -t 00:20:00
#SBATCH -o td_thin_%j.log
# cartoagent-lite tissue-domains template: the coarse and thin stages (peel -> coarse map on the fine fit; fine units, fragment
# pools, coarse families with 20 draws of each null). Needs the peel stage (both draws + the draw of record): runs
# `tissue_domains run --only coarse` then `--only thin`, each of which REFUSES when its upstream stage is not done (never
# `--until thin`, which would build a missing peel draw inside this 1-core, 20-minute job).
#
# Env:  CONFIG, CARTOAGENT_LITE (required), PY (default python3).
#
# Sizing (the original thin-tier script's header, native lattices of record): MaxRSS VisiumHD 1.08 GB, E18.5 2.33 GB (jobs
# 52243220/1) -> --mem=3500M (1.5x the larger; VisiumHD alone: sbatch --mem=1700M on the command line); elapsed 7:22 / 8:45
# on 1 core, TotalCPU = elapsed (jobs 54535164/5) -> -t 0:20:00 (2x the longer). (The 4.19 GB at 1.07M hexagons was E18.5 at
# 12 um, not a lattice of record.) Re-read sacct MaxRSS / Elapsed after the first port run and fold the values in.
set -euo pipefail
: "${CONFIG:?set CONFIG=<tissue-domains config.json>}"
: "${CARTOAGENT_LITE:?set CARTOAGENT_LITE=<cartoagent-lite checkout>}"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export CARTOAGENT_LITE_COMMIT=$(git -C "$CARTOAGENT_LITE" rev-parse --short HEAD 2>/dev/null || echo unknown)
echo "START thin cartoagent-lite $CARTOAGENT_LITE_COMMIT $(date '+%F %T')"
for stage in coarse thin; do
    PYTHONPATH="$CARTOAGENT_LITE" "${PY:-python3}" -m cartoagent_lite.tissue_domains run --config "$CONFIG" --only "$stage"
done
echo "DONE $(date '+%F %T')"
