#!/bin/bash
#SBATCH -J td_k24_fit
#SBATCH -p short
#SBATCH --array=1-3
#SBATCH -c 8
#SBATCH --mem=3G
#SBATCH -t 00:08:00
#SBATCH -o td_k24_fit_%A_%a.log
# cartoagent-lite tissue-domains template: the three whole-slide K = 24 seed fits (round 0 of the kit and the peel).
# One array task per seed; writes the config's seeds[i].results (<prefix>.results.tsv + .model.tsv), skips a seed whose
# results already exist. Settings = the A9 fits of record: epochs max(2, round(1.2M / n_units)), minibatch 500,
# min-count-train 20, --transform (without it punkst writes the model only and the kit has nothing to segment).
#
# Env:  CONFIG    tissue-domains config JSON (required)
#       CARTOAGENT_LITE cartoagent-lite checkout (required; sbatch runs a spooled copy of this file, so it cannot find the repo itself)
#       PY        python with numpy/scipy (default python3)
#
# Sizing (port plan; the original K=24 fit script, measured 2026-09-19): the pup (710,365 rows, 5,010 genes) peaked at
# 1.92G MaxRSS in 3:54 at -c 8 (job 53941495) -> --mem 3G (1.5x), -t 8 min (2x). VisiumHD and E18.5 (452k / 478k rows,
# 3 epochs) ran inside a 512M request; their MaxRSS and elapsed are not in the plan -> submit them with --mem=512M and read
# sacct MaxRSS,Elapsed,TotalCPU back after the first array. CPU efficiency at -c 8 is unmeasured: check TotalCPU /
# (Elapsed x 8) >= 0.5 on the first run and lower -c if it is not. A new dataset: one seed as a pilot first.
set -euo pipefail
: "${CONFIG:?set CONFIG=<tissue-domains config.json>}"
: "${CARTOAGENT_LITE:?set CARTOAGENT_LITE=<cartoagent-lite checkout>}"
SEED=${SEED:-${SLURM_ARRAY_TASK_ID:?run as an array (1-3) or set SEED}}
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
echo "START k24 seed $SEED $(date '+%F %T')"
PYTHONPATH="$CARTOAGENT_LITE" "${PY:-python3}" -m cartoagent_lite.tissue_domains fit-seed --config "$CONFIG" --seed "$SEED" \
    --threads "$SLURM_CPUS_PER_TASK"
echo "DONE $(date '+%F %T')"
