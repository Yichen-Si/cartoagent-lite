#!/bin/bash
#SBATCH -J td_peel
#SBATCH -p short
#SBATCH -c 4
#SBATCH --mem=6G
#SBATCH -t 04:48:00
#SBATCH -o td_peel_%j.log
# cartoagent-lite tissue-domains template: one peel draw (Amendment 9 loop: round 0 on the three K = 24 seeds, then residue
# punkst fits x 3 seeds per round). Two draws are mandatory: submit DRAW=1 and DRAW=2 (they may run in parallel). The
# first job to arrive also builds the sections and kit stages (stage locks: the other job waits, then skips them);
# whichever draw finishes second picks the draw of record. Runs `tissue_domains run --until peel --draw $DRAW`.
#
# Env:  CONFIG, CARTOAGENT_LITE (required), DRAW = 1 | 2 (required), PY (default python3). punkst threads follow -c (--threads
#       overrides the config's `threads`, which is not part of any stage key).
#
# Sizing (port plan; the original peel script, measured 2026-09-24 at -c 4, A7): wall pup 2:12-2:24 (CPU 61-66 %),
# VisiumHD 2:52-3:40 (CPU 44-45 %), E18.5 6:02-6:05 (CPU 60 %); PEAK_RSS 2.2 / 3.5 / 2.8 GiB + punkst <= 1.9G -> 6G.
# Header = the pup (-c 4 -t 4:48 = 2x). Per section on the CLI: VisiumHD `-c 3 -t 7:30`, E18.5 `-c 4 -t 12:00` (short max).
# The kit (built inside the first draw job) is not measured in the plan (the original domain kit's 8G was an unmeasured first
# request); its arrays are smaller than round 0's, but read MaxRSS after the first run. The loop logs PEAK_RSS (true peak).
set -euo pipefail
: "${CONFIG:?set CONFIG=<tissue-domains config.json>}"
: "${CARTOAGENT_LITE:?set CARTOAGENT_LITE=<cartoagent-lite checkout>}"
: "${DRAW:?set DRAW=1 or DRAW=2}"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export CARTOAGENT_LITE_COMMIT=$(git -C "$CARTOAGENT_LITE" rev-parse --short HEAD 2>/dev/null || echo unknown)
echo "START peel draw $DRAW cartoagent-lite $CARTOAGENT_LITE_COMMIT $(date '+%F %T')"
PYTHONPATH="$CARTOAGENT_LITE" "${PY:-python3}" -m cartoagent_lite.tissue_domains run --config "$CONFIG" --until peel --draw "$DRAW" \
    --threads "$SLURM_CPUS_PER_TASK"
echo "DONE $(date '+%F %T')"
