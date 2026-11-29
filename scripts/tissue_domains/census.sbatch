#!/bin/bash
#SBATCH -J td_census
#SBATCH -p short
#SBATCH -c 2
#SBATCH --mem=3840M
#SBATCH -t 00:50:00
#SBATCH -o td_census_%j.log
# cartoagent-lite tissue-domains template: the home check (fine units and coarse families claimed onto the record draw's peel
# rows -> gene census over the hex token file -> verdicts -> home table). Needs the thin stage. Runs
# `tissue_domains run --only home`.
#
# Env:  CONFIG, CARTOAGENT_LITE (required), PY (default python3).
#
# Sizing (port plan; the original census script, measured 2026-09-19 on the ORIGINAL harness, -c 2):
#   pup     2.50 GiB / 12:29 (job 53882151)                 -> --mem=3840M -t 0:50:00   (header)
#   vhd     pilot 2.93 GiB, full 28:48 at 4608M (53882148)  -> --mem=4608M -t 1:45:00
#   e185    pilot 5.06 GiB, full 40:09 at 8G (53882149)     -> --mem=8G    -t 2:30:00
# Full runs sat at their cgroup cap (page cache counted); the pilots are process memory. The port keeps the attributed
# mass only for nominated (bed, factor) columns (less memory) but streams the hex file twice (~2x the census time) and
# also runs the beds and verdict steps (presence_pass was a separate job), so the FIRST port run gets ~4x the original
# elapsed (above). Then read sacct MaxRSS, Elapsed, TotalCPU and fold -t back to 2x the measured elapsed. The verdict step's 3G
# (presence_pass.sbatch) fits under every value above.
# Presence rule v1 (home_check census --attribution all, tissue_domains presence_rule "v1"): v1 credit needs attribution for
# every scored (bed, factor) pair, not only nominated ones, and the v1 verdict step runs the null. Re-measure MaxRSS / Elapsed /
# TotalCPU on a pilot and resize this header (1.5x MaxRSS, -t <= 2x elapsed, -c from TotalCPU) before any v1 fleet; the
# values above were measured on the pre-v1 (nominated-only) census.
set -euo pipefail
: "${CONFIG:?set CONFIG=<tissue-domains config.json>}"
: "${CARTOAGENT_LITE:?set CARTOAGENT_LITE=<cartoagent-lite checkout>}"
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK
export CARTOAGENT_LITE_COMMIT=$(git -C "$CARTOAGENT_LITE" rev-parse --short HEAD 2>/dev/null || echo unknown)
echo "START home check cartoagent-lite $CARTOAGENT_LITE_COMMIT $(date '+%F %T')"
PYTHONPATH="$CARTOAGENT_LITE" "${PY:-python3}" -m cartoagent_lite.tissue_domains run --config "$CONFIG" --only home
echo "DONE $(date '+%F %T')"
