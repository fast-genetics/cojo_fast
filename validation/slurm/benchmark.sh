#!/bin/bash
# Speed of stock GCTA and cojo_fast on the same node, one run after the other.
#   sbatch [--array=...] benchmark.sh <job list name> <result name> [tools: default both, 1 thread]
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.log
set -euo pipefail
W=${COJO_SCRATCH:?set COJO_SCRATCH to the working directory of the campaign}
R=${COJO_REPO:?set COJO_REPO to this repository}
export TMPDIR=$W/tmp TMP=$W/tmp TEMP=$W/tmp
NAME=$1; RES=$2; MODE=${3:-pair}
G=$W/stock/gcta-1.95.4-extracted/squashfs-root/usr/bin/gcta64
C=$W/bin/cojo_fast
JOBS=$W/campaign/jobs/$NAME.tsv
if [ -n "${SLURM_ARRAY_TASK_ID:-}" ]; then
    # one job of the list per array task
    head -1 $JOBS > $W/campaign/bench/$RES.$SLURM_ARRAY_TASK_ID.jobs.tsv
    sed -n "$((SLURM_ARRAY_TASK_ID + 2))p" $JOBS >> $W/campaign/bench/$RES.$SLURM_ARRAY_TASK_ID.jobs.tsv
    JOBS=$W/campaign/bench/$RES.$SLURM_ARRAY_TASK_ID.jobs.tsv
    RES=$RES.$SLURM_ARRAY_TASK_ID
fi
case $MODE in
    pair)    TOOLS="--tool cojo_fast=$C --tool stock=$G" ;;
    threads) TOOLS="--tool cojo_fast_t1=$C --tool cojo_fast_t4=$C,--thread-num\ 4 --tool cojo_fast_t8=$C,--thread-num\ 8 --tool stock_t1=$G --tool stock_t8=$G,--thread-num\ 8" ;;
    fast)    TOOLS="--tool cojo_fast=$C" ;;
esac
lscpu | grep -E "Model name" ; echo "host $(hostname)"
eval python3 $R/validation/benchmark.py --jobs $JOBS --panels $W/panels --out $W/campaign/bench/$RES.tsv --tmp $W/campaign/tmp/bench_${RES} $TOOLS \
    --repeat ${COJO_REPEAT:-1} --timeout ${COJO_TIMEOUT:-36000} --tabix ${TABIX:-tabix}
