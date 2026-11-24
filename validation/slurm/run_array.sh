#!/bin/bash
# One array task of the validation campaign: a share of a job list with one tool.
#   sbatch --array=0-<N-1> [--partition ...] run_array.sh <job list name> <tool> <N> [extra options for the tool]
# <job list name>: <W>/campaign/jobs/<name>.tsv; <tool>: stock | stock1941 | oracle | cojo_fast.
# Results go to <W>/campaign/res/<name>/<tool>.<task>.tsv; a rerun continues where it stopped.
#SBATCH --cpus-per-task=1
#SBATCH --time=11:30:00
#SBATCH --output=logs/%x_%A_%a.log
set -euo pipefail
W=${COJO_SCRATCH:?set COJO_SCRATCH to the working directory of the campaign}
R=${COJO_REPO:?set COJO_REPO to this repository}
export TMPDIR=$W/tmp TMP=$W/tmp TEMP=$W/tmp
NAME=$1; TOOL=$2; N=$3; EXTRA=${4:-}
case $TOOL in
    stock)     BIN=$W/stock/gcta-1.95.4-extracted/squashfs-root/usr/bin/gcta64 ;;
    stock1941) BIN=${GCTA_1941:-$W/stock/gcta-1.94.1} ;;
    oracle)    BIN=$W/oracle_340/cojo_oracle ;;
    oracle337) BIN=$W/oracle_337/cojo_oracle ;;
    cojo_fast) BIN=$W/bin/cojo_fast ;;
    *) echo "unknown tool $TOOL"; exit 2 ;;
esac
LABEL=${COJO_LABEL:-$TOOL}
python3 $R/validation/run_jobs.py --jobs $W/campaign/jobs/$NAME.tsv --tool $LABEL --bin $BIN \
    --panels $W/panels --out $W/campaign/res/$NAME --tmp $W/campaign/tmp/${NAME}_${LABEL}_$SLURM_ARRAY_TASK_ID \
    --chunk $SLURM_ARRAY_TASK_ID --nchunks $N --timeout ${COJO_TIMEOUT:-1800} --max-seconds 39600 \
    --tabix ${TABIX:-tabix} --extra "$EXTRA"
