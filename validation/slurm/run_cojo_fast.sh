#!/bin/bash
# cojo_fast on the job lists of the campaign, on one node, after stock has run.
#   sbatch run_cojo_fast.sh <mode> <job list name> [more job list names]
# mode:
#   batch    cojo_fast batch --digest on the jobs it can read from the tables itself
#            (results: <W>/campaign/batch/<name>.jobs.tsv); also with the exhaustive search,
#            with the portable code path and on one thread, as COJO_VARIANTS says
#   single   every job of the lists, one process per job, through run_jobs.py
#            (results: <W>/campaign/res/<name>/cojo_fast.<chunk>.tsv), as many chunks at a time
#            as the job has CPUs
# environment: COJO_BIN (binary), COJO_LABEL (tool label of single mode), COJO_EXTRA (options
# added to every run, e.g. --gcta-compat), COJO_BATCH_DIR (directory of the batch results)
#SBATCH --cpus-per-task=38
#SBATCH --time=11:30:00
#SBATCH --output=logs/%x_%j.log
set -uo pipefail
W=${COJO_SCRATCH:?set COJO_SCRATCH to the working directory of the campaign}
R=${COJO_REPO:?set COJO_REPO to this repository}
export TMPDIR=$W/tmp TMP=$W/tmp TEMP=$W/tmp
C=${COJO_BIN:-$W/bin/cojo_fast}
LABEL=${COJO_LABEL:-cojo_fast}
EXTRA=${COJO_EXTRA:-}
BD=${COJO_BATCH_DIR:-batch}
N=${SLURM_CPUS_PER_TASK:-4}
MODE=$1; shift
cd $W/campaign
mkdir -p batch $BD
echo "host $(hostname), $N CPUs, $($C --version)"
for NAME in "$@"; do
    case $MODE in
        batch)
            python3 $R/validation/jobs_to_batch.py jobs/$NAME.tsv $W/panels batch/$NAME.in.tsv
            /usr/bin/time -f "$NAME batch: %e s wall, %U s user, %M KB" $C batch --jobs batch/$NAME.in.tsv --out $BD/$NAME --digest --threads $N --resume $EXTRA
            # COJO_VARIANTS: any of "exhaustive portable threads1" (1 = all three)
            V=${COJO_VARIANTS:-}
            [ "$V" = 1 ] && V="exhaustive portable threads1"
            for v in $V; do
                case $v in
                    exhaustive) COJO_FAST_EXHAUSTIVE=1 $C batch --jobs batch/$NAME.in.tsv --out $BD/$NAME.exhaustive --digest --threads $N --resume $EXTRA ;;
                    portable)   COJO_FAST_PORTABLE=1 $C batch --jobs batch/$NAME.in.tsv --out $BD/$NAME.portable --digest --threads $N --resume $EXTRA ;;
                    threads1)   $C batch --jobs batch/$NAME.in.tsv --out $BD/$NAME.threads1 --digest --threads 1 --resume $EXTRA ;;
                esac
                echo "DONE batch variant $v $NAME"
            done
            ;;
        single)
            for k in $(seq 0 $((N - 1))); do
                python3 $R/validation/run_jobs.py --jobs jobs/$NAME.tsv --tool $LABEL --bin $C --panels $W/panels \
                    --out res/$NAME --tmp tmp/${NAME}_${LABEL}_$k --chunk $k --nchunks $N --timeout ${COJO_TIMEOUT:-7200} --extra="$EXTRA" \
                    --max-seconds $(( ${COJO_MAX_SECONDS:-39000} - SECONDS )) --tabix ${TABIX:-tabix} > logs/${NAME}_${LABEL}_$k.log 2>&1 &
            done
            wait
            ;;
        *) echo "unknown mode $MODE"; exit 2 ;;
    esac
    echo "DONE $MODE $NAME"
done
