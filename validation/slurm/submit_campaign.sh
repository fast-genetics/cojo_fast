#!/bin/bash
# The SLURM submissions of the validation campaign, as they were made on CSD3 (University of
# Cambridge) in November 2026. A record and a template: set COJO_SCRATCH (working directory),
# COJO_REPO (this repository) and TABIX, add your --account and check the partitions before
# using it elsewhere. Every array can be submitted again; it continues where it stopped.
#
#   submit_campaign.sh stock | noise | bench | cojo_fast
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
A=$HERE/run_array.sh
B=$HERE/benchmark.sh
F=$HERE/run_cojo_fast.sh
case ${1:-} in
stock)
    # stock GCTA 1.95.4 on every job list: 141,600 GTEx jobs, 45,450 GWAS-locus jobs, 264 whole chromosomes
    sbatch --job-name=cjS_gtex_eur --partition=icelake       --array=0-39 $A gtex.kg38_eur stock 40
    sbatch --job-name=cjS_gtex_all --partition=icelake       --array=0-39 $A gtex.kg38_all stock 40
    sbatch --job-name=cjS_gtex_int --partition=icelake-himem --array=0-59 $A gtex.interval stock 60
    sbatch --job-name=cjS_gwas_eur --partition=icelake       --array=0-11 $A gwas.kg38_eur stock 12
    sbatch --job-name=cjS_gwas_all --partition=icelake       --array=0-15 $A gwas.kg38_all stock 16
    sbatch --job-name=cjS_gwas_int --partition=icelake-himem --array=0-49 $A gwas.interval stock 50
    # whole chromosomes: one job per task, up to the 12 hours a job may run
    sbatch --job-name=cjS_chr_eur --partition=icelake       --time=12:00:00 --array=0-131 --export=ALL,COJO_TIMEOUT=40000 $A chrom.kg38_eur stock 132
    sbatch --job-name=cjS_chr_all --partition=icelake       --cpus-per-task=2 --time=12:00:00 --array=0-87 --export=ALL,COJO_TIMEOUT=40000 $A chrom.kg38_all stock 88
    sbatch --job-name=cjS_chr_int --partition=icelake-himem --cpus-per-task=2 --time=12:00:00 --array=0-43 --export=ALL,COJO_TIMEOUT=40000 $A chrom.interval stock 44
    ;;
noise)
    # how much stock differs from itself: 4,300 jobs under seven conditions
    sub() { sbatch --job-name=cjN_$1 --partition=$3 --cpus-per-task=$4 --array=0-7 --export=ALL,COJO_LABEL=$1 $A noise $2 8 "$5"; }
    sub stock_base stock     icelake-himem 1 ""
    sub stock_rep  stock     icelake-himem 1 ""
    sub stock_t4   stock     icelake-himem 4 "--thread-num 4"
    sub stock_sap  stock     sapphire      2 ""
    sub stock1941  stock1941 icelake-himem 1 ""
    sub oracle340  oracle    icelake-himem 1 ""
    sub oracle337  oracle337 icelake-himem 1 ""
    ;;
bench)
    # speed: both programs in turn on the same node
    sbatch --job-name=cjB_region     --partition=icelake       --export=ALL,COJO_REPEAT=3 $B bench_region region_icelake
    sbatch --job-name=cjB_region_sap --partition=sapphire      --export=ALL,COJO_REPEAT=3 $B bench_region region_sapphire
    sbatch --job-name=cjB_gtex       --partition=icelake       $B bench_gtex gtex_icelake
    sbatch --job-name=cjB_whole      --partition=icelake-himem $B bench_wholepanel wholepanel_icelake
    sbatch --job-name=cjB_chrom      --partition=icelake-himem --array=0-6 $B bench_chrom chrom_icelake threads
    ;;
cojo_fast)
    # cojo_fast on the same job lists. All of it fits into one-hour jobs on one node of 76
    # CPUs, which were submitted one after the other (on CSD3 with --qos=INTR, of which a user
    # may hold one job at a time). Every mode continues where the job before it stopped.
    LISTS="gtex.interval gwas.interval noise gwas.kg38_eur gwas.kg38_all gtex.kg38_all gtex.kg38_eur"
    ONE="--partition=icelake-himem --time=01:00:00 --cpus-per-task=76"
    # one process per job, as GCTA is run (five such jobs were needed)
    sbatch --job-name=cjF_single $ONE $F single $LISTS chrom.interval chrom.kg38_eur chrom.kg38_all
    # the batch mode, then the batch mode on its other code paths
    sbatch --job-name=cjF_batch $ONE $F batch $LISTS
    sbatch --job-name=cjF_port  $ONE --export=ALL,COJO_VARIANTS=portable $F batch $LISTS
    sbatch --job-name=cjF_exh   $ONE --export=ALL,COJO_VARIANTS=exhaustive $F batch $LISTS
    # one thread: the noise list only (two jobs); on one thread the batch mode waits for the file system
    sbatch --job-name=cjF_t1    $ONE --export=ALL,COJO_VARIANTS=threads1 $F batch noise
    ;;
*)
    echo "usage: submit_campaign.sh stock | noise | bench | cojo_fast"; exit 2 ;;
esac
