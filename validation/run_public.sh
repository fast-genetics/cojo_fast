#!/bin/bash
# The public validation and the benchmarks of docs/VALIDATION.md and docs/BENCHMARKS.md, from
# the job lists to the tables. It is the record of what was run; on four cores it takes about
# a day, nearly all of it GCTA. Every step skips what is already done.
#
#   run_public.sh <data dir> <gcta64> <cojo_fast> <result dir> <scratch dir>
#
# <data dir> holds what validation/public/ makes: the per-chromosome panels
# kg38_eur_chr<N>.* and kg38_all_chr<N>.* with their variants tables, gtex/ (eQTL Catalogue
# tables and datasets.txt) and gwas/ (prepared GWAS tables). Needs python3, tabix, bgzip,
# plink2 and Rscript on the PATH. Run the parts by hand, or all: PARTS="lists stock fast ..."
set -uo pipefail
D=$1; G=$2; C=$3; R=$4; T=$5
V=$(cd "$(dirname "$0")" && pwd); J=$R/jobs
PARTS=${PARTS:-"lists stock fast modes paths batch edge compare bench tables"}
mkdir -p "$J" "$R/valid" "$R/bench" "$R/batch" "$R/compare" "$T"
run () {   # tool label, job list name, binary, extra options
  python3 "$V/run_jobs.py" --jobs "$J/valid_$2.tsv" --tool "$1" --bin "$3" --panels "$D" --out "$R/valid/$2" --tmp "$T/$1_$2" --timeout 7200 --extra="$4"; }
bench () {   # part, repeats
  python3 "$V/benchmark.py" --jobs "$J/bench_$1.tsv" --panels "$D" --out "$R/bench/$1.tsv" --tmp "$T/bench_$1" \
      --tool "stock=$G" --tool "cojo_fast=$C,--exact" --tool "cojo_fast_default=$C" --repeat "$2" --timeout 28800; }
for part in $PARTS; do echo "=== $part"; case $part in
lists)
  for p in kg38_eur kg38_all; do python3 "$V/make_jobs.py" samples "$D" $p; done
  python3 "$V/make_jobs.py" gtex "$D/gtex" 300 "$J/gtex"
  python3 "$V/make_jobs.py" gwas "$D/gwas" "$J/gwas"
  python3 "$V/sample_jobs.py" 4000 "$J/valid_eur.tsv" "$J/gwas.kg38_eur.tsv" "$J/gtex.kg38_eur.tsv" \
      -- 600 "$J/valid_all.tsv" "$J/gwas.kg38_all.tsv" "$J/gtex.kg38_all.tsv"
  # benchmarks: the strongest LDL variant on chromosome 22, and the 3,202 people two and four times
  lead=$(tabix "$D/gwas/GCST90239658.tsv.gz" 22 | awk '$6 > 0 {z = $5 / $6; if (z < 0) z = -z; if (z > m) {m = z; p = $2}} END {print p}')
  for k in 2 4; do o=$D/kg38_all_x${k}_chr22; [ -s "$o.bed" ] && continue; : > "$T/merge.txt"
    for i in $(seq 2 $k); do awk -v i=$i '{print $1 "_c" i, $2 "_c" i, 0, 0, $5, $6}' "$D/kg38_all_chr22.fam" > "$T/copy$i.fam"
      cp "$D/kg38_all_chr22.bed" "$T/copy$i.bed"; cp "$D/kg38_all_chr22.bim" "$T/copy$i.bim"; echo "$T/copy$i" >> "$T/merge.txt"; done
    plink2 --bfile "$D/kg38_all_chr22" --pmerge-list "$T/merge.txt" bfile --make-bed --out "$o" > "$T/merge.log" 2>&1; done
  CHR22_LEAD=$lead COPIES2=$D/kg38_all_x2_chr22 COPIES4=$D/kg38_all_x4_chr22 python3 "$V/bench/make_bench_jobs.py" "$D/gwas" "$J/gwas.kg38_eur.tsv" "$J"
  ;;
stock) for s in eur all; do run stock $s "$G" ""; done ;;                       # GCTA
fast)  for s in eur all; do run fast_exact $s "$C" "--exact"; done ;;           # the exact mode
modes) for s in eur all; do run fast_default $s "$C" ""                         # each correction alone
         run fast_ties $s "$C" "--exact --zero-p-ties chisq"; run fast_cma $s "$C" "--exact --cma-rows aligned"; done ;;
paths) for s in eur all; do COJO_FAST_EXHAUSTIVE=1 run fast_plain $s "$C" "--exact"   # no shortcuts; no AVX2
         COJO_FAST_PORTABLE=1 run fast_portable $s "$C" "--exact"; done ;;
batch) for s in eur all; do python3 "$V/jobs_to_batch.py" "$J/valid_$s.tsv" "$D" "$R/batch/valid_$s.in.tsv"
         "$C" batch --jobs "$R/batch/valid_$s.in.tsv" --out "$R/batch/valid_$s" --threads 1 --digest --exact > "$R/batch/valid_$s.log" 2>&1; done ;;
edge)  # eleven panels with unusual content from each of six loci, six option sets
  X=$T/edge_panels; mkdir -p "$X"; k=0
  printf "job_id\tpanel\tchr\tstart\tend\ttable\tfmt\tgene\topts\tedge\n" > "$J/valid_edge.tsv"
  for loc in 9:21600000:22600000 6:160000000:161000000 1:108800000:109800000 19:10600000:11600000 6:12400000:13400000 12:110950000:111950000; do
    IFS=: read c s e <<< "$loc"; k=$((k + 1))
    [ -f "$X/cad$k.badchr.bed" ] || python3 "$V/make_edge_panels.py" "$D/kg38_eur_chr$c" $c $s $e "$X/cad$k" $k
    for t in plain miss dup mono unsorted dupid small chrx chr24 alleles badchr; do
      while IFS='|' read name opts; do
        printf "gwas|GCST90132314|edgepanel|%s:%s-%s|%s|%s\t%s\t%s\t%s\t%s\t%s\tgwas\t\t%s\t\n" $c $s $e $t $name "$X/cad$k.$t" $c $s $e "$D/gwas/GCST90132314.tsv.gz" "$opts" >> "$J/valid_edge.tsv"
      done <<'SETS'
slct|--cojo-slct
slct_p1e4|--cojo-slct --cojo-p 1e-4
top5|--cojo-top-SNPs 5
joint_top20|--cojo-joint --extract {TOP20}
cond1|--cojo-cond {COND1}
coll05|--cojo-slct --cojo-p 5e-8 --cojo-collinear 0.5
SETS
    done
  done
  run stock edge "$G" ""; run fast_exact edge "$C" "--exact" ;;
compare)
  # Other parts can run after this one. A later success must not mask a failed comparison.
  compare_jobs () { python3 "$V/compare.py" "$@" || exit 1; }
  for s in eur all edge; do
    compare_jobs --jobs "$J/valid_$s.tsv" --a "$R/valid/$s:stock" --b "$R/valid/$s:fast_exact" --out "$R/compare/${s}_exact"; done
  for s in eur all; do
    for m in plain portable; do compare_jobs --jobs "$J/valid_$s.tsv" --a "$R/valid/$s:stock" --b "$R/valid/$s:fast_$m" --out "$R/compare/${s}_$m"; done
    compare_jobs --jobs "$R/batch/valid_$s.in.tsv" --a "$R/valid/$s:stock" --b-batch "$R/batch/valid_$s.jobs.tsv" --out "$R/compare/${s}_batch"
    for m in default ties cma; do compare_jobs --compare-modes --jobs "$J/valid_$s.tsv" --a "$R/valid/$s:fast_exact" --b "$R/valid/$s:fast_$m" --out "$R/compare/${s}_exact_vs_$m"; done
  done ;;
bench)
  bench window 2; bench signals 2; bench panel 2; bench hard 1; bench regions 1; bench chrom 1
  python3 "$V/jobs_to_batch.py" "$J/bench_regions.tsv" "$D" "$J/batch_regions.tsv"
  for n in 1 10 30 100 300; do head -$((n + 1)) "$J/batch_regions.tsv" > "$T/batch_$n.tsv"
    for mode in exact default; do f=(); [ $mode = exact ] && f=(--exact)
      /usr/bin/time -o "$T/t_batch" -f "%e\t%U\t%S\t%M" "$C" batch --jobs "$T/batch_$n.tsv" --out "$R/bench/batch_${mode}_$n" --threads 1 --digest "${f[@]}" > "$R/bench/batch_${mode}_$n.log" 2>&1
      printf "%s\t%s\t%s\n" $n $mode "$(tail -1 "$T/t_batch")" >> "$R/bench/batch_timings.tsv"; done; done ;;
tables)
  Rscript "$V/bench/summarise_bench.R" "$R" > "$R/bench_tables.md"     # docs/BENCHMARKS.md is BENCHMARKS_head.md plus this
  Rscript "$V/bench/plot_bench.R" "$R" "$V/../docs/img" ;;
esac; done
