#!/bin/bash
# 1000 Genomes 30x (GRCh38) -> standard PLINK1 binary filesets, one for the EUR samples and one
# for all 3,202 samples. Biallelic SNPs and indels (alleles up to 50 bp), ids chr:pos:ref:alt,
# minor allele frequency >= 0.5 % among the founders of the set. Parents are recorded, so
# the founders can be told apart (GCTA and cojo_fast use every sample of the fileset).
#
# Usage: 01c_build_1000g_panel.sh <dir with the downloads> <threads> [chr <N> | merge]
#   no third argument: everything, one chromosome after the other, then the merge
#   chr <N>:           only chromosome N (so the chromosomes can run as separate jobs)
#   merge:             only the final merge, once all 22 chromosomes are done
# Needs plink2 (or PLINK2=/path/to/plink2).
set -euo pipefail
T=$1; TH=${2:-4}; MODE=${3:-all}; ONE=${4:-}
P=${PLINK2:-plink2}
cd "$T/1000g"
mkdir -p chr
# sample tables: parents and the EUR sample list (written once, so that chromosome jobs
# running side by side never read a half-written file)
if [ ! -s chr/eur.txt ]; then
  awk 'NR > 1 {print $2 "\t" $3 "\t" $4}' samples_population.txt > chr/parents.txt
  awk 'NR > 1 && $7 == "EUR" {print $2}' samples_population.txt > chr/eur.tmp && mv chr/eur.tmp chr/eur.txt
fi

one_chr () {
  local c=$1 set keep
  for set in eur all; do
    [ -f chr/${set}_chr$c.done ] && continue      # already built in an earlier run
    keep=""; [ $set = eur ] && keep="--keep chr/eur.txt"
    $P --vcf 1kGP_high_coverage_Illumina.chr$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz $keep \
       --update-parents chr/parents.txt \
       --max-alleles 2 --set-all-var-ids 'chr@:#:$r:$a' --new-id-max-allele-len 50 missing \
       --make-pgen --out chr/tmp_${set}_chr$c --threads $TH > /dev/null
    # drop structural variants (symbolic alleles such as <DEL>) and alleles longer than 50 bp
    $P --pfile chr/tmp_${set}_chr$c --write-snplist allow-dups --out chr/tmp_${set}_chr$c > /dev/null
    awk '$1 == "." || index($1, "<") > 0' chr/tmp_${set}_chr$c.snplist | sort -u > chr/drop_${set}_chr$c.txt
    $P --pfile chr/tmp_${set}_chr$c --exclude chr/drop_${set}_chr$c.txt --rm-dup exclude-all --maf 0.005 \
       --make-pgen --out chr/${set}_chr$c --threads $TH > /dev/null
    touch chr/${set}_chr$c.done
  done
}

merge_sets () {
  local set c
  for set in eur all; do
    : > chr/merge_$set.txt
    for c in $(seq 1 22); do
      [ -f chr/${set}_chr$c.done ] || { echo "chromosome $c of $set is not built yet"; exit 1; }
      echo chr/${set}_chr$c >> chr/merge_$set.txt
    done
    $P --pmerge-list chr/merge_$set.txt pfile --make-bed --out ../kg38_$set --threads $TH > /dev/null
    echo "kg38_$set: $(grep -E 'variants? (loaded|remaining)|samples' ../kg38_$set.log | tail -3 | tr '\n' ' ')"
  done
  echo PANELS_DONE
}

case $MODE in
  all)   for c in $(seq 1 22); do one_chr $c; done; merge_sets ;;
  chr)   one_chr $ONE ;;
  merge) merge_sets ;;
  *)     echo "unknown mode $MODE"; exit 2 ;;
esac
