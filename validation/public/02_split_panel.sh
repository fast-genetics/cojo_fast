#!/bin/bash
# Split a PLINK1 binary fileset into one fileset per autosome and write, per chromosome, a
# tabix-indexed table of its variants (chromosome, position, allele 1, allele 2, name) that
# the job runner uses to give summary-statistic rows the variant names of the panel.
#
#   02_split_panel.sh <panel prefix> <out dir> <name> [threads]
#
# writes <out dir>/<name>_chr<N>.{bed,bim,fam} and <out dir>/<name>_chr<N>.variants.tsv.gz(.tbi)
# Needs plink2, bgzip and tabix on the PATH. A chromosome that is already done is skipped.
set -euo pipefail
P=$1; OUT=$2; NAME=$3; TH=${4:-4}
mkdir -p "$OUT"
for c in $(seq 1 22); do
    o="$OUT/${NAME}_chr$c"
    if [ ! -f "$o.done" ]; then
        plink2 --bfile "$P" --chr $c --make-bed --out "$o" --threads "$TH" > /dev/null
        awk -v OFS='\t' '{print $1, $4, toupper($5), toupper($6), $2}' "$o.bim" | bgzip -c > "$o.variants.tsv.gz.tmp"
        mv "$o.variants.tsv.gz.tmp" "$o.variants.tsv.gz"
        tabix -f -s 1 -b 2 -e 2 "$o.variants.tsv.gz"
        touch "$o.done"
    fi
    echo "$NAME chr$c: $(grep -c '' "$o.bim") variants"
done
echo "SPLIT_DONE $NAME"
