#!/bin/bash
# Bundled cases on real, public data: three coronary artery disease loci (GWAS Catalog
# GCST90132314, Aragam et al. 2022) with the 633 Europeans of the 1000 Genomes 30x panel,
# 400 kb each. They are a small sample of the public validation (docs/VALIDATION.md) that
# runs with `cargo test` on every platform.
#
#   tests/make_real_data.sh <panel dir with kg38_eur_chr<N>.*> <prepared GCST90132314.tsv.gz> <scratch dir>
#
# Needs python3, bgzip and tabix. Writes tests/data/kg_<locus>.{bed,bim,fam,ma} and
# kg_<locus>_lead.txt (the variant with the smallest p-value that is in the panel). Then run
# tests/make_golden.py with GCTA 1.95.4.
set -euo pipefail
P=$1; TAB=$2; T=$3
HERE=$(cd "$(dirname "$0")" && pwd); V=$HERE/../validation; D=$HERE/data
mkdir -p "$T"
for loc in 9p21:9:21850000:22250000 sort1:1:109070000:109470000 ldlr:19:10900000:11300000; do
  IFS=: read name c s e <<< "$loc"
  python3 "$V/make_edge_panels.py" "$P/kg38_eur_chr$c" $c $s $e "$T/$name" 1 > /dev/null
  for x in bed bim fam; do cp "$T/$name.plain.$x" "$D/kg_$name.$x"; done
  python3 "$V/make_ma.py" "$T/$name.plain.variants.tsv.gz" "$TAB" gwas $c $s $e - "$D/kg_$name.ma"
  awk 'NR==FNR {ok[$2] = 1; next} FNR > 1 && ($1 in ok) && $7 + 0 > 0 && (best == "" || $7 + 0 < p) {p = $7 + 0; best = $1} END {print best}' "$D/kg_$name.bim" "$D/kg_$name.ma" > "$D/kg_${name}_lead.txt"
  echo "$name: $(wc -l < "$D/kg_$name.bim") variants, $(($(wc -l < "$D/kg_$name.ma") - 1)) rows, lead $(cat "$D/kg_${name}_lead.txt")"
done
