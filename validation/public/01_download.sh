#!/bin/bash
# Download the public inputs of the reproducible validation.
#   1000 Genomes, 30x high-coverage phased panel on GRCh38 (3,202 samples), EBI
#   GTEx v8 gene-expression eQTL summary statistics, all 49 tissues, eQTL Catalogue (GRCh38)
#   the SuSiE credible sets the eQTL Catalogue publishes for them (used only to pick genes)
#   four GWAS from the GWAS Catalog, harmonised to GRCh38 and tabix-indexed:
#     coronary artery disease (Aragam 2022, GCST90132314) and LDL, triglycerides and total
#     cholesterol (Graham 2021, GCST90239658, GCST90239664, GCST90239676)
# About 200 GB in total. Usage: 01_download.sh <target dir> [parallel downloads, default 4]
set -euo pipefail
T=$1; J=${2:-4}
mkdir -p "$T/1000g" "$T/gtex" "$T/gwas"
# the ftp:// protocol is several times faster than https:// on this host
KG=ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
EQ=http://ftp.ebi.ac.uk/pub/databases/spot/eQTL
{
  for c in $(seq 1 22); do
    f=1kGP_high_coverage_Illumina.chr$c.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
    echo "$KG/working/20220422_3202_phased_SNV_INDEL_SV/$f $T/1000g/$f"
  done
  echo "$KG/20130606_g1k_3202_samples_ped_population.txt $T/1000g/samples_population.txt"
  curl -sL https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/tabix/tabix_ftp_paths.tsv -o "$T/gtex/tabix_ftp_paths.tsv"
  awk -F'\t' '$3 == "GTEx" && $9 == "ge" {print $2, $4}' "$T/gtex/tabix_ftp_paths.tsv" > "$T/gtex/datasets.txt"
  while read -r id tissue; do
    echo "$EQ/sumstats/QTS000015/$id/$id.all.tsv.gz $T/gtex/$id.all.tsv.gz"
    echo "$EQ/sumstats/QTS000015/$id/$id.all.tsv.gz.tbi $T/gtex/$id.all.tsv.gz.tbi"
    echo "$EQ/susie/QTS000015/$id/$id.credible_sets.tsv.gz $T/gtex/$id.credible_sets.tsv.gz"
  done < "$T/gtex/datasets.txt"
  GW=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
  for g in GCST90132001-GCST90133000/GCST90132314 GCST90239001-GCST90240000/GCST90239658 GCST90239001-GCST90240000/GCST90239664 GCST90239001-GCST90240000/GCST90239676; do
    id=${g#*/}
    echo "$GW/$g/harmonised/$id.h.tsv.gz $T/gwas/$id.h.tsv.gz"
    echo "$GW/$g/harmonised/$id.h.tsv.gz.tbi $T/gwas/$id.h.tsv.gz.tbi"
  done
} > "$T/download_list.txt"
# One file: skip it if it already has the size the server reports, else resume it.
fetch () {
  local url=$1 out=$2 want have
  want=$(curl -sIL --max-time 60 "$url" | tr -d '\r' | awk 'tolower($1) == "content-length:" {n = $2} END {print n}')
  have=$(stat -c %s "$out" 2>/dev/null || echo 0)
  if [ -n "$want" ] && [ "$want" = "$have" ]; then return 0; fi
  if [ -n "$want" ] && [ "$have" -gt "$want" ]; then echo "TOO LARGE (delete and rerun): $out"; return 1; fi
  curl -sSL --retry 5 -C - -o "$out" "$url" || { echo "FAILED $url"; return 1; }
}
export -f fetch
# servers refuse connections now and then: up to five passes over whatever is still incomplete
for pass in 1 2 3 4 5; do
  xargs -P "$J" -n 2 bash -c 'fetch "$0" "$1"' < "$T/download_list.txt" > "$T/download_pass$pass.log" 2>&1 || true
  if ! grep -q -E "FAILED|TOO LARGE" "$T/download_pass$pass.log"; then break; fi
  sleep 60
done
if grep -q -E "FAILED|TOO LARGE" "$T/download_pass$pass.log"; then echo "INCOMPLETE, see $T/download_pass$pass.log"; exit 1; fi
echo "downloads complete: $(ls "$T/1000g" | wc -l) files in 1000g, $(ls "$T/gtex" | wc -l) in gtex, $(ls "$T/gwas" | wc -l) in gwas"
