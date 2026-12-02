#!/bin/bash
# Integrity of the downloaded compressed files (gzip -t: decompresses to nowhere, prints nothing).
# Lists the files that are damaged; delete those and rerun 01_download.sh.
# Usage: 01b_verify_downloads.sh <download dir> [parallel jobs, default 4]
T=$1; J=${2:-4}
find "$T/1000g" "$T/gtex" "$T/gwas" -maxdepth 1 -name '*.gz' | sort > "$T/verify_list.txt"
xargs -P "$J" -n 1 sh -c 'gzip -t "$0" 2>/dev/null || echo "DAMAGED $0"' < "$T/verify_list.txt" > "$T/verify_result.txt"
echo "$(wc -l < "$T/verify_list.txt") files checked, $(grep -c DAMAGED "$T/verify_result.txt") damaged"
sed 's|.*/||' "$T/verify_result.txt"
