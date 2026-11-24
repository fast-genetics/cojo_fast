#!/bin/bash
# The corrected .cma.cojo (cojo_fast --gcta-compat --cojo-fix-cma, i.e. the default mode without
# the tie rule at p = 0, and what cojo_fast writes where GCTA's
# own file is undefined) against the reference program built with the two fixes
# (validation/oracle/build.sh ... fixed), at 17 significant digits, on the selection cases
# of the bundled tests.
#
#   check_fix_cma.sh <cojo_fast> <fixed cojo_oracle> <scratch dir>
#
# Cases whose options the reference program's small driver does not know are skipped, and so
# are cases that GCTA's option front end stops (the reference program has no front end; that
# cojo_fast stops there as GCTA does is what the bundled tests check).
set -uo pipefail
C=$1; O=$2; T=$3
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$T"
cd "$HERE/../tests/data"
n=0; same=0; skipped=0; front=0; bad=""
while IFS=$'\t' read -r case panel ma opts stock_exit rest; do
    [ "$case" = case ] && continue
    case "$opts" in *--cojo-slct*|*--cojo-top-SNPs*|*--cojo-forward*|*--cojo-stepwise*) ;; *) continue ;; esac
    case "$opts" in *-snp*|*-region-*|*--autosome*) skipped=$((skipped + 1)); continue ;; esac
    for e in jma.cojo ldr.cojo cma.cojo; do
        [ -f "$T/o.$e" ] && mv -f "$T/o.$e" "$T/o.prev.$e"
        [ -f "$T/c.$e" ] && mv -f "$T/c.$e" "$T/c.prev.$e"
    done
    "$O" --bfile "$panel" --cojo-file "$ma.ma" --out "$T/o" --precision 17 $opts > /dev/null 2>&1; eo=$?
    "$C" --bfile "$panel" --cojo-file "$ma.ma" --out "$T/c" --precision 17 --gcta-compat --cojo-fix-cma --quiet $opts > /dev/null 2>&1; ec=$?
    if [ "$stock_exit" != 0 ] && [ $ec != 0 ] && [ $eo = 0 ]; then front=$((front + 1)); continue; fi
    n=$((n + 1)); ok=1
    [ $((eo == 0)) -eq $((ec == 0)) ] || ok=0
    for e in jma.cojo ldr.cojo cma.cojo; do
        if [ -f "$T/o.$e" ] || [ -f "$T/c.$e" ]; then cmp -s "$T/o.$e" "$T/c.$e" || ok=0; fi
    done
    if [ $ok = 1 ]; then same=$((same + 1)); else bad="$bad $case"; fi
done < ../expected/manifest.tsv
echo "$n selection cases compared ($skipped skipped, $front stopped by GCTA's option front end): identical at 17 digits in $same; different:${bad:- none}"
[ "$n" -eq "$same" ]
