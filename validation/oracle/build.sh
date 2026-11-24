#!/bin/bash
# Build the reference program "cojo_oracle" from GCTA's own source.
#
#   build.sh <GCTA source tree> <Eigen source tree> <output dir>
#
# GCTA source: https://github.com/JianYang-Lab/GCTA (the tree of release 1.95.4 was used).
# Eigen: 3.4.0, the version GCTA 1.95.x is built with (3.3.7 for GCTA 1.94.1).
# The compiler flags follow GCTA's release build: -O3 -DNDEBUG, no -march, so SSE2 only and
# no fused multiply-add. OpenMP is left out: it changes no number, only the run time.
#
# What is compiled: main/joint_meta.cpp (all of COJO), the functions of main/data.cpp that
# COJO needs, main/CommFunc.cpp, main/StrFunc.cpp, main/StatFunc.cpp and main/dcdflib.cpp,
# all unchanged except for three text insertions made below:
#   1. every output stream gets precision(_oracle_precision), so the files can be written
#      with 17 significant digits instead of 6;
#   2. with COJO_ORACLE_TRACE set, slct_entry and slct_stay report each step on stderr.
#
# With a fourth argument "fixed", two more changes are made, which turn the program into what
# GCTA evidently means to do with the .cma.cojo file (docs/GCTA_NOTES.md, points 1 and 2); it
# is the reference for cojo_fast --cojo-fix-cma:
#   3. insert_B_and_Z puts back the inverse of B when it rejects a SNP (as it does B itself);
#   4. stepwise_slct computes the conditional results of the remaining SNPs once more at its
#      end, given the SNPs finally selected.
set -euo pipefail
GCTA=$1; EIGEN=$2; OUT=$3; VARIANT=${4:-stock}
HERE=$(cd "$(dirname "$0")" && pwd)
CXX=${CXX:-g++}
mkdir -p "$OUT/gen"
G="$OUT/gen"

python3 "$HERE/extract_functions.py" "$GCTA/main/data.cpp" \
    gcta "~gcta" read_famfile init_keep read_bimfile init_include read_bedfile get_rsnp get_rindi \
    update_bim update_fam update_id_map_kp update_id_map_rm read_snplist extract_snp exclude_snp \
    extract_chr filter_snp_maf filter_snp_max_maf read_indi_list keep_indi remove_indi \
    calcu_mu mu_func makex_eigenVector makex_eigenVector_std > "$G/data_extract.cpp"

python3 - "$GCTA/main/joint_meta.cpp" "$G/joint_meta.cpp" "$VARIANT" <<'EOF'
import sys
src = open(sys.argv[1]).read()
if sys.argv[3] == "fixed":
    f1 = "    eigenSparseMat B_buf(_B), B_N_buf(_B_N);\n"
    f2 = "        _B = B_buf;\n        _B_N = B_N_buf;\n        return false;\n"
    f3 = '    LOGGER << "Finally, " << slct.size() << " associated SNPs are selected." << endl;\n'
    assert src.count(f1) == 1 and src.count(f2) == 1 and src.count(f3) == 1, "joint_meta.cpp is not the expected version"
    src = src.replace(f1, f1 + "    eigenSparseMat B_i_buf(_B_i);\n")
    src = src.replace(f2, "        _B = B_buf;\n        _B_N = B_N_buf;\n        _B_i = B_i_buf;\n        return false;\n")
    src = src.replace(f3, "    if (!slct.empty() && !remain.empty()) massoc_cond(slct, remain, bC, bC_se, pC);\n" + f3)
n1 = src.count("ofstream ofile(filename.c_str());")
src = src.replace("ofstream ofile(filename.c_str());", "ofstream ofile(filename.c_str()); ofile.precision(_oracle_precision);")
a = "        if (insert_B_and_Z(slct, remain[m])) {\n"
b = "        pC_buf.erase(pC_buf.begin() + m);\n        remain.erase(remain.begin() + m);\n"
c = "            _jma_snpnum_backward++;\n"
assert n1 == 4 and src.count(a) == 1 and src.count(b) == 1 and src.count(c) == 1, "joint_meta.cpp is not the expected version"
src = src.replace(a, a + '            if (getenv("COJO_ORACLE_TRACE")) cerr << "ENTER\\t" << _snp_name[_include[remain[m]]] << "\\t" << setprecision(17) << pC_buf[m] << endl;\n')
src = src.replace(b, '        if (getenv("COJO_ORACLE_TRACE")) cerr << "COLLINEAR\\t" << _snp_name[_include[remain[m]]] << "\\t" << setprecision(17) << pC_buf[m] << endl;\n' + b)
src = src.replace(c, c + '            if (getenv("COJO_ORACLE_TRACE")) cerr << "REMOVE\\t" << _snp_name[_include[slct[m]]] << "\\t" << setprecision(17) << pJ[m] << endl;\n')
open(sys.argv[2], "w").write(src)
EOF

FLAGS="-O3 -DNDEBUG -std=c++17 -w -I$HERE -I$GCTA/main -I$EIGEN"
for f in "$G/joint_meta.cpp" "$G/data_extract.cpp" "$GCTA/main/CommFunc.cpp" "$GCTA/main/StrFunc.cpp" \
         "$GCTA/main/StatFunc.cpp" "$GCTA/main/dcdflib.cpp" "$HERE/oracle_main.cpp"; do
    o="$G/$(basename "${f%.cpp}").o"
    $CXX $FLAGS -c "$f" -o "$o" &
done
wait
$CXX -O3 "$G"/*.o -o "$OUT/cojo_oracle"
echo "built $OUT/cojo_oracle"
