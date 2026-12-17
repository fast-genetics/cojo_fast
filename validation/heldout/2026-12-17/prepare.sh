#!/usr/bin/env bash
# Run from a fresh directory. GCTA is separate from the test data.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_ALL=C TZ=UTC
test ! -e cases
mkdir cases
curl -fsSL https://yanglab.westlake.edu.cn/software/gcta/bin/gcta-1.95.4-linux-x86_64.zip -o gcta.zip
echo '336f7cf98a3b588d52ba6ae670a54341e7005645242f0531e97a3deff02eec33  gcta.zip' | sha256sum -c -
unzip -q gcta.zip
chmod +x gcta-1.95.4-linux-x86_64/gcta64
./gcta-1.95.4-linux-x86_64/gcta64 --appimage-extract >/dev/null
echo '3afdb747ef3559471e8f65ca0d362bd3b235ae4bf7d2bb94b4eff96819e838f3  squashfs-root/usr/bin/gcta64' | sha256sum -c -
for ext in bed bim fam; do
    curl -fsSL "https://raw.githubusercontent.com/fastlmm/bed-reader/8be7d7f9ab17b2a91b5167b096cb2e88f4e83b05/bed_reader/tests/data/toydata.5chrom.$ext" -o "cases/toy.$ext"
done
python3 "$here/simulate.py" --n 849 --m 245 --ld 0.89 --founders 122 --missing 0.018 --spacing 4070 --traits 2 --h2 0.35 --causal 6 --seed 771392 --out cases/sim
docker run -d --rm --name cojo-ref --network none -v "$PWD/squashfs-root:/opt/gcta:ro" \
    -v "$PWD/cases:/cases" -w /cases -e LC_ALL -e TZ -e OMP_NUM_THREADS -e MKL_NUM_THREADS \
    debian:bookworm-slim@sha256:e67eeead736ff7bbe258ef088bff683635c561b1fcfefad0806c1df4ab49ce0e sleep infinity
trap 'docker stop cojo-ref' EXIT
cd cases
python3 "$here/generate.py"
python3 "$here/reference.py"
# Keep any fresh unstable answers for inspection before restoring the two frozen samples.
if test -f "$here/unstable.tar.xz"; then
    mkdir ../observed
    for f in repeats/*; do
        cp "out/${f#repeats/}" ../observed/
    done
    mv repeats ../observed/
    tar -xJf "$here/unstable.tar.xz"
    python3 "$here/compare.py" check
fi

