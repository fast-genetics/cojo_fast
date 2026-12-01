#!/bin/bash
# Builds the Apptainer image of a release locally and attaches it to that release.
# Usage: container/build_sif.sh <version, e.g. 2.1.0> [--no-upload]      (from the repository root)
# Needs apptainer (no root) and gh. The image holds the binary of the release, not a new build:
# the binary is downloaded, its checksum is verified, and `selftest` runs inside the image.
set -euo pipefail
V=${1:?version}; REPO=fast-genetics/cojo_fast
mkdir -p dist
gh release download "v$V" -R $REPO -p cojo_fast-x86_64-linux -p cojo_fast-x86_64-linux.sha256 -D dist --clobber
(cd dist && sha256sum -c cojo_fast-x86_64-linux.sha256)
apptainer build --force dist/cojo_fast.sif container/cojo_fast.def
apptainer test dist/cojo_fast.sif
apptainer run dist/cojo_fast.sif --version | grep -q "^cojo_fast $V "
(cd dist && sha256sum cojo_fast.sif > cojo_fast.sif.sha256)
[ "${2:-}" = "--no-upload" ] || gh release upload "v$V" dist/cojo_fast.sif dist/cojo_fast.sif.sha256 -R $REPO --clobber
echo "built dist/cojo_fast.sif for $V"
