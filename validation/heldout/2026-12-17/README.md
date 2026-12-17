# Replay the 17 December 2026 review

This set has already been used. See [the verdict](../../../docs/VALIDATION.md#held-out-review)
and [the pre-run lock](https://github.com/fast-genetics/skills/issues/111#issuecomment-7813506265).
Use a new set for another independent review.

## Rebuild the reference

Use Linux x86-64, Python 3.12.14 with NumPy 2.3.5 and pysam 0.24.1, Bash, curl,
unzip, tar with xz, SHA-256 utilities and Docker with writable bind mounts.
Run from a fresh working directory outside the checkout with `REVIEW` set to the absolute
path of this directory. The commands use the Docker name `cojo-ref` and need space for
GCTA, public data and both sets of outputs. Use Python with assertions enabled.

```bash
sha256sum "$REVIEW/manifest.json"
bash "$REVIEW/prepare.sh"
cd cases
python3 "$REVIEW/compare.py" check
```

The manifest SHA-256 is `5d98fc2422a1ca59421fdb7e2793b2de87e4a159d13c850340e0902e8ea24724`.
The script uses the archive and inner executable of the
[original recipe](../../../container/original/gcta_original.def) on its Debian base in
Docker. The reference CPU was an AMD EPYC 9V74 with the libraries bundled in the AppImage.
Both programs used the C locale, UTC and one thread except for explicit thread options.
Two concurrent single-thread workers took 28 minutes 14 seconds to generate the reference.

The public [five-chromosome panel](https://github.com/fastlmm/bed-reader/tree/8be7d7f9ab17b2a91b5167b096cb2e88f4e83b05/bed_reader/tests/data)
supplies 500 samples and 10,000 markers. The script estimates frequencies from BED
and draws artificial effects. The [simulator](https://github.com/fast-genetics/skills/blob/2591958169ec48389640c8b228c36de8657770cd/plugins/fast-genetics/skills/port-tool/references/simulate.py)
makes 849 samples, 245 variants with LD, missing genotypes and two traits. Both seeds
are 771392. The converter makes the eight columns independently of cojo_fast.
The chained calls use the selected SNPs from the reference. Each batch job has its
own GCTA call, including independent row selection for the inclusive SSF windows.

The manifest records every call and hashes the inputs, scripts, output files, exits
and streams. The reference strips start and finish times, elapsed time and hostname.
Every top-SNP call was run twice, as were four other controls. Only the 49 conditional
files varied. Keep fresh unstable results in `../observed`. The preparation script
restores the first and second samples from `unstable.tar.xz` for the literal replay.
The archive contains only those public and simulated conditional tables. The one-byte
negative control must detect byte 72 of the selection result.

## Compare the two builds

Set `RELEASE` and `CANDIDATE` to the absolute paths of the v2.3.0 Linux release and
the candidate executable. Keep the reference directory unchanged. The local v2.3.1
candidate was built with `cargo build --release --locked` using Rust 1.99.1.
The published build can have a different executable hash.

```bash
python3 "$REVIEW/compare.py" run "$RELEASE" ../first
python3 "$REVIEW/compare.py" run "$CANDIDATE" ../replay ../first
```

[First run](first.json) and [replay](replay.json) give the first differing byte and
line for each file. `data` includes missing or extra files and exit differences.
`streams` compares stdout, stderr and logs separately. `missing` lists GCTA warning
or error text absent from all three. The batch comparison maps job status to exit
and message to stdout. Outer exits and combined table checks are in `batches`.
`vs_exact` and `vs_first` preserve the within-build and between-build differences.
Timing and build banners can vary. The runner records mismatches without stopping.

## Inspect the exceptions

These checks were added after scoring. From the same `cases` directory run

```bash
docker run -d --rm --name cojo-ref --network none \
  -v "$(dirname "$PWD")/squashfs-root:/opt/gcta:ro" -v "$PWD:/cases" -w /cases \
  -e LC_ALL=C -e TZ=UTC -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
  debian:bookworm-slim@sha256:e67eeead736ff7bbe258ef088bff683635c561b1fcfefad0806c1df4ab49ce0e sleep infinity
python3 "$REVIEW/supplement.py" make
docker stop cojo-ref
for build in ../first ../replay; do
  python3 "$REVIEW/supplement.py" "$build/exact"
  python3 "$REVIEW/supplement.py" "$build/default"
done
python3 "$REVIEW/audit.py" ../first ../replay
```

The separate conditional fits use GCTA's own selected SNPs. All 49 exact-mode files
must match these fits. In default mode `dot_t` and `missing_t` use an additional
row and consequently differ from those two exact-mode controls. For the combined
tables, the script maps LD matrices to upper-triangle triples and uses a zero in
the unused missing p field for the default `ma3` control. The audit checks the
changed calls, notices and exits and compares both builds, ignoring only the version
and computational time in messages and the seconds field of job tables.
