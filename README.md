<h1 align="center">cojo_fast</h1>

<p align="center"><b>Conditional and joint analysis (GCTA-COJO) of summary statistics.<br>Exact mode matched GCTA's defined results in public validation.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/cojo_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/cojo_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-59636e"></a>
  <a href="docs/VALIDATION.md"><img alt="4,996 validation runs" src="https://img.shields.io/badge/validation-4%2C996%20runs%20checked-1baf7a"></a>
</p>

| 56× | 4,770 of 4,996 | 1 file |
|:---:|:---:|:---:|
| GCTA CPU time divided by cojo_fast CPU time over 4,600 runs | runs with all result files identical in exact mode | no dependencies, Linux, macOS, Windows |

cojo_fast is a rewrite of the COJO module of [GCTA](https://yanglab.westlake.edu.cn/software/gcta/)
in Rust. It supports `--cojo-slct`, `--cojo-top-SNPs`, `--cojo-joint`, `--cojo-cond` and
their options. Replace `gcta64` with `cojo_fast` and add `--exact` to reproduce GCTA 1.95.4's
defined results. In the other 226 validation runs, only three conditional columns that
GCTA leaves undefined differed. By default cojo_fast applies
[three corrections](#errors-that-are-fixed) that can change results.

For a handful of loci, GCTA is fine: a run takes it seconds to minutes. This tool is for
thousands of loci or genes, and for the loci with hundreds of signals that take GCTA an hour.

It covers COJO, not the rest of GCTA: [what is here and what is not](AGENTS.md#what-of-the-original-is-here-and-what-is-not).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/speedup-dark.svg">
  <img alt="CPU time of GCTA 1.95.4 against cojo_fast: 300 GWAS loci 89 minutes against 82 seconds, the same loci in one batch call 59 seconds, twelve hard cases 13 minutes against 20 seconds" src="docs/img/speedup-light.svg" width="760">
</picture>

<sub>Every pair of bars is GCTA-COJO against cojo_fast in CPU time (user plus system), one thread each, on the same machine and input. <b>One run per locus</b>: 300 loci of four GWAS with the 1000 Genomes panel of 633 Europeans, the same command for both. <b>All loci in one batch call</b>: the same 300 loci given to <code>cojo_fast batch</code>, which reads the summary statistics itself. <b>Hard cases</b>: the MHC, APOE, LPA and APOA5 with two panels, twelve runs. Wall time and memory are in <a href="docs/BENCHMARKS.md">docs/BENCHMARKS.md</a>.</sub>

## Install

```bash
curl -L -o cojo_fast https://github.com/fast-genetics/cojo_fast/releases/latest/download/cojo_fast-x86_64-linux
chmod +x cojo_fast && ./cojo_fast selftest
```

One file, nothing else to install. That is the Linux binary for Intel or AMD processors
(x86-64, glibc 2.17 or newer), the reference platform for the
[exact-mode comparisons](docs/VALIDATION.md#what-is-compared) with GCTA 1.95.4.
On other systems, build from source with a Rust toolchain.

```bash
git clone https://github.com/fast-genetics/cojo_fast && cd cojo_fast
cargo build --release && target/release/cojo_fast selftest
```

| System | Results |
|---|---|
| Linux, arm64 | identical, up to version 2.2.0 (the last version run on this system) |
| macOS, Apple silicon | identical, up to version 2.2.0 (the last version run on this system) |
| Windows, x86-64 | identical, up to version 2.2.0 (the last version run on this system) |

Identical means that the 145 bundled cases gave the same bytes as on the reference platform
when the release workflow of version 2.2.0 ran them there. Later versions are built and
tested on Linux x86-64 only, and no workflow of this repository runs on the other three
systems: for them the code is only compile-checked (`cargo check --target`), which is weaker
than running the tests there ([docs/VALIDATION.md](docs/VALIDATION.md#the-platforms)). What
the results rest on across systems is tested on all four in
[fast_core](https://github.com/fast-genetics/fast_core) before each of its releases.
`selftest` checks the build on your machine and says what it checked.

The releases up to 2.2.0 also hold binaries for Linux arm64, macOS and Windows; later
releases hold none. Containers: `docker run ghcr.io/fast-genetics/cojo_fast:latest` (or
`apptainer pull docker://ghcr.io/fast-genetics/cojo_fast:latest`), and, from version 2.2.1
on, the Apptainer image `cojo_fast-X.Y.Z-x86_64.sif` on the release page.

## Quick start

```bash
cojo_fast --bfile reference_panel --chr 1 --cojo-file trait.ma --cojo-slct --out result
```

This uses GCTA's options and output filenames
(`result.jma.cojo`, `.ldr.cojo`, `.cma.cojo`). A small run with its expected output is in
[`examples/`](examples). For many loci or genes in one call, with the panel read only once,
use `cojo_fast batch` (see [AGENTS.md](AGENTS.md)).

By default cojo_fast runs with the corrections listed under
[Errors of GCTA that are fixed here](#errors-that-are-fixed). Add `--exact` to turn
off those corrections when reproducing an existing analysis.

## Is it really the same?

| What was compared with GCTA 1.95.4 | How much | Different |
|---|---:|---:|
| All output files, 67 option sets, two reference panels, eQTL regions and GWAS loci | 4,600 runs | **0** \* |
| Panels with unusual content (missing calls, duplicates, no variance, ...) | 396 runs | **0** \* |
| Every selection step at 17 digits, against a program built from GCTA's source | 4,348 runs | **0** |
| Batch mode, the code path without AVX2, and no search shortcuts | 12,894 runs | **0** |
| The 145 bundled cases (on each of the four platforms up to version 2.2.0) | 145 runs | **0** |

\* In 226 of these runs three columns of `.cma.cojo` differ that GCTA itself leaves
undefined (they change from one GCTA run to the next); everything else in them is identical.

The comparison is of the exact mode (`--exact`) on Linux x86-64, the reference platform.
The builds for the other three platforms gave the same bytes on the bundled cases (version
2.2.0, the last version run there), which include three real loci of the public validation.
All of it runs on public data
(1000 Genomes 30x, GTEx v8 from the eQTL Catalogue, four GWAS from the GWAS Catalog) and can
be repeated by anyone with the scripts in [`validation/`](validation). Details:
[docs/VALIDATION.md](docs/VALIDATION.md).

<a name="errors-that-are-fixed"></a>
<details>
<summary><b>Errors of GCTA that are fixed here</b></summary>

Three errors of GCTA 1.95.4 are corrected by default. Each has its own switch, and the log
says when a correction changed the result.

- **Ties at p = 0** (`--zero-p-ties chisq`, GCTA's behaviour: `first`). Above |z| of about
  37.6 a conditional p-value underflows to exactly 0. Among several such SNPs GCTA picks the
  first in panel order, not the strongest. cojo_fast picks the largest conditional
  chi-square. Every later round then follows from another SNP, so the selection can differ
  a lot. In the validation this changed the selected SNPs in 8 of 4,446 runs on real data,
  at five lipid loci (LDLR, SORT1, APOB, LPL, APOA5), and in none of the eQTL regions.
- **Shifted `.cma.cojo` rows** (`--cma-rows aligned`, GCTA's behaviour: `shifted`). When the
  last round of the selection drops a SNP by the collinearity test, GCTA prints the
  conditional results one row off from that SNP on. cojo_fast prints each result next to
  its own SNP. This changed the `.cma.cojo` file in 119 of the 4,446 runs on real data; the
  selected SNPs are the same.
- **A row without a p-value** (`--missing-p keep`, GCTA's behaviour: `skip`). GCTA leaves
  out a row whose p is `NA` or `.`, although it never uses the p column: p is recomputed
  from b and se. cojo_fast keeps the row when b, se and N are given. The variant is then a
  candidate, appears in `.cma.cojo`, and counts towards the phenotypic variance. Since
  version 2.2.0. This changed 1 of the 145 bundled runs (the case made for it); it is not
  counted on the public tables of the validation, where such rows are not expected.

There are no other differences: every speed-up is in both modes and changes no byte.
`--exact` turns the three corrections off. Examples on the bundled data and the responsible lines
of GCTA's source: [docs/GCTA_NOTES.md](docs/GCTA_NOTES.md).

</details>

<details>
<summary><b>Commands and options</b></summary>

| Command | Does |
|---|---|
| `cojo_fast <GCTA options>` | one run, GCTA's interface and files |
| `cojo_fast batch --jobs jobs.tsv` | many runs on one panel, from `.ma` files or windows of a tabix-indexed table (`--format gwas-ssf` or `eqtl-catalogue`) |
| `cojo_fast selftest` | three bundled runs against GCTA's stored output, and the arithmetic kernels |

Available: `--cojo-slct`, `--cojo-top-SNPs`, `--cojo-joint`, `--cojo-cond`, `--cojo-p`,
`--cojo-wind`, `--cojo-collinear`, `--diff-freq`, `--cojo-gc`, `--extract`, `--exclude`,
`--keep`, `--remove`, `--maf`, `--chr`, `--thread-num` and more. Not in GCTA: `--exact`,
`--zero-p-ties`, `--cma-rows`, `--precision`, `--quiet`. Not available, stops with a
message: `--cojo-sblup`, `--cojo-backward`, `--mbfile`, BGEN input. Everything is in
[AGENTS.md](AGENTS.md) and `cojo_fast --help`.

</details>

<details>
<summary><b>How it was validated</b></summary>

In the [held-out review](docs/VALIDATION.md#held-out-review), v2.3.0 in exact mode matched
GCTA’s result files and exits on 282 of 331 calls, and all 49 differences were conditional
outputs that changed when GCTA ran twice.

GCTA 1.95.4 and cojo_fast `--exact` were run on the same inputs and every output file was
compared byte by byte: 4,600 runs on 2,838 regions (GTEx v8 eQTL regions of three tissues
and the loci of four GWAS, 139 kb to 4 Mb), with the 1000 Genomes 30x panels of 633
Europeans and of all 3,202 people, 67 option sets, and 25 kinds of damaged or unusual
summary statistics, then 396 runs on eleven kinds of unusual panels. All defined results agreed. Where
GCTA stops with an error (222 runs), cojo_fast stops with the same message. The default
mode was compared with the exact mode on the same runs, per correction.

These runs were made with version 2.0.0. Since version 2.1.0 the p-value, `exp` and the
tabix reader come from the shared library [fast_core](https://github.com/fast-genetics/fast_core);
for that step the 145 bundled runs were compared with GCTA's files again, and versions 2.0.0
and 2.1.0 wrote identical tables for 63 GWAS loci under three option sets
([docs/VALIDATION.md](docs/VALIDATION.md#the-move-to-fast_core)).

Three things are not GCTA's bytes in exact mode, because GCTA's own output is not defined
there or is not a result: the three undefined `.cma.cojo` columns above (cojo_fast writes
the conditional results GCTA means to write), a first SNP without variance in the panel
(GCTA reads memory it never wrote, cojo_fast stops with a message; no run of the validation),
and the wording of the `.log` file.

How to repeat it: [docs/VALIDATION.md](docs/VALIDATION.md).

</details>

<details>
<summary><b>Time and memory as the problem grows</b></summary>

All times are CPU seconds on one thread; wall time, memory and every single run are in
[docs/BENCHMARKS.md](docs/BENCHMARKS.md).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_regions_time-dark.svg">
  <img alt="CPU time against the number of loci, 1 to 300: GCTA 2 seconds to 5,314 seconds, cojo_fast 0.06 to 82 seconds, cojo_fast batch 59 seconds for 300" src="docs/img/bench_regions_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_window_time-dark.svg">
  <img alt="CPU time of one run against the number of variants in the region, 577 to 37,043: GCTA 7 to 551 seconds, cojo_fast 0.14 to 16 seconds" src="docs/img/bench_window_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_signals_time-dark.svg">
  <img alt="CPU time of one run against the number of selected SNPs, 1 to 208: GCTA 7 to 168 seconds, cojo_fast 0.2 to 6.6 seconds" src="docs/img/bench_signals_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_panel_time-dark.svg">
  <img alt="CPU time of one locus against the number of people in the panel, 633 to 12,808: GCTA 1.3 to 26 seconds, cojo_fast 0.05 to 0.13 seconds" src="docs/img/bench_panel_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/bench_panel_memory-dark.svg">
  <img alt="Peak memory of one locus against the number of people in the panel: GCTA 0.17 to 1.2 GB, cojo_fast 0.02 to 0.04 GB" src="docs/img/bench_panel_memory-light.svg" width="760">
</picture>

| Hard case (1000 Genomes, 3,202 people) | SNPs selected | GCTA CPU s | cojo_fast CPU s | GCTA GB | cojo_fast GB |
|---|---:|---:|---:|---:|---:|
| MHC, 9 Mb, LDL cholesterol | 37 | 159 | 3.1 | 1.83 | 0.22 |
| MHC, 9 Mb, triglycerides | 29 | 133 | 2.6 | 1.83 | 0.21 |
| APOE, 2 Mb, LDL cholesterol | 75 | 68 | 1.6 | 0.69 | 0.05 |
| LPA, 2 Mb, coronary artery disease | 27 | 38 | 0.5 | 1.83 | 0.09 |
| 9p21, 10 Mb, coronary artery disease, 633 people, 300 SNPs selected | 300 | 2,386 | 17.3 | 1.18 | 0.30 |
| Chromosome 6, LDL cholesterol, 633 people, 700,000 variants | 127 | 1,515 | 17.0 | 1.43 | 1.00 |

Across benchmarks with one call per analysis, GCTA used about 11 to 197 times as much
CPU time as cojo_fast in exact mode. For repeated benchmarks the ratio uses each program's lowest
CPU time. The savings matter most for hundreds of loci or a single locus with many
signals. One small locus takes GCTA 2 to 10 seconds, so GCTA is fine for a handful.

</details>

<details>
<summary><b>How it is fast without changing the result</b></summary>

* GCTA reads the whole variant file of the panel and steps through the whole genotype file
  for every run; cojo_fast looks up the variants a run names and reads only their
  genotypes.
* GCTA rebuilds a vector of centred genotypes for every variance and covariance; cojo_fast
  sums over the packed genotypes, in the order of GCTA's sums (four running sums, as
  Eigen's SSE2 code keeps them), so the results are bit-identical on any CPU. AVX2 is used
  where available and gives the same bits.
* GCTA recomputes the conditional p-value of every SNP in every round at a cost that grows
  with the square of the number of selected SNPs. cojo_fast ranks the SNPs by a cheap
  estimate and computes GCTA's exact value only for those that can be the minimum; rounds
  whose results GCTA prints are computed in full.
* The matrix inversions (Eigen's sparse LDLT with its minimum-degree ordering) are ported
  line by line. At loci with hundreds of signals GCTA spends most of its time inverting
  the matrix of a candidate set that its collinearity test then rejects. cojo_fast first
  bounds the test's quantities from the inverse of the set selected so far. A candidate
  that fails by a clear margin is rejected without a factorisation. For the others GCTA's
  operations are carried out, starting with the column of the inverse that is expected to
  fail, so a rejection needs one column instead of all.
* In batch mode the panel is read once, jobs run in parallel, and jobs on the same table
  with overlapping windows share one read of it.

</details>

<details>
<summary><b>Limitations</b></summary>

* Reference panels as PLINK1 binary filesets with integer chromosome codes, as for GCTA.
* In scope is the conditional and joint analysis from start to end: reading the panel and
  the summary statistics, the selection (`--cojo-slct`, `--cojo-forward`, `--cojo-top-SNPs`), the joint fit
  (`--cojo-joint`) and the conditional analysis (`--cojo-cond`), with GCTA's options for
  them.
* Out of scope, with the reason: `--cojo-sblup` (another method, with a result of its own
  to validate); the rest of GCTA (GREML, GRM, fastGWA and so on: other programs under one
  name); `--mbfile`, dosage and BGEN panels (other readers, each with its own cases to
  build; panels of COJO are almost always PLINK1 filesets); `--cojo-backward` (GCTA's
  backward selection reads matrices of the wrong size after the first removal, so it has
  no defined result to reproduce). The others can be proposed as additions.
* The comparison with GCTA itself was made on Linux x86-64, where GCTA's released
  executable runs. The other platforms are compared with the Linux results (last run:
  version 2.2.0).
* Memory: the genotypes of the variants of a run, 2 bits per person and variant, plus one
  number per selected SNP and variant in its window. A whole chromosome of 700,000 variants
  with 633 people needs 1 GB.

</details>

## Upstream and licence

| | |
|---|---|
| Original | The COJO module of [GCTA](https://yanglab.westlake.edu.cn/software/gcta/) 1.95.4, by Jian Yang and colleagues |
| Licence of the original | GPL-3.0 (source), MIT notice in the archive of the executable |
| What was ported | `src/cojo.rs`, `src/run.rs` and `src/panel.rs` are ports of GCTA's source (`main/joint_meta.cpp` and what it needs from `main/data.cpp` and `main/StatFunc.cpp`). Nothing was written from the paper alone |
| Other code followed | Eigen 3.4.0 (MPL 2.0): parts of the sparse LDLT in `src/sparse.rs`, whose ordering routine is a port of CSparse's `cs_amd` (Timothy Davis, LGPL 2.1 or later). DCDFLIB (public domain): the chi-square p-value, now in [fast_core](https://github.com/fast-genetics/fast_core). The GNU C Library (LGPL 2.1 or later): the `exp` inside that p-value, which `fast_libm` of fast_core reimplements. Notices in [THIRD_PARTY.md](THIRD_PARTY.md) |
| Licence of cojo_fast | GPL-3.0-or-later |

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents, and how to work on this repository
- As a Rust library (since 2.3.0): a small interface for tools that run COJO's steps in their own flow, such as [pwcoco_fast](https://github.com/fast-genetics/pwcoco_fast); see AGENTS.md, "The library interface"
- [docs/VALIDATION.md](docs/VALIDATION.md): how it was tested, and how to repeat it
- [docs/BENCHMARKS.md](docs/BENCHMARKS.md): every timing, with CPU time, wall time and peak memory
- [docs/GCTA_NOTES.md](docs/GCTA_NOTES.md): what was learned about GCTA-COJO while porting it
- [docs/DETAILS.md](docs/DETAILS.md): both ways of calling it, and what "the same" means exactly
- [CONTRIBUTING.md](CONTRIBUTING.md): how to report a result that differs from the original, and how to contribute

Written by Claude (Anthropic's AI model) under the direction of nickhir.

## How to cite

COJO is the work of Jian Yang and colleagues. Please cite their papers:

* Yang J, Ferreira T, Morris AP, Medland SE, et al. (2012). [Conditional and joint
  multiple-SNP analysis of GWAS summary statistics identifies additional variants
  influencing complex traits](https://doi.org/10.1038/ng.2213). *Nature Genetics* 44:369-375.
* Yang J, Lee SH, Goddard ME, Visscher PM (2011). [GCTA: a tool for genome-wide complex
  trait analysis](https://doi.org/10.1016/j.ajhg.2010.11.011). *American Journal of Human
  Genetics* 88:76-82.

A sentence to copy if you have used cojo_fast:

**With `--exact`:**

> Conditional and joint analysis was performed with GCTA-COJO ([Yang et al., 2012](https://doi.org/10.1038/ng.2213); [Yang et al., 2011](https://doi.org/10.1016/j.ajhg.2010.11.011)) using cojo_fast v2.3.1, a reimplementation of the COJO module of GCTA 1.95.4 that, run with `--exact` as here, reproduces GCTA's defined results.

**Without `--exact` (the default mode):**

> Conditional and joint analysis was performed with GCTA-COJO ([Yang et al., 2012](https://doi.org/10.1038/ng.2213); [Yang et al., 2011](https://doi.org/10.1016/j.ajhg.2010.11.011)) using cojo_fast v2.3.1, a reimplementation of the COJO module of GCTA 1.95.4 that, in the default mode used here, gives GCTA's results apart from three documented corrections: ties between conditional p-values of 0 are broken by the larger chi-square, each conditional result is printed next to its own SNP, and rows without a p-value are kept when b, se and N are given.
