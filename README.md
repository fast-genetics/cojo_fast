<h1 align="center">cojo_fast</h1>

<p align="center"><b>Conditional and joint analysis (GCTA-COJO) of summary statistics.<br>GCTA's output files, byte for byte, at about 100× less CPU time.</b></p>

<p align="center">
  <a href="https://github.com/fast-genetics/cojo_fast/releases/latest"><img alt="release" src="https://img.shields.io/github/v/release/fast-genetics/cojo_fast?color=2a78d6"></a>
  <a href="LICENSE"><img alt="license" src="https://img.shields.io/badge/license-GPL--3.0-2a78d6"></a>
  <a href="#install"><img alt="platform" src="https://img.shields.io/badge/platform-Linux%20x86--64-59636e"></a>
  <a href="docs/VALIDATION_REPORT.md"><img alt="validated" src="https://img.shields.io/badge/validated-187%2C314%20runs%20identical-1baf7a"></a>
</p>

| 99× | 0 of 187,314 | 1 file |
|:---:|:---:|:---:|
| less CPU time over the validation | runs differ from GCTA 1.95.4 | no dependencies, Linux x86-64 |

cojo_fast is a rewrite of the COJO module of [GCTA](https://yanglab.westlake.edu.cn/software/gcta/)
in Rust: `--cojo-slct`, `--cojo-top-SNPs`, `--cojo-joint`, `--cojo-cond` and their options. It
does not change the method. It repeats GCTA's arithmetic step for step, so it writes the files
GCTA writes. Replace `gcta64` by `cojo_fast` in your command and nothing else changes.

For a handful of loci, GCTA is fine. This tool is for hundreds of thousands.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/speedup-dark.svg">
  <img alt="Run time of stock GCTA against cojo_fast" src="docs/img/speedup-light.svg" width="760">
</picture>

<sub>Every bar is GCTA-COJO itself against cojo_fast, on one thread of the same node. <b>One 1 Mb locus</b> is one GWAS window with the reference panel of one chromosome. <b>Whole chromosome</b> is <code>--cojo-slct</code> over chromosome 10. <b>Locus with 318 signals</b> is the slowest locus of the validation. <b>All validation runs</b> is the total of the 187,314 runs.</sub>

## Install

```bash
curl -L -o cojo_fast https://github.com/fast-genetics/cojo_fast/releases/latest/download/cojo_fast-x86_64-linux
chmod +x cojo_fast && ./cojo_fast selftest
```

One file, nothing else to install. Linux on Intel or AMD (x86-64), glibc 2.17 or newer. On
other systems (a Mac, ARM) use the container, which runs the same binary:
`apptainer pull docker://ghcr.io/fast-genetics/cojo_fast:latest` or
`docker run --rm ghcr.io/fast-genetics/cojo_fast:latest --help`. From source: `./build.sh` (needs a
Rust toolchain).

## Quick start

```bash
cojo_fast --bfile reference_panel --chr 1 --cojo-file trait.ma --cojo-slct --out result
```

The same command as with GCTA, with the same options, defaults and output files
(`result.jma.cojo`, `.ldr.cojo`, `.cma.cojo`). For many loci or genes in one call, with the
panel read only once, use `cojo_fast batch` (see [AGENTS.md](AGENTS.md)).

## Is it really the same?

| What was compared with GCTA 1.95.4 | How much | Different |
|---|---:|---:|
| All output files, 65 option sets, three reference panels | 187,314 runs | **0** \* |
| Panels with unusual content (missing calls, duplicates, ...) | 396 runs | **0** |
| Every selection step at 17 digits, against a program built from GCTA's source | 3,910 runs | **0** |
| Batch mode, the code path without AVX2, no search shortcuts | 160,277 runs | **0** |

\* In 5,561 runs three columns of `.cma.cojo` differ that GCTA itself leaves undefined (they
change from one GCTA run to the next). Compared with `--gcta-compat`: by default cojo_fast
corrects two errors of GCTA and says so in the log. Details in
[`docs/VALIDATION_REPORT.md`](docs/VALIDATION_REPORT.md) and [`docs/GCTA_NOTES.md`](docs/GCTA_NOTES.md).

The runs on the two 1000 Genomes panels (GTEx v8 from the eQTL Catalogue, twelve GWAS from
the GWAS Catalog) can be repeated by anyone with the scripts in [`validation/`](validation).
Those on the INTERVAL reference panel, which is not public, cannot.

<details>
<summary><b>Commands and options</b></summary>

| Command | Does |
|---|---|
| `cojo_fast <GCTA options>` | one run, GCTA's interface and files |
| `cojo_fast batch --jobs jobs.tsv` | many runs on one panel, from `.ma` files or windows of a tabix-indexed table (`--format gwas-ssf` or `eqtl-catalogue`) |

Available: `--cojo-slct`, `--cojo-top-SNPs`, `--cojo-joint`, `--cojo-cond`, `--cojo-p`,
`--cojo-wind`, `--cojo-collinear`, `--diff-freq`, `--cojo-gc`, `--extract`, `--exclude`,
`--keep`, `--remove`, `--maf`, `--chr`, `--thread-num` and more. Not available, stops with a
message: `--cojo-sblup`, `--cojo-backward`, `--mbfile`, BGEN input. Everything is in
[AGENTS.md](AGENTS.md) and `cojo_fast --help`.

</details>

<details>
<summary><b>How it was validated</b></summary>

187,314 runs on GTEx v8 eQTL regions of 49 tissues, the loci of twelve GWAS and 264 whole
chromosomes, with three reference panels and 65 option sets, were made by stock GCTA 1.95.4
and by cojo_fast. With `--gcta-compat` every output file was byte-identical. In 5,561 runs
three `.cma.cojo` columns differ that GCTA itself leaves undefined. Full report:
[docs/VALIDATION_REPORT.md](docs/VALIDATION_REPORT.md).

</details>

<details>
<summary><b>Where cojo_fast differs from GCTA by default</b></summary>

Two errors of GCTA 1.95.4 are corrected unless you pass `--gcta-compat`, and the log says when
a correction changed the result:

- **Ties at p = 0.** Above |z| of about 37.6 conditional p-values underflow to 0, and GCTA
  then picks the first such SNP in panel order, not the strongest. cojo_fast picks the largest
  conditional chi-square. On real data this changed the selection at 38 GWAS loci.
- **Shifted `.cma.cojo` rows** after a collinearity rejection in the last round. cojo_fast
  prints each result next to its own SNP.

Examples and the responsible lines of GCTA's source: [docs/GCTA_NOTES.md](docs/GCTA_NOTES.md).

</details>

<details>
<summary><b>Time and memory by panel size</b></summary>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/panel_time-dark.svg">
  <img alt="Time of one 1 Mb locus by panel size, stock GCTA against cojo_fast" src="docs/img/panel_time-light.svg" width="760">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/panel_memory-dark.svg">
  <img alt="Memory of one 1 Mb locus by panel size, stock GCTA against cojo_fast" src="docs/img/panel_memory-light.svg" width="760">
</picture>

</details>

<details>
<summary><b>How it is fast without changing the result</b></summary>

* GCTA reads the whole variant file of the panel and steps through the whole genotype file
  for every run; cojo_fast looks up the variants a run names and reads only their
  genotypes. On a panel of 15 million variants and 12,000 samples this alone is the
  difference between minutes and a second.
* GCTA rebuilds a vector of centred genotypes for every variance and covariance; cojo_fast
  sums over the packed genotypes, in the order of GCTA's sums (four running sums, as
  Eigen's SSE2 code keeps them), so the results are bit-identical on any CPU. AVX2 is used
  where available and gives the same bits. Such a sum is a chain of additions that cannot
  be reordered, so four of them are run side by side.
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

* x86-64 Linux. (Nothing in the arithmetic is x86-specific, but only this was tested.)
* Reference panels as PLINK1 binary filesets with integer chromosome codes, as for GCTA.
* p-values use `exp()` of the system's C library, as GCTA's do. Two machines with different
  C libraries can differ in the last printed digit of a p-value, for GCTA and for
  cojo_fast alike; on the same machine the two agree.
* Memory: the genotypes of the variants of a run, 2 bits per sample and variant, plus one
  number per selected SNP and variant in its window.

</details>

## Upstream and licence

| | |
|---|---|
| Original | The COJO module of [GCTA](https://yanglab.westlake.edu.cn/software/gcta/) 1.95.4, by Jian Yang and colleagues |
| Licence of the original | GPL-3.0 |
| What was ported | `src/cojo.rs`, `src/run.rs` and `src/stat.rs` are ports of GCTA's source |
| Other code followed | Eigen 3.4.0 (MPL 2.0): parts of the sparse LDLT in `src/sparse.rs`, whose ordering routine is a port of CSparse's `cs_amd` (Timothy Davis, LGPL 2.1 or later). DCDFLIB (public domain): `src/stat.rs` |
| Licence of cojo_fast | GPL-3.0-or-later |

The method is COJO by Jian Yang and colleagues; please cite their papers, not this
repository:

* Yang J, Ferreira T, Morris AP, Medland SE, et al. (2012). Conditional and joint
  multiple-SNP analysis of GWAS summary statistics identifies additional variants
  influencing complex traits. *Nature Genetics* 44:369-375.
* Yang J, Lee SH, Goddard ME, Visscher PM (2011). GCTA: a tool for genome-wide complex
  trait analysis. *American Journal of Human Genetics* 88:76-82.

## More

- [AGENTS.md](AGENTS.md): every command and option, compact, for people, scripts and AI agents
- [docs/VALIDATION_REPORT.md](docs/VALIDATION_REPORT.md): what was tested and the results; [docs/VALIDATION.md](docs/VALIDATION.md): how to repeat it
- [docs/GCTA_NOTES.md](docs/GCTA_NOTES.md): what was learned about GCTA-COJO while porting it
- [docs/DETAILS.md](docs/DETAILS.md): all timings, both ways of calling it, what "the same numbers" means exactly, and every difference from GCTA with its counts
- Agent skill: [fast-genetics/skills](https://github.com/fast-genetics/skills)
- [Contributing](https://github.com/fast-genetics/.github/blob/main/CONTRIBUTING.md), and how to report a result that differs from the original

Written by Claude (Anthropic's AI model) under the direction of nickhir.
