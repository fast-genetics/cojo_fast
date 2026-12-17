# Using cojo_fast (notes for AI agents and scripts)

`cojo_fast` is one command-line binary. It runs GCTA-COJO (conditional and joint analysis of
GWAS summary statistics) and writes the files GCTA 1.95.4 writes, much faster. Use it when
many loci, traits or genes have to be analysed; for a handful, GCTA itself is fine.

## What of the original is here, and what is not

cojo_fast is not all of GCTA. It covers COJO, the conditional and joint analysis of summary
statistics, as GCTA 1.95.4 runs it.

| Here | As |
|---|---|
| `--cojo-slct`, `--cojo-top-SNPs`, `--cojo-joint`, `--cojo-cond`, with GCTA's options for them (`--cojo-p`, `--cojo-wind`, `--cojo-collinear`, `--diff-freq`, `--extract`, `--chr` and the like) | GCTA's own command line |
| Many runs on one panel, from `.ma` files or from windows of tabix-indexed tables | `batch` |

| Not here | Why |
|---|---|
| `--cojo-sblup` | another method, with a result of its own to validate |
| The rest of GCTA (GREML, the GRM, fastGWA and so on) | other programs under one name |
| `--mbfile`, dosage and BGEN panels | other readers, each with its own cases to build; panels of COJO are almost always PLINK1 filesets |
| `--cojo-backward` | GCTA's backward selection reads matrices of the wrong size after the first removal, so it has no defined result to reproduce |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of GCTA is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## Get it

```bash
curl -L -o cojo_fast https://github.com/fast-genetics/cojo_fast/releases/latest/download/cojo_fast-x86_64-linux
chmod +x cojo_fast && ./cojo_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Other platforms (Linux arm64, macOS on M chips, Windows): no binary is released after
version 2.2.0; build from source with `cargo build --release` (a Rust toolchain is all it
needs) and run `target/release/cojo_fast selftest`. Linux x86-64 is the reference platform;
the others wrote the same bytes on the bundled cases up to version 2.2.0, the last version
run there (later versions are only compile-checked for them). Containers:
`ghcr.io/fast-genetics/cojo_fast:X.Y.Z` (Docker; `apptainer pull docker://...` works too)
and, from version 2.2.1 on, `cojo_fast-X.Y.Z-x86_64.sif` on the release page.

## Pick the mode

| you have | command |
|---|---|
| an existing `gcta64 ... --cojo-...` command | the same command with `cojo_fast` in place of `gcta64` |
| many runs on the same reference panel | `cojo_fast batch --jobs jobs.tsv ...` |
| summary statistics in a tabix-indexed table, many windows or genes | `cojo_fast batch` with `chr`, `start`, `end` columns |
| reproducing GCTA 1.95.4's defined results | add `--exact` (by default three errors of GCTA are corrected, see "The two modes") |

Every command prints its options with `--help`. Nothing is read from stdin, nothing is
interactive, there is no config file. An unknown or unported option stops the program
(exit status 2) instead of being ignored.

## The two modes

By default cojo_fast corrects three errors of GCTA 1.95.4. Use `--exact` to turn off the
corrections and reproduce GCTA's defined results. Both modes recompute the three
conditional columns that GCTA leaves undefined after `--cojo-top-SNPs` or selection with
`--cojo-p` above 0.001. See [what is compared](docs/VALIDATION.md#what-is-compared) for
the log and zero-variance exceptions. Each correction has its own switch that overrides
`--exact`. The log says when a correction changed a result.

| Correction | Improved (default) | As GCTA |
|---|---|---|
| Several conditional p-values underflow to 0 (|z| above about 37.6): which SNP is selected | `--zero-p-ties chisq`: the largest conditional chi-square | `--zero-p-ties first`: the first of them in panel order |
| The last round drops a SNP by the collinearity test: the rows of `.cma.cojo` | `--cma-rows aligned`: each result next to its own SNP | `--cma-rows shifted`: shifted by one row |
| A row whose p is `NA` or `.`, with b, se and N given (since version 2.2.0) | `--missing-p keep`: the row is used (p is not) | `--missing-p skip`: the row is left out |

Every speed-up is in both modes; the improved mode holds corrections only. `--gcta-compat` and
`--cojo-fix-cma` are the older names of `--exact` and `--cma-rows aligned` and still work.
Details and examples: [docs/GCTA_NOTES.md](docs/GCTA_NOTES.md).

## One run, GCTA's interface

```bash
cojo_fast --bfile panel --chr 6 --cojo-file trait.ma --cojo-slct --cojo-p 5e-8 --out out/trait_chr6
```

Inputs

* `--bfile`: PLINK1 binary fileset (the three files `panel.bed`, `panel.bim`, `panel.fam`).
  Chromosome codes must be integers (GCTA stops reading at the first one that is not).
* `--cojo-file`: text file with a header and the columns `SNP A1 A2 freq b se p N`, in this
  order (the header names are not read). **A1 is the effect allele, `freq` the frequency of
  A1, `b` the effect of A1.** `SNP` must equal the variant name in the panel. The `p`
  column is not used (p is recomputed from b and se): a p-value stored as 0 changes nothing.
  A row whose p is `NA` or `.` is kept by default; GCTA skips it, and so does `--exact`
  (`--missing-p skip`). The same holds for `--p-col` of a batch table.

Analyses (one is required)

* `--cojo-slct`: select independent signals. Outputs `.jma.cojo` (selected SNPs with joint
  effects bJ, bJ_se, pJ), `.ldr.cojo` (LD between them), `.cma.cojo` (all other SNPs
  conditional on the selected ones: bC, bC_se, pC).
* `--cojo-top-SNPs N`: select N signals whatever their p-value.
* `--cojo-joint`: joint fit of all SNPs in the input (restrict them with `--extract`).
* `--cojo-cond FILE`: all SNPs conditional on the SNPs listed in FILE. Outputs `.cma.cojo`
  and `.given.cojo`.

Defaults (GCTA's): `--cojo-p 5e-8`, `--cojo-wind 10000` (kb), `--cojo-collinear 0.9`,
`--diff-freq 0.2`, one thread.

Exit status: 0 = finished (also when nothing was selected: then there is no `.jma.cojo`),
1 = stopped with an error GCTA also stops with (the message is GCTA's), 2 = an option that
is not available or a situation where GCTA's own result is undefined.

## Many runs: `batch`

```bash
cojo_fast batch --jobs jobs.tsv --bfile panel --out results/run1 --threads 8 --cojo-slct
```

The panel is read once for all jobs. `jobs.tsv` (tab-separated, header line):

| column | meaning |
|---|---|
| `job_id` | required, unique |
| `ma` | a COJO input file, or leave it out and give |
| `chr`, `start`, `end` | a window (1-based, inclusive) of a tabix-indexed table |
| `sumstats` | the table of this job (default `--sumstats`) |
| `phenotype` | keep only rows with this value in the phenotype column (gene of a QTL table) |
| `options` | GCTA options of this job, added to those on the command line |
| `bfile` | panel of this job (default `--bfile`) |
| `format` | `gwas-ssf` or `eqtl-catalogue` (default `--format`) |

Table formats: `gwas-ssf` = GWAS Catalog columns (`chromosome`, `base_pair_location`,
`effect_allele`, `other_allele`, `beta`, `standard_error`, `effect_allele_frequency`,
`p_value`, `n`); `eqtl-catalogue` = eQTL Catalogue columns, effect allele `alt`, frequency
`ac/an`, sample size `an/2`, phenotype `molecular_trait_id`. Other tables: name the columns
with `--chr-col --pos-col --a1-col --a2-col --beta-col --se-col --p-col --freq-col`
(or `--ac-col` and `--an-col`), `--n-col` or `--n VALUE`, `--phenotype-col`. Rows are matched
to the panel by chromosome, position and the pair of alleles, in either order.

Outputs (`--out PREFIX`)

* `PREFIX.jobs.tsv`: one row per job: `status` (`ok` or `error`), `ma_rows`, `n_matched`,
  `n_selected` (0 = no signal), `seconds`, `message` (GCTA's error message).
* `PREFIX.jma.tsv`: the selected SNPs of all jobs; GCTA's `.jma.cojo` columns after `job_id`.
* `PREFIX.cma.tsv.gz` with `--cma`, `PREFIX.ldr.tsv` with `--ldr`.
* `--stock-files DIR`: GCTA's own files per job (`DIR/<job_id>.jma.cojo`, ...). A file that
  cannot be written makes the job an `error` (the `message` names the file and the cause,
  exit status 1), as for `--write-ma`; a directory that cannot be written stops the batch
  before the first job (exit status 2). Before version 2.2.2 such a failure was ignored.
* `--write-ma DIR`: the COJO input built from a table, to run GCTA on the same input.
* `--resume`: continue an interrupted batch (jobs already in `PREFIX.jobs.tsv` are skipped).
  Each chunk of jobs (16, or 8 per thread above 2 threads) is written as: its rows of
  `jma.tsv`, one complete gzip member of `cma.tsv.gz`, its rows of `ldr.tsv`, and last its rows
  of `jobs.tsv`, each synced. `--resume` cuts every combined file back to the jobs listed in
  `jobs.tsv` (a torn last line, a torn gzip member and the rows of unlisted jobs go), so after
  any stop (SIGTERM, SIGKILL, a scheduler cancel) and a resume the files equal those of an
  uninterrupted run, row for row, and `gzip -t` passes. `PREFIX.state` marks a batch written
  this way. A batch of version 2.2.1 or older that was stopped is refused (exit status 2, a
  message): its `cma.tsv.gz` may be unreadable and jobs listed as done may have rows missing;
  run it again without `--resume`. A finished older batch is accepted (nothing is left to do).

Exit status: 0 = all jobs ran, 1 = some jobs ended with an error (see the `message`
column), 2 = bad arguments, or an output directory that cannot be written, or a batch that
`--resume` cannot continue.

Check after a batch: the `status` counts, and `message` of the rows with `error`. The usual
messages are "none of the SNPs in the GWAS summary data can be found in the genotype data"
(names or alleles do not match the panel) and "there is a collinearity problem of the
given list of SNPs" (`--cojo-joint` or `--cojo-cond` with SNPs in near-perfect LD).

## Things that go wrong

* **Allele and frequency orientation.** `freq` must be the frequency of A1 and `b` its
  effect. GCTA (and cojo_fast) only checks that `freq` is within `--diff-freq` (0.2) of the
  panel's frequency of A1; a file whose frequency refers to the other allele loses the
  SNPs with frequency away from 0.5 to `.freq.badsnps` and keeps the others with wrong
  variance terms. In eQTL Catalogue tables the `maf` column is not allele-specific; use
  `ac/an` (the `eqtl-catalogue` format does).
* **SNP names.** In single-run mode the `SNP` column must equal the panel's variant names
  exactly. In batch table mode names are not needed.
* **No frequency or no N in the summary statistics.** Rows whose frequency is `NA` are left
  out in batch table mode; in a `.ma` file `NA` frequency reads as 0. N must be at least 10.
* **Many signals.** A run that selects hundreds of SNPs (lenient `--cojo-p`, or a reference
  panel that does not fit the GWAS) is what GCTA computes too, and it is slow in both.
* **`.cma.cojo` after `--cojo-top-SNPs` or `--cojo-p` above 0.001**: GCTA's own file is
  unusable there; cojo_fast's holds the conditional results. See README and
  docs/GCTA_NOTES.md before comparing the two.
* **A stopped batch continued by `--resume` with version 2.2.1 or older** gave exit status 0
  and all jobs `ok`, but an unreadable `PREFIX.cma.tsv.gz` (`gzip -t` fails) and, if the stop
  fell inside the write loop, jobs without their rows. Fixed in 2.2.2 (see its release notes).
* **A truncated table.** A tabix-indexed table that ends without bgzip's end-of-file block
  (an interrupted copy) gives `error` for the jobs whose window reaches the cut, never a
  shorter window (since version 2.1.0).
* **A result differs from GCTA in the last digit of a p-value**: GCTA takes `exp()` from
  the C library of the machine it runs on; cojo_fast carries glibc's (2.28 and newer, as on
  the reference platform) and gives the same p-value everywhere. GCTA on macOS, or on a
  Linux with an older glibc, can differ from it in the sixth digit about once in a hundred
  million values.

## The library interface

Since version 2.3.0 the package is also a Rust library (`src/lib.rs`), for tools that run COJO's
steps inside their own flow (pwcoco_fast's default mode does). Depend on it by tag:

```toml
cojo_fast = { git = "https://github.com/fast-genetics/cojo_fast", tag = "v2.3.1" }
```

The interface is what `src/lib.rs` re-exports, and nothing else:

| item | what it does |
|---|---|
| `PanelBase::load_for(bfile, names)` | reads a PLINK 1 fileset, keeping the names, alleles and genotypes of the variants named (every other variant counts but is not kept) |
| `Panel::new(&base, &opts, &mut log)` | the samples and variants a run keeps (`Opts`: `chr`, `maf` and the other filters of one run) |
| `read_and_match(&panel, &opts, ma_text, name, &mut log)` | a summary-statistics file in GCTA's `.ma` format, given as text: allele and frequency checks (`diff_freq`), `maf`, the phenotypic variance and the effective N; gives `Matched` (its `data: Data`, `idx`, the `.badsnps` and `.freq.badsnps` texts) or `MatchError` |
| `Engine::new(&data, Params { wind, p_cutoff, collinear })` | the COJO engine on the matched data |
| `Engine::stepwise_slct(alg, top)` | the stepwise selection (`--cojo-slct`); `SelectOutcome` holds the selected and the remaining variants |
| `Engine::massoc_cond(given, remain)` | the estimates of `remain` conditioned on `given` (`--cojo-cond`), as a `Triple` (b, se, p) |
| `cond_output(bim, &matched, remain, &triple, thresh, prec)` | the rows of a `.cma.cojo` file |
| `Log` | the lines a step writes to the log (`lines`; `quiet` keeps them off standard output) |

The numbers are those of the program with the same options in its default mode. Every other item
of the source is internal and may change in any release, even where it is marked `pub`. The
program (`src/main.rs`) does not use the library: it is built from the same source files as
before, so the library changes nothing it computes or prints. A change to the items above is a
change of the interface: it raises the minor version, and is named in the release notes.

## Do not

* Do not pass VCF, BGEN or PLINK2 filesets; convert with `plink2 --make-bed` first.
* Do not expect `--cojo-sblup`, `--cojo-backward`, `--mbfile` or non-COJO analyses of GCTA.
* Do not give `--out` in a job's `options` column; batch outputs go to the batch's `--out`.

# Improving this repository

## Build and test

```bash
./build.sh                # cargo build --release, copies bin/cojo_fast, runs selftest
cargo test --release      # about three minutes
```

* `tests/golden.rs` runs the bundled cases (`tests/data`, 145 runs listed in
  `tests/expected/manifest.tsv`) with `--exact` and compares the MD5 of every output file with
  what stock GCTA 1.95.4 wrote. It needs no GCTA. Further tests: batch mode, threads, the
  code path without AVX2, the full search, and the switches of the two modes.
* `tests/check_binary.py <command>` does the same comparison for any binary or container.
* `cojo_fast selftest` checks the arithmetic kernels and three bundled runs.
* CI (`.github/workflows/ci.yml`) runs the tests and `selftest` on Linux, once per pull
  request and on main.

## Which file holds what

| File | Holds |
|---|---|
| `src/cojo.rs` | the COJO algorithm of GCTA (`main/joint_meta.cpp`), function for function, and the search shortcuts |
| `src/run.rs` | one run: reading the `.ma` file, the filters, the order of GCTA's steps, the output files and log |
| `src/sparse.rs` | Eigen's sparse LDLT with its ordering, operation for operation |
| `src/kernels.rs` | sums over packed genotypes in the order of Eigen's reductions; AVX2 on x86-64, portable elsewhere |
| `src/fmtg.rs` | printing numbers as C++ streams do |
| `src/panel.rs` | PLINK filesets read as GCTA reads them |
| [fast_core](https://github.com/fast-genetics/fast_core), pinned by tag in `Cargo.toml` | the chi-square tail of DCDFLIB as GCTA calls it, with glibc's `exp` (`fast_dcdflib`, `fast_libm`); tabix-indexed tables and file reads at an offset (`fast_tabix`); each with its own answer key |
| `src/batch.rs` | `cojo_fast batch`: many runs on one panel |
| `src/cli.rs`, `src/main.rs` | options and help texts; `selftest` |
| `src/lib.rs` | the library interface (see "The library interface"): the modules the program uses, mounted again, and the items re-exported |
| `src/prof.rs` | where the time goes: cumulative wall time per phase of a run (loading the panel, reading and parsing the summary statistics, genotypes, frequencies, variances, covariances, factorising and inverting B, the conditional results, formatting the output), summed over threads, printed to stderr at the end of a run when the environment variable `COJO_FAST_PROFILE` is set. It only measures |
| `tests/make_golden.py`, `tests/make_test_data.py`, `tests/make_real_data.sh` | make the bundled cases: GCTA's stored results (needs GCTA 1.95.4), the synthetic data, and three real loci cut from public data |
| `validation/` | `run_public.sh` (the whole public validation, part by part), job lists, the runner and the comparison against stock GCTA; `validation/bench/` the benchmarks; `validation/oracle/` a reference program built from GCTA's source |
| `container/` | `Dockerfile` and `cojo_fast.def` (built from source), `original/` (GCTA 1.95.4) |
| `examples/` | a worked example on the bundled data, and `expected/`, the stored output of GCTA 1.95.4 for the bundled cases it runs |
| `docs/` | `VALIDATION.md`, `BENCHMARKS.md`, `GCTA_NOTES.md` (what was learned about GCTA), `DETAILS.md`, charts in `img/` |
| `docs/releases/` | one file per release, `vX.Y.Z.md`: what changed and any result that changes. A new version in `Cargo.toml` needs its file, or the pull request fails (see "Releasing") |
| `docs/results/` | the stored results that the documents quote: `bench/` (the timings of every benchmark run, and `usage_*.tsv.gz`, CPU time and memory sampled during each run), `check_pieces_21_loci.tsv` and `freq_allele_check.tsv` (the checks in `VALIDATION.md`) |

## Rules for a change

* A change to anything that affects results (the first six rows of the table) comes with the
  validation rerun: the bundled cases, and the comparison with stock GCTA on public data
  ([docs/VALIDATION.md](docs/VALIDATION.md)). `--exact` must keep writing GCTA's files byte for
  byte.
* **Raising the tag of a shared crate** (`fast_core`) is not a change to a code path that affects
  results: a released routine there never changes a bit, and that repository's CI holds it
  to that. It comes with the bundled key (`cargo test --release`), which CI runs on the pull request, and
  with nothing more; the public campaign is for changes to the code of this repository.
  The pull request is opened by the crate's release, and says whether a routine used here
  was rewritten: then see [CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin).
* The order of floating-point operations is part of the result. Do not reorder a sum, replace
  a division by a multiplication, or let the compiler fuse a multiply and an add.
* **The shared library.** A routine of GCTA's surroundings (DCDFLIB, the C library, tabix)
  that is missing is added to fast_core with its answer key, not written here. No code here
  calls the platform's maths library (`f64::exp`, `ln`, `powf` and the like).
* **Adding a correction** (an error of GCTA that the default mode should fix): give it a
  named switch with the improved value as default and GCTA's as the other; make `--exact`
  select GCTA's; write to the log when it changed a result and name it in `not_as_gcta` of the
  batch table; add a test to `tests/golden.rs`; count on the public jobs how often it changes
  a result; describe it in `docs/GCTA_NOTES.md` with GCTA's source line and an example, and
  in the README's folded section. Every error written down in `docs/GCTA_NOTES.md`, corrected
  or not, gets its **Upstream:** line there (report it to GCTA's maintainers or not, and why),
  by the rule of the `port-tool` skill, step 7; no agent files a report on its own.
* **Adding a speed-up** that changes no result: show that the bundled cases and the public
  jobs still give the same files. `COJO_FAST_EXHAUSTIVE=1` turns the search shortcuts off, so
  a shortcut can be checked against the full search.
* **Adding a bundled case:** add it to `tests/make_golden.py` (and its data to
  `tests/make_test_data.py`), run that script with GCTA 1.95.4, for example in the container of
  `container/original/`, and commit the data, the expected files and the manifest row.
  Update the expected case counts in both checkers and their tests. Only synthetic or
  public data.
* **Platforms.** Linux x86-64 is the reference. macOS on Apple silicon, Windows x86-64 and
  Linux arm64 build from source and must pass the same tests (run them there when you can:
  CI does not); no binary is released for them. No code that only
  one architecture can run without a portable path beside it. Check the other targets before
  pushing: `cargo check --release --tests --target aarch64-apple-darwin` (and
  `x86_64-pc-windows-msvc`, `aarch64-unknown-linux-gnu`), after `rustup target add`.
* **CI minutes:** no budget; keep runs short all the same. `ci.yml` runs on Linux only, once per pull
  request and on main. `release.yml` builds and tests the Linux x86-64 binary when a new
  version reaches main. Started by hand (the command is at the top of the file), it builds
  and tests the Linux x86-64 binary and the Apptainer image and publishes nothing. No
  workflow here runs on macOS, Windows or Linux arm64: the code that differs by platform
  (`src/kernels.rs`) has its portable path tested on Linux x86-64, the shared routines are
  tested on all four platforms in fast_core, and `cargo check --target` covers the rest.
  Both files are the templates of the port-tool skill.
* **Releasing.** A release is made by merging a pull request: raise `version` in
  `Cargo.toml` and write `docs/releases/vX.Y.Z.md` (what changed, and any result that
  changes) in it. A new version without its notes fails the pull request. When it is merged,
  `release.yml` builds and tests the Linux x86-64 binary, builds the Apptainer image from
  `container/cojo_fast.def` and runs `selftest` in it, tags the merge commit `vX.Y.Z`,
  publishes the release with the notes, the binary, the image and their checksums, and
  pushes the Docker image `ghcr.io/fast-genetics/cojo_fast`. Nobody makes a tag or an image
  by hand. No binary is released for the other platforms (fast-genetics/skills, issue 26).
  The container of the original is published as its recipe only
  (`container/original/gcta_original.def`, which downloads the authors' executable and
  checks its SHA-256): the executable's archive bundles Intel MKL and the GNU Scientific
  Library, whose licences put conditions on passing the files on, so the image is not put
  into a release unless the maintainers decide so.
* Benchmark results are kept in `docs/results/bench/`: the timings of every run and, as
  `usage_*.tsv.gz`, CPU time and memory sampled during each run (`benchmark.py --usage`).
  A new benchmark run replaces them together with `docs/BENCHMARKS.md` and the charts;
  remove the host name column's content before committing.
* Benchmarks: `validation/benchmark.py` times stock GCTA and cojo_fast on a job list;
  `validation/bench/` holds the job lists and the scripts that turn the timings into
  `docs/BENCHMARKS.md` and the charts.
* Contributions: [CONTRIBUTING.md](CONTRIBUTING.md).

## What must never be written here

This repository is public, with its whole history: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
