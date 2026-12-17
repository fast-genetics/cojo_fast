# How cojo_fast was validated, and how to repeat it

The public campaign compared cojo_fast in exact mode with GCTA 1.95.4 on the
same inputs. The [comparison rules](#what-is-compared) describe the exceptions for
undefined results and logs. Timings are in [BENCHMARKS.md](BENCHMARKS.md).

## Held-out review

On 17 December 2026, camwolford directed an independent review of the
[v2.3.0 Linux release](https://github.com/fast-genetics/cojo_fast/releases/tag/v2.3.0)
(`6c5c951`). Claude Fable 5.2 in Claude Code wrote the original port.
GPT-6 in Codex made this set before reading the implementation or tests,
[posted its hash](https://github.com/fast-genetics/skills/issues/111#issuecomment-7813506265)
and [recorded the first verdict](https://github.com/fast-genetics/skills/issues/111#issuecomment-7813772658).
Separate Codex agents fixed the checks and documentation.

There were 331 reference calls, 319 individual analyses and 12 batch jobs from
MA files and indexed GWAS windows. They covered 65 stepwise selections, 55 top-SNP
selections, 37 joint fits and 174 conditional fits, including 120 large conditioning
sets. The inputs included reversed alleles and order, chained calls, filters, ties
below floating-point range, missing or damaged rows, duplicates and empty results.
None of the 331 input-and-command pairs was in the 145-case development key.
No BED or MA file matched a bundled file by SHA-256.

| Compared with GCTA 1.95.4 | v2.3.0 first run | v2.3.1 replay |
|---|---:|---:|
| Exact mode, result files and exits | 282/331 | 282/331 |
| Default mode, result files and exits | 275/331 | 275/331 |
| Exact mode, also requiring the warning and error text | 281/331 | 281/331 |
| Default mode, also requiring the warning and error text | 274/331 | 274/331 |
| Also requiring literal stdout, stderr and logs, either mode | 0/331 | 0/331 |

All exit statuses matched. The programs print different banners and progress messages.
In `dup_name` cojo_fast gives the duplicate count and the renaming rule, while GCTA
names the variant it renamed. The files agree.

All 49 exact-mode differences were conditional files from top-SNP calls. Each changed
when GCTA ran twice. Every affected log disclosed the recomputation. In a separate
check, GCTA `--cojo-cond` on its own selected SNPs reproduced all 49 cojo_fast files
byte for byte. The first counts above retain the differences. Default mode changed
nine results relative to exact mode. Seven kept rows with missing p-values and two
broke zero-p ties by chi-square. All nine had notices. Two already differed in exact mode.

The first combined LD check assumed matrix rows. The batch writes upper-triangle
triples. An independent check in that format matched every LD row. The combined joint
and conditional rows also matched with the defined conditional fits and the completed
p column for the default missing-p job.

The review found that incomplete evidence and changed error exits could pass the
validators. Version 2.3.1 checks the full bundled case count, unique names, exact exits
and the requested jobs, including the actual batch subset. The batch-table comparison
now fails on missing or changed jobs. A zero-variance diagnosis requires review.
The README distinguishes defined results from unconditional file identity, and the
benchmark notes explain the separate minima for repeated measurements.

The v2.3.1 replay reproduced the v2.3.0 results, exits and correction notices for
every call in both modes. Only version banners and timings changed. The analysis
source and stored answers are unchanged. Rebuilding the 145-case key with pinned
GCTA reproduced every field except the nine full conditional digests already
marked undefined. The ten defined columns matched in all nine.

The release tests used `cargo test --release --locked`, `cojo_fast selftest` and
`python3 tests/check_binary.py target/release/cojo_fast`. All passed. The two
standalone checker tests and seven public comparison tests also passed. Run them
with `python3 tests/test_check_binary.py` and `python3 validation/test_compare.py`.
On the six MA batch jobs the two builds gave the same digests. Against GCTA, the
revised comparator reported five identical jobs and one with undefined columns.
The historical 4,996-job campaign was not rerun for these validator changes.

[Inputs, manifests, first differences, executable hashes and replay commands](../validation/heldout/2026-12-17/)
are preserved with the set. The original public campaign below is historical.

## Results

The campaign below was run with version 2.0.0; see [the move to fast_core](#the-move-to-fast_core)
for what was repeated for version 2.1.0.

| What was compared with GCTA 1.95.4 | Runs | Every file identical | Only the undefined `.cma.cojo` columns differ | Different |
|---|---:|---:|---:|---:|
| Panel of 633 Europeans: eQTL regions and GWAS loci, 67 option sets | 4,000 | 3,857 | 143 | **0** |
| Panel of 3,202 people: the same kinds of runs | 600 | 583 | 17 | **0** |
| Panels with unusual content, six loci, six option sets | 396 | 330 | 66 | **0** |
| **All** | **4,996** | **4,770** | **226** | **0** |

Of the 4,600 runs of the first two rows, GCTA ends 222 with an error (a collinear list of
SNPs for `--cojo-cond`, an unreadable line, no SNP left); cojo_fast ends each of them with
the same message. The selected SNPs and their order are the same in every run.

The other ways through cojo_fast, each compared with the same GCTA results:

| Check | Runs | Different |
|---|---:|---:|
| `cojo_fast batch`, on the runs it can read from the tables itself | 3,694 | **0** |
| No search shortcuts (`COJO_FAST_EXHAUSTIVE=1`) | 4,600 | **0** |
| The code path without AVX2 (`COJO_FAST_PORTABLE=1`) | 4,600 | **0** |
| Every selection step and its p-value at 17 digits, against a program built from GCTA's source | 4,348 | **0** |
| The 145 bundled cases (`cargo test`): Linux x86-64; Linux arm64, macOS arm64 and Windows x86-64 up to version 2.2.0, the last version run there ([the platforms](#the-platforms)) | 145 each | **0** |

## What is compared

For every job, both programs get the same reference panel, the same `.ma` file and the same
options, and write `run.jma.cojo`, `run.ldr.cojo`, `run.cma.cojo`, `run.given.cojo`,
`run.badsnps` and `run.freq.badsnps` (those that apply). The runner keeps, per program and
job, the exit status, the first error message and the MD5 of each file
(`validation/run_jobs.py`). Two runs agree if all of these are equal: every number of every
file, as printed, and the same message when GCTA stops with an error. GCTA prints 6
significant digits; agreement beyond that is checked separately (below).

Exact mode is not GCTA's bytes in three places, because GCTA's own output is not defined
there, or is not a result:

1. **Three columns of `.cma.cojo`.** After `--cojo-top-SNPs`, or a selection with `--cojo-p`
   above 0.001, the last three columns of GCTA's `.cma.cojo` hold memory it never filled
   ([GCTA_NOTES.md](GCTA_NOTES.md), point 1). They change from one GCTA run to the next. For
   these runs the first ten columns of that file are compared, and all other files in full.
   cojo_fast writes the conditional results there, in both modes, and says so in the log.
2. **A first SNP without variance.** If the SNP that comes first in the model has one
   genotype in the whole panel, GCTA's result depends on memory it never wrote
   ([GCTA_NOTES.md](GCTA_NOTES.md), point 10). cojo_fast stops with a message. This did not
   occur in any run of the validation; two tests on the bundled data cover it.
3. **The `.log` file** is not reproduced word for word.

## The platforms

Linux x86-64 is the reference platform: GCTA's released executable runs there, and all
comparisons with GCTA above were made there. cojo_fast also builds from source on Linux
arm64, macOS on Apple silicon and Windows x86-64 (no binary is released for them after
version 2.2.0), and these are compared with the reference results. How far that was run
is stated below: on all four platforms up to version 2.2.0, and not since.

| Output | Rule on Linux arm64, macOS arm64 and Windows x86-64 |
|---|---|
| Which SNPs are selected and their order, which SNPs are dropped (`.badsnps`, `.freq.badsnps`), error messages and exit statuses, row order, which values are `NA` | identical |
| Every number of every file (`freq`, `freq_geno`, `b`, `se`, `p`, `n`, `bJ`, `bJ_se`, `pJ`, `LD_r`, `bC`, `bC_se`, `pC`, the LD matrix) | identical |

Nothing in cojo_fast needs a tolerance: the sums over genotypes are in a fixed order (the
AVX2 path and the portable path give the same bits, and both give GCTA's bytes in the tests
on Linux x86-64, see below), and the sparse factorisation is integer bookkeeping plus the
same additions and multiplications everywhere. `exp()` in the p-values is glibc's (2.28 and
newer), carried in fast_core, where GCTA calls the C library of its machine. Two C libraries
can differ in the last bit of `exp()`; in a p-value printed with 6 digits that is visible
about once in a hundred million values, so GCTA on another C library can differ from
cojo_fast there. Fifteen of the 145 bundled cases are a sample of the public validation
(three coronary artery disease loci with the 1000 Genomes panel of 633 Europeans, five option
sets each; `tests/make_real_data.sh`).

What was run on the other three platforms, and what was not:

* **Run on all four platforms, up to version 2.2.0.** The release workflow of version 2.2.0
  ran the 145 bundled cases (`cargo test`) and `selftest` on each of the four platforms, and
  every file had the bytes of the Linux x86-64 result. That is the last run on Linux arm64,
  macOS and Windows: results there are identical for version 2.2.0 and are not shown again
  for later versions.
* **Since then, only compiled.** The releases after 2.2.0 are built and tested on Linux
  x86-64 only, and no workflow of this repository runs on the other three platforms (the
  organisation stopped such runs, fast-genetics/skills, issue 26). For them the code is
  checked with `cargo check --release --tests --target aarch64-apple-darwin` (and
  `x86_64-pc-windows-msvc`, `aarch64-unknown-linux-gnu`), as [AGENTS.md](../AGENTS.md) asks
  before a push. That finds code that does not compile there and runs none of it. It is
  weaker than running the tests there: a build that compiles can still give other bits. A
  contributor runs the check, no workflow does, and no result of it is stored here.
* **What is tested on Linux x86-64 for them.** The code of this repository that differs by
  platform is `src/kernels.rs`: AVX2 sums on x86-64, a portable path elsewhere. The portable
  path is run on Linux x86-64 behind a switch (`COJO_FAST_PORTABLE=1`): by `cargo test` on
  every third of the bundled cases, and on the 4,600 single runs of the validation (table
  above).
* **What is tested on all four platforms.** The routines shared with the other tools
  (the chi-square p-value, glibc's `exp`, the tabix reader), in fast_core before each of its
  releases.
* **On your machine.** `selftest` and `cargo test --release` check a build where it is
  made.

## The original

GCTA 1.95.4 for Linux from <https://yanglab.westlake.edu.cn/software/gcta/>
(`gcta-1.95.4-linux-x86_64.zip`, SHA-256
`336f7cf98a3b588d52ba6ae670a54341e7005645242f0531e97a3deff02eec33`). The download is an
AppImage; where FUSE is not available it is unpacked once (`gcta64 --appimage-extract`) and
`squashfs-root/usr/bin/gcta64` is run, which is the same program.
[`container/original/gcta_original.def`](../container/original/gcta_original.def) builds a
container with exactly this executable.

### GCTA against itself

All 4,600 single runs were made a second time with GCTA, hours later and with other runs
beside them. 4,440 gave every file again, byte for byte. The other 160 differ from the first
time in one file only, the `.cma.cojo`, and they are exactly the 160 runs in which GCTA
leaves the last three columns of that file undefined (point 1 under "What is compared"):
there GCTA does not agree with itself. The first ten columns of those files are the same
both times.

So "numerical noise" between two correct runs of GCTA is zero, and the standard applied to
cojo_fast is the same: identity, not a tolerance.

## The reference program

`validation/oracle/` builds a small program from GCTA's own source (commit `21a0151` of
<https://github.com/JianYang-Lab/GCTA>): `main/joint_meta.cpp` (all of COJO) and the
functions it needs from `main/data.cpp`, compiled unchanged against Eigen 3.4.0 with GCTA's
release flags, behind a driver that follows the order of calls of GCTA's `option()`. It has
two additions: the output files can be written with 17 significant digits instead of 6, and
each step of the selection (SNP entered, SNP dropped by the collinearity test, SNP removed,
with its p-value at 17 digits) is reported. It is what cojo_fast is compared with beyond the
sixth digit.

It was run with 17 digits on all 4,600 jobs of the two panels, and so was
`cojo_fast --exact --precision 17`. The reference program does not have six of the 67 option
sets (`--autosome`, `--exclude-snp`, and `--extract-region-snp`, `--exclude-region-snp`,
`--extract-region-bp`, `--exclude-region-bp`); it stops on those 252 jobs, and they are
left out. In the other 4,348 runs (3,781 with the panel of 633 Europeans, 567 with the
panel of 3,202 people) every file is the same at 17 digits: 4,188 runs in full, and 160
with the exception of the three columns of `.cma.cojo` that GCTA's code leaves undefined
(point 1 under "What is compared"). The report of the selection steps is the same in all
of them; 1,407 runs have steps after the first SNP to report.

## Inputs

Reference panels (PLINK1 binary filesets, one per chromosome, built from the public VCFs by
`validation/public/01_download.sh`, `01c_build_1000g_panel.sh` and `02_split_panel.sh`):

| panel | people | variants | source |
|---|---|---|---|
| kg38_eur | 633 | 13.2 million | 1000 Genomes 30x, GRCh38, European samples; MAF >= 0.5 % |
| kg38_all | 3,202 | 20.5 million | 1000 Genomes 30x, GRCh38, all samples; MAF >= 0.5 % |

GCTA uses all samples of a fileset, related or not.

Summary statistics:

* GTEx v8 gene expression eQTLs of three tissues (subcutaneous adipose, whole blood and
  liver) from the eQTL Catalogue (GRCh38, tabix-indexed). Effect allele
  = `alt`, frequency = `ac / an`, N = `an / 2`.
* Four GWAS from the GWAS Catalog, harmonised files on GRCh38: coronary artery disease
  (GCST90132314, Aragam 2022) and LDL cholesterol, triglycerides and total cholesterol
  (GCST90239658, GCST90239664, GCST90239676, Graham 2021), brought into one layout by
  `validation/public/03_prepare_gwas.py`. No file is lifted over.
  `validation/public/gwas_list.tsv` lists these and eight more that the scripts can prepare.

The `.ma` file of a job is built by `validation/make_ma.py`: rows of the window in file
order, the SNP column set to the name of the panel variant at the same position with the
same pair of alleles. Rows without a panel variant stay in (COJO uses all rows for the
phenotypic variance).

## Jobs

`validation/make_jobs.py` writes the job lists (seeded, so they can be rebuilt exactly):

* `gtex`: genes with a credible set in the eQTL Catalogue, at the published cis window
  (2 Mb) or a narrower window around the lead variant. 696 gene regions.
* `gwas`: the genome-wide significant loci of the four GWAS (|z| > 5.45, leads 500 kb
  apart; 222, 610, 734 and 720 loci), at windows of 200 kb to 4 Mb, and windows without a
  significant variant. 2,142 regions.

Every region is run with the plain selection and with option sets drawn from 67
(`OPTION_SETS` in `make_jobs.py`): p-value thresholds from 5e-8 to 0.05, windows from 100 kb
to 20 Mb, collinearity thresholds from 0.1 to 0.99, frequency thresholds, genomic control,
MAF filters, sample subsets, SNP lists, region filters, `--cojo-top-SNPs`, forward
selection, `--cojo-joint` and `--cojo-cond` on lists of lead SNPs (far apart, or in LD so
that GCTA stops with its collinearity error), and combinations. 154 jobs also get one of 25
edge cases (`EDGES` in `run_jobs.py`): duplicated rows, a conflicting duplicate of the lead
SNP, alleles that do not match, swapped alleles, lower-case alleles, `NA` in any field,
standard errors of 0, frequencies of 0, 1 and `NA`, sample sizes below 10 or varying,
regions of 1, 2, 3, 5 or 10 SNPs, effects scaled so that p underflows to 0, numbers in other
notations, extra columns, Windows line ends, a missing final line end, empty lines, a short
header, space-separated fields.

Panels with unusual content (`validation/make_edge_panels.py`): missing genotypes (2 %, 30 %
in some variants, all but one sample in a few), duplicated variants, variants without
variance, variants in a shuffled order, duplicated names, 40 samples, chromosome X with
sexes, chromosome 24, lower-case and identical alleles, a non-numeric chromosome code. These
ten and the unchanged panel were cut from each of six coronary artery disease loci (9p21,
LPA, SORT1, LDLR, PHACTR1, SH2B3; 1 Mb, 633 Europeans) and run with six option sets each
(396 jobs).

The bundled test data (`tests/data`, 145 cases) is synthetic, apart from the three real loci
named above. It also holds a panel in which every tenth variant is followed by a copy with
its two alleles the other way round (`panel_flip`). The two are the same variant, but their
numbers are computed along different branches and differ in the last bits, so the selection
has to pick between conditional p-values that are almost, not exactly, tied.

## The two modes compared

The default mode differs from the exact mode by three corrections
([GCTA_NOTES.md](GCTA_NOTES.md), points 2, 5 and 11). The third, `--missing-p keep`, was
added in version 2.2.0, after the runs counted here, and is not counted on them; what was
done for it is in the last paragraph of this section. The first two were each switched on alone, on top of
`--exact`, and compared with the exact mode on all 4,600 runs. 4,446 of the runs are on real
summary statistics and 154 on the edge cases made on purpose (one of which, `huge_z`, scales
the effects until p underflows).

| Runs whose output differs from exact mode | real data, 4,446 runs | made-up cases, 154 runs |
|---|---:|---:|
| `--zero-p-ties chisq`: other SNPs selected | 8 | 7 |
| `--cma-rows aligned`: other rows in `.cma.cojo`, same selection | 119 | 8 |
| Both (the default mode before `--missing-p keep`) | 120 | 9 |

* **Ties at p = 0** need a conditional |z| above 37.6, so they occur only at very strong
  signals. On real data they changed the selection in 8 runs, at five loci of the two lipid
  GWAS: LDLR, SORT1 and APOB (LDL cholesterol), LPL and APOA5 (triglycerides). No eQTL
  region is affected. Which answer is right: among SNPs whose p-value is exactly 0, the one
  with the largest chi-square is the strongest, and it is what GCTA's own first step takes;
  panel order carries no information. Once one selection differs the later rounds follow
  another path, so many of the selected SNPs can differ in such a run.
* **Aligned `.cma.cojo` rows** change only that file, and only its last three columns.
  `.jma.cojo` and `.ldr.cojo` are GCTA's. Which answer is right: a recomputation in R from
  the formulas agrees with the aligned rows and not with GCTA's (below).
* Every run whose result a correction changed says so in its log, and in the column
  `not_as_gcta` of the batch mode.

**`--missing-p keep` (version 2.2.0).** A row whose p is `NA` or `.` is kept
([GCTA_NOTES.md](GCTA_NOTES.md), point 11). The public campaign was not rerun for it, by
decision of the maintainer: its tables are not expected to hold a row with an effect and
without a p-value, and the reading of every other row is unchanged. What was checked instead:

* With `--exact` the 145 bundled runs are GCTA's files byte for byte, as before. The
  correction changes one of them, `ma_na_mix`: 7 more rows read, the same six SNPs selected,
  7 more rows in `.cma.cojo`, the estimates moved in the sixth digit with the phenotypic
  variance.
* `validation/check_missing_p.py` makes damaged variants of the bundled summary statistics
  (fields `NA`, `.`, missing, 0 or extra, short and empty lines, no final line break) and
  compares version 2.1.0 with this one on the exit status and every output file. On 1,200
  files (600 with every kind of damage, of which 502 end in GCTA's error, and 600 without
  short and empty lines, of which 384 end with results) there was no difference in three
  comparisons: the exact mode of the two versions; `--missing-p skip` against the default of
  2.1.0; and the default against a run, of either version, on the same file with a number
  written into the missing p fields. Rows were kept in 277 of the 1,200 files and an output
  file changed in 239.

## The corrected `.cma.cojo`

The aligned `.cma.cojo` rows and the conditional results cojo_fast writes where GCTA's are
undefined have no file of GCTA to compare with. Their reference is the reference program
built with two changes to GCTA's source (`validation/oracle/build.sh ... fixed`): the
inverse of B is put back when a SNP is rejected, and the conditional results are computed
once more at the end of the selection. `validation/check_fix_cma.sh` compares the two at 17
digits on the selection cases of the bundled tests.

## The pieces, separately

For 21 GWAS loci on the 1000 Genomes panel of 633 Europeans the allele frequencies, the
adjusted sample sizes, the LD correlations, the joint estimates and the conditional
estimates were computed again in R, from the formulas, with dense matrices, R's own
chi-square function and genotypes exported by plink2 (`validation/check_pieces.R`; nothing
in it is shared with GCTA's or cojo_fast's code). The loci have 764 to 6,639 SNPs and 3 to
59 selected SNPs. Eight of them were chosen because GCTA's `.cma.cojo` has shifted rows
there.

| quantity | largest relative difference from the R value, GCTA's files | cojo_fast's files (default mode) |
|---|---:|---:|
| allele frequency | 4.7e-6 | 4.7e-6 |
| adjusted sample size | 4.9e-6 | 4.9e-6 |
| LD correlation (absolute difference) | 5.0e-7 | 5.0e-7 |
| joint effect, its standard error, its p-value | 4.8e-6, 4.3e-6, 4.4e-6 | the same |
| conditional effect, its standard error, its p-value | within 5e-6 in 13 loci; wrong rows in 8 | 5.0e-6, 4.8e-6, 4.9e-6 in all 21 |

Differences up to 5e-6 are the rounding of the files to six digits. In the eight loci with
shifted rows GCTA's conditional columns do not fit the formulas (they belong to the
neighbouring SNP), and the aligned rows of cojo_fast's default mode do. No SNP that the
formulas put below the threshold was left unselected in any locus. Per locus:
[results/check_pieces_21_loci.tsv](results/check_pieces_21_loci.tsv).

Also checked on their own:

* Sums over genotypes: the packed-genotype kernels against sums over explicit vectors in
  Eigen's order (`cargo test`, `cojo_fast selftest`, on every CPU the tool starts on).
* The cheap ranking used to find the next SNP and the shortcut of the collinearity test
  against GCTA's own order of work (`COJO_FAST_EXHAUSTIVE=1` switches both off): the
  bundled cases and all runs of the validation are run both ways and give the same files.

## Which allele the frequencies refer to

A frequency that referred to the other allele would give a wrong `.ma` file that both
programs would read in the same way, so this cannot be seen by comparing them. It was
checked against the panels (`validation/check_freq_allele.py`). For every source and panel,
the SNPs of a window were matched by position and alleles, and the source's frequency was
compared with the panel's frequency of the effect allele and of the other allele. A SNP is
informative if the two readings are more than 0.2 apart.

| source | panel | sources | SNPs | correlation with the panel | fits the effect allele | fits the other allele |
|---|---|---:|---:|---|---|---|
| GTEx (eQTL Catalogue) | 1000 Genomes, 633 Europeans | 3 | 61,654 | 0.9955 to 0.9959 | at least 99.99 % | at most 0.01 % |
| GTEx (eQTL Catalogue) | 1000 Genomes, all 3,202 | 3 | 48,983 | 0.965 to 0.970 | at least 99.4 % | at most 0.07 % |
| GWAS Catalog | 1000 Genomes, 633 Europeans | 4 | 43,287 | 0.992 to 0.996 | at least 99.7 % | at most 0.08 % |
| GWAS Catalog | 1000 Genomes, all 3,202 | 4 | 82,555 | 0.944 to 0.967 | at least 97.8 % | at most 0.50 % |

In every one of the 14 combinations the frequency is that of the effect allele
([results/freq_allele_check.tsv](results/freq_allele_check.tsv)). The lower agreement with
the panel of all 1000 Genomes samples is expected: the studies are mostly European and that
panel is not.

## Running it

```bash
# data and panels: see validation/public/ (the panels, three eQTL tables and four GWAS take about 35 GB)
validation/run_public.sh <data dir> <gcta64> <cojo_fast> <result dir> <scratch dir>
```

[`validation/run_public.sh`](../validation/run_public.sh) is the record of what was run, part
by part: the job lists (`make_jobs.py`, then a seeded sample of 4,000 and 600 jobs with
`sample_jobs.py`), GCTA, cojo_fast in exact mode, each correction alone, the other code
paths, the batch mode, the unusual panels, the comparisons (`compare.py`), the benchmarks
(`benchmark.py`) and their tables and charts. One part alone: `PARTS="fast compare"
validation/run_public.sh ...`.

`run_jobs.py` records the wall time and the CPU time of every run. Several workers can share
one job list (`--suffix`, `--reverse`), and a rerun skips what is done. The results of GCTA
stay on disk, so after a change to cojo_fast only cojo_fast has to run again (the parts
`fast`, `modes`, `paths`, `batch`, `compare`: about two CPU hours).

## The move to fast_core

Since version 2.1.0 three parts are taken from the shared library
[fast_core](https://github.com/fast-genetics/fast_core): the chi-square p-value
(`fast_dcdflib`), `exp` inside it (`fast_libm`, glibc's), and the tabix reader
(`fast_tabix`). The campaign above was not run again in full. What was done for the move:

* The library's p-value has its own answer key: 24,826 results of GCTA's own copy of
  DCDFLIB, and it was identical on 24.3 million arguments.
* The 145 bundled runs give GCTA 1.95.4's files byte for byte, on each of the four platforms
  up to version 2.2.0 and on Linux x86-64 since.
* Versions 2.0.0 and 2.1.0 were run side by side with `cojo_fast batch` on the 63 loci of the
  four GWAS that lie on chromosomes 19, 21 and 22 (panel of 633 Europeans), in the default
  mode, with `--exact`, and with `--exact --cojo-p 1e-5`: 189 jobs, 2,189 selected SNPs,
  500,544 conditional results and 137,517 LD values. Every table is identical.
* Time is unchanged on the bundled loci (best of 7 runs each, within 5 % either way).
* One behaviour differs, on damaged input only: a table cut off at the boundary of two
  compressed blocks is an error for the windows that reach the cut, where version 2.0.0
  analysed the rows that were left (`tests/golden.rs`,
  `a_truncated_table_is_an_error_not_a_shorter_window`).
