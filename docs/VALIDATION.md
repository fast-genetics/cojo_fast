# How cojo_fast was validated, and how to repeat it

The claim is that cojo_fast writes the files stock GCTA writes. It was tested by running
both on the same inputs, a very large number of times, and comparing every byte of every
output file. This file describes the set-up; the results are in the README and in
[`VALIDATION_REPORT.md`](VALIDATION_REPORT.md).

## What is compared

For every job, both programs get the same reference panel, the same `.ma` file and the same
options, and write `run.jma.cojo`, `run.ldr.cojo`, `run.cma.cojo`, `run.given.cojo`,
`run.badsnps` and `run.freq.badsnps` (those that apply). The runner keeps, per program and
job, the exit status, the first error message and the MD5 of each file
(`validation/run_jobs.py`). Two runs agree if all of these are equal: every number of every
file, as printed, and the same message when GCTA stops with an error. GCTA prints 6
significant digits; agreement beyond that is checked separately (below).

One class of runs cannot be compared in full: after `--cojo-top-SNPs`, or `--cojo-slct` with
`--cojo-p` above 0.001, the last three columns of GCTA's `.cma.cojo` are not defined
([GCTA_NOTES.md](GCTA_NOTES.md), point 1). For these the first ten columns of that file are
compared, and all other files in full.

A second class is not comparable at all: a SNP without variance in the panel that comes
first in the model. GCTA's result then depends on memory it never wrote
([GCTA_NOTES.md](GCTA_NOTES.md), point 10); cojo_fast stops with a message. These jobs are
counted on their own (`zero_variance`).

The stock results (digests) stay on disk, so that after a change to cojo_fast only cojo_fast
has to run again: `validation/compare.py` joins the two digest tables.

## Stock

GCTA 1.95.4 for Linux from <https://yanglab.westlake.edu.cn/software/gcta/> (released 14
October 2026; `gcta-1.95.4-linux-x86_64.zip`, SHA-256 `336f7cf9...02eec33`). The download is
an AppImage; on a cluster node without FUSE it is unpacked once
(`gcta64 --appimage-extract`) and `squashfs-root/usr/bin/gcta64` is run, which is the same
program. GCTA 1.94.1 was run on a part of the jobs as a second stock version.

## The reference program

`validation/oracle/` builds a small program from GCTA's own source: `main/joint_meta.cpp`
(all of COJO) and the functions it needs from `main/data.cpp`, compiled unchanged against
Eigen 3.4.0 with GCTA's release flags, behind a driver that follows the order of calls of
GCTA's `option()`. It has two additions: the output files can be written with 17
significant digits instead of 6, and each step of the selection (SNP entered, SNP dropped
by the collinearity test, SNP removed, with its p-value at 17 digits) is reported. It
reproduces the released executable's files byte for byte, and it is what cojo_fast is
compared with beyond the sixth digit.

## Inputs

Reference panels (PLINK1 binary filesets, split by chromosome with
`validation/public/02_split_panel.sh`):

| panel | samples | variants | source |
|---|---|---|---|
| kg38_eur | 633 | 13.2 million | 1000 Genomes 30x, GRCh38, European samples; MAF >= 0.5 % |
| kg38_all | 3,202 | 20.5 million | 1000 Genomes 30x, GRCh38, all samples; MAF >= 0.5 % |
| interval | 11,863 | 15.1 million | INTERVAL whole-genome sequences, GRCh38 (not public) |

The two 1000 Genomes panels are built from the public VCFs by the scripts of the susie_fast
repository (`validation/public/01_download.sh`, `02_build_1000g_panel.sh` there); GCTA uses
all samples of a fileset, related or not.

Summary statistics:

* GTEx v8 gene expression eQTLs of all 49 tissues from the eQTL Catalogue (GRCh38,
  tabix-indexed). Effect allele = `alt`, frequency = `ac / an`, N = `an / 2`.
* Twelve GWAS from the GWAS Catalog, harmonised files on GRCh38
  (`validation/public/gwas_list.tsv`), brought into one layout by
  `validation/public/03_prepare_gwas.py`. No file is lifted over.

Which allele a source's frequency refers to was checked against the panels
(`validation/check_freq_allele.py`, results in the report): a frequency that referred to the
other allele would show as a negative correlation with the panel's frequency.

The `.ma` file of a job is built by `validation/make_ma.py`: rows of the window in file
order, the SNP column set to the name of the panel variant at the same position with the
same pair of alleles. Rows without a panel variant stay in (COJO uses all rows for the
phenotypic variance).

## Jobs

`validation/make_jobs.py` writes the job lists (seeded, so they can be rebuilt exactly):

* `gtex`: per tissue, 600 genes with a credible set in the eQTL Catalogue, at the published
  cis window (2 Mb) or a narrower window around the lead variant.
* `gwas`: every genome-wide significant locus of the twelve GWAS (|z| > 5.45, leads 500 kb
  apart; 5,155 loci), at windows of 200 kb to 4 Mb, and windows without a significant
  variant.
* `chrom`: whole chromosomes with `--cojo-slct`.

Every region is run with the plain selection and with option sets drawn from 65
(`OPTION_SETS` in `make_jobs.py`): p-value thresholds from 5e-8 to 0.05, windows from 100 kb
to 20 Mb, collinearity thresholds from 0.1 to 0.99, frequency thresholds, genomic control,
MAF filters, sample subsets, SNP lists, region filters, `--cojo-top-SNPs`, forward
selection, `--cojo-joint` and `--cojo-cond` on lists of lead SNPs (far apart, or in LD so
that GCTA stops with its collinearity error), and combinations. Some jobs (6,176 in all)
also get an edge case (`EDGES` in `run_jobs.py`): duplicated rows, a conflicting duplicate
of the lead SNP, alleles that do not match, swapped alleles, lower-case alleles, `NA` in
any field, standard errors of 0, frequencies of 0, 1 and `NA`, sample sizes below 10 or
varying, regions of 1, 2, 3, 5 or 10 SNPs, effects scaled so that p underflows to 0,
numbers in other notations, extra columns, Windows line ends, a missing final line end,
empty lines, a short header, space-separated fields.

Panels with unusual content (`validation/make_edge_panels.py`, and `tests/data`): missing
genotypes (2 %, 30 % in some variants, all but one sample in a few), duplicated variants,
variants without variance, variants in a shuffled order, duplicated names, 40 samples,
chromosome X with sexes, chromosome 24, lower-case and identical alleles, a non-numeric
chromosome code. Eleven such panels were cut from each of six coronary artery disease loci
(1 Mb, 1000 Genomes EUR) and run with six option sets each (396 jobs).

The bundled test data also holds a panel in which every tenth variant is followed by a copy
with its two alleles the other way round (`panel_flip`). The two are the same variant, but
their numbers are computed along different branches and differ in the last bits, so the
selection has to pick between conditional p-values that are almost, not exactly, tied.

## How much stock differs from itself

A sample of 4,300 jobs was run with stock GCTA several times: twice on the same partition,
with 4 threads, on a different CPU generation (Sapphire Rapids instead of Ice Lake), with
GCTA 1.94.1, and with the reference program built against Eigen 3.4.0 and 3.3.7. The
digests of these runs against each other define what "numerical noise" is for GCTA
(report, section "Stock against stock").

On the bundled cases (`tests/make_golden.py <program> <dir>` writes the digests of any
program) the same was done on one machine: stock twice, stock with the C library told not
to use its AVX2/FMA code (`GLIBC_TUNABLES=glibc.cpu.hwcaps=-AVX2_Usable,-FMA_Usable`),
GCTA 1.94.1, and the reference program with both Eigen versions.

## The corrected `.cma.cojo`

The aligned `.cma.cojo` rows of the default mode (also `--gcta-compat --cojo-fix-cma`, which
keeps GCTA's tie rule at p = 0), and the conditional results cojo_fast writes where GCTA's
are undefined, have no stock file to compare with. Their reference is the reference program built with two
changes to GCTA's source (`validation/oracle/build.sh ... fixed`): the inverse of B is put
back when a SNP is rejected, and the conditional results are computed once more at the end
of the selection. `validation/check_fix_cma.sh` compares the two at 17 digits on the
selection cases of the bundled tests.

## The pieces, separately

* Frequencies, adjusted sample sizes, LD, the joint model and the conditional step are
  recomputed in R from the formulas (`validation/check_pieces.R`: dense linear algebra,
  R's own `pchisq`, genotypes exported by plink2) and compared with GCTA's and cojo_fast's
  files.
* Sums over genotypes: the packed-genotype kernels against sums over explicit vectors in
  Eigen's order (`cargo test`, `cojo_fast selftest`, on every CPU the tool starts on).
* The selection: every step and its p-value at 17 digits against the reference program.
* The cheap ranking used to find the next SNP and the shortcut of the collinearity test
  against GCTA's own order of work (`COJO_FAST_EXHAUSTIVE=1` switches both off): the bundled
  cases and the batch jobs of the campaign are run both ways and must give the same files.

## Running it

```bash
# data (about 200 GB) and panels: see validation/public/
python3 validation/make_jobs.py samples <panel dir> kg38_eur
python3 validation/make_jobs.py gtex <eQTL Catalogue dir> 600 jobs/gtex
python3 validation/make_jobs.py gwas <prepared GWAS dir> jobs/gwas
# stock, as SLURM arrays (validation/slurm/run_array.sh) or directly:
python3 validation/run_jobs.py --jobs jobs/gwas.kg38_eur.tsv --tool stock --bin gcta64 \
        --panels <panel dir> --out res/gwas.kg38_eur --tmp tmp/stock
python3 validation/run_jobs.py --jobs jobs/gwas.kg38_eur.tsv --tool cojo_fast --bin bin/cojo_fast \
        --panels <panel dir> --out res/gwas.kg38_eur --tmp tmp/cojo_fast
python3 validation/compare.py --jobs jobs/gwas.kg38_eur.tsv --a res/gwas.kg38_eur:stock \
        --b res/gwas.kg38_eur:cojo_fast --out res/gwas.kg38_eur/cmp
# the batch mode on the jobs it can read from the tables itself
python3 validation/jobs_to_batch.py jobs/gwas.kg38_eur.tsv <panel dir> batch/gwas.kg38_eur.in.tsv
bin/cojo_fast batch --jobs batch/gwas.kg38_eur.in.tsv --out batch/gwas.kg38_eur --digest --threads 8
python3 validation/compare.py --jobs jobs/gwas.kg38_eur.tsv --a res/gwas.kg38_eur:stock \
        --b-batch batch/gwas.kg38_eur.jobs.tsv
```
