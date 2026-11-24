# cojo_fast

Conditional and joint analysis of GWAS summary statistics (GCTA-COJO) with the numbers GCTA
gives, for when there are a great many regions, traits or genes to analyse.

`cojo_fast` is a rewrite in Rust of the COJO module of
[GCTA](https://yanglab.westlake.edu.cn/software/gcta/) (Yang et al. 2012): `--cojo-slct`,
`--cojo-top-SNPs`, `--cojo-joint`, `--cojo-cond` and the options around them. It does not
change the method. It repeats GCTA's arithmetic operation for operation, so the output files
are the ones GCTA writes, and it is about 100 times cheaper to run. By default it corrects
two errors of GCTA (see [Where cojo_fast differs from GCTA](#where-cojo_fast-differs-from-gcta));
`--gcta-compat` turns the corrections off and gives GCTA's files byte for byte.

The code was written by Claude (Anthropic's AI model) for and under the direction of
nickhir, and validated against stock GCTA 1.95.4 on 187,314 runs (see
[Validation](#validation)).

For a handful of loci, GCTA is fine. This tool is for hundreds of thousands.

## What you get

| | stock GCTA 1.95.4 | cojo_fast |
|---|---|---|
| one locus of 1 Mb, panel of 11,863 samples (one chromosome) | 46 s, 2.5 GB | 0.16 s, 52 MB |
| one locus of 1 Mb, panel of 3,202 samples | 19 s, 1.4 GB | 0.16 s, 68 MB |
| one locus of 1 Mb, panel of 633 samples | 3.4 s, 0.6 GB | 0.09 s, 45 MB |
| chromosome 10 with `--cojo-slct`, 11,863 samples | 664 s | 10 s (3.9 s on 8 threads) |
| a locus with 318 independent signals | 32 minutes | 23 s |
| the 187,314 runs of the validation | 1,020 CPU hours | 10.3 CPU hours |
| output files with `--gcta-compat` | | byte for byte the same in all 187,314 runs (*) |
| output files by default | | the same in 185,646 of the 187,314 runs (**) |

(*) except three columns of `.cma.cojo` that GCTA leaves undefined in two modes, see below.
(**) the others are where GCTA is wrong, see
[Where cojo_fast differs from GCTA](#where-cojo_fast-differs-from-gcta).
Times are wall time on one thread of an Ice Lake node.

## Install

Linux on x86-64 (Intel or AMD). One file, nothing else to install:

```bash
curl -L -o cojo_fast https://github.com/fast-genetics/cojo_fast/releases/latest/download/cojo_fast-x86_64-linux
chmod +x cojo_fast
./cojo_fast selftest
```

It runs on any Linux with glibc 2.17 or newer. It takes `exp`, `log` and `pow` from the
system's C library, as GCTA does, which is what makes its numbers equal GCTA's on the same machine.

As a container (Apptainer / Singularity or Docker):

```bash
apptainer pull docker://ghcr.io/fast-genetics/cojo_fast:latest     # writes cojo_fast_latest.sif
apptainer run cojo_fast_latest.sif --help
docker run --rm ghcr.io/fast-genetics/cojo_fast:latest --help
```

Inside the container the container's C library is used, so its numbers equal those of
GCTA run in the same container.

From source (needs a Rust toolchain, https://rustup.rs):

```bash
git clone https://github.com/fast-genetics/cojo_fast && cd cojo_fast
./build.sh            # needs a Rust toolchain (https://rustup.rs); writes bin/cojo_fast
cargo test --release  # 130 cases against stored results of GCTA 1.95.4; GCTA is not needed
```

## Use

### In place of GCTA

Replace `gcta64` by `cojo_fast` in an existing COJO command. Options, defaults, range checks
and output files are GCTA's (add `--gcta-compat` for GCTA's results also where they are
wrong):

```bash
cojo_fast --bfile reference_panel --chr 1 --cojo-file trait.ma --cojo-slct --out result
```

writes `result.jma.cojo`, `result.ldr.cojo`, `result.cma.cojo` (and `.badsnps`,
`.freq.badsnps`, `.given.cojo`, `.log` where GCTA writes them).

Options: `--cojo-file` `--cojo-slct` `--cojo-top-SNPs` `--cojo-joint` `--cojo-cond`
`--cojo-p` `--cojo-wind` `--cojo-collinear` `--diff-freq` `--cojo-gc` `--cojo-actual-geno`
`--cojo-stepwise` `--cojo-forward` `--restrict-output-pC` `--bfile` `--chr` `--autosome`
`--autosome-num` `--extract` `--exclude` `--extract-snp` `--exclude-snp`
`--extract-region-snp` `--exclude-region-snp` `--extract-region-bp` `--exclude-region-bp`
`--keep` `--remove` `--maf` `--max-maf` `--out` `--thread-num`. Not in GCTA:
`--gcta-compat`, `--precision`, `--quiet`.

An option of GCTA that is not available stops the program with a message; nothing is
ignored silently. Not available: `--cojo-sblup`, `--cojo-backward` (broken in GCTA, see
[docs/GCTA_NOTES.md](docs/GCTA_NOTES.md)), `--mbfile`, dosage and BGEN input,
`--update-ref-allele`, `--update-freq`, and everything of GCTA that is not COJO.

### Many runs in one call

```bash
cojo_fast batch --jobs jobs.tsv --bfile reference_panel --out results/all --threads 8 \
                --sumstats eqtl_table.tsv.gz --format eqtl-catalogue --cojo-slct --cojo-p 1e-5
```

`jobs.tsv` has one row per run: a `job_id`, and either a `ma` file or a window (`chr`,
`start`, `end`, optionally `phenotype`) of a tabix-indexed table of summary statistics; a
row can carry its own GCTA options, panel and table. The panel is read once, jobs run in
parallel, and the results go to `results/all.jobs.tsv` (status per job),
`results/all.jma.tsv` (selected SNPs of all jobs) and, on request, the conditional results
and GCTA's own files per job. See `cojo_fast batch --help` and [AGENTS.md](AGENTS.md).

Every job is one stock-compatible run, so it gives what GCTA gives for the same input
(with `--gcta-compat`; the column `not_as_gcta` of `results/all.jobs.tsv` names the jobs
where a correction changed something).

## Validation

cojo_fast and stock GCTA 1.95.4 were run on the same inputs 187,314 times, and every output
file was compared byte by byte ([docs/VALIDATION_REPORT.md](docs/VALIDATION_REPORT.md)).
The comparison uses `--gcta-compat`; the default mode is described in the next section.

* **Inputs.** 35,436 regions: GTEx v8 eQTLs of 49 tissues (eQTL Catalogue) and the loci of
  twelve GWAS (GWAS Catalog, harmonised GRCh38), plus 264 whole chromosomes. Three reference
  panels: 1000 Genomes 30x EUR (633 samples), 1000 Genomes 30x all (3,202) and INTERVAL
  (11,863).
* **Configurations.** 65 option sets covering every option listed above, alone and
  combined, and 25 kinds of damaged or unusual summary statistics. A further 396 runs on
  eleven panels with unusual content.
* **Result.** No run differs. 181,753 runs are identical in every file; in the other 5,561
  only the three undefined `.cma.cojo` columns differ. The selected SNPs and their order are
  the same in every run, and so are the error messages where GCTA stops.
* **Beyond the printed digits.** On 3,910 runs every step of the selection and its p-value
  agree at 17 digits with a program built from GCTA's own source.
* **Every code path.** Batch mode, the kernels without AVX2 and a mode without any of the
  search shortcuts give the same files on 160,277 runs.
* **Stock against itself.** GCTA's COJO output is byte for byte reproducible between runs,
  thread counts, CPU generations and Eigen versions (4,300 runs, seven conditions), which is
  why the standard here is identity and not a tolerance.

`cargo test` repeats 130 small cases against stored results of stock, without GCTA.

### What "the same numbers" means, exactly

A run counts as agreeing only if `.jma.cojo`, `.ldr.cojo`, `.cma.cojo`, `.given.cojo`,
`.badsnps` and `.freq.badsnps` are the files stock wrote, byte for byte, and both programs
end with the same status and error message. There are two exceptions, both places where
GCTA's own output is not defined:

* After `--cojo-top-SNPs`, or `--cojo-slct` with `--cojo-p` above 0.001, the last three
  columns of GCTA's `.cma.cojo` change from run to run. The first ten columns are compared.
* If the first SNP of the model has no variance in the panel, GCTA's result depends on
  unwritten memory. cojo_fast stops with a message. This happened in one of the 396 runs on
  unusual panels and in none of the 187,314.

The `.log` file is not reproduced word for word.

## Where cojo_fast differs from GCTA

[docs/GCTA_NOTES.md](docs/GCTA_NOTES.md) lists what was learned about GCTA-COJO while
porting it, each point with a small example on the bundled test data and the line of GCTA's
source responsible. By default cojo_fast corrects two errors of GCTA 1.95.4 and writes a
note in the log whenever a correction changed the result; `--gcta-compat` reproduces GCTA.

* **Ties at p = 0.** A conditional chi-square above about 1,417 (|z| above 37.6) gives a
  p-value below the smallest double, stored as exactly 0. GCTA selects the SNP with the
  smallest conditional p-value and so, among several zeros, the first in panel order, not
  the strongest. cojo_fast takes the largest conditional chi-square among them, as GCTA's
  own first step does. All other rounds are decided as in GCTA.
* **Shifted `.cma.cojo` rows.** When the last round of `--cojo-slct` drops a SNP by the
  collinearity test, GCTA prints the last three columns of `.cma.cojo` shifted by one row
  from that SNP on (it removes the SNP from its list but not from its results). cojo_fast
  prints each result next to its own SNP. A recomputation in R agrees with the aligned
  rows, not with GCTA's.

On the 187,314 runs of the validation the default mode gave GCTA's files in all but 1,668
(every one with the matching note in the log). Split into real summary statistics and the
cases made on purpose (`edge_huge_z` scales effects until p underflows):

| runs | GTEx eQTL regions | GWAS loci | whole chromosomes |
|---|---:|---:|---:|
| real data | 137,278 | 43,596 | 264 |
| ... different selection (ties at p = 0) | 0 | 148 | 15 |
| ... same selection, other `.cma.cojo` rows | 331 | 796 | 87 |
| made-up cases | 4,322 | 1,854 | |
| ... different selection | 151 | 73 | |
| ... same selection, other `.cma.cojo` rows | 47 | 20 | |

The ties at p = 0 occur only at very strong signals. In real data they changed the
selection at 38 of the GWAS loci, almost all of the four blood lipid traits (Graham et al.
2021; one diastolic blood pressure and one Alzheimer's disease locus besides), and on 15
whole chromosomes, but in none of the GTEx eQTL regions (the eQTLs are not strong enough
for |z| above 37.6). Where they occur the choice matters: once one selection differs, the
later rounds follow another path. In the batch runs where it changed the result, the median
run selected 57 SNPs and about half of them differ from GCTA's (34 SNPs; up to 208 in a run
of 318). The second correction changes `.cma.cojo` only; `.jma.cojo` and `.ldr.cojo` are
GCTA's.

Two further points are not corrected because they do not change results:

* After `--cojo-top-SNPs`, or `--cojo-slct` with `--cojo-p` above 0.001, GCTA's
  `.cma.cojo` file does not hold conditional results in its last three columns (it holds
  the joint results of the selected SNPs followed by unrelated memory). cojo_fast writes
  the conditional results there and says so in the log, in both modes.
* `--cojo-actual-geno` is accepted and ignored, by GCTA and by cojo_fast.

`--cojo-backward` gives wrong results in GCTA and is not available in cojo_fast.

## How it is fast without changing the result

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

## Limitations

* x86-64 Linux. (Nothing in the arithmetic is x86-specific, but only this was tested.)
* Reference panels as PLINK1 binary filesets with integer chromosome codes, as for GCTA.
* p-values use `exp()` of the system's C library, as GCTA's do. Two machines with different
  C libraries can differ in the last printed digit of a p-value, for GCTA and for
  cojo_fast alike; on the same machine the two agree.
* Memory: the genotypes of the variants of a run, 2 bits per sample and variant, plus one
  number per selected SNP and variant in its window.

## Reproducing the validation

Everything except the INTERVAL reference panel is public. [`validation/`](validation) holds
the scripts: download 1000 Genomes (30x, GRCh38), GTEx v8 summary statistics from the eQTL
Catalogue and twelve GWAS from the GWAS Catalog, build the panels, write the job lists, run
stock GCTA and cojo_fast, and compare. See [docs/VALIDATION.md](docs/VALIDATION.md).

## Licence and credit

GPL-3.0-or-later, the licence of GCTA's source, of which `src/cojo.rs`, `src/run.rs` and
`src/stat.rs` are ports. `src/sparse.rs` is a port of parts of Eigen 3.4.0 (MPL 2.0), whose
ordering routine is itself a port of CSparse's `cs_amd` (Timothy Davis, LGPL 2.1+);
`src/stat.rs` follows DCDFLIB (public domain).

The method is COJO by Jian Yang and colleagues; please cite their papers, not this
repository, for the method:

* Yang J, Ferreira T, Morris AP, Medland SE, et al. (2012). Conditional and joint
  multiple-SNP analysis of GWAS summary statistics identifies additional variants
  influencing complex traits. *Nature Genetics* 44:369-375.
* Yang J, Lee SH, Goddard ME, Visscher PM (2011). GCTA: a tool for genome-wide complex
  trait analysis. *American Journal of Human Genetics* 88:76-82.
