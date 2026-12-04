# cojo_fast: details

The long form of what the [README](../README.md) summarises. How it was tested is in
[VALIDATION.md](VALIDATION.md), every timing in [BENCHMARKS.md](BENCHMARKS.md), and what was
learned about GCTA in [GCTA_NOTES.md](GCTA_NOTES.md).

## Use

### In place of GCTA

Replace `gcta64` by `cojo_fast` in an existing COJO command. Options, defaults, range checks
and output files are GCTA's (add `--exact` for GCTA's results also where they are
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
`--exact`, `--zero-p-ties`, `--cma-rows`, `--precision`, `--quiet`.

An option of GCTA that is not available stops the program with a message; nothing is
ignored silently. Not available: `--cojo-sblup`, `--cojo-backward` (broken in GCTA, see
[docs/GCTA_NOTES.md](GCTA_NOTES.md)), `--mbfile`, dosage and BGEN input,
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
and GCTA's own files per job. See `cojo_fast batch --help` and [AGENTS.md](../AGENTS.md).

Every job is one stock-compatible run, so it gives what GCTA gives for the same input
(with `--exact`; the column `not_as_gcta` of `results/all.jobs.tsv` names the jobs
where a correction changed something).

## What "the same" means, exactly

A run counts as agreeing only if `.jma.cojo`, `.ldr.cojo`, `.cma.cojo`, `.given.cojo`,
`.badsnps` and `.freq.badsnps` are the files GCTA wrote, byte for byte, and both programs
end with the same status and error message. This is asked of the exact mode (`--exact`) on
Linux x86-64; the builds for Linux arm64, macOS and Windows are compared with the Linux
x86-64 results and gave the same bytes up to version 2.2.0, the last version run there
([VALIDATION.md](VALIDATION.md#the-platforms)).

There are three exceptions, all places where GCTA's own output is not defined or is not a
result:

* After `--cojo-top-SNPs`, or a selection with `--cojo-p` above 0.001, the last three
  columns of GCTA's `.cma.cojo` hold unrelated memory and change from run to run. The first
  ten columns are compared. cojo_fast writes the conditional results there and says so in
  the log, in both modes.
* If the first SNP of the model has no variance in the panel, GCTA's result depends on
  unwritten memory. cojo_fast stops with a message.
* The `.log` file is not reproduced word for word.

## What the result rests on

Identity with GCTA needs more than GCTA's own code. This is everything a printed digit or a
selected SNP depends on, and where cojo_fast takes it from:

| What | In GCTA | In cojo_fast |
|---|---|---|
| The COJO algorithm, the order of every sum | `main/joint_meta.cpp`, `main/data.cpp` | ported operation for operation: `src/cojo.rs`, `src/run.rs`, `src/panel.rs` |
| Linear algebra | Eigen 3.4.0: dense products, `LDLT`, the sparse `SimplicialLDLT` with its AMD ordering | the same operations in the same order: `src/kernels.rs`, `src/sparse.rs` |
| The chi-square p-value | DCDFLIB (`cdfchi`) | ported: fast_core's `fast_dcdflib`, with its own key from GCTA's copy of DCDFLIB |
| Numbers as text | the C++ stream (`%g` with 6 digits), `atof`, `atoi` | own code: `src/fmtg.rs` |
| `exp` of the C library (inside the p-value) | the system's | glibc's (2.28 and newer), carried in fast_core's `fast_libm` |
| Random numbers | none | none |

Nothing is taken from the machine. GCTA takes `exp` from the C library it runs with; the
comparison with GCTA is made on Linux x86-64 with glibc 2.39, and cojo_fast carries that
library's `exp`, so it gives the same p-values on every platform (until version 2.0.0 it
called the system's `exp`, which can differ in the last bit; that reaches a file only if it
changes the sixth printed digit of a p-value or a comparison with the threshold). In the
145 bundled cases it does not, and the files were the same on all four platforms up to
version 2.2.0, the last version run on all four. None of
these parts is in the organisation's shared library yet
([fast-genetics/skills, issue 19](https://github.com/fast-genetics/skills/issues/19));
the panel and table readers and the p-value are to move there.

## The two modes

| | Exact (`--exact`) | Improved (the default) |
|---|---|---|
| Output | GCTA 1.95.4's files, errors included | GCTA's files, except where one of the three corrections applies |
| Checked against | GCTA: identical in all 4,996 runs | the exact mode: every difference counted, per correction |
| Use it for | reproducing an existing analysis | everything else |

The improved mode holds three corrections and nothing else; every speed-up is in both modes
and changes no byte. Each correction has a switch of its own (`--zero-p-ties chisq|first`,
`--cma-rows aligned|shifted`, `--missing-p keep|skip`), which wins over `--exact`, so that
one can be tested alone.
A run whose result a correction changed says so in its log. What the corrections are, with
examples: [GCTA_NOTES.md](GCTA_NOTES.md), points 2, 5 and 11. How often they mattered:
[VALIDATION.md](VALIDATION.md#the-two-modes-compared).

Two further points of GCTA are not corrections because they do not change results:
`--cojo-actual-geno` is accepted and ignored, by GCTA and by cojo_fast; `--cojo-backward`
gives wrong results in GCTA and is not available in cojo_fast.

## Memory

The genotypes of the variants of a run, 2 bits per person and variant, plus one number per
selected SNP and variant in its window. GCTA holds the whole chromosome of the panel. On the
1000 Genomes panel of 3,202 people a 2 Mb locus needs 0.05 to 0.1 GB against 0.7 to 1.8 GB,
and the 9 Mb MHC 0.2 GB against 1.8 GB ([BENCHMARKS.md](BENCHMARKS.md)).
