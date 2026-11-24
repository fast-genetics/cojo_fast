# A worked example

The data are the synthetic set of the tests (`tests/data`, made by `tests/make_test_data.py`):
a reference panel of 300 samples and 1,500 variants on two chromosomes, and summary
statistics of a simulated trait with five causal variants (`rs100150`, `rs100190`,
`rs100700`, `rs101100` on chromosome 1, `rs101350` on chromosome 2).

```bash
./build.sh                       # once; writes bin/cojo_fast
cd tests/data
mkdir -p ../../examples/out
```

## One run, as with GCTA

```bash
../../bin/cojo_fast --bfile panel --cojo-file gwas.ma --cojo-slct --out ../../examples/out/trait
column -t ../../examples/out/trait.jma.cojo | cut -c1-150
```

The five causal variants are selected. `trait.jma.cojo` has their marginal (b, se, p) and
joint (bJ, bJ_se, pJ) effects, `trait.ldr.cojo` the LD between them, `trait.cma.cojo` every
other variant conditional on the five. The files are byte for byte what

```bash
gcta64 --bfile panel --cojo-file gwas.ma --cojo-slct --out trait
```

writes (GCTA 1.95.4); `cargo test` checks this for 130 option sets and inputs.

Conditional on a given variant:

```bash
echo rs100700 > ../../examples/out/given.txt
../../bin/cojo_fast --bfile panel --cojo-file gwas.ma --cojo-cond ../../examples/out/given.txt --out ../../examples/out/cond
```

## Many runs in one call

Summary statistics in a bgzip-compressed, tabix-indexed table (`gwas_table.tsv.gz`, GWAS
Catalog column names), one job per window:

```bash
printf 'job_id\tchr\tstart\tend\toptions\n'                          >  ../../examples/out/jobs.tsv
printf 'locus_a\t1\t1400000\t2000000\t--cojo-slct\n'                  >> ../../examples/out/jobs.tsv
printf 'locus_b\t1\t3000000\t3600000\t--cojo-slct\n'                  >> ../../examples/out/jobs.tsv
printf 'locus_c\t1\t4400000\t4900000\t--cojo-slct --cojo-p 1e-6\n'    >> ../../examples/out/jobs.tsv
printf 'chr2\t2\t1\t100000000\t--cojo-slct\n'                         >> ../../examples/out/jobs.tsv

../../bin/cojo_fast batch --jobs ../../examples/out/jobs.tsv --bfile panel \
    --sumstats gwas_table.tsv.gz --out ../../examples/out/batch --cma --threads 2

column -t ../../examples/out/batch.jobs.tsv
column -t ../../examples/out/batch.jma.tsv | cut -c1-150
```

`batch.jobs.tsv` has one row per job (`status`, `n_selected`, ...), `batch.jma.tsv` the
selected variants of all jobs with the job in the first column, `batch.cma.tsv.gz` the
conditional results. To get GCTA's own files per job as well, add `--stock-files DIR`; to
see the input each job was run on (and run GCTA on it), add `--write-ma DIR`.

A job can also name a ready-made input file instead of a window:

```bash
printf 'job_id\tma\toptions\n'                         >  ../../examples/out/jobs2.tsv
printf 'plain\tgwas.ma\t--cojo-slct\n'                 >> ../../examples/out/jobs2.tsv
printf 'top3\tgwas.ma\t--cojo-top-SNPs 3\n'            >> ../../examples/out/jobs2.tsv
printf 'given\tgwas.ma\t--cojo-cond cond1.txt\n'       >> ../../examples/out/jobs2.tsv
../../bin/cojo_fast batch --jobs ../../examples/out/jobs2.tsv --bfile panel --out ../../examples/out/batch2
```
