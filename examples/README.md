# A worked example

The data are the synthetic set of the tests (`tests/data`, made by `tests/make_test_data.py`):
a reference panel of 300 samples and 1,500 variants on two chromosomes, and summary
statistics of a simulated trait with five causal variants (`rs100150`, `rs100190`,
`rs100700`, `rs101100` on chromosome 1, `rs101350` on chromosome 2).

```bash
./build.sh                       # once; writes bin/cojo_fast
cd tests/data
mkdir -p ../../examples/out
M=$PWD/../../tests/expected/manifest.tsv
```

## One run, as with GCTA

```bash
../../bin/cojo_fast --exact --bfile panel --cojo-file gwas.ma --cojo-slct --out ../../examples/out/trait
column -t ../../examples/out/trait.jma.cojo | cut -c1-150
```

The five causal variants are selected. `trait.jma.cojo` has their marginal (b, se, p) and
joint (bJ, bJ_se, pJ) effects, `trait.ldr.cojo` the LD between them, `trait.cma.cojo` every
other variant conditional on the five. The files are byte for byte what

```bash
gcta64 --bfile panel --cojo-file gwas.ma --cojo-slct --out trait
```

writes (GCTA 1.95.4). `--exact` asks for GCTA's files, errors included. Without it
cojo_fast runs in its default mode, which writes the same files except where one of its
three corrections applies (README, "Errors of GCTA that are fixed here"). `cargo test`
checks the exact mode for all 145 bundled cases.

**Expected output.** This call is the bundled case `slct`: the row `slct` of
`tests/expected/manifest.tsv`, run in `tests/data` as above. GCTA's stored result for it is

* `expected/trait.jma.cojo`, `expected/trait.badsnps` and `expected/trait.freq.badsnps`, in
  full (copies of `tests/expected/slct.*`);
* for `trait.ldr.cojo` and `trait.cma.cojo` the MD5 in the manifest only.

To compare, define this once. It checks the MD5 of every file the manifest has for a case
(`check CASE PREFIX`, run in the directory that holds the files):

```bash
check () { awk -F'\t' -v c="$1" -v p="$2" '$1 == c { split("jma.cojo ldr.cojo cma.cojo given.cojo badsnps freq.badsnps", e, " "); for (i = 1; i <= 6; i++) if ($(6 + i) != "-") print $(6 + i) "  " p "." e[i] }' "$M" | md5sum -c; }

(cd ../../examples/out && check slct trait)       # every line should end in OK
diff ../../examples/out/trait.jma.cojo ../../examples/expected/trait.jma.cojo && echo identical
```

Conditional on a given variant, here `rs100700`, which is the content of `cond1.txt`:

```bash
../../bin/cojo_fast --exact --bfile panel --cojo-file gwas.ma --cojo-cond cond1.txt --out ../../examples/out/cond
(cd ../../examples/out && check cond1 cond)
```

This is the bundled case `cond1`. Stored in full: `expected/cond.given.cojo`,
`expected/cond.badsnps` and `expected/cond.freq.badsnps`; for `cond.cma.cojo` the MD5 only.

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
see the input each job was run on (and run GCTA on it), add `--write-ma DIR`. These windows
are not bundled cases, so GCTA has no stored output for them. What is tested is that a job
gives the files of a single run on the input it was built from
(`batch_from_a_table_equals_a_run_on_the_ma_file_it_writes` in `tests/golden.rs`).

A job can also name a ready-made input file instead of a window. These three jobs are the
bundled cases `slct`, `slct_p1e5` and `cond1`, so GCTA's stored output exists for them:

```bash
printf 'job_id\tbfile\tma\toptions\n'                                   >  ../../examples/out/jobs2.tsv
printf 'slct\tpanel\tgwas.ma\t--cojo-slct\n'                            >> ../../examples/out/jobs2.tsv
printf 'slct_p1e5\tpanel\tgwas.ma\t--cojo-slct --cojo-p 1e-5\n'         >> ../../examples/out/jobs2.tsv
printf 'cond1\tpanel\tgwas.ma\t--cojo-cond cond1.txt\n'                 >> ../../examples/out/jobs2.tsv
../../bin/cojo_fast batch --exact --jobs ../../examples/out/jobs2.tsv --out ../../examples/out/batch2 \
    --stock-files ../../examples/out/stock2

(cd ../../examples/out/stock2 && for j in slct slct_p1e5 cond1; do check $j $j; done)
```

`--stock-files` writes GCTA's files per job (`stock2/slct.jma.cojo`, ...), and each should
have the MD5 that the manifest holds for the case of the same name.
