# Benchmarks: GCTA 1.95.4 against cojo_fast

Every number here was measured on public data and can be repeated with
`validation/benchmark.py` and the scripts in `validation/bench/`.

## How it was measured

* **What.** For every run: CPU time (user plus system), wall time and peak memory, taken
  with `/usr/bin/time` for GCTA and for cojo_fast alike. One thread each. cojo_fast is timed in
  exact mode (`--exact`); the default mode does the same work and is within a few per cent.
* **CPU time is what is compared.** Ratios, totals and charts are in CPU time. Wall time is
  beside it in the tables but depends on the storage and on what else ran: GCTA reads the
  whole genotype file of a chromosome for every run, cojo_fast only the variants of the
  run, so on a network share GCTA waits much longer, and that part of the difference
  belongs to the storage.
* **Machine.** A virtual machine with 4 cores of an Intel Xeon Platinum 8358 (2.6 GHz) and
  15.6 GB of memory, Linux 5.15.
* **Where the data were.** The panel of 633 Europeans in memory (tmpfs) and on the local
  disk. The panel of 3,202 people and the tables of summary statistics on a network share
  (CIFS), which is why the wall times of the runs on that panel are several times their CPU
  times.
* **Runs at once.** Three runs went side by side on the four cores, one per core, and the
  fourth core was left free. The one exception is the table of the whole validation below:
  there GCTA ran up to four at a time, and no core was left free when four ran together.
* **The files.** The timings of every run are in [`docs/results/bench/`](results/bench)
  (`window.tsv`, `signals.tsv`, `panel.tsv`, `hard.tsv`, `chrom.tsv`, `regions.tsv`,
  `batch_timings.tsv`), and the tables below are made from them:
  `Rscript validation/bench/summarise_bench.R docs/results`. The files `usage_*.tsv.gz`
  beside them hold CPU time and memory sampled every half second during each run (see the
  last section).
* **Panels larger than 1000 Genomes.** The rows with 6,404 and 12,808 people are the 3,202
  people of 1000 Genomes written two and four times into one fileset (chromosome 22). They
  show how time and memory grow with the number of people, not another population.
* **Repeats.** We ran each benchmark varying window size, signal count or panel size twice.
  For each program and input, the tables and charts use the lowest CPU time, wall time
  and peak memory independently across successful runs. These values can come from
  different runs. We ran the other benchmarks once.
* **Same result.** In every timed run GCTA and cojo_fast `--exact` wrote the same
  `.jma.cojo`. The last column says whether the default mode selects the same SNPs; where
  it does not, the locus has p-values that underflow to 0
  ([GCTA_NOTES.md](GCTA_NOTES.md), point 5).

## The whole validation

The 4,600 single runs of the validation ([VALIDATION.md](VALIDATION.md)) were timed too,
with the runner of the validation (`validation/run_jobs.py`, CPU time of the child process).
The 222 runs in which GCTA stops with an error are included; both programs stop there.

**Runs at once in this table.** GCTA ran two to four at a time on the four cores, cojo_fast
one at a time. The GCTA times of this table (CPU and wall) were therefore made with up to
four runs at once, and when four ran together no core was left free, unlike in the other
timings on this page. Such CPU times can be somewhat higher than the same runs would take
alone, so the ratios in this table can be somewhat larger than for runs made alone. How
much was not measured.

| Panel | Runs | GCTA CPU s | cojo_fast `--exact` CPU s | ratio | cojo_fast default CPU s | ratio |
|---|---:|---:|---:|---:|---:|---:|
| 633 Europeans | 4,000 | 30,138 | 673 | 45 | 641 | 47 |
| 3,202 people | 600 | 14,794 | 133 | 111 | 133 | 111 |
| Both | 4,600 | 44,932 | 806 | 56 | 774 | 58 |

That is 12.5 hours of CPU time for GCTA and 13 minutes for cojo_fast. In wall time the
sums were 48,946 s for GCTA and 1,073 s for cojo_fast in exact mode.

## When the gain is worth having

* One small locus takes GCTA 2 to 10 CPU seconds and cojo_fast 0.05 to 0.2. For a handful
  of loci, GCTA is fine.
* The gain is in the totals: 300 loci take GCTA 89 minutes of CPU time and cojo_fast 82
  seconds, or 59 seconds in one batch call.
* It grows with the number of people in the panel (26 times with 633 people, 197 times with
  12,808), because GCTA reads and holds every person's genotypes of the whole chromosome,
  and with the number of signals (a locus with 300 selected SNPs: 40 minutes against 17
  seconds).
* Memory: GCTA needs 0.2 to 1.8 GB per run, growing with the panel; cojo_fast 0.02 to 0.3 GB
  for a locus and 1 GB for the largest whole chromosome.
* In batch mode on one thread the CPU time is that of the single runs or less, and it
  includes reading the summary statistics from the tabix-indexed table, which the single
  runs get as a ready `.ma` file. Batch mode holds the panel's variant list in memory
  (about 1 GB for a panel of 13 million variants).


## Variants per run: three loci in growing windows 

| run | panel | variants in the panel | SNPs selected | GCTA CPU s | cojo_fast CPU s | ratio | GCTA wall s | cojo_fast wall s | GCTA GB | cojo_fast GB | same file | default mode selects the same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ldl_sort1 200kb | kg38_eur | 577 | 26 | 6.96 | 0.14 | 49.7 | 7.04 | 0.214 | 0.893 | 0.0723 | yes | yes |
| ldl_sort1 500kb | kg38_eur | 1,577 | 54 | 7.94 | 0.19 | 41.8 | 8.28 | 0.272 | 0.893 | 0.0732 | yes | yes |
| ldl_sort1 1000kb | kg38_eur | 3,288 | 118 | 20.1 | 0.46 | 43.7 | 20.5 | 0.501 | 0.893 | 0.0762 | yes | yes |
| ldl_sort1 2000kb | kg38_eur | 6,285 | 221 | 156 | 2.44 | 64.1 | 157 | 2.5 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1 4000kb | kg38_eur | 13,891 | 221 | 332 | 6.58 | 50.4 | 333 | 6.67 | 0.893 | 0.116 | yes | yes |
| ldl_sort1 10000kb | kg38_eur | 37,043 | 180 | 551 | 15.6 | 35.4 | 553 | 16.9 | 0.973 | 0.197 | yes | yes |
| ldl_ldlr 200kb | kg38_eur | 923 | 77 | 3.37 | 0.09 | 37.4 | 3.5 | 0.169 | 0.289 | 0.0254 | yes | no |
| ldl_ldlr 500kb | kg38_eur | 1,954 | 119 | 10.1 | 0.25 | 40.6 | 10.6 | 0.418 | 0.289 | 0.0264 | yes | no |
| ldl_ldlr 1000kb | kg38_eur | 3,665 | 235 | 101 | 1.63 | 61.9 | 102 | 1.72 | 0.29 | 0.0439 | yes | no |
| ldl_ldlr 2000kb | kg38_eur | 7,360 | 297 | 407 | 5.67 | 71.8 | 414 | 6.43 | 0.379 | 0.0781 | yes | no |
| ldl_ldlr 4000kb | kg38_eur | 14,796 | 280 | 760 | 13.9 | 54.8 | 764 | 14 | 0.494 | 0.12 | yes | no |
| ldl_ldlr 10000kb | kg38_eur | 43,213 | 178 | 640 | 21.9 | 29.2 | 643 | 22.1 | 0.664 | 0.191 | yes | no |
| cad_9p21 200kb | kg38_eur | 669 | 2 | 3.73 | 0.07 | 53.3 | 3.87 | 0.115 | 0.528 | 0.041 | yes | yes |
| cad_9p21 500kb | kg38_eur | 1,514 | 5 | 3.8 | 0.09 | 42.2 | 3.87 | 0.165 | 0.528 | 0.041 | yes | yes |
| cad_9p21 1000kb | kg38_eur | 3,651 | 7 | 3.9 | 0.09 | 43.3 | 4 | 0.166 | 0.528 | 0.043 | yes | yes |
| cad_9p21 2000kb | kg38_eur | 7,885 | 9 | 4.31 | 0.11 | 39.2 | 4.47 | 0.165 | 0.528 | 0.0459 | yes | yes |
| cad_9p21 4000kb | kg38_eur | 15,665 | 35 | 8.96 | 0.29 | 30.9 | 9.17 | 0.368 | 0.528 | 0.0508 | yes | yes |
| cad_9p21 10000kb | kg38_eur | 42,518 | 300 | 2,386 | 17.3 | 138 | 2,416 | 17.5 | 1.18 | 0.302 | yes | yes |

## Number of selected SNPs (`--cojo-top-SNPs N`) 

| run | panel | variants in the panel | SNPs selected | GCTA CPU s | cojo_fast CPU s | ratio | GCTA wall s | cojo_fast wall s | GCTA GB | cojo_fast GB | same file | default mode selects the same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ldl_sort1_2mb top1 | kg38_eur | 6,285 | 2 | 7 | 0.19 | 36.8 | 7.04 | 0.215 | 0.893 | 0.0771 | yes | yes |
| ldl_sort1_2mb top2 | kg38_eur | 6,285 | 2 | 6.99 | 0.19 | 36.8 | 7.02 | 0.214 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top5 | kg38_eur | 6,285 | 5 | 7.09 | 0.19 | 37.3 | 7.17 | 0.215 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top10 | kg38_eur | 6,285 | 10 | 7.34 | 0.2 | 36.7 | 7.37 | 0.265 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top20 | kg38_eur | 6,285 | 20 | 7.9 | 0.21 | 37.6 | 7.97 | 0.265 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top50 | kg38_eur | 6,285 | 50 | 10.4 | 0.29 | 35.7 | 10.4 | 0.316 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top100 | kg38_eur | 6,285 | 100 | 22 | 0.51 | 43.2 | 22.1 | 0.534 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top200 | kg38_eur | 6,285 | 199 | 105 | 1.48 | 70.7 | 105 | 1.51 | 0.893 | 0.0771 | yes | yes |
| ldl_sort1_2mb top400 | kg38_eur | 6,285 | 208 | 168 | 6.59 | 25.5 | 168 | 6.72 | 0.893 | 0.0771 | yes | yes |

## People in the reference panel 

| run | panel | variants in the panel | SNPs selected | GCTA CPU s | cojo_fast CPU s | ratio | GCTA wall s | cojo_fast wall s | GCTA GB | cojo_fast GB | same file | default mode selects the same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ldl_chr22 633 | kg38_eur | 4,481 | 1 | 1.3 | 0.05 | 26 | 1.37 | 0.064 | 0.173 | 0.0215 | yes | yes |
| ldl_chr22 3202 | kg38_all | 6,513 | 1 | 7.1 | 0.08 | 88.8 | 7.32 | 0.115 | 0.47 | 0.0293 | yes | yes |
| ldl_chr22 6404 | kg38_all | 6,513 | 1 | 13.4 | 0.1 | 134 | 14 | 0.166 | 0.704 | 0.0332 | yes | yes |
| ldl_chr22 12808 | kg38_all | 6,513 | 1 | 25.6 | 0.13 | 197 | 26.3 | 0.166 | 1.17 | 0.0449 | yes | yes |

## Hard cases by name 

| run | panel | variants in the panel | SNPs selected | GCTA CPU s | cojo_fast CPU s | ratio | GCTA wall s | cojo_fast wall s | GCTA GB | cojo_fast GB | same file | default mode selects the same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mhc_ldl 9mb | kg38_eur | 70,976 | 32 | 29.1 | 1.11 | 26.2 | 29.9 | 1.22 | 0.687 | 0.13 | yes | yes |
| mhc_cad 9mb | kg38_eur | 68,283 | 1 | 6.87 | 0.4 | 17.2 | 6.92 | 0.501 | 0.687 | 0.0869 | yes | yes |
| mhc_tg 9mb | kg38_eur | 70,982 | 29 | 27.6 | 1.05 | 26.3 | 27.7 | 1.16 | 0.687 | 0.127 | yes | yes |
| apoe_ldl 2mb | kg38_eur | 7,975 | 210 | 185 | 5.95 | 31.2 | 186 | 6.18 | 0.304 | 0.0615 | yes | no |
| lpa_cad 2mb | kg38_eur | 8,086 | 33 | 8.01 | 0.22 | 36.4 | 8.18 | 0.318 | 0.687 | 0.0635 | yes | yes |
| apoa5_tg 2mb | kg38_eur | 8,306 | 117 | 41.1 | 1.41 | 29.2 | 41.3 | 1.51 | 0.559 | 0.0547 | yes | no |
| mhc_ldl 9mb | kg38_all | 85,890 | 37 | 159 | 3.06 | 52 | 160 | 3.82 | 1.83 | 0.221 | yes | yes |
| mhc_cad 9mb | kg38_all | 74,546 | 1 | 36 | 0.85 | 42.4 | 36.7 | 1.92 | 1.83 | 0.151 | yes | yes |
| mhc_tg 9mb | kg38_all | 85,916 | 29 | 133 | 2.56 | 51.9 | 134 | 3.72 | 1.83 | 0.209 | yes | yes |
| apoe_ldl 2mb | kg38_all | 12,318 | 75 | 68.2 | 1.64 | 41.6 | 68.5 | 1.92 | 0.693 | 0.0537 | yes | no |
| lpa_cad 2mb | kg38_all | 9,070 | 27 | 37.9 | 0.47 | 80.6 | 38.2 | 0.866 | 1.83 | 0.0928 | yes | yes |
| apoa5_tg 2mb | kg38_all | 12,346 | 60 | 57.6 | 1.07 | 53.9 | 58 | 2 | 1.37 | 0.0791 | yes | no |

## Whole chromosomes (`--cojo-slct`) 

| run | panel | variants in the panel | SNPs selected | GCTA CPU s | cojo_fast CPU s | ratio | GCTA wall s | cojo_fast wall s | GCTA GB | cojo_fast GB | same file | default mode selects the same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ldl_chr22 whole | kg38_eur | 145,638 | 101 | 391 | 5.97 | 65.4 | 392 | 6.12 | 0.658 | 0.307 | yes | yes |
| cad_chr22 whole | kg38_eur | 141,355 | 6 | 8.03 | 0.74 | 10.9 | 8.13 | 0.815 | 0.196 | 0.152 | yes | yes |
| ldl_chr19 whole | kg38_eur | 242,564 | 104 | 625 | 26.4 | 23.7 | 628 | 26.8 | 0.794 | 0.44 | yes | no |
| ldl_chr6 whole | kg38_eur | 699,995 | 127 | 1,515 | 17 | 89.2 | 1,518 | 17.1 | 1.43 | 0.999 | yes | no |

## 300 loci of four GWAS, one run each

* Loci run by both: 300. CPU time: GCTA 5,314 s in total, cojo_fast 81.93 s, 64.9 times less. Per locus the ratio is 16.7 at the least, 39.5 in the median and 128 at the most.
* Wall time: GCTA 5,415 s, cojo_fast 110 s.
* Variants per locus that are in the panel: 268 to 25,947, median 3,326. SNPs selected: 0 to 306.
* Peak memory, median: GCTA 0.579 GB, cojo_fast 0.0537 GB.
* Same `.jma.cojo` from GCTA and cojo_fast --exact: 300 of 300. The default mode selects other SNPs in 2.

## The same loci in one call of `cojo_fast batch`, one thread

| loci | GCTA, one run per locus, CPU s | cojo_fast, one run per locus, CPU s | cojo_fast batch CPU s | cojo_fast batch wall s | batch peak GB |
| --- | --- | --- | --- | --- | --- |
| 1 | 2.11 | 0.06 | 0.11 | 0.2 | 0.0364 |
| 10 | 48.43 | 1.25 | 2.36 | 2.84 | 0.594 |
| 30 | 1,819 | 23.54 | 23.13 | 23.68 | 0.721 |
| 100 | 2,135 | 31.91 | 27.18 | 28.11 | 1.04 |
| 300 | 5,314 | 81.93 | 58.85 | 61.27 | 1.15 |

## Totals

* Runs finished by both programs: 347. CPU time: GCTA 14,438 s, cojo_fast 249 s, 58 times less. Wall time: 14,606 s and 287 s.
* Same `.jma.cojo` in exact mode: 347 of 347.
* Runs GCTA did not finish: 0.

## Use of the machine over the course of the runs

Every run of this page, repeats included, was sampled every half second while it ran: seconds since the start, CPU seconds used so far, memory in use and threads (`docs/results/bench/usage_*.tsv.gz`, one row per sample, and a last row per run with the totals of `/usr/bin/time`). The table adds them up per program. Run time, cores in use and memory are what a carbon calculator such as Green Algorithms asks for. A run shorter than half a second has no sample, only its totals, so the mean memory of cojo_fast rests on its longer runs.

| program | runs | wall time, hours | CPU time, hours | cores in use (CPU / wall) | memory in use, mean over the run time, GB | largest peak, GB | samples |
| --- | --- | --- | --- | --- | --- | --- | --- |
| GCTA | 378 | 5.707 | 5.628 | 0.99 | 0.60 | 1.83 | 40,851 |
| cojo_fast --exact | 378 | 0.109 | 0.096 | 0.88 | 0.20 | 1.00 | 613 |
| cojo_fast | 378 | 0.108 | 0.099 | 0.92 | 0.20 | 1.01 | 626 |
| cojo_fast batch | 10 | 0.063 | 0.061 | 0.97 | 0.77 | 1.12 | 450 |

