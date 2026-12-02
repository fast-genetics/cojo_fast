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
* **Runs at once.** The timed runs did not have the machine to themselves: four runs went
  side by side on the four cores, one per core, so no core was left free.
  CPU time is little affected by this, wall time is; read the wall times as upper bounds.
* **Panels larger than 1000 Genomes.** The rows with 6,404 and 12,808 people are the 3,202
  people of 1000 Genomes written two and four times into one fileset (chromosome 22). They
  show how time and memory grow with the number of people, not another population.
* **Repeats.** The runs of the first two tables were made twice and the one with the least
  CPU time counts; the others once.
* **Same result.** In every timed run GCTA and cojo_fast `--exact` wrote the same
  `.jma.cojo`. The last column says whether the default mode selects the same SNPs; where
  it does not, the locus has p-values that underflow to 0
  ([GCTA_NOTES.md](GCTA_NOTES.md), point 5).

## The whole validation

The 4,600 single runs of the validation ([VALIDATION.md](VALIDATION.md)) were timed too,
with the runner of the validation (`validation/run_jobs.py`, CPU time of the child process).
GCTA ran two to four at a time, cojo_fast one at a time. The 222 runs in which GCTA stops
with an error are included; both programs stop there.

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
* The gain is in the totals: 300 loci take GCTA 88 minutes of CPU time and cojo_fast 81
  seconds, or 59 seconds in one batch call.
* It grows with the number of people in the panel (33 times with 633 people, 199 times with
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
| ldl_sort1 200kb | kg38_eur | 577 | 26 | 6.89 | 0.14 | 49.2 | 7.05 | 0.188 | 0.893 | 0.0723 | yes | yes |
| ldl_sort1 500kb | kg38_eur | 1,577 | 54 | 7.85 | 0.19 | 41.3 | 8.06 | 0.209 | 0.893 | 0.0732 | yes | yes |
| ldl_sort1 1000kb | kg38_eur | 3,288 | 118 | 20.1 | 0.45 | 44.7 | 20.6 | 0.505 | 0.893 | 0.0762 | yes | yes |
| ldl_sort1 2000kb | kg38_eur | 6,285 | 221 | 156 | 2.42 | 64.5 | 158 | 2.46 | 0.893 | 0.0771 | yes | yes |
| ldl_sort1 4000kb | kg38_eur | 13,891 | 221 | 332 | 6.61 | 50.2 | 341 | 6.75 | 0.893 | 0.117 | yes | yes |
| ldl_sort1 10000kb | kg38_eur | 37,043 | 180 | 551 | 15.2 | 36.3 | 562 | 15.5 | 0.973 | 0.199 | yes | yes |
| ldl_ldlr 200kb | kg38_eur | 923 | 77 | 3.37 | 0.1 | 33.7 | 3.57 | 0.136 | 0.289 | 0.0254 | yes | no |
| ldl_ldlr 500kb | kg38_eur | 1,954 | 119 | 9.88 | 0.25 | 39.5 | 10.1 | 0.274 | 0.289 | 0.0264 | yes | no |
| ldl_ldlr 1000kb | kg38_eur | 3,665 | 235 | 101 | 1.59 | 63.3 | 102 | 1.67 | 0.289 | 0.0439 | yes | no |
| ldl_ldlr 2000kb | kg38_eur | 7,360 | 297 | 405 | 5.38 | 75.2 | 410 | 5.49 | 0.379 | 0.0801 | yes | no |
| ldl_ldlr 4000kb | kg38_eur | 14,796 | 280 | 761 | 13.9 | 54.8 | 768 | 14.1 | 0.494 | 0.121 | yes | no |
| ldl_ldlr 10000kb | kg38_eur | 43,213 | 178 | 640 | 21.7 | 29.5 | 640 | 21.7 | 0.664 | 0.192 | yes | no |
| cad_9p21 200kb | kg38_eur | 669 | 2 | 3.68 | 0.07 | 52.6 | 3.8 | 0.092 | 0.528 | 0.041 | yes | yes |
| cad_9p21 500kb | kg38_eur | 1,514 | 5 | 3.73 | 0.08 | 46.6 | 3.84 | 0.098 | 0.528 | 0.041 | yes | yes |
| cad_9p21 1000kb | kg38_eur | 3,651 | 7 | 3.9 | 0.09 | 43.3 | 4.04 | 0.143 | 0.528 | 0.043 | yes | yes |
| cad_9p21 2000kb | kg38_eur | 7,885 | 9 | 4.31 | 0.11 | 39.2 | 4.45 | 0.152 | 0.528 | 0.0459 | yes | yes |
| cad_9p21 4000kb | kg38_eur | 15,665 | 35 | 8.93 | 0.29 | 30.8 | 9.07 | 0.35 | 0.528 | 0.0508 | yes | yes |
| cad_9p21 10000kb | kg38_eur | 42,518 | 300 | 2,382 | 17.4 | 137 | 2,435 | 17.5 | 1.18 | 0.3 | yes | yes |

## Number of selected SNPs (`--cojo-top-SNPs N`) 

| run | panel | variants in the panel | SNPs selected | GCTA CPU s | cojo_fast CPU s | ratio | GCTA wall s | cojo_fast wall s | GCTA GB | cojo_fast GB | same file | default mode selects the same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ldl_sort1_2mb top1 | kg38_eur | 6,285 | 2 | 6.99 | 0.19 | 36.8 | 7.11 | 0.223 | 0.893 | 0.0771 | yes | yes |
| ldl_sort1_2mb top2 | kg38_eur | 6,285 | 2 | 7.02 | 0.19 | 36.9 | 7.22 | 0.232 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top5 | kg38_eur | 6,285 | 5 | 7.12 | 0.19 | 37.5 | 7.17 | 0.236 | 0.893 | 0.0771 | yes | yes |
| ldl_sort1_2mb top10 | kg38_eur | 6,285 | 10 | 7.31 | 0.2 | 36.6 | 7.44 | 0.247 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top20 | kg38_eur | 6,285 | 20 | 7.86 | 0.21 | 37.4 | 8.01 | 0.265 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top50 | kg38_eur | 6,285 | 50 | 10.4 | 0.28 | 37.1 | 10.6 | 0.335 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top100 | kg38_eur | 6,285 | 100 | 22 | 0.5 | 44.1 | 22.6 | 0.544 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top200 | kg38_eur | 6,285 | 199 | 105 | 1.5 | 69.7 | 106 | 1.54 | 0.893 | 0.0781 | yes | yes |
| ldl_sort1_2mb top400 | kg38_eur | 6,285 | 208 | 168 | 6.62 | 25.4 | 170 | 7.24 | 0.893 | 0.0781 | yes | yes |

## People in the reference panel 

| run | panel | variants in the panel | SNPs selected | GCTA CPU s | cojo_fast CPU s | ratio | GCTA wall s | cojo_fast wall s | GCTA GB | cojo_fast GB | same file | default mode selects the same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ldl_chr22 633 | kg38_eur | 4,481 | 1 | 1.31 | 0.04 | 32.8 | 1.36 | 0.069 | 0.173 | 0.0215 | yes | yes |
| ldl_chr22 3202 | kg38_all | 6,513 | 1 | 7.15 | 0.08 | 89.4 | 7.56 | 0.14 | 0.47 | 0.0293 | yes | yes |
| ldl_chr22 6404 | kg38_all | 6,513 | 1 | 13.4 | 0.1 | 134 | 14 | 0.148 | 0.703 | 0.0332 | yes | yes |
| ldl_chr22 12808 | kg38_all | 6,513 | 1 | 25.9 | 0.13 | 199 | 26.6 | 0.167 | 1.17 | 0.0449 | yes | yes |

## Hard cases by name 

| run | panel | variants in the panel | SNPs selected | GCTA CPU s | cojo_fast CPU s | ratio | GCTA wall s | cojo_fast wall s | GCTA GB | cojo_fast GB | same file | default mode selects the same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| mhc_ldl 9mb | kg38_eur | 70,976 | 32 | 28.9 | 1.12 | 25.8 | 29 | 1.18 | 0.686 | 0.129 | yes | yes |
| mhc_cad 9mb | kg38_eur | 68,283 | 1 | 6.88 | 0.4 | 17.2 | 6.94 | 0.463 | 0.686 | 0.0869 | yes | yes |
| mhc_tg 9mb | kg38_eur | 70,982 | 29 | 27.5 | 1.06 | 26 | 27.7 | 1.13 | 0.686 | 0.126 | yes | yes |
| apoe_ldl 2mb | kg38_eur | 7,975 | 210 | 186 | 5.95 | 31.3 | 187 | 6.05 | 0.303 | 0.0605 | yes | no |
| lpa_cad 2mb | kg38_eur | 8,086 | 33 | 8.06 | 0.24 | 33.6 | 8.12 | 0.315 | 0.686 | 0.0635 | yes | yes |
| apoa5_tg 2mb | kg38_eur | 8,306 | 117 | 41.2 | 1.42 | 29 | 41.5 | 1.5 | 0.558 | 0.0547 | yes | no |
| mhc_ldl 9mb | kg38_all | 85,890 | 37 | 158 | 3.07 | 51.4 | 161 | 4.01 | 1.83 | 0.223 | yes | yes |
| mhc_cad 9mb | kg38_all | 74,546 | 1 | 34.7 | 0.73 | 47.5 | 39.1 | 2.08 | 1.83 | 0.151 | yes | yes |
| mhc_tg 9mb | kg38_all | 85,916 | 29 | 131 | 2.56 | 51.2 | 136 | 3.27 | 1.83 | 0.209 | yes | yes |
| apoe_ldl 2mb | kg38_all | 12,318 | 75 | 67.7 | 1.64 | 41.3 | 69.7 | 2.04 | 0.693 | 0.0537 | yes | no |
| lpa_cad 2mb | kg38_all | 9,070 | 27 | 37.5 | 0.46 | 81.5 | 39.7 | 0.924 | 1.83 | 0.0928 | yes | yes |
| apoa5_tg 2mb | kg38_all | 12,346 | 60 | 57.9 | 1.08 | 53.6 | 59.7 | 1.62 | 1.37 | 0.0791 | yes | no |

## Whole chromosomes (`--cojo-slct`) 

| run | panel | variants in the panel | SNPs selected | GCTA CPU s | cojo_fast CPU s | ratio | GCTA wall s | cojo_fast wall s | GCTA GB | cojo_fast GB | same file | default mode selects the same |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| ldl_chr22 whole | kg38_eur | 145,638 | 101 | 391 | 6.06 | 64.5 | 398 | 6.3 | 0.658 | 0.307 | yes | yes |
| cad_chr22 whole | kg38_eur | 141,355 | 6 | 8 | 0.73 | 11 | 8.15 | 0.811 | 0.195 | 0.153 | yes | yes |
| ldl_chr19 whole | kg38_eur | 242,564 | 104 | 625 | 24 | 26.1 | 641 | 24.5 | 0.793 | 0.44 | yes | no |
| ldl_chr6 whole | kg38_eur | 699,995 | 127 | 1,512 | 17 | 88.7 | 1,544 | 17.5 | 1.43 | 0.999 | yes | no |

## 300 loci of four GWAS, one run each

* Loci run by both: 300. CPU time: GCTA 5,302 s in total, cojo_fast 81.35 s, 65.2 times less. Per locus the ratio is 15.5 at the least, 40.1 in the median and 127 at the most.
* Wall time: GCTA 5,421 s, cojo_fast 103 s.
* Variants per locus that are in the panel: 268 to 25,947, median 3,326. SNPs selected: 0 to 306.
* Peak memory, median: GCTA 0.578 GB, cojo_fast 0.0537 GB.
* Same `.jma.cojo` from GCTA and cojo_fast --exact: 300 of 300. The default mode selects other SNPs in 2.

## The same loci in one call of `cojo_fast batch`, one thread

| loci | GCTA, one run per locus, CPU s | cojo_fast, one run per locus, CPU s | cojo_fast batch CPU s | cojo_fast batch wall s | batch peak GB |
| --- | --- | --- | --- | --- | --- |
| 1 | 2.1 | 0.05 | 0.13 | 0.27 | 0.0364 |
| 10 | 48.02 | 1.23 | 2.45 | 2.76 | 0.594 |
| 30 | 1,819 | 23.15 | 23.38 | 24.49 | 0.721 |
| 100 | 2,133 | 31.33 | 27.45 | 28.99 | 1.04 |
| 300 | 5,302 | 81.35 | 59.02 | 63.12 | 1.15 |

## Totals

* Runs finished by both programs: 347. CPU time: GCTA 14,412 s, cojo_fast 245 s, 58.8 times less. Wall time: 14,705 s and 275 s.
* Same `.jma.cojo` in exact mode: 347 of 347.
* Runs GCTA did not finish: 0.

