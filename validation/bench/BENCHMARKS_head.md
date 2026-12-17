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

