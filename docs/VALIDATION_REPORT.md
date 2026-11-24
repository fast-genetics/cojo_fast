# Validation report

What was run, what agreed, and what did not. How the jobs are built and compared is in
[VALIDATION.md](VALIDATION.md); what was learned about GCTA is in
[GCTA_NOTES.md](GCTA_NOTES.md). Stock is GCTA 1.95.4 (the executable released on
14 October 2026). All runs were made on CSD3 (University of Cambridge), Ice Lake nodes unless
stated, in November 2026.

## Stock against stock

Before comparing cojo_fast with GCTA, GCTA was compared with itself, to learn how much two
results may differ without anything being wrong. A sample of 4,300 jobs of the campaign
(GTEx genes and GWAS loci on the three panels, every option set and every edge case) was run
seven times. The first run is the reference of the table.

| run | jobs | every file identical | only the undefined columns of `.cma.cojo` differ | other differences |
|---|---:|---:|---:|---:|
| stock again, same partition | 4,300 | 4,165 | 135 | 0 |
| stock with `--thread-num 4` | 4,300 | 4,131 | 135 | 34 |
| stock on Sapphire Rapids | 4,300 | 4,165 | 135 | 0 |
| GCTA 1.94.1 | 4,300 | 2,336 | 69 | 1,895 |
| GCTA's source built here, Eigen 3.4.0 | 4,300 | 3,950 | 135 | 215 |
| GCTA's source built here, Eigen 3.3.7 | 4,300 | 3,950 | 135 | 215 |
| cojo_fast | 4,300 | 4,165 | 135 | 0 |

Every one of the "other differences" has a cause that is not numerical.

* The 34 jobs under `--thread-num 4` are the jobs whose own options already hold
  `--thread-num 4`. GCTA stops when an option is given twice.
* The 1,895 jobs under GCTA 1.94.1 are the jobs that write a `.freq.badsnps` file. The two
  releases lay that file out differently (GCTA_NOTES, point 8). In 66 of them the
  `.cma.cojo` differs as well, in its undefined columns only.
* The 215 jobs under the two builds from source use options that the small driver of that
  build does not know (`--extract-snp`, `--exclude-snp`, the four region options,
  `--autosome`). The two builds agree with each other in all 4,300 jobs.

So GCTA's COJO results do not depend on the run, on the number of threads, on the CPU
generation or on the Eigen version. Its output is byte for byte reproducible, with one
exception. In 135 of the 4,300 jobs (those with `--cojo-top-SNPs` or `--cojo-p` above 0.001)
the last three columns of `.cma.cojo` were different in every one of the repeated runs,
because GCTA prints memory there that it never filled (GCTA_NOTES, point 1).

"Numerical noise" between two correct runs of GCTA is therefore zero, and the standard
applied to cojo_fast is the same. A job agrees if every output file is byte for byte the
file stock wrote and both programs stop with the same message. The single allowance is for
the three undefined columns of `.cma.cojo` in the two modes named above, where the first
ten columns must still be identical.

On the bundled cases (106 at the time of these runs, 130 now) the same holds on one machine
for stock run twice and for stock with the C library told not to use its AVX2 and FMA code.
The cojo_fast container image, which holds a different C library (glibc 2.36 instead of
2.28), gives stock's files in all 130 cases.

## Stock against cojo_fast: the campaign

Every job of the campaign was run with stock GCTA 1.95.4 and with cojo_fast, one process per
job, and every output file was compared.

| job list | jobs | every file identical | only the undefined `.cma.cojo` columns differ | different |
|---|---:|---:|---:|---:|
| GTEx genes, 1000 Genomes EUR | 89,920 | 87,738 | 2,182 | 0 |
| GTEx genes, 1000 Genomes all | 36,491 | 35,293 | 1,198 | 0 |
| GTEx genes, INTERVAL | 15,189 | 14,696 | 493 | 0 |
| GWAS loci, 1000 Genomes EUR | 19,319 | 18,396 | 923 | 0 |
| GWAS loci, 1000 Genomes all | 13,065 | 12,691 | 374 | 0 |
| GWAS loci, INTERVAL | 13,066 | 12,675 | 391 | 0 |
| whole chromosomes, 1000 Genomes EUR | 132 | 132 | 0 | 0 |
| whole chromosomes, 1000 Genomes all | 88 | 88 | 0 | 0 |
| whole chromosomes, INTERVAL | 44 | 44 | 0 | 0 |
| **all** | **187,314** | **181,753** | **5,561** | **0** |

No job differs. The set of selected SNPs, their order and every printed number are the same
in all 187,314 jobs, and where GCTA stops with an error cojo_fast stops with the same
message. The 5,561 jobs of the middle column are the runs with `--cojo-top-SNPs` or
`--cojo-p` above 0.001, in which stock's last three `.cma.cojo` columns are memory it never
filled. Their first ten columns and all other files are identical.

Five jobs needed a second stock run before they could be compared, because stock did not
finish the first time (next section). They are counted above with their second run.

The same per option set (jobs without an edge case):

| option set | jobs | every file identical | only the undefined `.cma.cojo` columns differ | different |
|---|---:|---:|---:|---:|
| actual_geno | 1245 | 1245 | 0 | 0 |
| autosome | 1255 | 1255 | 0 | 0 |
| chr | 1261 | 1261 | 0 | 0 |
| coll01 | 1280 | 1280 | 0 | 0 |
| coll05 | 1269 | 1269 | 0 | 0 |
| coll08 | 1295 | 1295 | 0 | 0 |
| coll095 | 1288 | 1288 | 0 | 0 |
| coll099 | 1279 | 1279 | 0 | 0 |
| combo1 | 1249 | 1249 | 0 | 0 |
| combo2 | 1248 | 1248 | 0 | 0 |
| combo3 | 1214 | 1214 | 0 | 0 |
| combo4 | 1321 | 14 | 1307 | 0 |
| combo5 | 1255 | 1255 | 0 | 0 |
| cond1 | 1260 | 1260 | 0 | 0 |
| cond1_restrict | 1318 | 1318 | 0 | 0 |
| cond1_wind | 1310 | 1310 | 0 | 0 |
| cond2 | 1292 | 1292 | 0 | 0 |
| cond2_coll | 1280 | 1280 | 0 | 0 |
| cond2_gc | 1291 | 1291 | 0 | 0 |
| cond3 | 1183 | 1183 | 0 | 0 |
| cond_ld | 1289 | 1289 | 0 | 0 |
| dfreq002 | 1209 | 1209 | 0 | 0 |
| dfreq005 | 1240 | 1240 | 0 | 0 |
| dfreq01 | 1205 | 1205 | 0 | 0 |
| dfreq05 | 1286 | 1286 | 0 | 0 |
| dfreq1 | 1272 | 1272 | 0 | 0 |
| exclude | 1191 | 1191 | 0 | 0 |
| exclude_region_bp | 1279 | 1279 | 0 | 0 |
| exclude_region_snp | 1340 | 1340 | 0 | 0 |
| exclude_snp | 1262 | 1262 | 0 | 0 |
| extract | 1291 | 1291 | 0 | 0 |
| extract_region_bp | 1220 | 1220 | 0 | 0 |
| extract_region_snp | 1275 | 1275 | 0 | 0 |
| forward | 1268 | 1268 | 0 | 0 |
| gc | 1258 | 1258 | 0 | 0 |
| gc105 | 1350 | 1350 | 0 | 0 |
| gc15 | 1212 | 1212 | 0 | 0 |
| joint_any10 | 1264 | 1264 | 0 | 0 |
| joint_top20 | 1244 | 1244 | 0 | 0 |
| joint_top20_gc | 1267 | 1267 | 0 | 0 |
| joint_top20_wind | 1225 | 1225 | 0 | 0 |
| keep | 1314 | 1314 | 0 | 0 |
| keep_maf | 1299 | 1299 | 0 | 0 |
| maf001 | 1218 | 1218 | 0 | 0 |
| maf005 | 1340 | 1340 | 0 | 0 |
| maf02 | 1235 | 1235 | 0 | 0 |
| maxmaf03 | 1254 | 1254 | 0 | 0 |
| remove | 1219 | 1219 | 0 | 0 |
| restrict_pc | 1238 | 1238 | 0 | 0 |
| slct | 29472 | 29472 | 0 | 0 |
| slct_p | 72720 | 72720 | 0 | 0 |
| slct_p05 | 70 | 1 | 69 | 0 |
| slct_p1e3 | 1315 | 1315 | 0 | 0 |
| slct_p1e4 | 1405 | 1405 | 0 | 0 |
| slct_p1e6 | 1278 | 1278 | 0 | 0 |
| slct_p5e3 | 109 | 2 | 107 | 0 |
| stepwise | 1246 | 1246 | 0 | 0 |
| threads4 | 1256 | 1256 | 0 | 0 |
| top1 | 1311 | 4 | 1307 | 0 |
| top10 | 398 | 5 | 393 | 0 |
| top2 | 1165 | 3 | 1162 | 0 |
| top5 | 1224 | 8 | 1216 | 0 |
| wind100 | 1286 | 1286 | 0 | 0 |
| wind1000 | 1173 | 1173 | 0 | 0 |
| wind20000 | 1242 | 1242 | 0 | 0 |
| wind250 | 1274 | 1274 | 0 | 0 |
| wind500 | 1239 | 1239 | 0 | 0 |

The option sets with undefined columns are `top1` to `top10` (`--cojo-top-SNPs`) and those
with a p-value threshold above 0.001 (`slct_p5e3`, `slct_p05`, `combo4`).

Jobs with an edge case in the summary statistics:

| edge case | jobs | every file identical | only the undefined `.cma.cojo` columns differ | different |
|---|---:|---:|---:|---:|
| allele_bad | 240 | 240 | 0 | 0 |
| allele_swap | 235 | 235 | 0 | 0 |
| blank_line_mid | 251 | 251 | 0 | 0 |
| blank_lines_end | 242 | 242 | 0 | 0 |
| crlf | 228 | 228 | 0 | 0 |
| dup_lead_first | 233 | 233 | 0 | 0 |
| dup_rows | 254 | 254 | 0 | 0 |
| extra_cols | 247 | 247 | 0 | 0 |
| freq_edge | 259 | 259 | 0 | 0 |
| huge_z | 268 | 268 | 0 | 0 |
| lower | 259 | 259 | 0 | 0 |
| n_small | 247 | 247 | 0 | 0 |
| n_vary | 233 | 233 | 0 | 0 |
| na_mix | 256 | 256 | 0 | 0 |
| no_final_newline | 234 | 234 | 0 | 0 |
| notation | 243 | 243 | 0 | 0 |
| se_zero | 240 | 240 | 0 | 0 |
| se_zero_point | 258 | 258 | 0 | 0 |
| short_header | 240 | 240 | 0 | 0 |
| space_sep | 240 | 240 | 0 | 0 |
| tiny1 | 240 | 240 | 0 | 0 |
| tiny10 | 252 | 252 | 0 | 0 |
| tiny2 | 252 | 252 | 0 | 0 |
| tiny3 | 273 | 273 | 0 | 0 |
| tiny5 | 252 | 252 | 0 | 0 |

## The final version, and its default mode

The campaign above was run with the version of cojo_fast that reproduced GCTA in every
respect. The final version corrects two errors of GCTA by default (see
[GCTA_NOTES.md](GCTA_NOTES.md), points 2 and 5): among conditional p-values that underflow to
exactly 0 it selects the SNP with the largest conditional chi-square instead of the first in
panel order, and it prints the conditional results of `.cma.cojo` next to their own SNPs
where GCTA shifts them. `--gcta-compat` turns both off.

The final version (commit `7eda96d`) was run again on all 187,314 jobs, in both modes: batch
mode for the 160,277 jobs it can read from the tables, one process per job for the rest
(edge cases, derived option files, whole chromosomes).

With `--gcta-compat` every job gives stock's files, with the same 5,561 undefined-column
cases as above. (Three whole chromosomes are compared with the second stock run of the next
section.)

In the default mode 185,646 jobs give stock's files and 1,668 do not. Each of the 1,668 has
the note of the correction in its log or, in batch mode, in the column `not_as_gcta`;
the 428 one-process jobs among them were run once more with the screen output kept, to read
the note, and gave the same files.

| runs | GTEx eQTL regions | GWAS loci | whole chromosomes |
|---|---:|---:|---:|
| real summary statistics | 137,278 | 43,596 | 264 |
| ... different selection (ties at p = 0) | 0 | 148 | 15 |
| ... same selection, other `.cma.cojo` rows | 331 | 796 | 87 |
| made-up cases | 4,322 | 1,854 | |
| ... different selection | 151 | 73 | |
| ... same selection, other `.cma.cojo` rows | 47 | 20 | |

The made-up cases with a different selection are almost all `edge_huge_z`, which scales the
effects until p-values underflow. In real data ties at 0 changed the selection at 38 GWAS
loci (trait and window), most of them of the four blood lipid traits of Graham et al. 2021,
one of diastolic blood pressure and one of Alzheimer's disease, and on 15 whole
chromosomes. No GTEx eQTL is strong enough. Where a tie changed one choice, the later rounds
follow another path: in the batch runs concerned the median run selected 57 SNPs, of which
about 34 differ from GCTA's selection (up to 208 in a run of 318). In ten runs the tie
changed the order of the selection but not the final set; eight of them differ in
`.cma.cojo` only, because GCTA first tried, and dropped by the collinearity test, a SNP that
cojo_fast never tries, and that SNP then stays among the remaining SNPs.

A first draft of the correction also broke ties between equal p-values above 0 by the
chi-square. That changed the selection of two GTEx jobs whose candidate SNPs have identical
summary statistics and chi-squares that differ only by rounding, so the final version leaves
such ties in GCTA's order.

## Jobs that stock did not finish at first

Stock was given 30 minutes per region and 3.3 GB of memory per whole chromosome of the
1000 Genomes EUR panel. Five jobs needed more. All five were run again with stock, without
the time limit and with 54 GB, and agree in every file.

| job | SNPs selected | stock | cojo_fast | first stock run |
|---|---:|---:|---:|---|
| GCST90239658, 19:43409992-47409992, INTERVAL, `--cojo-p 5e-8` | 318 | 1,921 s | 23.3 s | over 30 minutes |
| GCST90239652, 4:16027364-20027364, 1000 Genomes EUR, `--cojo-p 1e-3` | 373 | 1,691 s | 15.2 s | over 30 minutes |
| GCST90239658, chromosome 1, 1000 Genomes EUR | 337 | 9,665 s, 5.1 GB | 62 s | out of memory |
| GCST90239658, chromosome 2, 1000 Genomes EUR | 279 | 9,345 s, 5.1 GB | 42 s | out of memory |
| GCST90239658, chromosome 8, 1000 Genomes EUR | 241 | 3,901 s, 4.4 GB | 38 s | out of memory |

One array task of stock ran on a node that was about four times slower than the others
(284 GWAS loci on the panel of all 1000 Genomes samples, 37,812 s where other nodes needed
6,816 s). These jobs were run again elsewhere so that the times of the campaign are fair.
The two sets of stock results are identical, apart from the undefined columns in 9 jobs,
which makes them one more repeat of stock against stock.

## The other ways through cojo_fast

The campaign above runs cojo_fast as GCTA is run, one process per job. The other code paths
were compared with it on the 160,277 jobs that the batch mode can read from the tables by
itself (the plain selections, thresholds, windows, filters and sample lists of the six
region lists and of the noise list. Jobs with an edited `.ma` file or with a list of lead
SNPs are run one by one only). The comparison is on the status, the message, the counts and
the MD5 of every output file of every job (`validation/compare_batch.py`).

| code path | jobs | same as the default batch run |
|---|---:|---:|
| batch mode, 76 threads, against the one-process runs | 160,277 | 160,277 |
| batch mode with the portable kernels (`COJO_FAST_PORTABLE=1`, no AVX2) | 160,277 | 160,277 |
| batch mode without the ranking and the collinearity shortcut (`COJO_FAST_EXHAUSTIVE=1`) | 160,277 | 160,277 |
| batch mode on one thread | 3,561 | 3,561 |

The run without the shortcuts is the important one. In that mode cojo_fast computes every
conditional p-value in every round and inverts every candidate matrix in full, as GCTA does,
so the lazy search and the shortcut of the collinearity test change nothing in any of the
160,277 jobs. The one-thread run was made on the noise list only. With one thread the batch
mode spends its time waiting for the file system (2.4 s of CPU time in 18.6 s of wall time on
24 jobs), and the larger lists would have held a node for many hours without testing
anything new.

The whole batch run of 160,277 jobs took 13 minutes on 76 threads.

## Panels with unusual content

Eleven panels with missing genotypes, duplicated variants, variants without variance,
shuffled variants, duplicated names, 40 samples, chromosome X with sexes, chromosome 24,
lower-case or identical alleles and a non-numeric chromosome code, each cut from six
coronary artery disease loci and run with six option sets (396 jobs).

| result | jobs |
|---|---:|
| every file identical | 329 |
| only the undefined columns of `.cma.cojo` differ (`--cojo-top-SNPs 3`) | 66 |
| not comparable: a variant without variance comes first in the model | 1 |
| different | 0 |

The one job that cannot be compared is `--cojo-cond` on two SNPs of which the first has no
carrier in a panel of 40 samples (the APOE locus). GCTA finishes and writes `-nan`, but
whether it does so depends on memory it did not write (GCTA_NOTES, point 10). cojo_fast
stops with a message.

## Beyond the sixth digit

GCTA prints six significant digits, so two programs could agree in every file and still
take different decisions in a close call. Two checks look past the printed digits. Both use
the reference program, which is GCTA's own source with an option to print 17 digits
(VALIDATION.md).

**Every step of the selection.** On the 4,300 jobs of the noise list, both programs
reported every SNP that entered, every SNP dropped by the collinearity test and every SNP
removed, each with its p-value at 17 digits.

| | jobs |
|---|---:|
| both programs ran, and the lists of steps are identical digit for digit | 3,910 |
| ... with steps after the first SNP (the first SNP is not part of the list) | 937 |
| ... with one selected SNP and no further step | 2,374 |
| ... with no selected SNP | 599 |
| options the reference program's driver does not have | 212 |
| both programs stop with an error | 178 |
| lists of steps differ | 0 |

**The corrected `.cma.cojo`.** Where GCTA's `.cma.cojo` is undefined or shifted
(GCTA_NOTES, points 1 and 2), cojo_fast can write the conditional results GCTA means to
write. There is no stock file for these, so they are compared with GCTA's source after two
small corrections. Of the 111 selection cases of the bundled tests, 92 run in both programs
and are identical at 17 digits in all 92. Eight use options the driver lacks, and eleven
are stopped by GCTA's option checks before any computation.

## The pieces, one by one

For 24 GWAS loci on the 1000 Genomes EUR panel the allele frequencies, the adjusted sample
sizes, the LD correlations, the joint estimates and the conditional estimates were computed
again in R, with dense matrices, R's own chi-square function and genotypes exported by
plink2 (`validation/check_pieces.R`). The loci have about 400 to 7,500 SNPs and 1 to 76
selected SNPs.

| quantity | largest relative difference from the R value over the 24 loci |
|---|---:|
| allele frequency | 4.7e-6 |
| adjusted sample size | 5.0e-6 |
| LD correlation (absolute difference) | 5.0e-7 |
| joint effect, its standard error, its p-value | 3.6e-6, 4.3e-6, 4.0e-6 |
| conditional effect, its standard error, its p-value | 4.9e-6, 4.9e-6, 4.9e-6 |

All of these are the rounding of the files to six digits (at most 5e-6). The conditional
columns are within that bound in 22 loci. In the other two loci (13 and 76 selected SNPs) GCTA's
`.cma.cojo` is the shifted file of GCTA_NOTES, point 2, and 392 and 494 of its rows do not
fit the formulas. With `--cojo-fix-cma` the two loci agree with R as well (4.5e-6 and
4.8e-6, no row out of place). No SNP that the formulas put below the threshold was left
unselected in any locus.

## Which allele the frequencies refer to

A frequency that referred to the other allele would give a wrong `.ma` file that both
programs would read in the same way, so this cannot be seen by comparing them. It was
checked against the panels (`validation/check_freq_allele.py`). For every source and panel,
the SNPs of the jobs were matched by position and alleles, and the source's frequency was
compared with the panel's frequency of the effect allele and of the other allele. A SNP is
informative if the two readings are more than 0.2 apart.

| source | panel | sources | SNPs | correlation with the panel | fits the effect allele | fits the other allele |
|---|---|---:|---:|---|---|---|
| GTEx (eQTL Catalogue) | INTERVAL | 49 | 649,745 | 0.986 to 0.997 | at least 99.99 % | at most 0.01 % |
| GTEx (eQTL Catalogue) | 1000 Genomes EUR | 49 | 656,328 | 0.987 to 0.996 | at least 99.98 % | at most 0.02 % |
| GWAS Catalog | INTERVAL | 12 | 168,433 | 0.985 to 0.9999 | at least 99.6 % | at most 0.10 % |
| GWAS Catalog | 1000 Genomes EUR | 12 | 140,906 | 0.964 to 0.999 | at least 99.0 % | at most 0.56 % |
| GWAS Catalog | 1000 Genomes, all | 12 | 177,521 | 0.905 to 0.960 | at least 96.5 % | at most 0.67 % |

In every one of the 134 combinations the frequency is that of the effect allele. The lower
agreement with the panel of all 1000 Genomes samples is expected, since the GWAS are
European or East Asian and that panel is neither.

## Speed

All times are wall time of one process on one thread unless stated, with both programs run
in turn on the same node, three times each, the fastest run counting. Memory is the peak
resident set size.

**One region, as GCTA is used for a locus** (the panel of one chromosome, the summary
statistics of a window. Ice Lake node, 72 jobs).

| panel | window | SNPs (median) | stock, s | cojo_fast, s | ratio | stock, MB | cojo_fast, MB |
|---|---|---:|---:|---:|---:|---:|---:|
| INTERVAL (11,863 samples) | 200 kb | 890 | 43.8 | 0.11 | 415 | 2,474 | 50 |
| | 1 Mb | 4,738 | 45.6 | 0.16 | 274 | 2,472 | 52 |
| | 2 Mb | 9,448 | 47.9 | 0.24 | 200 | 2,474 | 68 |
| | 4 Mb | 20,026 | 52.7 | 0.39 | 136 | 2,470 | 100 |
| 1000 Genomes, all (3,202) | 200 kb | 709 | 17.3 | 0.13 | 138 | 1,362 | 66 |
| | 1 Mb | 3,946 | 18.7 | 0.16 | 112 | 1,352 | 68 |
| | 2 Mb | 7,640 | 20.6 | 0.20 | 89 | 1,358 | 70 |
| | 4 Mb | 16,095 | 24.0 | 0.29 | 66 | 1,354 | 74 |
| 1000 Genomes EUR (633) | 200 kb | 598 | 3.24 | 0.08 | 38 | 562 | 44 |
| | 1 Mb | 3,440 | 3.36 | 0.09 | 36 | 562 | 45 |
| | 2 Mb | 6,952 | 3.53 | 0.11 | 31 | 557 | 47 |
| | 4 Mb | 14,695 | 4.69 | 0.18 | 26 | 556 | 52 |

Over the 72 jobs stock took 2,011 s and cojo_fast 16 s (ratio 123). Stock's time is almost
flat in the size of the window, because most of it goes into reading the panel of the whole
chromosome. cojo_fast's time on a small region is mostly the time to open the files, so it
varies with the load on the file system. The same 72 jobs on a Sapphire Rapids node at a
busier hour took stock 2,047 s and cojo_fast 45 s (ratio 45), with cojo_fast's CPU time
still at 0.1 to 0.6 s per job.

**GTEx genes at the published cis window** (300 jobs, 1000 Genomes EUR, Ice Lake). Stock
1,043 s, cojo_fast 30 s (ratio 35, per gene 18 to 64).

**One region against a panel that is not split by chromosome** (1 Mb windows, Ice Lake
node, 18 jobs).

| panel | stock, s | cojo_fast, s | ratio | stock, MB | cojo_fast, MB |
|---|---:|---:|---:|---:|---:|
| INTERVAL | 488 | 1.77 | 277 | 6,298 | 998 |
| 1000 Genomes, all | 200 | 2.35 | 84 | 8,605 | 1,373 |
| 1000 Genomes EUR | 38.4 | 1.50 | 26 | 5,520 | 882 |

**Whole chromosomes with `--cojo-slct`** (Ice Lake node). GCTA gains nothing from more
threads in COJO, so one column is enough for stock.

| panel | chromosome | SNPs | stock, s | cojo_fast 1 thread, s | 8 threads, s | ratio, 1 thread | ratio, 8 threads | stock, MB | cojo_fast, MB |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| INTERVAL | 10 | 686,128 | 664 | 10.2 | 3.9 | 65 | 170 | 2,850 | 2,504 |
| INTERVAL | 22 | 183,096 | 119 | 2.84 | 1.07 | 42 | 111 | 805 | 671 |
| 1000 Genomes, all | 10 | 567,346 | 1,000 | 7.84 | 5.12 | 128 | 195 | 1,707 | 942 |
| 1000 Genomes, all | 22 | 152,635 | 75.8 | 1.56 | 0.87 | 49 | 87 | 483 | 259 |
| 1000 Genomes EUR | 1 | 792,353 | 107 | 4.42 | 3.95 | 24 | 27 | 982 | 745 |
| 1000 Genomes EUR | 10 | 523,189 | 34.0 | 2.61 | 2.33 | 13 | 15 | 631 | 544 |
| 1000 Genomes EUR | 22 | 141,355 | 6.8 | 0.73 | 0.58 | 9 | 12 | 201 | 156 |

The `.jma.cojo` is the same file for both programs in every one of the 469 benchmark jobs.

**The whole campaign.** Wall time of one process per job, summed over the jobs of the campaign. These are the
times of the validation runs on shared nodes, not a controlled benchmark, and the ratio of a
list depends on how busy the file system was when cojo_fast ran.

| job list | jobs | stock, CPU hours | cojo_fast, CPU hours | ratio |
|---|---:|---:|---:|---:|
| GTEx genes, 1000 Genomes EUR | 89,920 | 173.1 | 3.53 | 49 |
| GTEx genes, 1000 Genomes all | 36,491 | 232.1 | 2.19 | 106 |
| GTEx genes, INTERVAL | 15,189 | 210.1 | 1.00 | 211 |
| GWAS loci, 1000 Genomes EUR | 19,319 | 41.8 | 1.18 | 35 |
| GWAS loci, 1000 Genomes all | 13,065 | 103.4 | 0.92 | 112 |
| GWAS loci, INTERVAL | 13,066 | 189.0 | 0.93 | 204 |
| whole chromosomes, 1000 Genomes EUR | 132 | 53.1 | 0.35 | 152 |
| whole chromosomes, 1000 Genomes all | 88 | 11.2 | 0.12 | 90 |
| whole chromosomes, INTERVAL | 44 | 6.4 | 0.11 | 56 |
| **all** | **187,314** | **1,020** | **10.3** | **99** |

In batch mode the 160,277 jobs that it can read by itself took 13 minutes of wall time on
one node with 76 threads (about 16 CPU hours if every thread is counted in full).

## What remains different

With `--gcta-compat`, nothing in the results. In the default mode, the two corrections
above (1,668 jobs of the campaign). The differences that are known and intended in both
modes:

* The last three columns of `.cma.cojo` after `--cojo-top-SNPs` or `--cojo-p` above 0.001,
  where stock prints unwritten memory and cojo_fast prints the conditional results (5,561
  jobs of the campaign, 135 of the noise list, 66 of the edge panels).
* A variant without variance that comes first in the model. Stock's result depends on
  unwritten memory, cojo_fast stops with a message (1 job of the edge panels, none in the
  campaign).
* The `.log` file and the text on the screen are not GCTA's word for word. Error messages
  that GCTA prints for the COJO analysis itself are the same and were compared. The wording
  for an invalid option value follows GCTA's but was compared on the bundled cases only.

## Compute

All SLURM jobs of the project together used about 1,800 CPU hours on CSD3, of which stock
GCTA took about 1,260 (campaign and stock-against-stock runs) and cojo_fast in all its modes
about 400, most of that as whole nodes held for an hour at a time. The run of the final
version in both modes took another 44 CPU hours.
