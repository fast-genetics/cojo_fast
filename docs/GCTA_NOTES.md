# Things GCTA-COJO does that are worth knowing

Found while porting the COJO code path of GCTA 1.95.4 (`main/joint_meta.cpp`, which is
byte-identical in the source of 1.94.1). Line numbers refer to that file in
<https://github.com/JianYang-Lab/GCTA> at commit `21a0151` (12 October 2026). Each point was
confirmed on the released executables 1.95.4 and 1.94.1, not only read off the source, and
each has a small example that runs on the data bundled with this repository (`tests/data`,
synthetic, made by `tests/make_test_data.py`).

With `--exact`, cojo_fast reproduces GCTA wherever GCTA's output is defined, including
where it is surprising. By default it corrects three of the points below, each with a switch
of its own, and notes in the log when a correction changed something:

| Correction | Point | Improved (default) | As GCTA |
|---|---|---|---|
| Rows of `.cma.cojo` after a SNP is dropped in the last round | 2 | `--cma-rows aligned` | `--cma-rows shifted` |
| Which SNP is selected among conditional p-values of 0 | 5 | `--zero-p-ties chisq` | `--zero-p-ties first` |
| A row of the summary statistics whose p is `NA` or `.` | 11 | `--missing-p keep` | `--missing-p skip` |

`--exact` selects GCTA's behaviour for all three; a named switch wins over it. Every speed-up is
in both modes. Where GCTA's output is not defined (memory
that was never written, point 1), cojo_fast says so in its log and writes the values GCTA
evidently means to write.

## What is reported to GCTA's maintainers

Each point below has a line **Upstream:** that says whether it is reported as an issue in
GCTA's repository, by the organisation's rule (`port-tool`, step 7, "Reporting an error to
the original"): an error is reported when it gives a wrong number or selection without a stop
or a telling warning on input reachable through documented options, or when a documented
feature cannot run at all. `report` means that it meets the rule and is not filed yet;
`reported: <link>` that it is.

Checked on 10 December 2026: commit `21a0151` is still the head of GCTA's default branch
(`main/joint_meta.cpp` was last changed in December 2022), so every point is in the current
source; and none of the nine issues of <https://github.com/JianYang-Lab/GCTA/issues> is about
COJO.

Reported on 15 December 2026: point 2 (JianYang-Lab/GCTA#20), point 5 (JianYang-Lab/GCTA#18)
and point 1 (JianYang-Lab/GCTA#19).

## 1. `.cma.cojo` is not usable after `--cojo-top-SNPs` or `--cojo-p` above 0.001

**Upstream:** reported: <https://github.com/JianYang-Lab/GCTA/issues/19> (15 December 2026).
Three columns of an output file hold other numbers than their headers
say, without a warning, in every run with a documented option (`--cojo-top-SNPs`).

In these two modes the last three columns of `.cma.cojo` (bC, bC_se, pC) do not hold
conditional results. The first rows hold the joint estimates of the selected SNPs (the
content of `.jma.cojo`), printed next to unrelated SNPs, and the rows after them hold
whatever follows in memory.

```bash
cd tests/data
gcta64 --bfile panel --cojo-file gwas.ma --cojo-top-SNPs 3 --out demo
cut -f2,11-13 demo.jma.cojo        # bJ, bJ_se, pJ of the three selected SNPs
cut -f2,11-13 demo.cma.cojo | head # the same three triples in rows 1-3, then garbage
```

Cause: `stepwise_slct` ends with

```cpp
if (_jma_p_cutoff > 1e-3) {                     // line 459
    LOGGER << "Performing backward elimination..." << endl;
    slct_stay(slct, bC, bC_se, pC);             // line 461
}
```

`slct_stay` hands its three arguments to `massoc_joint` as bJ, bJ_se and pJ, which resizes
them to the number of selected SNPs (lines 535-537) and fills them with the joint results.
`massoc_cond_output` (line 369) then reads one element per remaining SNP from vectors that
are only as long as the list of selected SNPs. `--cojo-top-SNPs` sets the threshold to 0.5
(line 247), so it always takes this path.

The files `.jma.cojo` and `.ldr.cojo` are not affected.

cojo_fast: writes the conditional results given the selected SNPs, and a note in the log.
Only the first ten columns of this file can be compared with GCTA.

## 2. `.cma.cojo` rows are shifted after a SNP is dropped in the last round

**Upstream:** reported: <https://github.com/JianYang-Lab/GCTA/issues/20> (15 December 2026).
Conditional results are printed next to another SNP, without a warning,
with the default options.

In the plain `--cojo-slct` the conditional results are computed for all remaining SNPs at
the start of each round. When the best candidate fails the collinearity test, GCTA removes
it from the list of remaining SNPs but not from the three result vectors:

```cpp
pC_buf.erase(pC_buf.begin() + m);               // line 483
remain.erase(remain.begin() + m);               // line 484
```

(`pC_buf` is a copy; `bC`, `bC_se` and `pC` keep their length.) If this happens in the round
that ends the selection, the SNP after the dropped one is printed with the dropped SNP's
result, the next SNP with the result of the one before it, and so on: from the dropped SNP
on, the columns bC, bC_se and pC are shifted down by one row, and by one more row for every
further SNP dropped in that round. The log line "N SNPs filtered by collinearity test are
not included in the output" appears whenever SNPs were dropped in any round; the shift only
happens for those dropped in the last one.

```bash
cd tests/data
gcta64    --bfile panel --cojo-file gwas.ma --cojo-slct --cojo-p 1e-5 --out stock
cojo_fast --bfile panel --cojo-file gwas.ma --cojo-slct --cojo-p 1e-5 --out fixed
paste <(cut -f2,11-13 stock.cma.cojo) <(cut -f2,11-13 fixed.cma.cojo) | sed -n '24,28p'
```

(a run that selects 140 SNPs and drops several hundred; 961 of the 984 rows of GCTA's file
carry the result of another SNP, for example `rs100048` shows bC = 0.00414518, which is the
value of `rs100043`, the SNP printed above it). With `--exact` cojo_fast writes
GCTA's file byte for byte (case `slct_p1e5` of the bundled tests).

On real data this happens at loci with several signals. Of 24 GWAS loci run with
`--cojo-slct --cojo-p 5e-8` on the 1000 Genomes EUR panel and recomputed from the formulas
in R (`validation/check_pieces.R`), two had SNPs dropped by the collinearity test: an HDL
locus on chromosome 12 (13 SNPs selected, 2 dropped) and a gout locus on chromosome 4 (76
selected, 123 dropped). In GCTA's `.cma.cojo` of these two, 392 of 901 and 494 of 7,452
rows have `NA` where the recomputation has a value or the reverse, and bC differs from the
recomputation by a relative difference of up to 94 and 4,900. The file cojo_fast writes
by default agrees with the recomputation in every row as closely as 6 printed digits
allow (largest relative difference 5e-6). So do all files of the other 22 loci, and the
`.jma.cojo` and `.ldr.cojo` of these two.

cojo_fast: writes the aligned rows and notes in the log that GCTA's would be shifted.
`--exact` reproduces the shifted rows (`--exact --cma-rows aligned` aligns them
again). The `.jma.cojo` and `.ldr.cojo` files are the same either way.

How often: in 119 of 4,446 runs on real data in the validation (GWAS loci almost all; one eQTL
region), see [VALIDATION.md](VALIDATION.md#the-two-modes-compared).

## 3. `--cojo-backward` gives wrong results

**Upstream:** not reported: the option is not documented (it is in the source and absent from
GCTA's documentation page), so no user is led to it (decided by the maintainer, 15 December
2026).

```bash
cd tests/data
gcta64 --bfile panel --cojo-file gwas.ma --cojo-joint    --extract joint.txt --out joint
gcta64 --bfile panel --cojo-file gwas.ma --cojo-backward --extract joint.txt --cojo-p 1e-20 --out backward
cut -f2,11-13 joint.jma.cojo backward.jma.cojo
```

After the first SNP is removed, the joint estimates of the SNPs that stay are wrong (for
example a SNP with joint p = 0.07 among the 12 comes out with p = 4e-71 among the 8 that
are kept), and their standard errors are those of other SNPs of the first fit.

Cause: `erase_B_and_Z` returns before it recomputes the two inverse matrices when the
matrix Z does not exist, which is the case in backward selection:

```cpp
if (_Z_N.cols() < 1) return;                    // line 810
...
_B_i = ldlt_B.solve(_B_i).eval();               // line 818, never reached
```

The next `massoc_joint` multiplies the inverse of the previous, larger matrix with the
vectors of the smaller set. The option is not on GCTA's documentation page.

cojo_fast: the option is not ported and stops with a message.

## 4. `--cojo-actual-geno` does nothing

**Upstream:** not reported: behaviour the original states (the run prints that the option is
deprecated).

`main/option.cpp`, lines 881-883: the flag sets `massoc_actual_geno_flag = false` and prints
"--cojo-actual-geno is deprecated currently." The run is the ordinary one. cojo_fast accepts
the option and does the same.

## 5. When p-values underflow, the first SNP in the file wins, not the strongest

**Upstream:** reported: <https://github.com/JianYang-Lab/GCTA/issues/18> (15 December 2026).
Other SNPs are selected than the method selects, without a warning, at
the strongest loci of a large study.

A conditional chi-square above about 1,417 (|z| above 37.6) has a p-value below the
smallest double and is stored as exactly 0. `slct_entry` picks the SNP with the smallest
conditional p-value (`min_element`, line 475), which returns the first of several zeros. At
very strong loci the second and later signals are therefore chosen by position in the
panel, not by strength. (The first SNP of a run is chosen on the chi-square itself, line
405, and is not affected.)

The bundled case `ma_huge_z` shows it: with `--exact` cojo_fast takes the SNPs GCTA
takes, by default a different set.

cojo_fast: among SNPs whose conditional p-value is exactly 0 it takes the one with the
largest conditional chi-square, which is what GCTA's own first step does, and notes in the
log in how many rounds this changed the choice. Every other round is decided as in GCTA,
including the rare tie between equal p-values above 0 (SNPs in perfect LD with identical
summary statistics, whose chi-squares differ only by rounding). `--exact` takes the
first in panel order also among zeros, as GCTA does.

How often: the selected SNPs changed in 8 of 4,446 runs on real data in the validation, at five
loci of the LDL cholesterol and triglyceride GWAS (LDLR, SORT1, APOB, LPL, APOA5), and in no
eQTL region, see [VALIDATION.md](VALIDATION.md#the-two-modes-compared).

## 6. How the summary statistics file is read

**Upstream:** not reported: every item is what GCTA does with a file that is not in the
format its documentation asks for (a missing value, a standard error of 0, an empty line, a
SNP twice, no line break at the end), or is intended. The last row lost without a line break
was weighed on its own: at most one variant, the last of the file, is lost, which changes a
result only where that variant is in a signal analysed; not reported (decided by the
maintainer, 15 December 2026).

`read_metafile` reads the file with C++ stream extraction, with these consequences, all
reproduced by cojo_fast:

* The header line is only checked for having at least seven fields; the columns are taken
  by position: SNP A1 A2 freq b se p N. Extra columns are ignored.
* A row is skipped if b, se, p or N is `NA` or `.`, or if se is the text `0`. A standard
  error written `0.0` is not skipped; its SNP gets an infinite chi-square and is selected.
* The frequency is not checked for being `NA`: it is read with `atof`, which gives 0.
* If the file does not end with a line break, the last row is dropped silently (line 58).
* An empty line in the middle repeats the values of the previous row in the wrong fields
  and usually ends the run with `Error: in line: ""`.
* If a SNP occurs twice, the first row counts.
* A1 is compared with both alleles of the panel after conversion to upper case; A2 is not
  compared with anything.
* The p column is not used: p is recomputed from b and se. The field is never read as a
  number, so a p-value that the table stores as 0 (below the smallest double), or any other
  text, changes nothing; only `NA` and `.` matter, by the rule above (point 11: by default
  cojo_fast keeps such a row). In the batch mode the
  column named by `--p-col` is copied as text into the COJO input and nothing more is done
  with it. The test `the_stored_p_value_decides_nothing` holds both (p set to 0 in every
  row, and `--p-col` pointed at other columns: the same files, in both modes).
* All rows that pass the `NA` checks count towards the phenotypic variance (the median of
  2 f (1-f) N se^2 + ...), also those of SNPs that are not in the panel.

## 7. How the panel is read

**Upstream:** not reported: no wrong result of COJO on a panel sorted by chromosome (the
variants that are not read come after the autosomes), and time is not an error.

* The chromosome in the variant file must be an integer. At the first line where it is not
  (`X`, `chr1`), GCTA stops reading the file without a message and continues with the
  variants read so far (`read_bimfile`, main/data.cpp line 158).
* A variant name that occurred before is renamed to `<name>_<row number>`.
* Samples with missing genotypes are counted as having the mean genotype.
* GCTA does not distinguish founders from non-founders: all samples of the fileset are used.
* For a single region GCTA reads the whole variant file and walks through the whole
  genotype file one byte at a time; on a panel of 15 million variants and 12,000 samples
  that alone takes minutes. This is where most of cojo_fast's speed comes from.

## 8. GCTA 1.94.1 and 1.95.4 differ in one file

On the 130 synthetic bundled cases the two releases write the same `.jma.cojo`, `.ldr.cojo`,
`.cma.cojo` (where it is defined), `.given.cojo` and `.badsnps` files, byte for byte, and
stop with the same messages. They differ in the layout of `.freq.badsnps`:

```
1.94.1:  SNP  A1  A2  RefA  geno_freq  freq
1.95.4:  SNP  summary_A1  summary_A2  summary_A1_freq  geno_A1  geno_A2  geno_A1_freq
```

(the same SNPs and the same two frequencies). cojo_fast writes the layout of 1.95.4.

## 9. Options are checked twice, and the panel is filtered before anything else

**Upstream:** not reported: stops on a malformed command line.

GCTA 1.9x first hands the command line to a newer front end (`src/main.cpp`, `src/Geno.cpp`
and others), which looks at some options, and then to the older parser (`main/option.cpp`),
which runs the analysis. For COJO this means:

* An option given twice stops the run (`invalid multiple options: --maf`), also a flag such
  as `--cojo-slct`.
* `--maf` and `--max-maf` must be numbers between 0 and 0.5 with `--maf` not above
  `--max-maf`; the messages come from the front end (`value specified for --max-maf can't be
  smaller than that for --min-maf`, also for `--maf 0.6` alone). `--max-maf 0` passes the
  front end and stops in the older parser (`--max-maf should be > 0.`).
* `--max-maf` with a value that is not a number ends GCTA with an uncaught C++ exception
  (`terminate called after throwing an instance of 'std::invalid_argument'`, signal 6).
  cojo_fast stops with a message and exit status 2.
* `--maf` and `--max-maf` filter the whole panel before the summary statistics are opened.
  If no variant of the panel is left, the run stops with `no SNP is retained for analysis.`
  whatever the summary statistics are. If variants are left but none of them is in the
  summary statistics, the message is `none of the SNPs in the GWAS summary data can be found
  in the genotype data.`. Variants with one genotype in all samples always pass `--max-maf`.

cojo_fast gives the same messages in these cases (bundled cases `maf_*`, `maxmaf_*`,
`twice_*`). For other invalid command lines (unknown options, missing values, files that do
not exist) both programs stop, with different wording.

## 10. Memory that was never written

**Upstream:** not reported. The first case has no observed wrong result (what GCTA does
there depends on its memory, and no run of the validation reached it); the second needs a
file without a single usable row; in the third the output shows that the run failed
(`nan` in every row), which is not a silent wrong result (decided by the maintainer,
15 December 2026; "the output shows the failure" is one of the reasons of the rule).

Three places read memory that was never written; GCTA's result there depends on what the
memory happens to hold. cojo_fast stops with a message in the first two cases. In the third
it does what GCTA does for every content of that memory where that is determined, and stops
with a message where it is not.

* `slct_entry` (line 475): if every remaining SNP is dropped by the collinearity test
  within one round, `min_element` is applied to an empty vector.
* `read_metafile` (line 90): if no row of the summary statistics is usable, the median of
  an empty vector is taken.
* `init_B` / `insert_B_and_Z` (lines 637-644, 728-732): Eigen's `SimplicialLDLT` stops at
  a pivot that is exactly zero (two identical SNPs in `--cojo-joint` or `--cojo-cond`, or a
  SNP without variance in the panel). GCTA does not look at the status of the
  factorisation; it reads the pivots that were not computed and an inverse that was not
  filled in. Two cases:
  * A pivot before the zero one exists. The test of line 639 (smallest pivot negative, or
    largest over smallest above 900) then fails for every content of the unwritten pivots,
    and the set is rejected as collinear. cojo_fast does the same. This is what happens with
    two identical SNPs, and with a SNP without variance that is not eliminated first.
  * The zero pivot is the first one (a SNP without variance that is eliminated first; always
    so when it is the only SNP). All other pivots are unwritten memory. Where they read as
    zero the test passes (0/0 is not above 900) and GCTA carries on: the results that depend
    on that SNP are `nan`. Where they read as anything else the set is rejected as collinear.
    Examples on the bundled data (`tests/data`, panel `panel_mono`, `--diff-freq 1`):

    | given SNPs | GCTA 1.95.4 and 1.94.1 | the same source built with GCC 8 on this machine |
    |---|---|---|
    | `--cojo-joint --extract`: rs100730, rs100755 (neither has variance) | "collinearity problem" | finishes, `nan` in `.jma.cojo` |
    | `--cojo-cond`: rs100730 alone | finishes, 1,146 rows with `nan` | the same |

    The same happens on real data with a small panel: `--cojo-cond` on two SNPs of which one
    has no carrier among the people of the panel. GCTA finishes and writes `-nan` as the
    conditional effect and p-value of every SNP. cojo_fast stops in this case with exit
    status 2 and the message `the SNP [...] has no variance in the reference panel and comes
    first in the model; GCTA's result is undefined in this case`. Removing the SNP (for
    instance with `--maf`) gives a defined run in both programs.

## 11. A row is skipped for a missing p-value, although the p-value is not used

**Upstream:** not reported: a choice of method (decided by the maintainer, below), not a slip
of GCTA.

`read_metafile` reads the seventh field of a row, p, into its text buffer and leaves the row
out when the field is `NA` or `.`: the test it applies to b, se and N (point 6). The field is
never converted to a number, and nothing is computed from it: p comes from b and se. So a
variant with an effect, a standard error and a sample size is lost for a field that the
analysis does not read. It is then missing from the candidates of the selection, from
`.cma.cojo`, and from the rows whose median gives the phenotypic variance, which enters every
joint and conditional estimate.

This is not a slip of one line: GCTA treats a row with any missing field as missing. Keeping
the row was decided by the maintainer, by the rule that no result depends on a stored
p-value when the effect and its standard error are in the table.

The bundled case `ma_na_mix` shows it. Seven of its rows have b, se and N and a p of `NA` or
`.`:

| `--cojo-slct --cojo-p 1e-6` on `gwas_na_mix.ma` | rows read | phenotypic variance | rows of `.cma.cojo` | pJ of rs100150 |
|---|---:|---:|---:|---:|
| GCTA, and cojo_fast with `--exact` | 1,486 | 1.14952 | 1,465 | 3.03552e-20 |
| cojo_fast by default | 1,493 | 1.14949 | 1,472 | 3.03559e-20 |

The six selected SNPs are the same here; the seven rows appear in `.cma.cojo`, and the
estimates move in the sixth digit with the phenotypic variance.

cojo_fast: by default the row is kept (`--missing-p keep`), and the log says how many were:
`Note: 7 row(s) whose p-value is NA or . were kept: ...`. The column `not_as_gcta` of the
batch table then holds `missing_p_kept`. The result is, file for file, what the exact mode
gives on the same file with a number written into these p fields (the test
`a_row_with_a_missing_p_value_is_kept`). `--exact` or `--missing-p skip` skips the row as
GCTA does, and the log says how many rows were skipped for that reason. A row whose b, se or
N is missing is skipped in both modes. A row that ends after the p field is skipped in both
modes too, since its N is missing.

How often: 1 of the 145 bundled runs (`ma_na_mix`). It is not counted on the public runs of
the validation, whose tables are the GWAS Catalog's and the eQTL Catalogue's, where a row
with an effect and without a p-value is not expected. On 1,200 damaged variants of the
bundled summary statistics (`validation/check_missing_p.py`) the exact mode is the one of
version 2.1.0 in every file, `--missing-p skip` is that version's default, and keeping the
rows is the run with their p filled in ([VALIDATION.md](VALIDATION.md#the-two-modes-compared)).

Since version 2.2.0. Versions 2.0.0 and 2.1.0 skip the row in both modes.
