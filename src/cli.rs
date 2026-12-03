//! The stock-compatible command line: GCTA's option names, defaults and range checks
//! (main/option.cpp of GCTA 1.95.4). An option of GCTA that is not available here stops the
//! program with a message; nothing is silently ignored.

use crate::fmtg::{atof, atoi};
use crate::run::Opts;

pub struct Parsed {
    pub opts: Opts,
    pub threads: usize,
    /// option lines for the log, in the order given
    pub echo: Vec<String>,
}

/// GCTA options that exist but are not ported, with the reason shown to the user.
const NOT_PORTED: &[(&str, &str)] = &[
    ("--cojo-sblup", "SBLUP is a different analysis; use GCTA for it."),
    (
        "--cojo-backward",
        "GCTA's backward selection reads matrices of the wrong size after the first SNP is removed (erase_B_and_Z returns before the inverses are recomputed when Z does not exist), so its result is undefined.",
    ),
    ("--mbfile", "give one PLINK fileset with --bfile (merge the filesets with plink first)."),
    ("--bfile2", "a second fileset is not supported."),
    ("--update-ref-allele", "not supported; the effect allele is taken from the summary statistics, as in a plain GCTA run."),
    ("--update-freq", "not supported."),
    ("--update-sex", "not supported; sex is read from the .fam file."),
    ("--update-imput-rsq", "not supported."),
    ("--imput-rsq", "not supported."),
    ("--dosage-mach", "dosage input is not supported; use a PLINK binary fileset."),
    ("--dosage-mach-gz", "dosage input is not supported; use a PLINK binary fileset."),
    ("--dosage-beagle", "dosage input is not supported; use a PLINK binary fileset."),
    ("--pfile", "PLINK2 filesets are not read by GCTA's COJO either; convert with plink2 --make-bed."),
    ("--bgen", "BGEN is not read by GCTA's COJO either; convert with plink2 --make-bed."),
    ("--mtcojo-file", "mtCOJO is a different analysis; use GCTA for it."),
    ("--ecojo", "eCOJO is a different analysis; use GCTA for it."),
    ("--make-grm", "cojo_fast only does COJO; use GCTA for everything else."),
    ("--reml", "cojo_fast only does COJO; use GCTA for everything else."),
    ("--fastGWA-mlm", "cojo_fast only does COJO; use GCTA for everything else."),
    ("--gsmr-file", "cojo_fast only does COJO; use GCTA for everything else."),
];

pub fn parse(args: &[String]) -> Result<Parsed, String> {
    let mut o = Opts::default();
    let mut threads = 1usize;
    let mut echo: Vec<String> = Vec::new();
    parse_into(args, &mut o, &mut threads, &mut echo)?;
    if o.bfile.is_empty() {
        return Err("no reference panel: give a PLINK binary fileset with --bfile.".to_string());
    }
    check_analysis(&o)?;
    if o.cojo_file.is_empty() {
        return Err("no summary statistics: give the file with --cojo-file.".to_string());
    }
    Ok(Parsed { opts: o, threads, echo })
}

/// One of the analyses must be asked for.
pub fn check_analysis(o: &Opts) -> Result<(), String> {
    if !(o.slct || o.joint || o.cond.is_some()) {
        return Err("no analysis has been launched by the option(s): give --cojo-slct, --cojo-top-SNPs, --cojo-joint or --cojo-cond.".to_string());
    }
    Ok(())
}

/// The checks GCTA's newer front end makes on repeated options and on --maf and --max-maf
/// before the options are read in order (`Geno::registerOption` in src/Geno.cpp): every word that starts with `--` is an
/// option and the words after it are its values. The messages are GCTA's, as they are.
fn maf_front_end(args: &[String]) -> Result<(), String> {
    // an option given twice stops GCTA, whatever the option is
    let mut seen: std::collections::HashSet<&str> = std::collections::HashSet::new();
    for x in args.iter().filter(|x| x.starts_with("--")) {
        if !seen.insert(x.as_str()) {
            return Err(format!("invalid multiple options: {}", x));
        }
    }
    let values = |key: &str| -> Option<Vec<&String>> {
        let p = args.iter().position(|x| x == key)?;
        Some(args[p + 1..].iter().take_while(|x| !x.starts_with("--")).collect())
    };
    let (mut min_maf, mut max_maf) = (0.0, 0.5);
    if let Some(v) = values("--maf") {
        if v.len() != 1 {
            return Err("GCTA does not support multiple values for --maf currently".to_string());
        }
        if !crate::fmtg::has_number_prefix(v[0]) {
            return Err("invalid value for --maf".to_string());
        }
        min_maf = atof(v[0]);
        if min_maf < 0.0 {
            return Err("value specified for--maf can't be smaller than 0 or larger than 0.5".to_string());
        }
    }
    if let Some(v) = values("--max-maf") {
        if v.len() != 1 {
            return Err(" GCTA does not support multiple values for --maf currently ".to_string());
        }
        if !crate::fmtg::has_number_prefix(v[0]) {
            // GCTA has a message for this ("invalid value for --maf") but does not get there
            return Err("invalid value for --max-maf (GCTA ends with an uncaught exception here).".to_string());
        }
        max_maf = atof(v[0]);
        if max_maf < 0.0 || max_maf > 0.5 {
            return Err("the value specified for --max-maf can't be smaller than 0 or larger than 0.5".to_string());
        }
    }
    if min_maf > max_maf {
        return Err("value specified for --max-maf can't be smaller than that for --min-maf".to_string());
    }
    Ok(())
}

/// Apply GCTA-style options to `o`, in the order given.
pub fn parse_into(args: &[String], o: &mut Opts, threads: &mut usize, echo: &mut Vec<String>) -> Result<(), String> {
    maf_front_end(args)?;
    let n = args.len();
    let mut i = 0;
    // the argument after an option; GCTA reads past the end into two "gcta" sentinels
    let val = |i: &mut usize, opt: &str| -> Result<String, String> {
        *i += 1;
        if *i >= n {
            return Err(format!("option {} needs a value.", opt));
        }
        Ok(args[*i].clone())
    };
    let file = |p: &str| -> Result<(), String> {
        std::fs::File::open(p).map(|_| ()).map_err(|_| format!("cannot open the file [{}] to read.", p))
    };
    while i < n {
        let a = args[i].as_str();
        match a {
            "--thread-num" | "--threads" => {
                let v = atoi(&val(&mut i, a)?);
                echo.push(format!("{} {}", a, v));
                if !(1..=1000).contains(&v) {
                    return Err(format!("\n  {} should be from 1 to 1000.\n", a));
                }
                *threads = v as usize;
            }
            "--bfile" => {
                o.bfile = val(&mut i, a)?;
                echo.push(format!("--bfile {}", o.bfile));
            }
            "--keep" => {
                let v = val(&mut i, a)?;
                echo.push(format!("--keep {}", v));
                file(&v)?;
                o.keep = Some(v);
            }
            "--remove" => {
                let v = val(&mut i, a)?;
                echo.push(format!("--remove {}", v));
                file(&v)?;
                o.remove = Some(v);
            }
            "--chr" => {
                o.chr = atoi(&val(&mut i, a)?);
                echo.push(format!("--chr {}", o.chr));
                if o.chr < 1 || o.chr > 100 {
                    return Err("\n --chr should be within the range from 1 to 100.\n".to_string());
                }
            }
            "--autosome-num" => {
                o.autosome_num = atoi(&val(&mut i, a)?);
                echo.push(format!("--autosome-num {}", o.autosome_num));
                if o.autosome_num < 1 || o.autosome_num > 100 {
                    return Err("\n  invalid number specified after the option --autosome-num.\n".to_string());
                }
            }
            "--autosome" => {
                o.autosome = true;
                echo.push("--autosome".to_string());
            }
            "--extract" => {
                let v = val(&mut i, a)?;
                echo.push(format!("--extract {}", v));
                file(&v)?;
                o.extract = Some(v);
            }
            "--exclude" => {
                let v = val(&mut i, a)?;
                echo.push(format!("--exclude {}", v));
                file(&v)?;
                o.exclude = Some(v);
            }
            "--extract-snp" => {
                let v = val(&mut i, a)?;
                echo.push(format!("--extract-snp {}", v));
                o.extract_snp = Some(v);
            }
            "--extract-region-snp" => {
                let v = val(&mut i, a)?;
                let w = atoi(&val(&mut i, a)?);
                echo.push(format!("--extract-region-snp {} {}Kb", v, w));
                let w = w.saturating_mul(1000);
                if w < 1000 || w as f64 > 1e8 {
                    return Err("\n the second parameter of --extract-region is distance in Kb unit. It should take value between 1 and 1e5.".to_string());
                }
                o.extract_snp = Some(v);
                o.extract_region_wind = w;
            }
            "--extract-region-bp" => {
                let c = atoi(&val(&mut i, a)?);
                let b = atoi(&val(&mut i, a)?);
                let w = atoi(&val(&mut i, a)?);
                echo.push(format!("--extract-region-bp {} {} {}Kb", c, b, w));
                let w = w.saturating_mul(1000);
                if w < 1000 || w as f64 > 1e8 {
                    return Err("\n the second parameter of --extract-region is distance in Kb unit. It should take value between 1 and 1e5.".to_string());
                }
                // GCTA applies this filter only for a chromosome number above 0
                if c > 0 {
                    o.extract_region_bp = Some((c, b, w));
                }
                o.extract_region_wind = w;
            }
            "--exclude-snp" => {
                let v = val(&mut i, a)?;
                echo.push(format!("--exclude-snp {}", v));
                o.exclude_snp = Some(v);
            }
            "--exclude-region-snp" => {
                let v = val(&mut i, a)?;
                let w = atoi(&val(&mut i, a)?);
                echo.push(format!("--exclude-region-snp {}{}Kb", v, w));
                let w = w.saturating_mul(1000);
                if w < 1000 || w as f64 > 1e8 {
                    return Err("\n the second parameter of --exclude-region is distance in Kb unit. It should take value between 1 and 1e5.".to_string());
                }
                o.exclude_snp = Some(v);
                o.exclude_region_wind = w;
            }
            "--exclude-region-bp" => {
                let c = atoi(&val(&mut i, a)?);
                let b = atoi(&val(&mut i, a)?);
                let w = atoi(&val(&mut i, a)?);
                echo.push(format!("--exclude-region-bp {} {} {}Kb", c, b, w));
                let w = w.saturating_mul(1000);
                if w < 1000 || w as f64 > 1e8 {
                    return Err("\n the second parameter of --exclude-region is distance in Kb unit. It should take value between 1 and 1e5.".to_string());
                }
                if c > 0 {
                    o.exclude_region_bp = Some((c, b, w));
                }
                o.exclude_region_wind = w;
            }
            "--maf" => {
                o.maf = atof(&val(&mut i, a)?);
                echo.push(format!("--maf {}", crate::fmtg::fmt_g(o.maf, 6)));
                if o.maf < 0.0 || o.maf > 0.5 {
                    return Err("\n  --maf should be within the range from 0 to 0.5.\n".to_string());
                }
            }
            "--max-maf" => {
                o.max_maf = atof(&val(&mut i, a)?);
                echo.push(format!("--max-maf {}", crate::fmtg::fmt_g(o.max_maf, 6)));
                if o.max_maf <= 0.0 {
                    return Err("\n  --max-maf should be > 0.\n".to_string());
                }
            }
            "--out" => {
                o.out = val(&mut i, a)?;
                echo.push(format!("--out {}", o.out));
            }
            "--cojo-file" => {
                o.cojo_file = val(&mut i, a)?;
                echo.push(format!("--cojo-file {}", o.cojo_file));
                file(&o.cojo_file)?;
            }
            "--cojo-slct" | "--cojo-stepwise" => {
                o.slct = true;
                o.alg = 0;
                echo.push(a.to_string());
            }
            "--cojo-forward" => {
                o.slct = true;
                o.alg = 1;
                echo.push(a.to_string());
            }
            "--cojo-top-SNPs" => {
                o.slct = true;
                let v = atoi(&val(&mut i, a)?);
                echo.push(format!("--cojo-top-SNPs {}", v));
                if !(1..=10000).contains(&v) {
                    return Err("\n --cojo-top-SNPs should be within the range from 1 to 10000.\n".to_string());
                }
                o.top_snps = v as i64;
            }
            "--cojo-actual-geno" => {
                echo.push("--cojo-actual-geno is deprecated currently.".to_string());
            }
            "--cojo-p" => {
                o.p = atof(&val(&mut i, a)?);
                echo.push(format!("--cojo-p {}", crate::fmtg::fmt_g(o.p, 6)));
                if o.p > 0.05 || o.p <= 0.0 {
                    return Err("\n --cojo-p should be within the range from 0 to 0.05.\n".to_string());
                }
            }
            "--restrict-output-pC" => {
                o.out_pc_thresh = atof(&val(&mut i, a)?);
                echo.push(format!("--restrict-output-pC {}", crate::fmtg::fmt_g(o.out_pc_thresh, 6)));
            }
            "--cojo-collinear" => {
                o.collinear = atof(&val(&mut i, a)?);
                echo.push(format!("--cojo-collinear {}", crate::fmtg::fmt_g(o.collinear, 6)));
                if o.collinear > 0.99 || o.collinear < 0.01 {
                    return Err("\n --cojo-collinear should be within the ragne from 0.01 to 0.99.\n".to_string());
                }
            }
            "--cojo-wind" => {
                let v = atoi(&val(&mut i, a)?);
                echo.push(format!("--cojo-wind {}", v));
                if v > 100000 {
                    return Err("\n invalid value for --cojo-wind. Valid range: 100 ~ 100000\n".to_string());
                }
                o.wind = v * 1000;
            }
            "--cojo-joint" => {
                o.joint = true;
                echo.push("--cojo-joint".to_string());
            }
            "--cojo-cond" => {
                let v = val(&mut i, a)?;
                echo.push(format!("--cojo-cond {}", v));
                o.cond = Some(v);
            }
            "--cojo-gc" => {
                o.gc = true;
                // an optional value follows unless the next argument is another option
                if i + 1 < n && !args[i + 1].starts_with("--") {
                    i += 1;
                    o.gc_val = atof(&args[i]);
                    if o.gc_val < 1.0 || o.gc_val > 10.0 {
                        return Err("\n invalid value specified after --cojo-gc.\n".to_string());
                    }
                    echo.push(format!("--cojo-gc {}", args[i]));
                } else {
                    o.gc_val = -1.0;
                    echo.push("--cojo-gc ".to_string());
                }
            }
            "--diff-freq" => {
                o.diff_freq = atof(&val(&mut i, a)?);
                if o.diff_freq < 0.0 || o.diff_freq > 1.0 {
                    return Err("--diff-freq, Invalid threshold used to check allele frequency difference.".to_string());
                }
                echo.push(format!("--diff-freq {}", crate::fmtg::fmt_g(o.diff_freq, 6)));
            }
            // ---- options of cojo_fast that GCTA does not have ----
            "--cojo-fix-cma" => {
                o.cma_rows_aligned = Some(true);
                echo.push("--cojo-fix-cma".to_string());
            }
            "--cma-rows" => {
                let v = val(&mut i, a)?;
                o.cma_rows_aligned = Some(match v.as_str() {
                    "aligned" => true,
                    "shifted" => false,
                    _ => return Err("--cma-rows needs a value: aligned or shifted.".to_string()),
                });
                echo.push(format!("--cma-rows {}", v));
            }
            "--zero-p-ties" => {
                let v = val(&mut i, a)?;
                o.zero_ties_by_chisq = Some(match v.as_str() {
                    "chisq" => true,
                    "first" => false,
                    _ => return Err("--zero-p-ties needs a value: chisq or first.".to_string()),
                });
                echo.push(format!("--zero-p-ties {}", v));
            }
            "--missing-p" => {
                let v = val(&mut i, a)?;
                o.keep_missing_p = Some(match v.as_str() {
                    "keep" => true,
                    "skip" => false,
                    _ => return Err("--missing-p needs a value: keep or skip.".to_string()),
                });
                echo.push(format!("--missing-p {}", v));
            }
            "--exact" | "--gcta-compat" => {
                o.gcta_compat = true;
                echo.push(a.to_string());
            }
            "--precision" => {
                let v = atoi(&val(&mut i, a)?);
                if !(1..=17).contains(&v) {
                    return Err("--precision should be from 1 to 17.".to_string());
                }
                o.precision = v as usize;
                echo.push(format!("--precision {}", v));
            }
            "--quiet" => {
                o.quiet = true;
            }
            _ => {
                if let Some((_, why)) = NOT_PORTED.iter().find(|(name, _)| *name == a) {
                    return Err(format!("the option {} of GCTA is not available in cojo_fast: {}", a, why));
                }
                if a.starts_with("--") {
                    return Err(format!(
                        "the option {} is not available in cojo_fast (it is either not an option of GCTA-COJO or not ported). Run cojo_fast --help for the options.",
                        a
                    ));
                }
                return Err(format!("unexpected argument \"{}\".", a));
            }
        }
        i += 1;
    }
    Ok(())
}

pub const HELP: &str = "\
cojo_fast: conditional and joint analysis of GWAS summary statistics (GCTA-COJO),
with the numbers GCTA gives, much faster.

USAGE
  cojo_fast --bfile PANEL --cojo-file FILE.ma --cojo-slct --out PREFIX [options]
      One run, with GCTA's options and GCTA's output files. Replace `gcta64` by
      `cojo_fast` in an existing command.
  cojo_fast batch --bfile PANEL --jobs JOBS.tsv --out PREFIX [options]
      Many runs on one reference panel in one call (cojo_fast batch --help).
  cojo_fast selftest
      Check this build on this machine: the arithmetic kernels, and three bundled runs
      against the stored output of GCTA 1.95.4.

ANALYSES (GCTA's names; one of them is required)
  --cojo-slct            stepwise model selection of independent signals
  --cojo-top-SNPs N      select N signals (sets the p-value threshold to 0.5), 1 to 10000
  --cojo-joint           joint analysis of all SNPs in the input, no selection
  --cojo-cond FILE       association conditional on the SNPs listed in FILE
  --cojo-stepwise        the same as --cojo-slct
  --cojo-forward         forward selection only

INPUT
  --bfile PREFIX         reference panel, PLINK binary fileset (PREFIX.bed/.bim/.fam);
                         chromosomes must be integers
  --cojo-file FILE       summary statistics, plain text with a header line and the
                         columns SNP A1 A2 freq b se p N (A1 = effect allele, freq = its
                         frequency); SNP must be the variant name of the panel

OPTIONS OF THE ANALYSIS (GCTA's defaults)
  --cojo-p 5e-8          p-value threshold, above 0 and at most 0.05
  --cojo-wind 10000      SNPs further apart than this many kb are taken as unlinked
  --cojo-collinear 0.9   SNPs explained by the selected ones with r2 above this are dropped
  --diff-freq 0.2        drop SNPs whose frequency differs more than this from the panel
  --cojo-gc [VALUE]      genomic control with the given or the estimated inflation factor
  --cojo-actual-geno     accepted and ignored, as in GCTA 1.95.4 (\"deprecated\")
  --restrict-output-pC X only write rows with conditional p below X to the .cma.cojo file

FILTERS ON THE PANEL (applied before the analysis, as in GCTA)
  --chr N                only this chromosome
  --autosome, --autosome-num N
  --extract FILE, --exclude FILE            lists of SNP names
  --extract-snp NAME, --exclude-snp NAME
  --extract-region-snp NAME KB, --exclude-region-snp NAME KB
  --extract-region-bp CHR BP KB, --exclude-region-bp CHR BP KB
  --keep FILE, --remove FILE                lists of samples (family ID, individual ID)
  --maf X, --max-maf X                      minor allele frequency in the panel

OUTPUT
  --out PREFIX           PREFIX.jma.cojo, PREFIX.ldr.cojo, PREFIX.cma.cojo,
                         PREFIX.given.cojo, PREFIX.badsnps, PREFIX.freq.badsnps and
                         PREFIX.log, in GCTA's formats (default: gcta)
  --thread-num N         threads (default 1); the results do not depend on it

NOT IN GCTA
  --exact                reproduce GCTA 1.95.4 byte for byte, also in the three places where
                         cojo_fast corrects it by default. Each correction has a switch of
                         its own, which wins over --exact; each is noted in the log when
                         it changes a result. See docs/GCTA_NOTES.md.
                         (--gcta-compat is the older name of --exact.)
  --zero-p-ties chisq|first
                         when several conditional p-values underflow to 0: take the SNP with
                         the largest conditional chi-square (chisq, the default) or the
                         first of them in panel order (first, as GCTA does)
  --cma-rows aligned|shifted
                         when the last round drops a SNP by the collinearity test: print
                         each .cma.cojo result next to its own SNP (aligned, the default) or
                         shifted by one row (shifted, as GCTA does).
                         (--cojo-fix-cma is the older name of --cma-rows aligned.)
  --missing-p keep|skip  a row of the summary statistics whose p is NA or . : keep it, since
                         p is not used and b and se are given (keep, the default), or skip
                         it (skip, as GCTA does)
  --quiet                no messages on the terminal (they are still written to the log)

EXIT STATUS
  0 = finished (also when no SNP was selected), 1 = stopped with an error GCTA would
  also stop with, 2 = an option or situation cojo_fast does not handle.

Options of GCTA that are not available here stop the program with a message.
";
