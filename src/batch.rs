//! Batch mode: many COJO runs in one call.
//!
//! Every job is exactly one stock-compatible run (the same code as `cojo_fast --bfile ...`),
//! so a job gives the files GCTA gives for the same input and options. What the batch mode
//! adds is the bookkeeping around the runs: the reference panel is read once and shared, the
//! summary statistics of a job can be cut out of a tabix-indexed table (turned into the text
//! of a .ma file in memory, which `--write-ma` saves), jobs run in parallel, and the results
//! go to a few combined tables instead of several files per job.

use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;
use std::fs::File;
use std::io::Write as _;
use std::sync::{Arc, Mutex};
use std::time::Instant;

use md5::{Digest, Md5};
use rayon::prelude::*;

use crate::cli;
use crate::panel::{read_file, to_upper};
use crate::run::{run_job, JobResult, Log, Opts, PanelBase};
use fast_tabix::{first_line, Tbi};

pub const HELP: &str = "\
cojo_fast batch: many COJO runs on shared reference panels in one call.

USAGE
  cojo_fast batch --jobs JOBS.tsv --out PREFIX [--bfile PANEL] [--threads N]
                  [table options] [output options] [GCTA options applied to every job]

Every job is one run of GCTA-COJO: same options, same results as
`cojo_fast --bfile PANEL --cojo-file FILE.ma ...` and as GCTA itself.

JOBS.tsv  tab-separated with a header line. Columns (others are ignored):
  job_id      required, unique
  ma          a COJO input file (SNP A1 A2 freq b se p N), or instead of it:
  chr start end   a window (1-based, inclusive) of a tabix-indexed table of summary
              statistics, given by the column `sumstats` or by --sumstats
  phenotype   only rows of the table with this value in the phenotype column (for
              molecular QTL tables that hold many genes); optional
  options     GCTA options of this job, e.g. \"--cojo-slct --cojo-p 1e-5\"; they are added
              to the options given on the command line; optional
  bfile       reference panel of this job (default: --bfile); optional
  format      table format of this job (default: --format); optional

TABLE OPTIONS (for jobs that give chr, start, end)
  --sumstats FILE        bgzip-compressed, tabix-indexed table with a header line
  --format NAME          gwas-ssf (default): GWAS Catalog summary statistics format, columns
                           chromosome base_pair_location effect_allele other_allele beta
                           standard_error effect_allele_frequency p_value n
                         eqtl-catalogue: eQTL Catalogue tables (chromosome position ref alt
                           beta se pvalue ac an molecular_trait_id); the effect allele is
                           alt, its frequency ac / an, the sample size an / 2
  --chr-col --pos-col --a1-col --a2-col --beta-col --se-col --p-col
  --freq-col | --ac-col and --an-col     frequency of the effect allele (a1), or its count
                                         and the number of alleles
  --n-col NAME | --n VALUE               sample size per row, or one value for all rows
  --phenotype-col NAME
  A row is matched to the panel by chromosome, position and the pair of alleles (either
  order) and gets the name of the panel variant; other rows stay in the input, as they
  count towards the phenotypic variance. Rows without a frequency (NA) are left out.
  beta must be the effect of a1 and the frequency that of a1: GCTA cannot check this.

OUTPUT (PREFIX.*)
  PREFIX.jobs.tsv        one row per job: status, counts, time, GCTA's error message if any
                         (jobs that share a read of a table are written together, so
                         the order of the rows can differ from the job list)
  PREFIX.jma.tsv         the selected SNPs of all jobs (GCTA's .jma.cojo columns after job_id)
  PREFIX.cma.tsv.gz      with --cma: the conditional results (.cma.cojo columns after job_id)
  PREFIX.ldr.tsv         with --ldr: LD between the selected SNPs (job_id, SNP1, SNP2, r)
  --stock-files DIR      also write GCTA's own files per job: DIR/<job_id>.jma.cojo, ... (a file
                         that cannot be written makes the job an error)
  --write-ma DIR         save the COJO input built from a table: DIR/<job_id>.ma
  --digest               add the MD5 of every GCTA-format file to PREFIX.jobs.tsv
  --resume               skip the jobs that PREFIX.jobs.tsv already lists and append; the combined
                         files are first cut back to those jobs, so they equal an uninterrupted
                         run's (a stopped batch of version 2.2.1 or older is refused)

  --threads N            jobs run in parallel (default 1); results do not depend on it

status in PREFIX.jobs.tsv: ok (n_selected tells whether any signal was selected) or error
(message holds what GCTA would print). not_as_gcta: - if the files are GCTA 1.95.4's, else
zero_p_choice (a different SNP selected among conditional p-values of 0), cma_aligned
(the .cma.cojo rows GCTA shifts, aligned) and/or missing_p_kept (rows whose p is NA or .
were kept; GCTA skips them); --exact turns the three corrections off.
Exit status: 0 = all jobs ran, 1 = some jobs ended with an error, 2 = bad arguments, an output
directory that cannot be written, or a batch that --resume cannot continue.
";

#[derive(Clone)]
enum FreqSpec {
    Col(String),
    AcAn(String, String),
}

#[derive(Clone)]
enum NSpec {
    Col(String),
    Fixed(String),
    HalfOf(String),
}

#[derive(Clone)]
struct TableFormat {
    chr: String,
    pos: String,
    a1: String,
    a2: String,
    beta: String,
    se: String,
    p: String,
    freq: FreqSpec,
    n: NSpec,
    pheno: Option<String>,
}

impl TableFormat {
    fn preset(name: &str) -> Result<TableFormat, String> {
        match name {
            "gwas-ssf" => Ok(TableFormat {
                chr: "chromosome".into(),
                pos: "base_pair_location".into(),
                a1: "effect_allele".into(),
                a2: "other_allele".into(),
                beta: "beta".into(),
                se: "standard_error".into(),
                p: "p_value".into(),
                freq: FreqSpec::Col("effect_allele_frequency".into()),
                n: NSpec::Col("n".into()),
                pheno: None,
            }),
            "eqtl-catalogue" => Ok(TableFormat {
                chr: "chromosome".into(),
                pos: "position".into(),
                a1: "alt".into(),
                a2: "ref".into(),
                beta: "beta".into(),
                se: "se".into(),
                p: "pvalue".into(),
                freq: FreqSpec::AcAn("ac".into(), "an".into()),
                n: NSpec::HalfOf("an".into()),
                pheno: Some("molecular_trait_id".into()),
            }),
            _ => Err(format!("unknown table format \"{}\" (gwas-ssf or eqtl-catalogue).", name)),
        }
    }
}

struct Table {
    file: File,
    tbi: Tbi,
    col: HashMap<String, usize>,
}

/// A float as text that reads back as the same number.
fn fmt_roundtrip(x: f64) -> String {
    format!("{:?}", x)
}

/// The text of the .ma file of a window of a table (see HELP for the rules).
fn build_ma(base: &PanelBase, t: &Table, f: &TableFormat, chr: &str, start: u64, end: u64, pheno: Option<&str>, path: &str, pre: Option<&PreRead>) -> Result<Vec<u8>, String> {
    let _t = crate::prof::time(1);
    let c = |name: &str| -> Result<usize, String> { t.col.get(name).copied().ok_or_else(|| format!("{}: no column \"{}\"", path, name)) };
    let (c_pos, c_a1, c_a2, c_b, c_se, c_p) = (c(&f.pos)?, c(&f.a1)?, c(&f.a2)?, c(&f.beta)?, c(&f.se)?, c(&f.p)?);
    enum Fq {
        Col(usize),
        AcAn(usize, usize),
    }
    enum Nn {
        Col(usize),
        Fixed(String),
        HalfOf(usize),
    }
    let fq = match &f.freq {
        FreqSpec::Col(n) => Fq::Col(c(n)?),
        FreqSpec::AcAn(a, b) => Fq::AcAn(c(a)?, c(b)?),
    };
    let nn = match &f.n {
        NSpec::Col(n) => Nn::Col(c(n)?),
        NSpec::Fixed(v) => Nn::Fixed(v.clone()),
        NSpec::HalfOf(n) => Nn::HalfOf(c(n)?),
    };
    let c_ph = match (&f.pheno, pheno) {
        (Some(n), Some(_)) => Some(c(n)?),
        (None, Some(_)) => return Err("the job names a phenotype but the table format has no phenotype column (--phenotype-col).".to_string()),
        _ => None,
    };
    let chr_bare = chr.strip_prefix("chr").unwrap_or(chr);
    let chr_int: i32 = chr_bare.parse().map_err(|_| format!("chromosome \"{}\" is not a number.", chr))?;
    // the rows of the window: read now, or taken from a read shared with other jobs
    let own: Vec<Vec<u8>>;
    let lines: Vec<&[u8]> = match pre {
        Some(pr) => pr.lines_of(pheno),
        None => {
            own = t.tbi.query(&t.file, chr, start, end)?;
            own.iter().map(|l| l.as_slice()).collect()
        }
    };
    let mut out: Vec<u8> = Vec::with_capacity(lines.len() * 48 + 64);
    out.extend_from_slice(b"SNP\tA1\tA2\tfreq\tb\tse\tp\tN\n");
    let mut first = true;
    let mut up1: Vec<u8> = Vec::new();
    let mut up2: Vec<u8> = Vec::new();
    let mut fields: Vec<&[u8]> = Vec::new();
    for &line in &lines {
        fields.clear();
        fields.extend(line.split(|&b| b == b'\t'));
        let get = |k: usize| -> &[u8] { fields.get(k).copied().unwrap_or(b"") };
        if let (Some(k), Some(want)) = (c_ph, pheno) {
            if get(k) != want.as_bytes() {
                continue;
            }
        }
        let freq_txt: String = match &fq {
            Fq::Col(k) => {
                let v = get(*k);
                if v == b"NA" || v.is_empty() {
                    continue;
                }
                String::from_utf8_lossy(v).into_owned()
            }
            Fq::AcAn(a, b) => {
                let ac: f64 = std::str::from_utf8(get(*a)).ok().and_then(|s| s.trim().parse().ok()).ok_or("an allele count in the table is not a number")?;
                let an: f64 = std::str::from_utf8(get(*b)).ok().and_then(|s| s.trim().parse().ok()).ok_or("an allele number in the table is not a number")?;
                fmt_roundtrip(ac / an)
            }
        };
        let pos: i64 = std::str::from_utf8(get(c_pos)).ok().and_then(|s| s.parse().ok()).ok_or("a position in the table is not an integer")?;
        if pos < start as i64 || pos > end as i64 {
            continue; // a shared read covers more than this job's window
        }
        let (a1, a2) = (get(c_a1), get(c_a2));
        up1.clear();
        up1.extend_from_slice(a1);
        to_upper(&mut up1);
        up2.clear();
        up2.extend_from_slice(a2);
        to_upper(&mut up2);
        if !first {
            out.push(b'\n');
        }
        first = false;
        match i32::try_from(pos).ok().and_then(|p| base.find_by_position(chr_int, p, &up1, &up2)) {
            Some(i) => out.extend_from_slice(base.bim.name.get(i)),
            None => {
                out.extend_from_slice(format!("chr{}:{}:", chr, pos).as_bytes());
                out.extend_from_slice(a2);
                out.push(b':');
                out.extend_from_slice(a1);
            }
        }
        for v in [a1, a2, freq_txt.as_bytes(), get(c_b), get(c_se), get(c_p)] {
            out.push(b'\t');
            out.extend_from_slice(v);
        }
        out.push(b'\t');
        match &nn {
            Nn::Col(k) => out.extend_from_slice(get(*k)),
            Nn::Fixed(v) => out.extend_from_slice(v.as_bytes()),
            Nn::HalfOf(k) => {
                let an: f64 = std::str::from_utf8(get(*k)).ok().and_then(|s| s.trim().parse().ok()).ok_or("an allele number in the table is not a number")?;
                let half = an / 2.0;
                if half == half.trunc() && half.abs() < 9e15 {
                    out.extend_from_slice(format!("{}", half as i64).as_bytes());
                } else {
                    out.extend_from_slice(fmt_roundtrip(half).as_bytes());
                }
            }
        }
    }
    out.push(b'\n');
    Ok(out)
}

fn md5_hex(data: &[u8]) -> String {
    let mut h = Md5::new();
    h.update(data);
    let d = h.finalize();
    let mut s = String::with_capacity(32);
    for b in d {
        let _ = write!(s, "{:02x}", b);
    }
    s
}

/// MD5 of the first ten columns of every line of a .cma.cojo file (the columns that do not
/// depend on the conditional results).
fn cma_head_md5(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for (k, line) in text.split('\n').enumerate() {
        if k > 0 {
            out.push('\n');
        }
        let mut n = 0;
        let mut end = line.len();
        for (i, ch) in line.bytes().enumerate() {
            if ch == b'\t' {
                n += 1;
                if n == 10 {
                    end = i;
                    break;
                }
            }
        }
        out.push_str(&line[..end]);
    }
    md5_hex(out.as_bytes())
}

/// The rows of a table region read once for several jobs (same table, same chromosome,
/// overlapping windows): by phenotype for tables that have one.
struct PreRead {
    lines: Vec<Vec<u8>>,
    by_pheno: Option<HashMap<Vec<u8>, Vec<u32>>>,
}

impl PreRead {
    fn lines_of(&self, pheno: Option<&str>) -> Vec<&[u8]> {
        match (&self.by_pheno, pheno) {
            (Some(m), Some(p)) => match m.get(p.as_bytes()) {
                Some(idx) => idx.iter().map(|&i| self.lines[i as usize].as_slice()).collect(),
                None => Vec::new(),
            },
            _ => self.lines.iter().map(|l| l.as_slice()).collect(),
        }
    }
}

/// Read the union window of a group of jobs, keeping only the rows of their phenotypes.
fn pre_read(t: &Table, f: &TableFormat, chr: &str, start: u64, end: u64, phenos: &HashSet<Vec<u8>>, path: &str) -> Result<PreRead, String> {
    let _t = crate::prof::time(1);
    let Some(name) = &f.pheno else {
        return Ok(PreRead { lines: t.tbi.query(&t.file, chr, start, end)?, by_pheno: None });
    };
    let c_ph = *t.col.get(name).ok_or_else(|| format!("{}: no column \"{}\"", path, name))?;
    let field = |line: &[u8]| -> Option<(usize, usize)> {
        let mut k = 0;
        let mut s = 0;
        for (i, &b) in line.iter().enumerate() {
            if b == b'\t' {
                if k == c_ph {
                    return Some((s, i));
                }
                k += 1;
                s = i + 1;
            }
        }
        if k == c_ph {
            Some((s, line.len()))
        } else {
            None
        }
    };
    let lines = t.tbi.query_with(&t.file, chr, start, end, |line| match field(line) {
        Some((a, b)) => phenos.contains(&line[a..b]),
        None => false,
    })?;
    let mut by: HashMap<Vec<u8>, Vec<u32>> = HashMap::new();
    for (i, line) in lines.iter().enumerate() {
        if let Some((a, b)) = field(line) {
            by.entry(line[a..b].to_vec()).or_default().push(i as u32);
        }
    }
    Ok(PreRead { lines, by_pheno: Some(by) })
}

struct Job {
    id: String,
    ma: Option<String>,
    chr: String,
    start: u64,
    end: u64,
    sumstats: Option<String>,
    pheno: Option<String>,
    options: String,
    bfile: Option<String>,
    format: Option<String>,
}

/// Split an option string at white space; single and double quotes group.
fn split_options(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut quote: Option<char> = None;
    let mut any = false;
    for ch in s.chars() {
        match quote {
            Some(q) => {
                if ch == q {
                    quote = None;
                } else {
                    cur.push(ch);
                }
            }
            None => {
                if ch == '"' || ch == '\'' {
                    quote = Some(ch);
                    any = true;
                } else if ch.is_whitespace() {
                    if any || !cur.is_empty() {
                        out.push(std::mem::take(&mut cur));
                        any = false;
                    }
                } else {
                    cur.push(ch);
                }
            }
        }
    }
    if any || !cur.is_empty() {
        out.push(cur);
    }
    out
}

struct Shared {
    panels: Mutex<HashMap<String, Arc<PanelBase>>>,
    tables: Mutex<HashMap<String, Arc<Table>>>,
}

impl Shared {
    fn panel(&self, bfile: &str) -> Result<Arc<PanelBase>, String> {
        // the lock is held while a panel loads, so that it is loaded once
        let mut g = self.panels.lock().unwrap();
        if let Some(p) = g.get(bfile) {
            return Ok(p.clone());
        }
        let p = Arc::new(PanelBase::load(bfile)?);
        g.insert(bfile.to_string(), p.clone());
        Ok(p)
    }
    fn table(&self, path: &str) -> Result<Arc<Table>, String> {
        let mut g = self.tables.lock().unwrap();
        if let Some(t) = g.get(path) {
            return Ok(t.clone());
        }
        let tbi = Tbi::load(path)?;
        let file = File::open(path).map_err(|e| format!("cannot open {}: {}", path, e))?;
        let header = first_line(path)?;
        let col: HashMap<String, usize> = header.split('\t').enumerate().map(|(i, h)| (h.trim_start_matches('#').to_string(), i)).collect();
        let t = Arc::new(Table { file, tbi, col });
        g.insert(path.to_string(), t.clone());
        Ok(t)
    }
}

/// What a finished job contributes to the outputs.
struct Done {
    row: String,
    jma: String,
    cma: String,
    ldr: String,
    failed: bool,
}

struct Config {
    defaults: Vec<String>,
    bfile: Option<String>,
    sumstats: Option<String>,
    format: TableFormat,
    format_name: String,
    overrides: Vec<(String, String)>,
    want_cma: bool,
    want_ldr: bool,
    digest: bool,
    stock_dir: Option<String>,
    ma_dir: Option<String>,
}

fn apply_overrides(f: &mut TableFormat, ov: &[(String, String)]) -> Result<(), String> {
    let mut ac: Option<String> = None;
    let mut an: Option<String> = None;
    for (k, v) in ov {
        match k.as_str() {
            "--chr-col" => f.chr = v.clone(),
            "--pos-col" => f.pos = v.clone(),
            "--a1-col" => f.a1 = v.clone(),
            "--a2-col" => f.a2 = v.clone(),
            "--beta-col" => f.beta = v.clone(),
            "--se-col" => f.se = v.clone(),
            "--p-col" => f.p = v.clone(),
            "--freq-col" => f.freq = FreqSpec::Col(v.clone()),
            "--ac-col" => ac = Some(v.clone()),
            "--an-col" => an = Some(v.clone()),
            "--n-col" => f.n = NSpec::Col(v.clone()),
            "--n" => f.n = NSpec::Fixed(v.clone()),
            "--phenotype-col" => f.pheno = Some(v.clone()),
            _ => {}
        }
    }
    match (ac, an) {
        (Some(a), Some(b)) => f.freq = FreqSpec::AcAn(a, b),
        (None, None) => {}
        _ => return Err("--ac-col and --an-col go together.".to_string()),
    }
    Ok(())
}

fn run_one(job: &Job, cfg: &Config, shared: &Shared, pre: Option<&PreRead>) -> Done {
    let t0 = Instant::now();
    let mut res = JobResult::default();
    let mut ma_md5 = String::from("-");
    let mut ma_rows: Option<usize> = None;
    let mut log = Log { lines: Vec::new(), quiet: true };
    let outcome: Result<(), String> = (|| {
        let mut o = Opts::default();
        let mut threads = 1usize;
        let mut echo = Vec::new();
        let mut tokens = cfg.defaults.clone();
        tokens.extend(split_options(&job.options));
        cli::parse_into(&tokens, &mut o, &mut threads, &mut echo)?;
        cli::check_analysis(&o)?;
        o.quiet = true;
        if !(cfg.want_cma || cfg.digest || cfg.stock_dir.is_some()) {
            o.want_cma = false;
        }
        let bfile = job.bfile.clone().or_else(|| cfg.bfile.clone()).ok_or("no reference panel: give --bfile or a bfile column.")?;
        o.bfile = bfile.clone();
        o.out = "run".to_string();
        let base = shared.panel(&bfile)?;
        let (ma, ma_name): (Vec<u8>, String) = match &job.ma {
            Some(p) => (read_file(p)?, p.clone()),
            None => {
                let path = job.sumstats.clone().or_else(|| cfg.sumstats.clone()).ok_or("the job has neither a ma file nor a table: give --sumstats or a sumstats column.")?;
                let table = shared.table(&path)?;
                let fmt = match &job.format {
                    Some(n) if *n != cfg.format_name => {
                        let mut f = TableFormat::preset(n)?;
                        apply_overrides(&mut f, &cfg.overrides)?;
                        f
                    }
                    _ => cfg.format.clone(),
                };
                let ma = build_ma(&base, &table, &fmt, &job.chr, job.start, job.end, job.pheno.as_deref(), &path, pre)?;
                if let Some(d) = &cfg.ma_dir {
                    crate::run::write_file(&format!("{}/{}.ma", d, job.id), &ma)?;
                }
                (ma, "run.ma".to_string())
            }
        };
        if cfg.digest {
            ma_md5 = md5_hex(&ma);
        }
        ma_rows = Some(memchr::memchr_iter(b'\n', &ma).count().saturating_sub(1));
        o.cojo_file = ma_name.clone();
        res = run_job(&base, &o, &ma, &ma_name, &mut log);
        Ok(())
    })();
    if let Err(e) = outcome {
        res.error = Some(e);
    }
    // GCTA's own files per job: a write that fails is an error of the job, never a silent gap
    if let Some(d) = &cfg.stock_dir {
        let out = &res.out;
        let mut errs: Vec<String> = Vec::new();
        let mut w = |ext: &str, t: &Option<String>| {
            if let Some(s) = t {
                if let Err(e) = write_stock(&format!("{}/{}.{}", d, job.id, ext), s.as_bytes()) {
                    errs.push(e);
                }
            }
        };
        w("jma.cojo", &out.jma);
        w("ldr.cojo", &out.ldr);
        w("cma.cojo", &out.cma);
        w("given.cojo", &out.given);
        w("badsnps", &res.badsnps);
        w("freq.badsnps", &res.freq_badsnps);
        if let Err(e) = write_stock(&format!("{}/{}.log", d, job.id), (log.lines.join("\n") + "\n").as_bytes()) {
            errs.push(e);
        }
        if res.error.is_none() && !errs.is_empty() {
            let more = if errs.len() > 1 { format!(" ({} more files failed)", errs.len() - 1) } else { String::new() };
            res.error = Some(format!("{}{}", errs[0], more));
        }
    }
    let mut failed = false;
    let mut status = "ok";
    let mut message = String::from("-");
    if let Some(e) = &res.error {
        failed = true;
        status = "error";
        message = format!("Error: {}", e).lines().next().unwrap_or("").replace('\t', " ");
    }
    let out = &res.out;
    let n_sel = match &out.jma {
        Some(_) => out.n_selected.to_string(),
        None => {
            if failed {
                "-".to_string()
            } else {
                "0".to_string()
            }
        }
    };
    let mut row = format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{}\t{}",
        job.id,
        status,
        ma_rows.map(|x| x.to_string()).unwrap_or_else(|| "-".into()),
        res.n_rows,
        res.n_matched,
        n_sel,
        t0.elapsed().as_secs_f64(),
        message,
        if out.not_as_gcta.is_empty() { "-".to_string() } else { out.not_as_gcta.join(",") }
    );
    if cfg.digest {
        let h = |t: &Option<String>| t.as_ref().map(|s| md5_hex(s.as_bytes())).unwrap_or_else(|| "-".into());
        let _ = write!(
            row,
            "\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            ma_md5,
            h(&out.jma),
            h(&out.ldr),
            h(&out.cma),
            h(&out.given),
            h(&res.badsnps),
            h(&res.freq_badsnps),
            out.cma.as_ref().map(|s| cma_head_md5(s)).unwrap_or_else(|| "-".into()),
            if out.cma_as_stock { "stock" } else { "recomputed" }
        );
    }
    row.push('\n');
    // combined tables: every data line prefixed with the job id
    let prefixed = |t: &Option<String>| -> String {
        let mut s = String::new();
        if let Some(t) = t {
            for line in t.lines().skip(1) {
                s.push_str(&job.id);
                s.push('\t');
                s.push_str(line);
                s.push('\n');
            }
        }
        s
    };
    let mut ldr = String::new();
    if cfg.want_ldr {
        if let Some(t) = &out.ldr {
            let mut it = t.lines();
            let names: Vec<&str> = it.next().unwrap_or("").split('\t').skip(1).filter(|x| !x.is_empty()).collect();
            for (i, line) in it.enumerate() {
                for (j, v) in line.split('\t').skip(1).filter(|x| !x.is_empty()).enumerate() {
                    if j >= i && j < names.len() {
                        let _ = writeln!(ldr, "{}\t{}\t{}\t{}", job.id, names[i], names[j], v);
                    }
                }
            }
        }
    }
    Done { row, jma: prefixed(&out.jma), cma: if cfg.want_cma { prefixed(&out.cma) } else { String::new() }, ldr, failed }
}

/// One stock file of a job; the error names the file and the cause.
fn write_stock(path: &str, bytes: &[u8]) -> Result<(), String> {
    std::fs::write(path, bytes).map_err(|e| format!("cannot write the stock file [{}]: {}", path, e))
}

/// Stop before the first job if a directory for per-job files cannot be written.
fn probe_dir(d: &str) -> Result<(), String> {
    let p = format!("{}/.cojo_fast_probe_{}", d, std::process::id());
    std::fs::write(&p, b"x").map_err(|e| format!("cannot write to {}: {}", d, e))?;
    let _ = std::fs::remove_file(&p);
    Ok(())
}

// ---- the combined files of a batch, and how they survive a stop ----
//
// Each chunk of jobs is written in this order, each part synced to disk before the next:
// the rows of `PREFIX.jma.tsv`, one complete gzip member of `PREFIX.cma.tsv.gz`, the rows of
// `PREFIX.ldr.tsv`, and last the rows of `PREFIX.jobs.tsv`. A job that is in the jobs table
// therefore has all its rows in the other files. `--resume` cuts every file back to the jobs
// that the jobs table lists (a torn last line, a torn gzip member and the rows of unlisted jobs
// go), so after a stop and a resume the files equal those of an uninterrupted run.
// `PREFIX.state` marks batches written this way; the batch of an older version has none.

const STATE_TEXT: &[u8] = b"cojo_fast batch, combined files written chunk by chunk (version 2.2.2 and later)\n";

static STEP: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// Write and sync. Test hook: `COJO_FAST_TEST_ABORT_AT=n` aborts the process at the n-th write of the
/// batch, with half of it written if `COJO_FAST_TEST_TEAR` is set.
fn put(f: &mut File, bytes: &[u8]) -> Result<(), String> {
    let step = STEP.fetch_add(1, std::sync::atomic::Ordering::SeqCst) + 1;
    if let Some(n) = std::env::var("COJO_FAST_TEST_ABORT_AT").ok().and_then(|v| v.parse::<usize>().ok()) {
        if n == step {
            if std::env::var("COJO_FAST_TEST_TEAR").is_ok() {
                let _ = f.write_all(&bytes[..bytes.len() / 2]);
                let _ = f.sync_data();
            }
            std::process::abort();
        }
    }
    let werr = |e: std::io::Error| format!("cannot write the output: {}", e);
    f.write_all(bytes).map_err(werr)?;
    f.sync_data().map_err(werr)
}

fn gzip_member(text: &[u8]) -> Result<Vec<u8>, String> {
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(4));
    e.write_all(text).map_err(|e| e.to_string())?;
    e.finish().map_err(|e| e.to_string())
}

/// The rows of a table kept for the jobs in `done`: the header, and the complete lines whose first field is a done job.
fn keep_rows(data: &[u8], done: &HashSet<String>, what: &str) -> Result<Vec<u8>, String> {
    let mut lines = data.split_inclusive(|b| *b == b'\n');
    let head = lines.next().filter(|l| l.ends_with(b"\n")).ok_or_else(|| format!("cannot resume: {} has no header line; run without --resume.", what))?;
    let mut kept = head.to_vec();
    for l in lines {
        if l.ends_with(b"\n") {
            let id = l.split(|b| *b == b'\t').next().unwrap_or(b"");
            if done.contains(String::from_utf8_lossy(id).as_ref()) {
                kept.extend_from_slice(l);
            }
        }
    }
    Ok(kept)
}

fn replace_file(path: &str, bytes: &[u8]) -> Result<(), String> {
    let tmp = format!("{}.tmp", path);
    let r = (|| -> std::io::Result<()> {
        let mut f = File::create(&tmp)?;
        f.write_all(bytes)?;
        f.sync_all()?;
        std::fs::rename(&tmp, path)
    })();
    r.map_err(|e| format!("cannot rewrite {}: {}", path, e))
}

/// All of a gzip file that can be decoded, and whether it decoded to the end without an error.
fn gunzip_prefix(path: &str) -> Result<(Vec<u8>, bool), String> {
    let raw = std::fs::read(path).map_err(|e| format!("cannot resume: cannot read {}: {}; run without --resume.", path, e))?;
    let mut out = Vec::new();
    let r = std::io::Read::read_to_end(&mut flate2::read::MultiGzDecoder::new(&raw[..]), &mut out);
    Ok((out, r.is_ok()))
}

/// Cut the combined files back to the jobs listed in the jobs table; returns those jobs.
fn recover(prefix: &str, want_cma: bool, want_ldr: bool) -> Result<HashSet<String>, String> {
    let jobs_path = format!("{}.jobs.tsv", prefix);
    let Ok(b) = std::fs::read(&jobs_path) else { return Ok(HashSet::new()) };
    let complete = b.iter().rposition(|c| *c == b'\n').map(|p| p + 1).unwrap_or(0);
    let mut done = HashSet::new();
    for l in String::from_utf8_lossy(&b[..complete]).lines().skip(1) {
        if let Some(id) = l.split('\t').next() {
            done.insert(id.to_string());
        }
    }
    if done.is_empty() {
        return Ok(done);
    }
    if complete < b.len() {
        let f = std::fs::OpenOptions::new().write(true).open(&jobs_path).map_err(|e| format!("cannot resume: {}", e))?;
        f.set_len(complete as u64).and_then(|_| f.sync_all()).map_err(|e| format!("cannot resume: {}", e))?;
    }
    let jma = format!("{}.jma.tsv", prefix);
    let data = std::fs::read(&jma).map_err(|e| format!("cannot resume: cannot read {}: {}; run without --resume.", jma, e))?;
    let kept = keep_rows(&data, &done, &jma)?;
    if kept != data {
        replace_file(&jma, &kept)?;
    }
    if want_ldr {
        let p = format!("{}.ldr.tsv", prefix);
        let data = std::fs::read(&p).map_err(|e| format!("cannot resume: cannot read {}: {}; run without --resume.", p, e))?;
        let kept = keep_rows(&data, &done, &p)?;
        if kept != data {
            replace_file(&p, &kept)?;
        }
    }
    if want_cma {
        let p = format!("{}.cma.tsv.gz", prefix);
        let (data, clean) = gunzip_prefix(&p)?;
        let kept = keep_rows(&data, &done, &p)?;
        if !clean || kept != data {
            replace_file(&p, &gzip_member(&kept)?)?;
        }
    }
    Ok(done)
}

/// A batch of a version before 2.2.2 has no state file. If it was finished and its files are whole it can be
/// "resumed" (nothing is left to do); otherwise the files cannot be cut back safely.
fn check_older_batch(prefix: &str, job_ids: &[&str], want_cma: bool) -> Result<(), String> {
    let listed: HashSet<String> = match std::fs::read(format!("{}.jobs.tsv", prefix)) {
        Ok(b) => String::from_utf8_lossy(&b).lines().skip(1).filter_map(|l| l.split('\t').next().map(|s| s.to_string())).collect(),
        Err(_) => return Ok(()),
    };
    if listed.is_empty() || std::fs::metadata(format!("{}.state", prefix)).is_ok() {
        return Ok(());
    }
    let finished = job_ids.iter().all(|j| listed.contains(*j)) && (!want_cma || gunzip_prefix(&format!("{}.cma.tsv.gz", prefix)).map(|x| x.1).unwrap_or(false));
    if finished {
        return Ok(());
    }
    Err(format!(
        "{p}.jobs.tsv was written by an older version of cojo_fast (before 2.2.2), whose combined files are not safe to continue after a stop \
(the conditional results may be unreadable, and jobs listed as done may have rows missing). Run the batch again without --resume \
(it overwrites {p}.*), or finish it with the version that started it.",
        p = prefix
    ))
}

pub fn main(args: &[String]) -> i32 {
    if args.is_empty() || args.iter().any(|a| a == "--help" || a == "-h") {
        print!("{}", HELP);
        return if args.is_empty() { 2 } else { 0 };
    }
    match run(args) {
        Ok(code) => code,
        Err(e) => {
            eprintln!("Error: {}", e);
            2
        }
    }
}

fn run(args: &[String]) -> Result<i32, String> {
    let t0 = Instant::now();
    let mut jobs_path = None;
    let mut out_prefix = None;
    let mut threads = 1usize;
    let mut resume = false;
    let mut cfg = Config {
        defaults: Vec::new(),
        bfile: None,
        sumstats: None,
        format: TableFormat::preset("gwas-ssf")?,
        format_name: "gwas-ssf".to_string(),
        overrides: Vec::new(),
        want_cma: false,
        want_ldr: false,
        digest: false,
        stock_dir: None,
        ma_dir: None,
    };
    let mut i = 0;
    let val = |i: &mut usize| -> Result<String, String> {
        *i += 1;
        args.get(*i).cloned().ok_or_else(|| format!("option {} needs a value.", args[*i - 1]))
    };
    while i < args.len() {
        match args[i].as_str() {
            "--jobs" => jobs_path = Some(val(&mut i)?),
            "--out" => out_prefix = Some(val(&mut i)?),
            "--bfile" => cfg.bfile = Some(val(&mut i)?),
            "--threads" | "--thread-num" => threads = val(&mut i)?.parse().map_err(|_| "--threads needs a number.".to_string())?,
            "--sumstats" => cfg.sumstats = Some(val(&mut i)?),
            "--format" => {
                cfg.format_name = val(&mut i)?;
                cfg.format = TableFormat::preset(&cfg.format_name)?;
            }
            "--chr-col" | "--pos-col" | "--a1-col" | "--a2-col" | "--beta-col" | "--se-col" | "--p-col" | "--freq-col" | "--ac-col" | "--an-col" | "--n-col" | "--n"
            | "--phenotype-col" => {
                let k = args[i].clone();
                let v = val(&mut i)?;
                cfg.overrides.push((k, v));
            }
            "--cma" => cfg.want_cma = true,
            "--ldr" => cfg.want_ldr = true,
            "--digest" => cfg.digest = true,
            "--resume" => resume = true,
            "--stock-files" => cfg.stock_dir = Some(val(&mut i)?),
            "--write-ma" => cfg.ma_dir = Some(val(&mut i)?),
            "--cojo-file" => return Err("--cojo-file is not used in batch mode: give the file in the ma column of the job list.".to_string()),
            _ => cfg.defaults.push(args[i].clone()),
        }
        i += 1;
    }
    let jobs_path = jobs_path.ok_or("--jobs is required (cojo_fast batch --help).")?;
    let out_prefix = out_prefix.ok_or("--out is required.")?;
    apply_overrides(&mut cfg.format, &cfg.overrides)?;
    // the default options must be valid GCTA options
    {
        let mut o = Opts::default();
        let (mut t, mut e) = (1usize, Vec::new());
        cli::parse_into(&cfg.defaults, &mut o, &mut t, &mut e)?;
    }
    for d in [&cfg.stock_dir, &cfg.ma_dir].into_iter().flatten() {
        std::fs::create_dir_all(d).map_err(|e| format!("cannot create {}: {}", d, e))?;
        probe_dir(d)?;
    }
    let _ = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build_global();

    // ---- the job list ----
    let text = String::from_utf8_lossy(&read_file(&jobs_path)?).into_owned();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().ok_or("the job list is empty.")?.split('\t').collect();
    let col = |name: &str| header.iter().position(|h| h.trim() == name);
    let c_id = col("job_id").ok_or("the job list needs a job_id column.")?;
    let (c_ma, c_chr, c_start, c_end) = (col("ma"), col("chr"), col("start"), col("end"));
    let (c_ss, c_ph, c_bf, c_fmt) = (col("sumstats"), col("phenotype"), col("bfile"), col("format"));
    let c_opt = col("options");
    if c_ma.is_none() && (c_chr.is_none() || c_start.is_none() || c_end.is_none()) {
        return Err("the job list needs either a ma column or the columns chr, start and end.".to_string());
    }
    let mut jobs: Vec<Job> = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();
    for (ln, line) in lines.enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        let v: Vec<&str> = line.split('\t').collect();
        let get = |c: Option<usize>| -> Option<String> { c.and_then(|k| v.get(k)).map(|s| s.trim().to_string()).filter(|s| !s.is_empty() && s != "NA") };
        let id = v.get(c_id).map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).ok_or_else(|| format!("line {} of the job list has no job_id.", ln + 2))?;
        if !seen.insert(id.clone()) {
            return Err(format!("job_id \"{}\" occurs twice in the job list.", id));
        }
        let ma = get(c_ma);
        let num = |c: Option<usize>, what: &str| -> Result<u64, String> {
            match get(c) {
                Some(s) => s.parse::<f64>().ok().filter(|x| *x >= 0.0).map(|x| x as u64).ok_or_else(|| format!("job {}: {} is not a number.", id, what)),
                None => {
                    if ma.is_some() {
                        Ok(0)
                    } else {
                        Err(format!("job {}: no {} (and no ma file).", id, what))
                    }
                }
            }
        };
        let (start, end) = (num(c_start, "start")?, num(c_end, "end")?);
        let chr = get(c_chr).unwrap_or_default();
        if ma.is_none() && chr.is_empty() {
            return Err(format!("job {}: no chr (and no ma file).", id));
        }
        jobs.push(Job { id, ma, chr, start, end, sumstats: get(c_ss), pheno: get(c_ph), options: get(c_opt).unwrap_or_default(), bfile: get(c_bf), format: get(c_fmt) });
    }

    // ---- outputs ----
    let jobs_out = format!("{}.jobs.tsv", out_prefix);
    let state_path = format!("{}.state", out_prefix);
    let mut done_ids: HashSet<String> = HashSet::new();
    if resume {
        let ids: Vec<&str> = jobs.iter().map(|j| j.id.as_str()).collect();
        check_older_batch(&out_prefix, &ids, cfg.want_cma)?;
        if std::fs::metadata(&state_path).is_ok() {
            done_ids = recover(&out_prefix, cfg.want_cma, cfg.want_ldr)?;
        } else if let Ok(b) = std::fs::read(&jobs_out) {
            // a finished batch of an older version (check_older_batch let it through): nothing is left to do
            for l in String::from_utf8_lossy(&b).lines().skip(1) {
                if let Some(id) = l.split('\t').next() {
                    done_ids.insert(id.to_string());
                }
            }
        }
    }
    let appending = resume && !done_ids.is_empty();
    let open = |path: &str| -> Result<File, String> {
        let mut oo = std::fs::OpenOptions::new();
        if appending {
            oo.append(true).create(true);
        } else {
            oo.write(true).create(true).truncate(true);
        }
        oo.open(path).map_err(|e| format!("cannot open {} to write: {}", path, e))
    };
    let werr = |e: std::io::Error| format!("cannot write the output: {}", e);
    if !appending {
        // the state file first: a batch with a jobs table has it
        std::fs::write(&state_path, STATE_TEXT).map_err(werr)?;
    }
    let mut f_jobs = open(&jobs_out)?;
    let mut f_jma = open(&format!("{}.jma.tsv", out_prefix))?;
    let mut f_cma = if cfg.want_cma { Some(open(&format!("{}.cma.tsv.gz", out_prefix))?) } else { None };
    let mut f_ldr = if cfg.want_ldr { Some(open(&format!("{}.ldr.tsv", out_prefix))?) } else { None };
    if !appending {
        let mut h = String::from("job_id\tstatus\tma_rows\tn_rows_used\tn_matched\tn_selected\tseconds\tmessage\tnot_as_gcta");
        if cfg.digest {
            h.push_str("\tma_md5\tjma_cojo_md5\tldr_cojo_md5\tcma_cojo_md5\tgiven_cojo_md5\tbadsnps_md5\tfreq_badsnps_md5\tcma_head_md5\tcma_source");
        }
        h.push('\n');
        // the jobs table's header last: a stop before it leaves a batch that --resume starts again
        put(&mut f_jma, b"job_id\tChr\tSNP\tbp\trefA\tfreq\tb\tse\tp\tn\tfreq_geno\tbJ\tbJ_se\tpJ\tLD_r\n")?;
        if let Some(f) = f_cma.as_mut() {
            put(f, &gzip_member(b"job_id\tChr\tSNP\tbp\trefA\tfreq\tb\tse\tp\tn\tfreq_geno\tbC\tbC_se\tpC\n")?)?;
        }
        if let Some(f) = f_ldr.as_mut() {
            put(f, b"job_id\tSNP1\tSNP2\tr\n")?;
        }
        put(&mut f_jobs, h.as_bytes())?;
    }
    let todo: Vec<&Job> = jobs.iter().filter(|j| !done_ids.contains(&j.id)).collect();
    let shared = Shared { panels: Mutex::new(HashMap::new()), tables: Mutex::new(HashMap::new()) };
    let mut n_failed = 0usize;
    // ---- units of work ----
    // A job that reads a window of a table with a phenotype column shares one read with the
    // other jobs on the same table and chromosome whose windows overlap its own: in a
    // molecular QTL table the rows of a window belong to dozens of genes, and reading them
    // once per gene is most of the cost of a job. Everything else is a unit of its own.
    let fmt_of = |j: &Job| -> Result<TableFormat, String> {
        match &j.format {
            Some(n) if *n != cfg.format_name => {
                let mut f = TableFormat::preset(n)?;
                apply_overrides(&mut f, &cfg.overrides)?;
                Ok(f)
            }
            _ => Ok(cfg.format.clone()),
        }
    };
    let mut groups: HashMap<(String, String, String), Vec<usize>> = HashMap::new();
    let mut units: Vec<Vec<usize>> = Vec::new();
    for (k, j) in todo.iter().enumerate() {
        let path = j.sumstats.clone().or_else(|| cfg.sumstats.clone());
        match (&j.ma, path, &j.pheno) {
            (None, Some(path), Some(_)) if fmt_of(j).map(|f| f.pheno.is_some()).unwrap_or(false) => {
                groups.entry((path, j.format.clone().unwrap_or_default(), j.chr.clone())).or_default().push(k);
            }
            _ => units.push(vec![k]),
        }
    }
    for (_, mut idx) in groups {
        idx.sort_by_key(|&k| (todo[k].start, k));
        let mut cur: Vec<usize> = Vec::new();
        let mut cur_end = 0u64;
        for k in idx {
            if !cur.is_empty() && (todo[k].start > cur_end || cur.len() >= 512) {
                units.push(std::mem::take(&mut cur));
            }
            if cur.is_empty() {
                cur_end = todo[k].end;
            } else {
                cur_end = cur_end.max(todo[k].end);
            }
            cur.push(k);
        }
        if !cur.is_empty() {
            units.push(cur);
        }
    }
    // in the order of the job list (by the first job of a unit)
    units.sort_by_key(|u| *u.iter().min().unwrap());
    let run_unit = |unit: &Vec<usize>| -> Vec<Done> {
        let mut pre: Option<PreRead> = None;
        let mut pre_err: Option<String> = None;
        if unit.len() > 1 {
            let j0 = todo[unit[0]];
            let r = (|| -> Result<PreRead, String> {
                let path = j0.sumstats.clone().or_else(|| cfg.sumstats.clone()).unwrap();
                let table = shared.table(&path)?;
                let f = fmt_of(j0)?;
                let start = unit.iter().map(|&k| todo[k].start).min().unwrap();
                let end = unit.iter().map(|&k| todo[k].end).max().unwrap();
                let phenos: HashSet<Vec<u8>> = unit.iter().filter_map(|&k| todo[k].pheno.as_ref().map(|p| p.as_bytes().to_vec())).collect();
                pre_read(&table, &f, &j0.chr, start, end, &phenos, &path)
            })();
            match r {
                Ok(p) => pre = Some(p),
                Err(e) => pre_err = Some(e),
            }
        }
        let _ = pre_err; // a failed shared read is repeated per job, which reports the error
        unit.par_iter().map(|&k| run_one(todo[k], &cfg, &shared, pre.as_ref())).collect()
    };
    let chunk = (threads.max(1) * 8).max(16);
    let mut at = 0;
    while at < units.len() {
        // enough units for one round of parallel work
        let mut to = at;
        let mut n_jobs = 0;
        while to < units.len() && n_jobs < chunk {
            n_jobs += units[to].len();
            to += 1;
        }
        let results: Vec<Done> = units[at..to].par_iter().flat_map_iter(|u| run_unit(u)).collect();
        at = to;
        let (mut b_jobs, mut b_jma, mut b_cma, mut b_ldr) = (String::new(), String::new(), String::new(), String::new());
        for d in &results {
            b_jobs.push_str(&d.row);
            b_jma.push_str(&d.jma);
            b_cma.push_str(&d.cma);
            b_ldr.push_str(&d.ldr);
            if d.failed {
                n_failed += 1;
            }
        }
        // the data first, the jobs table last: a job in the table has all its rows (see `recover`)
        put(&mut f_jma, b_jma.as_bytes())?;
        if let Some(f) = f_cma.as_mut() {
            put(f, &if b_cma.is_empty() { Vec::new() } else { gzip_member(b_cma.as_bytes())? })?;
        }
        if let Some(f) = f_ldr.as_mut() {
            put(f, b_ldr.as_bytes())?;
        }
        put(&mut f_jobs, b_jobs.as_bytes())?;
    }
    crate::prof::report();
    eprintln!(
        "cojo_fast batch: {} jobs run ({} ended with an error), {} skipped as already done, {:.1} s.",
        todo.len(),
        n_failed,
        jobs.len() - todo.len(),
        t0.elapsed().as_secs_f64()
    );
    Ok(if n_failed > 0 { 1 } else { 0 })
}
