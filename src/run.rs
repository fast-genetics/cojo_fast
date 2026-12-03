//! One COJO run from files to files, in the order of GCTA's `option()` (main/option.cpp),
//! `gcta::read_metafile` and `gcta::init_massoc` (main/joint_meta.cpp).

use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::Write as _;

use crate::cojo::{Data, Engine, Params, SelectOutcome, Triple};
use crate::fmtg::{atof, write_g};
use crate::panel::{code_counts, read_file, to_upper, tokens, Arena, Bed, Bim, Fam, Geno, Res};
use fast_dcdflib::pchisq1;

#[derive(Clone, Debug)]
pub struct Opts {
    pub bfile: String,
    pub out: String,
    pub keep: Option<String>,
    pub remove: Option<String>,
    pub extract: Option<String>,
    pub exclude: Option<String>,
    pub extract_snp: Option<String>,
    pub exclude_snp: Option<String>,
    /// (chr, bp, window in bp)
    pub extract_region_bp: Option<(i32, i32, i32)>,
    pub exclude_region_bp: Option<(i32, i32, i32)>,
    /// window in bp of --extract-region-snp / --exclude-region-snp (0 = single variant)
    pub extract_region_wind: i32,
    pub exclude_region_wind: i32,
    pub chr: i32,
    pub autosome: bool,
    pub autosome_num: i32,
    pub maf: f64,
    pub max_maf: f64,
    pub cojo_file: String,
    pub slct: bool,
    /// 0 = stepwise, 1 = forward
    pub alg: i32,
    pub top_snps: i64,
    pub joint: bool,
    pub cond: Option<String>,
    pub p: f64,
    /// window in bp
    pub wind: i32,
    pub collinear: f64,
    pub gc: bool,
    pub gc_val: f64,
    pub diff_freq: f64,
    pub out_pc_thresh: f64,
    /// significant digits in the output files (GCTA: 6)
    pub precision: usize,
    /// --cma-rows aligned|shifted, if given (--cojo-fix-cma is the old name of `aligned`)
    pub cma_rows_aligned: Option<bool>,
    /// --zero-p-ties chisq|first, if given
    pub zero_ties_by_chisq: Option<bool>,
    /// --missing-p keep|skip, if given
    pub keep_missing_p: Option<bool>,
    /// --exact (also --gcta-compat): reproduce GCTA 1.95.4 also where it is wrong (the
    /// .cma.cojo rows it shifts, the first in panel order among conditional p-values that
    /// underflow to 0, the rows it skips for a missing p-value). Each of the three has a
    /// switch of its own, which wins over this one.
    pub gcta_compat: bool,
    /// compute and return the .cma.cojo content of a selection run
    pub want_cma: bool,
    pub quiet: bool,
}

impl Default for Opts {
    fn default() -> Self {
        Opts {
            bfile: String::new(),
            out: "gcta".to_string(),
            keep: None,
            remove: None,
            extract: None,
            exclude: None,
            extract_snp: None,
            exclude_snp: None,
            extract_region_bp: None,
            exclude_region_bp: None,
            extract_region_wind: 0,
            exclude_region_wind: 0,
            chr: 0,
            autosome: false,
            autosome_num: 22,
            maf: 0.0,
            max_maf: 0.0,
            cojo_file: String::new(),
            slct: false,
            alg: 0,
            top_snps: -1,
            joint: false,
            cond: None,
            p: 5e-8,
            wind: 10_000_000,
            collinear: 0.9,
            gc: false,
            gc_val: -1.0,
            diff_freq: 0.2,
            out_pc_thresh: -1.0,
            precision: 6,
            cma_rows_aligned: None,
            keep_missing_p: None,
            zero_ties_by_chisq: None,
            gcta_compat: false,
            want_cma: true,
            quiet: false,
        }
    }
}

/// Messages of a run: printed as they come (unless quiet) and kept for the log file.
pub struct Log {
    pub lines: Vec<String>,
    pub quiet: bool,
}

impl Log {
    pub fn say(&mut self, s: impl Into<String>) {
        let s = s.into();
        if !self.quiet {
            println!("{}", s);
        }
        self.lines.push(s);
    }
}

/// `%g` with the stream's precision, the way GCTA's log prints numbers.
fn g(x: f64) -> String {
    crate::fmtg::fmt_g(x, 6)
}

/// First token of every line that has one (`gcta::read_snplist`).
pub fn read_snplist(path: &str) -> Res<Vec<Vec<u8>>> {
    let buf = read_file(path)?;
    let mut out = Vec::new();
    let mut i = 0;
    let n = buf.len();
    let sp = |c: u8| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r');
    loop {
        while i < n && sp(buf[i]) {
            i += 1;
        }
        if i >= n {
            break;
        }
        let s = i;
        while i < n && !sp(buf[i]) {
            i += 1;
        }
        out.push(buf[s..i].to_vec());
        while i < n && buf[i] != b'\n' {
            i += 1;
        }
        i += 1;
    }
    Ok(out)
}

/// "FID:IID" of every line (`gcta::read_indi_list`): two tokens, then the rest of the line.
fn read_indi_list(path: &str) -> Res<Vec<String>> {
    let buf = read_file(path)?;
    let mut out = Vec::new();
    let mut i = 0;
    let n = buf.len();
    let sp = |c: u8| matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r');
    let mut prev = String::new();
    loop {
        while i < n && sp(buf[i]) {
            i += 1;
        }
        if i >= n {
            break;
        }
        let s = i;
        while i < n && !sp(buf[i]) {
            i += 1;
        }
        let fid = String::from_utf8_lossy(&buf[s..i]).into_owned();
        while i < n && sp(buf[i]) {
            i += 1;
        }
        let s = i;
        while i < n && !sp(buf[i]) {
            i += 1;
        }
        // a missing second token leaves the stream's string unchanged
        let pid = if i > s { String::from_utf8_lossy(&buf[s..i]).into_owned() } else { fid.clone() };
        prev.clear();
        prev.push_str(&fid);
        prev.push(':');
        prev.push_str(&pid);
        out.push(prev.clone());
        while i < n && buf[i] != b'\n' {
            i += 1;
        }
        i += 1;
    }
    Ok(out)
}

/// `CommFunc::median`
fn median(x: &[f64]) -> f64 {
    let mut b = x.to_vec();
    let size = b.len();
    if size == 1 {
        return b[0];
    }
    // std::stable_sort with operator<; values that compare unordered (NaN) keep their place
    // relative to their neighbours in a way that depends on the merge sequence. For data
    // without NaN any sort gives the same sequence.
    b.sort_by(|a, c| a.partial_cmp(c).unwrap_or(std::cmp::Ordering::Equal));
    if size % 2 == 1 {
        b[(size - 1) / 2]
    } else {
        (b[size / 2] + b[size / 2 - 1]) / 2.0
    }
}

/// Number of tokens `StrFunc::split_string` finds with its default separators.
fn split_string_count(s: &[u8]) -> usize {
    const POOL: &[u8] = b"`1234567890-=~!@#$%^&*()_+qwertyuiop[]\\asdfghjkl'zxcvbnm./QWERTYUIOP{}|ASDFGHJKL:\"ZXCVBNM<>?";
    let mut n = 0;
    let mut look = false;
    for &c in s {
        if POOL.contains(&c) {
            look = true;
        } else if look {
            look = false;
            n += 1;
        }
    }
    if look {
        n += 1;
    }
    n
}

/// A reference panel as it is on disk: samples, variants (with the name index) and the
/// genotype file. Loaded once and shared by every run that uses the panel.
pub struct PanelBase {
    pub bfile: String,
    pub fam: Fam,
    pub bim: Bim,
    pub bed: Bed,
    /// variants of every chromosome ordered by position (built when first needed)
    pos_index: std::sync::OnceLock<HashMap<i32, Vec<(i32, u32)>>>,
}

impl PanelBase {
    pub fn load(bfile: &str) -> Res<PanelBase> {
        PanelBase::load_impl(bfile, None)
    }

    /// Load a panel for one run that only asks for the variant names in `interest`.
    pub fn load_for(bfile: &str, interest: &std::collections::HashSet<Vec<u8>>) -> Res<PanelBase> {
        PanelBase::load_impl(bfile, Some(interest))
    }

    fn load_impl(bfile: &str, interest: Option<&std::collections::HashSet<Vec<u8>>>) -> Res<PanelBase> {
        let _t = crate::prof::time(0);
        let fam = Fam::read(&format!("{}.fam", bfile))?;
        let bim = match interest {
            None => Bim::read(&format!("{}.bim", bfile))?,
            Some(set) => Bim::read_for(&format!("{}.bim", bfile), set)?,
        };
        let bed = Bed::open(&format!("{}.bed", bfile), fam.n(), bim.n())?;
        Ok(PanelBase { bfile: bfile.to_string(), fam, bim, bed, pos_index: std::sync::OnceLock::new() })
    }

    /// The first variant of the file at this chromosome and position whose two alleles are
    /// `a` and `b` in either order (alleles in upper case).
    pub fn find_by_position(&self, chr: i32, bp: i32, a: &[u8], b: &[u8]) -> Option<usize> {
        let idx = self.pos_index.get_or_init(|| {
            let mut m: HashMap<i32, Vec<(i32, u32)>> = HashMap::new();
            for i in 0..self.bim.n() {
                m.entry(self.bim.chr[i]).or_default().push((self.bim.bp[i], i as u32));
            }
            for v in m.values_mut() {
                v.sort(); // by position, then by place in the file
            }
            m
        });
        let v = idx.get(&chr)?;
        let mut k = v.partition_point(|&(p, _)| p < bp);
        while k < v.len() && v[k].0 == bp {
            let i = v[k].1 as usize;
            let (x, y) = (self.bim.a1.get(i), self.bim.a2.get(i));
            if (x == a && y == b) || (x == b && y == a) {
                return Some(i);
            }
            k += 1;
        }
        None
    }
}

/// A panel with the sample and variant filters of one run applied (everything GCTA does
/// before it reads the summary statistics).
pub struct Panel<'a> {
    pub base: &'a PanelBase,
    pub bim: &'a Bim,
    pub bed: &'a Bed,
    pub sex: Vec<i32>,
    /// positions of the kept samples in the sample file; `None` = all
    pub keep: Option<Vec<u32>>,
    pub n_keep: usize,
    /// variant passes the name / chromosome / region filters; `None` = all variants
    pub include: Option<Vec<bool>>,
    pub n_include: usize,
    pub autosome_num: i32,
}

impl<'a> Panel<'a> {
    #[inline]
    pub fn included(&self, i: usize) -> bool {
        match &self.include {
            None => true,
            Some(v) => v[i],
        }
    }

    pub fn new(base: &'a PanelBase, o: &Opts, log: &mut Log) -> Res<Panel<'a>> {
        let fam = &base.fam;
        let bim = &base.bim;
        let fam_path = format!("{}.fam", base.bfile);
        log.say(format!("Reading PLINK FAM file from [{}].", fam_path));
        log.say(format!("{} individuals to be included from [{}].", fam.n(), fam_path));
        let mut keep: Option<Vec<u32>> = None;
        let mut n_keep = fam.n();
        if o.keep.is_some() || o.remove.is_some() {
            let mut kept: Vec<bool> = vec![true; fam.n()];
            let mut id: HashMap<String, usize> = HashMap::with_capacity(fam.n());
            for i in 0..fam.n() {
                id.insert(format!("{}:{}", fam.fid[i], fam.pid[i]), i);
            }
            if let Some(f) = &o.keep {
                let list = read_indi_list(f)?;
                let mut mark = vec![false; fam.n()];
                for s in &list {
                    if let Some(&i) = id.get(s) {
                        mark[i] = true;
                    }
                }
                for i in 0..fam.n() {
                    kept[i] = kept[i] && mark[i];
                }
                log.say(format!("{} individuals are kept from [{}].", kept.iter().filter(|&&x| x).count(), f));
            }
            if let Some(f) = &o.remove {
                let list = read_indi_list(f)?;
                let before = kept.iter().filter(|&&x| x).count();
                for s in &list {
                    if let Some(&i) = id.get(s) {
                        kept[i] = false;
                    }
                }
                let after = kept.iter().filter(|&&x| x).count();
                log.say(format!("{} individuals are removed from [{}] and there are {} individuals remaining.", before - after, f, after));
            }
            n_keep = kept.iter().filter(|&&x| x).count();
            if n_keep != fam.n() {
                keep = Some((0..fam.n() as u32).filter(|&i| kept[i as usize]).collect());
            }
        }
        let sex: Vec<i32> = match &keep {
            None => fam.sex.clone(),
            Some(k) => k.iter().map(|&i| fam.sex[i as usize]).collect(),
        };

        let bim_path = format!("{}.bim", base.bfile);
        log.say(format!("Reading PLINK BIM file from [{}].", bim_path));
        if bim.n_renamed > 0 {
            log.say(format!("Warning: {} duplicated SNP IDs have been changed to <ID>_<row number>, as GCTA does.", bim.n_renamed));
        }
        if let Some(l) = bim.stopped_at_line {
            log.say(format!(
                "Warning: the chromosome in line {} of [{}] is not an integer. GCTA stops reading the file there (and so does cojo_fast); recode the chromosomes as integers.",
                l, bim_path
            ));
        }
        log.say(format!("{} SNPs to be included from [{}].", bim.n(), bim_path));
        let m = bim.n();
        let any_filter = o.extract.is_some()
            || o.chr > 0
            || o.autosome
            || o.extract_region_bp.is_some()
            || o.extract_snp.is_some()
            || o.exclude.is_some()
            || o.exclude_region_bp.is_some()
            || o.exclude_snp.is_some();
        let mut include_opt: Option<Vec<bool>> = None;
        let mut n_include = m;
        if any_filter {
            let mut include = vec![true; m];
            let count = |inc: &[bool]| inc.iter().filter(|&&x| x).count();

            if let Some(f) = &o.extract {
                let list = read_snplist(f)?;
                log.say(format!("Reading a list of SNPs from [{}].", f));
                let mut mark = vec![false; m];
                for s in &list {
                    if let Some(i) = bim.find(s) {
                        mark[i] = true;
                    }
                }
                for i in 0..m {
                    include[i] = include[i] && mark[i];
                }
                log.say(format!("{} SNPs are extracted from [{}].", count(&include), f));
            }
            let (mut chr_start, mut chr_end) = (o.chr, o.chr);
            if o.autosome {
                if chr_start == chr_end && chr_start != 0 {
                    log.say("Warning: --autosome option omitted. You have specified the chromosome to analysis.");
                } else {
                    chr_start = 1;
                    chr_end = o.autosome_num;
                }
            }
            if chr_start > 0 {
                for i in 0..m {
                    include[i] = include[i] && bim.chr[i] >= chr_start && bim.chr[i] <= chr_end;
                }
                if chr_start != chr_end {
                    log.say(format!("{} SNPs from chromosome {} to chromosome {} are included in the analysis.", count(&include), chr_start, chr_end));
                } else {
                    log.say(format!("{} SNPs on chromosome {} are included in the analysis.", count(&include), chr_start));
                }
            }
            let in_region = |i: usize, chr: i32, bp: i32, wind: i32| -> bool { bim.chr[i] == chr && (bim.bp[i] as i64 - bp as i64).abs() <= wind as i64 };
            if let Some((chr, bp, wind)) = o.extract_region_bp {
                log.say(format!("Extracting SNPs {}kb away from the position [chr={}; bp={}] in either direction ...", wind / 1000, chr, bp));
                for i in 0..m {
                    include[i] = include[i] && in_region(i, chr, bp, wind);
                }
                if count(&include) == 0 {
                    return Err("no SNP found in this region.".to_string());
                }
                log.say(format!("{} SNPs are extracted.", count(&include)));
            }
            if let Some(name) = &o.extract_snp {
                let hit = bim.find(name.as_bytes()).filter(|&i| include[i]);
                let Some(i0) = hit else { return Err(format!("cannot find the SNP [{}] in the data.", name)) };
                if o.extract_region_wind > 0 {
                    let wind = o.extract_region_wind;
                    log.say(format!("Extracting SNPs {}kb away from the SNP [{}] in either direction ...", wind / 1000, name));
                    let (chr, bp) = (bim.chr[i0], bim.bp[i0]);
                    for i in 0..m {
                        include[i] = include[i] && in_region(i, chr, bp, wind);
                    }
                    log.say(format!("{} SNPs are extracted.", count(&include)));
                } else {
                    for (i, v) in include.iter_mut().enumerate() {
                        *v = i == i0;
                    }
                    log.say(format!("Only the SNP [{}] is included in the analysis.", name));
                }
            }
            if let Some(f) = &o.exclude {
                let list = read_snplist(f)?;
                log.say(format!("Reading a list of SNPs from [{}].", f));
                let before = count(&include);
                for s in &list {
                    if let Some(i) = bim.find(s) {
                        include[i] = false;
                    }
                }
                let after = count(&include);
                log.say(format!("{} SNPs are excluded from [{}] and there are {} SNPs remaining.", before - after, f, after));
            }
            if let Some((chr, bp, wind)) = o.exclude_region_bp {
                log.say(format!("Excluding SNPs {}kb away from the position [chr={}; bp={}] in either direction ...", wind / 1000, chr, bp));
                let mut any = false;
                for i in 0..m {
                    if include[i] && in_region(i, chr, bp, wind) {
                        include[i] = false;
                        any = true;
                    }
                }
                if !any {
                    return Err("no SNP found in this region.".to_string());
                }
                log.say(format!("{} SNPs are excluded.", count(&include)));
            }
            if let Some(name) = &o.exclude_snp {
                let hit = bim.find(name.as_bytes()).filter(|&i| include[i]);
                let Some(i0) = hit else { return Err(format!("cannot find the SNP [{}] in the data.", name)) };
                if o.exclude_region_wind > 0 {
                    let wind = o.exclude_region_wind;
                    log.say(format!("Excluding SNPs {}kb away from the SNP [{}] in either direction ...", wind / 1000, name));
                    let (chr, bp) = (bim.chr[i0], bim.bp[i0]);
                    for i in 0..m {
                        if include[i] && in_region(i, chr, bp, wind) {
                            include[i] = false;
                        }
                    }
                    log.say(format!("{} SNPs have been excluded.", count(&include)));
                } else {
                    include[i0] = false;
                    log.say(format!("The SNP [{}] has been excluded from the analysis.", name));
                }
            }
            n_include = count(&include);
            include_opt = Some(include);
        }
        if n_include == 0 {
            return Err("no SNP is retained for analysis.".to_string());
        }
        if n_keep == 0 {
            return Err("no individual is retained for analysis.".to_string());
        }
        let bed_path = format!("{}.bed", base.bfile);
        log.say(format!("Reading PLINK BED file from [{}] in SNP-major format ...", bed_path));
        log.say(format!("Genotype data for {} individuals and {} SNPs to be included from [{}].", n_keep, n_include, bed_path));
        Ok(Panel { base, bim, bed: &base.bed, sex, keep, n_keep, include: include_opt, n_include, autosome_num: o.autosome_num })
    }

    /// Whether --maf and --max-maf leave any variant of the panel (GCTA's `filter_snp_maf`
    /// and `filter_snp_max_maf`, which run over all included variants). Stops at the first
    /// variant that passes.
    fn any_passes_maf(&self, o: &Opts) -> Res<bool> {
        let m = self.bim.chr.len();
        let mut block: Vec<u32> = Vec::with_capacity(256);
        let mut i = 0;
        while i < m {
            block.clear();
            while i < m && block.len() < 256 {
                if self.included(i) {
                    block.push(i as u32);
                }
                i += 1;
            }
            if block.is_empty() {
                continue;
            }
            let geno = self.bed.read(&block, self.keep.as_deref())?;
            for (k, &v) in block.iter().enumerate() {
                let fbuf = self.mu(v as usize, geno.snp(k)) * 0.5;
                if o.maf > 0.0 && (fbuf <= o.maf || (1.0 - fbuf) <= o.maf) {
                    continue;
                }
                if o.max_maf > 0.0 && fbuf > o.max_maf && 1.0 - fbuf > o.max_maf {
                    continue;
                }
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// `gcta::mu_func` for a variant read into `codes`: mean count of the first allele (of the
    /// second one if both alleles are spelled the same, as GCTA's test implies).
    fn mu(&self, i: usize, codes: &[u8]) -> f64 {
        let chr = self.bim.chr[i];
        let same = self.bim.a1.get(i) == self.bim.a2.get(i);
        if chr == self.autosome_num + 1 {
            // X chromosome: males count half
            let mut sum = 0.0;
            let mut fcount = 0.0;
            for k in 0..self.n_keep {
                let code = (codes[k >> 2] >> ((k & 3) * 2)) & 3;
                if code != 1 {
                    let fac = if self.sex[k] == 1 { 0.5 } else { 1.0 };
                    let mut f = match code {
                        0 => 2.0,
                        2 => 1.0,
                        _ => 0.0,
                    };
                    if same {
                        f = 2.0 - f;
                    }
                    sum += fac * f;
                    fcount += fac;
                }
            }
            return if fcount > 0.0 { sum / fcount } else { sum };
        }
        let c = code_counts(codes, self.n_keep);
        let nm = c[0] + c[2] + c[3];
        let mut sum = (2 * c[0] + c[2]) as f64;
        if same {
            sum = (2 * nm) as f64 - sum;
        }
        // other chromosomes beyond X use a weight of 0.5 for everyone: the same quotient
        if nm > 0 {
            sum / nm as f64
        } else {
            sum
        }
    }
}

/// Rows of the summary statistics that name a variant of the panel, in file order.
struct Candidates {
    idx: Vec<u32>,
    a1: Arena,
    a2: Arena,
    f: Vec<f64>,
    b: Vec<f64>,
    se: Vec<f64>,
}

/// What `read_metafile` and `init_massoc` leave behind.
pub struct Matched {
    pub data: Data,
    /// panel index per variant
    pub idx: Vec<u32>,
    /// the summary statistics' effect allele per variant
    pub ref_a: Arena,
    /// content of the .badsnps and .freq.badsnps files, if there is any
    pub badsnps: Option<String>,
    pub freq_badsnps: Option<String>,
    /// rows of the summary statistics that count, and those that name a variant of the panel
    pub n_rows: usize,
    pub n_candidates: usize,
    /// rows whose p is NA or `.`: kept (missing-p correction), or skipped as in GCTA
    pub n_missing_p: usize,
    pub missing_p_kept: bool,
}

/// An error of `read_and_match`. GCTA has already written the two files of unmatched SNPs
/// when it stops because no SNP is left.
pub struct MatchError {
    pub msg: String,
    pub badsnps: Option<String>,
    pub freq_badsnps: Option<String>,
}

impl From<String> for MatchError {
    fn from(msg: String) -> Self {
        MatchError { msg, badsnps: None, freq_badsnps: None }
    }
}

/// Read the summary statistics, match them to the panel and compute everything `init_massoc`
/// computes. `ma` is the content of the file, `ma_name` its name for messages.
pub fn read_and_match(panel: &Panel, o: &Opts, ma: &[u8], ma_name: &str, log: &mut Log) -> Result<Matched, MatchError> {
    match read_and_match_inner(panel, o, ma, ma_name, log) {
        Ok(m) => Ok(m),
        Err(e) => {
            // GCTA applies --maf and --max-maf to the whole panel before it opens the summary
            // statistics and stops there if no variant is left. Here the filters only touch
            // the variants of the summary statistics, so that case is recognised afterwards:
            // whatever went wrong, GCTA would not have come that far.
            if (o.maf > 0.0 || o.max_maf > 0.0) && !panel.any_passes_maf(o).map_err(MatchError::from)? {
                return Err("no SNP is retained for analysis.".to_string().into());
            }
            Err(e)
        }
    }
}

fn read_and_match_inner(panel: &Panel, o: &Opts, ma: &[u8], ma_name: &str, log: &mut Log) -> Result<Matched, MatchError> {
    let bim = panel.bim;
    log.say(format!("\nReading GWAS summary-level statistics from [{}] ...", ma_name));

    // ---- pass 1: every line, with the stream semantics of GCTA's reader ----
    let t_phase = crate::prof::time(2);
    let hdr_end = memchr::memchr(b'\n', ma).unwrap_or(ma.len());
    let header = &ma[..hdr_end];
    if split_string_count(header) < 7 {
        return Err(format!("format error in the input file [{}].", ma_name).into());
    }
    let mut vp_v: Vec<f64> = Vec::new();
    let mut gc_v: Vec<f64> = Vec::new();
    let mut cand = Candidates { idx: Vec::new(), a1: Arena::new(), a2: Arena::new(), f: Vec::new(), b: Vec::new(), se: Vec::new() };
    let mut count: usize = 0;
    // the stream variables keep their value when a line has too few fields
    let mut snp_buf: Vec<u8> = Vec::new();
    let mut a1_buf: Vec<u8> = Vec::new();
    let mut a2_buf: Vec<u8> = Vec::new();
    let mut str_buf: Vec<u8> = header.to_vec();
    let mut pos = if hdr_end < ma.len() { hdr_end + 1 } else { ma.len() };
    let is_na = |s: &[u8]| s == b"NA" || s == b".";
    // the missing-p correction: p is not used, so a row whose p is NA keeps its b and se
    let keep_missing_p = o.keep_missing_p.unwrap_or(!o.gcta_compat);
    let mut n_missing_p: usize = 0;
    let to_f = |s: &[u8]| -> f64 { atof(std::str::from_utf8(s).unwrap_or("")) };
    loop {
        // getline: the last line is the one that ends at the end of the file
        let (line, at_eof) = match memchr::memchr(b'\n', &ma[pos.min(ma.len())..]) {
            Some(e) => (&ma[pos..pos + e], false),
            None => (&ma[pos.min(ma.len())..], true),
        };
        pos += line.len() + 1;
        let mut it = tokens(line);
        if let Some(t) = it.next() {
            snp_buf.clear();
            snp_buf.extend_from_slice(t);
            if let Some(t) = it.next() {
                a1_buf.clear();
                a1_buf.extend_from_slice(t);
                if let Some(t) = it.next() {
                    a2_buf.clear();
                    a2_buf.extend_from_slice(t);
                }
            }
        }
        to_upper(&mut a1_buf);
        to_upper(&mut a2_buf);
        let mut next = |str_buf: &mut Vec<u8>| {
            if let Some(t) = it.next() {
                str_buf.clear();
                str_buf.extend_from_slice(t);
            }
        };
        next(&mut str_buf);
        let f_buf = to_f(&str_buf);
        next(&mut str_buf);
        if is_na(&str_buf) {
            if at_eof {
                break;
            }
            continue;
        }
        let b_buf = to_f(&str_buf);
        next(&mut str_buf);
        if is_na(&str_buf) || str_buf == b"0" {
            if at_eof {
                break;
            }
            continue;
        }
        let se_buf = to_f(&str_buf);
        // the p field: read as text, never as a number
        let mut p_missing = false;
        if let Some(t) = it.next() {
            // the stream variable holds the field in both cases, so a line that ends here is
            // skipped by the test of N below, as in GCTA
            str_buf.clear();
            str_buf.extend_from_slice(t);
            p_missing = is_na(t);
        }
        if p_missing && !keep_missing_p {
            n_missing_p += !at_eof as usize;
            if at_eof {
                break;
            }
            continue;
        }
        let mut next = |str_buf: &mut Vec<u8>| {
            if let Some(t) = it.next() {
                str_buf.clear();
                str_buf.extend_from_slice(t);
            }
        };
        next(&mut str_buf);
        if is_na(&str_buf) {
            if at_eof {
                break;
            }
            continue;
        }
        let n_buf = to_f(&str_buf);
        if n_buf < 10.0 {
            return Err(format!("invalid sample size in line:\n\"{}\"", String::from_utf8_lossy(line)).into());
        }
        if at_eof {
            break;
        }
        let h_buf = 2.0 * f_buf * (1.0 - f_buf);
        let vp_buf = h_buf * n_buf * se_buf * se_buf + h_buf * b_buf * b_buf * n_buf / (n_buf - 1.0);
        if vp_buf < 0.0 {
            return Err(format!("in line:\n\"{}\"", String::from_utf8_lossy(line)).into());
        }
        vp_v.push(vp_buf);
        if o.gc {
            let gc_buf = b_buf * b_buf / se_buf / se_buf;
            if gc_buf < 0.0 {
                return Err(format!("in line:\n\"{}\"", String::from_utf8_lossy(line)).into());
            }
            gc_v.push(gc_buf);
        }
        count += 1;
        n_missing_p += p_missing as usize;
        if let Some(i) = bim.find(&snp_buf) {
            if panel.included(i) {
                cand.idx.push(i as u32);
                cand.a1.push(&a1_buf);
                cand.a2.push(&a2_buf);
                cand.f.push(f_buf);
                cand.b.push(b_buf);
                cand.se.push(se_buf);
            }
        }
    }
    log.say(format!("GWAS summary statistics of {} SNPs read from [{}].", count, ma_name));
    if n_missing_p > 0 {
        if keep_missing_p {
            log.say(format!(
                "Note: {} row(s) whose p-value is NA or . were kept: the p column is not used (p is recomputed from b and se). GCTA 1.95.4 skips these rows (--exact or --missing-p skip reproduces that).",
                n_missing_p
            ));
        } else {
            log.say(format!(
                "Note: {} row(s) were skipped because their p-value is NA or ., as in GCTA 1.95.4 (--exact or --missing-p skip), although the p column is not used and b and se may be given.",
                n_missing_p
            ));
        }
    }
    if vp_v.is_empty() {
        return Err(format!("no valid line of summary statistics in [{}]; GCTA reads past the end of an empty vector here.", ma_name).into());
    }
    let vp = median(&vp_v);
    log.say(format!("Phenotypic variance estimated from summary statistics of all {} SNPs: {} (variance of logit for case-control studies).", count, g(vp)));
    let mut gc_val = -1.0;
    if o.gc {
        if o.gc_val > 0.0 {
            gc_val = o.gc_val;
            log.say(format!("User specified genomic inflation factor: {}", g(gc_val)));
        } else {
            gc_val = median(&gc_v) / 0.455;
            log.say(format!("Genomic inflation factor calculated from {} SNPs: {}", count, g(gc_val)));
        }
        log.say("p-values will be adjusted by the genomic control approach.");
    }
    drop(vp_v);
    drop(gc_v);

    drop(t_phase);
    // ---- genotypes and allele frequencies of the candidate variants ----
    let t_phase = crate::prof::time(3);
    log.say("Matching the GWAS meta-analysis results to the genotype data ...");
    let mut uniq: Vec<u32> = cand.idx.clone();
    uniq.sort_unstable();
    uniq.dedup();
    let mut geno: Geno = panel.bed.read(&uniq, panel.keep.as_deref()).map_err(MatchError::from)?;
    drop(t_phase);
    let t_phase = crate::prof::time(4);
    log.say("Calculating allele frequencies ...");
    let mu0: Vec<f64> = {
        use rayon::prelude::*;
        (0..uniq.len()).into_par_iter().map(|k| panel.mu(uniq[k] as usize, geno.snp(k))).collect()
    };
    drop(t_phase);
    let t_phase = crate::prof::time(5);
    // --maf / --max-maf act on the panel before the summary statistics are matched
    let mut alive: Vec<bool> = vec![true; uniq.len()];
    if o.maf > 0.0 {
        for k in 0..uniq.len() {
            let fbuf = mu0[k] * 0.5;
            if fbuf <= o.maf || (1.0 - fbuf) <= o.maf {
                alive[k] = false;
            }
        }
        log.say(format!("Filtering SNPs with MAF > {} ...", g(o.maf)));
    }
    if o.max_maf > 0.0 {
        for k in 0..uniq.len() {
            let fbuf = mu0[k] * 0.5;
            if alive[k] && fbuf > o.max_maf && 1.0 - fbuf > o.max_maf {
                alive[k] = false;
            }
        }
        log.say(format!("Filtering SNPs with MAF < {} ...", g(o.max_maf)));
    }
    // (if none of the matched variants is left, the matching below ends with GCTA's message,
    // unless the filters leave no variant of the whole panel: see `read_and_match`)

    // ---- pass 2: allele check in file order, first row of a variant wins ----
    let pos_of = |i: u32| -> usize { uniq.binary_search(&i).unwrap() };
    let mut first_row: Vec<u32> = vec![u32::MAX; uniq.len()];
    let mut bad: Vec<(u32, Vec<u8>)> = Vec::new();
    for r in 0..cand.idx.len() {
        let k = pos_of(cand.idx[r]);
        if !alive[k] {
            continue;
        }
        let i = cand.idx[r] as usize;
        let a1 = cand.a1.get(r);
        if a1 != bim.a1.get(i) && a1 != bim.a2.get(i) {
            bad.push((cand.idx[r], a1.to_vec()));
            continue;
        }
        if first_row[k] == u32::MAX {
            first_row[k] = r as u32;
        }
    }

    // ---- frequency check, in panel order ----
    let mut keep_k: Vec<usize> = Vec::new();
    let mut mu: Vec<f64> = Vec::new();
    let mut bad_freq: Vec<String> = Vec::new();
    for k in 0..uniq.len() {
        if first_row[k] == u32::MAX {
            continue;
        }
        let r = first_row[k] as usize;
        let i = uniq[k] as usize;
        let mut m = mu0[k];
        let mut flip_flag = false;
        if cand.a1.get(r) == bim.a2.get(i) {
            m = 2.0 - m;
            flip_flag = true;
        }
        let mut cur_freq_value = m / 2.0;
        let freq_diff = (cur_freq_value - cand.f[r]).abs();
        if freq_diff < o.diff_freq {
            keep_k.push(k);
            mu.push(m);
        } else {
            if flip_flag {
                cur_freq_value = 1.0 - cur_freq_value;
            }
            let mut s = String::new();
            let _ = write!(
                s,
                "{}\t{}\t{}\t",
                bim.name_str(i),
                String::from_utf8_lossy(cand.a1.get(r)),
                String::from_utf8_lossy(cand.a2.get(r))
            );
            // this file is always written with 6 significant digits
            write_g(&mut s, cand.f[r], 6);
            let _ = write!(s, "\t{}\t{}\t", String::from_utf8_lossy(bim.a1.get(i)), String::from_utf8_lossy(bim.a2.get(i)));
            write_g(&mut s, cur_freq_value, 6);
            bad_freq.push(s);
        }
    }

    let mut badsnps: Option<String> = None;
    let mut freq_badsnps: Option<String> = None;
    if !bad.is_empty() {
        let path = format!("{}.badsnps", o.out);
        let mut s = String::from("SNP\tA1\tA2\tRefA\n");
        for (i, a) in &bad {
            let i = *i as usize;
            let _ = writeln!(s, "{}\t{}\t{}\t{}", bim.name_str(i), String::from_utf8_lossy(bim.a1.get(i)), String::from_utf8_lossy(bim.a2.get(i)), String::from_utf8_lossy(a));
        }
        badsnps = Some(s);
        log.say(format!("Warning: can't match the reference alleles of {} SNPs to those in the genotype data. These SNPs have been saved in [{}].", bad.len(), path));
    }
    if !bad_freq.is_empty() {
        let path = format!("{}.freq.badsnps", o.out);
        let mut s = String::from("SNP\tsummary_A1\tsummary_A2\tsummary_A1_freq\tgeno_A1\tgeno_A2\tgeno_A1_freq\n");
        for l in &bad_freq {
            s.push_str(l);
            s.push('\n');
        }
        freq_badsnps = Some(s);
        log.say(format!(
            "{} SNP(s) have large difference of allele frequency between the GWAS summary data and the reference sample. These SNPs have been saved in [{}].",
            bad_freq.len(),
            path
        ));
    }
    if keep_k.is_empty() {
        return Err(MatchError { msg: "none of the SNPs in the GWAS summary data can be found in the genotype data.".to_string(), badsnps, freq_badsnps });
    }
    log.say(format!("{} SNPs are matched to the genotype data.", keep_k.len()));

    // ---- the per-variant arrays of init_massoc ----
    let m = keep_k.len();
    // compact the genotypes to the matched variants
    let bpv = geno.bpv;
    for (new, &k) in keep_k.iter().enumerate() {
        if new != k {
            geno.data.copy_within(k * bpv..(k + 1) * bpv, new * bpv);
        }
    }
    geno.data.truncate(m * bpv);
    geno.data.shrink_to_fit();
    let mut d = Data {
        n: panel.n_keep,
        chr: Vec::with_capacity(m),
        bp: Vec::with_capacity(m),
        freq: Vec::with_capacity(m),
        beta: Vec::with_capacity(m),
        se: Vec::with_capacity(m),
        pval: Vec::with_capacity(m),
        chisq: Vec::with_capacity(m),
        nd: Vec::with_capacity(m),
        msx: Vec::with_capacity(m),
        msx_b: Vec::new(),
        mu,
        lut: Vec::with_capacity(m),
        geno,
        vp,
        gc_val,
    };
    let mut idx = Vec::with_capacity(m);
    let mut ref_a = Arena::new();
    for (new, &k) in keep_k.iter().enumerate() {
        let r = first_row[k] as usize;
        let i = uniq[k] as usize;
        idx.push(uniq[k]);
        d.chr.push(bim.chr[i]);
        d.bp.push(bim.bp[i]);
        let (f, b, se) = (cand.f[r], cand.b[r], cand.se[r]);
        d.freq.push(f);
        d.beta.push(b);
        d.se.push(se);
        let chi = b / se;
        let chisq = chi * chi;
        d.chisq.push(chisq);
        d.pval.push(if gc_val > 0.0 { pchisq1(chisq / gc_val) } else { pchisq1(chisq) });
        let msx = 2.0 * f * (1.0 - f);
        d.msx.push(msx);
        d.nd.push((vp - msx * b * b) / (msx * se * se) + 1.0);
        // centred genotype per code: count of the effect allele minus its mean; missing = 0
        let a1 = cand.a1.get(r);
        let x_flip = bim.a1.get(i) != a1;
        let mu_i = d.mu[new];
        let val = |cnt: f64| -> f64 { (if x_flip { 2.0 - cnt } else { cnt }) - mu_i };
        d.lut.push([val(2.0), mu_i - mu_i, val(1.0), val(0.0)]);
        ref_a.push(a1);
    }
    log.say("Calculating the variance of SNP genotypes ...");
    drop(t_phase);
    {
        let _t = crate::prof::time(6);
        d.compute_msx_b();
    }
    let n_candidates = cand.idx.len();
    Ok(Matched { data: d, idx, ref_a, badsnps, freq_badsnps, n_rows: count, n_candidates, n_missing_p, missing_p_kept: keep_missing_p })
}

pub fn write_file(path: &str, content: &[u8]) -> Res<()> {
    let mut f = std::fs::File::create(path).map_err(|_| format!("cannot open the file [{}] to write.", path))?;
    f.write_all(content).map_err(|e| format!("cannot write the file [{}]: {}", path, e))
}

/// The columns every output row starts with: Chr SNP bp refA freq b se p n freq_geno.
fn row_head(s: &mut String, bim: &Bim, mt: &Matched, j: usize, prec: usize) {
    let d = &mt.data;
    let i = mt.idx[j] as usize;
    let _ = write!(s, "{}\t{}\t{}\t{}\t", d.chr[j], bim.name_str(i), d.bp[j], String::from_utf8_lossy(mt.ref_a.get(j)));
    write_g(s, d.freq[j], prec);
    s.push('\t');
    write_g(s, d.beta[j], prec);
    s.push('\t');
    write_g(s, d.se[j], prec);
    s.push('\t');
    write_g(s, d.pval[j], prec);
    s.push('\t');
    write_g(s, d.nd[j], prec);
    s.push('\t');
    write_g(s, 0.5 * d.mu[j], prec);
    s.push('\t');
}

/// `.jma.cojo` and `.ldr.cojo` (`gcta::massoc_slct_output`), as text.
pub fn slct_output(bim: &Bim, mt: &Matched, slct: &[usize], joint: &Triple, rval: &[Vec<f64>], prec: usize) -> (String, String) {
    let gc = if mt.data.gc_val > 0.0 { "_GC" } else { "" };
    let mut s = format!("Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp{}\tn\tfreq_geno\tbJ\tbJ_se\tpJ{}\tLD_r\n", gc, gc);
    for (i, &j) in slct.iter().enumerate() {
        row_head(&mut s, bim, mt, j, prec);
        write_g(&mut s, joint.0[i], prec);
        s.push('\t');
        write_g(&mut s, joint.1[i], prec);
        s.push('\t');
        write_g(&mut s, joint.2[i], prec);
        s.push('\t');
        if i == slct.len() - 1 {
            s.push('0');
        } else {
            write_g(&mut s, rval[i][i + 1], prec);
        }
        s.push('\n');
    }
    let mut l = String::from("SNP\t");
    for &j in slct {
        let _ = write!(l, "{}\t", bim.name_str(mt.idx[j] as usize));
    }
    l.push('\n');
    for (i, &j) in slct.iter().enumerate() {
        let _ = write!(l, "{}\t", bim.name_str(mt.idx[j] as usize));
        for c in 0..slct.len() {
            write_g(&mut l, rval[i][c], prec);
            l.push('\t');
        }
        l.push('\n');
    }
    (s, l)
}

/// `.cma.cojo` (`gcta::massoc_cond_output`), as text. `vals[i]` is printed next to `remain[i]`.
pub fn cond_output(bim: &Bim, mt: &Matched, remain: &[usize], vals: &Triple, out_thresh: f64, prec: usize) -> String {
    let gc = if mt.data.gc_val > 0.0 { "_GC" } else { "" };
    let mut s = format!("Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp{}\tn\tfreq_geno\tbC\tbC_se\tpC{}\n", gc, gc);
    for (i, &j) in remain.iter().enumerate() {
        let (bc, bc_se, pc) = (vals.0[i], vals.1[i], vals.2[i]);
        if out_thresh < 0.0 {
            row_head(&mut s, bim, mt, j, prec);
            if pc > 1.5 {
                s.push_str("NA\tNA\tNA\n");
            } else {
                write_g(&mut s, bc, prec);
                s.push('\t');
                write_g(&mut s, bc_se, prec);
                s.push('\t');
                write_g(&mut s, pc, prec);
                s.push('\n');
            }
        } else if pc < out_thresh {
            row_head(&mut s, bim, mt, j, prec);
            write_g(&mut s, bc, prec);
            s.push('\t');
            write_g(&mut s, bc_se, prec);
            s.push('\t');
            write_g(&mut s, pc, prec);
            s.push('\n');
        }
    }
    s
}

/// What a run produced, as text of the output files.
#[derive(Default)]
pub struct Outputs {
    pub jma: Option<String>,
    pub ldr: Option<String>,
    pub cma: Option<String>,
    pub given: Option<String>,
    /// selection steps: (what, variant name, p-value)
    pub trace: Vec<(String, String, f64)>,
    pub n_selected: usize,
    /// the .cma.cojo rows are the ones GCTA would write
    pub cma_as_stock: bool,
    pub cma_note: Option<String>,
    /// where the result is not what GCTA 1.95.4 writes, and why (empty: as GCTA)
    pub not_as_gcta: Vec<&'static str>,
}

/// The analysis itself on matched data: selection, joint or conditional analysis.
///
/// Returns what was produced and the message GCTA stops with, if it does. GCTA writes some
/// files before it runs into an error (the .given.cojo file of a conditional analysis whose
/// given SNPs turn out to be collinear, for one), so the outputs are kept in that case.
pub fn analyse(bim: &Bim, mt: &Matched, n_keep: usize, o: &Opts, log: &mut Log) -> (Outputs, Option<String>) {
    let mut out = Outputs { cma_as_stock: true, ..Default::default() };
    let err = analyse_into(&mut out, bim, mt, n_keep, o, log).err().map(|e| match e.strip_prefix("ZERO_VARIANCE\t") {
        Some(j) => format!(
            "the SNP [{}] has no variance in the reference panel and comes first in the model; GCTA's result is undefined in this case (it reads memory that was never written, and where that reads as zero it writes NaN).",
            j.parse::<usize>().map(|j| bim.name_str(mt.idx[j] as usize).into_owned()).unwrap_or_default()
        ),
        None => e,
    });
    (out, err)
}

fn analyse_into(out: &mut Outputs, bim: &Bim, mt: &Matched, n_keep: usize, o: &Opts, log: &mut Log) -> Res<()> {
    let d = &mt.data;
    let mut par = Params { wind: o.wind, p_cutoff: o.p, collinear: o.collinear };
    let name = |j: usize| bim.name_str(mt.idx[j] as usize).into_owned();
    if o.slct || o.joint {
        let mut top: u64 = 10_000_000_000;
        if o.top_snps >= 0 {
            top = o.top_snps as u64;
            par.p_cutoff = 0.5;
            log.say("The threshold p-value has been set to 0.5 because of the --cojo-top-SNPs option.");
        }
        log.say("");
        let mut eng = Engine::new(d, par);
        eng.compute_cma = o.want_cma;
        eng.exhaustive = std::env::var("COJO_FAST_EXHAUSTIVE").is_ok();
        let by_chisq = o.zero_ties_by_chisq.unwrap_or(!o.gcta_compat);
        eng.rank_by_chisq = by_chisq;
        let fix_cma = o.cma_rows_aligned.unwrap_or(!o.gcta_compat);
        let mut slct: Vec<usize>;
        let mut sel: Option<SelectOutcome> = None;
        if !o.joint {
            log.say(format!(
                "Performing {} model selection on {} SNPs to select association signals ... (p cutoff = {}; collinearity cutoff = {})",
                if o.alg == 0 { "stepwise" } else { "forward" },
                d.m(),
                g(eng.par.p_cutoff),
                g(eng.par.collinear)
            ));
            log.say(format!("(Assuming complete linkage equilibrium between SNPs which are more than {}Mb away from each other)", g(o.wind as f64 / 1e6)));
            let r = eng.stepwise_slct(o.alg, top);
            for l in eng.log.drain(..) {
                log.say(l);
            }
            if eng.zero_ties > 0 {
                if !by_chisq {
                    log.say(format!(
                        "Note: in {} round(s) of the selection more than one SNP had a conditional p-value of 0 (below the smallest double); as in GCTA 1.95.4 (--exact or --zero-p-ties first), the first of them in panel order was taken, which need not be the strongest.",
                        eng.zero_ties
                    ));
                } else {
                    log.say(format!(
                        "Note: in {} round(s) of the selection more than one SNP had a conditional p-value of 0 (below the smallest double); the one with the largest conditional chi-square was taken. GCTA 1.95.4 takes the first in panel order, a different SNP in {} of these rounds (--exact or --zero-p-ties first reproduces that).",
                        eng.zero_ties, eng.zero_ties_changed
                    ));
                }
            }
            if eng.zero_ties_changed > 0 && by_chisq {
                out.not_as_gcta.push("zero_p_choice");
            }
            let r = r?;
            out.trace = eng.trace.iter().map(|&(w, j, p)| (w.to_string(), name(j), p)).collect();
            slct = r.slct.clone();
            sel = Some(r);
            if slct.is_empty() {
                log.say("No SNPs have been selected.");
                return Ok(());
            }
        } else {
            slct = (0..d.m()).collect();
        }
        log.say(format!("Performing joint analysis on all the {}{}", slct.len(), if o.joint { " SNPs ..." } else { " selected signals ..." }));
        if slct.len() >= n_keep {
            return Err("too many SNPs. The number of SNPs in a joint analysis should not be larger than the sample size.".to_string());
        }
        let joint = eng.massoc_joint(&slct)?;
        let rval = eng.ld_rval(&slct);
        let t_fmt = crate::prof::time(11);
        let (jma, ldr) = slct_output(bim, mt, &slct, &joint, &rval, o.precision);
        drop(t_fmt);
        out.jma = Some(jma);
        out.ldr = Some(ldr);
        out.n_selected = slct.len();
        if let (Some(r), true) = (sel, o.want_cma) {
            // GCTA prints element i of its vectors next to remain[i]
            let stock_defined = r.vecs_snps.is_some() && r.vecs.0.len() >= r.remain.len();
            let aligned = match &r.vecs_snps {
                Some(list) => list.len() == r.remain.len() && r.vecs_slct_len == slct.len(),
                None => false,
            };
            let vals: Triple;
            if stock_defined && (aligned || !fix_cma) {
                vals = r.vecs;
                if !aligned {
                    out.cma_note = Some(
                        "the conditional results in the .cma.cojo file are the ones GCTA 1.95.4 writes (--exact or --cma-rows shifted), but they stand next to the wrong SNPs (GCTA does not remove the results of SNPs it drops in the last round, or of the last SNP it selects). Run without --exact for the aligned results."
                            .to_string(),
                    );
                }
            } else {
                if stock_defined {
                    out.cma_note = Some(
                        "the conditional results in the .cma.cojo file are aligned with their SNPs. GCTA 1.95.4 prints them shifted by one row from the first SNP dropped by the collinearity test in the last round (--gcta-compat reproduces that)."
                            .to_string(),
                    );
                    out.not_as_gcta.push("cma_aligned");
                }
                // GCTA's vectors do not hold the conditional results of `remain`
                vals = if let (Some(list), true) = (&r.vecs_snps, r.vecs_slct_len == slct.len()) {
                    // realign the results of the last round with the variants still remaining
                    let mut v: Triple = (Vec::new(), Vec::new(), Vec::new());
                    let mut k = 0;
                    for &j in &r.remain {
                        while list[k] != j {
                            k += 1;
                        }
                        v.0.push(r.vecs.0[k]);
                        v.1.push(r.vecs.1[k]);
                        v.2.push(r.vecs.2[k]);
                    }
                    v
                } else {
                    eng.cond_recomputed(&slct, &r.remain)?
                };
                out.cma_as_stock = false;
                if !stock_defined {
                    out.cma_note = Some(
                        "GCTA's .cma.cojo file is undefined in this mode (it prints memory beyond the end of its result vectors); the conditional results written here are computed given the selected SNPs."
                            .to_string(),
                    );
                }
            }
            let t_fmt = crate::prof::time(11);
            out.cma = Some(cond_output(bim, mt, &r.remain, &vals, o.out_pc_thresh, o.precision));
            drop(t_fmt);
            if let Some(n) = &out.cma_note {
                log.say(format!("Note: {}", n));
            }
            log.say(format!(
                "({} SNPs eliminated by backward selection and {} SNPs filtered by collinearity test are not included in the output)",
                eng.snpnum_backward, eng.snpnum_collinear
            ));
        }
        return Ok(());
    }
    if let Some(list_file) = &o.cond {
        // gcta::read_fixed_snp
        let list = read_snplist(list_file)?;
        log.say(format!("Reading a list of given SNPs from [{}].", list_file));
        if list.is_empty() {
            return Err(format!("failed to read any SNP from the file [{}].", list_file));
        }
        let set: std::collections::HashSet<&[u8]> = list.iter().map(|v| v.as_slice()).collect();
        let mut pgiven = Vec::new();
        let mut remain = Vec::new();
        for j in 0..d.m() {
            if set.contains(bim.name.get(mt.idx[j] as usize)) {
                pgiven.push(j);
            } else {
                remain.push(j);
            }
        }
        if pgiven.is_empty() {
            return Err("none of the given SNPs can be matched to the genotype and summary data.".to_string());
        }
        log.say(format!("{} of them are matched to the genotype and summary data.", pgiven.len()));
        log.say(format!("Performing single-SNP association analysis conditional on the {} given SNPs ... (collinearity cutoff = {})", pgiven.len(), g(o.collinear)));
        log.say(format!("(Assuming complete linkage equilibrium between SNPs which are more than {}Mb away from each other)", g(o.wind as f64 / 1e6)));
        let mut s = String::from("Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp\n");
        for &j in &pgiven {
            let _ = write!(s, "{}\t{}\t{}\t{}\t", d.chr[j], name(j), d.bp[j], String::from_utf8_lossy(mt.ref_a.get(j)));
            write_g(&mut s, d.freq[j], o.precision);
            s.push('\t');
            write_g(&mut s, d.beta[j], o.precision);
            s.push('\t');
            write_g(&mut s, d.se[j], o.precision);
            s.push('\t');
            write_g(&mut s, d.pval[j], o.precision);
            s.push('\n');
        }
        out.given = Some(s);
        let mut eng = Engine::new(d, par);
        let vals = eng.massoc_cond(&pgiven, &remain)?;
        out.cma = Some(cond_output(bim, mt, &remain, &vals, o.out_pc_thresh, o.precision));
        return Ok(());
    }
    Err("no analysis has been launched by the option(s)".to_string())
}

/// Everything one run produces, as text; nothing is written here.
#[derive(Default)]
pub struct JobResult {
    pub out: Outputs,
    pub badsnps: Option<String>,
    pub freq_badsnps: Option<String>,
    pub n_rows: usize,
    pub n_candidates: usize,
    pub n_matched: usize,
    /// the message GCTA stops with, if the run ends in an error
    pub error: Option<String>,
}

/// One run on a loaded panel with the summary statistics given as the content of a .ma file.
pub fn run_job(base: &PanelBase, o: &Opts, ma: &[u8], ma_name: &str, log: &mut Log) -> JobResult {
    let mut r = JobResult::default();
    let panel = match Panel::new(base, o, log) {
        Ok(p) => p,
        Err(e) => {
            r.error = Some(e);
            return r;
        }
    };
    let mt = match read_and_match(&panel, o, ma, ma_name, log) {
        Ok(m) => m,
        Err(e) => {
            r.badsnps = e.badsnps;
            r.freq_badsnps = e.freq_badsnps;
            r.error = Some(e.msg);
            return r;
        }
    };
    r.n_rows = mt.n_rows;
    r.n_candidates = mt.n_candidates;
    r.n_matched = mt.data.m();
    let (out, err) = analyse(panel.bim, &mt, panel.n_keep, o, log);
    r.out = out;
    if mt.missing_p_kept && mt.n_missing_p > 0 {
        r.out.not_as_gcta.push("missing_p_kept");
    }
    r.error = err;
    r.badsnps = mt.badsnps;
    r.freq_badsnps = mt.freq_badsnps;
    r
}

/// One stock-compatible run: read everything, analyse, write GCTA's output files.
pub fn run_single(o: &Opts, log: &mut Log) -> Res<Outputs> {
    let ma = read_file(&o.cojo_file)?;
    // the variant names this run can ask the panel for: the first field of every line of the
    // summary statistics, the SNP lists and the single SNPs named in the options
    let mut interest: std::collections::HashSet<Vec<u8>> = std::collections::HashSet::new();
    for line in ma.split(|&c| c == b'\n').skip(1) {
        if let Some(t) = tokens(line).next() {
            if !interest.contains(t) {
                interest.insert(t.to_vec());
            }
        }
    }
    for f in [&o.extract, &o.exclude].into_iter().flatten() {
        // a list that cannot be read is reported later, in GCTA's order of messages
        if let Ok(list) = read_snplist(f) {
            interest.extend(list);
        }
    }
    for nm in [&o.extract_snp, &o.exclude_snp].into_iter().flatten() {
        interest.insert(nm.as_bytes().to_vec());
    }
    let base = PanelBase::load_for(&o.bfile, &interest)?;
    drop(interest);
    let r = run_job(&base, o, &ma, &o.cojo_file, log);
    drop(ma);
    if let Some(s) = &r.badsnps {
        write_file(&format!("{}.badsnps", o.out), s.as_bytes())?;
    }
    if let Some(s) = &r.freq_badsnps {
        write_file(&format!("{}.freq.badsnps", o.out), s.as_bytes())?;
    }
    let out = r.out;
    if let Some(s) = &out.given {
        let p = format!("{}.given.cojo", o.out);
        log.say(format!("Saving the summary statistics of the given SNPs in the file [{}] ...", p));
        write_file(&p, s.as_bytes())?;
    }
    if let Some(e) = r.error {
        return Err(e);
    }
    if let Some(s) = &out.jma {
        let p = format!("{}.jma.cojo", o.out);
        log.say(format!("Saving the {} {} to [{}] ...", out.n_selected, if o.joint { "SNPs (joint analysis result)" } else { "independent signals" }, p));
        write_file(&p, s.as_bytes())?;
    }
    if let Some(s) = &out.ldr {
        let p = format!("{}.ldr.cojo", o.out);
        log.say(format!("Saving the LD structure of {} {} to [{}] ...", out.n_selected, if o.joint { "SNPs" } else { "independent signals" }, p));
        write_file(&p, s.as_bytes())?;
    }
    if let Some(s) = &out.cma {
        let p = format!("{}.cma.cojo", o.out);
        log.say(format!("Saving the conditional analysis results to [{}] ...", p));
        write_file(&p, s.as_bytes())?;
    }
    Ok(out)
}
