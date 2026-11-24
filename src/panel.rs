//! PLINK1 binary fileset: the sample file, the variant file and the genotype file, read the
//! way GCTA reads them (`gcta::read_famfile`, `read_bimfile`, `read_bedfile` in main/data.cpp).

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::Read;
use std::os::unix::fs::FileExt;

use crate::fmtg::atoi;

pub type Res<T> = Result<T, String>;

/// GCTA's `StrFunc::to_upper`: a-z only.
pub fn to_upper(s: &mut [u8]) {
    for c in s.iter_mut() {
        if *c >= b'a' && *c <= b'z' {
            *c -= 32;
        }
    }
}

#[inline]
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// White-space separated tokens of a byte slice.
pub fn tokens(line: &[u8]) -> impl Iterator<Item = &[u8]> {
    line.split(|&c| is_space(c)).filter(|t| !t.is_empty())
}

pub fn read_file(path: &str) -> Res<Vec<u8>> {
    let mut f = File::open(path).map_err(|_| format!("cannot open the file [{}] to read.", path))?;
    let mut v = Vec::new();
    f.read_to_end(&mut v).map_err(|e| format!("cannot read the file [{}]: {}", path, e))?;
    Ok(v)
}

/// The sample file. GCTA reads it as a stream of white-space separated tokens, six per sample.
pub struct Fam {
    pub fid: Vec<String>,
    pub pid: Vec<String>,
    pub sex: Vec<i32>,
}

impl Fam {
    pub fn read(path: &str) -> Res<Fam> {
        let buf = read_file(path)?;
        let mut fam = Fam { fid: Vec::new(), pid: Vec::new(), sex: Vec::new() };
        let mut it = tokens(&buf);
        // while (Fam) { Fam >> fid; if (eof) break; ... six tokens; missing ones repeat the last }
        let mut last = String::new();
        loop {
            let Some(t) = it.next() else { break };
            last = String::from_utf8_lossy(t).into_owned();
            fam.fid.push(last.clone());
            let mut nxt = |last: &mut String| {
                if let Some(t) = it.next() {
                    *last = String::from_utf8_lossy(t).into_owned();
                }
                last.clone()
            };
            fam.pid.push(nxt(&mut last));
            let _fa = nxt(&mut last);
            let _mo = nxt(&mut last);
            fam.sex.push(atoi(&nxt(&mut last)));
            let _ph = nxt(&mut last);
        }
        // init_keep: duplicate individuals are an error
        let mut seen = std::collections::HashSet::with_capacity(fam.fid.len());
        for i in 0..fam.fid.len() {
            if !seen.insert((fam.fid[i].as_str(), fam.pid[i].as_str())) {
                // GCTA's key is fid + ":" + pid
                return Err(format!("Duplicate individual ID found: \"{}\t{}\".", fam.fid[i], fam.pid[i]));
            }
        }
        Ok(fam)
    }
    pub fn n(&self) -> usize {
        self.fid.len()
    }
}

/// Byte strings stored back to back.
#[derive(Default)]
pub struct Arena {
    buf: Vec<u8>,
    off: Vec<u64>,
}

impl Arena {
    pub fn new() -> Arena {
        Arena { buf: Vec::new(), off: vec![0] }
    }
    pub fn push(&mut self, s: &[u8]) {
        self.buf.extend_from_slice(s);
        self.off.push(self.buf.len() as u64);
    }
    #[inline]
    pub fn get(&self, i: usize) -> &[u8] {
        &self.buf[self.off[i] as usize..self.off[i + 1] as usize]
    }
    pub fn len(&self) -> usize {
        self.off.len() - 1
    }
}

#[inline]
fn hash_bytes(s: &[u8]) -> u64 {
    // eight bytes at a time: multiply, fold, with the length mixed in
    const K: u64 = 0x9E3779B97F4A7C15;
    let mut h: u64 = (s.len() as u64).wrapping_mul(K) ^ 0xcbf29ce484222325;
    let mut chunks = s.chunks_exact(8);
    for c in &mut chunks {
        let v = u64::from_le_bytes([c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]]);
        h = (h ^ v).wrapping_mul(K);
        h ^= h >> 29;
    }
    let r = chunks.remainder();
    if !r.is_empty() {
        let mut b = [0u8; 8];
        b[..r.len()].copy_from_slice(r);
        h = (h ^ u64::from_le_bytes(b)).wrapping_mul(K);
        h ^= h >> 29;
    }
    h = h.wrapping_mul(0xD6E8FEB86659FD93);
    h ^ (h >> 32)
}

/// The variant file. Names are those GCTA ends up with: a name that occurred before in the
/// file is renamed to `<name>_<row number>` (`gcta::init_include`).
///
/// Two ways to read it. `read` indexes every name (for the batch mode, where one panel serves
/// many runs). `read_for` is given the names a single run can ask for (the SNP column of the
/// summary statistics and the names in SNP lists) and keeps name and alleles of those
/// variants only: reading the file of a 15-million-variant panel then takes about a second
/// instead of six. Both give the same answers for the names that are asked for.
pub struct Bim {
    pub chr: Vec<i32>,
    pub bp: Vec<i32>,
    /// names and alleles by variant; empty for variants outside the names of interest
    pub name: Arena,
    pub a1: Arena,
    pub a2: Arena,
    table: Vec<u32>,
    mask: usize,
    /// index of the names of interest (`read_for`)
    small: Option<HashMap<Vec<u8>, u32>>,
    /// GCTA stops reading at the first line whose chromosome is not an integer and keeps one
    /// meaningless extra variant; this is its 1-based line number, if that happened.
    pub stopped_at_line: Option<usize>,
    pub n_renamed: usize,
}

/// A set of names with a fast hash (probed once per line of the variant file).
struct NameSet<'a> {
    table: Vec<u32>,
    names: Vec<&'a [u8]>,
    mask: usize,
}

impl<'a> NameSet<'a> {
    fn new(set: &'a HashSet<Vec<u8>>) -> NameSet<'a> {
        let cap = (set.len() * 2 + 16).next_power_of_two();
        let mut t = NameSet { table: vec![0u32; cap], names: Vec::with_capacity(set.len()), mask: cap - 1 };
        for nm in set {
            let mut h = hash_bytes(nm) as usize & t.mask;
            while t.table[h] != 0 {
                h = (h + 1) & t.mask;
            }
            t.names.push(nm.as_slice());
            t.table[h] = t.names.len() as u32;
        }
        t
    }
    #[inline]
    fn contains(&self, nm: &[u8]) -> bool {
        let mut h = hash_bytes(nm) as usize & self.mask;
        loop {
            let e = self.table[h];
            if e == 0 {
                return false;
            }
            if self.names[(e - 1) as usize] == nm {
                return true;
            }
            h = (h + 1) & self.mask;
        }
    }
}

/// Split a line of the variant file into its first six fields.
#[inline]
fn six_fields(line: &[u8]) -> Option<[&[u8]; 6]> {
    let mut out: [&[u8]; 6] = [&[]; 6];
    let mut k = 0;
    let mut i = 0;
    let n = line.len();
    while k < 6 {
        while i < n && is_space(line[i]) {
            i += 1;
        }
        if i >= n {
            return None;
        }
        let s = i;
        while i < n && !is_space(line[i]) {
            i += 1;
        }
        out[k] = &line[s..i];
        k += 1;
    }
    Some(out)
}

/// Non-negative decimal integer without sign: the common case of chromosome and position.
#[inline]
fn fast_uint(t: &[u8]) -> Option<i32> {
    if t.is_empty() || t.len() > 9 {
        return None;
    }
    let mut v: i32 = 0;
    for &c in t {
        if !c.is_ascii_digit() {
            return None;
        }
        v = v * 10 + (c - b'0') as i32;
    }
    Some(v)
}

impl Bim {
    pub fn n(&self) -> usize {
        self.chr.len()
    }

    /// Index of the variant GCTA's name map gives for `name`. After `read_for` only names of
    /// interest can be found.
    #[inline]
    pub fn find(&self, name: &[u8]) -> Option<usize> {
        if let Some(m) = &self.small {
            return m.get(name).map(|&i| i as usize);
        }
        let mut h = hash_bytes(name) as usize & self.mask;
        loop {
            let e = self.table[h];
            if e == 0 {
                return None;
            }
            let i = (e - 1) as usize;
            if self.name.get(i) == name {
                return Some(i);
            }
            h = (h + 1) & self.mask;
        }
    }

    fn insert(&mut self, i: usize) -> bool {
        let name_hash = hash_bytes(self.name.get(i));
        let mut h = name_hash as usize & self.mask;
        loop {
            let e = self.table[h];
            if e == 0 {
                self.table[h] = (i + 1) as u32;
                return true;
            }
            if self.name.get((e - 1) as usize) == self.name.get(i) {
                return false; // std::map::insert keeps the first
            }
            h = (h + 1) & self.mask;
        }
    }

    /// Read the file and index every name.
    pub fn read(path: &str) -> Res<Bim> {
        Bim::read_impl(path, None)
    }

    /// Read the file for a run that only asks for the names in `interest`.
    pub fn read_for(path: &str, interest: &HashSet<Vec<u8>>) -> Res<Bim> {
        Bim::read_impl(path, Some(interest))
    }

    fn read_impl(path: &str, interest: Option<&HashSet<Vec<u8>>>) -> Res<Bim> {
        let buf = read_file(path)?;
        let approx = memchr::memchr_iter(b'\n', &buf).count() + 1;
        if approx >= u32::MAX as usize {
            return Err(format!("[{}] has too many variants.", path));
        }
        let mut bim = Bim {
            chr: Vec::with_capacity(approx),
            bp: Vec::with_capacity(approx),
            name: Arena::new(),
            a1: Arena::new(),
            a2: Arena::new(),
            table: Vec::new(),
            mask: 0,
            small: None,
            stopped_at_line: None,
            n_renamed: 0,
        };
        bim.name.off.reserve(approx);
        bim.a1.off.reserve(approx);
        bim.a2.off.reserve(approx);
        // A variant whose name occurred before is renamed <name>_<row>. With an index of the
        // names of interest only, a renamed variant matters if its new name is of interest;
        // that needs the knowledge whether the old name occurred before, which is only kept
        // for names of interest. So names of interest of the form <prefix>_<number> make
        // their prefix a name of interest too.
        let mut extended: Option<HashSet<Vec<u8>>> = None;
        if let Some(set) = interest {
            let mut ext: HashSet<Vec<u8>> = HashSet::new();
            for nm in set {
                if let Some(k) = nm.iter().rposition(|&c| c == b'_') {
                    if k + 1 < nm.len() && nm[k + 1..].iter().all(|c| c.is_ascii_digit()) {
                        ext.insert(nm[..k].to_vec());
                    }
                }
            }
            if !ext.is_empty() {
                ext.extend(set.iter().cloned());
                extended = Some(ext);
            }
            bim.small = Some(HashMap::with_capacity(set.len() * 2));
        } else {
            let cap = (approx * 2).next_power_of_two().max(16);
            bim.table = vec![0u32; cap];
            bim.mask = cap - 1;
        }
        let interest: Option<&HashSet<Vec<u8>>> = match (&extended, interest) {
            (Some(e), _) => Some(e),
            (None, i) => i,
        };
        // the names of interest in a table that is cheap to probe once per line of the file
        let probe: Option<NameSet> = interest.map(NameSet::new);
        let mut pos = 0usize;
        let mut line_no = 0usize;
        let mut tmp: Vec<u8> = Vec::new();
        while pos < buf.len() {
            let end = memchr::memchr(b'\n', &buf[pos..]).map(|e| pos + e).unwrap_or(buf.len());
            let line = &buf[pos..end];
            pos = end + 1;
            line_no += 1;
            let Some([c, nm, dst, bp, a1, a2]) = six_fields(line) else {
                if tokens(line).next().is_none() {
                    continue; // empty line
                }
                return Err(format!("line {} of [{}] has fewer than six columns.", line_no, path));
            };
            let ci = fast_uint(c).or_else(|| parse_int_strict(c));
            let bpi = fast_uint(bp).or_else(|| parse_int_strict(bp));
            let dst_ok = dst == b"0" || std::str::from_utf8(dst).ok().and_then(|s| s.parse::<f64>().ok()).is_some();
            if ci.is_none() || bpi.is_none() || !dst_ok {
                if ci.is_none() {
                    // `Bim >> ibuf` fails: GCTA appends one variant made of left-over values
                    // (chromosome 0, the previous name, which it then renames as a duplicate,
                    // position 0, the previous second allele twice) and stops reading. No
                    // summary statistic can sensibly name that variant; it is kept without a
                    // name so that the counts agree.
                    bim.chr.push(0);
                    bim.bp.push(0);
                    bim.name.push(b"");
                    bim.a1.push(b"");
                    bim.a2.push(b"");
                    bim.stopped_at_line = Some(line_no);
                    break;
                }
                return Err(format!("line {} of [{}] cannot be read (genetic distance or position is not a number).", line_no, path));
            }
            let i = bim.chr.len();
            bim.chr.push(ci.unwrap());
            bim.bp.push(bpi.unwrap());
            match &probe {
                None => {
                    // every name is indexed
                    if bim.find(nm).is_some() {
                        tmp.clear();
                        tmp.extend_from_slice(nm);
                        tmp.push(b'_');
                        tmp.extend_from_slice((i + 1).to_string().as_bytes());
                        bim.name.push(&tmp);
                        bim.n_renamed += 1;
                    } else {
                        bim.name.push(nm);
                    }
                    bim.insert(i);
                    bim.push_alleles(a1, a2);
                }
                Some(set) => {
                    if !set.contains(nm) {
                        // not asked for, and no name asked for can come from renaming it
                        bim.name.push(b"");
                        bim.a1.push(b"");
                        bim.a2.push(b"");
                        continue;
                    }
                    let small = bim.small.as_mut().unwrap();
                    if small.contains_key(nm) {
                        // occurred before: GCTA renames this one
                        tmp.clear();
                        tmp.extend_from_slice(nm);
                        tmp.push(b'_');
                        tmp.extend_from_slice((i + 1).to_string().as_bytes());
                        bim.n_renamed += 1;
                        if set.contains(&tmp) && !small.contains_key(&tmp) {
                            small.insert(tmp.clone(), i as u32);
                        }
                        bim.name.push(&tmp);
                    } else {
                        small.insert(nm.to_vec(), i as u32);
                        bim.name.push(nm);
                    }
                    bim.push_alleles(a1, a2);
                }
            }
        }
        Ok(bim)
    }

    fn push_alleles(&mut self, a1: &[u8], a2: &[u8]) {
        let s = self.a1.buf.len();
        self.a1.push(a1);
        to_upper(&mut self.a1.buf[s..]);
        let s = self.a2.buf.len();
        self.a2.push(a2);
        to_upper(&mut self.a2.buf[s..]);
    }

    pub fn name_str(&self, i: usize) -> std::borrow::Cow<'_, str> {
        String::from_utf8_lossy(self.name.get(i))
    }
}

/// A token that is an integer as a C++ stream reads it, and nothing else.
fn parse_int_strict(t: &[u8]) -> Option<i32> {
    let s = std::str::from_utf8(t).ok()?;
    let s2 = s.strip_prefix('+').unwrap_or(s);
    if s2.is_empty() || !s2.bytes().enumerate().all(|(k, c)| c.is_ascii_digit() || (k == 0 && c == b'-')) {
        return None;
    }
    s2.parse::<i64>().ok().and_then(|v| i32::try_from(v).ok())
}

/// Genotypes of a set of variants for the kept samples, two bits per sample in PLINK's coding
/// (0 = two copies of the first allele, 1 = missing, 2 = heterozygous, 3 = none), four samples
/// per byte, low bits first. Bits beyond the last sample of a variant are 0.
pub struct Geno {
    /// number of samples
    pub n: usize,
    /// bytes per variant
    pub bpv: usize,
    pub data: Vec<u8>,
}

impl Geno {
    #[inline]
    pub fn snp(&self, j: usize) -> &[u8] {
        &self.data[j * self.bpv..(j + 1) * self.bpv]
    }
}

pub struct Bed {
    file: File,
    n_fam: usize,
    bytes_per_snp: usize,
    path: String,
}

impl Bed {
    pub fn open(path: &str, n_fam: usize, n_snp: usize) -> Res<Bed> {
        let file = File::open(path).map_err(|_| format!("cannot open the file [{}] to read.", path))?;
        let mut magic = [0u8; 3];
        file.read_exact_at(&mut magic, 0).map_err(|_| "problem with the BED file ... has the FAM/BIM file been changed?".to_string())?;
        if magic[0] != 0x6c || magic[1] != 0x1b {
            return Err(format!("[{}] is not a PLINK binary genotype file (wrong first bytes).", path));
        }
        if magic[2] != 1 {
            return Err(format!("[{}] is in individual-major mode; only the SNP-major mode is supported.", path));
        }
        let bytes_per_snp = n_fam.div_ceil(4);
        let want = 3 + (bytes_per_snp as u64) * (n_snp as u64);
        let have = file.metadata().map_err(|e| e.to_string())?.len();
        if have < want {
            return Err("problem with the BED file ... has the FAM/BIM file been changed?".to_string());
        }
        Ok(Bed { file, n_fam, bytes_per_snp, path: path.to_string() })
    }

    /// Read the variants `idx` (ascending) for the samples `keep` (ascending positions in the
    /// sample file; `None` = all samples).
    pub fn read(&self, idx: &[u32], keep: Option<&[u32]>) -> Res<Geno> {
        let n = keep.map(|k| k.len()).unwrap_or(self.n_fam);
        let bpv = n.div_ceil(4);
        let mut data = vec![0u8; bpv * idx.len()];
        let bps = self.bytes_per_snp;
        let mut raw: Vec<u8> = Vec::new();
        // read runs of nearby variants with one call
        let mut a = 0usize;
        while a < idx.len() {
            let mut b = a + 1;
            while b < idx.len() && (idx[b] - idx[b - 1]) as usize <= 16 && (idx[b] - idx[a]) as usize * bps < (8 << 20) {
                b += 1;
            }
            let first = idx[a] as usize;
            let span = (idx[b - 1] as usize - first + 1) * bps;
            raw.resize(span, 0);
            self.file
                .read_exact_at(&mut raw, 3 + (first as u64) * (bps as u64))
                .map_err(|_| format!("problem with the BED file [{}] ... has the FAM/BIM file been changed?", self.path))?;
            for k in a..b {
                let src = &raw[(idx[k] as usize - first) * bps..(idx[k] as usize - first + 1) * bps];
                let dst = &mut data[k * bpv..(k + 1) * bpv];
                match keep {
                    None => {
                        dst.copy_from_slice(src);
                        // clear the padding bits of the last byte
                        let rem = n % 4;
                        if rem != 0 {
                            dst[bpv - 1] &= (1u8 << (2 * rem)) - 1;
                        }
                    }
                    Some(kp) => {
                        for (o, &s) in kp.iter().enumerate() {
                            let s = s as usize;
                            let code = (src[s >> 2] >> ((s & 3) * 2)) & 3;
                            dst[o >> 2] |= code << ((o & 3) * 2);
                        }
                    }
                }
            }
            a = b;
        }
        Ok(Geno { n, bpv, data })
    }
}

/// Number of copies of the first allele for the three non-missing codes, per PLINK code.
pub const CODE_COUNT: [f64; 4] = [2.0, f64::NAN, 1.0, 0.0];

/// Counts of the four codes among the first `n` samples of a packed variant.
pub fn code_counts(codes: &[u8], n: usize) -> [u64; 4] {
    // count per byte with a table: 4 codes per byte
    static TABLE: std::sync::OnceLock<Vec<[u8; 4]>> = std::sync::OnceLock::new();
    let t = TABLE.get_or_init(|| {
        (0..256usize)
            .map(|b| {
                let mut c = [0u8; 4];
                for k in 0..4 {
                    c[(b >> (2 * k)) & 3] += 1;
                }
                c
            })
            .collect()
    });
    let mut c = [0u64; 4];
    for &b in codes {
        let e = &t[b as usize];
        c[0] += e[0] as u64;
        c[1] += e[1] as u64;
        c[2] += e[2] as u64;
        c[3] += e[3] as u64;
    }
    // padding positions hold code 0
    let pad = codes.len() * 4 - n;
    c[0] -= pad as u64;
    c
}
