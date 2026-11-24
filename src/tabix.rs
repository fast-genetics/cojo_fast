//! Reading a window out of a bgzip-compressed, tabix-indexed table without the tabix program.
//!
//! Only what the batch mode needs: point records (one position per line), a `.tbi` index, and
//! the query "all lines of chromosome C with start <= position <= end". The linear index of
//! the .tbi gives the file offset of the first record in each 16 kb window; reading starts
//! there and stops at the first record past the end. The lines returned are the ones
//! `tabix file C:start-end` prints. (The same reader is part of susie_fast, where it was
//! checked against tabix on 1,200 windows.)
use flate2::{Decompress, FlushDecompress};
use std::collections::HashMap;
use std::fs::File;
use std::io::Read;
use std::os::unix::fs::FileExt;

pub struct Tbi {
    col_seq: usize, col_beg: usize, meta: u8, zero_based: bool,
    refs: HashMap<String, usize>,
    /// per reference: linear index (virtual offsets) and the smallest chunk start
    linear: Vec<Vec<u64>>, first: Vec<u64>,
}

fn rd_i32(b: &[u8], o: &mut usize) -> Result<i32, String> {
    let v = b.get(*o..*o + 4).ok_or("index is truncated")?; *o += 4;
    Ok(i32::from_le_bytes(v.try_into().unwrap()))
}
fn rd_u64(b: &[u8], o: &mut usize) -> Result<u64, String> {
    let v = b.get(*o..*o + 8).ok_or("index is truncated")?; *o += 8;
    Ok(u64::from_le_bytes(v.try_into().unwrap()))
}

impl Tbi {
    pub fn load(data_path: &str) -> Result<Tbi, String> {
        let path = format!("{data_path}.tbi");
        let raw = std::fs::read(&path).map_err(|e| format!("cannot read the index {path}: {e} (the table must be bgzip-compressed and indexed with tabix)"))?;
        let mut b = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut b).map_err(|e| format!("{path}: {e}"))?;
        if b.len() < 36 || &b[..4] != b"TBI\x01" { return Err(format!("{path} is not a tabix index")); }
        let mut o = 4;
        let n_ref = rd_i32(&b, &mut o)? as usize;
        let format = rd_i32(&b, &mut o)?;
        let col_seq = rd_i32(&b, &mut o)? as usize;
        let col_beg = rd_i32(&b, &mut o)? as usize;
        let _col_end = rd_i32(&b, &mut o)?;
        let meta = rd_i32(&b, &mut o)? as u8;
        let _skip = rd_i32(&b, &mut o)?;
        let l_nm = rd_i32(&b, &mut o)? as usize;
        let names = b.get(o..o + l_nm).ok_or("index is truncated")?; o += l_nm;
        let refs: HashMap<String, usize> = names.split(|&c| c == 0).filter(|s| !s.is_empty()).enumerate()
            .map(|(i, s)| (String::from_utf8_lossy(s).to_string(), i)).collect();
        let (mut linear, mut first) = (Vec::with_capacity(n_ref), Vec::with_capacity(n_ref));
        for _ in 0..n_ref {
            let n_bin = rd_i32(&b, &mut o)?;
            let mut min_beg = u64::MAX;
            for _ in 0..n_bin {
                let bin = rd_i32(&b, &mut o)? as u32;
                let n_chunk = rd_i32(&b, &mut o)?;
                for _ in 0..n_chunk {
                    let beg = rd_u64(&b, &mut o)?; let _end = rd_u64(&b, &mut o)?;
                    if bin != 37450 && beg < min_beg { min_beg = beg; } // 37450 is the metadata pseudo-bin
                }
            }
            let n_intv = rd_i32(&b, &mut o)? as usize;
            let mut l = Vec::with_capacity(n_intv);
            for _ in 0..n_intv { l.push(rd_u64(&b, &mut o)?); }
            linear.push(l); first.push(min_beg);
        }
        if col_seq == 0 || col_beg == 0 { return Err(format!("{path}: unexpected column layout")); }
        Ok(Tbi { col_seq: col_seq - 1, col_beg: col_beg - 1, meta, zero_based: format & 0x10000 != 0, refs, linear, first })
    }

    /// The lines of `chr` with start <= position <= end (1-based, inclusive), without newlines.
    pub fn query(&self, file: &File, chr: &str, start: u64, end: u64) -> Result<Vec<Vec<u8>>, String> {
        self.query_with(file, chr, start, end, |_| true)
    }

    /// Like `query`, keeping only the lines for which `keep` returns true.
    pub fn query_with<F: FnMut(&[u8]) -> bool>(&self, file: &File, chr: &str, start: u64, end: u64, mut keep: F) -> Result<Vec<Vec<u8>>, String> {
        let mut out = Vec::new();
        // the table may name chromosomes with or without "chr"
        let bare = chr.strip_prefix("chr").unwrap_or(chr);
        let with = format!("chr{bare}");
        let Some((chr, &rid)) = [chr, bare, with.as_str()].iter().find_map(|c| self.refs.get_key_value(*c)) else { return Ok(out) };
        let chr = chr.as_str();
        let lin = &self.linear[rid];
        let win = (start.max(1) - 1) >> 14;
        if self.first[rid] == u64::MAX { return Ok(out); }
        // the first record at or after this window; an unset entry falls back towards the start
        let mut voff = self.first[rid];
        if (win as usize) < lin.len() {
            let mut w = win as usize;
            loop {
                if lin[w] != 0 { voff = lin[w].max(self.first[rid]); break; }
                if w == 0 { break; }
                w -= 1;
            }
        } else if !lin.is_empty() {
            // beyond the last window that holds a record of this chromosome: start at the last one
            voff = lin[lin.len() - 1].max(self.first[rid]);
        }
        let (mut coff, mut uoff) = (voff >> 16, (voff & 0xffff) as usize);
        let mut line: Vec<u8> = Vec::new();
        let mut header = [0u8; 18];
        let mut comp: Vec<u8> = Vec::new();
        let mut data: Vec<u8> = Vec::with_capacity(65536);
        'blocks: loop {
            // one BGZF block: gzip header with the BC extra field holding the block size
            match file.read_at(&mut header, coff) { Ok(18) => {}, Ok(_) => break, Err(e) => return Err(format!("reading a block: {e}")) }
            if header[0] != 31 || header[1] != 139 || header[10] != 6 || header[11] != 0 || header[12] != b'B' || header[13] != b'C' {
                return Err("the table is not bgzip-compressed (compress it with bgzip, not gzip)".into());
            }
            let bsize = u16::from_le_bytes([header[16], header[17]]) as usize + 1;
            comp.resize(bsize - 18, 0);
            file.read_exact_at(&mut comp, coff + 18).map_err(|e| format!("reading a block: {e}"))?;
            let isize = u32::from_le_bytes(comp[bsize - 18 - 4..].try_into().unwrap()) as usize;
            data.clear(); data.resize(isize, 0);
            if isize > 0 {
                let mut d = Decompress::new(false);
                d.decompress(&comp[..bsize - 18 - 8], &mut data, FlushDecompress::Finish).map_err(|e| format!("decompressing a block: {e}"))?;
                if d.total_out() as usize != isize { return Err("a compressed block is damaged".into()); }
            }
            let mut pos = uoff.min(data.len());
            uoff = 0;
            while pos < data.len() {
                let nl = data[pos..].iter().position(|&c| c == b'\n');
                match nl {
                    None => { line.extend_from_slice(&data[pos..]); pos = data.len(); }
                    Some(k) => {
                        line.extend_from_slice(&data[pos..pos + k]);
                        pos += k + 1;
                        if line.last() == Some(&b'\r') { line.pop(); }
                        if !line.is_empty() && line[0] != self.meta {
                            let mut f = line.split(|&c| c == b'\t');
                            let (mut c_seq, mut c_beg): (&[u8], &[u8]) = (&[], &[]);
                            for (i, field) in f.by_ref().enumerate() {
                                if i == self.col_seq { c_seq = field; }
                                if i == self.col_beg { c_beg = field; }
                                if i >= self.col_seq.max(self.col_beg) { break; }
                            }
                            // records are sorted, so another chromosome means this one is finished
                            if c_seq != chr.as_bytes() { break 'blocks; }
                            let p: u64 = std::str::from_utf8(c_beg).ok().and_then(|s| s.parse().ok()).ok_or("a position in the table is not an integer")?;
                            let p = if self.zero_based { p + 1 } else { p };
                            if p > end { break 'blocks; }
                            if p >= start && keep(&line) { out.push(std::mem::take(&mut line)); }
                        }
                        line.clear();
                    }
                }
            }
            coff += bsize as u64;
        }
        Ok(out)
    }
}

/// The first line of a bgzip- or gzip-compressed text file (the header of a table).
pub fn first_line(path: &str) -> Result<String, String> {
    let f = File::open(path).map_err(|e| format!("cannot open {path}: {e}"))?;
    let mut d = flate2::read::MultiGzDecoder::new(f);
    let mut out = Vec::new();
    let mut buf = [0u8; 4096];
    loop {
        let n = d.read(&mut buf).map_err(|e| format!("{path}: {e}"))?;
        if n == 0 {
            break;
        }
        if let Some(k) = buf[..n].iter().position(|&c| c == b'\n') {
            out.extend_from_slice(&buf[..k]);
            break;
        }
        out.extend_from_slice(&buf[..n]);
    }
    if out.last() == Some(&b'\r') {
        out.pop();
    }
    Ok(String::from_utf8_lossy(&out).into_owned())
}
