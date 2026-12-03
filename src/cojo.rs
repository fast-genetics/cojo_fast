//! The COJO algorithm of GCTA (main/joint_meta.cpp), function for function.
//!
//! The functions keep GCTA's names (`init_B`, `insert_B_and_Z`, `massoc_cond`, `slct_entry`,
//! ...) and do the same floating-point operations in the same order, so the numbers are the
//! ones GCTA computes. What differs is the bookkeeping around them:
//!
//! * GCTA rebuilds the centred genotype vector of a variant every time it is needed; here the
//!   sums run over the packed genotypes (kernels.rs).
//! * GCTA stores the matrix Z (selected variants x all variants) as an Eigen sparse matrix and
//!   copies it at every step; here every selected variant keeps one row over its window.
//!   Eigen's copies drop entries that are exactly zero, and that is reproduced: a row keeps
//!   its explicit zeros until the next insertion or removal (`fresh`).

use rayon::prelude::*;

use crate::kernels::{dot_codes, dot_codes_x4, sqnorm_codes, sqnorm_codes_x4};
use crate::panel::Geno;
use crate::sparse::{redux_sum, ColMat, Ldlt, LowerMat};
use fast_dcdflib::pchisq1;

/// Everything GCTA holds per matched variant after `init_massoc`.
pub struct Data {
    /// number of samples of the reference panel in use (`_keep.size()`)
    pub n: usize,
    pub chr: Vec<i32>,
    pub bp: Vec<i32>,
    pub freq: Vec<f64>,
    pub beta: Vec<f64>,
    pub se: Vec<f64>,
    pub pval: Vec<f64>,
    pub chisq: Vec<f64>,
    pub nd: Vec<f64>,
    pub msx: Vec<f64>,
    pub msx_b: Vec<f64>,
    /// `_mu`: mean count of the summary statistics' effect allele in the panel
    pub mu: Vec<f64>,
    /// centred genotype value per 2-bit code
    pub lut: Vec<[f64; 4]>,
    pub geno: Geno,
    /// `_jma_Vp`
    pub vp: f64,
    /// `_GC_val` (-1 = no genomic control)
    pub gc_val: f64,
}

impl Data {
    pub fn m(&self) -> usize {
        self.chr.len()
    }
    /// `x_i.dot(x_j) / n`
    #[inline]
    pub fn cov(&self, i: usize, j: usize) -> f64 {
        dot_codes(self.geno.snp(i), &self.lut[i], self.geno.snp(j), &self.lut[j], self.n) / self.n as f64
    }
    /// `cov(s, j)` for every `j` of `js`, appended to `out` (four at a time; the values are
    /// those of `cov`).
    pub fn cov_many(&self, s: usize, js: &[usize], out: &mut Vec<f64>) {
        let nf = self.n as f64;
        let (a, la) = (self.geno.snp(s), &self.lut[s]);
        let mut it = js.chunks_exact(4);
        for c in &mut it {
            let r = dot_codes_x4(
                a,
                la,
                [self.geno.snp(c[0]), self.geno.snp(c[1]), self.geno.snp(c[2]), self.geno.snp(c[3])],
                [&self.lut[c[0]], &self.lut[c[1]], &self.lut[c[2]], &self.lut[c[3]]],
                self.n,
            );
            out.extend(r.iter().map(|x| x / nf));
        }
        for &j in it.remainder() {
            out.push(self.cov(s, j));
        }
    }
    /// `x.squaredNorm() / n` for every variant (`_MSX_B`)
    pub fn compute_msx_b(&mut self) {
        let n = self.n;
        let geno = &self.geno;
        let lut = &self.lut;
        let idx: Vec<usize> = (0..self.chr.len()).collect();
        self.msx_b = idx
            .par_chunks(256)
            .flat_map_iter(|ch| {
                let mut out = Vec::with_capacity(ch.len());
                let mut it = ch.chunks_exact(4);
                for c in &mut it {
                    let r = sqnorm_codes_x4([geno.snp(c[0]), geno.snp(c[1]), geno.snp(c[2]), geno.snp(c[3])], [&lut[c[0]], &lut[c[1]], &lut[c[2]], &lut[c[3]]], n);
                    out.extend(r.iter().map(|x| x / n as f64));
                }
                for &i in it.remainder() {
                    out.push(sqnorm_codes(geno.snp(i), &lut[i], n) / n as f64);
                }
                out
            })
            .collect();
    }
    #[inline]
    fn in_window(&self, i: usize, j: usize, wind: i32) -> bool {
        self.chr[i] == self.chr[j] && ((self.bp[i] as i64 - self.bp[j] as i64).abs() as i32) < wind
    }
    #[inline]
    fn pval_of(&self, chisq: f64) -> f64 {
        if self.gc_val > 0.0 {
            pchisq1(chisq / self.gc_val)
        } else {
            pchisq1(chisq)
        }
    }
}

/// `std::min(a, b)`
#[inline]
fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// `CommFunc::FloatEqual(x, 0.0)`
#[inline]
fn float_equal_zero(x: f64) -> bool {
    (x - 0.0).abs() < f64::EPSILON
}

/// One row of Z and Z_N: a selected variant against the variants of its window.
struct ZRow {
    /// index range of the variants covered
    lo: usize,
    hi: usize,
    z: Vec<f64>,
    zn: Vec<f64>,
    /// positions inside [lo, hi) that are not in the window (unsorted variant files only);
    /// the selected variant itself is always marked
    skip: Vec<bool>,
    /// entries that are exactly zero are still stored (no copy has been made since the row
    /// was computed)
    fresh: bool,
}

impl ZRow {
    #[inline]
    fn get(&self, j: usize) -> Option<(f64, f64)> {
        if j < self.lo || j >= self.hi {
            return None;
        }
        let k = j - self.lo;
        if self.skip[k] {
            return None;
        }
        let z = self.z[k];
        if !self.fresh && z == 0.0 {
            return None;
        }
        Some((z, self.zn[k]))
    }
}

pub struct Params {
    pub wind: i32,
    pub p_cutoff: f64,
    pub collinear: f64,
}

/// What can stop a run the way GCTA stops with an error.
pub type Res<T> = Result<T, String>;

const COLLINEAR_MSG: &str =
    "there is a collinearity problem of the given list of SNPs.\nYou can try the option --cojo-slct to remove one of each pair of highly correlated SNPs.";

pub struct Engine<'a> {
    pub d: &'a Data,
    pub par: Params,
    b: LowerMat,
    b_n: LowerMat,
    d_n: Vec<f64>,
    b_i: ColMat,
    /// The inverse of the current `b` (the selected variants), if known. `b_i` itself may be
    /// the inverse of a candidate set that was rejected, as GCTA's `_B_i` is.
    b_i_ok: Option<ColMat>,
    b_n_i: ColMat,
    /// `_B_N.cols() >= 1`
    have_b: bool,
    z: Vec<ZRow>,
    /// `_Z_N.cols() >= 1`
    have_z: bool,
    pub snpnum_backward: usize,
    pub snpnum_collinear: usize,
    pub log: Vec<String>,
    /// each step of the selection: (what, variant, p-value)
    pub trace: Vec<(&'static str, usize, f64)>,
    /// compute every conditional result in every round, as GCTA does (for testing)
    pub exhaustive: bool,
    /// compute the conditional results GCTA writes to the .cma.cojo file
    pub compute_cma: bool,
    /// among SNPs whose conditional p-value underflows to exactly 0, take the one with the
    /// largest conditional chi-square. false = GCTA 1.95.4, which takes the first in panel
    /// order. Equal p-values above 0 are left in GCTA's order either way.
    pub rank_by_chisq: bool,
    /// rounds in which more than one remaining SNP had the smallest conditional p-value 0
    pub zero_ties: usize,
    /// of those, rounds in which the SNP taken is not the first in panel order (GCTA's)
    pub zero_ties_changed: usize,
}

/// Outcome of the LDLT-based checks GCTA applies to B.
enum BCheck {
    Ok,
    Collinear,
}

impl<'a> Engine<'a> {
    pub fn new(d: &'a Data, par: Params) -> Engine<'a> {
        Engine {
            d,
            par,
            b: LowerMat::new(0),
            b_n: LowerMat::new(0),
            d_n: Vec::new(),
            b_i: ColMat::default(),
            b_i_ok: None,
            b_n_i: ColMat::default(),
            have_b: false,
            z: Vec::new(),
            have_z: false,
            snpnum_backward: 0,
            snpnum_collinear: 0,
            log: Vec::new(),
            trace: Vec::new(),
            exhaustive: false,
            compute_cma: true,
            rank_by_chisq: true,
            zero_ties: 0,
            zero_ties_changed: 0,
        }
    }

    /// Book-keeping of a round whose best p-value is 0: `zeros` are the positions (in
    /// `remain`) of the alive SNPs with p = 0, `taken` the one selected.
    fn note_zero_tie(&mut self, zeros: impl Iterator<Item = usize>, taken: usize) {
        let mut n = 0;
        let mut first = usize::MAX;
        for i in zeros {
            n += 1;
            first = first.min(i);
        }
        if n > 1 {
            self.zero_ties += 1;
            if first != taken {
                self.zero_ties_changed += 1;
            }
        }
    }

    /// Off-diagonal value of B_N from the covariance `dbuf` of variants `a` and `b`, where
    /// GCTA writes `min(_Nd[a], _Nd[b])`.
    #[inline]
    fn bn_value(&self, dbuf: f64, a: usize, b: usize) -> f64 {
        let d = self.d;
        dbuf * cmin(d.nd[a], d.nd[b]) * (d.msx[a] * d.msx[b] / (d.msx_b[a] * d.msx_b[b])).sqrt()
    }

    /// The tests GCTA applies after factorising B, and the two inverses.
    /// `try_first`: positions whose columns of the inverse are looked at first (a newly added
    /// variant, and the variant expected to fail the test).
    fn factor_and_check(&mut self, ix: &[usize], try_first: &[usize]) -> Res<BCheck> {
        let _t = crate::prof::time(8);
        let ldlt_b = Ldlt::compute(&self.b);
        if !ldlt_b.ok {
            // A pivot is exactly zero (a SNP without variance in the panel, or SNPs that are
            // exact copies of each other). Eigen stops there; GCTA does not look at that and
            // goes on to read the pivots that were never computed and an inverse that was
            // never written. If a pivot before the zero one is not zero, the test below
            // rejects the set whatever that memory holds (unless it holds a NaN): the
            // smallest pivot is then 0 or negative and the largest positive. If the very
            // first pivot is the zero one, the outcome depends on the memory: where it reads
            // as zeros GCTA accepts the set and carries on with NaN results.
            if ldlt_b.diag[..ldlt_b.n_diag_defined - 1].iter().any(|&x| x != 0.0) {
                return Ok(BCheck::Collinear);
            }
            return Err(format!("ZERO_VARIANCE\t{}", ix[ldlt_b.pinv[0]]));
        }
        let dmin = ldlt_b.diag_min();
        if dmin < 0.0 || (ldlt_b.diag_max() / dmin).sqrt() > 30.0 {
            return Ok(BCheck::Collinear);
        }
        // (1 - 1 / (diagB * B_i.diagonal())).maxCoeff() > collinear
        // Eigen takes the maximum from left to right with std::max; a NaN in the first place
        // stays, a NaN elsewhere is skipped. With a first value that is not NaN the test is
        // true exactly if some value exceeds the threshold, so the columns of the inverse
        // can be computed in any order and the work stops at the first one that does.
        let k = ix.len();
        let mut col = vec![0.0; k];
        let vif = |i: usize, col: &mut Vec<f64>| -> f64 {
            ldlt_b.inverse_col(i, col);
            1.0 - 1.0 / (self.d.msx_b[ix[i]] * ldlt_b.stored(col, i))
        };
        let v0 = vif(0, &mut col);
        if !v0.is_nan() {
            if v0 > self.par.collinear {
                return Ok(BCheck::Collinear);
            }
            for &pos in try_first {
                if pos != 0 && vif(pos, &mut col) > self.par.collinear {
                    return Ok(BCheck::Collinear);
                }
            }
        }
        self.b_i = ldlt_b.inverse();
        let mut mx = f64::NAN;
        for (i, &s) in ix.iter().enumerate() {
            let v = 1.0 - 1.0 / (self.d.msx_b[s] * self.b_i.coeff(i, i));
            mx = if i == 0 {
                v
            } else if mx < v {
                v
            } else {
                mx
            };
        }
        if mx > self.par.collinear {
            return Ok(BCheck::Collinear);
        }
        let ldlt_bn = Ldlt::compute(&self.b_n);
        if !ldlt_bn.ok {
            return Err("a pivot of the matrix B_N is exactly zero; GCTA's result is undefined here (it reads memory that was never written).".to_string());
        }
        self.b_n_i = ldlt_bn.inverse();
        self.b_i_ok = Some(self.b_i.clone());
        Ok(BCheck::Ok)
    }

    /// `gcta::init_B`
    fn init_b(&mut self, indx: &[usize]) -> Res<bool> {
        let k = indx.len();
        if k < 1 {
            return Err("slct size is zero will cause Eigen Matrix ofVector operation error.".to_string());
        }
        let d = self.d;
        let wind = self.par.wind;
        // covariances of all pairs inside the window
        let t_cov = crate::prof::time(7);
        let pairs: Vec<Vec<(usize, f64)>> = (0..k)
            .into_par_iter()
            .map(|i| {
                let mut v = Vec::new();
                for j in (i + 1)..k {
                    if d.in_window(indx[i], indx[j], wind) {
                        v.push((j, d.cov(indx[i], indx[j])));
                    }
                }
                v
            })
            .collect();
        drop(t_cov);
        let mut b = LowerMat::new(k);
        let mut b_n = LowerMat::new(k);
        self.d_n = vec![0.0; k];
        for i in 0..k {
            self.d_n[i] = d.msx[indx[i]] * d.nd[indx[i]];
            b.row.push(i);
            b.val.push(d.msx_b[indx[i]]);
            b_n.row.push(i);
            b_n.val.push(self.d_n[i]);
            for &(j, dbuf) in &pairs[i] {
                b.row.push(j);
                b.val.push(dbuf);
                b_n.row.push(j);
                b_n.val.push(self.bn_value(dbuf, indx[i], indx[j]));
            }
            b.colptr[i + 1] = b.row.len();
            b_n.colptr[i + 1] = b_n.row.len();
        }
        self.b = b;
        self.b_n = b_n;
        self.have_b = true;
        self.b_i_ok = None;
        match self.factor_and_check(indx, &[])? {
            BCheck::Ok => Ok(true),
            BCheck::Collinear => Ok(false),
        }
    }

    /// Z and Z_N row of the selected variant `s`.
    fn z_row(&self, s: usize) -> ZRow {
        let _t = crate::prof::time(7);
        let d = self.d;
        let m = d.m();
        let wind = self.par.wind;
        // the window as an index range
        let mut lo = m;
        let mut hi = 0;
        // variants of one chromosome are normally contiguous and sorted; search outwards from s
        let mut a = s;
        while a > 0 && d.chr[a - 1] == d.chr[s] {
            a -= 1;
        }
        let mut e = s + 1;
        while e < m && d.chr[e] == d.chr[s] {
            e += 1;
        }
        // other blocks of the same chromosome elsewhere in the list (unsorted files)
        let contiguous = !(0..a).chain(e..m).any(|j| d.chr[j] == d.chr[s]);
        let (ra, re) = if contiguous { (a, e) } else { (0, m) };
        for j in ra..re {
            if j != s && d.in_window(s, j, wind) {
                if j < lo {
                    lo = j;
                }
                hi = j + 1;
            }
        }
        if lo >= hi {
            return ZRow { lo: 0, hi: 0, z: Vec::new(), zn: Vec::new(), skip: Vec::new(), fresh: true };
        }
        let skip: Vec<bool> = (lo..hi).map(|j| j == s || !d.in_window(s, j, wind)).collect();
        let js: Vec<usize> = (lo..hi).filter(|&j| !skip[j - lo]).collect();
        let vals: Vec<f64> = js
            .par_chunks(128)
            .flat_map_iter(|ch| {
                let mut out = Vec::with_capacity(ch.len());
                d.cov_many(s, ch, &mut out);
                out
            })
            .collect();
        let mut z = vec![0.0; hi - lo];
        for (&j, &v) in js.iter().zip(&vals) {
            z[j - lo] = v;
        }
        let zn: Vec<f64> = (lo..hi).map(|j| if skip[j - lo] { 0.0 } else { self.bn_value(z[j - lo], s, j) }).collect();
        ZRow { lo, hi, z, zn, skip, fresh: true }
    }

    /// `gcta::init_Z`
    fn init_z(&mut self, indx: &[usize]) {
        self.z = indx.iter().map(|&s| self.z_row(s)).collect();
        self.have_z = true;
    }

    /// A cheap test that settles most candidates the collinearity test rejects.
    ///
    /// GCTA factorises the matrix B of the enlarged set and rejects it if a pivot is
    /// negative, if the largest pivot is more than 900 times the smallest, or if
    /// 1 - 1 / (B_ii (B^-1)_ii) exceeds the collinearity threshold for any variant. With B
    /// the matrix of the variants selected so far, B^-1 its inverse (known from the last
    /// accepted set), c the candidate's covariances with them and v its variance, the
    /// inverse of the enlarged matrix follows from u = B^-1 c and s = v - c'u without
    /// factorising anything: its diagonal is (B^-1)_ii + u_i^2 / s for the selected
    /// variants and 1 / s for the candidate. That gives two tests:
    ///
    /// * the third of GCTA's quantities, for every variant of the enlarged set;
    /// * a bound on the pivots. Whatever the order of elimination, the pivot of a variant
    ///   lies between the inverse of its diagonal element of the inverse matrix and its
    ///   variance. So the largest pivot is at least the largest of those inverses, the
    ///   smallest pivot at most the smallest variance, and their ratio at least the ratio
    ///   of these two numbers.
    ///
    /// Returns `Rejected` only if one of the two is past GCTA's limit by a clear margin
    /// (1 %). GCTA then rejects the set whichever of its tests fires first: a pivot that is
    /// zero, negative or too small rejects it, and if the pivots pass, the enlarged matrix is
    /// well conditioned and GCTA's own values are these up to rounding, far inside the
    /// margin. Otherwise it returns the position (in the enlarged set) of the variant for
    /// which the third quantity is largest. That is only a hint: GCTA's full sequence of
    /// operations follows, and the hint decides which column of the inverse is computed
    /// first, so that a set that fails is recognised after one column instead of all.
    /// Anything not finite or not positive gives `Unknown`. With COJO_FAST_EXHAUSTIVE none
    /// of this is used.
    fn predict_collinear(&self, indx: &[usize], pos: usize, cand: usize, near: &[usize], near_cov: &[f64]) -> Predicted {
        let Some(bi) = self.b_i_ok.as_ref() else { return Predicted::Unknown };
        let k = indx.len();
        if bi.n != k || k == 0 {
            return Predicted::Unknown;
        }
        let d = self.d;
        let v = d.msx_b[cand];
        if !(v > 0.0) || !v.is_finite() {
            return Predicted::Unknown;
        }
        let mut c = vec![0.0; k];
        for (&i, &x) in near.iter().zip(near_cov) {
            c[if i > pos { i - 1 } else { i }] = x;
        }
        // u = B^-1 c
        let mut u = vec![0.0; k];
        for b in 0..k {
            if c[b] != 0.0 {
                for p in bi.colptr[b]..bi.colptr[b + 1] {
                    u[bi.row[p]] += bi.val[p] * c[b];
                }
            }
        }
        let q: f64 = (0..k).map(|i| c[i] * u[i]).sum();
        let s = v - q;
        if !s.is_finite() {
            return Predicted::Unknown;
        }
        let lim = (1.0 - self.par.collinear) * 0.99;
        // the candidate: 1 - 1 / (v / s) = 1 - s / v
        if s / v < lim {
            return Predicted::Rejected;
        }
        if !(s > 0.0) {
            return Predicted::Unknown;
        }
        let mut largest_inv = s; // 1 / (1 / s), the candidate
        let mut smallest_var = v;
        // smallest 1 / (B_ii (B^-1)_ii) and its position in the enlarged set
        let mut worst = (s / v, pos);
        for i in 0..k {
            let var = d.msx_b[indx[i]];
            let inv = bi.coeff(i, i) + u[i] * u[i] / s;
            if !(var > 0.0) || !(inv > 0.0) || !inv.is_finite() || !var.is_finite() {
                return Predicted::Unknown;
            }
            let t = 1.0 / (var * inv);
            if t < lim {
                return Predicted::Rejected;
            }
            if t < worst.0 {
                worst = (t, if i >= pos { i + 1 } else { i });
            }
            if 1.0 / inv > largest_inv {
                largest_inv = 1.0 / inv;
            }
            if var < smallest_var {
                smallest_var = var;
            }
        }
        if largest_inv / smallest_var > 900.0 * 1.01 {
            return Predicted::Rejected;
        }
        Predicted::Worst(worst.1)
    }

    /// `gcta::insert_B_and_Z`
    fn insert_b_and_z(&mut self, indx: &[usize], insert_indx: usize) -> Res<bool> {
        let d = self.d;
        let wind = self.par.wind;
        let mut ix: Vec<usize> = indx.to_vec();
        ix.push(insert_indx);
        ix.sort();
        let k = ix.len();
        let pos = ix.iter().position(|&x| x == insert_indx).unwrap();
        let b_buf = std::mem::take(&mut self.b);
        let b_n_buf = std::mem::take(&mut self.b_n);
        let mut b = LowerMat::new(k);
        let mut b_n = LowerMat::new(k);
        // covariances of the new variant with the others inside its window
        let near: Vec<usize> = (0..k).filter(|&i| i != pos && d.in_window(ix[i], insert_indx, wind)).collect();
        let near_ix: Vec<usize> = near.iter().map(|&i| ix[i]).collect();
        let mut near_cov = Vec::with_capacity(near.len());
        if near.len() * d.n < 400_000 {
            d.cov_many(insert_indx, &near_ix, &mut near_cov);
        } else {
            near_cov = near_ix
                .par_chunks(16)
                .flat_map_iter(|ch| {
                    let mut out = Vec::with_capacity(ch.len());
                    d.cov_many(insert_indx, ch, &mut out);
                    out
                })
                .collect();
        }
        let mut hint = None;
        if !self.exhaustive && self.par.collinear < 1.0 {
            match self.predict_collinear(indx, pos, insert_indx, &near, &near_cov) {
                Predicted::Rejected => {
                    self.snpnum_collinear += 1;
                    self.b = b_buf;
                    self.b_n = b_n_buf;
                    return Ok(false);
                }
                Predicted::Worst(h) => hint = Some(h),
                Predicted::Unknown => {}
            }
        }
        let mut cov: Vec<Option<f64>> = vec![None; k];
        for (&i, &v) in near.iter().zip(&near_cov) {
            cov[i] = Some(v);
        }
        for j in 0..k {
            b.row.push(j);
            b.val.push(d.msx_b[ix[j]]);
            b_n.row.push(j);
            b_n.val.push(d.msx[ix[j]] * d.nd[ix[j]]);
            if j == pos {
                // the new variant's column: its covariances with the variants after it
                for i in (pos + 1)..k {
                    if let Some(dbuf) = cov[i] {
                        b.row.push(i);
                        b.val.push(dbuf);
                        b_n.row.push(i);
                        b_n.val.push(self.bn_value(dbuf, ix[i], ix[j]));
                    }
                }
            } else {
                // an old column, rows shifted past the new variant, whose row is put in place
                let oj = if j > pos { j - 1 } else { j };
                let mut pending = if j < pos { cov[j] } else { None };
                for q in b_buf.colptr[oj]..b_buf.colptr[oj + 1] {
                    let oi = b_buf.row[q];
                    if oi == oj {
                        continue;
                    }
                    let i = if oi >= pos { oi + 1 } else { oi };
                    if i > pos {
                        if let Some(dbuf) = pending.take() {
                            b.row.push(pos);
                            b.val.push(dbuf);
                            b_n.row.push(pos);
                            b_n.val.push(self.bn_value(dbuf, ix[pos], ix[j]));
                        }
                    }
                    let old = b_buf.val[q];
                    if old != 0.0 {
                        debug_assert_eq!(b_n_buf.row[q], oi);
                        b.row.push(i);
                        b.val.push(old);
                        b_n.row.push(i);
                        b_n.val.push(b_n_buf.val[q]);
                    }
                }
                if let Some(dbuf) = pending.take() {
                    b.row.push(pos);
                    b.val.push(dbuf);
                    b_n.row.push(pos);
                    b_n.val.push(self.bn_value(dbuf, ix[pos], ix[j]));
                }
            }
            b.colptr[j + 1] = b.row.len();
            b_n.colptr[j + 1] = b_n.row.len();
        }
        self.b = b;
        self.b_n = b_n;
        let old_b_n_i = std::mem::take(&mut self.b_n_i);
        let mut first = vec![pos];
        if let Some(h) = hint {
            if h != pos {
                first.insert(0, h);
            }
        }
        match self.factor_and_check(&ix, &first) {
            Ok(BCheck::Ok) => {}
            Ok(BCheck::Collinear) => {
                self.snpnum_collinear += 1;
                self.b = b_buf;
                self.b_n = b_n_buf;
                self.b_n_i = old_b_n_i;
                return Ok(false);
            }
            Err(e) => return Err(e),
        }
        self.d_n = ix.iter().map(|&s| d.msx[s] * d.nd[s]).collect();
        if !self.have_z {
            return Ok(true);
        }
        for r in self.z.iter_mut() {
            r.fresh = false;
        }
        let row = self.z_row(insert_indx);
        self.z.insert(pos, row);
        Ok(true)
    }

    /// `gcta::erase_B_and_Z`
    fn erase_b_and_z(&mut self, indx: &[usize], erase_indx: usize) -> Res<()> {
        let d = self.d;
        let k = indx.len();
        let pos = indx.iter().position(|&x| x == erase_indx).unwrap();
        let b_old = std::mem::take(&mut self.b);
        let b_n_old = std::mem::take(&mut self.b_n);
        let mut b = LowerMat::new(k - 1);
        let mut b_n = LowerMat::new(k - 1);
        let mut d_n = vec![0.0; k - 1];
        for j in 0..k {
            if j == pos {
                continue;
            }
            let nj = if j > pos { j - 1 } else { j };
            d_n[nj] = d.msx[indx[j]] * d.nd[indx[j]];
            for i in j..k {
                if i == pos {
                    continue;
                }
                let ni = if i > pos { i - 1 } else { i };
                let old = b_old.coeff(i, j);
                if old != 0.0 {
                    b.row.push(ni);
                    b.val.push(old);
                    b_n.row.push(ni);
                    b_n.val.push(b_n_old.coeff(i, j));
                }
            }
            b.colptr[nj + 1] = b.row.len();
            b_n.colptr[nj + 1] = b_n.row.len();
        }
        self.b = b;
        self.b_n = b_n;
        self.d_n = d_n;
        self.have_b = k - 1 >= 1;
        if !self.have_z {
            // GCTA returns here without recomputing the inverses; see `Engine::joint_only`
            return Ok(());
        }
        if k > 1 {
            let ldlt_b = Ldlt::compute(&self.b);
            let ldlt_bn = Ldlt::compute(&self.b_n);
            if !ldlt_b.ok || !ldlt_bn.ok {
                return Err("a pivot is exactly zero after removing a variant; GCTA's result is undefined here.".to_string());
            }
            self.b_i = ldlt_b.inverse();
            self.b_i_ok = Some(self.b_i.clone());
            self.b_n_i = ldlt_bn.inverse();
            self.z.remove(pos);
            for r in self.z.iter_mut() {
                r.fresh = false;
            }
        } else {
            self.b_i = ColMat::default();
            self.b_i_ok = None;
            self.b_n_i = ColMat::default();
            self.z.clear();
            self.have_z = false;
        }
        Ok(())
    }

    /// `gcta::massoc_joint`: (bJ, bJ_se, pJ)
    pub fn massoc_joint(&mut self, indx: &[usize]) -> Res<(Vec<f64>, Vec<f64>, Vec<f64>)> {
        if !self.have_b && !self.init_b(indx)? {
            return Err(COLLINEAR_MSG.to_string());
        }
        let d = self.d;
        let n = indx.len();
        let b: Vec<f64> = indx.iter().map(|&s| d.beta[s]).collect();
        // bJ = _B_N_i * _D_N.asDiagonal() * b
        let mut bj = vec![0.0; n];
        let m = &self.b_n_i;
        for c in 0..n {
            let rhs = 1.0 * b[c];
            for q in m.colptr[c]..m.colptr[c + 1] {
                bj[m.row[q]] += (m.val[q] * self.d_n[c]) * rhs;
            }
        }
        let mut bj_se: Vec<f64> = (0..n).map(|i| m.coeff(i, i)).collect();
        let mut pj = vec![1.0; n];
        let ve = d.vp;
        for i in 0..n {
            bj_se[i] *= ve;
            if bj_se[i] > 1.0e-30 {
                bj_se[i] = bj_se[i].sqrt();
                let chisq = bj[i] / bj_se[i];
                pj[i] = d.pval_of(chisq * chisq);
            } else {
                bj[i] = 0.0;
                bj_se[i] = 0.0;
            }
        }
        Ok((bj, bj_se, pj))
    }

    /// What `massoc_cond` needs besides the variant: built once per selected set.
    fn cond_ctx(&mut self, slct: &[usize]) -> Res<CondCtx> {
        if slct.is_empty() {
            return Err("Warning, this should not happend".to_string());
        }
        if !self.have_b && !self.init_b(slct)? {
            return Err(COLLINEAR_MSG.to_string());
        }
        if !self.have_z {
            self.init_z(slct);
        }
        let d = self.d;
        let (bn_ptr, bn_col, bn_val) = self.b_n_i.by_rows();
        let (bi_ptr, bi_col, bi_val) = self.b_i.by_rows();
        Ok(CondCtx {
            n: slct.len(),
            b: slct.iter().map(|&s| d.beta[s]).collect(),
            cutoff: 1e-10 * d.vp,
            ve: d.vp,
            collinear: self.par.collinear,
            bn_ptr,
            bn_col,
            bn_val,
            bi_ptr,
            bi_col,
            bi_val,
        })
    }

    /// The body of the loop of `gcta::massoc_cond` for the variant `j`: (bC, bC_se, pC).
    #[inline]
    fn cond_one(&self, c: &CondCtx, j: usize, w: &mut CondWork) -> (f64, f64, f64) {
        let d = self.d;
        let mut bc = 0.0;
        let mut bc_se = 0.0;
        let mut pc = 2.0;
        let b2 = d.msx[j] * d.nd[j];
        if !float_equal_zero(b2) {
            w.rows.clear();
            for (r, zr) in self.z.iter().enumerate() {
                if let Some((zv, znv)) = zr.get(j) {
                    w.rows.push((r, zv, znv));
                }
            }
            // Z_Bi = _Z_N.col(j).transpose() * _B_N_i ; Z_Bi_buf = _Z.col(j).transpose() * _B_i
            for v in w.z_bi.iter_mut() {
                *v = 0.0;
            }
            for v in w.z_bi_buf.iter_mut() {
                *v = 0.0;
            }
            for &(r, zv, znv) in w.rows.iter() {
                for q in c.bn_ptr[r]..c.bn_ptr[r + 1] {
                    w.z_bi[c.bn_col[q]] += znv * c.bn_val[q];
                }
                for q in c.bi_ptr[r]..c.bi_ptr[r + 1] {
                    w.z_bi_buf[c.bi_col[q]] += zv * c.bi_val[q];
                }
            }
            // _Z.col(j).dot(Z_Bi_buf)
            let mut r2 = 0.0;
            for &(r, zv, _) in w.rows.iter() {
                r2 += zv * w.z_bi_buf[r];
            }
            if r2 / d.msx_b[j] < c.collinear {
                let z_bi = &w.z_bi;
                let t = redux_sum(c.n, |k| (z_bi[k] * self.d_n[k]) * c.b[k]);
                bc = d.beta[j] - t / b2;
                bc_se = 1.0 / b2;
            }
        }
        bc_se *= c.ve;
        if bc_se > c.cutoff {
            bc_se = bc_se.sqrt();
            let chisq = bc / bc_se;
            pc = d.pval_of(chisq * chisq);
        }
        (bc, bc_se, pc)
    }

    /// `gcta::massoc_cond`: (bC, bC_se, pC) for the variants of `remain`
    pub fn massoc_cond(&mut self, slct: &[usize], remain: &[usize]) -> Res<Triple> {
        let c = self.cond_ctx(slct)?;
        Ok(self.cond_all(&c, remain))
    }

    fn cond_all(&self, c: &CondCtx, remain: &[usize]) -> Triple {
        let _t = crate::prof::time(9);
        let res: Vec<(f64, f64, f64)> = remain
            .par_chunks(2048)
            .flat_map_iter(|part| {
                let mut w = CondWork::new(c.n);
                part.iter().map(|&j| self.cond_one(c, j, &mut w)).collect::<Vec<_>>()
            })
            .collect();
        let mut out: Triple = (Vec::with_capacity(res.len()), Vec::with_capacity(res.len()), Vec::with_capacity(res.len()));
        for (a, s, p) in res {
            out.0.push(a);
            out.1.push(s);
            out.2.push(p);
        }
        out
    }

    /// `gcta::slct_entry`. Returns whether a variant was added and, when none was, the
    /// conditional results of the variants that were in `remain` when the round started
    /// (GCTA's vectors bC, bC_se, pC, which are only read after a round that adds nothing;
    /// `None` if `compute_cma` is off).
    fn slct_entry(&mut self, slct: &mut Vec<usize>, remain: &mut Vec<usize>) -> Res<(bool, Option<Triple>)> {
        let c = self.cond_ctx(slct)?;
        let m = remain.len();
        if m == 0 {
            return Err(EMPTY_ROUND_MSG.to_string());
        }
        let mut alive = vec![true; m];
        let mut entered = None;
        if !self.exhaustive {
            entered = self.search_lazy(&c, slct, remain, &mut alive)?;
        }
        let mut cond: Option<Triple> = None;
        let entered = match entered {
            Some(e) => e,
            None => {
                // GCTA's own order of work: all conditional results, then the first of the
                // smallest pC, again after every variant the collinearity test drops
                let all = self.cond_all(&c, remain);
                let chi = |i: usize| (all.0[i] / all.1[i]) * (all.0[i] / all.1[i]);
                let mut res = false;
                loop {
                    let mut best: Option<usize> = None;
                    for i in 0..m {
                        if alive[i] {
                            match best {
                                None => best = Some(i),
                                Some(k) => {
                                    if all.2[i] < all.2[k] || (self.rank_by_chisq && all.2[i] == 0.0 && all.2[k] == 0.0 && chi(i) > chi(k)) {
                                        best = Some(i);
                                    }
                                }
                            }
                        }
                    }
                    let Some(bi) = best else { return Err(EMPTY_ROUND_MSG.to_string()) };
                    if all.2[bi] >= self.par.p_cutoff {
                        break;
                    }
                    if all.2[bi] == 0.0 {
                        let zeros: Vec<usize> = (0..m).filter(|&i| alive[i] && all.2[i] == 0.0).collect();
                        self.note_zero_tie(zeros.into_iter(), bi);
                    }
                    let j = remain[bi];
                    alive[bi] = false;
                    if self.insert_b_and_z(slct, j)? {
                        self.trace.push(("ENTER", j, all.2[bi]));
                        slct.push(j);
                        slct.sort();
                        res = true;
                        break;
                    }
                    self.trace.push(("COLLINEAR", j, all.2[bi]));
                }
                cond = Some(all);
                res
            }
        };
        if !entered && cond.is_none() && self.compute_cma {
            cond = Some(self.cond_all(&c, remain));
        }
        let mut i = 0;
        remain.retain(|_| {
            i += 1;
            alive[i - 1]
        });
        Ok((entered, cond))
    }

    /// The decisions of one round of GCTA's `slct_entry` without the conditional result of
    /// every remaining variant.
    ///
    /// GCTA computes pC for all variants and takes the first of the smallest. pC falls as the
    /// conditional chi-square (bC / bC_se)^2 rises, bC_se does not depend on the selected
    /// variants, and bC is, up to rounding, beta_j - (z_j . w) / B2_j with one vector
    /// w = B_N^-1 D b per round. That estimate costs one multiplication per selected variant
    /// instead of one per pair of them. It is used for ranking only: variants are taken in
    /// the order of their estimate and computed with GCTA's exact arithmetic until the
    /// estimate falls below the best exact chi-square found by a relative margin of 1e-5,
    /// far more than the rounding difference between estimate and exact value (1e-12 or
    /// so). The choice is then made among the exact values: the smallest pC, among pC = 0 the
    /// largest chi-square (with `rank_by_chisq`), otherwise the first in file order (GCTA's
    /// rule). Where pC underflows to exactly 0, every variant that can reach 0 is computed,
    /// so that both rules see all of the tied variants.
    ///
    /// `alive[i]` is cleared for a variant that leaves `remain` (dropped by the collinearity
    /// test, or selected). Returns Some(true) if a variant was selected, Some(false) if the
    /// round ends without, None if a value is not finite; the caller then repeats GCTA's own
    /// order of work, which gives the same result whatever the values are.
    fn search_lazy(&mut self, c: &CondCtx, slct: &mut Vec<usize>, remain: &[usize], alive: &mut [bool]) -> Res<Option<bool>> {
        let d = self.d;
        let m = remain.len();
        const MARGIN: f64 = 1e-5;
        let t_est = crate::prof::time(10);
        // w = B_N^-1 (D b)
        let mut w = vec![0.0; c.n];
        for r in 0..c.n {
            let mut s = 0.0;
            for q in c.bn_ptr[r]..c.bn_ptr[r + 1] {
                s += c.bn_val[q] * (self.d_n[c.bn_col[q]] * c.b[c.bn_col[q]]);
            }
            w[r] = s;
        }
        if w.iter().any(|x| !x.is_finite()) {
            return Ok(None);
        }
        // t_j = z_j . w for every variant of the data set
        let mut t = vec![0.0f64; d.m()];
        for (r, zr) in self.z.iter().enumerate() {
            let wr = w[r];
            let fresh = zr.fresh;
            for k in 0..(zr.hi - zr.lo) {
                if zr.skip[k] || (!fresh && zr.z[k] == 0.0) {
                    continue;
                }
                t[zr.lo + k] += zr.zn[k] * wr;
            }
        }
        let gc = if d.gc_val > 0.0 { d.gc_val } else { 1.0 };
        // chi-square from which the p-value is exactly 0 (DCDFLIB: x * x > 708.38...), with room
        let zero_from = 1416.0 * gc;
        let mut heap: Vec<(f64, usize)> = Vec::with_capacity(m);
        for (i, &j) in remain.iter().enumerate() {
            let b2 = d.msx[j] * d.nd[j];
            if b2.is_nan() {
                return Ok(None);
            }
            if float_equal_zero(b2) {
                continue;
            }
            let se2 = (1.0 / b2) * c.ve;
            if se2.is_nan() {
                return Ok(None);
            }
            if !(se2 > c.cutoff) {
                continue; // pC = 2 whatever the selected variants are
            }
            let bc = d.beta[j] - t[j] / b2;
            let x = bc * bc / se2;
            if !x.is_finite() {
                return Ok(None);
            }
            heap.push((x, i));
        }
        drop(t);
        let mut heap = std::collections::BinaryHeap::from(heap.into_iter().map(|(x, i)| HeapItem { x, i }).collect::<Vec<_>>());
        drop(t_est);
        let mut work = CondWork::new(c.n);
        let mut exact: Vec<Option<f64>> = vec![None; m];
        // the exact values at or below 1.5, smallest first; dropped variants are removed lazily
        let mut done: std::collections::BinaryHeap<ExactItem> = std::collections::BinaryHeap::new();
        let mut n_alive = alive.iter().filter(|&&a| a).count();
        // GCTA's minimum search never leaves a NaN that stands first; rule that case out
        let first = self.cond_one(c, remain[0], &mut work);
        if first.2.is_nan() {
            return Ok(None);
        }
        exact[0] = Some(first.2);
        // chi-square of an exact result, for the threshold
        let chi_of = |v: (f64, f64, f64)| -> f64 { (v.0 / v.1) * (v.0 / v.1) };
        // the tie-break among p-values of exactly 0: the chi-square, or nothing (GCTA: panel
        // order). Equal p-values above 0 keep GCTA's order: their chi-squares differ by rounding.
        let rank = self.rank_by_chisq;
        let key_of = |p: f64, chi: f64| if rank && p == 0.0 { chi } else { 0.0 };
        if first.2 <= 1.5 {
            done.push(ExactItem { p: first.2, i: 0, chi: chi_of(first), key: key_of(first.2, chi_of(first)) });
        }
        let mut best: Option<(usize, f64, f64)> = if first.2 <= 1.5 { Some((0, first.2, chi_of(first))) } else { None };
        loop {
            // take variants in the order of their estimate until none can be the minimum
            loop {
                let Some(top) = heap.peek() else { break };
                let (e, i) = (top.x, top.i);
                if !alive[i] || exact[i].is_some() {
                    heap.pop();
                    continue;
                }
                if let Some((_, _, chi)) = best {
                    let lim = if chi > zero_from { zero_from } else { chi };
                    if !chi.is_finite() {
                        return Ok(None);
                    }
                    if e < lim * (1.0 - MARGIN) {
                        break;
                    }
                }
                heap.pop();
                let v = self.cond_one(c, remain[i], &mut work);
                if v.2.is_nan() {
                    return Ok(None);
                }
                exact[i] = Some(v.2);
                if v.2 <= 1.5 {
                    let (chi, key) = (chi_of(v), key_of(v.2, chi_of(v)));
                    done.push(ExactItem { p: v.2, i, chi, key });
                    let better = match best {
                        None => true,
                        Some((bi, bp, bchi)) => {
                            let bkey = key_of(bp, bchi);
                            v.2 < bp || (v.2 == bp && (key > bkey || (key == bkey && i < bi)))
                        }
                    };
                    if better {
                        best = Some((i, v.2, chi_of(v)));
                    }
                }
            }
            // every variant without an exact value now has a larger pC than `best`, or pC = 2
            let Some((bi, pc_best, _)) = best else {
                return Ok(Some(false)); // all pC are 2
            };
            if pc_best >= self.par.p_cutoff {
                return Ok(Some(false));
            }
            if pc_best == 0.0 {
                // every SNP that can reach p = 0 has its exact value in `done` (see zero_from)
                let zeros: Vec<usize> = done.iter().filter(|t| alive[t.i] && t.p == 0.0).map(|t| t.i).collect();
                self.note_zero_tie(zeros.into_iter(), bi);
            }
            let j = remain[bi];
            alive[bi] = false;
            n_alive -= 1;
            if self.insert_b_and_z(slct, j)? {
                self.trace.push(("ENTER", j, pc_best));
                slct.push(j);
                slct.sort();
                return Ok(Some(true));
            }
            self.trace.push(("COLLINEAR", j, pc_best));
            // the best of the exact values that are left; more are computed above if needed
            while done.peek().map_or(false, |t| !alive[t.i]) {
                done.pop();
            }
            best = done.peek().map(|t| (t.i, t.p, t.chi));
            if n_alive == 0 {
                return Err(EMPTY_ROUND_MSG.to_string());
            }
        }
    }

    /// `gcta::slct_stay`. Returns the joint results of its last round (empty if `slct` was
    /// empty on entry).
    fn slct_stay(&mut self, slct: &mut Vec<usize>) -> Res<Triple> {
        if !self.have_b && !self.init_b(slct)? {
            return Err(COLLINEAR_MSG.to_string());
        }
        let mut last: Triple = (Vec::new(), Vec::new(), Vec::new());
        let mut any = false;
        while !slct.is_empty() {
            last = self.massoc_joint(slct)?;
            any = true;
            let pj = &last.2;
            // std::max_element: the first of the largest
            let mut m = 0;
            for i in 1..pj.len() {
                if pj[m] < pj[i] {
                    m = i;
                }
            }
            if pj[m] > self.par.p_cutoff {
                self.snpnum_backward += 1;
                self.trace.push(("REMOVE", slct[m], pj[m]));
                self.erase_b_and_z(slct, slct[m])?;
                slct.remove(m);
            } else {
                break;
            }
        }
        let _ = any;
        Ok(last)
    }

    /// `gcta::stepwise_slct`. `mld_slct_alg`: 0 = stepwise, 1 = forward.
    pub fn stepwise_slct(&mut self, mut mld_slct_alg: i32, top_snps: u64) -> Res<SelectOutcome> {
        let d = self.d;
        let m = d.m();
        let mut slct: Vec<usize> = Vec::new();
        let mut remain: Vec<usize> = (0..m).collect();
        // the content of GCTA's vectors bC, bC_se, pC
        let mut vecs: Triple = (Vec::new(), Vec::new(), Vec::new());
        // the variants `vecs` belongs to, if it holds conditional results
        let mut vecs_snps: Option<Vec<usize>> = Some(Vec::new());
        let max_chisq = |remain: &[usize]| -> usize {
            let mut best = 0;
            for i in 1..remain.len() {
                if d.chisq[remain[best]] < d.chisq[remain[i]] {
                    best = i;
                }
            }
            best
        };
        if m == 0 {
            return Ok(SelectOutcome { slct, remain, vecs, vecs_snps, vecs_slct_len: 0 });
        }
        let mi = max_chisq(&remain);
        if d.pval[remain[mi]] >= self.par.p_cutoff {
            return Ok(SelectOutcome { slct, remain, vecs, vecs_snps, vecs_slct_len: 0 });
        }
        self.trace.push(("FIRST", remain[mi], d.pval[remain[mi]]));
        slct.push(remain[mi]);
        remain.remove(mi);

        let mut prev_num = 0usize;
        if mld_slct_alg == 0 && self.par.p_cutoff > 1e-3 {
            self.log.push("Switched to perform a forward model selection because the significance level is too low...".to_string());
            mld_slct_alg = 1;
        }
        // number of selected variants the conditional results in `vecs` are conditional on
        let mut vecs_slct_len = 0usize;
        let mut slct_only_contain_remain = true;
        while !remain.is_empty() {
            if !slct.is_empty() {
                slct_only_contain_remain = false;
                let snapshot = remain.clone();
                let k_before = slct.len();
                let (entered, cond) = self.slct_entry(&mut slct, &mut remain)?;
                match cond {
                    Some(c) => {
                        vecs = c;
                        vecs_snps = Some(snapshot);
                    }
                    None => {
                        // not computed: either the round added a variant (GCTA does not read
                        // the vectors then, see below) or the .cma.cojo file is not wanted
                        vecs = (Vec::new(), Vec::new(), Vec::new());
                        vecs_snps = None;
                    }
                }
                vecs_slct_len = k_before;
                if entered {
                    if mld_slct_alg == 0 {
                        // slct_stay(slct, bC, bC_se, pC): the joint results overwrite the vectors
                        vecs = self.slct_stay(&mut slct)?;
                        vecs_snps = None;
                    }
                } else {
                    break;
                }
            } else {
                let mi = max_chisq(&remain);
                if d.pval[remain[mi]] >= self.par.p_cutoff {
                    break;
                } else {
                    self.trace.push(("FIRST", remain[mi], d.pval[remain[mi]]));
                    slct.push(remain[mi]);
                }
                remain.remove(mi);
                slct_only_contain_remain = true;
            }
            if !slct_only_contain_remain {
                if slct.len() % 5 == 0 && slct.len() > prev_num {
                    self.log.push(format!("{} associated SNPs have been selected.", slct.len()));
                }
                if slct.len() > prev_num {
                    prev_num = slct.len();
                }
                if slct.len() as u64 >= top_snps {
                    break;
                }
            }
        }
        if slct_only_contain_remain {
            if mld_slct_alg == 0 {
                vecs = self.slct_stay(&mut slct)?;
                vecs_snps = None;
            } else {
                return Err("Warning, this should not happend".to_string());
            }
        }
        if self.par.p_cutoff > 1e-3 {
            self.log.push("Performing backward elimination...".to_string());
            vecs = self.slct_stay(&mut slct)?;
            vecs_snps = None;
        }
        self.log.push(format!("Finally, {} associated SNPs are selected.", slct.len()));
        Ok(SelectOutcome { slct, remain, vecs, vecs_snps, vecs_slct_len })
    }

    /// Conditional results of `remain` given `slct`, computed afresh from the current B. Used
    /// where GCTA's own vectors do not hold them (see `SelectOutcome`).
    pub fn cond_recomputed(&mut self, slct: &[usize], remain: &[usize]) -> Res<Triple> {
        if slct.is_empty() {
            return Ok((Vec::new(), Vec::new(), Vec::new()));
        }
        if self.have_b {
            // the inverse of B may be the one of a rejected candidate set
            let ldlt_b = Ldlt::compute(&self.b);
            let ldlt_bn = Ldlt::compute(&self.b_n);
            if !ldlt_b.ok || !ldlt_bn.ok {
                return Err("a pivot is exactly zero.".to_string());
            }
            self.b_i = ldlt_b.inverse();
            self.b_n_i = ldlt_bn.inverse();
        }
        self.massoc_cond(slct, remain)
    }

    /// `gcta::LD_rval`: correlations between the variants of `indx` (from B)
    pub fn ld_rval(&self, indx: &[usize]) -> Vec<Vec<f64>> {
        let k = indx.len();
        let sd: Vec<f64> = indx.iter().map(|&s| self.d.msx_b[s].sqrt()).collect();
        let mut r = vec![vec![0.0; k]; k];
        for j in 0..k {
            r[j][j] = 1.0;
            for i in (j + 1)..k {
                let v = self.b.coeff(i, j) / sd[i] / sd[j];
                r[i][j] = v;
                r[j][i] = v;
            }
        }
        r
    }
}

/// Entry of the candidate heap: largest estimate first.
struct HeapItem {
    x: f64,
    i: usize,
}
impl PartialEq for HeapItem {
    fn eq(&self, o: &Self) -> bool {
        self.x == o.x && self.i == o.i
    }
}
impl Eq for HeapItem {}
impl PartialOrd for HeapItem {
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for HeapItem {
    fn cmp(&self, o: &Self) -> std::cmp::Ordering {
        // the estimates are finite; ties go to the smaller index first
        self.x.partial_cmp(&o.x).unwrap_or(std::cmp::Ordering::Equal).then(o.i.cmp(&self.i))
    }
}

/// What `predict_collinear` says about a candidate.
enum Predicted {
    /// GCTA's collinearity test rejects the enlarged set
    Rejected,
    /// no decision; the variant at this position is the one most likely to fail the test
    Worst(usize),
    Unknown,
}

/// An exact conditional p-value of the lazy search: smallest p first, then the largest `key`
/// (the chi-square, or 0 to reproduce GCTA), then the smaller index.
struct ExactItem {
    p: f64,
    i: usize,
    chi: f64,
    key: f64,
}
impl PartialEq for ExactItem {
    fn eq(&self, o: &Self) -> bool {
        self.p == o.p && self.key == o.key && self.i == o.i
    }
}
impl Eq for ExactItem {}
impl PartialOrd for ExactItem {
    fn partial_cmp(&self, o: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for ExactItem {
    fn cmp(&self, o: &Self) -> std::cmp::Ordering {
        // the p-values are not NaN (checked where they are computed)
        o.p.partial_cmp(&self.p)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(self.key.partial_cmp(&o.key).unwrap_or(std::cmp::Ordering::Equal))
            .then(o.i.cmp(&self.i))
    }
}

/// Per-round constants of `massoc_cond`.
struct CondCtx {
    n: usize,
    b: Vec<f64>,
    cutoff: f64,
    ve: f64,
    collinear: f64,
    // B_N^-1 and B^-1 by rows
    bn_ptr: Vec<usize>,
    bn_col: Vec<usize>,
    bn_val: Vec<f64>,
    bi_ptr: Vec<usize>,
    bi_col: Vec<usize>,
    bi_val: Vec<f64>,
}

/// Scratch space of `cond_one`.
struct CondWork {
    z_bi: Vec<f64>,
    z_bi_buf: Vec<f64>,
    rows: Vec<(usize, f64, f64)>,
}

impl CondWork {
    fn new(n: usize) -> CondWork {
        CondWork { z_bi: vec![0.0; n], z_bi_buf: vec![0.0; n], rows: Vec::with_capacity(n) }
    }
}

const EMPTY_ROUND_MSG: &str =
    "every remaining variant was dropped by the collinearity test in one round; GCTA reads past the end of an empty vector here and its result is undefined.";

/// (estimate, standard error, p-value) vectors
pub type Triple = (Vec<f64>, Vec<f64>, Vec<f64>);

/// Result of the model selection.
pub struct SelectOutcome {
    pub slct: Vec<usize>,
    pub remain: Vec<usize>,
    /// What GCTA's vectors bC, bC_se and pC hold when it writes the .cma.cojo file. GCTA
    /// prints element i of them next to the i-th variant of `remain`.
    pub vecs: Triple,
    /// `Some(list)`: `vecs` are conditional results, element i belonging to `list[i]`. The
    /// list is longer than `remain` when the last round dropped variants by the collinearity
    /// test, and then GCTA's rows are shifted. `None`: `vecs` are the joint results of the
    /// selected variants (left there by `slct_stay`), which is shorter than `remain`, so GCTA
    /// reads past the end of the vectors.
    pub vecs_snps: Option<Vec<usize>>,
    /// number of selected variants the conditional results were conditioned on
    pub vecs_slct_len: usize,
}
