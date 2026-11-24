//! The sparse linear algebra GCTA-COJO takes from Eigen 3.4.0, repeated operation for
//! operation so that every floating-point result is the one Eigen produces:
//!
//! * `SimplicialLDLT<SparseMatrix<double, ColMajor, long long>>` on the lower triangle, with
//!   Eigen's default approximate-minimum-degree ordering (`AMDOrdering`, a port of CSparse's
//!   `cs_amd`), the symmetric permutation (`permute_symm_to_symm`), the symbolic and the
//!   numeric up-looking factorisation (`analyzePattern_preordered`, `factorize_preordered`);
//! * `solve()` with the sparse identity as right-hand side, which Eigen does through dense
//!   columns and stores without the exact zeros (`sparseView`);
//! * the reductions `sum`, `minCoeff` and `maxCoeff` of dense vectors in the order of Eigen's
//!   SSE2 code (two packets of two doubles).
//!
//! GCTA is compiled without `-march`, so Eigen uses SSE2 and no fused multiply-add; plain
//! Rust arithmetic is the same IEEE arithmetic.

/// A square sparse matrix in compressed column form holding the lower triangle (row >= col),
/// rows ascending within a column. Explicit zeros are allowed (they are part of the pattern).
#[derive(Clone, Debug, Default)]
pub struct LowerMat {
    pub n: usize,
    pub colptr: Vec<usize>,
    pub row: Vec<usize>,
    pub val: Vec<f64>,
}

impl LowerMat {
    pub fn new(n: usize) -> Self {
        LowerMat { n, colptr: vec![0; n + 1], row: Vec::new(), val: Vec::new() }
    }
    /// Value at (i, j) with i >= j, 0 if the entry is not stored (`SparseMatrix::coeff`).
    pub fn coeff(&self, i: usize, j: usize) -> f64 {
        let (a, b) = (self.colptr[j], self.colptr[j + 1]);
        match self.row[a..b].binary_search(&i) {
            Ok(p) => self.val[a + p],
            Err(_) => 0.0,
        }
    }
    /// Position of (i, j) in the arrays, if stored.
    pub fn find(&self, i: usize, j: usize) -> Option<usize> {
        let (a, b) = (self.colptr[j], self.colptr[j + 1]);
        self.row[a..b].binary_search(&i).ok().map(|p| a + p)
    }
}

/// A general sparse matrix in compressed column form, rows ascending (the inverses).
#[derive(Clone, Debug, Default)]
pub struct ColMat {
    pub n: usize,
    pub colptr: Vec<usize>,
    pub row: Vec<usize>,
    pub val: Vec<f64>,
}

impl ColMat {
    pub fn coeff(&self, i: usize, j: usize) -> f64 {
        let (a, b) = (self.colptr[j], self.colptr[j + 1]);
        match self.row[a..b].binary_search(&i) {
            Ok(p) => self.val[a + p],
            Err(_) => 0.0,
        }
    }
    /// The same matrix by rows: for every row the (column, value) pairs, columns ascending.
    pub fn by_rows(&self) -> (Vec<usize>, Vec<usize>, Vec<f64>) {
        let n = self.n;
        let mut cnt = vec![0usize; n + 1];
        for &r in &self.row {
            cnt[r + 1] += 1;
        }
        for i in 0..n {
            cnt[i + 1] += cnt[i];
        }
        let rowptr = cnt.clone();
        let mut col = vec![0usize; self.row.len()];
        let mut val = vec![0f64; self.row.len()];
        let mut next = cnt;
        for c in 0..n {
            for p in self.colptr[c]..self.colptr[c + 1] {
                let r = self.row[p];
                col[next[r]] = c;
                val[next[r]] = self.val[p];
                next[r] += 1;
            }
        }
        (rowptr, col, val)
    }
}

#[inline]
fn amd_flip(i: i64) -> i64 {
    -i - 2
}

fn cs_wclear(mut mark: i64, lemax: i64, w: &mut [i64], n: usize) -> i64 {
    if mark < 2 || mark + lemax < 0 {
        for k in 0..n {
            if w[k] != 0 {
                w[k] = 1;
            }
        }
        mark = 2;
    }
    mark
}

fn cs_tdfs(j: i64, mut k: i64, head: &mut [i64], next: &[i64], post: &mut [i64], stack: &mut [i64]) -> i64 {
    let mut top: i64 = 0;
    stack[0] = j;
    while top >= 0 {
        let p = stack[top as usize];
        let i = head[p as usize];
        if i == -1 {
            top -= 1;
            post[k as usize] = p;
            k += 1;
        } else {
            head[p as usize] = next[i as usize];
            top += 1;
            stack[top as usize] = i;
        }
    }
    k
}

/// Eigen's `internal::minimum_degree_ordering` on the full symmetric pattern given by
/// (`cp`, `ci`) (columns sorted, diagonal included). Returns the n indices of the permutation
/// Eigen calls `m_Pinv`: entry k is the original index that goes to position k.
pub fn amd_order(n_usize: usize, cp_in: &[usize], ci_in: &[usize]) -> Vec<i64> {
    let n = n_usize as i64;
    let mut dense: i64 = std::cmp::max(16, (10.0 * (n as f64).sqrt()) as i64);
    dense = std::cmp::min(n - 2, dense);

    let mut cnz: i64 = ci_in.len() as i64;
    let t: i64 = cnz + cnz / 5 + 2 * n;
    let mut ci: Vec<i64> = vec![0; t as usize];
    for (p, &r) in ci_in.iter().enumerate() {
        ci[p] = r as i64;
    }
    let mut cp: Vec<i64> = cp_in.iter().map(|&x| x as i64).collect();
    debug_assert_eq!(cp.len(), n_usize + 1);

    let np1 = n_usize + 1;
    let mut len = vec![0i64; np1];
    let mut nv = vec![0i64; np1];
    let mut next = vec![0i64; np1];
    let mut head = vec![0i64; np1];
    let mut elen = vec![0i64; np1];
    let mut degree = vec![0i64; np1];
    let mut w = vec![0i64; np1];
    let mut hhead = vec![0i64; np1];
    let mut last = vec![0i64; np1]; // Eigen uses the permutation's storage for this

    for k in 0..n_usize {
        len[k] = cp[k + 1] - cp[k];
    }
    len[n_usize] = 0;
    let nzmax = t;

    for i in 0..=n_usize {
        head[i] = -1;
        last[i] = -1;
        next[i] = -1;
        hhead[i] = -1;
        nv[i] = 1;
        w[i] = 1;
        elen[i] = 0;
        degree[i] = len[i];
    }
    let mut mark = cs_wclear(0, 0, &mut w, n_usize);
    let mut nel: i64 = 0;
    let mut lemax: i64 = 0;
    let mut mindeg: i64 = 0;

    /* --- Initialize degree lists --- */
    for i in 0..n_usize {
        let mut has_diag = false;
        for p in cp[i]..cp[i + 1] {
            if ci[p as usize] == i as i64 {
                has_diag = true;
                break;
            }
        }
        let d = degree[i];
        if d == 1 && has_diag {
            elen[i] = -2;
            nel += 1;
            cp[i] = -1;
            w[i] = 0;
        } else if d > dense || !has_diag {
            nv[i] = 0;
            elen[i] = -1;
            nel += 1;
            cp[i] = amd_flip(n);
            nv[n_usize] += 1;
        } else {
            if head[d as usize] != -1 {
                last[head[d as usize] as usize] = i as i64;
            }
            next[i] = head[d as usize];
            head[d as usize] = i as i64;
        }
    }

    elen[n_usize] = -2;
    cp[n_usize] = -1;
    w[n_usize] = 0;

    while nel < n {
        /* --- Select node of minimum approximate degree --- */
        let mut k: i64 = -1;
        while mindeg < n {
            k = head[mindeg as usize];
            if k != -1 {
                break;
            }
            mindeg += 1;
        }
        let ku = k as usize;
        if next[ku] != -1 {
            last[next[ku] as usize] = -1;
        }
        head[mindeg as usize] = next[ku];
        let elenk = elen[ku];
        let mut nvk = nv[ku];
        nel += nvk;

        /* --- Garbage collection --- */
        if elenk > 0 && cnz + mindeg >= nzmax {
            for j in 0..n_usize {
                let p = cp[j];
                if p >= 0 {
                    cp[j] = ci[p as usize];
                    ci[p as usize] = amd_flip(j as i64);
                }
            }
            let mut q: i64 = 0;
            let mut p: i64 = 0;
            while p < cnz {
                let j = amd_flip(ci[p as usize]);
                p += 1;
                if j >= 0 {
                    ci[q as usize] = cp[j as usize];
                    cp[j as usize] = q;
                    q += 1;
                    for _k3 in 0..(len[j as usize] - 1) {
                        ci[q as usize] = ci[p as usize];
                        q += 1;
                        p += 1;
                    }
                }
            }
            cnz = q;
        }

        /* --- Construct new element --- */
        let mut dk: i64 = 0;
        nv[ku] = -nvk;
        let mut p = cp[ku];
        let pk1 = if elenk == 0 { p } else { cnz };
        let mut pk2 = pk1;
        for k1 in 1..=(elenk + 1) {
            let e: i64;
            let mut pj: i64;
            let ln: i64;
            if k1 > elenk {
                e = k;
                pj = p;
                ln = len[ku] - elenk;
            } else {
                e = ci[p as usize];
                p += 1;
                pj = cp[e as usize];
                ln = len[e as usize];
            }
            for _k2 in 1..=ln {
                let i = ci[pj as usize] as usize;
                pj += 1;
                let nvi = nv[i];
                if nvi <= 0 {
                    continue;
                }
                dk += nvi;
                nv[i] = -nvi;
                ci[pk2 as usize] = i as i64;
                pk2 += 1;
                if next[i] != -1 {
                    last[next[i] as usize] = last[i];
                }
                if last[i] != -1 {
                    next[last[i] as usize] = next[i];
                } else {
                    head[degree[i] as usize] = next[i];
                }
            }
            if e != k {
                cp[e as usize] = amd_flip(k);
                w[e as usize] = 0;
            }
        }
        if elenk != 0 {
            cnz = pk2;
        }
        degree[ku] = dk;
        cp[ku] = pk1;
        len[ku] = pk2 - pk1;
        elen[ku] = -2;

        /* --- Find set differences --- */
        mark = cs_wclear(mark, lemax, &mut w, n_usize);
        for pk in pk1..pk2 {
            let i = ci[pk as usize] as usize;
            let eln = elen[i];
            if eln <= 0 {
                continue;
            }
            let nvi = -nv[i];
            let wnvi = mark - nvi;
            let mut p = cp[i];
            while p <= cp[i] + eln - 1 {
                let e = ci[p as usize] as usize;
                if w[e] >= mark {
                    w[e] -= nvi;
                } else if w[e] != 0 {
                    w[e] = degree[e] + wnvi;
                }
                p += 1;
            }
        }

        /* --- Degree update --- */
        for pk in pk1..pk2 {
            let i = ci[pk as usize] as usize;
            let p1 = cp[i];
            let p2 = p1 + elen[i] - 1;
            let mut pn = p1;
            let mut h: i64 = 0;
            let mut d: i64 = 0;
            let mut p = p1;
            while p <= p2 {
                let e = ci[p as usize] as usize;
                if w[e] != 0 {
                    let dext = w[e] - mark;
                    if dext > 0 {
                        d += dext;
                        ci[pn as usize] = e as i64;
                        pn += 1;
                        h += e as i64;
                    } else {
                        cp[e] = amd_flip(k);
                        w[e] = 0;
                    }
                }
                p += 1;
            }
            elen[i] = pn - p1 + 1;
            let p3 = pn;
            let p4 = p1 + len[i];
            let mut p = p2 + 1;
            while p < p4 {
                let j = ci[p as usize] as usize;
                let nvj = nv[j];
                p += 1;
                if nvj <= 0 {
                    continue;
                }
                d += nvj;
                ci[pn as usize] = j as i64;
                pn += 1;
                h += j as i64;
            }
            if d == 0 {
                cp[i] = amd_flip(k);
                let nvi = -nv[i];
                dk -= nvi;
                nvk += nvi;
                nel += nvi;
                nv[i] = 0;
                elen[i] = -1;
            } else {
                degree[i] = std::cmp::min(degree[i], d);
                ci[pn as usize] = ci[p3 as usize];
                ci[p3 as usize] = ci[p1 as usize];
                ci[p1 as usize] = k;
                len[i] = pn - p1 + 1;
                h %= n;
                next[i] = hhead[h as usize];
                hhead[h as usize] = i as i64;
                last[i] = h;
            }
        }
        degree[ku] = dk;
        lemax = std::cmp::max(lemax, dk);
        mark = cs_wclear(mark + lemax, lemax, &mut w, n_usize);

        /* --- Supernode detection --- */
        for pk in pk1..pk2 {
            let mut i = ci[pk as usize];
            if nv[i as usize] >= 0 {
                continue;
            }
            let h = last[i as usize];
            i = hhead[h as usize];
            hhead[h as usize] = -1;
            while i != -1 && next[i as usize] != -1 {
                let iu = i as usize;
                let ln = len[iu];
                let eln = elen[iu];
                let mut p = cp[iu] + 1;
                while p <= cp[iu] + ln - 1 {
                    w[ci[p as usize] as usize] = mark;
                    p += 1;
                }
                let mut jlast = i;
                let mut j = next[iu];
                while j != -1 {
                    let ju = j as usize;
                    let mut ok = len[ju] == ln && elen[ju] == eln;
                    let mut p = cp[ju] + 1;
                    while ok && p <= cp[ju] + ln - 1 {
                        if w[ci[p as usize] as usize] != mark {
                            ok = false;
                        }
                        p += 1;
                    }
                    if ok {
                        cp[ju] = amd_flip(i);
                        nv[iu] += nv[ju];
                        nv[ju] = 0;
                        elen[ju] = -1;
                        j = next[ju];
                        next[jlast as usize] = j;
                    } else {
                        jlast = j;
                        j = next[ju];
                    }
                }
                i = next[iu];
                mark += 1;
            }
        }

        /* --- Finalize new element --- */
        let mut p = pk1;
        for pk in pk1..pk2 {
            let i = ci[pk as usize] as usize;
            let nvi = -nv[i];
            if nvi <= 0 {
                continue;
            }
            nv[i] = nvi;
            let mut d = degree[i] + dk - nvi;
            d = std::cmp::min(d, n - nel - nvi);
            if head[d as usize] != -1 {
                last[head[d as usize] as usize] = i as i64;
            }
            next[i] = head[d as usize];
            last[i] = -1;
            head[d as usize] = i as i64;
            mindeg = std::cmp::min(mindeg, d);
            degree[i] = d;
            ci[p as usize] = i as i64;
            p += 1;
        }
        nv[ku] = nvk;
        len[ku] = p - pk1;
        if len[ku] == 0 {
            cp[ku] = -1;
            w[ku] = 0;
        }
        if elenk != 0 {
            cnz = p;
        }
    }

    /* --- Postordering --- */
    for i in 0..n_usize {
        cp[i] = amd_flip(cp[i]);
    }
    for j in 0..=n_usize {
        head[j] = -1;
    }
    for j in (0..=n_usize).rev() {
        if nv[j] > 0 {
            continue;
        }
        next[j] = head[cp[j] as usize];
        head[cp[j] as usize] = j as i64;
    }
    for e in (0..=n_usize).rev() {
        if nv[e] <= 0 {
            continue;
        }
        if cp[e] != -1 {
            next[e] = head[cp[e] as usize];
            head[cp[e] as usize] = e as i64;
        }
    }
    let mut post = vec![0i64; np1];
    let mut k: i64 = 0;
    for i in 0..=n_usize {
        if cp[i] == -1 {
            k = cs_tdfs(i as i64, k, &mut head, &next, &mut post, &mut w);
        }
    }
    post.truncate(n_usize);
    post
}

/// Result of `SimplicialLDLT::compute`.
pub struct Ldlt {
    pub n: usize,
    /// `m_P.indices()`: original index -> position.
    pub p: Vec<usize>,
    /// `m_Pinv.indices()`: position -> original index.
    pub pinv: Vec<usize>,
    lp: Vec<usize>,
    li: Vec<usize>,
    lx: Vec<f64>,
    nnz_col: Vec<usize>,
    /// `vectorD()`, in the permuted order. After a failed factorisation only the entries up to
    /// and including the zero pivot are defined (`n_diag_defined` of them).
    pub diag: Vec<f64>,
    pub n_diag_defined: usize,
    /// `info() == Success`
    pub ok: bool,
}

impl Ldlt {
    /// `SimplicialLDLT<SparseMatrix<double,ColMajor,long long>>(a)`, `a` given by its lower
    /// triangle.
    pub fn compute(a: &LowerMat) -> Ldlt {
        let n = a.n;
        // C = a.selfadjointView<Lower>(): the full symmetric matrix, columns sorted
        let mut count = vec![0usize; n + 1];
        for j in 0..n {
            for q in a.colptr[j]..a.colptr[j + 1] {
                let i = a.row[q];
                if i == j {
                    count[j + 1] += 1;
                } else if i > j {
                    count[j + 1] += 1;
                    count[i + 1] += 1;
                }
            }
        }
        for j in 0..n {
            count[j + 1] += count[j];
        }
        let cp = count.clone();
        let mut ci = vec![0usize; cp[n]];
        let mut next = count;
        for j in 0..n {
            for q in a.colptr[j]..a.colptr[j + 1] {
                let i = a.row[q];
                if i == j {
                    ci[next[j]] = i;
                    next[j] += 1;
                } else if i > j {
                    ci[next[j]] = i;
                    next[j] += 1;
                    ci[next[i]] = j;
                    next[i] += 1;
                }
            }
        }
        // AMD ordering of the pattern of C^T + C (the same pattern as C)
        let pinv_i = amd_order(n, &cp, &ci);
        let pinv: Vec<usize> = pinv_i.iter().map(|&x| x as usize).collect();
        let mut p = vec![0usize; n];
        for (k, &node) in pinv.iter().enumerate() {
            p[node] = k;
        }
        // ap.selfadjointView<Upper>() = a.selfadjointView<Lower>().twistedBy(P)
        let mut acount = vec![0usize; n + 1];
        for j in 0..n {
            let jp = p[j];
            for q in a.colptr[j]..a.colptr[j + 1] {
                let i = a.row[q];
                if i < j {
                    continue;
                }
                let ip = p[i];
                acount[std::cmp::max(ip, jp) + 1] += 1;
            }
        }
        for j in 0..n {
            acount[j + 1] += acount[j];
        }
        let ap_ptr = acount.clone();
        let mut ap_row = vec![0usize; ap_ptr[n]];
        let mut ap_val = vec![0f64; ap_ptr[n]];
        let mut anext = acount;
        for j in 0..n {
            let jp = p[j];
            for q in a.colptr[j]..a.colptr[j + 1] {
                let i = a.row[q];
                if i < j {
                    continue;
                }
                let ip = p[i];
                let col = std::cmp::max(ip, jp);
                let k = anext[col];
                anext[col] += 1;
                ap_row[k] = std::cmp::min(ip, jp);
                ap_val[k] = a.val[q];
            }
        }

        // analyzePattern_preordered
        let mut parent = vec![-1i64; n];
        let mut nnz_col = vec![0usize; n];
        let mut tags = vec![0usize; n];
        for k in 0..n {
            parent[k] = -1;
            tags[k] = k;
            nnz_col[k] = 0;
            for q in ap_ptr[k]..ap_ptr[k + 1] {
                let mut i = ap_row[q];
                if i < k {
                    while tags[i] != k {
                        if parent[i] == -1 {
                            parent[i] = k as i64;
                        }
                        nnz_col[i] += 1;
                        tags[i] = k;
                        i = parent[i] as usize;
                    }
                }
            }
        }
        let mut lp = vec![0usize; n + 1];
        for k in 0..n {
            lp[k + 1] = lp[k] + nnz_col[k];
        }
        let mut li = vec![0usize; lp[n]];
        let mut lx = vec![0f64; lp[n]];

        // factorize_preordered<DoLDLT = true>
        let mut y = vec![0f64; n];
        let mut pattern = vec![0usize; n];
        let mut diag = vec![0f64; n];
        let mut ok = true;
        let mut n_diag_defined = n;
        for k in 0..n {
            y[k] = 0.0;
            let mut top = n;
            tags[k] = k;
            nnz_col[k] = 0;
            for q in ap_ptr[k]..ap_ptr[k + 1] {
                let mut i = ap_row[q];
                if i <= k {
                    y[i] += ap_val[q];
                    let mut len = 0usize;
                    while tags[i] != k {
                        pattern[len] = i;
                        len += 1;
                        tags[i] = k;
                        i = parent[i] as usize;
                    }
                    while len > 0 {
                        top -= 1;
                        len -= 1;
                        pattern[top] = pattern[len];
                    }
                }
            }
            // m_shiftScale = 1, m_shiftOffset = 0
            let mut d = y[k] * 1.0 + 0.0;
            y[k] = 0.0;
            while top < n {
                let i = pattern[top];
                let yi = y[i];
                y[i] = 0.0;
                let l_ki = yi / diag[i];
                let p2 = lp[i] + nnz_col[i];
                let cnt = nnz_col[i];
                if cnt >= 8 && li[p2 - 1] - li[lp[i]] + 1 == cnt {
                    // the rows of this column are consecutive (always so for a dense matrix):
                    // the same updates, each on its own element, done several at a time
                    let first = li[lp[i]];
                    axpy_sub(&mut y[first..first + cnt], &lx[lp[i]..p2], yi);
                } else {
                    for pp in lp[i]..p2 {
                        y[li[pp]] -= lx[pp] * yi;
                    }
                }
                d -= l_ki * yi;
                li[p2] = k;
                lx[p2] = l_ki;
                nnz_col[i] += 1;
                top += 1;
            }
            diag[k] = d;
            if d == 0.0 {
                ok = false;
                n_diag_defined = k + 1;
                break;
            }
        }
        Ldlt { n, p, pinv, lp, li, lx, nnz_col, diag, n_diag_defined, ok }
    }

    /// Column `c` of `solve(identity)` as a dense vector in `d` (length n): Eigen solves every
    /// column of the identity on its own, so one column costs one pair of triangular solves.
    pub fn inverse_col(&self, c: usize, d: &mut [f64]) {
        let n = self.n;
        let has_l = !self.li.is_empty();
        // dest = P * e_c
        for v in d.iter_mut() {
            *v = 0.0;
        }
        let start = self.p[c];
        d[start] = 1.0;
        if has_l {
            // unit lower solve, column oriented; everything before `start` is zero
            for i in start..n {
                let tmp = d[i];
                if tmp != 0.0 {
                    for q in self.lp[i]..self.lp[i] + self.nnz_col[i] {
                        d[self.li[q]] -= tmp * self.lx[q];
                    }
                }
            }
        }
        // dest = D^-1 * dest, as (1/d) * x
        for i in 0..n {
            d[i] = (1.0 / self.diag[i]) * d[i];
        }
        if has_l {
            // unit upper solve with L^T, row oriented
            for i in (0..n).rev() {
                let mut tmp = d[i];
                for q in self.lp[i]..self.lp[i] + self.nnz_col[i] {
                    tmp -= self.lx[q] * d[self.li[q]];
                }
                d[i] = tmp;
            }
        }
    }

    /// Entry (r, c) of the inverse as Eigen stores it, given the dense column from
    /// `inverse_col`: an exact zero is not stored and reads back as +0.
    #[inline]
    pub fn stored(&self, d: &[f64], r: usize) -> f64 {
        let v = d[self.p[r]];
        if v == 0.0 {
            0.0
        } else {
            v
        }
    }

    /// `solve(identity)` assigned to a sparse matrix: the inverse, exact zeros not stored.
    /// Must only be called when `ok` (Eigen leaves the result unset otherwise).
    ///
    /// Eigen solves the columns of the identity one after the other. Here all columns are
    /// solved together, row operation by row operation: every element still receives the
    /// same updates in the same order, but an update now runs along a row of the work
    /// matrix, several columns at a time.
    pub fn inverse(&self) -> ColMat {
        let n = self.n;
        // Eigen skips a forward step whose multiplier is exactly zero; computing it instead
        // subtracts 0 * l, which changes nothing as long as l is finite
        if n < 8 || self.lx.iter().any(|x| !x.is_finite()) {
            return self.inverse_by_columns();
        }
        let mut d = vec![0f64; n * n]; // d[row * n + column], rows in the permuted order
        for c in 0..n {
            d[self.p[c] * n + c] = 1.0;
        }
        let has_l = !self.li.is_empty();
        if has_l {
            // unit lower solve
            for i in 0..n {
                for q in self.lp[i]..self.lp[i] + self.nnz_col[i] {
                    let r = self.li[q];
                    let (a, b) = d.split_at_mut(r * n);
                    axpy_sub(&mut b[..n], &a[i * n..i * n + n], self.lx[q]);
                }
            }
        }
        for i in 0..n {
            let inv = 1.0 / self.diag[i];
            for v in d[i * n..(i + 1) * n].iter_mut() {
                *v = inv * *v;
            }
        }
        if has_l {
            // unit upper solve with L^T
            for i in (0..n).rev() {
                for q in self.lp[i]..self.lp[i] + self.nnz_col[i] {
                    let r = self.li[q];
                    let (a, b) = d.split_at_mut(r * n);
                    axpy_sub(&mut a[i * n..i * n + n], &b[..n], self.lx[q]);
                }
            }
        }
        let mut out = ColMat { n, colptr: vec![0; n + 1], row: Vec::new(), val: Vec::new() };
        out.row.reserve(n * n);
        out.val.reserve(n * n);
        for c in 0..n {
            for r in 0..n {
                let v = d[self.p[r] * n + c];
                if !(v == 0.0) {
                    out.row.push(r);
                    out.val.push(v);
                }
            }
            out.colptr[c + 1] = out.row.len();
        }
        out
    }

    /// The inverse, one column at a time, exactly as Eigen does it.
    pub fn inverse_by_columns(&self) -> ColMat {
        let n = self.n;
        let mut out = ColMat { n, colptr: vec![0; n + 1], row: Vec::new(), val: Vec::new() };
        let mut d = vec![0f64; n];
        for c in 0..n {
            self.inverse_col(c, &mut d);
            // dest = Pinv * dest, then keep the entries that are not exactly zero
            for r in 0..n {
                let v = d[self.p[r]];
                if !(v == 0.0) {
                    out.row.push(r);
                    out.val.push(v);
                }
            }
            out.colptr[c + 1] = out.row.len();
        }
        out
    }

    /// `vectorD().minCoeff()` in Eigen's SSE2 order.
    pub fn diag_min(&self) -> f64 {
        redux(self.n, |i| self.diag[i], |a, b| if b < a { b } else { a }, |a0, a1| if a0 < a1 { a0 } else { a1 })
    }
    /// `vectorD().maxCoeff()` in Eigen's SSE2 order.
    pub fn diag_max(&self) -> f64 {
        redux(self.n, |i| self.diag[i], |a, b| if b > a { b } else { a }, |a0, a1| if a0 > a1 { a0 } else { a1 })
    }
}

/// y[k] -= l[k] * t for every k: independent updates, so the compiler may do several at once.
/// No fused multiply-add is used (Rust never contracts a product and a sum), so each result
/// is the one GCTA's scalar loop gives.
#[inline]
pub fn axpy_sub(y: &mut [f64], l: &[f64], t: f64) {
    #[cfg(target_arch = "x86_64")]
    {
        if crate::kernels::use_avx2() {
            return unsafe { axpy_sub_avx2(y, l, t) };
        }
    }
    axpy_sub_plain(y, l, t)
}

#[inline(always)]
fn axpy_sub_plain(y: &mut [f64], l: &[f64], t: f64) {
    for (a, b) in y.iter_mut().zip(l.iter()) {
        *a -= *b * t;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn axpy_sub_avx2(y: &mut [f64], l: &[f64], t: f64) {
    axpy_sub_plain(y, l, t)
}

/// Eigen's vectorised reduction (`redux_impl<..., LinearVectorizedTraversal, NoUnrolling>`)
/// with packets of two doubles. `op(a, b)` combines an accumulator with a new value (it is
/// used both for the packet lanes and for the scalar tail, which agree for sum, min and max),
/// `pre(a0, a1)` reduces the two lanes of the last packet.
#[inline]
pub fn redux<G, O, P>(n: usize, get: G, op: O, pre: P) -> f64
where
    G: Fn(usize) -> f64,
    O: Fn(f64, f64) -> f64,
    P: Fn(f64, f64) -> f64,
{
    if n == 0 {
        return 0.0;
    }
    let aligned_size2 = (n / 4) * 4;
    let aligned_size = (n / 2) * 2;
    if aligned_size == 0 {
        return get(0);
    }
    let mut a0 = get(0);
    let mut a1 = get(1);
    if aligned_size > 2 {
        let mut b0 = get(2);
        let mut b1 = get(3);
        let mut i = 4;
        while i < aligned_size2 {
            a0 = op(a0, get(i));
            a1 = op(a1, get(i + 1));
            b0 = op(b0, get(i + 2));
            b1 = op(b1, get(i + 3));
            i += 4;
        }
        a0 = op(a0, b0);
        a1 = op(a1, b1);
        if aligned_size > aligned_size2 {
            a0 = op(a0, get(aligned_size2));
            a1 = op(a1, get(aligned_size2 + 1));
        }
    }
    let mut res = pre(a0, a1);
    for i in aligned_size..n {
        res = op(res, get(i));
    }
    res
}

/// `sum()` of n values in Eigen's SSE2 order.
#[inline]
pub fn redux_sum<G: Fn(usize) -> f64>(n: usize, get: G) -> f64 {
    redux(n, get, |a, b| a + b, |a0, a1| a0 + a1)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dense_lower(a: &[Vec<f64>]) -> LowerMat {
        let n = a.len();
        let mut m = LowerMat::new(n);
        for j in 0..n {
            for i in j..n {
                m.row.push(i);
                m.val.push(a[i][j]);
            }
            m.colptr[j + 1] = m.row.len();
        }
        m
    }

    #[test]
    fn inverse_of_small_matrix() {
        let a = vec![vec![4.0, 1.0, 0.5], vec![1.0, 3.0, 0.2], vec![0.5, 0.2, 2.0]];
        let m = dense_lower(&a);
        let f = Ldlt::compute(&m);
        assert!(f.ok);
        let inv = f.inverse();
        for i in 0..3 {
            for j in 0..3 {
                let mut s = 0.0;
                for k in 0..3 {
                    s += a[i][k] * inv.coeff(k, j);
                }
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((s - want).abs() < 1e-12, "({}, {}) = {}", i, j, s);
            }
        }
    }

    #[test]
    fn inverse_together_equals_inverse_by_columns() {
        // random symmetric positive definite matrices, dense and banded
        let mut s = 0x1234_5678_9abc_def1u64;
        let mut rnd = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        for &(n, band) in &[(9usize, 9usize), (40, 40), (63, 5), (120, 120), (150, 30)] {
            let mut m = LowerMat::new(n);
            for j in 0..n {
                for i in j..n {
                    if i - j < band {
                        m.row.push(i);
                        m.val.push(if i == j { n as f64 + rnd() } else { rnd() });
                    }
                }
                m.colptr[j + 1] = m.row.len();
            }
            let f = Ldlt::compute(&m);
            assert!(f.ok);
            let a = f.inverse();
            let b = f.inverse_by_columns();
            assert_eq!(a.colptr, b.colptr, "n = {}", n);
            assert_eq!(a.row, b.row);
            assert!(a.val.iter().zip(b.val.iter()).all(|(x, y)| x.to_bits() == y.to_bits()), "n = {}, band {}", n, band);
        }
    }

    #[test]
    fn redux_order() {
        let v = [1e16, 1.0, -1e16, 1.0, 1.0, 1.0, 1.0];
        // lanes: (1e16 + 1) , (1 + 1) | (-1e16 + 1), (1) ; then pairwise, then tail
        let s = redux_sum(v.len(), |i| v[i]);
        let a0 = 1e16 + 1.0;
        let a1 = 1.0 + 1.0;
        let b0 = -1e16;
        let b1 = 1.0;
        let want = ((a0 + b0) + 1.0 + ((a1 + b1) + 1.0)) + 1.0;
        let _ = want;
        // n = 7: aligned_size = 6, aligned_size2 = 4
        let x0 = 1e16 + -1e16; // lane 0: v0 + v2
        let x1 = 1.0 + 1.0; // lane 1: v1 + v3
        let y0 = x0 + 1.0; // + v4
        let y1 = x1 + 1.0; // + v5
        assert_eq!(s, (y0 + y1) + 1.0);
    }
}
