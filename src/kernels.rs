//! Sums over samples in the exact order of Eigen's SSE2 reductions.
//!
//! GCTA builds a vector of centred genotypes per variant (`makex_eigenVector`) and takes
//! `x.squaredNorm()` and `x_i.dot(x_j)`. Compiled without `-march`, Eigen evaluates both as
//! element-wise products summed in two packets of two doubles: four running sums over the
//! elements with index 0, 1, 2, 3 modulo 4, combined as (s0 + s2) + (s1 + s3), then the tail.
//! A centred genotype takes one of four values (three genotypes and "missing", which becomes
//! 0), so the vectors are never materialised here: each sample contributes a value looked up
//! by its 2-bit code. The additions happen in the same order with the same operands, so the
//! results are bit-identical to GCTA's on any CPU. The AVX2 path keeps the four sums in one
//! register (one lane per sum); it does not reorder anything.
//!
//! The running sums make the work a chain of additions that cannot be shortened, so one sum
//! costs the latency of an addition per four samples however wide the CPU is. The `_x4`
//! variants run four independent sums side by side (four variances, or four dot products
//! with one shared variant), each in the order described above; the CPU overlaps the chains.

use crate::sparse::redux_sum;

#[inline]
fn code_at(codes: &[u8], k: usize) -> usize {
    ((codes[k >> 2] >> ((k & 3) * 2)) & 3) as usize
}

/// sum over samples of `lut_a[code_a] * lut_b[code_b]` (the dot product of two variants).
pub fn dot_codes(a: &[u8], lut_a: &[f64; 4], b: &[u8], lut_b: &[f64; 4], n: usize) -> f64 {
    // 16 possible products
    let mut prod = [0f64; 16];
    for ca in 0..4 {
        for cb in 0..4 {
            prod[ca * 4 + cb] = lut_a[ca] * lut_b[cb];
        }
    }
    if n < 8 {
        return redux_sum(n, |k| prod[code_at(a, k) * 4 + code_at(b, k)]);
    }
    #[cfg(target_arch = "x86_64")]
    {
        if use_avx2() {
            return unsafe { dot_codes_avx2(a, lut_a, b, lut_b, &prod, n) };
        }
    }
    dot_codes_scalar(a, b, &prod, n)
}

fn dot_codes_scalar(a: &[u8], b: &[u8], prod: &[f64; 16], n: usize) -> f64 {
    let q = n / 4;
    let pick = |byte_a: u8, byte_b: u8, l: usize| -> f64 { prod[(((byte_a >> (2 * l)) & 3) as usize) * 4 + ((byte_b >> (2 * l)) & 3) as usize] };
    let mut acc = [pick(a[0], b[0], 0), pick(a[0], b[0], 1), pick(a[0], b[0], 2), pick(a[0], b[0], 3)];
    for i in 1..q {
        let (x, y) = (a[i], b[i]);
        acc[0] += pick(x, y, 0);
        acc[1] += pick(x, y, 1);
        acc[2] += pick(x, y, 2);
        acc[3] += pick(x, y, 3);
    }
    finish(acc, n, |k| prod[code_at(a, k) * 4 + code_at(b, k)])
}

/// Combine the four running sums and add the up to three remaining elements as Eigen does.
#[inline]
fn finish<G: Fn(usize) -> f64>(acc: [f64; 4], n: usize, get: G) -> f64 {
    let q4 = (n / 4) * 4;
    let mut a0 = acc[0] + acc[2];
    let mut a1 = acc[1] + acc[3];
    let rem = n - q4;
    if rem >= 2 {
        a0 += get(q4);
        a1 += get(q4 + 1);
    }
    let mut res = a0 + a1;
    if rem & 1 == 1 {
        res += get(n - 1);
    }
    res
}

/// sum over samples of `lut[code]^2` (the squared norm of a variant).
pub fn sqnorm_codes(a: &[u8], lut: &[f64; 4], n: usize) -> f64 {
    let sq = [lut[0] * lut[0], lut[1] * lut[1], lut[2] * lut[2], lut[3] * lut[3]];
    if n < 8 {
        return redux_sum(n, |k| sq[code_at(a, k)]);
    }
    #[cfg(target_arch = "x86_64")]
    {
        if use_avx2() {
            return unsafe { sqnorm_codes_avx2(a, &sq, n) };
        }
    }
    let q = n / 4;
    let pick = |byte: u8, l: usize| -> f64 { sq[((byte >> (2 * l)) & 3) as usize] };
    let mut acc = [pick(a[0], 0), pick(a[0], 1), pick(a[0], 2), pick(a[0], 3)];
    for &x in &a[1..q] {
        acc[0] += pick(x, 0);
        acc[1] += pick(x, 1);
        acc[2] += pick(x, 2);
        acc[3] += pick(x, 3);
    }
    finish(acc, n, |k| sq[code_at(a, k)])
}

/// Four dot products with one shared variant `a`: `out[k]` is `dot_codes(a, lut_a, b[k], lut_b[k], n)`
/// bit for bit.
pub fn dot_codes_x4(a: &[u8], lut_a: &[f64; 4], b: [&[u8]; 4], lut_b: [&[f64; 4]; 4], n: usize) -> [f64; 4] {
    #[cfg(target_arch = "x86_64")]
    {
        if n >= 8 && use_avx2() {
            return unsafe { dot_codes_x4_avx2(a, lut_a, b, lut_b, n) };
        }
    }
    [
        dot_codes(a, lut_a, b[0], lut_b[0], n),
        dot_codes(a, lut_a, b[1], lut_b[1], n),
        dot_codes(a, lut_a, b[2], lut_b[2], n),
        dot_codes(a, lut_a, b[3], lut_b[3], n),
    ]
}

/// Four squared norms: `out[k]` is `sqnorm_codes(a[k], lut[k], n)` bit for bit.
pub fn sqnorm_codes_x4(a: [&[u8]; 4], lut: [&[f64; 4]; 4], n: usize) -> [f64; 4] {
    #[cfg(target_arch = "x86_64")]
    {
        if n >= 8 && use_avx2() {
            return unsafe { sqnorm_codes_x4_avx2(a, lut, n) };
        }
    }
    [sqnorm_codes(a[0], lut[0], n), sqnorm_codes(a[1], lut[1], n), sqnorm_codes(a[2], lut[2], n), sqnorm_codes(a[3], lut[3], n)]
}

static FORCE_SCALAR: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Use the portable code path even where AVX2 is available (for testing).
pub fn force_scalar(on: bool) {
    FORCE_SCALAR.store(on, std::sync::atomic::Ordering::Relaxed);
}

#[cfg(target_arch = "x86_64")]
#[inline]
pub fn use_avx2() -> bool {
    !FORCE_SCALAR.load(std::sync::atomic::Ordering::Relaxed) && std::is_x86_feature_detected!("avx2")
}

#[cfg(not(target_arch = "x86_64"))]
#[inline]
pub fn use_avx2() -> bool {
    false
}

/// Name of the code path in use.
pub fn code_path() -> &'static str {
    #[cfg(target_arch = "x86_64")]
    {
        if use_avx2() {
            return "avx2";
        }
    }
    "portable"
}

/// For every byte value, the positions (as pairs of 32-bit lanes) of the four doubles that
/// `vpermd` has to pick from a register holding the four values of a variant.
#[cfg(target_arch = "x86_64")]
fn perm_table() -> &'static [[u32; 8]; 256] {
    static T: std::sync::OnceLock<Box<[[u32; 8]; 256]>> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut t = Box::new([[0u32; 8]; 256]);
        for b in 0..256usize {
            for l in 0..4 {
                let c = ((b >> (2 * l)) & 3) as u32;
                t[b][2 * l] = 2 * c;
                t[b][2 * l + 1] = 2 * c + 1;
            }
        }
        t
    })
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn sqnorm_codes_avx2(a: &[u8], sq: &[f64; 4], n: usize) -> f64 {
    use std::arch::x86_64::*;
    let t = perm_table();
    let q = n / 4;
    let vals = _mm256_castpd_si256(_mm256_loadu_pd(sq.as_ptr()));
    let get = |byte: u8| -> __m256d {
        let idx = _mm256_loadu_si256(t[byte as usize].as_ptr() as *const __m256i);
        _mm256_castsi256_pd(_mm256_permutevar8x32_epi32(vals, idx))
    };
    let mut acc = get(a[0]);
    for &x in &a[1..q] {
        acc = _mm256_add_pd(acc, get(x));
    }
    let mut out = [0f64; 4];
    _mm256_storeu_pd(out.as_mut_ptr(), acc);
    finish(out, n, |k| sq[code_at(a, k)])
}

/// Materialise the values of both variants for four samples (one permutation each) and
/// multiply: the very operation Eigen does on the vectors GCTA builds.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn dot_codes_avx2(a: &[u8], lut_a: &[f64; 4], b: &[u8], lut_b: &[f64; 4], prod: &[f64; 16], n: usize) -> f64 {
    use std::arch::x86_64::*;
    let t = perm_table();
    let q = n / 4;
    let va = _mm256_castpd_si256(_mm256_loadu_pd(lut_a.as_ptr()));
    let vb = _mm256_castpd_si256(_mm256_loadu_pd(lut_b.as_ptr()));
    let get = |xa: u8, xb: u8| -> __m256d {
        let ia = _mm256_loadu_si256(t[xa as usize].as_ptr() as *const __m256i);
        let ib = _mm256_loadu_si256(t[xb as usize].as_ptr() as *const __m256i);
        let pa = _mm256_castsi256_pd(_mm256_permutevar8x32_epi32(va, ia));
        let pb = _mm256_castsi256_pd(_mm256_permutevar8x32_epi32(vb, ib));
        _mm256_mul_pd(pa, pb)
    };
    let mut acc = get(a[0], b[0]);
    for i in 1..q {
        acc = _mm256_add_pd(acc, get(*a.get_unchecked(i), *b.get_unchecked(i)));
    }
    let mut out = [0f64; 4];
    _mm256_storeu_pd(out.as_mut_ptr(), acc);
    finish(out, n, |k| prod[code_at(a, k) * 4 + code_at(b, k)])
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn dot_codes_x4_avx2(a: &[u8], lut_a: &[f64; 4], b: [&[u8]; 4], lut_b: [&[f64; 4]; 4], n: usize) -> [f64; 4] {
    use std::arch::x86_64::*;
    let t = perm_table();
    let q = n / 4;
    assert!(a.len() >= q && b.iter().all(|x| x.len() >= q));
    let va = _mm256_castpd_si256(_mm256_loadu_pd(lut_a.as_ptr()));
    let vb = [
        _mm256_castpd_si256(_mm256_loadu_pd(lut_b[0].as_ptr())),
        _mm256_castpd_si256(_mm256_loadu_pd(lut_b[1].as_ptr())),
        _mm256_castpd_si256(_mm256_loadu_pd(lut_b[2].as_ptr())),
        _mm256_castpd_si256(_mm256_loadu_pd(lut_b[3].as_ptr())),
    ];
    let pick = |vals: __m256i, byte: u8| -> __m256d {
        let idx = _mm256_loadu_si256(t.get_unchecked(byte as usize).as_ptr() as *const __m256i);
        _mm256_castsi256_pd(_mm256_permutevar8x32_epi32(vals, idx))
    };
    let pa = pick(va, a[0]);
    let mut acc0 = _mm256_mul_pd(pa, pick(vb[0], b[0][0]));
    let mut acc1 = _mm256_mul_pd(pa, pick(vb[1], b[1][0]));
    let mut acc2 = _mm256_mul_pd(pa, pick(vb[2], b[2][0]));
    let mut acc3 = _mm256_mul_pd(pa, pick(vb[3], b[3][0]));
    for i in 1..q {
        let pa = pick(va, *a.get_unchecked(i));
        acc0 = _mm256_add_pd(acc0, _mm256_mul_pd(pa, pick(vb[0], *b[0].get_unchecked(i))));
        acc1 = _mm256_add_pd(acc1, _mm256_mul_pd(pa, pick(vb[1], *b[1].get_unchecked(i))));
        acc2 = _mm256_add_pd(acc2, _mm256_mul_pd(pa, pick(vb[2], *b[2].get_unchecked(i))));
        acc3 = _mm256_add_pd(acc3, _mm256_mul_pd(pa, pick(vb[3], *b[3].get_unchecked(i))));
    }
    let mut res = [0f64; 4];
    for (k, acc) in [acc0, acc1, acc2, acc3].into_iter().enumerate() {
        let mut out = [0f64; 4];
        _mm256_storeu_pd(out.as_mut_ptr(), acc);
        res[k] = finish(out, n, |j| lut_a[code_at(a, j)] * lut_b[k][code_at(b[k], j)]);
    }
    res
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn sqnorm_codes_x4_avx2(a: [&[u8]; 4], lut: [&[f64; 4]; 4], n: usize) -> [f64; 4] {
    use std::arch::x86_64::*;
    let t = perm_table();
    let q = n / 4;
    assert!(a.iter().all(|x| x.len() >= q));
    let mut sq = [[0f64; 4]; 4];
    for k in 0..4 {
        for c in 0..4 {
            sq[k][c] = lut[k][c] * lut[k][c];
        }
    }
    let v = [
        _mm256_castpd_si256(_mm256_loadu_pd(sq[0].as_ptr())),
        _mm256_castpd_si256(_mm256_loadu_pd(sq[1].as_ptr())),
        _mm256_castpd_si256(_mm256_loadu_pd(sq[2].as_ptr())),
        _mm256_castpd_si256(_mm256_loadu_pd(sq[3].as_ptr())),
    ];
    let pick = |vals: __m256i, byte: u8| -> __m256d {
        let idx = _mm256_loadu_si256(t.get_unchecked(byte as usize).as_ptr() as *const __m256i);
        _mm256_castsi256_pd(_mm256_permutevar8x32_epi32(vals, idx))
    };
    let mut acc0 = pick(v[0], a[0][0]);
    let mut acc1 = pick(v[1], a[1][0]);
    let mut acc2 = pick(v[2], a[2][0]);
    let mut acc3 = pick(v[3], a[3][0]);
    for i in 1..q {
        acc0 = _mm256_add_pd(acc0, pick(v[0], *a[0].get_unchecked(i)));
        acc1 = _mm256_add_pd(acc1, pick(v[1], *a[1].get_unchecked(i)));
        acc2 = _mm256_add_pd(acc2, pick(v[2], *a[2].get_unchecked(i)));
        acc3 = _mm256_add_pd(acc3, pick(v[3], *a[3].get_unchecked(i)));
    }
    let mut res = [0f64; 4];
    for (k, acc) in [acc0, acc1, acc2, acc3].into_iter().enumerate() {
        let mut out = [0f64; 4];
        _mm256_storeu_pd(out.as_mut_ptr(), acc);
        res[k] = finish(out, n, |j| sq[k][code_at(a[k], j)]);
    }
    res
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(s: &mut u64) -> u64 {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *s >> 33
    }

    fn reference(a: &[u8], la: &[f64; 4], b: &[u8], lb: &[f64; 4], n: usize) -> (f64, f64) {
        let xa: Vec<f64> = (0..n).map(|k| la[code_at(a, k)]).collect();
        let xb: Vec<f64> = (0..n).map(|k| lb[code_at(b, k)]).collect();
        (redux_sum(n, |k| xa[k] * xb[k]), redux_sum(n, |k| xa[k] * xa[k]))
    }

    #[test]
    fn kernels_match_reference_order() {
        let mut s = 12345u64;
        for n in [1usize, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 31, 32, 33, 34, 35, 633, 1000, 1001, 1002, 1003, 3202] {
            let bytes = n.div_ceil(4);
            for _rep in 0..20 {
                let mut a: Vec<u8> = (0..bytes).map(|_| lcg(&mut s) as u8).collect();
                let mut b: Vec<u8> = (0..bytes).map(|_| lcg(&mut s) as u8).collect();
                if n % 4 != 0 {
                    let m = (1u8 << (2 * (n % 4))) - 1;
                    a[bytes - 1] &= m;
                    b[bytes - 1] &= m;
                }
                let mu_a = (lcg(&mut s) % 2000) as f64 / 1000.0 + 1e-7;
                let mu_b = (lcg(&mut s) % 2000) as f64 / 997.0;
                let la = [2.0 - mu_a, 0.0, 1.0 - mu_a, 0.0 - mu_a];
                let lb = [(2.0 - 2.0) - mu_b, 0.0, (2.0 - 1.0) - mu_b, (2.0 - 0.0) - mu_b];
                let (d_ref, s_ref) = reference(&a, &la, &b, &lb, n);
                for scalar in [true, false] {
                    force_scalar(scalar);
                    let d = dot_codes(&a, &la, &b, &lb, n);
                    let q = sqnorm_codes(&a, &la, n);
                    assert_eq!(d.to_bits(), d_ref.to_bits(), "dot n={} scalar={}", n, scalar);
                    assert_eq!(q.to_bits(), s_ref.to_bits(), "sqnorm n={} scalar={}", n, scalar);
                }
                force_scalar(false);
                // four at a time: the same bits as one at a time
                let mut others: Vec<Vec<u8>> = Vec::new();
                let mut luts: Vec<[f64; 4]> = Vec::new();
                for _k in 0..4 {
                    let mut o: Vec<u8> = (0..bytes).map(|_| lcg(&mut s) as u8).collect();
                    if n % 4 != 0 {
                        o[bytes - 1] &= (1u8 << (2 * (n % 4))) - 1;
                    }
                    let mu = (lcg(&mut s) % 2000) as f64 / 993.0;
                    others.push(o);
                    luts.push([2.0 - mu, 0.0, 1.0 - mu, 0.0 - mu]);
                }
                for scalar in [true, false] {
                    force_scalar(scalar);
                    let d4 = dot_codes_x4(&a, &la, [&others[0], &others[1], &others[2], &others[3]], [&luts[0], &luts[1], &luts[2], &luts[3]], n);
                    let q4 = sqnorm_codes_x4([&others[0], &others[1], &others[2], &others[3]], [&luts[0], &luts[1], &luts[2], &luts[3]], n);
                    for k in 0..4 {
                        let (d_ref, _) = reference(&others[k], &luts[k], &a, &la, n);
                        let (_, s_ref) = reference(&others[k], &luts[k], &others[k], &luts[k], n);
                        assert_eq!(d4[k].to_bits(), d_ref.to_bits(), "dot x4 n={} scalar={}", n, scalar);
                        assert_eq!(q4[k].to_bits(), s_ref.to_bits(), "sqnorm x4 n={} scalar={}", n, scalar);
                    }
                }
                force_scalar(false);
            }
        }
    }
}
