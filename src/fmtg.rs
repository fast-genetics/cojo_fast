//! Number formatting as a C++ output stream does it by default (`ofile << x`), which is
//! printf's `%g` with a precision of 6 significant digits, and text-to-number conversion as
//! C's `atof` and `atoi` do it.

use std::fmt::Write;

/// `%.{prec}g` of a double.
pub fn fmt_g(x: f64, prec: usize) -> String {
    let mut s = String::with_capacity(24);
    write_g(&mut s, x, prec);
    s
}

/// A small buffer on the stack to format one number into.
struct StackBuf {
    b: [u8; 48],
    n: usize,
}

impl std::fmt::Write for StackBuf {
    fn write_str(&mut self, s: &str) -> std::fmt::Result {
        let v = s.as_bytes();
        if self.n + v.len() > self.b.len() {
            return Err(std::fmt::Error);
        }
        self.b[self.n..self.n + v.len()].copy_from_slice(v);
        self.n += v.len();
        Ok(())
    }
}

/// Append `%.{prec}g` of `x` to `out`.
pub fn write_g(out: &mut String, x: f64, prec: usize) {
    if x.is_nan() {
        out.push_str(if x.is_sign_negative() { "-nan" } else { "nan" });
        return;
    }
    if x.is_infinite() {
        out.push_str(if x < 0.0 { "-inf" } else { "inf" });
        return;
    }
    if x == 0.0 {
        out.push_str(if x.is_sign_negative() { "-0" } else { "0" });
        return;
    }
    let p = if prec == 0 { 1 } else { prec.min(40) };
    // the value rounded to p significant digits, exactly (round half to even on the exact
    // binary value, as printf does): "d.ddddde-7"
    let mut sb = StackBuf { b: [0; 48], n: 0 };
    if write!(sb, "{:.*e}", p - 1, x).is_err() {
        // cannot happen for p <= 40
        let _ = write!(out, "{:.*e}", p - 1, x);
        return;
    }
    let e = &sb.b[..sb.n];
    let neg = e[0] == b'-';
    let body = if neg { &e[1..] } else { e };
    let epos = body.iter().rposition(|&c| c == b'e').unwrap();
    let mut exp: i32 = 0;
    let mut eneg = false;
    for &c in &body[epos + 1..] {
        if c == b'-' {
            eneg = true;
        } else {
            exp = exp * 10 + (c - b'0') as i32;
        }
    }
    if eneg {
        exp = -exp;
    }
    // the p digits without the decimal point
    let mut dig = [0u8; 44];
    let mut nd = 0;
    for &c in &body[..epos] {
        if c != b'.' {
            dig[nd] = c;
            nd += 1;
        }
    }
    // %g drops trailing zeros
    let mut last = nd;
    while last > 1 && dig[last - 1] == b'0' {
        last -= 1;
    }
    if neg {
        out.push('-');
    }
    let push = |out: &mut String, d: &[u8]| {
        for &c in d {
            out.push(c as char);
        }
    };
    if exp < -4 || exp >= p as i32 {
        out.push(dig[0] as char);
        if last > 1 {
            out.push('.');
            push(out, &dig[1..last]);
        }
        out.push('e');
        out.push(if exp < 0 { '-' } else { '+' });
        let a = exp.unsigned_abs();
        if a < 10 {
            out.push('0');
        }
        let _ = write!(out, "{}", a);
    } else if exp >= 0 {
        let int_len = exp as usize + 1;
        push(out, &dig[..int_len]);
        if last > int_len {
            out.push('.');
            push(out, &dig[int_len..last]);
        }
    } else {
        out.push_str("0.");
        for _ in 0..(-exp - 1) {
            out.push('0');
        }
        push(out, &dig[..last]);
    }
}

/// C `atof`: the longest prefix of `s` (after leading white space) that is a valid floating
/// point number, 0 if there is none. Decimal, hexadecimal, `inf`/`infinity` and `nan` forms.
pub fn atof(s: &str) -> f64 {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let start = i;
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let rest = &b[i..];
    let lower = |n: usize| -> Vec<u8> { rest.iter().take(n).map(|c| c.to_ascii_lowercase()).collect() };
    if lower(3) == b"inf" {
        return if neg { f64::NEG_INFINITY } else { f64::INFINITY };
    }
    if lower(3) == b"nan" {
        return if neg { -f64::NAN } else { f64::NAN };
    }
    if rest.len() >= 2 && rest[0] == b'0' && (rest[1] == b'x' || rest[1] == b'X') {
        if let Some(v) = parse_hex_float(&rest[2..]) {
            return if neg { -v } else { v };
        }
        return if neg { -0.0 } else { 0.0 }; // "0x" alone: the "0" is the number
    }
    // decimal: digits [. digits] [e [+-] digits]
    let mut j = i;
    let mut ndig = 0;
    while j < b.len() && b[j].is_ascii_digit() {
        j += 1;
        ndig += 1;
    }
    if j < b.len() && b[j] == b'.' {
        let mut k = j + 1;
        let mut nfrac = 0;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
            nfrac += 1;
        }
        if ndig + nfrac > 0 {
            j = k;
            ndig += nfrac;
        }
    }
    if ndig == 0 {
        return 0.0;
    }
    if j < b.len() && (b[j] == b'e' || b[j] == b'E') {
        let mut k = j + 1;
        if k < b.len() && (b[k] == b'+' || b[k] == b'-') {
            k += 1;
        }
        let d0 = k;
        while k < b.len() && b[k].is_ascii_digit() {
            k += 1;
        }
        if k > d0 {
            j = k;
        }
    }
    // Rust's parser is correctly rounded, as glibc's strtod is
    s[start..j].parse::<f64>().unwrap_or(0.0)
}

/// Whether `s` starts (after white space) with something C's `strtod` converts, which is
/// what `std::stod` needs in order not to throw `invalid_argument`.
pub fn has_number_prefix(s: &str) -> bool {
    let b = s.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']).as_bytes();
    let b = if !b.is_empty() && (b[0] == b'+' || b[0] == b'-') { &b[1..] } else { b };
    let lower: Vec<u8> = b.iter().take(3).map(|c| c.to_ascii_lowercase()).collect();
    if lower == b"inf" || lower == b"nan" {
        return true;
    }
    match b {
        [d, ..] if d.is_ascii_digit() => true,
        [b'.', d, ..] if d.is_ascii_digit() => true,
        _ => false,
    }
}

fn parse_hex_float(b: &[u8]) -> Option<f64> {
    let mut mant: f64 = 0.0;
    let mut any = false;
    let mut i = 0;
    let mut exp: i32 = 0;
    while i < b.len() && b[i].is_ascii_hexdigit() {
        mant = mant * 16.0 + (b[i] as char).to_digit(16).unwrap() as f64;
        i += 1;
        any = true;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_hexdigit() {
            mant = mant * 16.0 + (b[i] as char).to_digit(16).unwrap() as f64;
            exp -= 4;
            i += 1;
            any = true;
        }
    }
    if !any {
        return None;
    }
    if i < b.len() && (b[i] == b'p' || b[i] == b'P') {
        let mut k = i + 1;
        let mut eneg = false;
        if k < b.len() && (b[k] == b'+' || b[k] == b'-') {
            eneg = b[k] == b'-';
            k += 1;
        }
        let d0 = k;
        let mut e: i32 = 0;
        while k < b.len() && b[k].is_ascii_digit() {
            e = e.saturating_mul(10).saturating_add((b[k] - b'0') as i32);
            k += 1;
        }
        if k > d0 {
            exp = exp.saturating_add(if eneg { -e } else { e });
        }
    }
    Some(mant * 2f64.powi(exp))
}

/// C `atoi`: optional white space, optional sign, digits; 0 if there are none.
pub fn atoi(s: &str) -> i32 {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let mut v: i64 = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        v = v * 10 + (b[i] - b'0') as i64;
        if v > i32::MAX as i64 + 1 {
            v = i32::MAX as i64 + 1;
        }
        i += 1;
    }
    let v = if neg { -v } else { v };
    v.clamp(i32::MIN as i64, i32::MAX as i64) as i32
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn g_format() {
        assert_eq!(fmt_g(0.0267521, 6), "0.0267521");
        assert_eq!(fmt_g(2.49834e-13, 6), "2.49834e-13");
        assert_eq!(fmt_g(1.57118e6, 6), "1.57118e+06");
        assert_eq!(fmt_g(29807844.0, 6), "2.98078e+07");
        assert_eq!(fmt_g(0.5, 6), "0.5");
        assert_eq!(fmt_g(100000.0, 6), "100000");
        assert_eq!(fmt_g(1000000.0, 6), "1e+06");
        assert_eq!(fmt_g(999999.5, 6), "1e+06");
        assert_eq!(fmt_g(0.0001, 6), "0.0001");
        assert_eq!(fmt_g(0.00001, 6), "1e-05");
        assert_eq!(fmt_g(-0.00539343, 6), "-0.00539343");
        assert_eq!(fmt_g(1.0, 6), "1");
        assert_eq!(fmt_g(0.0, 6), "0");
        assert_eq!(fmt_g(-0.0, 6), "-0");
        assert_eq!(fmt_g(f64::INFINITY, 6), "inf");
        assert_eq!(fmt_g(1e-320, 6), "9.99989e-321");
        assert_eq!(fmt_g(123456789.0, 17), "123456789");
        assert_eq!(fmt_g(0.1, 17), "0.10000000000000001");
    }
    /// `%g` by two exact formattings, the slow and obvious way.
    fn slow_g(x: f64, prec: usize) -> String {
        let p = prec.max(1);
        let e = format!("{:.*e}", p - 1, x);
        let epos = e.rfind('e').unwrap();
        let exp: i32 = e[epos + 1..].parse().unwrap();
        if exp < -4 || exp >= p as i32 {
            let mant = &e[..epos];
            let mant = if mant.contains('.') { mant.trim_end_matches('0').trim_end_matches('.') } else { mant };
            format!("{}e{}{:02}", mant, if exp < 0 { '-' } else { '+' }, exp.abs())
        } else {
            let f = format!("{:.*}", (p as i32 - 1 - exp) as usize, x);
            if f.contains('.') { f.trim_end_matches('0').trim_end_matches('.').to_string() } else { f }
        }
    }

    #[test]
    fn g_format_matches_slow_version() {
        let mut s = 0x243F6A8885A308D3u64;
        for k in 0..400000 {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            let x = match k % 4 {
                0 => f64::from_bits(s),
                1 => (s % 2000001) as f64 / 1000000.0 - 1.0,
                2 => ((s % 1000000) as f64 + 0.5) * 10f64.powi((s >> 40) as i32 % 12 - 6),
                _ => (s % 9999999) as f64 * 10f64.powi((s >> 40) as i32 % 40 - 20),
            };
            if !x.is_finite() || x == 0.0 {
                continue;
            }
            for prec in [6usize, 17] {
                assert_eq!(fmt_g(x, prec), slow_g(x, prec), "x = {:e}, prec {}", x, prec);
            }
        }
    }

    #[test]
    fn number_prefix() {
        for s in ["0.1", " 1e-3x", "-.5", "+5.", "inf", "NaN", "0x1p-3", "5abc"] {
            assert!(has_number_prefix(s), "{}", s);
        }
        for s in ["", "abc", ".", "-", "e5", "--maf", ".e1"] {
            assert!(!has_number_prefix(s), "{}", s);
        }
    }

    #[test]
    fn atof_prefix() {
        assert_eq!(atof("0.0365"), 0.0365);
        assert_eq!(atof("1e-5x"), 1e-5);
        assert_eq!(atof("NA"), 0.0);
        assert_eq!(atof("-.5"), -0.5);
        assert_eq!(atof("5."), 5.0);
        assert_eq!(atof("1e"), 1.0);
        assert_eq!(atof("1e+"), 1.0);
        assert_eq!(atof("0x10"), 16.0);
        assert_eq!(atof("0x1p-2"), 0.25);
        assert!(atof("nan").is_nan());
        assert_eq!(atof("inf"), f64::INFINITY);
        assert_eq!(atof("1e-400"), 0.0);
        assert_eq!(atof("1e400"), f64::INFINITY);
        assert_eq!(atof("  12abc"), 12.0);
        assert_eq!(atoi("12abc"), 12);
        assert_eq!(atoi("-7"), -7);
        assert_eq!(atoi("x"), 0);
    }
}
