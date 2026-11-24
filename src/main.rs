//! cojo_fast: GCTA-COJO with GCTA's numbers, faster.

mod batch;
mod cli;
mod cojo;
mod fmtg;
mod kernels;
mod panel;
mod prof;
mod run;
mod sparse;
mod stat;
mod tabix;

use std::time::Instant;

fn version_banner() -> String {
    format!(
        "cojo_fast {} (the COJO module of GCTA 1.95.4, two errors corrected unless --gcta-compat; code path: {})",
        env!("CARGO_PKG_VERSION"),
        kernels::code_path()
    )
}

fn main() {
    // COJO_FAST_PORTABLE: do not use the AVX2 code path (the results are the same; for testing)
    if std::env::var("COJO_FAST_PORTABLE").is_ok() {
        kernels::force_scalar(true);
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || args[0] == "--help" || args[0] == "-h" || args[0] == "help" {
        print!("{}", cli::HELP);
        std::process::exit(if args.is_empty() { 2 } else { 0 });
    }
    if args[0] == "--version" || args[0] == "-V" || args[0] == "version" {
        println!("{}", version_banner());
        return;
    }
    if args[0] == "selftest" {
        std::process::exit(selftest());
    }
    if args[0] == "batch" {
        std::process::exit(batch::main(&args[1..]));
    }
    std::process::exit(single(&args));
}

/// The stock-compatible run. Returns the exit status.
fn single(args: &[String]) -> i32 {
    let start = Instant::now();
    let parsed = match cli::parse(args) {
        Ok(p) => p,
        Err(e) => {
            // as GCTA prints it (some of its messages start on a new line)
            eprintln!("Error: {}", e.trim_end());
            // range errors are GCTA's own (exit 1); everything else is a cojo_fast matter
            return if e.contains("is not available in cojo_fast") || e.contains("unexpected argument") || e.contains("needs a value") || e.contains("uncaught exception") {
                2
            } else {
                1
            };
        }
    };
    let o = parsed.opts;
    let _ = rayon::ThreadPoolBuilder::new().num_threads(parsed.threads).build_global();
    let mut log = run::Log { lines: Vec::new(), quiet: o.quiet };
    log.say(version_banner());
    log.say("Options:");
    for l in &parsed.echo {
        log.say(l.clone());
    }
    log.say("");
    let res = run::run_single(&o, &mut log);
    let status = match res {
        Ok(out) => {
            if std::env::var("COJO_ORACLE_TRACE").is_ok() {
                for (w, n, p) in &out.trace {
                    if w != "FIRST" {
                        eprintln!("{}\t{}\t{}", w, n, fmtg::fmt_g(*p, 17));
                    }
                }
            }
            0
        }
        Err(e) => {
            log.say(format!("Error: {}", e));
            log.say("An error occurs, please check the options or data");
            if e.contains("undefined") {
                2
            } else {
                1
            }
        }
    };
    prof::report();
    log.say(format!("\nComputational time: {:.2} sec.", start.elapsed().as_secs_f64()));
    let _ = run::write_file(&format!("{}.log", o.out), (log.lines.join("\n") + "\n").as_bytes());
    status
}

/// Check the arithmetic kernels of this build on this machine against the portable code.
fn selftest() -> i32 {
    let mut s = 0x9E3779B97F4A7C15u64;
    let mut rnd = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        s
    };
    let mut bad = 0;
    let mut n_checks = 0;
    for n in [5usize, 8, 9, 10, 11, 100, 503, 633, 2504, 3202, 11863] {
        let bytes = n.div_ceil(4);
        for _ in 0..50 {
            let mut a: Vec<u8> = (0..bytes).map(|_| rnd() as u8).collect();
            let mut b: Vec<u8> = (0..bytes).map(|_| rnd() as u8).collect();
            if n % 4 != 0 {
                let m = (1u8 << (2 * (n % 4))) - 1;
                a[bytes - 1] &= m;
                b[bytes - 1] &= m;
            }
            let mu_a = (rnd() % 20000) as f64 / 10000.0;
            let mu_b = (rnd() % 20000) as f64 / 9973.0;
            let la = [2.0 - mu_a, 0.0, 1.0 - mu_a, 0.0 - mu_a];
            let lb = [0.0 - mu_b, 0.0, 1.0 - mu_b, 2.0 - mu_b];
            kernels::force_scalar(true);
            let d0 = kernels::dot_codes(&a, &la, &b, &lb, n);
            let q0 = kernels::sqnorm_codes(&a, &la, n);
            kernels::force_scalar(false);
            let d1 = kernels::dot_codes(&a, &la, &b, &lb, n);
            let q1 = kernels::sqnorm_codes(&a, &la, n);
            n_checks += 2;
            if d0.to_bits() != d1.to_bits() || q0.to_bits() != q1.to_bits() {
                bad += 1;
            }
        }
    }
    // p-values: a few fixed points of the chi-square tail
    let p = stat::pchisq1(29.716785);
    if !((p / 5e-8 - 1.0).abs() < 1e-4) || stat::pchisq1(1500.0) != 0.0 || stat::pchisq1(0.0) != 1.0 {
        bad += 1;
    }
    println!("{}", version_banner());
    if bad == 0 {
        println!("selftest passed: {} kernel results identical between the portable and the {} code path.", n_checks, kernels::code_path());
        0
    } else {
        println!("selftest FAILED: {} of {} checks differ.", bad, n_checks);
        1
    }
}
