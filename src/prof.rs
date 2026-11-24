//! Where the time goes: cumulative wall time per phase, summed over threads. Printed at the
//! end of a run when the environment variable COJO_FAST_PROFILE is set.

use std::sync::atomic::{AtomicU64, Ordering};
use std::time::Instant;

pub const PHASES: [&str; 12] = [
    "load panel (samples, variants, index)",
    "read summary statistics from a table",
    "parse summary statistics",
    "read genotypes",
    "allele frequencies",
    "match alleles and frequencies",
    "genotype variances",
    "covariances with a selected SNP",
    "factorise and invert B",
    "conditional results, exact",
    "conditional results, ranking estimate",
    "format the output",
];

static NANOS: [AtomicU64; 12] = [const { AtomicU64::new(0) }; 12];
static COUNTS: [AtomicU64; 12] = [const { AtomicU64::new(0) }; 12];

pub struct Timer {
    phase: usize,
    start: Instant,
}

/// Time a phase until the returned value is dropped.
#[inline]
pub fn time(phase: usize) -> Timer {
    Timer { phase, start: Instant::now() }
}

impl Drop for Timer {
    fn drop(&mut self) {
        NANOS[self.phase].fetch_add(self.start.elapsed().as_nanos() as u64, Ordering::Relaxed);
        COUNTS[self.phase].fetch_add(1, Ordering::Relaxed);
    }
}

pub fn report() {
    if std::env::var("COJO_FAST_PROFILE").is_err() {
        return;
    }
    let total: u64 = NANOS.iter().map(|x| x.load(Ordering::Relaxed)).sum();
    eprintln!("time per phase (summed over threads):");
    for (i, name) in PHASES.iter().enumerate() {
        let ns = NANOS[i].load(Ordering::Relaxed);
        let n = COUNTS[i].load(Ordering::Relaxed);
        if n > 0 {
            eprintln!("  {:44} {:10.3} s  {:5.1} %  {:9} calls", name, ns as f64 / 1e9, 100.0 * ns as f64 / total.max(1) as f64, n);
        }
    }
}
