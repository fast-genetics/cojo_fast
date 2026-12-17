//! The bundled test cases: cojo_fast must write, byte for byte, what stock GCTA wrote.
//!
//! tests/expected/manifest.tsv lists each case with GCTA's exit status, its error message and
//! the MD5 of every output file (made by tests/make_golden.py with GCTA 1.95.4). The test
//! runs the cojo_fast binary on the data in tests/data and compares. GCTA is not needed.
//! The comparison with GCTA uses --gcta-compat, which turns off the three corrections
//! cojo_fast makes by default; the last tests check the corrections themselves.

use md5::{Digest, Md5};
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::process::Command;

const EXPECTED_CASES: usize = 145; // Update with tests/check_binary.py when adding cases.
const EXTS: [&str; 6] = ["jma.cojo", "ldr.cojo", "cma.cojo", "given.cojo", "badsnps", "freq.badsnps"];

fn md5_hex(data: &[u8]) -> String {
    let mut h = Md5::new();
    h.update(data);
    h.finalize().iter().map(|b| format!("{:02x}", b)).collect()
}

/// MD5 of the first ten columns of every line (the part of a .cma.cojo file that does not
/// depend on the conditional results).
fn head_md5(data: &[u8]) -> String {
    let text = String::from_utf8_lossy(data);
    let lines: Vec<String> = text.split('\n').map(|l| l.split('\t').take(10).collect::<Vec<_>>().join("\t")).collect();
    md5_hex(lines.join("\n").as_bytes())
}

struct Case {
    name: String,
    panel: String,
    ma: String,
    options: String,
    exit: i32,
    message: String,
    md5: Vec<String>,
    cma_head: String,
    cma_defined: bool,
}

fn cases() -> Vec<Case> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let text = std::fs::read_to_string(root.join("expected/manifest.tsv")).expect("tests/expected/manifest.tsv");
    let mut names = HashSet::new();
    let all: Vec<Case> = text.lines()
        .skip(1)
        .map(|l| {
            let v: Vec<&str> = l.split('\t').collect();
            assert!(!v[0].is_empty() && names.insert(v[0]), "empty or duplicate case name in manifest.tsv: {:?}", v[0]);
            Case {
                name: v[0].into(),
                panel: v[1].into(),
                ma: v[2].into(),
                options: v[3].into(),
                exit: v[4].parse().unwrap(),
                message: v[5].into(),
                md5: v[6..12].iter().map(|s| s.to_string()).collect(),
                cma_head: v[12].into(),
                cma_defined: v[13] == "1",
            }
        })
        .collect();
    assert_eq!(all.len(), EXPECTED_CASES, "wrong case count in manifest.tsv");
    all
}

fn scratch(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Run one case; returns the list of things that differ from GCTA.
fn run_case(c: &Case, out_dir: &Path, extra: &[&str]) -> Vec<String> {
    run_case_env(c, out_dir, extra, None)
}

fn run_case_env(c: &Case, out_dir: &Path, extra: &[&str], env: Option<(&str, &str)>) -> Vec<String> {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let prefix = out_dir.join(&c.name);
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_cojo_fast"));
    cmd.current_dir(&data)
        .arg("--bfile")
        .arg(&c.panel)
        .arg("--cojo-file")
        .arg(format!("{}.ma", c.ma))
        .arg("--out")
        .arg(&prefix)
        .args(c.options.split_whitespace())
        .arg("--gcta-compat")
        .args(extra);
    if let Some((k, v)) = env {
        cmd.env(k, v);
    }
    let out = cmd.output().expect("cannot run cojo_fast");
    let mut diff = Vec::new();
    let code = out.status.code().unwrap_or(-1);
    if code != c.exit {
        diff.push(format!("exit status {} (GCTA: {})", code, c.exit));
    }
    let text = format!("{}\n{}", String::from_utf8_lossy(&out.stdout), String::from_utf8_lossy(&out.stderr));
    let msg = text.lines().find(|l| l.starts_with("Error")).unwrap_or("-").to_string();
    if msg != c.message {
        diff.push(format!("message \"{}\" (GCTA: \"{}\")", msg, c.message));
    }
    for (k, e) in EXTS.iter().enumerate() {
        let path = PathBuf::from(format!("{}.{}", prefix.display(), e));
        let got = std::fs::read(&path).ok();
        let have = got.as_ref().map(|d| md5_hex(d)).unwrap_or_else(|| "-".into());
        if *e == "cma.cojo" && !c.cma_defined {
            let h = got.as_ref().map(|d| head_md5(d)).unwrap_or_else(|| "-".into());
            if h != c.cma_head {
                diff.push("first ten columns of .cma.cojo".to_string());
            }
        } else if have != c.md5[k] {
            diff.push(format!(".{}", e));
        }
    }
    diff
}

#[test]
fn every_case_matches_stock_gcta() {
    let dir = scratch("golden");
    let mut failed = Vec::new();
    let all = cases();
    for c in &all {
        let d = run_case(c, &dir, &[]);
        if !d.is_empty() {
            failed.push(format!("{} [{}]: {}", c.name, c.options, d.join(", ")));
        }
    }
    assert!(failed.is_empty(), "{} of {} cases differ from GCTA:\n{}", failed.len(), all.len(), failed.join("\n"));
}

#[test]
fn threads_do_not_change_the_result() {
    let dir = scratch("golden_threads");
    let mut failed = Vec::new();
    for c in cases().iter().filter(|c| !c.options.contains("--thread-num")).step_by(4) {
        let d = run_case(c, &dir, &["--thread-num", "3"]);
        if !d.is_empty() {
            failed.push(format!("{}: {}", c.name, d.join(", ")));
        }
    }
    assert!(failed.is_empty(), "with 3 threads:\n{}", failed.join("\n"));
}

#[test]
fn exhaustive_search_gives_the_same_result() {
    // By default the selection computes GCTA's exact conditional result only for the SNPs
    // that can be the next one. COJO_FAST_EXHAUSTIVE computes all of them in every round,
    // in GCTA's own order of work. Both must give GCTA's files.
    let dir = scratch("golden_exhaustive");
    let mut failed = Vec::new();
    for c in cases().iter().filter(|c| c.options.contains("--cojo-slct") || c.options.contains("--cojo-top") || c.options.contains("--cojo-forward")).step_by(2) {
        let d = run_case_env(c, &dir, &[], Some(("COJO_FAST_EXHAUSTIVE", "1")));
        if !d.is_empty() {
            failed.push(format!("{}: {}", c.name, d.join(", ")));
        }
    }
    assert!(failed.is_empty(), "exhaustive search:\n{}", failed.join("\n"));
}

#[test]
fn portable_code_path_gives_the_same_result() {
    // without AVX2 (as on an old x86-64 CPU)
    let dir = scratch("golden_portable");
    let mut failed = Vec::new();
    for c in cases().iter().skip(1).step_by(3) {
        let d = run_case_env(c, &dir, &[], Some(("COJO_FAST_PORTABLE", "1")));
        if !d.is_empty() {
            failed.push(format!("{}: {}", c.name, d.join(", ")));
        }
    }
    assert!(failed.is_empty(), "portable code path:\n{}", failed.join("\n"));
}

#[test]
fn batch_mode_gives_the_same_files() {
    // every case as one job of a single batch call, the stock-format files written per job
    let dir = scratch("golden_batch");
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let all = cases();
    let mut jobs = String::from("job_id\tbfile\tma\toptions\n");
    for c in &all {
        // --thread-num is an option of the whole batch, not of a job
        let opts = c.options.replace("--thread-num 2", "");
        jobs.push_str(&format!("{}\t{}\t{}.ma\t{}\n", c.name, c.panel, c.ma, opts));
    }
    let jobs_path = dir.join("jobs.in.tsv");
    std::fs::write(&jobs_path, jobs).unwrap();
    let files = dir.join("files");
    let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
        .current_dir(&data)
        .args(["batch", "--jobs"])
        .arg(&jobs_path)
        .arg("--out")
        .arg(dir.join("batch"))
        .arg("--stock-files")
        .arg(&files)
        .args(["--threads", "2", "--digest", "--cma", "--gcta-compat"])
        .output()
        .expect("cannot run cojo_fast batch");
    let expected_exit = i32::from(all.iter().any(|c| c.exit != 0));
    assert_eq!(out.status.code(), Some(expected_exit), "wrong batch exit: {}", String::from_utf8_lossy(&out.stderr));
    let table = std::fs::read_to_string(dir.join("batch.jobs.tsv")).unwrap();
    let mut failed = Vec::new();
    for c in &all {
        let row = table.lines().find(|l| l.split('\t').next() == Some(c.name.as_str())).unwrap_or_else(|| panic!("job {} is missing", c.name));
        let v: Vec<&str> = row.split('\t').collect();
        let expected_status = if c.exit == 0 { "ok" } else { "error" };
        if v[1] != expected_status {
            failed.push(format!("{}: status {}", c.name, v[1]));
        }
        if v[7] != c.message {
            failed.push(format!("{}: message {}", c.name, v[7]));
        }
        for (k, e) in EXTS.iter().enumerate() {
            let got = std::fs::read(files.join(format!("{}.{}", c.name, e))).ok();
            let have = got.as_ref().map(|d| md5_hex(d)).unwrap_or_else(|| "-".into());
            if *e == "cma.cojo" && !c.cma_defined {
                if got.as_ref().map(|d| head_md5(d)).unwrap_or_else(|| "-".into()) != c.cma_head {
                    failed.push(format!("{}: first ten columns of .cma.cojo", c.name));
                }
            } else if have != c.md5[k] {
                failed.push(format!("{}: .{}", c.name, e));
            }
        }
    }
    assert!(failed.is_empty(), "batch mode differs from GCTA:\n{}", failed.join("\n"));
}

#[test]
fn batch_from_a_table_equals_a_run_on_the_ma_file_it_writes() {
    // windows of a tabix-indexed table: the batch mode builds the COJO input itself; a single
    // run on that input (which is what GCTA would be given) must write the same files
    let dir = scratch("golden_table");
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let jobs = [
        ("t1", "1", "1", "10000000", "--cojo-slct"),
        ("t2", "1", "3000000", "3600000", "--cojo-slct --cojo-p 1e-6"),
        ("t3", "2", "1", "100000000", "--cojo-slct --cojo-wind 500"),
        ("t4", "1", "1400000", "2000000", "--cojo-top-SNPs 2"),
        ("t5", "1", "1", "1000050", "--cojo-slct"),
    ];
    let mut list = String::from("job_id\tchr\tstart\tend\toptions\n");
    for j in &jobs {
        list.push_str(&format!("{}\t{}\t{}\t{}\t{}\n", j.0, j.1, j.2, j.3, j.4));
    }
    let jobs_path = dir.join("jobs.in.tsv");
    std::fs::write(&jobs_path, list).unwrap();
    let (ma_dir, files) = (dir.join("ma"), dir.join("files"));
    let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
        .current_dir(&data)
        .args(["batch", "--bfile", "panel", "--sumstats", "gwas_table.tsv.gz", "--jobs"])
        .arg(&jobs_path)
        .arg("--out")
        .arg(dir.join("batch"))
        .arg("--write-ma")
        .arg(&ma_dir)
        .arg("--stock-files")
        .arg(&files)
        .output()
        .expect("cannot run cojo_fast batch");
    assert!(out.status.code().is_some(), "{}", String::from_utf8_lossy(&out.stderr));
    let table = std::fs::read_to_string(dir.join("batch.jobs.tsv")).unwrap();
    assert_eq!(table.lines().count(), jobs.len() + 1);
    let mut n_files = 0;
    for j in &jobs {
        let single = dir.join(format!("single_{}", j.0));
        let _ = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
            .current_dir(&data)
            .args(["--bfile", "panel", "--cojo-file"])
            .arg(ma_dir.join(format!("{}.ma", j.0)))
            .arg("--out")
            .arg(&single)
            .args(j.4.split_whitespace())
            .output()
            .unwrap();
        for e in EXTS {
            let a = std::fs::read(files.join(format!("{}.{}", j.0, e))).ok();
            let b = std::fs::read(format!("{}.{}", single.display(), e)).ok();
            assert_eq!(a.is_some(), b.is_some(), "job {}: .{} written by one mode only", j.0, e);
            assert!(a == b, "job {}: .{} differs between batch and single run", j.0, e);
            n_files += a.is_some() as usize;
        }
    }
    assert!(n_files >= 8, "too few output files were compared ({})", n_files);
    // the first window holds all of chromosome 1: its signals are those of the whole data set
    let jma = std::fs::read_to_string(files.join("t1.jma.cojo")).unwrap();
    for snp in ["rs100150", "rs100190", "rs100700", "rs101100"] {
        assert!(jma.contains(snp), "{} is not among the signals of chromosome 1", snp);
    }
}

#[test]
fn a_truncated_table_is_an_error_not_a_shorter_window() {
    // the table cut at the boundary of two compressed blocks: every block that is left is
    // whole, so only bgzip's missing end-of-file block tells. A window that reaches the cut
    // must end with an error; version 2.0.0 gave the rows that were left.
    let dir = scratch("golden_truncated");
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let whole = std::fs::read(data.join("gwas_table.tsv.gz")).unwrap();
    let mut blocks = Vec::new();
    let mut o = 0usize;
    while o < whole.len() {
        blocks.push(o);
        o += u16::from_le_bytes([whole[o + 16], whole[o + 17]]) as usize + 1;
    }
    assert!(blocks.len() >= 3, "the bundled table has too few blocks for this test");
    let cut = blocks[blocks.len() / 2];
    std::fs::write(dir.join("cut.tsv.gz"), &whole[..cut]).unwrap();
    std::fs::copy(data.join("gwas_table.tsv.gz.tbi"), dir.join("cut.tsv.gz.tbi")).unwrap();
    let jobs_path = dir.join("jobs.in.tsv");
    std::fs::write(&jobs_path, "job_id\tchr\tstart\tend\nall\t1\t1\t900000000\n").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
        .current_dir(&data)
        .args(["batch", "--bfile", "panel", "--cojo-slct", "--sumstats"])
        .arg(dir.join("cut.tsv.gz"))
        .arg("--jobs")
        .arg(&jobs_path)
        .arg("--out")
        .arg(dir.join("batch"))
        .output()
        .expect("cannot run cojo_fast batch");
    assert_eq!(out.status.code(), Some(1), "{}", String::from_utf8_lossy(&out.stderr));
    let table = std::fs::read_to_string(dir.join("batch.jobs.tsv")).unwrap();
    let row = table.lines().nth(1).unwrap();
    assert!(row.contains("\terror\t") && row.contains("truncated"), "{}", row);
}

#[test]
fn the_stored_p_value_decides_nothing() {
    // p is recomputed from b and se: whatever the p column holds (the p-values, 0 for all of
    // them as a table writes what a double cannot hold, 1e-400, a word, another column of the
    // table), every output file is the same. Both modes.
    let dir = scratch("golden_p_column");
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let ma = std::fs::read_to_string(data.join("gwas.ma")).unwrap();
    let with_p = |f: &dyn Fn(usize) -> &'static str| -> String {
        let mut out = String::new();
        for (i, line) in ma.lines().enumerate() {
            let mut v: Vec<&str> = line.split('\t').collect();
            assert_eq!(v.len(), 8);
            if i > 0 {
                v[6] = f(i);
            }
            out.push_str(&v.join("\t"));
            out.push('\n');
        }
        out
    };
    std::fs::write(dir.join("zero.ma"), with_p(&|_| "0")).unwrap();
    std::fs::write(dir.join("mixed.ma"), with_p(&|i| ["0", "1e-400", "x", "1", "0.0"][i % 5])).unwrap();
    let exts = ["jma.cojo", "ldr.cojo", "cma.cojo"];
    for mode in [&[][..], &["--exact"][..]] {
        for (name, file) in [("as_stored", data.join("gwas.ma")), ("zero", dir.join("zero.ma")), ("mixed", dir.join("mixed.ma"))] {
            let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
                .current_dir(&data)
                .args(["--bfile", "panel", "--cojo-slct", "--cojo-file"])
                .arg(&file)
                .arg("--out")
                .arg(dir.join(name))
                .args(mode)
                .output()
                .unwrap();
            assert_eq!(out.status.code(), Some(0), "{}", String::from_utf8_lossy(&out.stderr));
        }
        assert!(std::fs::read(dir.join("as_stored.jma.cojo")).unwrap().len() > 100);
        for other in ["zero", "mixed"] {
            let d = same_files(&dir, "as_stored", other, &exts);
            assert!(d.is_empty(), "p column {} {:?}: differs in {:?}", other, mode, d);
        }
    }
    // the table mode: --p-col names the column that is copied into the COJO input, no more
    let jobs_path = dir.join("jobs.in.tsv");
    std::fs::write(&jobs_path, "job_id\tchr\tstart\tend\toptions\nt1\t1\t1\t10000000\t--cojo-slct\nt3\t2\t1\t100000000\t--cojo-slct --cojo-wind 500\n").unwrap();
    for col in ["p_value", "beta", "n"] {
        let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
            .current_dir(&data)
            .args(["batch", "--bfile", "panel", "--sumstats", "gwas_table.tsv.gz", "--ldr", "--p-col", col, "--jobs"])
            .arg(&jobs_path)
            .arg("--out")
            .arg(dir.join(format!("batch_{}", col)))
            .arg("--stock-files")
            .arg(dir.join(format!("files_{}", col)))
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0), "{}", String::from_utf8_lossy(&out.stderr));
    }
    assert!(std::fs::read(dir.join("batch_p_value.jma.tsv")).unwrap().len() > 100);
    for col in ["beta", "n"] {
        for e in ["jma.tsv", "ldr.tsv"] {
            assert!(std::fs::read(dir.join(format!("batch_p_value.{}", e))).unwrap() == std::fs::read(dir.join(format!("batch_{}.{}", col, e))).unwrap(), "--p-col {}: .{} differs", col, e);
        }
        for job in ["t1", "t3"] {
            for e in exts {
                let f = |c: &str| std::fs::read(dir.join(format!("files_{}/{}.{}", c, job, e))).unwrap();
                assert!(f("p_value") == f(col), "--p-col {}: {}.{} differs", col, job, e);
            }
        }
    }
}

#[test]
fn options_that_are_not_ported_stop_with_a_message() {
    for opt in ["--cojo-sblup", "--cojo-backward", "--mbfile", "--reml", "--no-such-option"] {
        let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
            .args(["--bfile", "x", "--cojo-file", "tests/data/gwas.ma", "--cojo-slct", opt, "1"])
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(2), "{} must stop the program", opt);
        assert!(String::from_utf8_lossy(&out.stderr).contains("not available in cojo_fast"), "{}", opt);
    }
}

#[test]
fn a_lead_snp_without_variance_is_reported() {
    // GCTA's result is undefined when the strongest SNP has one genotype in the whole panel
    // (docs/GCTA_NOTES.md); cojo_fast stops and says so
    let dir = scratch("golden_mono");
    let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
        .current_dir(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data"))
        .args(["--bfile", "panel_monolead", "--cojo-file", "gwas.ma", "--cojo-slct", "--diff-freq", "1", "--out"])
        .arg(dir.join("mono"))
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stdout).contains("has no variance in the reference panel"));
}

/// A given list in which the SNP without variance comes first in the order of elimination:
/// GCTA's result depends on memory it never wrote (docs/GCTA_NOTES.md, point 10).
#[test]
fn a_given_snp_without_variance_is_reported() {
    let dir = scratch("zero_variance_given");
    let list = dir.join("two_without_variance.txt");
    std::fs::write(&list, "rs100730\nrs100755\n").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
        .current_dir(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data"))
        .args(["--bfile", "panel_mono", "--cojo-file", "gwas.ma", "--diff-freq", "1", "--cojo-cond"])
        .arg(&list)
        .arg("--out")
        .arg(dir.join("run"))
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stdout).contains("has no variance in the reference panel"));
}

/// GCTA ends with an uncaught exception (signal 6) on a --max-maf value that is not a number.
#[test]
fn max_maf_that_is_not_a_number_is_reported() {
    let dir = scratch("max_maf_text");
    let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
        .current_dir(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data"))
        .args(["--bfile", "panel", "--cojo-file", "gwas.ma", "--cojo-slct", "--max-maf", "x", "--out"])
        .arg(dir.join("run"))
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("invalid value for --max-maf"));
}

#[test]
fn selftest_passes() {
    let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast")).arg("selftest").output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stdout));
}

/// Run cojo_fast on a bundled case into `dir/name`, with extra options and an optional
/// environment variable; returns the log.
fn run_plain(c: &Case, dir: &Path, name: &str, extra: &[&str], env: Option<(&str, &str)>) -> String {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let prefix = dir.join(name);
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_cojo_fast"));
    cmd.current_dir(&data)
        .arg("--bfile")
        .arg(&c.panel)
        .arg("--cojo-file")
        .arg(format!("{}.ma", c.ma))
        .arg("--out")
        .arg(&prefix)
        .args(c.options.split_whitespace())
        .args(extra)
        .arg("--quiet");
    if let Some((k, v)) = env {
        cmd.env(k, v);
    }
    cmd.output().expect("cannot run cojo_fast");
    std::fs::read_to_string(format!("{}.log", prefix.display())).unwrap_or_default()
}

fn same_files(dir: &Path, a: &str, b: &str, exts: &[&str]) -> Vec<String> {
    exts.iter()
        .filter(|e| std::fs::read(dir.join(format!("{}.{}", a, e))).ok() != std::fs::read(dir.join(format!("{}.{}", b, e))).ok())
        .map(|e| e.to_string())
        .collect()
}

#[test]
fn by_default_the_cma_rows_are_aligned_and_nothing_else_changes() {
    // Without --gcta-compat every file is GCTA's except the .cma.cojo rows GCTA shifts, which
    // are the ones --cojo-fix-cma writes; the case with underflowing p-values and the rows
    // with a missing p-value (kept on both sides here) are checked below.
    let dir = scratch("default_mode");
    let mut failed = Vec::new();
    let mut aligned = 0;
    for c in cases().iter().filter(|c| c.name != "ma_huge_z") {
        let log = run_plain(c, &dir, &format!("{}.default", c.name), &[], None);
        run_plain(c, &dir, &format!("{}.fixed", c.name), &["--gcta-compat", "--cojo-fix-cma", "--missing-p", "keep"], None);
        let d = same_files(&dir, &format!("{}.default", c.name), &format!("{}.fixed", c.name), &EXTS);
        if !d.is_empty() {
            failed.push(format!("{}: {}", c.name, d.join(", ")));
        }
        if log.contains("aligned with their SNPs") {
            aligned += 1;
        }
    }
    assert!(failed.is_empty(), "default mode differs from --gcta-compat --cojo-fix-cma --missing-p keep:\n{}", failed.join("\n"));
    assert!(aligned >= 5, "only {} cases with aligned .cma.cojo rows", aligned);
}

#[test]
fn tied_zero_p_values_go_to_the_largest_chi_square() {
    // ma_huge_z: conditional p-values underflow to 0 for many SNPs at once. GCTA takes the
    // first in panel order (--gcta-compat, compared with GCTA above); by default cojo_fast
    // takes the largest chi-square, with the same result from the full search.
    let dir = scratch("zero_ties");
    let all = cases();
    let c = all.iter().find(|c| c.name == "ma_huge_z").expect("case ma_huge_z");
    let log = run_plain(c, &dir, "default", &[], None);
    run_plain(c, &dir, "exhaustive", &[], Some(("COJO_FAST_EXHAUSTIVE", "1")));
    let log_compat = run_plain(c, &dir, "compat", &["--gcta-compat"], None);
    assert!(log.contains("the one with the largest conditional chi-square was taken"), "no note in the log:\n{}", log);
    assert!(log_compat.contains("the first of them in panel order was taken"), "no note in the --gcta-compat log");
    let d = same_files(&dir, "default", "exhaustive", &EXTS);
    assert!(d.is_empty(), "the full search differs: {}", d.join(", "));
    let d = same_files(&dir, "default", "compat", &["jma.cojo"]);
    assert!(!d.is_empty(), "the selection is GCTA's although the choice among zeros differs");
}

#[test]
fn each_correction_has_its_own_switch() {
    // --exact is --gcta-compat; --cma-rows, --zero-p-ties and --missing-p set one correction
    // each and win over --exact, so every mix of the three can be asked for by name.
    let dir = scratch("switches");
    let all = cases();
    let huge = all.iter().find(|c| c.name == "ma_huge_z").expect("case ma_huge_z");
    let mut failed = Vec::new();
    let mut check = |c: &Case, a: (&str, &[&str]), b: (&str, &[&str])| {
        run_plain(c, &dir, &format!("{}.{}", c.name, a.0), a.1, None);
        run_plain(c, &dir, &format!("{}.{}", c.name, b.0), b.1, None);
        let d = same_files(&dir, &format!("{}.{}", c.name, a.0), &format!("{}.{}", c.name, b.0), &EXTS);
        if !d.is_empty() {
            failed.push(format!("{}: {:?} against {:?}: {}", c.name, a.1, b.1, d.join(", ")));
        }
    };
    let na = all.iter().find(|c| c.name == "ma_na_mix").expect("case ma_na_mix");
    for c in all.iter().take(40).chain([huge, na]) {
        check(c, ("exact", &["--exact"]), ("compat", &["--gcta-compat"]));
        check(c, ("exact2", &["--exact"]), ("named", &["--zero-p-ties", "first", "--cma-rows", "shifted", "--missing-p", "skip"]));
        check(c, ("default", &[]), ("named_default", &["--zero-p-ties", "chisq", "--cma-rows", "aligned", "--missing-p", "keep"]));
        check(c, ("exact_cma", &["--exact", "--cma-rows", "aligned"]), ("old_cma", &["--gcta-compat", "--cojo-fix-cma"]));
        check(c, ("exact_ties", &["--exact", "--zero-p-ties", "chisq"]), ("ties_only", &["--cma-rows", "shifted", "--missing-p", "skip"]));
        check(c, ("exact_p", &["--exact", "--missing-p", "keep"]), ("p_only", &["--zero-p-ties", "first", "--cma-rows", "shifted"]));
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
    // the two switches are independent: with ties by chi-square the selection of ma_huge_z is
    // the default's, whatever the .cma.cojo rows
    let d = same_files(&dir, "ma_huge_z.exact_ties", "ma_huge_z.default", &["jma.cojo"]);
    assert!(d.is_empty(), "--exact --zero-p-ties chisq does not select as the default does");
    let d = same_files(&dir, "ma_huge_z.exact_cma", "ma_huge_z.exact", &["jma.cojo"]);
    assert!(d.is_empty(), "--cma-rows changed the selection");
}

#[test]
fn a_row_with_a_missing_p_value_is_kept() {
    // ma_na_mix has rows whose p is NA or `.` with b, se and N given. GCTA skips them (--exact,
    // compared with GCTA above). By default they are kept, and the result is, file for file,
    // what the exact mode gives when these p fields hold a number instead: the independent
    // route, since the p column is not used.
    let dir = scratch("missing_p");
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data");
    let ma = std::fs::read_to_string(data.join("gwas_na_mix.ma")).unwrap();
    let na = |s: &str| s == "NA" || s == ".";
    let (mut filled, mut n_filled) = (String::new(), 0);
    for (i, line) in ma.lines().enumerate() {
        let mut v: Vec<&str> = line.split('\t').collect();
        if i > 0 && v.len() == 8 && na(v[6]) && !na(v[4]) && !na(v[5]) && !na(v[7]) {
            v[6] = "0.5";
            n_filled += 1;
        }
        filled.push_str(&v.join("\t"));
        filled.push('\n');
    }
    assert!(n_filled >= 5, "only {} rows with a missing p-value alone", n_filled);
    std::fs::write(dir.join("filled.ma"), filled).unwrap();
    let run = |name: &str, file: &Path, extra: &[&str]| -> String {
        let prefix = dir.join(name);
        let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast"))
            .current_dir(&data)
            .args(["--bfile", "panel", "--cojo-slct", "--cojo-p", "1e-6", "--quiet", "--cojo-file"])
            .arg(file)
            .arg("--out")
            .arg(&prefix)
            .args(extra)
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(0));
        std::fs::read_to_string(format!("{}.log", prefix.display())).unwrap()
    };
    let exts = ["jma.cojo", "ldr.cojo", "cma.cojo", "badsnps", "freq.badsnps"];
    let log = run("default", &data.join("gwas_na_mix.ma"), &[]);
    let log_exact = run("exact", &data.join("gwas_na_mix.ma"), &["--exact"]);
    let log_filled = run("filled", &dir.join("filled.ma"), &["--exact", "--cma-rows", "aligned"]);
    assert!(log.contains(&format!("Note: {} row(s) whose p-value is NA or . were kept", n_filled)), "no note in the log:\n{}", log);
    assert!(log_exact.contains(&format!("Note: {} row(s) were skipped because their p-value is NA or .", n_filled)), "no note in the --exact log");
    assert!(!log_filled.contains("p-value is NA"), "a note without a missing p-value");
    let d = same_files(&dir, "default", "filled", &exts);
    assert!(d.is_empty(), "keeping the rows is not the run with their p filled in: {}", d.join(", "));
    let d = same_files(&dir, "default", "exact", &["cma.cojo"]);
    assert!(!d.is_empty(), "the rows GCTA skips are not in the conditional results");
    // the kept rows are in the default's .cma.cojo and not in GCTA's
    let rows = |name: &str| std::fs::read_to_string(dir.join(format!("{}.cma.cojo", name))).unwrap().lines().count();
    assert!(rows("default") > rows("exact"), "{} rows by default, {} with --exact", rows("default"), rows("exact"));
    // the batch table names the correction
    let jobs = dir.join("jobs.in.tsv");
    std::fs::write(&jobs, "job_id\tma\toptions\nj1\tgwas_na_mix.ma\t--cojo-slct --cojo-p 1e-6\n").unwrap();
    for (name, extra, tag) in [("batch", &[][..], true), ("batch_exact", &["--exact"][..], false), ("batch_skip", &["--missing-p", "skip"][..], false)] {
        let out = Command::new(env!("CARGO_BIN_EXE_cojo_fast")).current_dir(&data).args(["batch", "--bfile", "panel", "--jobs"]).arg(&jobs).arg("--out").arg(dir.join(name)).args(extra).output().unwrap();
        assert_eq!(out.status.code(), Some(0), "{}", String::from_utf8_lossy(&out.stderr));
        let table = std::fs::read_to_string(dir.join(format!("{}.jobs.tsv", name))).unwrap();
        assert_eq!(table.contains("missing_p_kept"), tag, "{}:\n{}", name, table);
    }
}
