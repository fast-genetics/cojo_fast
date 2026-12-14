//! A stopped batch and `--resume`: the combined files must equal a clean run's, row for row, and
//! the `.cma.tsv.gz` must be valid gzip. Also: a failed `--stock-files` write is an error.
//!
//! The batch stops in two ways: the test kills it (SIGKILL, SIGTERM) after a number of jobs, and a
//! test hook (`COJO_FAST_TEST_ABORT_AT=n`, optionally `COJO_FAST_TEST_TEAR=1`) makes it abort at the
//! n-th write of an output file, with half of that write done when tearing. The hook is how the
//! write loop is hit at every point, which a timed kill does only by chance.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

const N_JOBS: usize = 40;

fn scratch(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn data() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data")
}

fn job_list(dir: &Path, n: usize) -> PathBuf {
    let mut s = String::from("job_id\tma\n");
    for i in 0..n {
        s.push_str(&format!("test{}\t{}\n", i, data().join("kg_sort1.ma").display()));
    }
    let p = dir.join("jobs.in.tsv");
    std::fs::write(&p, s).unwrap();
    p
}

fn batch(jobs: &Path, prefix: &Path, extra: &[&str]) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_cojo_fast"));
    c.current_dir(data())
        .args(["batch", "--bfile", "kg_sort1", "--cojo-slct", "--exact", "--threads", "1", "--cma", "--ldr", "--jobs"])
        .arg(jobs)
        .arg("--out")
        .arg(prefix)
        .args(extra)
        .stdout(Stdio::null())
        .stderr(Stdio::piped());
    c
}

fn gunzip_all(path: &Path) -> Result<String, String> {
    let raw = std::fs::read(path).map_err(|e| e.to_string())?;
    let mut s = String::new();
    flate2::read::MultiGzDecoder::new(&raw[..]).read_to_string(&mut s).map_err(|e| format!("{}: {}", path.display(), e))?;
    Ok(s)
}

/// The four combined tables as text; `seconds` (column 7 of the jobs table) is dropped.
fn tables(prefix: &Path) -> Result<[String; 4], String> {
    let p = |e: &str| PathBuf::from(format!("{}.{}", prefix.display(), e));
    let jobs: String = std::fs::read_to_string(p("jobs.tsv"))
        .map_err(|e| e.to_string())?
        .lines()
        .map(|l| {
            let mut v: Vec<&str> = l.split('\t').collect();
            if v.len() > 6 {
                v.remove(6);
            }
            v.join("\t") + "\n"
        })
        .collect();
    Ok([jobs, std::fs::read_to_string(p("jma.tsv")).map_err(|e| e.to_string())?, gunzip_all(&p("cma.tsv.gz"))?, std::fs::read_to_string(p("ldr.tsv")).map_err(|e| e.to_string())?])
}

fn clean_run(dir: &Path, jobs: &Path) -> [String; 4] {
    let prefix = dir.join("clean");
    let out = batch(jobs, &prefix, &[]).output().unwrap();
    assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
    let t = tables(&prefix).unwrap();
    assert_eq!(t[0].lines().count(), N_JOBS + 1);
    t
}

fn assert_same(what: &str, got: &Result<[String; 4], String>, clean: &[String; 4]) {
    let got = match got {
        Ok(g) => g,
        Err(e) => panic!("{}: {}", what, e),
    };
    for (k, name) in ["jobs", "jma", "cma", "ldr"].iter().enumerate() {
        if got[k] != clean[k] {
            let (a, b): (Vec<&str>, Vec<&str>) = (got[k].lines().collect(), clean[k].lines().collect());
            panic!("{}: the {} table differs from a clean run ({} lines against {})", what, name, a.len(), b.len());
        }
    }
}

fn remove_outputs(prefix: &Path) {
    for e in ["jobs.tsv", "jma.tsv", "cma.tsv.gz", "ldr.tsv", "state"] {
        let _ = std::fs::remove_file(format!("{}.{}", prefix.display(), e));
    }
}

#[test]
fn an_uninterrupted_run_writes_valid_gzip_with_the_same_rows() {
    let dir = scratch("rec_clean");
    let jobs = job_list(&dir, N_JOBS);
    let clean = clean_run(&dir, &jobs);
    assert!(clean[2].lines().count() > N_JOBS * 100, "the conditional table should have many rows");
    // a resume of a finished run changes nothing
    let r = batch(&jobs, &dir.join("clean"), &["--resume"]).output().unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert_same("resume of a finished run", &tables(&dir.join("clean")), &clean);
}

#[test]
fn a_batch_aborted_at_every_write_resumes_to_a_clean_run() {
    let dir = scratch("rec_abort");
    let jobs = job_list(&dir, N_JOBS);
    let clean = clean_run(&dir, &jobs);
    let prefix = dir.join("stopped");
    let mut stopped = 0;
    for tear in [false, true] {
        for n in 1..=18 {
            remove_outputs(&prefix);
            let mut c = batch(&jobs, &prefix, &[]);
            c.env("COJO_FAST_TEST_ABORT_AT", n.to_string());
            if tear {
                c.env("COJO_FAST_TEST_TEAR", "1");
            }
            let out = c.output().unwrap();
            if !out.status.success() {
                stopped += 1;
            }
            let r = batch(&jobs, &prefix, &["--resume"]).output().unwrap();
            let what = format!("abort at write {} (tear {})", n, tear);
            assert!(r.status.success(), "{}: resume failed: {}", what, String::from_utf8_lossy(&r.stderr));
            assert_same(&what, &tables(&prefix), &clean);
        }
    }
    assert!(stopped >= 30, "the test hook should have stopped the batch in most runs, it did in {}", stopped);
}

#[test]
fn a_batch_killed_by_a_signal_resumes_to_a_clean_run() {
    let dir = scratch("rec_signal");
    let jobs = job_list(&dir, N_JOBS);
    let clean = clean_run(&dir, &jobs);
    let prefix = dir.join("stopped");
    let mut stopped = 0;
    for (sig, after) in [("KILL", 1usize), ("KILL", 16), ("KILL", 17), ("KILL", 32), ("TERM", 1), ("TERM", 16), ("TERM", 17), ("TERM", 32)] {
        remove_outputs(&prefix);
        let mut child = batch(&jobs, &prefix, &[]).spawn().unwrap();
        let until = Instant::now() + Duration::from_secs(60);
        loop {
            let rows = std::fs::read_to_string(format!("{}.jobs.tsv", prefix.display())).map(|s| s.lines().count().saturating_sub(1)).unwrap_or(0);
            if rows >= after || child.try_wait().unwrap().is_some() || Instant::now() > until {
                break;
            }
            std::thread::sleep(Duration::from_millis(1));
        }
        if child.try_wait().unwrap().is_none() {
            stopped += 1;
            let _ = Command::new("kill").arg(format!("-{}", sig)).arg(child.id().to_string()).status();
        }
        let _ = child.wait();
        let r = batch(&jobs, &prefix, &["--resume"]).output().unwrap();
        let what = format!("SIG{} after {} jobs", sig, after);
        assert!(r.status.success(), "{}: resume failed: {}", what, String::from_utf8_lossy(&r.stderr));
        assert_same(&what, &tables(&prefix), &clean);
    }
    assert!(stopped >= 1, "no run was stopped");
}

fn member(text: &str) -> Vec<u8> {
    use std::io::Write;
    let mut e = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(4));
    e.write_all(text.as_bytes()).unwrap();
    e.finish().unwrap()
}

#[test]
fn a_cut_or_padded_output_is_cut_back_on_resume() {
    // the files as a stop can leave them: a torn last line of the jobs table, a torn gzip member,
    // and rows (jma, ldr, cma) of jobs that the jobs table does not list yet
    let dir = scratch("rec_torn");
    let jobs = job_list(&dir, N_JOBS);
    let clean = clean_run(&dir, &jobs);
    let prefix = dir.join("cut");
    let jobs_lines: Vec<&str> = clean[0].lines().collect();
    let raw_jobs = std::fs::read_to_string(format!("{}.jobs.tsv", dir.join("clean").display())).unwrap();
    let raw_lines: Vec<&str> = raw_jobs.split_inclusive('\n').collect();
    let _ = jobs_lines;
    let cma_lines: Vec<&str> = clean[2].split_inclusive('\n').collect();
    let write = |e: &str, d: &[u8]| std::fs::write(format!("{}.{}", prefix.display(), e), d).unwrap();
    let in_first = |text: &str, k: usize| -> String {
        // header and the rows of the jobs test0..test{k-1}
        text.split_inclusive('\n').enumerate().filter(|(i, l)| *i == 0 || l.split('\t').next().map(|j| j[4..].parse::<usize>().unwrap() < k).unwrap_or(false)).map(|(_, l)| l).collect()
    };
    for keep in [0usize, 1, 16, 33, 39, 40] {
        for cut in [0usize, 5, 1000] {
            remove_outputs(&prefix);
            let mut jt: Vec<u8> = raw_lines[..=keep].concat().into_bytes();
            if keep < N_JOBS {
                let next = raw_lines[keep + 1];
                jt.extend_from_slice(&next.as_bytes()[..cut.min(next.len() - 1)]);
            }
            write("jobs.tsv", &jt);
            std::fs::write(format!("{}.state", prefix.display()), std::fs::read(format!("{}.state", dir.join("clean").display())).unwrap()).unwrap();
            // rows of every job in jma and ldr (the jobs table lists fewer)
            write("jma.tsv", clean[1].as_bytes());
            write("ldr.tsv", clean[3].as_bytes());
            // the conditional table: complete members up to `keep` jobs, then a member that is cut
            let mut cma = member(&in_first(&clean[2], keep));
            let rest: String = cma_lines.iter().skip(1).filter(|l| l.split('\t').next().map(|j| j[4..].parse::<usize>().unwrap() >= keep).unwrap_or(false)).copied().collect();
            let torn = member(&rest);
            cma.extend_from_slice(&torn[..torn.len() * (cut + 1) / 1002]);
            write("cma.tsv.gz", &cma);
            let r = batch(&jobs, &prefix, &["--resume"]).output().unwrap();
            let what = format!("{} rows kept, {} bytes of the next row", keep, cut);
            assert!(r.status.success(), "{}: resume failed: {}", what, String::from_utf8_lossy(&r.stderr));
            assert_same(&what, &tables(&prefix), &clean);
        }
    }
}

#[test]
fn a_batch_of_an_older_version_is_resumed_or_refused_with_a_message() {
    let dir = scratch("rec_old");
    let jobs = job_list(&dir, N_JOBS);
    let clean = clean_run(&dir, &jobs);
    let src = dir.join("clean");
    let prefix = dir.join("old");
    let copy = |e: &str, keep_rows: Option<usize>| {
        let mut d = std::fs::read(format!("{}.{}", src.display(), e)).unwrap();
        if let Some(k) = keep_rows {
            let lines: Vec<&[u8]> = d.split_inclusive(|b| *b == b'\n').collect();
            d = lines[..=k].concat();
        }
        std::fs::write(format!("{}.{}", prefix.display(), e), d).unwrap();
    };
    // 1. a finished batch of an older version (no state file): nothing to resume, nothing changes
    remove_outputs(&prefix);
    for e in ["jobs.tsv", "jma.tsv", "cma.tsv.gz", "ldr.tsv"] {
        copy(e, None);
    }
    let r = batch(&jobs, &prefix, &["--resume"]).output().unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert_same("finished old batch", &tables(&prefix), &clean);
    // 2. an unfinished batch of an older version: refused, with a message that says what to do, and its files are left as they are
    remove_outputs(&prefix);
    copy("jobs.tsv", Some(10));
    for e in ["jma.tsv", "cma.tsv.gz", "ldr.tsv"] {
        copy(e, None);
    }
    let before = std::fs::read(format!("{}.jobs.tsv", prefix.display())).unwrap();
    let r = batch(&jobs, &prefix, &["--resume"]).output().unwrap();
    assert_eq!(r.status.code(), Some(2));
    let msg = String::from_utf8_lossy(&r.stderr).to_string();
    assert!(msg.contains("older version") && msg.contains("without --resume"), "message: {}", msg);
    assert_eq!(std::fs::read(format!("{}.jobs.tsv", prefix.display())).unwrap(), before);
}

#[test]
fn a_failed_stock_file_write_marks_the_job_as_an_error() {
    let dir = scratch("stock_err");
    let jobs = job_list(&dir, 2);
    let stock = dir.join("stock");
    std::fs::create_dir_all(stock.join("test0.jma.cojo")).unwrap(); // a directory where the file should go: no one can write there, root included
    let prefix = dir.join("b");
    let out = batch(&jobs, &prefix, &["--stock-files", stock.to_str().unwrap()]).output().unwrap();
    assert_eq!(out.status.code(), Some(1), "stderr: {}", String::from_utf8_lossy(&out.stderr));
    let table = std::fs::read_to_string(format!("{}.jobs.tsv", prefix.display())).unwrap();
    let row0 = table.lines().find(|l| l.starts_with("test0\t")).unwrap();
    let row1 = table.lines().find(|l| l.starts_with("test1\t")).unwrap();
    let v: Vec<&str> = row0.split('\t').collect();
    assert_eq!(v[1], "error", "{}", row0);
    assert!(v[7].contains("test0.jma.cojo") && v[7].contains("cannot write"), "message: {}", v[7]);
    assert_eq!(row1.split('\t').nth(1), Some("ok"));
    assert!(stock.join("test1.jma.cojo").is_file());
}

#[test]
fn a_directory_that_cannot_be_written_stops_the_batch_before_it_starts() {
    let dir = scratch("stock_probe");
    let jobs = job_list(&dir, 1);
    let ro = dir.join("ro");
    std::fs::create_dir_all(&ro).unwrap();
    let mut perm = std::fs::metadata(&ro).unwrap().permissions();
    #[allow(clippy::permissions_set_readonly_false)]
    perm.set_readonly(true);
    std::fs::set_permissions(&ro, perm).unwrap();
    let probe = std::fs::File::create(ro.join("probe"));
    if probe.is_ok() {
        // running as a user the mode does not bind (root): the case cannot be made here
        let _ = std::fs::remove_file(ro.join("probe"));
        return;
    }
    for flag in ["--stock-files", "--write-ma"] {
        let out = batch(&jobs, &dir.join("b"), &[flag, ro.to_str().unwrap()]).output().unwrap();
        assert_eq!(out.status.code(), Some(2), "{}: {}", flag, String::from_utf8_lossy(&out.stderr));
        let msg = String::from_utf8_lossy(&out.stderr).to_string();
        assert!(msg.contains("cannot write to") && msg.contains("ro"), "{}: {}", flag, msg);
    }
}
