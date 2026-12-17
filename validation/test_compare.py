"""Regression tests for the public validation commands. Run with python3 validation/test_compare.py."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
HEADER = ("job_id\tstatus\texit\tmessage\tseconds\tma_md5\tjma_cojo_md5\tldr_cojo_md5\t"
          "cma_cojo_md5\tgiven_cojo_md5\tbadsnps_md5\tfreq_badsnps_md5\tcma_head_md5\n")
ROW = "x\tok\t0\t-\t0.2\tinput\tjoint\tld\tconditional\t-\t-\t-\thead\n"
JOBS = "job_id\topts\nx\t--cojo-top-SNPs 3\n"


class Comparisons(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.jobs = self.root / "jobs.tsv"
        self.jobs.write_text(JOBS)
        self.a, self.b = (self.root / (label + ".0000.tsv") for label in ("a", "b"))
        self.a.write_text(HEADER + ROW)
        self.b.write_text(HEADER + ROW)

    def check_command(self, success, *command):
        result = subprocess.run(command, capture_output=True, text=True, env=dict(os.environ, PARTS="compare"))
        self.assertEqual(result.returncode == 0, success, result.stdout + result.stderr)
        return result.stdout

    def compare(self, success, *extra):
        return self.check_command(success, sys.executable, HERE / "compare.py", "--jobs", self.jobs,
                                  "--a", str(self.root) + ":a", *extra)

    def test_missing_results_and_unfinished_jobs(self):
        for row in ("", ROW.replace("ok", "timeout"), ROW.replace("ok", "prep_failed"), ROW * 2):
            with self.subTest(row=row):
                self.b.write_text(HEADER + row)
                self.compare(False, "--b", str(self.root) + ":b")
        self.b.write_text(HEADER + ROW)
        self.jobs.write_text("job_id\topts\n")
        self.compare(False, "--b", str(self.root) + ":b")

    def test_nonzero_exit_and_conditional_exception(self):
        args = ("--b", str(self.root) + ":b")
        self.b.write_text(HEADER + ROW.replace("conditional", "other"))
        self.assertIn("cma_undefined", self.compare(True, *args))
        self.b.write_text(HEADER + ROW.replace("conditional", "other").replace("head", "changed"))
        self.compare(False, *args)
        error = ROW.replace("ok\t0", "error\t1")
        self.a.write_text(HEADER + error)
        self.b.write_text(HEADER + error)
        self.compare(True, *args)
        self.b.write_text(HEADER + error.replace("error\t1", "error\t2"))
        self.assertIn("exit", self.compare(False, *args))

    def test_zero_variance_requires_review(self):
        args = ("--b", str(self.root) + ":b")
        error = ROW.replace("ok\t0\t-", "error\t2\tError: SNP has no variance in the reference panel")
        self.b.write_text(HEADER + error)
        self.assertIn("zero_variance", self.compare(False, *args))
        self.b.write_text(HEADER + error.replace("input", "changed"))
        self.assertIn("input", self.compare(False, *args))

    def test_mode_comparison_only_allows_output_changes(self):
        args = ("--b", str(self.root) + ":b", "--compare-modes")
        self.b.write_text(HEADER + ROW.replace("joint", "corrected"))
        self.assertIn("different", self.compare(True, *args))
        for row in ("", ROW.replace("input", "changed"), ROW.replace("ok\t0", "error\t1")):
            self.b.write_text(HEADER + row)
            self.compare(False, *args)

    def test_batch_coverage_uses_input_jobs(self):
        args = ("--b-batch", self.b)
        self.jobs.write_text("job_id\toptions\nx\t--cojo-top-SNPs 3\n")
        self.b.write_text(HEADER + ROW.replace("conditional", "other"))
        self.assertIn("cma_undefined", self.compare(True, *args))
        self.b.write_text(HEADER)
        self.compare(False, *args)

    def test_batch_tables(self):
        for row, success in ((ROW.replace("0.2", "2.1"), True), ("", False), (ROW * 2, False),
                             (ROW.replace("joint", "changed"), False), (ROW.replace("x", "y"), False)):
            with self.subTest(row=row):
                self.b.write_text(HEADER + row)
                self.check_command(success, sys.executable, HERE / "compare_batch.py", self.a, self.b)

    def test_driver_uses_batch_subset_and_propagates_failed_comparison(self):
        for folder in ("jobs", "batch"):
            (self.root / folder).mkdir()
        for panel in ("eur", "all", "edge"):
            (self.root / "jobs" / f"valid_{panel}.tsv").write_text(JOBS + "y\t--cojo-slct\n")
            (self.root / "batch" / f"valid_{panel}.in.tsv").write_text("job_id\toptions\nx\t--cojo-top-SNPs 3\n")
            (self.root / "batch" / f"valid_{panel}.jobs.tsv").write_text(HEADER + ROW)
            dest = self.root / "valid" / panel
            dest.mkdir(parents=True)
            for label in ("stock", "fast_exact", "fast_default", "fast_plain", "fast_portable", "fast_ties", "fast_cma"):
                result = ROW.replace("joint", "corrected") if label == "fast_default" else ROW
                (dest / (label + ".0000.tsv")).write_text(HEADER + result + ROW.replace("x", "y"))
        cmd = ("bash", HERE / "run_public.sh", ".", "gcta64", "cojo_fast", self.root, self.root)
        self.check_command(True, *cmd)
        (self.root / "valid/eur/stock.0000.tsv").write_text(HEADER + ROW)
        self.check_command(False, *cmd)


if __name__ == "__main__":
    unittest.main()
