"""Regression checks for the standalone validator. Run with python3 tests/test_check_binary.py."""
import contextlib
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import check_binary


class BinaryChecker(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        (self.root / "expected").mkdir()
        text = (Path(__file__).parent / "expected/manifest.tsv").read_text().splitlines()
        # A GCTA error with no output files isolates the exit check from file comparisons.
        example = next(row for row in text if row.startswith("ma_n_small\t"))
        self.message = example.split("\t")[5].encode()
        fields = example.partition("\t")[2]
        self.rows = [text[0]] + [f"case{i}\t{fields}" for i in range(145)]

    def check(self, rows, code):
        (self.root / "expected/manifest.tsv").write_text("\n".join(rows) + "\n")
        result = subprocess.CompletedProcess([], code, self.message, b"")
        with (
            patch.object(check_binary, "HERE", str(self.root)),
            patch.object(sys, "argv", ["check_binary.py", "tool"]),
            patch.object(subprocess, "run", return_value=result) as run,
            patch.object(tempfile, "mkdtemp", return_value=str(self.root)),
            contextlib.redirect_stdout(io.StringIO()),
            self.assertRaises(SystemExit) as exit_status,
        ):
            check_binary.main()
        return exit_status.exception.code, run.call_count

    def test_complete_key_and_exact_error_exit(self):
        self.assertEqual(self.check(self.rows, 1), (0, 145))
        self.assertEqual(self.check(self.rows, 2), (1, 145))

    def test_incomplete_or_duplicate_evidence(self):
        for rows in [self.rows[:1], self.rows[:-1], self.rows[:-1] + [self.rows[1]]]:
            with self.subTest(count=len(rows)):
                status, calls = self.check(rows, 1)
                self.assertNotEqual(status, 0)
                self.assertEqual(calls, 0)


if __name__ == "__main__":
    unittest.main()
