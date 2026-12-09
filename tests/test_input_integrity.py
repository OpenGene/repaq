"""Exercise integrity checks on complete, synthetic FASTQ records."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


BIN = Path(os.environ.get("REPAQ_BIN", Path(__file__).resolve().parents[1] / "repaq")).resolve()


def record(mate, seq="A", qual="I"):
    return f"@SYNTHL1C001R00100000000/{mate}\n{seq}\n+\n{qual}\n".encode("ascii")


class InputIntegrity(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory(prefix="repaq-integrity-")
        self.addCleanup(work.cleanup)
        self.work = Path(work.name)

    def cli(self, *args):
        return subprocess.run([str(BIN), *args], cwd=self.work, capture_output=True, timeout=30)

    def assert_rejected(self, diagnostic, *args):
        p = self.cli(*args)
        self.assertNotEqual(p.returncode, 0)
        self.assertIn(diagnostic, p.stderr)

    def test_quality_no_longer_identifies_n(self):
        # The first 100 kb of PE reads establishes # as the unique quality for N.
        seq = "N" + "A" * 99
        qual = "#" + "I" * 99
        first = record(1, seq, qual) * 500
        (self.work / "r2.fq").write_bytes(record(2, seq, qual) * 501)
        for last_seq, last_qual in (("A" * 100, qual), (seq, "I" * 100)):
            with self.subTest(last_base=last_seq[0], last_quality=last_qual[0]):
                (self.work / "r1.fq").write_bytes(first + record(1, last_seq, last_qual))
                self.assert_rejected(b"N positions disagree", "-c", "-k", "100", "-i", "r1.fq",
                                     "-I", "r2.fq", "-o", "bad.rfq")

    def test_extra_read_in_either_mate(self):
        r1 = self.work / "r1.fq"
        r2 = self.work / "r2.fq"
        r1.write_bytes(record(1))
        r2.write_bytes(record(2))
        args = ("-i", "r1.fq", "-I", "r2.fq")
        self.assertEqual(self.cli("-c", *args, "-o", "single-pair.rfq").returncode, 0)
        for mate in (1, 2):
            with self.subTest(extra_mate=mate):
                r1.write_bytes(record(1) * (2 if mate == 1 else 1))
                r2.write_bytes(record(2) * (2 if mate == 2 else 1))
                diagnostic = b"different numbers of reads"
                self.assert_rejected(diagnostic, "-c", *args, "-o", "bad.rfq")
                self.assert_rejected(diagnostic, "-p", *args, "-r", "single-pair.rfq")

    def test_odd_interleaved_record(self):
        (self.work / "interleaved.fq").write_bytes(record(1) + record(2) + record(1))
        self.assert_rejected(b"unpaired read", "-c", "--interleaved_in",
                             "-i", "interleaved.fq", "-o", "bad.rfq")


if __name__ == "__main__":
    unittest.main()
