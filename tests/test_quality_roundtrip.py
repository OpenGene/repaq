"""Check lossless FASTQ quality encoding. OLD_REPAQ may point to a v0.5.1 reader."""
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

BIN = Path(os.environ.get("REPAQ_BIN", Path(__file__).resolve().parents[1] / "repaq")).resolve()


def fastq(index, quality, mate):
    sequence = ("ACGT" * (len(quality) // 4 + 1))[:len(quality)]
    return f"@TEST:1:FC:1:1:{index}:1 {mate}:N:0\n{sequence}\n+\n{quality}\n".encode()


class QualityRoundTrip(unittest.TestCase):
    def check_qualities(self, qualities, paired):
        with tempfile.TemporaryDirectory() as dirname:
            work = Path(dirname)
            src, dst = [], []
            for mate in range(1, 3 if paired else 2):
                name = f"r{mate}.fq"
                (work / name).write_bytes(b"".join(
                    fastq(i, quality, mate) for i, quality in enumerate(qualities)))
                src += ["-i" if mate == 1 else "-I", name]
                dst += ["-o" if mate == 1 else "-O", f"out{mate}.fq"]
            subprocess.run([BIN, "-c", "-k", "100", *src, "-o", "out.rfq"],
                           cwd=work, capture_output=True, check=True)
            for reader in {str(BIN), os.environ.get("OLD_REPAQ", str(BIN))}:
                subprocess.run([reader, "-d", "-i", "out.rfq", *dst],
                               cwd=work, capture_output=True, check=True)
                for name, outfile in zip(src[1::2], dst[1::2]):
                    self.assertEqual((work / name).read_bytes(), (work / outfile).read_bytes())

    def test_short_chunks(self):
        for paired in (False, True):
            self.check_qualities(["IHGF"], paired)

    def test_last_chunk_uses_other_qualities(self):
        self.check_qualities(["I" * 100] * 1000 + ["HFGJ" * 25] * 10, False)


if __name__ == "__main__":
    unittest.main()
