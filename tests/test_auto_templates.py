#!/usr/bin/env python3
"""Exercise automatic selection via the normal CLI and inspect the on-disk layout."""
import gzip
import json
import lzma
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

BIN = Path(os.environ.get("REPAQ_BIN", Path(__file__).resolve().parents[1] / "repaq")).resolve()


def name(kind, index, mate):
    if kind == "illumina":
        return f"@DEMO:1:FLOW:1:1101:{index}:200 {mate}:N:0:ACGT"
    if kind == "ae01":
        return f"@DEMO:1:FLOW:L04:R001C005:{index:04}:0073 {mate}:N:0:ACGT"
    if kind == "mgi":
        return f"@DEMOL3C010R059{index:08}/{mate}"
    return f"@other.{index}/{mate}"


class AutoTemplates(unittest.TestCase):
    def check_archive(self, layout, expected, count=12, gzip_input=False, xz=False, expect_restart=False):
        with TemporaryDirectory() as d:
            cwd = Path(d)
            originals = []
            inputs = []
            for mate in (1, 2):
                text = "".join(name(layout(i, mate), i, mate) + "\n" + "ACGT"*25 +
                               "\n+\n" + "IHFJ"*25 + "\n" for i in range(count)).encode()
                originals.append(text)
                fn = f"mate {mate}.fq" + (".gz" if gzip_input else "")
                (cwd/fn).write_bytes(gzip.compress(text) if gzip_input else text)
                inputs.extend(("-i" if mate == 1 else "-I", fn))
            def run(*args):
                return subprocess.run([BIN, *args], cwd=cwd, capture_output=True, check=True, timeout=45)
            archive = "saved.rfq.xz" if xz else "saved.rfq"
            encoded = run("-c", "-k", "100", *inputs, "-o", archive)
            self.assertEqual(encoded.stderr.count(b"Restarting archive"), int(expect_restart))
            data = (cwd/archive).read_bytes()
            rfq = lzma.decompress(data) if xz else data
            self.assertEqual(rfq[:3], b"RFQ")
            self.assertEqual(rfq[8], expected[0])
            if expected[0] == 3:
                self.assertEqual(rfq[9], expected[1])
            else:
                self.assertEqual(bool(int.from_bytes(rfq[10:12], "little") & 1), expected[1])
            # The archive is sufficient to choose a decoder, even after it is renamed.
            target = "moved.rfq.xz" if xz else "moved.rfq"
            (cwd/archive).rename(cwd/target)
            run("-d", "-i", target, "-o", "1.fq", "-O", "2.fq")
            self.assertEqual([(cwd/f"{m}.fq").read_bytes() for m in (1, 2)], originals)
            run("-p", *inputs, "-r", target, "-j", "compare.json")
            self.assertEqual(json.loads((cwd/"compare.json").read_text())["result"], "passed")
            if expected[0] == 3:
                # A future template or an incomplete header must never use another decoder.
                for label, bad in (("unknown", rfq[:9] + b"\xff" + rfq[10:]),
                                   ("missing ID", rfq[:9]), ("missing fields", rfq[:16])):
                    filename = "bad.rfq.xz" if xz else "bad.rfq"
                    (cwd/filename).write_bytes(lzma.compress(bad) if xz else bad)
                    r = subprocess.run([BIN, "-d", "-i", filename, "-o", "out.fq",
                                        "-O", "out2.fq"], cwd=cwd, capture_output=True, timeout=10)
                    self.assertNotEqual(r.returncode, 0, label)
                    self.assertIn(b"rfq", r.stderr.lower(), label)

    def test_templates(self):
        for kind, header in (("illumina", (2, True)), ("ae01", (3, 1)),
                             ("mgi", (3, 2)), ("other", (2, False))):
            with self.subTest(kind=kind):
                self.check_archive(lambda i, m: kind, header, gzip_input=True, xz=True)

    def test_multi_chunk(self):
        for kind, ident in (("ae01", 1), ("mgi", 2)):
            with self.subTest(kind=kind):
                self.check_archive(lambda i, m: kind, (3, ident), count=650)

    def test_late_mixed_mate(self):
        for xz in (False, True):
            with self.subTest(xz=xz):
                self.check_archive(lambda i, m: "ae01" if i == 620 and m == 2 else "mgi",
                                   (2, False), count=650, gzip_input=True, xz=xz, expect_restart=True)

    def test_mates_must_agree(self):
        self.check_archive(lambda i, m: "illumina" if m == 1 else "ae01", (2, False))

    def test_failed_literal_restart_preserves_archive(self):
        with TemporaryDirectory() as d:
            cwd = Path(d)
            # A late name requires literal encoding but exceeds its 510-byte limit.
            with (cwd/"input.fq").open("w") as stream:
                for i in range(1200):
                    header = name("illumina", i, 1) if i < 1150 else "@" + "a" * 510
                    stream.write(header + "\n" + "ACGT" * 25 + "\n+\n" + "IHFJ" * 25 + "\n")
            archive = cwd/"prior.rfq.xz"
            archive.write_bytes(b"prior archive")
            r = subprocess.run([BIN, "-c", "-k", "100", "-i", "input.fq", "-o", archive],
                               cwd=cwd, capture_output=True, timeout=15)
            self.assertNotEqual(r.returncode, 0)
            self.assertEqual(r.stderr.count(b"Restarting archive"), 1)
            self.assertEqual(archive.read_bytes(), b"prior archive")
            self.assertFalse(list(cwd.glob(".repaq-*")))

    def test_failed_xz_encode_preserves_existing_archive(self):
        with TemporaryDirectory() as d:
            cwd = Path(d)
            (cwd/"bad.fq").write_bytes(b"@abc\nXXXXXXXX\n+\nIIIIIIII\n")
            archive = cwd/"existing.rfq.xz"
            archive.write_bytes(b"previous archive")
            r = subprocess.run([BIN, "-c", "-i", "bad.fq", "-o", archive],
                               cwd=cwd, capture_output=True, timeout=10)
            self.assertNotEqual(r.returncode, 0)
            self.assertNotIn(b"Restarting archive", r.stderr)
            self.assertEqual(archive.read_bytes(), b"previous archive")
            self.assertFalse(list(cwd.glob(".repaq-*")))


if __name__ == "__main__":
    unittest.main()
