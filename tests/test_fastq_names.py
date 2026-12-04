"""Exercise the public repaq CLI. Run after make with python3 tests/test_fastq_names.py.

Set REPAQ_BIN to test another binary. All names, sequences and qualities are synthetic.
"""
import gzip
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


BIN = Path(os.environ.get("REPAQ_BIN", Path(__file__).resolve().parents[1] / "repaq")).resolve()
READ_LENGTH = 100
CHUNK_KBASES = 100  # The minimum supported by -k.


def numeric(i, mate):
    return f"@SYNTH:1:DEMO:4:1101:{i}:{73 + i} {mate}:N:0:ACGTACGT+TGCATGCA"


def ae01(i, mate):
    return f"@SYNTH:1:DEMO:L04:R001C005:{i:04d}:{73 + i:04d} {mate}:N:0:ACGTACGT+TGCATGCA"


def record(name, i, mate):
    offset = (mate + i) % 4
    seq = ("ACGT" * 26)[offset:offset + READ_LENGTH]
    quality = ("IHFJ" * 26)[offset:offset + READ_LENGTH]
    return f"{name(i, mate)}\n{seq}\n+\n{quality}\n".encode("ascii")


class FastqNameRoundTrip(unittest.TestCase):
    def check_round_trip(self, name, count, paired, compressed=False, stdin=False):
        with tempfile.TemporaryDirectory(prefix="repaq-names-") as work:
            def run(*args, data=None):
                proc = subprocess.run([str(BIN), *args], cwd=work, capture_output=True,
                                      input=data, timeout=45)
                self.assertEqual(proc.returncode, 0, f"repaq {args}: {proc.stderr[-1200:]}")

            work = Path(work)
            archive = "archive.rfq.xz" if compressed else "archive.rfq"
            inputs, outputs = [], []
            originals = []
            for mate in range(1, 3 if paired else 2):
                original = b"".join(record(name, i, mate) for i in range(count))
                originals.append(original)
                src = f"input{mate}.fq" + (".gz" if compressed else "")
                (work / src).write_bytes(gzip.compress(original) if compressed else original)
                inputs += ["-i" if mate == 1 else "-I", src]
                outputs += ["-o" if mate == 1 else "-O", f"output{mate}.fq"]

            if stdin:
                stream = originals[0]
                options = ["--stdin"]
                if paired:
                    options.append("--interleaved_in")
                    stream = b"".join(record(name, i, m) for i in range(count) for m in (1, 2))
                run("-c", *options, "-o", archive, "-k", str(CHUNK_KBASES), data=stream)
            else:
                run("-c", *inputs, "-o", archive, "-k", str(CHUNK_KBASES))
            run("-p", *inputs, "-r", archive, "-j", "compare.json")
            result = json.loads((work / "compare.json").read_text())
            self.assertEqual(result["result"], "passed", result.get("msg"))
            reads = count * len(originals)
            for key in ("fastq_reads", "rfq_reads"):
                self.assertEqual(result[key], reads)
            for key in ("fastq_bases", "rfq_bases"):
                self.assertEqual(result[key], reads * READ_LENGTH)
            run("-d", "-i", archive, *outputs)
            for mate, original in enumerate(originals, start=1):
                restored = (work / f"output{mate}.fq").read_bytes()
                self.assertTrue(restored == original, f"mate {mate}: decompressed FASTQ bytes differ")

    def test_numeric_and_ae01(self):
        for name in (numeric, ae01):
            for paired in (False, True):
                with self.subTest(header=name.__name__, paired=paired):
                    self.check_round_trip(name, 8, paired, compressed=True)

    def test_individual_noncanonical_coordinate_fields(self):
        # Test each coordinate by itself so that one rejected field cannot mask
        # a different field that the encoder still silently normalizes.
        for coordinates in ("04:1101:5:73", "4:R001C005:5:73", "4:1101:0005:73",
                            "4:1101:5:0073", "256:1101:5:73", "4:65536:5:73",
                            "4:1101:-1:73", "4:1101:5:4294967296"):
            with self.subTest(coordinates=coordinates):
                def name(i, mate):
                    return f"@SYNTH:{i}:DEMO:{coordinates} {mate}:N:0:ACGT"
                self.check_round_trip(name, 3, False)

    def test_mixed_first_chunk(self):
        for paired in (False, True):
            with self.subTest(paired=paired):
                self.check_round_trip(lambda i, m: (numeric if i % 2 == 0 else ae01)(i, m),
                                      9, paired)

    def test_noncanonical_only_in_later_chunk(self):
        for paired in (False, True):
            # The first chunk is all numeric. Include canonical reads on both
            # sides of a noncanonical name in the next chunk.
            boundary = CHUNK_KBASES * 1000 // (READ_LENGTH * (2 if paired else 1))
            with self.subTest(paired=paired):
                self.check_round_trip(
                    lambda i, m: (ae01 if i == boundary + 1 else numeric)(i, m),
                    boundary + 4, paired)

    def test_literal_name_lengths(self):
        lengths = (255, 256, 510)
        def name(i, mate):
            return "@" + "X" * (lengths[i] - 3) + f"/{mate}"
        for paired in (False, True):
            with self.subTest(paired=paired):
                self.check_round_trip(name, len(lengths), paired)

    def test_oversized_literal_name_diagnostic(self):
        with tempfile.TemporaryDirectory(prefix="repaq-names-") as work:
            (Path(work) / "input.fq").write_bytes(record(lambda i, m: "@" + "X" * 510, 0, 1))
            proc = subprocess.run([str(BIN), "-c", "-i", "input.fq", "-o", "archive.rfq"],
                                  cwd=work, capture_output=True, text=True, timeout=45)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("510-byte literal name limit", proc.stderr)

    def test_mixed_stdin(self):
        for paired in (False, True):
            boundary = CHUNK_KBASES * 1000 // (READ_LENGTH * (2 if paired else 1))
            with self.subTest(paired=paired):
                self.check_round_trip(lambda i, m: (numeric if i < boundary else ae01)(i, m),
                                      boundary + 3, paired, stdin=True)

    def test_changing_mate_suffixes(self):
        for paired in (False, True):
            boundary = CHUNK_KBASES * 1000 // (READ_LENGTH * (2 if paired else 1))

            def changing(i, mate):
                header = numeric(i, mate)
                if i < boundary:
                    return header
                name = header.split(" ", 1)[0]
                # The mate difference in the first chunk was at a fixed offset.
                # Exercise missing, shorter, longer and different delimiters.
                suffixes = ("", f"/{mate}", f" {mate} comment", ":extra")
                return name + suffixes[(i - boundary + mate) % len(suffixes)]

            with self.subTest(paired=paired):
                self.check_round_trip(changing, boundary + 8, paired)


if __name__ == "__main__":
    unittest.main()
