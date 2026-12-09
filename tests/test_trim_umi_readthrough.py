import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "trim_umi_readthrough.py"


def reverse_complement(sequence):
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def write_fastq(path, records):
    with gzip.open(path, "wt", encoding="utf-8", newline="") as handle:
        for header, sequence in records:
            handle.write(f"{header}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def read_fastq(path):
    records = []
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        while True:
            header = handle.readline().rstrip("\r\n")
            if not header:
                return records
            sequence = handle.readline().rstrip("\r\n")
            handle.readline()
            quality = handle.readline().rstrip("\r\n")
            records.append((header, sequence, quality))


class TrimUmiReadthroughTests(unittest.TestCase):
    def run_script(self, directory, r1_records, r2_records, *extra):
        directory = Path(directory)
        input_r1 = directory / "input_R1.fastq.gz"
        input_r2 = directory / "input_R2.fastq.gz"
        output_r1 = directory / "output_R1.fastq.gz"
        output_r2 = directory / "output_R2.fastq.gz"
        summary = directory / "summary.tsv"
        write_fastq(input_r1, r1_records)
        write_fastq(input_r2, r2_records)
        command = [
            sys.executable,
            str(SCRIPT),
            "--input-r1",
            str(input_r1),
            "--input-r2",
            str(input_r2),
            "--output-r1",
            str(output_r1),
            "--output-r2",
            str(output_r2),
            "--summary",
            str(summary),
            "--full-length",
            "14",
            "--dedup-length",
            "8",
            "--motif",
            "ACC",
            "--motif-start",
            "9",
            "--min-overlap",
            "6",
            "--min-length",
            "15",
            *extra,
        ]
        result = subprocess.run(command, text=True, capture_output=True, check=False)
        return result, output_r1, output_r2, summary

    def test_trims_readthrough_shortens_umi_and_preserves_underscores(self):
        tag_match = "ACGTACGTACCGGG"
        tag_mismatch = "TTTTAAAAGGGCCC"
        adapter = reverse_complement(tag_match)
        r1_records = [
            (f"@instrument_read_with_underscores/1_{tag_match} 1:N:0:1", "A" * 40 + adapter),
            (f"@second_read/1_{tag_mismatch} 1:N:0:1", "C" * 40),
            (f"@too_short/1_{tag_match} 1:N:0:1", "G" * 10 + adapter),
        ]
        r2_records = [
            (f"@instrument_read_with_underscores/2_{tag_match} 2:N:0:1", "T" * 40),
            (f"@second_read/2_{tag_mismatch} 2:N:0:1", "A" * 40),
            (f"@too_short/2_{tag_match} 2:N:0:1", "T" * 40),
        ]
        with tempfile.TemporaryDirectory() as directory:
            result, output_r1, output_r2, summary = self.run_script(
                directory, r1_records, r2_records, "--trim-readthrough"
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            r1_output = read_fastq(output_r1)
            r2_output = read_fastq(output_r2)
            self.assertEqual(len(r1_output), 2)
            self.assertEqual(len(r2_output), 2)
            self.assertEqual(
                r1_output[0][0],
                "@instrument_read_with_underscores/1_ACGTACGT 1:N:0:1",
            )
            self.assertEqual(
                r2_output[0][0],
                "@instrument_read_with_underscores/2_ACGTACGT 2:N:0:1",
            )
            self.assertEqual(r1_output[0][1], "A" * 40)
            self.assertEqual(r1_output[1][1], "C" * 40)
            metrics = dict(
                line.rstrip("\n").split("\t")
                for line in summary.read_text(encoding="utf-8").splitlines()[1:]
            )
            self.assertEqual(metrics["input_pairs"], "3")
            self.assertEqual(metrics["output_pairs"], "2")
            self.assertEqual(metrics["discarded_short_pairs"], "1")
            self.assertEqual(metrics["r1_readthrough_trimmed_pairs"], "2")
            self.assertEqual(metrics["motif_match_pairs"], "2")
            self.assertEqual(metrics["motif_mismatch_pairs"], "1")

    def test_rejects_mismatched_pair_umis(self):
        tag1 = "ACGTACGTACCGGG"
        tag2 = "TTTTTTTTACCGGG"
        with tempfile.TemporaryDirectory() as directory:
            result, output_r1, output_r2, summary = self.run_script(
                directory,
                [(f"@read/1_{tag1}", "A" * 40)],
                [(f"@read/2_{tag2}", "T" * 40)],
            )
            self.assertEqual(result.returncode, 2)
            self.assertIn("R1/R2 extracted tags differ", result.stderr)
            self.assertFalse(output_r1.exists())
            self.assertFalse(output_r2.exists())
            self.assertFalse(summary.exists())

    def test_disabled_readthrough_only_shortens_name_umi(self):
        tag = "ACGTACGTACCGGG"
        original_r1 = "A" * 40 + reverse_complement(tag)
        with tempfile.TemporaryDirectory() as directory:
            result, output_r1, output_r2, summary = self.run_script(
                directory,
                [(f"@read/1_{tag}", original_r1)],
                [(f"@read/2_{tag}", "T" * 40)],
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(read_fastq(output_r1)[0][1], original_r1)
            self.assertTrue(read_fastq(output_r1)[0][0].endswith("_ACGTACGT"))
            self.assertTrue(read_fastq(output_r2)[0][0].endswith("_ACGTACGT"))
            self.assertIn("r1_readthrough_trimmed_pairs\t0", summary.read_text())

    def test_rejects_output_alias_without_overwriting_input(self):
        tag = "ACGTACGTACCGGG"
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            original = base / "input_R1.fastq.gz"
            alias = base / "alias_R1.fastq.gz"
            alias.symlink_to(original)
            r1_record = (f"@read/1_{tag}", "A" * 40)
            result, _, output_r2, summary = self.run_script(
                directory, [r1_record], [(f"@read/2_{tag}", "T" * 40)],
                "--output-r1", str(alias),
            )
            self.assertEqual(result.returncode, 2)
            self.assertIn("must use distinct paths", result.stderr)
            self.assertEqual(read_fastq(original)[0][:2], r1_record)
            self.assertTrue(alias.is_symlink())
            self.assertFalse(output_r2.exists())
            self.assertFalse(summary.exists())

    def test_rejects_output_and_summary_sharing_a_path(self):
        tag = "ACGTACGTACCGGG"
        with tempfile.TemporaryDirectory() as directory:
            result, output_r1, output_r2, summary = self.run_script(
                directory, [(f"@read/1_{tag}", "A" * 40)],
                [(f"@read/2_{tag}", "T" * 40)],
                "--summary", str(Path(directory) / "output_R1.fastq.gz"),
            )
            self.assertEqual(result.returncode, 2)
            self.assertIn("must use distinct paths", result.stderr)
            self.assertFalse(output_r1.exists())
            self.assertFalse(output_r2.exists())
            self.assertFalse(summary.exists())

    def test_rejects_different_pair_counts(self):
        tag = "ACGTACGTACCGGG"
        with tempfile.TemporaryDirectory() as directory:
            result, output_r1, output_r2, summary = self.run_script(
                directory,
                [(f"@read/1_{tag}", "A" * 40)],
                [],
            )
            self.assertEqual(result.returncode, 2)
            self.assertIn("different numbers", result.stderr)
            self.assertFalse(output_r1.exists())
            self.assertFalse(output_r2.exists())
            self.assertFalse(summary.exists())


if __name__ == "__main__":
    unittest.main()
