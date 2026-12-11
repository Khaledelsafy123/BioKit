import unittest
from pathlib import Path

from biotoolkit.pipeline import run_pipeline


class TestPipeline(unittest.TestCase):

    # Load the sample FASTA file.
    def setUp(self):
        self.fasta = Path("data/example.fasta").read_text(
            encoding="utf-8"
        )

    # Test that the pipeline generates all report sections.
    def test_pipeline_report(self):
        report = run_pipeline(
            self.fasta,
            "GAATTC",
            input_label="data/example.fasta"
        )

        self.assertIn("BioKit report", report)
        self.assertIn("[1] FASTA summary", report)
        self.assertIn("[2] Restriction sites", report)
        self.assertIn("[3] Digest fragments", report)
        self.assertIn("[4] Partial digest reconstruction", report)
        self.assertIn("[5] Motif analysis", report)
        self.assertIn("[6] Rearrangement demo", report)
        self.assertIn("end of report", report)

    # Test that the report uses the requested window size.
    def test_pipeline_window(self):
        report = run_pipeline(
            self.fasta,
            "GAATTC",
            window=20
        )

        self.assertIn("window=20", report)
        self.assertIn("start vector:       (18, 3)", report)

    # Test that invalid FASTA input raises an error.
    def test_empty_fasta(self):
        with self.assertRaises(ValueError):
            run_pipeline("", "GAATTC")

    # Test that an invalid enzyme raises an error.
    def test_empty_enzyme(self):
        with self.assertRaises(ValueError):
            run_pipeline(self.fasta, "")


if __name__ == "__main__":
    unittest.main()
