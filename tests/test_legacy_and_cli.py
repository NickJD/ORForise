import subprocess
import sys
import tempfile
import unittest
from collections import OrderedDict
from pathlib import Path

from ORForise.Comparator import tool_comparison


class LegacyComparatorTests(unittest.TestCase):
    def test_no_predictions_returns_all_reference_features_missed(self):
        regions = OrderedDict(c=("ATGAAATAA" * 3, 27, [{0: [1, 9, "+"]}], None))
        result = tool_comparison({"c": {}}, regions)["c"]
        self.assertEqual(len(result["rep_metrics"]["genes_Undetected"]), 1)
        self.assertEqual(result["pred_metrics"]["Number_of_ORFs"], 0)

    def test_start_codon_metrics_are_values_not_dictionary_keys(self):
        from ORForise.Tools.GLIMMER3.GLIMMER3 import GLIMMER3, GLIMMER_3
        from ORForise.Tools.GeneMarkS.GeneMarkS import GeneMarkS, GeneMark_S

        self.assertIs(GLIMMER3, GLIMMER_3)
        self.assertIs(GeneMarkS, GeneMark_S)
        regions = OrderedDict(c=("ATGAAATAA", 9, [{0: [1, 9, "+"]}], None))
        predictions = {"c": {"1,9": ["+", "ATG", "TAA", "CDS", "Tool"]}}
        metrics = tool_comparison(predictions, regions)["c"]["pred_metrics"]
        self.assertEqual(metrics["ATG_Start_Percentage"], 100.0)
        self.assertEqual(metrics["TTG_Start_Percentage"], 0.0)


class CLITests(unittest.TestCase):
    def test_unified_help_and_version(self):
        version = subprocess.run([sys.executable, "-m", "ORForise.cli", "--version"], text=True, capture_output=True)
        self.assertEqual(version.returncode, 0, version.stderr)
        self.assertIn("1.7.0", version.stdout)
        help_result = subprocess.run([sys.executable, "-m", "ORForise.cli", "tools", "--help"], text=True, capture_output=True)
        self.assertEqual(help_result.returncode, 0, help_result.stderr)

    def test_intersection_writes_valid_header_when_empty(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            ref = root / "ref.gff3"
            add = root / "add.gff3"
            out = root / "out.gff3"
            ref.write_text("##gff-version 3\nc\tr\tCDS\t1\t9\t.\t+\t0\tID=r1\n", encoding="utf-8")
            add.write_text("##gff-version 3\nc\ta\tCDS\t20\t30\t.\t+\t0\tID=a1\n", encoding="utf-8")
            result = subprocess.run(
                [sys.executable, "-m", "ORForise.cli", "intersect", "-ref", str(ref), "-add", str(add), "-at", "GFF", "-o", str(out)],
                text=True, capture_output=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(out.read_text(encoding="utf-8").splitlines(), ["##gff-version 3", "# ORForise intersect"])

    def test_validate_rejects_reversed_coordinates(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.gff3"
            path.write_text("##gff-version 3\nc\tx\tCDS\t9\t1\t.\t+\t0\tID=bad\n", encoding="utf-8")
            result = subprocess.run(
                [sys.executable, "-m", "ORForise.cli", "validate", str(path)],
                text=True, capture_output=True,
            )
            self.assertEqual(result.returncode, 3)
            self.assertIn("start 9 exceeds end 1", result.stderr)


if __name__ == "__main__":
    unittest.main()
