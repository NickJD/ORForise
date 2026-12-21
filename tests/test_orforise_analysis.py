"""Regression tests for the bundled ORForise_Analysis helpers.

The helpers compare a tool's report file against a reference genome. They
accept explicit input paths (-fa/-gff/-tp); the historical CWD-relative
defaults built from -g/-t/-p remain for compatibility but are deprecated.
"""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

GENOME_SEQ = "ATG" + "ACGT" * 297 + "TAA"
ORF_SEQ = "ATG" + "ACGT" * 99 + "TAA"

FASTA = ">synthetic_genome\n" + GENOME_SEQ + "\n"
GFF = (
    "##gff-version 3\n"
    "synthetic_genome\tsynthetic\tCDS\t1\t300\t.\t+\t0\tID=cds_1\n"
    "synthetic_genome\tsynthetic\tCDS\t601\t900\t.\t-\t0\tID=cds_2\n"
)
REPORT = (
    "Representative_Metrics:\n"
    "Percentage_of_Genes_Detected,48.00\n"
    "All_Metrics:\n"
    "Number_of_ORFs,2\n"
    "Undetected_Genes:\n"
    ">synthetic_100_400_1\n" + ORF_SEQ + "\n"
    "\n"
    "Perfect_Match_Genes:\n"
    ">synthetic_1_300_1\n" + ORF_SEQ + "\n"
    "\n"
    "ORF_Without_Corresponding_Gene_in_Ensembl:\n"
    ">synthetic_500_800_2\n" + ORF_SEQ + "\n"
    "\n"
    "Partial_Gene_Hits:\n"
    "Gene:601_900_+\n" + ORF_SEQ + "\n"
    "ORF:601_900_+\n" + ORF_SEQ + "\n"
    "\n"
)


def run_helper(module, *arguments, cwd=ROOT):
    environment = dict(os.environ)
    environment["PYTHONPATH"] = str(ROOT / "src") + os.pathsep + environment.get("PYTHONPATH", "")
    return subprocess.run(
        [sys.executable, "-m", "ORForise.ORForise_Analysis." + module, *arguments],
        text=True, capture_output=True, env=environment, cwd=str(cwd),
    )


class FixtureWorkspace:
    """Writes the synthetic reference/report files into a temporary directory."""

    def __init__(self, directory):
        self.fasta = Path(directory) / "genome.fa"
        self.gff = Path(directory) / "genome.gff"
        self.report = Path(directory) / "report.txt"
        self.fasta.write_text(FASTA)
        self.gff.write_text(GFF)
        self.report.write_text(REPORT)


class ExplicitPathArgumentTests(unittest.TestCase):
    def setUp(self):
        self._temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self._temporary.cleanup)
        self.files = FixtureWorkspace(self._temporary.name)

    def test_result_file_analysis_uses_explicit_paths(self):
        result = run_helper(
            "result_File_Analysis",
            "-fa", self.files.fasta, "-gff", self.files.gff, "-tp", self.files.report,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("[300, 300]", result.stdout)  # both reference CDS lengths
        self.assertIn("[301]", result.stdout)  # the 100_400 missed/unmatched entries
        self.assertNotIn("nan", result.stdout)

    def test_missed_gene_metrics_uses_explicit_paths(self):
        result = run_helper(
            "missed_Gene_Metrics",
            "-fa", self.files.fasta, "-gff", self.files.gff, "-tp", self.files.report,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Number of Genes Missed:3", result.stdout)
        self.assertIn("[301, 300, 301]", result.stdout)
        self.assertIn("Number of Missed Protein Coding Genes in genome", result.stdout)
        self.assertNotIn("nan", result.stdout)

    def test_partial_match_analysis_uses_explicit_paths(self):
        result = run_helper(
            "parital_Match_Analysis",
            "-fa", self.files.fasta, "-tp", self.files.report,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Number of Partial Hits:1", result.stdout)
        self.assertIn("Median Length of Partial Hit Genes:402", result.stdout)
        self.assertNotIn("nan", result.stdout)

    def test_start_codon_substitution_uses_explicit_paths(self):
        result = run_helper(
            "start_Codon_Substitution",
            "-fa", self.files.fasta, "-tp", self.files.report,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Perfect Match Start Codons", result.stdout)
        self.assertIn("ATG:0,GTG:0,TTG:0,CTG:0,Other_Start:0", result.stdout)

    def test_genome_metrics_and_checkers_use_explicit_paths(self):
        output = Path(self._temporary.name) / "metrics.txt"
        result = run_helper(
            "genome_Metrics", "-f", self.files.fasta, "-g", self.files.gff, "-o", output,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(output.exists(), "genome_Metrics did not write its output file")
        self.assertIn("Number of Protein Coding Genes", output.read_text())
        self.assertNotIn("nan", output.read_text())

        result = run_helper("cds_checker", "-dna", self.files.fasta, "-gff", self.files.gff)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Complete", result.stdout)

        result = run_helper(
            "hypothetical_gene_predictions",
            "-ref", self.files.gff, "-tp", self.files.report,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Number of hypothetic genes", result.stdout)

    def test_gene_lengths_uses_explicit_gff(self):
        result = run_helper("gene_Lenghts", "-gff", self.files.gff)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Number of Genes: 2", result.stdout)


class LegacyRelativePathTests(unittest.TestCase):
    def setUp(self):
        self._temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self._temporary.cleanup)
        root = Path(self._temporary.name)
        (root / "Genomes").mkdir()
        (root / "Tools" / "testtool").mkdir(parents=True)
        (root / "work").mkdir()
        (root / "Genomes" / "test_genome.fa").write_text(FASTA)
        (root / "Genomes" / "test_genome.gff").write_text(GFF)
        (root / "Tools" / "testtool" / "testtool_test_genome.csv").write_text(REPORT)
        self.work = root / "work"

    def test_legacy_tool_and_genome_flags_warn_but_still_run(self):
        result = run_helper(
            "result_File_Analysis", "-t", "testtool", "-g", "test_genome", cwd=self.work,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("deprecated relative path", result.stderr)
        self.assertIn("[300, 300]", result.stdout)

    def test_missing_inputs_report_an_error(self):
        result = run_helper("result_File_Analysis")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("missing input", result.stderr)


if __name__ == "__main__":
    unittest.main()