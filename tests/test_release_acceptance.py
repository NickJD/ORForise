import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from ORForise.adapters import read_tool_annotation
from ORForise.composition import add_annotations
from ORForise.model import Feature


class LegacyComparisonReleaseTests(unittest.TestCase):
    def test_annotation_compare_writes_all_modern_report_artifacts(self):
        project = Path(__file__).resolve().parents[1]
        data = project / "Test_Data" / "Genomes" / "E-coli"
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "comparison"
            env = dict(os.environ)
            src = str(project / "src")
            env["PYTHONPATH"] = src + os.pathsep + env.get("PYTHONPATH", "")
            result = subprocess.run([
                sys.executable, "-m", "ORForise.Annotation_Compare",
                "-dna", str(data / "Escherichia_coli.fasta"),
                "-ref", str(data / "Escherichia_coli.gff"),
                "-t", "Prodigal", "-tp", str(data / "Prodigal_Escherichia_coli.gff"),
                "-o", str(output),
            ], text=True, capture_output=True, env=env)
            self.assertEqual(result.returncode, 0, result.stderr)
            expected = {
                "metrics.tsv", "metrics.json", "matches.tsv", "perfect_matches.fasta",
                "partial_matches.fasta", "missed_features.fasta", "unmatched_predictions.fasta",
                "run_manifest.json", "dashboard.html",
            }
            self.assertTrue(expected.issubset({path.name for path in output.iterdir()}))
            metrics = json.loads((output / "metrics.json").read_text(encoding="utf-8"))["__overall__"]["metrics"]
            self.assertEqual(metrics["exact_matches"], 5218)
            self.assertEqual(metrics["partial_matches"], 2)
            self.assertEqual(metrics["missed_reference_features"], 2)
            self.assertEqual(metrics["unmatched_prediction_features"], 9)
            self.assertEqual(metrics["sequence_extraction_failure_count"], 0)
            dashboard = (output / "dashboard.html").read_text(encoding="utf-8")
            self.assertIn("distinct differences=", dashboard)
            self.assertIn("legend-key", dashboard)
            self.assertIn("A4 landscape", dashboard)
            self.assertIn("display:inline-block;width:100%;break-inside:avoid-page", dashboard)
            self.assertIn('id="featureAudit"', dashboard)
            self.assertIn("Run summary", dashboard)
            self.assertIn("break-before:page", dashboard)
            self.assertIn("currently displayed page of the feature-level audit table", dashboard)
            manifest = json.loads((output / "run_manifest.json").read_text(encoding="utf-8"))
            self.assertNotIn(str(Path.home()), json.dumps(manifest))


class Issue17CompatibilityTests(unittest.TestCase):
    def test_unlisted_predictor_gff3_keeps_its_tool_name(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "smorfinder.gff3"
            path.write_text("##gff-version 3\nc1\tsmORFinder\tCDS\t2\t100\t.\t+\t0\tID=s1\n", encoding="utf-8")
            features = read_tool_annotation(path, "smORFinder")
        self.assertEqual(len(features), 1)
        self.assertEqual(features[0].tool, "smORFinder")

    def test_bakta_alias_and_two_contig_aggregate_comparison(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            genome = root / "multi.fasta"
            reference = root / "prodigal.gff3"
            bakta = root / "bakta.gff3"
            smorfinder = root / "smorfinder.gff3"
            output = root / "aggregate"
            genome.write_text(">ctgA\n" + "A" * 500 + "\n>ctgB\n" + "A" * 500 + "\n", encoding="utf-8")
            reference.write_text("##gff-version 3\nctgA\tProdigal\tCDS\t100\t198\t.\t+\t0\tID=p1\nctgB\tProdigal\tCDS\t200\t298\t.\t-\t0\tID=p2\n", encoding="utf-8")
            bakta.write_text("##gff-version 3\nctgA\tBakta\tCDS\t100\t198\t.\t+\t0\tID=b1\n", encoding="utf-8")
            smorfinder.write_text("##gff-version 3\nctgB\tsmORFinder\tCDS\t200\t298\t.\t-\t0\tID=s1\n", encoding="utf-8")
            env = dict(os.environ)
            src = str(Path(__file__).resolve().parents[1] / "src")
            env["PYTHONPATH"] = src + os.pathsep + env.get("PYTHONPATH", "")
            result = subprocess.run([
                sys.executable, "-m", "ORForise.Aggregate_Compare",
                "-dna", str(genome), "-ref", str(reference),
                "-t", "Bakta,smORFinder", "-tp", f"{bakta},{smorfinder}",
                "-o", str(output), "--match-mode", "exact",
            ], text=True, capture_output=True, env=env)
            self.assertEqual(result.returncode, 0, result.stderr)
            payload = json.loads((output / "metrics.json").read_text(encoding="utf-8"))
            overall = payload["__overall__"]["metrics"]
            self.assertEqual(overall["exact_matches"], 2)
            self.assertEqual(overall["missed_reference_features"], 0)
            self.assertEqual(set(payload) - {"__overall__"}, {"ctgA", "ctgB"})
            dashboard = (output / "dashboard.html").read_text(encoding="utf-8")
            self.assertIn("Bakta", dashboard)
            self.assertIn("smORFinder", dashboard)
            self.assertIn("legend-key", dashboard)
            manifest = json.loads((output / "run_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["inputs"]["prediction_2_smORFinder"]["path"], "smorfinder.gff3")
            self.assertNotIn(str(root), json.dumps(manifest))


class AlternativeFrameCompositionTests(unittest.TestCase):
    def test_shorter_alternative_frame_can_be_added_without_displacing_base(self):
        reference = Feature("c", 1, 300, "+", "CDS", "Prodigal", ".", "0", {"ID": ["base"]})
        alternative = Feature("c", 2, 100, "+", "CDS", "Bakta", ".", "0", {"ID": ["alt"]})
        without_option, report_without = add_annotations([reference], {"Bakta": [alternative]})
        self.assertEqual(len(without_option), 1)
        self.assertEqual(report_without.suppressed_overlap_count, 1)
        output, report = add_annotations(
            [reference], {"Bakta": [alternative]}, allow_shorter_alternative_frames=True
        )
        self.assertEqual(len(output), 2)
        self.assertEqual(report.alternative_frame_added_count, 1)
        added = next(feature for feature in output if feature.id != "base")
        self.assertEqual(added.attribute("ORForise_status"), "alternative_frame_added")
        self.assertEqual(output[0].start, 1, "Base Prodigal feature must remain intact")

    def test_cli_add_composes_multiple_tools_with_prodigal_priority(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            reference = root / "prodigal.gff3"
            alternative = root / "bakta.gff3"
            uncovered = root / "smorfinder.gff3"
            output = root / "combined.gff3"
            reference.write_text("##gff-version 3\nc\tProdigal\tCDS\t1\t300\t.\t+\t0\tID=base\n", encoding="utf-8")
            alternative.write_text("##gff-version 3\nc\tBakta\tCDS\t2\t100\t.\t+\t0\tID=alt\n", encoding="utf-8")
            uncovered.write_text("##gff-version 3\nc\tsmORFinder\tCDS\t400\t450\t.\t+\t0\tID=smorf\n", encoding="utf-8")
            env = dict(os.environ)
            src = str(Path(__file__).resolve().parents[1] / "src")
            env["PYTHONPATH"] = src + os.pathsep + env.get("PYTHONPATH", "")
            result = subprocess.run([
                sys.executable, "-m", "ORForise.cli", "add",
                "-ref", str(reference), "-at", "Bakta,smORFinder",
                "-add", f"{alternative},{uncovered}",
                "-o", str(output), "--allow-shorter-alternative-frames",
            ], text=True, capture_output=True, env=env)
            self.assertEqual(result.returncode, 0, result.stderr)
            content = output.read_text(encoding="utf-8")
            self.assertIn("ID=base", content)
            self.assertIn("ID=alt", content)
            self.assertIn("ID=smorf", content)
            report = json.loads(Path(f"{output}.report.json").read_text(encoding="utf-8"))
            self.assertEqual(report["alternative_frame_added_count"], 1)
            self.assertEqual(report["added_count"], 2)
            self.assertEqual(report["per_tool_input"], {"Bakta": 1, "smORFinder": 1})

    def test_longer_or_same_frame_overlap_is_still_suppressed(self):
        reference = Feature("c", 1, 300, "+", "CDS", "Prodigal", ".", "0")
        same_frame = Feature("c", 4, 103, "+", "CDS", "Bakta", ".", "0")
        longer = Feature("c", 2, 400, "+", "CDS", "Bakta", ".", "0")
        output, report = add_annotations(
            [reference], {"Bakta": [same_frame, longer]}, allow_shorter_alternative_frames=True
        )
        self.assertEqual(len(output), 1)
        self.assertEqual(report.suppressed_overlap_count, 2)


if __name__ == "__main__":
    unittest.main()
