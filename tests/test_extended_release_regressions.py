"""Regression tests added during the v1.7.0 final source audit."""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from ORForise.adapters import _looks_like_gff, read_tool_annotation
from ORForise.io import read_fasta, read_gff3
from ORForise.matching import MatchPolicy, match_features
from ORForise.metrics import compare_features
from ORForise.model import Feature
from ORForise.StORForise import _missed_features
from ORForise.validation import validate_features
from ORForise.composition import add_annotations

ROOT = Path(__file__).resolve().parents[1]


class BundledDataParserRegressions(unittest.TestCase):
    def test_gff_with_leading_whitespace_before_directive_is_recognised(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "leading-whitespace.gff3"
            path.write_text(
                " ##gff-version 3\n"
                "##sequence-region contigA 1 100\n"
                "contigA\tsource\tCDS\t1\t9\t.\t+\t0\tID=cds1\n",
                encoding="utf-8",
            )
            self.assertTrue(_looks_like_gff(path))
            features = read_tool_annotation(path, "GFF")
        self.assertEqual(len(features), 1)
        self.assertEqual(features[0].id, "cds1")


class MatchingAndMetricsRegressions(unittest.TestCase):
    def test_match_exposes_real_endpoint_error(self):
        reference = Feature("c", 10, 19, "+", "CDS", "ref", ".", "0")
        prediction = Feature("c", 11, 20, "+", "CDS", "pred", ".", "0")
        matches = match_features([reference], [prediction], MatchPolicy(frame="ignore"))
        self.assertEqual(len(matches), 1)
        self.assertEqual(matches[0].endpoint_error, 2)

    def test_segmented_cds_nucleotide_metrics_exclude_introns(self):
        reference = Feature(
            "c", 1, 12, "+", "CDS", "ref", ".", "0",
            segments=((1, 3, "0"), (10, 12, "0")),
        )
        prediction = Feature(
            "c", 1, 12, "+", "CDS", "pred", ".", "0",
            segments=((1, 3, "0"), (10, 12, "0")),
        )
        result = compare_features(
            [reference], [prediction], policy=MatchPolicy(frame="ignore"),
            sequences={"c": "A" * 20},
        )
        self.assertEqual(result.metrics["nucleotide_true_positive"], 6)
        self.assertEqual(result.metrics["nucleotide_false_positive"], 0)
        self.assertEqual(result.metrics["nucleotide_false_negative"], 0)
        self.assertEqual(result.metrics["nucleotide_true_negative"], 14)

    def test_segment_structure_participates_in_exact_match_classification(self):
        reference = Feature(
            "c", 1, 12, "+", "CDS", "ref", ".", "0",
            segments=((1, 3, "0"), (10, 12, "0")),
        )
        bounding_span = Feature("c", 1, 12, "+", "CDS", "pred", ".", "0")
        result = compare_features(
            [reference], [bounding_span], policy=MatchPolicy(frame="ignore"),
            sequences={"c": "A" * 20},
        )
        self.assertEqual(result.metrics["exact_matches"], 0)
        self.assertEqual(result.metrics["nucleotide_true_positive"], 6)
        self.assertEqual(result.metrics["nucleotide_false_positive"], 6)

    def test_invalid_match_policy_values_fail_at_construction(self):
        for kwargs in (
            {"mode": "unknown"},
            {"strand": "sometimes"},
            {"frame": "maybe"},
            {"feature_type": "anything"},
            {"assignment": "greedy-ish"},
        ):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                MatchPolicy(**kwargs)

    def test_terminal_stop_is_phase_aware_for_partial_five_prime_cds(self):
        feature = Feature("c", 1, 10, "+", "CDS", "pred", ".", "1")
        result = compare_features(
            [], [feature], policy=MatchPolicy(frame="ignore"),
            sequences={"c": "CATGAAATAA"},
        )
        self.assertEqual(result.metrics["stop_codons"], {"TAA": 1})
        self.assertEqual(result.metrics["complete_cds_with_canonical_start_and_stop"], 0)


class Issue17GenericGFFRegressions(unittest.TestCase):
    def _write_gff(self, path: Path, start: int, end: int, feature_id: str) -> None:
        path.write_text(
            "##gff-version 3\n"
            f"contigA\tsource\tCDS\t{start}\t{end}\t.\t+\t0\tID={feature_id}\n",
            encoding="utf-8",
        )

    def test_tools_check_accepts_unlisted_gff3_predictor(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            gff = root / "smorfinder.gff3"
            self._write_gff(gff, 1, 9, "smorf1")
            result = subprocess.run(
                [sys.executable, "-m", "ORForise.cli", "tools", "--check", str(gff),
                 "--tool", "smORFinder", "--json"],
                cwd=ROOT, text=True, capture_output=True,
                env={**__import__("os").environ, "PYTHONPATH": str(ROOT / "src")},
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            payload = json.loads(result.stdout)
            self.assertEqual(payload["check"]["tool"], "smORFinder")
            self.assertEqual(payload["check"]["features"], 1)

    def test_intersect_accepts_unlisted_gff3_predictor(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            reference, additional, output = root / "ref.gff3", root / "add.gff3", root / "out.gff3"
            self._write_gff(reference, 1, 9, "ref1")
            self._write_gff(additional, 1, 9, "smorf1")
            result = subprocess.run(
                [sys.executable, "-m", "ORForise.cli", "intersect", "-ref", str(reference),
                 "-add", str(additional), "-at", "smORFinder", "-o", str(output)],
                cwd=ROOT, text=True, capture_output=True,
                env={**__import__("os").environ, "PYTHONPATH": str(ROOT / "src")},
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            parsed = read_gff3(output)
            self.assertEqual(len(parsed), 1)
            self.assertTrue(Path(f"{output}.report.json").exists())

    def test_add_accumulates_multiple_files_with_same_tool_name(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            reference, add1, add2, output = (
                root / "ref.gff3", root / "a1.gff3", root / "a2.gff3", root / "combined.gff3"
            )
            self._write_gff(reference, 1, 9, "ref1")
            self._write_gff(add1, 20, 29, "a1")
            self._write_gff(add2, 40, 49, "a2")
            result = subprocess.run(
                [sys.executable, "-m", "ORForise.cli", "add", "-ref", str(reference),
                 "-add", f"{add1},{add2}", "-at", "smORFinder,smORFinder", "-o", str(output)],
                cwd=ROOT, text=True, capture_output=True,
                env={**__import__("os").environ, "PYTHONPATH": str(ROOT / "src")},
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(len(read_gff3(output)), 3)
            report = json.loads(Path(f"{output}.report.json").read_text(encoding="utf-8"))
            self.assertEqual(report["per_tool_input"]["smORFinder"], 2)


class StORForiseHeaderRegressions(unittest.TestCase):
    def test_modern_comparison_header_maps_contig_and_coordinates(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "missed.fasta"
            path.write_text(">contig_A|reference:100-198:-\n" + "A" * 99 + "\n", encoding="utf-8")
            features = _missed_features(str(path), ("contig_A", "contig_B"))
        self.assertEqual([(f.seqid, f.start, f.end, f.strand) for f in features], [("contig_A", 100, 198, "-")])

    def test_legacy_header_remains_supported(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "missed.fasta"
            path.write_text(">contig_A_100_198_+\n" + "A" * 99 + "\n", encoding="utf-8")
            features = _missed_features(str(path), ("contig_A", "contig_B"))
        self.assertEqual([(f.seqid, f.start, f.end, f.strand) for f in features], [("contig_A", 100, 198, "+")])


class LegacyAuxiliaryScriptRegressions(unittest.TestCase):
    def test_legacy_helper_can_be_imported_without_parsing_process_arguments(self):
        module_path = ROOT / "src/ORForise/Aux/StORF_Undetected/Completely_Undetected/Completey_Undetected.py"
        spec = importlib.util.spec_from_file_location("orforise_legacy_undetected", module_path)
        self.assertIsNotNone(spec)
        module = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(module)
        with tempfile.TemporaryDirectory() as directory:
            fasta = Path(directory) / "missed.fasta"
            fasta.write_text(">ctg|reference:100-198:+\n" + "A" * 99 + "\n", encoding="utf-8")
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                totals = module.un_Genes(str(fasta), ["150,160", "300,320"])
        self.assertEqual(totals, (1, 1))
        self.assertIn("Number of Undetected Genes: 1", output.getvalue())


class SegmentedFeatureValidationRegressions(unittest.TestCase):
    def test_segment_outside_feature_span_is_reported(self):
        feature = Feature(
            "c", 10, 20, "+", "CDS", "test", ".", "0",
            segments=((9, 12, "0"), (18, 20, "0")),
        )
        codes = {issue.code for issue in validate_features([feature])}
        self.assertIn("SEGMENT_OUTSIDE_FEATURE", codes)

    def test_overlapping_segments_are_reported(self):
        feature = Feature(
            "c", 1, 12, "+", "CDS", "test", ".", "0",
            segments=((1, 7, "0"), (7, 12, "1")),
        )
        codes = {issue.code for issue in validate_features([feature])}
        self.assertIn("OVERLAPPING_SEGMENTS", codes)

    def test_negative_composition_overlap_threshold_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "cannot be negative"):
            add_annotations([], {}, maximum_allowed_overlap=-1)


class LegacyAnalysisImportSafetyRegressions(unittest.TestCase):
    def test_legacy_analysis_modules_do_not_parse_process_argv_on_import(self):
        import importlib
        original_argv = sys.argv[:]
        modules = (
            "ORForise.ORForise_Analysis.result_File_Analysis",
            "ORForise.ORForise_Analysis.parital_Match_Analysis",
            "ORForise.ORForise_Analysis.missed_Gene_Metrics",
            "ORForise.ORForise_Analysis.gene_Lenghts",
            "ORForise.ORForise_Analysis.start_Codon_Substitution",
            "ORForise.ORForise_Analysis.cds_checker",
            "ORForise.ORForise_Analysis.hypothetical_gene_predictions",
            "ORForise.Aux.StORF_Undetected.unvitiated_Genes.unvitiated_Missed_Genes",
        )
        try:
            sys.argv = ["unrelated-host-program", "--not-an-orforise-argument"]
            for module in modules:
                with self.subTest(module=module):
                    importlib.import_module(module)
        finally:
            sys.argv = original_argv


if __name__ == "__main__":
    unittest.main()
