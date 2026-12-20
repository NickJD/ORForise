import tempfile
import unittest
from pathlib import Path

from ORForise.adapters import convert_tabular, read_tool_annotation
from ORForise.composition import add_annotations, intersect_annotations
from ORForise.matching import MatchPolicy
from ORForise.model import Feature
from ORForise.validation import validate_features


class ConversionTests(unittest.TestCase):
    def test_bundled_legacy_dialects_have_correct_coordinates_and_seqids(self):
        root = Path(__file__).resolve().parent / "fixtures" / "legacy_dialects"
        fgenesb = read_tool_annotation(root / "fgenesb_ecoli.txt", "FGENESB")
        metagene = read_tool_annotation(root / "metagene_pseudomonas.txt", "MetaGene")
        mga = read_tool_annotation(root / "metagene_annotator_mycobacterium.txt", "MetaGeneAnnotator")
        genemark = read_tool_annotation(root / "genemark_pseudomonas_ecoli.txt", "GeneMark")
        self.assertEqual((fgenesb[0].seqid, fgenesb[0].start, fgenesb[0].end), ("Chromosome", 190, 255))
        self.assertEqual((metagene[0].seqid, metagene[0].start, metagene[0].end), ("Chromosome", 422, 2314))
        self.assertEqual((mga[0].seqid, mga[0].start, mga[0].end), ("Chromosome", 686, 1828))
        self.assertEqual([(f.start, f.end) for f in genemark[:2]], [(2, 88), (422, 2314)])

    def test_abricate_preamble_and_same_coordinates_on_two_contigs(self):
        text = (
            "% abricate input.fa\nProcessing input\n"
            "#FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\t%COVERAGE\t%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE\n"
            "x\tc1\t1\t9\t+\ta\t100\t99\tdb\tA\tp\tr\n"
            "x\tc2\t1\t9\t-\tb\t100\t99\tdb\tB\tp\tr\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "a.tsv"
            path.write_text(text, encoding="utf-8")
            features, detected, confidence = convert_tabular(path, "auto")
        self.assertEqual(detected, "abricate")
        self.assertEqual(confidence, 1.0)
        self.assertEqual([(f.seqid, f.start, f.end) for f in features], [("c1", 1, 9), ("c2", 1, 9)])

    def test_blast_coordinate_target_is_explicit(self):
        row = "q\ts\t99\t10\t0\t0\t5\t14\t30\t21\t1e-9\t50\n"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "blast.tsv"
            path.write_text(row, encoding="utf-8")
            subject = convert_tabular(path, "blast", coordinate_target="subject")[0][0]
            query = convert_tabular(path, "blast", coordinate_target="query")[0][0]
        self.assertEqual((subject.seqid, subject.start, subject.end, subject.strand), ("s", 21, 30, "-"))
        self.assertEqual((query.seqid, query.start, query.end, query.strand), ("q", 5, 14, "+"))

    def test_generic_zero_based_half_open(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "generic.tsv"
            path.write_text("seqid\tstart\tend\tstrand\nc\t0\t9\t+\n", encoding="utf-8")
            feature = convert_tabular(path, "generic", columns={"seqid": 1, "start": 2, "end": 3, "strand": 4}, zero_based=True, skip_header=True)[0][0]
        self.assertEqual((feature.start, feature.end, feature.length), (1, 9, 9))


class CompositionTests(unittest.TestCase):
    def test_true_empty_intersection_stays_empty(self):
        output, report = intersect_annotations(
            [Feature("c", 1, 9, "+", "CDS", "r", ".", "0")],
            [Feature("c", 20, 30, "+", "CDS", "a", ".", "0")],
        )
        self.assertEqual(output, [])
        self.assertEqual(report.output_count, 0)

    def test_multiple_tools_at_same_locus_are_retained_as_support(self):
        reference = Feature("c", 1, 9, "+", "CDS", "ref", "7", "0", {"ID": ["ref1"]})
        prediction = Feature("c", 1, 9, "+", "CDS", "tool", "2", "0", {"ID": ["p1"]})
        output, report = add_annotations([reference], {"ToolA": [prediction], "ToolB": [prediction]})
        self.assertEqual(report.additional_count, 2)
        self.assertEqual(output[0].attributes["ORForise_support"], ["ToolA", "ToolB"])
        self.assertEqual((output[0].score, output[0].phase), ("7", "0"))

    def test_paper_overlap_boundary_50_admitted_51_suppressed(self):
        reference = Feature("c", 1, 100, "+", "CDS", "r", ".", "0")
        admitted = Feature("c", 51, 153, "+", "CDS", "a", ".", "0")
        suppressed = Feature("c", 50, 154, "+", "CDS", "a", ".", "0")
        policy = MatchPolicy(mode="exact", frame="ignore")
        output, report = add_annotations([reference], {"A": [admitted, suppressed]}, support_policy=policy)
        self.assertEqual(report.added_count, 1)
        self.assertEqual(report.suppressed_overlap_count, 1)
        self.assertEqual(len(output), 2)

    def test_subset_output_has_no_dangling_parent(self):
        reference = Feature("c", 1, 9, "+", "CDS", "r", ".", "0", {"ID": ["cds1"], "Parent": ["missing"]})
        output, _ = add_annotations([reference], {})
        self.assertNotIn("Parent", output[0].attributes)
        self.assertEqual(output[0].attributes["ORForise_original_Parent"], ["missing"])
        self.assertEqual(validate_features(output), [])


if __name__ == "__main__":
    unittest.main()
