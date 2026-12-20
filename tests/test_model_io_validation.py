import gzip
import tempfile
import unittest
from pathlib import Path

from ORForise.io import read_gff3, write_gff3
from ORForise.model import Feature, format_attributes, parse_attributes
from ORForise.validation import validate_features, validate_sequences


class ModelIOTests(unittest.TestCase):
    def test_attribute_round_trip_escapes_reserved_characters(self):
        attributes = {"ID": ["a;1"], "Note": ["x=y, z", "100%"]}
        encoded = format_attributes(attributes)
        self.assertIn("a%3B1", encoded)
        self.assertEqual(parse_attributes(encoded), attributes)

    def test_gff3_round_trip_gzip_and_header(self):
        feature = Feature("contig_1", 1, 9, "+", "CDS", "test", "4.2", "0", {"ID": ["cds:1"]})
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "features.gff3.gz"
            write_gff3([feature], path)
            with gzip.open(path, "rt", encoding="utf-8") as handle:
                self.assertEqual(handle.readline(), "##gff-version 3\n")
            loaded = read_gff3(path)
        self.assertEqual(loaded[0].to_gff3(), feature.to_gff3())

    def test_validation_reports_phase_id_parent_and_bounds(self):
        features = [
            Feature("c", 1, 9, "+", "CDS", "x", ".", ".", {"ID": ["same"], "Parent": ["absent"]}),
            Feature("c", 8, 12, "+", "gene", "x", "bad", ".", {"ID": ["same"]}),
        ]
        codes = {issue.code for issue in validate_features(features, {"c": "A" * 10})}
        self.assertTrue({"CDS_PHASE", "DUPLICATE_ID", "MISSING_PARENT", "OUT_OF_BOUNDS", "SCORE"}.issubset(codes))

    def test_fasta_iupac_validation(self):
        self.assertEqual(validate_sequences({"valid": "ACGTRYSWKMBDHVN"}), [])
        self.assertEqual(validate_sequences({"invalid": "ACGTZ"})[0].code, "FASTA_ALPHABET")

    def test_inclusive_overlap_properties(self):
        for left_start in range(1, 20):
            for right_start in range(1, 20):
                left = Feature("c", left_start, left_start + 5)
                right = Feature("c", right_start, right_start + 3)
                overlap = left.overlap_length(right)
                self.assertEqual(overlap, right.overlap_length(left))
                self.assertGreaterEqual(overlap, 0)
                self.assertLessEqual(overlap, min(left.length, right.length))


if __name__ == "__main__":
    unittest.main()
